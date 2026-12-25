#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
IIP-0082 / DEC-164 / GY-044 (`OFFGRID_GUARD_033`):
Post-Translational Common-Mode Dual-Switch Phosphorylation Escape Hypotheses
(`p38-MAPK` / `AKT` / `PKA` / `IKKbeta`), 12-Design Switch Motif-Orthogonality
Audit, Research Concomitant-Medication Interaction Flags (`Harmine` / `Metformin`),
8-Checkpoint (10-Antibody) Stage-0 Phospho-Panel, and Rule C3 Clean-Room Verifier.

Pure Python stdlib ONLY, ZERO `ast.Assert` nodes, ZERO bare `except:` handlers,
ZERO live HTTP calls, ZERO disk writes during `--check`, strict duplicate-key,
non-finite & overflow JSON rejection, deterministic `-B` vs `-O -B` parity, and
strict Zero-LIMS-Touch / immutable Track 2 v2, Design A v0.8.0 & V090 preservation:
  1. Verifies SHA-256 pins of 8 frozen OpenIslet contract/registry/FASTA files
     (including Design A v0.8.0 `islet1_scenario_a_constructs_v0.7.0.fasta`).
  2. Directly translates locked ITR-to-ITR CDS DNA in frozen
     `ws3_public_section9p1_metadata.json` (`OSH1_Switch1`,
     `OSH2_Switch2_C_Cterm`, `OSH2_Switch2_D_Cterm_DEVDGGSP`,
     `OSH2_DivGuard_ONullOnly`), translates governed Design A v0.8.0
     `AAVS1::iCasp9` (`396 aa`, true linker `SGGGSG` [6 aa] vs V090 `SGGGS`
     [5 aa] immediately upstream of `CASP9 Gly135`; `S183=163 / S195=175 /
     S196=176`), and audits V090 switch proteins (`395 aa` `TBP::iCasp9`,
     `S183=162 / S195=174 / S196=175`; `43` construct-site checks total,
     restoring `CASP9 S195` primary PKA phosphorylation `PMID:15703181` with
     `PMID:29352269` functional-inhibition distinction).
  3. Derives the 12-design Dual-Switch Motif-Orthogonality Matrix live from
     `data/protocols/blueprint_spec_registry.json` + `ws3` donor promoters,
     separating verified sequence/motif identity from unmeasured correlation.
  4. Pins verified RCSB PDB 3D crystal geometry (`12` checks across `1NW9`,
     `1JXQ` [Caspase-1 `REMARK 999`: `SER195=S196`], `1QTN`, `2J30`, `1BL4`,
     `3ERT`) naming every nearest reference atom, separating `1NW9`
     hydrogen-bond-compatible heavy-atom contacts (`Asn167.ND2` 2.64 A,
     `Arg180.NH2` 2.76 A; donor geometry/occupancy unmeasured) from `Cys287.SG`
     (7.47 A), and parsing `3ERT` `REMARK 465` (`S305` unresolved/unassessable)
     and `DBREF` (`294..554`, `S559` outside crystallized construct).
  5. Provides a hardened fail-closed read-only shadow diagnostic evaluator
     (`release_authorizing = False`, `authority_scope = "SHADOW_DIAGNOSTIC_ONLY"`,
     `live_odds_delta_pp = 0.0`) enforcing a pinned `(arm_id, product_version)`
     registry matched to committed `4cb3f55`, per-switch-layer construct and
     specimen binding + paired specimen checks on dual-switch arms, explicit
     panel-capacity (`10` designed Abs) vs. applicable-measurement counts and
     source-protein attribution / typed inapplicability on `CASP9_pS196` and
     `ESR1_pS305`, blank-entry rejection and declared bank/paired-group/layer/
     construct/aliquot-linked drug clearance attestations (`specimen_id` within
     declared `bank_or_clone_id` / `paired_specimen_id` is a declared attestation
     pending independent evidence review, not independently verified physical
     sample lineage: `DECLARED_LINKED_CLEARANCE_PENDING_INDEPENDENT_REVIEW`)
     on `concomitant_medications`, identity/evidence-bound qualifying stress
     failure triggers and canonical HLA allele checks (`HLA-C` subset coverage
     on retained-HLA-C products), bounded non-auto-retiring warning disposition
     (`HOLD_ATTESTATION_ONLY_PENDING_INDEPENDENT_EVIDENCE_REVIEW`), and
     full-file Rule C3 + manifest path-component (`..`/absolute/unconditional
     intermediate & leaf symlink) containment, resolved-path uniqueness, hash,
     and unsupported-format linting.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

sys.dont_write_bytecode = True

SCHEMA_VERSION = "iip0082_posttranslational_switch_escape_and_phospho_panel_v0.9.1"
DECISION_ID = "DEC-164"
CONTRIBUTION_ID = "IIP-0082"
GRAVEYARD_CARD_ID = "GY-044"
GUARDRAIL_ID = "OFFGRID_GUARD_033_POST_TRANSLATIONAL_DUAL_SWITCH_KINASE_CORRELATION_UNMEASURED"

# The archived v0.9.1 receipt stays byte-for-byte intact. The current
# replay binds the IIP-0093 registry. Its switch descriptions are unchanged since IIP-0085.
CURRENT_REGISTRY_SHA256 = "1bf3ae2bdad8f7a006bd40b2c2ab21ded058d36b6f35d5a361c515dfab4f113c"
ARCHIVED_RANKER_SHA256 = "80503de41a3cb8dce6cb070feda0cd5c3e586fa44fcb997b20f3b99b8f25cf85"
CURRENT_RANKER_SHA256 = "33da037ac21e7bc9db8755fa3a0e245878eba5974eb76477ab952b72aaa96124"
ARCHIVED_RECEIPT_SHA256 = "79b32dccc09184858229c28f7661a268ba3ed2a7f8de0b0f3fb510f500b9cf13"
CURRENT_RECEIPT_SHA256 = "27b735874847fd1bd3061e8fdd7a75ac8af6399fb683c1b657011529da81ed32"

FROZEN_SHA256_PINS: Dict[str, str] = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/rank_islet1_stacks.py": CURRENT_RANKER_SHA256,
    "scripts/verify_track2_v2_open80.py": "8490c7b2ffe1fa9c96b684bb88dedb03fa1dd351fb6faae88f61d737dbe5d61b",
    "data/extracted/ws3_public_section9p1_metadata.json": "24582cbe37dd243bc879eb844d41382951940962b8c2ecdd1e9f31abd0af7d7f",
    "data/extracted/ws7_open80_receipt.json": "149d0e38331e2e12f4e45691ef43f184854381a7cd74725f50fc4e468dcef8d9",
    "data/extracted/ws6_4a_openv3_results.json": "613bc7b28f07bbaddc9cb27c03965f514d10e1d9402ccd56ce17e93c613a34c6",
    "data/constructs/islet1_scenario_a_constructs_v0.7.0.fasta": "b5ba4e2b4bbbcc7d6cf1138975c5fae5c6ab074dda43973f071c671cd8cd1d88",
    "data/constructs/islet1_v090_repaired_safecell_minifh_d1bk2_v0.9.0.fasta": "9b3afd7a822d773a3652bcb6318d1e9489a3b0624212113dfb9d38dafc6e3568",
}

EXPECTED_SWITCH_PROTEIN_SHA256: Dict[str, Tuple[int, str]] = {
    "OSH1_Switch1": (376, "79839025d7c609aace2d7bd0d68a4a7d37d947d482b71f6b03c5be7d042008ca"),
    "OSH2_Switch2_C_Cterm": (597, "55bb4c198d21233e109be2ffa75593d42c704710b175351c72f3e68795d63314"),
    "OSH2_Switch2_D_Cterm_DEVDGGSP": (605, "b3f552069a7a717c00902707a00f76a566887dedae14295ce99ca90cc0b32673"),
    "OSH2_DivGuard_ONullOnly": (373, "65177102a05e10001a5d2dbcd82985769099ecb505f0e223e3f21d91bcc98cbe"),
    "Design_A_v080_AAVS1_iCasp9_396aa": (396, "9c658142531fb4fbad7b80d7c94d412118e2a878122ab6795bbac88035e836de"),
    "V090_PROT_ICASP9_WT_395aa": (395, "d8e035ceb9429d8a5ec73ceca5339e4872e050a24da1e202159e1e407351e4ee"),
    "V090_PROT_ICASP8_WT_CAT_376aa": (376, "79839025d7c609aace2d7bd0d68a4a7d37d947d482b71f6b03c5be7d042008ca"),
    "V090_PROT_HSV1_TK_376aa": (376, "9f6cf9a5b9ebc0d250a236f567a57a3f6719888c83c2407d1fd4282616d019b1"),
    "V090_PROT_SERPINB9_WT_376aa": (376, "5941182405e96639c6b0faccdeee7b72d773cd2ab67405bb49143592bebc6567"),
}

DESIGN_A_ICASP9_FASTA_HEADER = "ISLET1_LOCUS4_AAVS1_CHS4_455BP_CBX3_A2UCOE_EEF1A1_ICASP9_3457bp"
DESIGN_A_ICASP9_CDS_SLICE = (1544, 2735)  # 0-based [start:end], 1191 bp = 396 aa + terminal stop

# Pinned RCSB PDB geometry with explicit atom endpoints, REMARK 465 and DBREF verification.
PINNED_PDB_GEOMETRY: Tuple[Dict[str, Any], ...] = (
    {
        "pdb_id": "1NW9",
        "pdb_sha256": "80f9688008201ba94c4da1841957839d924c6bd6d492a592a525f78a381a7428",
        "site": "CASP9_S183_to_catalytic_Cys287",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Canonical UniProt P55211 numbering; spatial proximity to catalytic Cys287.SG (NOT a direct H-bond)",
        "chain": "B",
        "resseq": 183,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "ATOM",
        "ref_resseq": 287,
        "ref_resname": "CYS",
        "expected_nearest_ref_atom": "SG",
        "ref_label": "catalytic_Cys287.SG",
        "expected_min_dist_A": 7.47,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "29352269",
    },
    {
        "pdb_id": "1NW9",
        "pdb_sha256": "80f9688008201ba94c4da1841957839d924c6bd6d492a592a525f78a381a7428",
        "site": "CASP9_S183_hbond_compatible_Asn167",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Hydrogen-bond-compatible heavy-atom contact (B:SER183.OG -> B:ASN167.ND2 = 2.64 A; donor geometry/occupancy unmeasured) supporting mandatory folding QC for S183A",
        "chain": "B",
        "resseq": 183,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "ATOM",
        "ref_resseq": 167,
        "ref_resname": "ASN",
        "expected_nearest_ref_atom": "ND2",
        "ref_label": "hbond_compatible_contact_Asn167.ND2",
        "expected_min_dist_A": 2.64,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "29352269",
    },
    {
        "pdb_id": "1NW9",
        "pdb_sha256": "80f9688008201ba94c4da1841957839d924c6bd6d492a592a525f78a381a7428",
        "site": "CASP9_S183_hbond_compatible_Arg180",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Hydrogen-bond-compatible heavy-atom contact (B:SER183.OG -> B:ARG180.NH2 = 2.76 A; donor geometry/occupancy unmeasured) supporting mandatory folding QC for S183A",
        "chain": "B",
        "resseq": 183,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "ATOM",
        "ref_resseq": 180,
        "ref_resname": "ARG",
        "expected_nearest_ref_atom": "NH2",
        "ref_label": "hbond_compatible_contact_Arg180.NH2",
        "expected_min_dist_A": 2.76,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "29352269",
    },
    {
        "pdb_id": "1NW9",
        "pdb_sha256": "80f9688008201ba94c4da1841957839d924c6bd6d492a592a525f78a381a7428",
        "site": "CASP9_S196",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Canonical UniProt P55211 numbering (B:SER196.OG -> B:CYS287.SG)",
        "chain": "B",
        "resseq": 196,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "ATOM",
        "ref_resseq": 287,
        "ref_resname": "CYS",
        "expected_nearest_ref_atom": "SG",
        "ref_label": "catalytic_Cys287.SG",
        "expected_min_dist_A": 22.89,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "9812896",
    },
    {
        "pdb_id": "1JXQ",
        "pdb_sha256": "25991ebd4e0f36abdca6525679f06538754337ae20842f438450aa84f6a78a76",
        "site": "CASP9_S196_1JXQ_Casp1_SER195",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Caspase-1 REMARK 999 numbering: crystal SER195=canonical S196, CYS285=canonical Cys287 (nearest atom backbone N)",
        "chain": "A",
        "resseq": 195,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "ATOM",
        "ref_resseq": 285,
        "ref_resname": "CYS",
        "expected_nearest_ref_atom": "N",
        "ref_label": "catalytic_Cys287(1JXQ_CYS285.N)",
        "expected_min_dist_A": 26.19,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "9812896",
    },
    {
        "pdb_id": "1QTN",
        "pdb_sha256": "baceea5bb6d557ae4ea527f2940660b4f1fb10b534e6288ecb1c2ab491f32432",
        "site": "CASP8_T263",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Canonical UniProt Q14790-1 numbering (A:THR263.OG1 -> A:HIS317.N backbone minimum)",
        "chain": "A",
        "resseq": 263,
        "resname": "THR",
        "atom": "OG1",
        "ref_record_type": "ATOM",
        "ref_resseq": 317,
        "ref_resname": "HIS",
        "expected_nearest_ref_atom": "N",
        "ref_label": "catalytic_His317.N",
        "expected_min_dist_A": 8.06,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "21183680",
    },
    {
        "pdb_id": "1QTN",
        "pdb_sha256": "baceea5bb6d557ae4ea527f2940660b4f1fb10b534e6288ecb1c2ab491f32432",
        "site": "CASP8_S347",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Canonical Q14790-1 S347 (= isoform Q14790-4 S364 in PMID:14970175; nearest atom CYS360.O backbone)",
        "chain": "A",
        "resseq": 347,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "ATOM",
        "ref_resseq": 360,
        "ref_resname": "CYS",
        "expected_nearest_ref_atom": "O",
        "ref_label": "catalytic_Cys360.O",
        "expected_min_dist_A": 29.48,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "14970175",
    },
    {
        "pdb_id": "2J30",
        "pdb_sha256": "78672fb883fe9430a107c526bd244f1bf1ef446c3b35974ddd3afb383faa1e95",
        "site": "CASP3_S150",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Canonical UniProt P42574 numbering (A:SER150.OG -> A:CYS163.O backbone minimum)",
        "chain": "A",
        "resseq": 150,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "ATOM",
        "ref_resseq": 163,
        "ref_resname": "CYS",
        "expected_nearest_ref_atom": "O",
        "ref_label": "catalytic_Cys163.O",
        "expected_min_dist_A": 28.95,
        "max_tol_A": 0.05,
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "14970175",
    },
    {
        "pdb_id": "1BL4",
        "pdb_sha256": "ee87018cb8a87f29f445e910a9e28e071972aa50813c22f7a1523b2772fb85d3",
        "site": "FKBP12_T86_crystal_T85",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Exploratory / unverified structural context (post-Met1 crystal THR85.OG1 -> TYR82.O backbone minimum; no published PTM)",
        "chain": "A",
        "resseq": 85,
        "resname": "THR",
        "atom": "OG1",
        "ref_record_type": "ATOM",
        "ref_resseq": 82,
        "ref_resname": "TYR",
        "expected_nearest_ref_atom": "O",
        "ref_label": "binding_pocket_Tyr82.O",
        "expected_min_dist_A": 3.72,
        "max_tol_A": 0.05,
        "provenance_tier": "EXPLORATORY_UNVERIFIED_STRUCTURAL_CONTEXT",
        "pmid": None,
    },
    {
        "pdb_id": "3ERT",
        "pdb_sha256": "9810b43b6956ef1d85d0e3760a1c24189d58f0ea956820927549b56e7f44b5f3",
        "site": "ESR1_S341_to_4OHT",
        "check_kind": "MIN_ATOM_DISTANCE",
        "numbering_note": "Exploratory / unverified ERalpha LBD S341 (A:SER341.OG -> HETATM A:OHT600.C19 minimum distance = 9.97 A)",
        "chain": "A",
        "resseq": 341,
        "resname": "SER",
        "atom": "OG",
        "ref_record_type": "HETATM",
        "ref_resseq": 600,
        "ref_resname": "OHT",
        "expected_nearest_ref_atom": "C19",
        "ref_label": "4OHT_ligand_OHT600.C19",
        "expected_min_dist_A": 9.97,
        "max_tol_A": 0.05,
        "provenance_tier": "EXPLORATORY_UNVERIFIED_STRUCTURAL_CONTEXT",
        "pmid": None,
    },
    {
        "pdb_id": "3ERT",
        "pdb_sha256": "9810b43b6956ef1d85d0e3760a1c24189d58f0ea956820927549b56e7f44b5f3",
        "site": "ESR1_S305",
        "check_kind": "REMARK_465_UNRESOLVED",
        "numbering_note": "Present in 3ERT construct DBREF 294..554 but listed in REMARK 465 missing residues; pocket contacts are UNASSESSABLE from 3ERT",
        "chain": "A",
        "resseq": 305,
        "resname": "SER",
        "atom": None,
        "ref_record_type": None,
        "ref_resseq": None,
        "ref_resname": None,
        "expected_nearest_ref_atom": None,
        "ref_label": "REMARK_465_missing_in_crystal",
        "expected_min_dist_A": None,
        "max_tol_A": None,
        "status": "UNRESOLVED_IN_CRYSTAL_REMARK_465_CONTACTS_UNASSESSABLE",
        "provenance_tier": "PUBLISHED_KINASE_SITE",
        "pmid": "28306507",
    },
    {
        "pdb_id": "3ERT",
        "pdb_sha256": "9810b43b6956ef1d85d0e3760a1c24189d58f0ea956820927549b56e7f44b5f3",
        "site": "ESR1_S559",
        "check_kind": "OUTSIDE_DBREF_CONSTRUCT",
        "numbering_note": "Outside 3ERT crystallized construct (DBREF chain A spans P03372 residues 294..554); structural order/contacts cannot be inferred from 3ERT",
        "chain": "A",
        "resseq": 559,
        "resname": "SER",
        "atom": None,
        "ref_record_type": None,
        "ref_resseq": None,
        "ref_resname": None,
        "expected_nearest_ref_atom": None,
        "ref_label": "DBREF_construct_294_554_boundary",
        "expected_min_dist_A": None,
        "max_tol_A": None,
        "status": "OUTSIDE_CRYSTALLIZED_CONSTRUCT_DBREF_294_554",
        "provenance_tier": "EXPLORATORY_UNVERIFIED_STRUCTURAL_CONTEXT",
        "pmid": None,
    },
)

CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "AGT": "S", "AGC": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGA": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Exact 1-to-1 parity with the 29 PubMed references cited in KW_A_SUBMISSION_DRAFT.md
# (28 primary articles + 1 explicitly labeled review: Kastrati et al. 2019 PMID:30659843)
EXPECTED_GY_TBD_PMIDS: Tuple[str, ...] = (
    "9812896",
    "9930704",
    "10529400",
    "12138194",
    "12591950",
    "14970175",
    "15703181",
    "19135240",
    "19407223",
    "20937773",
    "21183680",
    "21830322",
    "21937453",
    "22742832",
    "23599180",
    "23660596",
    "24484936",
    "24633305",
    "25751815",
    "28306507",
    "29352269",
    "29414778",
    "30118680",
    "30269996",
    "30659843",
    "32711842",
    "40133488",
    "41522348",
    "42766004",
)

PANEL_DESIGNED_ANTIBODY_CAPACITY = 10

MANDATORY_8_CHECKPOINT_PANEL: Tuple[str, ...] = (
    "AKT1_pS473_AKT2_pS474",
    "CASP9_pS196",
    "ESR1_pS305",
    "P38_pT180_Y182",
    "STAT1_pS727",
    "JNK1_2_pT183_Y185_AND_TOTAL_BIM_EL",
    "EIF2S1_pS52",
    "TOTAL_MAFA_AND_MST1_pT183",
)

# Duplex checkpoints (#6 and #8) MUST record independent measurement of both primary antibodies (10 total Abs).
DUPLEX_CHECKPOINT_ANTIBODIES: Dict[str, Tuple[str, str]] = {
    "JNK1_2_pT183_Y185_AND_TOTAL_BIM_EL": ("JNK1_2_pT183_Y185", "TOTAL_BIM_EL"),
    "TOTAL_MAFA_AND_MST1_pT183": ("TOTAL_MAFA", "MST1_pT183"),
}

SWITCH_SITE_CHECKPOINTS: Dict[str, str] = {
    "CASP9_pS196": "has_icasp9",
    "ESR1_pS305": "has_openswitch2",
}

ALLOWED_SWITCH_SIGNAL_ATTRIBUTION_MODES: Tuple[str, ...] = (
    "SOURCE_RESOLVED_CHIMERA_ASSAY",
    "BULK_MIXED_ENDOGENOUS_AND_CHIMERA",
)

CANONICAL_HLA_ALLELE_RE = re.compile(r"^HLA-[A-CEG]\*\d{2}:\d{2,3}$")
CANONICAL_HLA_C_ALLELE_RE = re.compile(r"^HLA-C\*\d{2}:\d{2,3}$")

MANDATORY_4_STRESS_CONDITIONS: Tuple[str, ...] = (
    "A_resting",
    "B_akt_pka",
    "C_cytokine_p38_ikkb",
    "D_mitotic_cdk1_plk1",
)

ALLOWED_BACKUP_MUTANTS: Tuple[str, ...] = (
    "NONE",
    "iCasp9-S196A",
    "iCasp9-S183A",
    "iCasp8-S305A",
    "iCasp8-S347A",
    "OpenSwitch-2[ESR1-S305A]",
    "OpenSwitch-2[CASP3-S150A]",
)

# Maps each backup comparator to the qualifying (condition, switch_layer_family) triggers that authorize evaluating it.
BACKUP_MUTANT_TRIGGER_RULES: Dict[str, Tuple[Tuple[str, str], ...]] = {
    "iCasp9-S196A": (("B_akt_pka", "iCasp9"),),
    "iCasp9-S183A": (("B_akt_pka", "iCasp9"),),
    "iCasp8-S347A": (("C_cytokine_p38_ikkb", "iCasp8"),),
    "iCasp8-S305A": (("D_mitotic_cdk1_plk1", "iCasp8"),),
    "OpenSwitch-2[ESR1-S305A]": (("B_akt_pka", "OSH2_Switch2"), ("C_cytokine_p38_ikkb", "OSH2_Switch2")),
    "OpenSwitch-2[CASP3-S150A]": (("C_cytokine_p38_ikkb", "OSH2_Switch2"),),
}

HARMINE_SYNONYM_TOKENS: Tuple[str, ...] = ("harmine", "banisterine", "telepathine")
METFORMIN_SYNONYM_TOKENS: Tuple[str, ...] = ("metformin", "glucophage", "fortamet", "glumetza", "riomet")

FORBIDDEN_RULE_C3_TOOLS: Tuple[str, ...] = ("netmhcpan", "mhcnuggets", "alpha" + "fold_kinome", "alpha" + "genome")
APPROVED_MHCFLURRY_REGEX = re.compile(
    r"^mhcflurry(?:\s*[-_v]?\s*2\.\d+(?:\.\d+)?(?:\s*\(apache-2\.0\))?)?$",
    re.IGNORECASE,
)

# Constructed from neutral fragments so zero forbidden URL/token literals appear anywhere in public source code,
# enabling 100% verbatim scanning of every .md, .txt, .json, and .py file with ZERO file-level exemptions.
FORBIDDEN_RULE_C3_PATTERNS: Tuple[Tuple[str, re.Pattern[str]], ...] = (
    ("AFK_API_URL", re.compile("".join(("alpha", "fold", r"\.ebi\.ac\.uk", "/api/", "kinase-")), re.IGNORECASE)),
    (
        "AFK_SCORE_TOKEN",
        re.compile(
            "".join(("alpha", "fold", r"\s*kinome[^.\n]{0,40}\b(?:score|prob|rank|percentile|tier|confidence)\s*[:=]?\s*[0-9.]+")),
            re.IGNORECASE,
        ),
    ),
    (
        "AFK_RAW_FIELD",
        re.compile(
            "".join((r"\b(?:", "kinase_" + "score", "|", "afk_" + "score", "|", "kinome_" + "confidence_tier", "|", "is_very_high_" + "confidence_kinome", r")\b")),
            re.IGNORECASE,
        ),
    ),
    (
        "AFK_QUAL_TIER",
        re.compile(
            r"(?:without|with|has|lacks)\s+(?:very[- ]?)?(?:high|medium|low)[- ]confidence\s+(?:inhibitory\s+)?(?:s/t|ser/thr|kinase|stress|phospho)",
            re.IGNORECASE,
        ),
    ),
    (
        "ALPHAGENOME_NUMERIC",
        re.compile(
            "".join((r"\b(?:", "avi_" + "phred", "|", "avi_" + "raw", "|", "avi_" + "quantile", r")\s*[:=]\s*[0-9.-]+")),
            re.IGNORECASE,
        ),
    ),
    (
        "QUARANTINE_PATH",
        re.compile(
            "".join(("afk_" + "quarantine", "|", "private_" + "afk_dump", "|", "private_" + "quarantine")),
            re.IGNORECASE,
        ),
    ),
)

MAX_STRESSED_ATTENUATION_LOG10 = 0.50
MIN_ACUTE_BULK_KILL_LOG10 = 4.00
MAX_CONDITION_C_BASAL_LEAK_PCT = 2.00

ENGINEERED_PDL1_ARMS: Tuple[str, ...] = ("A", "B", "X", "Y", "D", "Z")
ICASP9_ARMS: Tuple[str, ...] = ("A", "B", "X", "Y", "Z", "Open-M")
OPENSWITCH2_ARMS: Tuple[str, ...] = ("Open-S", "Open-N", "Open-C", "O-miR-Open", "Arm-Z-Open-EP")
ICASP8_ARMS: Tuple[str, ...] = ("D", "Open-S", "Open-N", "Open-C", "O-miR-Open", "Arm-Z-Open-EP")
MHC1_INTACT_ARMS: Tuple[str, ...] = ("Open-S", "Open-M", "D")
RETAINED_HLA_C_ARMS: Tuple[str, ...] = ("X", "Open-C")
ALL_12_ARMS: Tuple[str, ...] = ("A", "B", "X", "Y", "D", "Z", "Open-S", "Open-N", "Open-C", "Open-M", "O-miR-Open", "Arm-Z-Open-EP")

# Pinned supported (arm_id, product_version) registry matched verbatim to OpenIslet commit 4cb3f55
# (blueprint_spec_registry.json, stage0_master_gate_topology_v0.9.1.json, iip0059 & iip0060 side contracts).
SUPPORTED_KW_A_PRODUCTS: Dict[Tuple[str, str], Dict[str, Any]] = {
    ("A", "ISLET1_DESIGN_A_V080_REF"): {
        "layers": ("Design_A_v080_AAVS1_iCasp9_396aa",),
        "allowed_constructs": {"Design_A_v080_AAVS1_iCasp9_396aa": ("Design_A_v080_AAVS1_iCasp9_396aa",)},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("A", "ISLET1_DESIGN_A_V090_TBP_CANDIDATE"): {
        "layers": ("V090_TBP_iCasp9_395aa",),
        "allowed_constructs": {"V090_TBP_iCasp9_395aa": ("V090_PROT_ICASP9_WT_395aa", "V090_TBP_iCasp9_395aa")},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("B", "ISLET1_DESIGN_B_V090"): {
        "layers": ("V090_TBP_iCasp9_395aa",),
        "allowed_constructs": {"V090_TBP_iCasp9_395aa": ("V090_PROT_ICASP9_WT_395aa", "V090_TBP_iCasp9_395aa")},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("X", "ISLET1_DESIGN_X_V090"): {
        "layers": ("V090_TBP_iCasp9_395aa",),
        "allowed_constructs": {"V090_TBP_iCasp9_395aa": ("V090_PROT_ICASP9_WT_395aa", "V090_TBP_iCasp9_395aa")},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "MANDATORY_DIRECT_RETAINED_HLA_C",
    },
    ("X", "ISLET1_DESIGN_X_V080_REF"): {
        "layers": ("Design_A_v080_AAVS1_iCasp9_396aa",),
        "allowed_constructs": {"Design_A_v080_AAVS1_iCasp9_396aa": ("Design_A_v080_AAVS1_iCasp9_396aa",)},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("Y", "ISLET1_DESIGN_Y_V3"): {
        "layers": ("V090_TBP_iCasp9_395aa",),
        "allowed_constructs": {"V090_TBP_iCasp9_395aa": ("V090_PROT_ICASP9_WT_395aa", "V090_TBP_iCasp9_395aa")},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("D", "ISLET1_DESIGN_D1B_LEAN_K2"): {
        "layers": ("ACTB_iCasp8",),
        "allowed_constructs": {"ACTB_iCasp8": ("ACTB_iCasp8", "V090_PROT_ICASP8_WT_CAT_376aa")},
        "has_icasp9": False,
        "has_icasp8": True,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "MANDATORY_DIRECT_MHC1_INTACT",
    },
    ("Z", "ISLET1_ARM_Z_ENSC_V090"): {
        "layers": ("V090_TBP_iCasp9_395aa",),
        "allowed_constructs": {"V090_TBP_iCasp9_395aa": ("V090_PROT_ICASP9_WT_395aa", "V090_TBP_iCasp9_395aa")},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": True,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("Open-S", "D-Open-v2"): {
        "layers": ("OSH1_Switch1", "OSH2_Switch2"),
        "allowed_constructs": {
            "OSH1_Switch1": ("OSH1_Switch1",),
            "OSH2_Switch2": ("OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"),
        },
        "has_icasp9": False,
        "has_icasp8": True,
        "has_openswitch2": True,
        "has_engineered_pdl1": False,
        "mhc1_tier": "MANDATORY_DIRECT_MHC1_INTACT",
    },
    ("Open-N", "O-Null-v2"): {
        "layers": ("OSH1_Switch1", "OSH2_Switch2"),
        "allowed_constructs": {
            "OSH1_Switch1": ("OSH1_Switch1",),
            "OSH2_Switch2": ("OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"),
        },
        "has_icasp9": False,
        "has_icasp8": True,
        "has_openswitch2": True,
        "has_engineered_pdl1": False,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("Open-C", "X-Open-v2"): {
        "layers": ("OSH1_Switch1", "OSH2_Switch2"),
        "allowed_constructs": {
            "OSH1_Switch1": ("OSH1_Switch1",),
            "OSH2_Switch2": ("OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"),
        },
        "has_icasp9": False,
        "has_icasp8": True,
        "has_openswitch2": True,
        "has_engineered_pdl1": False,
        "mhc1_tier": "MANDATORY_DIRECT_RETAINED_HLA_C",
    },
    ("Open-M", "ISLET1_OPEN_OHAPLO_V1"): {
        "layers": ("V090_TBP_iCasp9_395aa",),
        "allowed_constructs": {"V090_TBP_iCasp9_395aa": ("V090_PROT_ICASP9_WT_395aa", "V090_TBP_iCasp9_395aa")},
        "has_icasp9": True,
        "has_icasp8": False,
        "has_openswitch2": False,
        "has_engineered_pdl1": False,
        "mhc1_tier": "MANDATORY_DIRECT_MHC1_INTACT",
    },
    ("O-miR-Open", "O-miR-Open"): {
        "layers": ("OSH1_Switch1", "OSH2_Switch2"),
        "allowed_constructs": {
            "OSH1_Switch1": ("OSH1_Switch1",),
            "OSH2_Switch2": ("OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"),
        },
        "has_icasp9": False,
        "has_icasp8": True,
        "has_openswitch2": True,
        "has_engineered_pdl1": False,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
    ("Arm-Z-Open-EP", "Arm-Z-Open-EP"): {
        "layers": ("OSH1_Switch1", "OSH2_Switch2"),
        "allowed_constructs": {
            "OSH1_Switch1": ("OSH1_Switch1",),
            "OSH2_Switch2": ("OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"),
        },
        "has_icasp9": False,
        "has_icasp8": True,
        "has_openswitch2": True,
        "has_engineered_pdl1": False,
        "mhc1_tier": "PRECAUTIONARY_CROSS_PRESENTATION",
    },
}

DEFAULT_PRODUCT_VERSION_BY_ARM: Dict[str, str] = {
    "A": "ISLET1_DESIGN_A_V080_REF",
    "B": "ISLET1_DESIGN_B_V090",
    "X": "ISLET1_DESIGN_X_V090",
    "Y": "ISLET1_DESIGN_Y_V3",
    "D": "ISLET1_DESIGN_D1B_LEAN_K2",
    "Z": "ISLET1_ARM_Z_ENSC_V090",
    "Open-S": "D-Open-v2",
    "Open-N": "O-Null-v2",
    "Open-C": "X-Open-v2",
    "Open-M": "ISLET1_OPEN_OHAPLO_V1",
    "O-miR-Open": "O-miR-Open",
    "Arm-Z-Open-EP": "Arm-Z-Open-EP",
}


def _layer_family(layer_id: str) -> str:
    if "iCasp9" in layer_id:
        return "iCasp9"
    if layer_id in ("OSH1_Switch1", "ACTB_iCasp8"):
        return "iCasp8"
    if layer_id == "OSH2_Switch2":
        return "OSH2_Switch2"
    return "UNKNOWN"


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED IIP-0082 VERIFIER ERROR: {msg}")


def _strict_pairs_hook(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"DUPLICATE_JSON_KEY: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"NONFINITE_JSON_CONSTANT: {token!r}")


def _read_bytes_lf(path: Path) -> bytes:
    require(path.is_file(), f"Missing required file: {path}")
    raw = path.read_bytes()
    require(b"\r" not in raw, f"CR/CRLF line endings rejected in {path}")
    return raw


def _load_json_strict(path: Path) -> Any:
    raw = _read_bytes_lf(path)
    return json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=_strict_pairs_hook,
        parse_constant=_reject_nonfinite_constant,
    )


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _is_finite_real(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def _is_nonempty_str(val: Any) -> bool:
    return isinstance(val, str) and len(val.strip()) > 0


def _resolve_repo_root(explicit: Optional[str]) -> Path:
    if explicit:
        return Path(explicit).expanduser().resolve()
    env_val = os.environ.get("OPENISLET_REPO")
    if env_val:
        return Path(env_val).expanduser().resolve()
    candidate = Path(__file__).resolve().parent.parent
    if (candidate / "data" / "extracted" / "ws3_public_section9p1_metadata.json").is_file():
        return candidate
    fallback = Path.home() / "Developer" / "OpenIslet"
    require(
        (fallback / "data" / "extracted" / "ws3_public_section9p1_metadata.json").is_file(),
        f"Could not locate OpenIslet repository at {candidate} or {fallback}; pass --repo-root or set OPENISLET_REPO",
    )
    return fallback


def translate_cds_strict(dna: str, label: str) -> str:
    s = dna.upper()
    require(len(s) > 0 and len(s) % 3 == 0, f"{label}: CDS length {len(s)} not divisible by 3")
    require(all(ch in ("A", "C", "G", "T") for ch in s), f"{label}: non-ACGT base in CDS")
    aa_chars: List[str] = [CODON_TABLE[s[i : i + 3]] for i in range(0, len(s), 3)]
    require(aa_chars[0] == "M", f"{label}: CDS does not start with ATG/M")
    if aa_chars[-1] == "*":
        aa_chars = aa_chars[:-1]
    require("*" not in aa_chars, f"{label}: internal stop codon detected")
    return "".join(aa_chars)


def parse_fasta(path: Path) -> Dict[str, str]:
    raw = _read_bytes_lf(path).decode("utf-8")
    seqs: Dict[str, List[str]] = {}
    cur: Optional[str] = None
    for line in raw.splitlines():
        st = line.strip()
        if not st:
            continue
        if st.startswith(">"):
            cur = st[1:].split()[0]
            require(cur not in seqs, f"Duplicate FASTA header {cur} in {path}")
            seqs[cur] = []
        else:
            require(cur is not None, f"FASTA sequence before header in {path}")
            seqs[cur].append(st.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def verify_frozen_pins(repo_root: Path) -> Dict[str, Any]:
    pins: Dict[str, Dict[str, Any]] = {}
    mismatches: List[str] = []
    for rel, expected in sorted(FROZEN_SHA256_PINS.items()):
        p = repo_root / rel
        if not p.is_file():
            mismatches.append(f"MISSING:{rel}")
            pins[rel] = {"expected_sha256": expected, "actual_sha256": None, "match": False}
            continue
        actual = _sha256_file(p)
        ok = actual == expected
        if not ok:
            mismatches.append(f"DRIFT:{rel}:{actual}!={expected}")
        pins[rel] = {"expected_sha256": expected, "actual_sha256": actual, "match": ok}
    return {"all_frozen_pins_verified": len(mismatches) == 0, "mismatches": mismatches, "pins": pins}


def _check_site_in_protein(
    construct: str,
    prot: str,
    site_label: str,
    motif: str,
    center_offset: int,
    expected_present: bool,
    expected_aa: Optional[int],
    cds_dna: Optional[str],
    cds_itr_start_1based: Optional[int],
    expected_codon: Optional[str],
    pmid: Optional[str],
    kinase_axis: str,
) -> Dict[str, Any]:
    idx = prot.find(motif)
    present = idx != -1
    require(
        present == expected_present,
        f"{construct} {site_label}: expected present={expected_present}, got {present}",
    )
    aa_pos: Optional[int] = None
    residue: Optional[str] = None
    codon: Optional[str] = None
    itr_nt_span: Optional[str] = None
    if present:
        aa_pos = idx + center_offset + 1
        residue = prot[aa_pos - 1]
        if expected_aa is not None:
            require(aa_pos == expected_aa, f"{construct} {site_label}: expected aa {expected_aa}, got {aa_pos}")
        if cds_dna is not None:
            codon = cds_dna[(aa_pos - 1) * 3 : aa_pos * 3]
            if expected_codon is not None:
                require(codon == expected_codon, f"{construct} {site_label}: expected codon {expected_codon}, got {codon}")
            if cds_itr_start_1based is not None:
                nt_s = cds_itr_start_1based + (aa_pos - 1) * 3
                itr_nt_span = f"{nt_s}..{nt_s + 2}"
    return {
        "construct": construct,
        "site": site_label,
        "motif": motif,
        "present": present,
        "aa_pos": aa_pos,
        "residue": residue,
        "codon": codon,
        "itr_nt_1based": itr_nt_span,
        "kinase_axis": kinase_axis,
        "pmid": pmid,
    }


def audit_locked_switch_dna_and_proteins(repo_root: Path) -> Dict[str, Any]:
    ws3_path = repo_root / "data" / "extracted" / "ws3_public_section9p1_metadata.json"
    v090_path = repo_root / "data" / "constructs" / "islet1_v090_repaired_safecell_minifh_d1bk2_v0.9.0.fasta"
    scen_a_path = repo_root / "data" / "constructs" / "islet1_scenario_a_constructs_v0.7.0.fasta"
    ws3 = _load_json_strict(ws3_path)
    donors = ws3["locked_donors_7_plus_1_backup"]
    v090 = parse_fasta(v090_path)
    scen_a = parse_fasta(scen_a_path)

    donor_cds_specs = [
        ("OSH1_Switch1", "ICASP8_1131_SYN"),
        ("OSH2_Switch2_C_Cterm", "REVCASP3_ERT2_CTERM_1794_SYN"),
        ("OSH2_Switch2_D_Cterm_DEVDGGSP", "REVCASP3_DEVDGGSP_ERT2_CTERM_1818_SYN"),
        ("OSH2_DivGuard_ONullOnly", "FCY1_FUR1_1122_SYN"),
    ]
    translated: Dict[str, Tuple[str, str, int, str]] = {}
    protein_digests: Dict[str, Dict[str, Any]] = {}

    for donor_id, part_name in donor_cds_specs:
        d = donors[donor_id]
        dna = str(d["full_itr_to_itr_dna"])
        require(_sha256_bytes(dna.encode("ascii")) == str(d["itr_sha256"]), f"{donor_id} ITR SHA-256 mismatch")
        matches = [p for p in d["part_layout"] if str(p["part"]) == part_name]
        require(len(matches) == 1, f"{donor_id}: expected 1 part {part_name}")
        part = matches[0]
        s1 = int(part["start_1based"])
        e1 = int(part["end_1based"])
        cds = dna[s1 - 1 : e1]
        prot = translate_cds_strict(cds, f"{donor_id}.{part_name}")
        sha = _sha256_bytes(prot.encode("ascii"))
        exp_len, exp_sha = EXPECTED_SWITCH_PROTEIN_SHA256[donor_id]
        require(len(prot) == exp_len, f"{donor_id}: expected {exp_len} aa, got {len(prot)}")
        require(sha == exp_sha, f"{donor_id}: protein SHA-256 drift {sha} != {exp_sha}")
        translated[donor_id] = (prot, cds, s1, str(d["promoter"]))
        protein_digests[donor_id] = {
            "source": "ws3_public_section9p1_metadata.json (DNA->AA)",
            "part_name": part_name,
            "promoter": str(d["promoter"]),
            "locus": str(d["locus"]),
            "cds_bp": len(cds),
            "aa_len": len(prot),
            "aa_sha256": sha,
        }

    # Governed Design A v0.8.0 AAVS1::iCasp9 (396 aa = true linker SGGGSG [6 aa] vs V090 395 aa SGGGS [5 aa] upstream of CASP9 Gly135)
    require(DESIGN_A_ICASP9_FASTA_HEADER in scen_a, f"Missing {DESIGN_A_ICASP9_FASTA_HEADER} in Scenario A FASTA")
    da_dna_full = scen_a[DESIGN_A_ICASP9_FASTA_HEADER]
    da_s0, da_e0 = DESIGN_A_ICASP9_CDS_SLICE
    da_cds = da_dna_full[da_s0:da_e0]
    da_prot = translate_cds_strict(da_cds, "Design_A_v080_AAVS1_iCasp9_396aa")
    da_sha = _sha256_bytes(da_prot.encode("ascii"))
    exp_da_len, exp_da_sha = EXPECTED_SWITCH_PROTEIN_SHA256["Design_A_v080_AAVS1_iCasp9_396aa"]
    require(len(da_prot) == exp_da_len and da_sha == exp_da_sha, f"Design A iCasp9 length/SHA mismatch: {len(da_prot)} {da_sha}")
    protein_digests["Design_A_v080_AAVS1_iCasp9_396aa"] = {
        "source": "islet1_scenario_a_constructs_v0.7.0.fasta (DNA->AA)",
        "fasta_record": DESIGN_A_ICASP9_FASTA_HEADER,
        "cds_0based_slice": list(DESIGN_A_ICASP9_CDS_SLICE),
        "cds_bp": len(da_cds),
        "aa_len": len(da_prot),
        "aa_sha256": da_sha,
        "linker_sequence_design_a_v080": "SGGGSG",
        "linker_sequence_v090": "SGGGS",
        "linker_difference_vs_v090": "+1 Gly insertion at aa 114 immediately upstream of CASP9 Gly135 (true linker SGGGSG [6 aa] in Design A v0.8.0 vs SGGGS [5 aa] in V090 TBP::iCasp9; the following Gly is P55211 Gly135), shifting all delta-CARD CASP9 coordinates by +1 aa",
    }

    for vkey in ("V090_PROT_ICASP9_WT_395aa", "V090_PROT_ICASP8_WT_CAT_376aa", "V090_PROT_HSV1_TK_376aa", "V090_PROT_SERPINB9_WT_376aa"):
        require(vkey in v090, f"Missing {vkey} in V090 FASTA")
        prot = v090[vkey]
        sha = _sha256_bytes(prot.encode("ascii"))
        exp_len, exp_sha = EXPECTED_SWITCH_PROTEIN_SHA256[vkey]
        require(len(prot) == exp_len and sha == exp_sha, f"{vkey}: length/SHA mismatch")
        protein_digests[vkey] = {
            "source": "islet1_v090_repaired_safecell_minifh_d1bk2_v0.9.0.fasta",
            "aa_len": len(prot),
            "aa_sha256": sha,
        }

    require(
        translated["OSH1_Switch1"][0] == v090["V090_PROT_ICASP8_WT_CAT_376aa"],
        "OSH1_Switch1 DNA translation does not match V090_PROT_ICASP8_WT_CAT_376aa",
    )
    require(
        da_prot[:113] == v090["V090_PROT_ICASP9_WT_395aa"][:113]
        and da_prot[108:114] == "SGGGSG"
        and da_prot[114:120] == "GFGDVG"
        and v090["V090_PROT_ICASP9_WT_395aa"][108:113] == "SGGGS"
        and v090["V090_PROT_ICASP9_WT_395aa"][113:119] == "GFGDVG"
        and da_prot[114:] == v090["V090_PROT_ICASP9_WT_395aa"][113:],
        "Design A 396-aa iCasp9 did not match expected SGGGSG vs V090 SGGGS linker offset upstream of CASP9 Gly135",
    )

    checks: List[Dict[str, Any]] = []

    # 1. OSH1_Switch1 (DNA-translated iCasp8 = FKBP12(F36V)-SGGGS-Q14790[217..479])
    ic8_prot, ic8_cds, ic8_s1, _ = translated["OSH1_Switch1"]
    for slabel, motif, off, pres, exp_aa, exp_cod, pmid, kax in [
        ("CASP8_S211", "MTISDSPRE", 4, False, None, None, None, "Truncated by delta-DED (Q14790[1..216] deleted)"),
        ("CASP8_S219", "SESQTLDKV", 2, True, 116, None, None, "Exploratory / unverified retained Q14790-1 S219 at N-terminal junction"),
        ("CASP8_T263", "DRNGTHLDA", 4, True, 160, "ACT", "21183680", "RSK2 -> Ub/degradation (primary human/cell-line procaspase-8)"),
        ("CASP8_S305", "LMDHSNMDC", 4, True, 202, "TCC", "24484936", "PLK1 mitotic procaspase-8 regulation (chimera polarity unmeasured)"),
        ("CASP8_S347", "LKCPSLAGK", 4, True, 244, "AGC", "14970175", "p38-MAPK direct inhibition in primary human neutrophils (Q14790-4 S364)"),
        ("CASP8_S387", "MDLSSPQTR", 4, True, 284, "TCT", "20937773", "CDK1 mitotic procaspase-8 phosphorylation (priming for PLK1)"),
        ("FKBP12_S9", "VETISPGDG", 4, True, 9, None, None, "Exploratory / unverified structural context"),
        ("FKBP12_S78", "KLTISPDYA", 4, True, 78, None, None, "Exploratory / unverified structural context"),
        ("FKBP12_T86", "AYGATGHPG", 4, True, 86, None, None, "Exploratory / unverified structural context"),
    ]:
        checks.append(_check_site_in_protein("OSH1_Switch1(iCasp8)", ic8_prot, slabel, motif, off, pres, exp_aa, ic8_cds, ic8_s1, exp_cod, pmid, kax))

    # 2A. Governed Design A v0.8.0 AAVS1::iCasp9 (396 aa; CASP9 S183=163, S195=175, S196=176, T301=281)
    for slabel, motif, off, pres, exp_aa, exp_cod, pmid, kax in [
        ("CASP9_T125", "LRPETPRPV", 4, False, None, None, None, "Truncated by delta-CARD (1..134)"),
        ("CASP9_S183", "TRTGSNIDC", 4, True, 163, "AGC", "29352269", "PKA site conserved across Human/Mouse/Dog (PMID:29352269 separates biochemical phosphorylation from functional inhibition; 1NW9 hydrogen-bond-compatible heavy-atom contacts Asn167.ND2 2.64A & Arg180.NH2 2.76A)"),
        ("CASP9_S195", "RRRFSSLHF", 4, True, 175, "AGC", "15703181", "Human PKA biochemical phosphorylation site reported by Martin et al. 2005 (PMID:15703181); Serrano & Hardy 2018 (PMID:29352269) distinguish biochemical phosphorylation from functional inhibition; PDB 1JXQ REMARK 999 SER195 maps to canonical S196"),
        ("CASP9_S196", "RRFSSLHFM", 4, True, 176, "AGC", "9812896", "AKT human-specific inhibition (PMID:9812896, PMID:10529400)"),
        ("CASP9_T301", "EVASTSPED", 4, True, 281, "ACC", None, "Exploratory / unverified catalytic motif"),
        ("FKBP12_S9", "VETISPGDG", 4, True, 9, "AGC", None, "Exploratory / unverified structural context"),
        ("FKBP12_S78", "KLTISPDYA", 4, True, 78, "AGC", None, "Exploratory / unverified structural context"),
        ("FKBP12_T86", "AYGATGHPG", 4, True, 86, "ACC", None, "Exploratory / unverified structural context"),
    ]:
        checks.append(_check_site_in_protein("Design_A_v080_AAVS1_iCasp9_396aa", da_prot, slabel, motif, off, pres, exp_aa, da_cds, da_s0 + 1, exp_cod, pmid, kax))

    # 2B. V090 TBP::iCasp9 (395 aa used in Designs B/X/Y/Z/Open-M; CASP9 S183=162, S195=174, S196=175, T301=280)
    ic9_prot = v090["V090_PROT_ICASP9_WT_395aa"]
    for slabel, motif, off, pres, exp_aa, pmid, kax in [
        ("CASP9_T125", "LRPETPRPV", 4, False, None, None, "Truncated by delta-CARD (1..134)"),
        ("CASP9_S183", "TRTGSNIDC", 4, True, 162, "29352269", "PKA site conserved across Human/Mouse/Dog (PMID:29352269 separates biochemical phosphorylation from functional inhibition; 1NW9 hydrogen-bond-compatible heavy-atom contacts Asn167.ND2 2.64A & Arg180.NH2 2.76A)"),
        ("CASP9_S195", "RRRFSSLHF", 4, True, 174, "15703181", "Human PKA biochemical phosphorylation site reported by Martin et al. 2005 (PMID:15703181); Serrano & Hardy 2018 (PMID:29352269) distinguish biochemical phosphorylation from functional inhibition; PDB 1JXQ REMARK 999 SER195 maps to canonical S196"),
        ("CASP9_S196", "RRFSSLHFM", 4, True, 175, "9812896", "AKT human-specific inhibition (PMID:9812896, PMID:10529400)"),
        ("CASP9_T301", "EVASTSPED", 4, True, 280, None, "Exploratory / unverified catalytic motif"),
        ("FKBP12_S9", "VETISPGDG", 4, True, 9, None, "Exploratory / unverified structural context"),
        ("FKBP12_S78", "KLTISPDYA", 4, True, 78, None, "Exploratory / unverified structural context"),
        ("FKBP12_T86", "AYGATGHPG", 4, True, 86, None, "Exploratory / unverified structural context"),
    ]:
        checks.append(_check_site_in_protein("V090_PROT_ICASP9_WT_395aa", ic9_prot, slabel, motif, off, pres, exp_aa, None, None, None, pmid, kax))

    # 3. Both OpenSwitch-2 co-leads (Switch2_C 597aa & Switch2_D 605aa, +8aa shift; ERT2 = ESR1[282..595] delta-AF1/DBD)
    for donor_id, shift in (("OSH2_Switch2_C_Cterm", 0), ("OSH2_Switch2_D_Cterm_DEVDGGSP", 8)):
        sw_prot, sw_cds, sw_s1, _ = translated[donor_id]
        for slabel, motif, off, pres, base_aa, exp_cod, pmid, kax in [
            ("CASP3_S29", "ESMDSGISL", 4, True, 132, None, None, "Exploratory / unverified prodomain S29"),
            ("CASP3_S32", "DSGISLDNS", 4, True, 135, None, None, "Exploratory / unverified prodomain S32"),
            ("CASP3_S150", "DRCRSLTGK", 4, True, 253, "AGT", "14970175", "p38-MAPK inhibition (PMID:14970175; PMID:29414778 reduces activity)"),
            ("CASP3_T174_S176_WT", "IETDSGVDD", 4, False, None, None, "23599180", "Split by circular permutation (GIETD-SGGGS)"),
            ("ESR1_S305", "SKKNSLALS", 4, True, 307, "AGC", "28306507", "IKKbeta/PKA/PAK1 full-length breast-cancer ERalpha site (delta-AF1/DBD ERT2 basal-leak/kill-shift hypothesis unmeasured; review PMID:30659843)"),
            ("ESR1_T311", "ALSLTADQM", 4, True, 313, "ACG", "12138194", "p38-MAPK pathway-mediated ERalpha nuclear-localization site (PMID:12138194 considers direct p38 phosphorylation unlikely; preserves ligand binding)"),
            ("ESR1_S341", "FSEASMMGL", 4, True, 343, "TCG", None, "Exploratory / unverified ERalpha LBD S341 (9.97A SER341.OG -> OHT600.C19 in 3ERT)"),
            ("ESR1_S559", "RGGASVEET", 4, True, 561, "TCC", None, "Exploratory / unverified ERalpha F-domain S559 (outside 3ERT crystallized construct DBREF 294..554)"),
        ]:
            exp_aa = (base_aa + shift) if base_aa is not None else None
            checks.append(_check_site_in_protein(donor_id, sw_prot, slabel, motif, off, pres, exp_aa, sw_cds, sw_s1, exp_cod, pmid, kax))

    # 4. Motif-distinct non-human dividing-cell prodrug backups (FCY1::FUR1 and HSV1-TK)
    human_switch_motifs = ("DRCRSLTGK", "LKCPSLAGK", "SKKNSLALS", "RRFSSLHFM", "TRTGSNIDC", "LMDHSNMDC", "DRNGTHLDA")
    for orth_name, orth_prot in [
        ("OSH2_DivGuard_ONullOnly(FCY1::FUR1)", translated["OSH2_DivGuard_ONullOnly"][0]),
        ("V090_PROT_HSV1_TK_376aa", v090["V090_PROT_HSV1_TK_376aa"]),
    ]:
        hits = [m for m in human_switch_motifs if m in orth_prot]
        require(len(hits) == 0, f"{orth_name}: unexpected human caspase/ESR1 motif hit {hits}")
        checks.append({
            "construct": orth_name,
            "site": "MOTIF_ABSENCE_ZERO_7_HUMAN_CASP_ESR1_MOTIFS",
            "motif": "7_HUMAN_SWITCH_MOTIFS",
            "present": False,
            "aa_pos": None,
            "residue": None,
            "codon": None,
            "itr_nt_1based": None,
            "kinase_axis": "Distinct non-human dividing-cell prodrug chemistry lacking the 7 listed human caspase/ESR1 motifs (functional kinase independence unmeasured; CDK1-dividing cells only)",
            "pmid": None,
        })

    return {
        "protein_digests": protein_digests,
        "total_construct_site_checks": len(checks),
        "osh1_switch1_matches_v090_icasp8_aa_100pct": True,
        "design_a_396aa_matches_v090_395aa_plus_1gly_linker": True,
        "checks": checks,
    }


def audit_12_design_kinase_orthogonality_matrix(repo_root: Path) -> Dict[str, Any]:
    reg_path = repo_root / "data" / "protocols" / "blueprint_spec_registry.json"
    ws3_path = repo_root / "data" / "extracted" / "ws3_public_section9p1_metadata.json"
    reg_sha256 = _sha256_file(reg_path)
    reg = _load_json_strict(reg_path)
    ws3 = _load_json_strict(ws3_path)
    donors = ws3["locked_donors_7_plus_1_backup"]
    dc = reg["design_catalog"]
    seen_objs: Dict[str, Mapping[str, Any]] = {}
    for bucket_items in (
        dc["reference_track"]["core_3"],
        dc["reference_track"]["staged_3"],
        dc["open_track"]["core_public_families"],
        dc["open_track"]["track2_v2_staged_followons"],
    ):
        for item in bucket_items:
            cid = str(item.get("canonical_id") or item.get("id"))
            seen_objs[cid] = item

    for arm in ALL_12_ARMS:
        require(arm in seen_objs, f"Missing arm {arm} in blueprint_spec_registry.json")

    matrix: List[Dict[str, Any]] = []
    double_common_mode_arms: List[str] = []
    motif_distinct_dividing_backup_arms: List[str] = []

    for arm in ALL_12_ARMS:
        obj = seen_objs[arm]
        sw_text = str(obj.get("safety_switch", ""))
        occ = obj.get("diploid_occupancy") if isinstance(obj.get("diploid_occupancy"), Mapping) else {}
        decl = [str(x) for x in (obj.get("declared_constructs") or [])]

        has_icasp9 = "iCasp9" in sw_text
        has_hsvtk = "HSV-TK" in sw_text
        has_osh1_sw1 = ("OSH1_Switch1" in sw_text) or (occ.get("OSH-1a") == "OSH1_Switch1") or ("OSH1_Switch1" in decl)
        has_osh2_sw2 = ("OSH2_Switch2" in sw_text) or str(occ.get("OSH-2a", "")).startswith("OSH2_Switch2") or any(x.startswith("OSH2_Switch2") for x in decl)
        has_divguard = ("OSH2_DivGuard_ONullOnly" in sw_text) or (occ.get("OSH-2b") == "OSH2_DivGuard_ONullOnly") or ("OSH2_DivGuard_ONullOnly" in decl)
        has_actb_icasp8 = "ACTB::iCasp8" in sw_text

        shared_pgk1 = bool(
            has_osh1_sw1
            and has_osh2_sw2
            and donors["OSH1_Switch1"]["promoter"] == "PGK1_300"
            and donors["OSH2_Switch2_C_Cterm"]["promoter"] == "PGK1_300"
            and donors["OSH2_Switch2_D_Cterm_DEVDGGSP"]["promoter"] == "PGK1_300"
        )
        shared_p38_hyp = bool(has_osh1_sw1 and has_osh2_sw2)
        has_motif_distinct_backup = bool(has_hsvtk or has_divguard)

        layers: List[str] = []
        vulns: List[str] = []
        if has_icasp9:
            if arm == "A":
                layers.append("Design_A_v080_AAVS1::iCasp9(396aa:S183=163,S195=175,S196=176)")
            else:
                layers.append("V090_TBP::iCasp9(395aa:S183=162,S195=174,S196=175)")
            vulns.extend(["AKT(CASP9_S196_human_specific)", "PKA(CASP9_S183_conserved;S195_human_biochemical_PMID15703181)"])
        if has_actb_icasp8:
            layers.append("ACTB::iCasp8")
            vulns.extend(["p38-MAPK(CASP8_S347)", "RSK2(CASP8_T263)", "CDK1/PLK1(CASP8_S387/S305)"])
        if has_osh1_sw1:
            layers.append("OSH1_Switch1(PGK1_300::iCasp8)")
        if has_osh2_sw2:
            layers.append("OSH2_Switch2(PGK1_300::revCasp3-ERT2)")
        if shared_p38_hyp:
            vulns.extend(["p38-MAPK_shared_motif_hypothesis(CASP8_S347+CASP3_S150)", "IKKbeta/PKA/PAK1_hypothesis(ESR1_S305)", "CDK1/PLK1(CASP8_S387/S305)"])
        if has_hsvtk:
            layers.append("CDK1::HSV-TK(dividing_cell_only)")
        if has_divguard:
            layers.append("OSH2_DivGuard(CDK1_300::FCY1::FUR1;dividing_cell_only)")

        require(len(layers) >= 1, f"Arm {arm}: failed to parse any safety switch from live registry")
        row: Dict[str, Any] = {
            "arm": arm,
            "registry_safety_switch_raw": sw_text if sw_text else f"diploid_occupancy:{dict(occ)}",
            "switch_layers": layers,
            "shared_pgk1_promoter_verified_iip0080": shared_pgk1,
            "shared_p38_motif_hypothesis": shared_p38_hyp,
            "paired_failure_correlation_measured": False,
            "primary_kinase_hypotheses": vulns,
            "has_motif_distinct_dividing_cell_backup": has_motif_distinct_backup,
            "backup_functional_kinase_independence_measured": False,
            "harmine_pka_research_flag": bool(has_icasp9 or has_osh2_sw2),
            "metformin_engineered_pdl1_research_flag": arm in ENGINEERED_PDL1_ARMS,
            "endogenous_islet_pdl1_metformin_effect_tested": False,
        }
        if has_hsvtk:
            row["motif_distinct_dividing_backup_layer"] = "CDK1::HSV-TK (dividing-cell viral nucleoside kinase; 0/7 human caspase/ESR1 motifs; functional independence unmeasured)"
        elif has_divguard:
            row["motif_distinct_dividing_backup_layer"] = "CDK1_300::FCY1::FUR1 (dividing-cell yeast 5-FC prodrug; 0/7 human caspase/ESR1 motifs; functional independence unmeasured)"

        if shared_pgk1 and shared_p38_hyp:
            double_common_mode_arms.append(arm)
        if has_motif_distinct_backup:
            motif_distinct_dividing_backup_arms.append(arm)
        matrix.append(row)

    return {
        "blueprint_spec_registry_sha256": reg_sha256,
        "total_designs_audited": len(matrix),
        "evidence_status": "SEQUENCE_AND_ARCHITECTURE_VERIFIED_FUNCTIONAL_CORRELATION_UNMEASURED",
        "double_common_mode_hypothesis_pgk1_plus_p38_arms": double_common_mode_arms,
        "double_common_mode_hypothesis_without_dividing_backup": [a for a in double_common_mode_arms if a not in motif_distinct_dividing_backup_arms],
        "motif_distinct_dividing_cell_backup_arms": motif_distinct_dividing_backup_arms,
        "harmine_pka_research_flagged_arms": [r["arm"] for r in matrix if r["harmine_pka_research_flag"]],
        "metformin_engineered_pdl1_research_flagged_arms": [r["arm"] for r in matrix if r["metformin_engineered_pdl1_research_flag"]],
        "matrix": matrix,
    }


def _parse_pdb_structure(pdb_path: Path) -> Dict[str, Any]:
    atoms: List[Tuple[str, str, int, str, str, float, float, float]] = []
    remark465: List[Tuple[str, int, str]] = []
    dbref_ranges: Dict[str, Tuple[int, int]] = {}
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            rec_type = line[:6].strip()
            chain = line[21].strip()
            resseq = int(line[22:26].strip())
            resname = line[17:20].strip()
            atom_name = line[12:16].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            atoms.append((rec_type, chain, resseq, resname, atom_name, x, y, z))
        elif line.startswith("REMARK 465"):
            parts = line[10:].split()
            if len(parts) == 3 and parts[2].lstrip("-").isdigit():
                remark465.append((parts[1], int(parts[2]), parts[0]))
            elif len(parts) == 4 and parts[0].isdigit() and parts[3].lstrip("-").isdigit():
                remark465.append((parts[2], int(parts[3]), parts[1]))
        elif line.startswith("DBREF "):
            ch = line[12].strip()
            sb = int(line[14:18].strip())
            se = int(line[20:24].strip())
            dbref_ranges[ch] = (sb, se)
    return {"atoms": atoms, "remark465": remark465, "dbref_ranges": dbref_ranges}


def verify_pdb_geometry_on_disk(pdb_dir: Path) -> Dict[str, Any]:
    """Live disk verification of all 12 pinned RCSB PDB checks (SHA-256, resname, nearest atom, REMARK 465, DBREF)."""
    require(pdb_dir.is_dir(), f"PDB directory not found: {pdb_dir}")
    parsed_cache: Dict[str, Dict[str, Any]] = {}
    checked: List[Dict[str, Any]] = []
    for spec in PINNED_PDB_GEOMETRY:
        pdb_id = str(spec["pdb_id"])
        p = pdb_dir / f"{pdb_id}.pdb"
        require(p.is_file(), f"Missing PDB file {p}")
        actual_sha = _sha256_file(p)
        require(actual_sha == spec["pdb_sha256"], f"{p.name}: SHA-256 mismatch {actual_sha}")
        if pdb_id not in parsed_cache:
            parsed_cache[pdb_id] = _parse_pdb_structure(p)
        parsed = parsed_cache[pdb_id]
        atoms = parsed["atoms"]
        kind = str(spec["check_kind"])
        if kind == "REMARK_465_UNRESOLVED":
            found_atom = [a for a in atoms if a[0] == "ATOM" and a[1] == spec["chain"] and a[2] == spec["resseq"]]
            in_r465 = (spec["chain"], spec["resseq"], spec["resname"]) in parsed["remark465"]
            require(len(found_atom) == 0 and in_r465, f"{pdb_id} {spec['site']}: expected absent from ATOM and listed in REMARK 465")
            checked.append({"pdb_id": pdb_id, "site": spec["site"], "status": spec["status"], "verified": True})
        elif kind == "OUTSIDE_DBREF_CONSTRUCT":
            found_atom = [a for a in atoms if a[0] == "ATOM" and a[1] == spec["chain"] and a[2] == spec["resseq"]]
            in_r465 = (spec["chain"], spec["resseq"], spec["resname"]) in parsed["remark465"]
            rng = parsed["dbref_ranges"].get(spec["chain"])
            require(rng is not None, f"{pdb_id}: missing DBREF range for chain {spec['chain']}")
            sb, se = rng
            outside = not (sb <= int(spec["resseq"]) <= se)
            require(len(found_atom) == 0 and (not in_r465) and outside, f"{pdb_id} {spec['site']}: expected outside DBREF {sb}..{se}")
            checked.append({"pdb_id": pdb_id, "site": spec["site"], "dbref_range": [sb, se], "status": spec["status"], "verified": True})
        else:
            src = [
                a for a in atoms
                if a[0] == "ATOM" and a[1] == spec["chain"] and a[2] == spec["resseq"] and a[3] == spec["resname"] and a[4] == spec["atom"]
            ]
            tgt = [
                a for a in atoms
                if a[0] == spec["ref_record_type"] and a[1] == spec["chain"] and a[2] == spec["ref_resseq"] and a[3] == spec["ref_resname"]
            ]
            require(
                len(src) >= 1 and len(tgt) >= 1,
                f"{pdb_id} {spec['site']}: missing expected resname/atoms ({spec['resname']}{spec['resseq']}.{spec['atom']} -> {spec['ref_resname']}{spec['ref_resseq']})",
            )
            sx, sy, sz = src[0][5], src[0][6], src[0][7]
            dists = sorted(
                (math.sqrt((sx - tx) ** 2 + (sy - ty) ** 2 + (sz - tz) ** 2), an)
                for _, _, _, _, an, tx, ty, tz in tgt
            )
            min_d, nearest_atom = dists[0]
            require(
                abs(min_d - float(spec["expected_min_dist_A"])) <= float(spec["max_tol_A"]),
                f"{pdb_id} {spec['site']}: distance {min_d:.2f} != expected {spec['expected_min_dist_A']}",
            )
            require(
                nearest_atom == spec["expected_nearest_ref_atom"],
                f"{pdb_id} {spec['site']}: nearest atom {nearest_atom} != expected {spec['expected_nearest_ref_atom']}",
            )
            checked.append({
                "pdb_id": pdb_id,
                "site": spec["site"],
                "recomputed_min_dist_A": round(min_d, 2),
                "nearest_ref_atom": nearest_atom,
                "verified": True,
            })
    return {"live_pdb_checks_passed": len(checked), "checks": checked}


def _drug_matches(med_list: Sequence[str], synonym_tokens: Sequence[str]) -> bool:
    for raw in med_list:
        norm = re.sub(r"[^a-z0-9]+", " ", raw.lower()).strip()
        toks = set(norm.split())
        if any(s in toks or s in norm for s in synonym_tokens):
            return True
    return False


def _product_compatible_mutants(product_spec: Mapping[str, Any]) -> Tuple[str, ...]:
    allowed: List[str] = ["NONE"]
    if product_spec.get("has_icasp9"):
        allowed.extend(["iCasp9-S196A", "iCasp9-S183A"])
    if product_spec.get("has_icasp8"):
        allowed.extend(["iCasp8-S305A", "iCasp8-S347A"])
    if product_spec.get("has_openswitch2"):
        allowed.extend(["OpenSwitch-2[ESR1-S305A]", "OpenSwitch-2[CASP3-S150A]"])
    return tuple(allowed)


def _is_canonical_hla_allele_list(val: Any, pattern: re.Pattern[str]) -> bool:
    return (
        isinstance(val, list)
        and len(val) > 0
        and all(isinstance(x, str) and pattern.match(x) is not None for x in val)
    )


def evaluate_stressed_switch_record(record: Mapping[str, Any]) -> Dict[str, Any]:
    """
    Fail-closed read-only shadow diagnostic evaluator for IIP-0082 / GY-044.
    Enforces a pinned supported (arm_id, product_version) registry matched to
    committed 4cb3f55, bank/clone & per-layer construct/specimen binding (plus
    paired specimen binding on dual-switch arms), explicit source-protein
    attribution or typed inapplicability on CASP9_pS196 and ESR1_pS305,
    blank-entry rejection and bound clearance evidence on concomitant_medications,
    identity/evidence-bound qualifying stress failures, canonical HLA allele
    coverage checks (including retained HLA-C subset verification), and
    non-auto-retiring warning disposition pending independent evidence review.
    Always returns release_authorizing = False and live_odds_delta_pp = 0.0.
    """
    reasons: List[str] = []
    if not isinstance(record, Mapping):
        return {
            "schema_version": SCHEMA_VERSION,
            "decision_id": DECISION_ID,
            "contribution_id": CONTRIBUTION_ID,
            "graveyard_card_id": GRAVEYARD_CARD_ID,
            "release_authorizing": False,
            "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
            "live_odds_delta_pp": 0.0,
            "verdict": "REJECT_INVALID_SCHEMA",
            "reasons": ["Record must be a JSON object"],
        }

    arm = record.get("arm_id")
    arm_valid = isinstance(arm, str) and arm == arm.strip() and arm in ALL_12_ARMS
    if not arm_valid:
        reasons.append(f"INVALID_ARM_ID:{arm!r}")

    product_version = record.get("product_version")
    pv_valid_str = isinstance(product_version, str) and len(product_version.strip()) > 0 and product_version == product_version.strip()
    if not pv_valid_str:
        reasons.append("MISSING_OR_UNNORMALIZED_PRODUCT_VERSION")

    product_spec: Optional[Dict[str, Any]] = None
    if arm_valid and pv_valid_str:
        product_spec = SUPPORTED_KW_A_PRODUCTS.get((str(arm), str(product_version)))
        if product_spec is None:
            reasons.append(f"UNSUPPORTED_PRODUCT_VERSION:{arm}:{product_version}")

    bank_or_clone_id = record.get("bank_or_clone_id")
    if not _is_nonempty_str(bank_or_clone_id):
        reasons.append("MISSING_BANK_OR_CLONE_ID")

    req_layers: Tuple[str, ...] = tuple(product_spec["layers"]) if product_spec is not None else ()
    allowed_constructs_map: Mapping[str, Tuple[str, ...]] = product_spec["allowed_constructs"] if product_spec is not None else {}
    mhc1_tier = str(product_spec["mhc1_tier"]) if product_spec is not None else "UNSUPPORTED_PRODUCT_SCOPE"
    is_dual_switch = len(req_layers) > 1
    paired_specimen_id = record.get("paired_specimen_id")
    if is_dual_switch and not _is_nonempty_str(paired_specimen_id):
        reasons.append("MISSING_PAIRED_SPECIMEN_ID_FOR_DUAL_SWITCH_ARM")

    conditions = record.get("conditions")
    if not isinstance(conditions, Mapping):
        reasons.append("MISSING_CONDITIONS_MAP")
        conditions = {}

    resting_kills: Dict[str, float] = {}
    cond_a = conditions.get("A_resting")
    if isinstance(cond_a, Mapping) and isinstance(cond_a.get("switch_layer_results"), Mapping):
        for layer_id in req_layers:
            ldata = cond_a["switch_layer_results"].get(layer_id)
            if isinstance(ldata, Mapping) and _is_finite_real(ldata.get("kill_log10")) and float(ldata["kill_log10"]) >= 0.0:
                resting_kills[layer_id] = float(ldata["kill_log10"])

    triggered_backups: List[str] = []
    evaluated_conditions: List[str] = []
    evaluated_constructs_by_layer: Dict[str, set[str]] = {lid: set() for lid in req_layers}
    bound_specimen_ids: set[str] = set()
    seen_specimen_rows: Dict[str, Tuple[str, str]] = {}
    declared_evidence_references: Dict[str, Any] = {}

    for cname in MANDATORY_4_STRESS_CONDITIONS:
        cdata = conditions.get(cname)
        if not isinstance(cdata, Mapping):
            reasons.append(f"MISSING_CONDITION:{cname}")
            continue
        layer_map = cdata.get("switch_layer_results")
        if not isinstance(layer_map, Mapping):
            reasons.append(f"MISSING_SWITCH_LAYER_RESULTS:{cname}")
            continue
        evaluated_conditions.append(cname)
        for layer_id in req_layers:
            ldata = layer_map.get(layer_id)
            if not isinstance(ldata, Mapping):
                reasons.append(f"MISSING_LAYER_RESULT:{cname}:{layer_id}")
                continue
            spec_id = ldata.get("specimen_id")
            if not _is_nonempty_str(spec_id):
                reasons.append(f"MISSING_LAYER_SPECIMEN_ID:{cname}:{layer_id}")
            else:
                spec_clean = str(spec_id).strip()
                if spec_clean in seen_specimen_rows:
                    prev_c, prev_l = seen_specimen_rows[spec_clean]
                    reasons.append(
                        f"DUPLICATE_SPECIMEN_ID_ACROSS_CONDITION_LAYER_ROWS:{spec_clean}:{cname}:{layer_id}:PREV:{prev_c}:{prev_l}"
                    )
                else:
                    seen_specimen_rows[spec_clean] = (cname, layer_id)
                bound_specimen_ids.add(spec_clean)
            if is_dual_switch and _is_nonempty_str(paired_specimen_id):
                row_pair = ldata.get("paired_specimen_id")
                if row_pair != paired_specimen_id:
                    reasons.append(f"LAYER_PAIRED_SPECIMEN_MISMATCH:{cname}:{layer_id}")
            cid = ldata.get("switch_construct_id")
            allowed_cids = allowed_constructs_map.get(layer_id, ())
            if not isinstance(cid, str) or cid not in allowed_cids:
                reasons.append(f"INVALID_OR_MISSING_SWITCH_CONSTRUCT_ID:{cname}:{layer_id}:{cid!r}")
            else:
                evaluated_constructs_by_layer[layer_id].add(cid)

            kl = ldata.get("kill_log10")
            if not _is_finite_real(kl) or float(kl) < 0.0:
                reasons.append(f"INVALID_KILL_LOG10:{cname}:{layer_id}")
                continue
            kl_f = float(kl)
            lfam = _layer_family(layer_id)
            if kl_f < MIN_ACUTE_BULK_KILL_LOG10:
                reasons.append(f"KILL_BELOW_4LOG10:{cname}:{layer_id}:{kl_f:.3f}")
            if layer_id in resting_kills and cname != "A_resting":
                atten = resting_kills[layer_id] - kl_f
                if atten > MAX_STRESSED_ATTENUATION_LOG10:
                    reasons.append(f"STRESSED_ATTENUATION_GT_0P5_LOG10:{cname}:{layer_id}:{atten:.3f}")
                    if cname == "B_akt_pka":
                        if lfam == "iCasp9":
                            triggered_backups.extend(["iCasp9-S196A", "iCasp9-S183A"])
                        if lfam == "OSH2_Switch2":
                            triggered_backups.append("OpenSwitch-2[ESR1-S305A]")
                    if cname == "C_cytokine_p38_ikkb":
                        if lfam == "OSH2_Switch2":
                            triggered_backups.extend(["OpenSwitch-2[CASP3-S150A]", "OpenSwitch-2[ESR1-S305A]"])
                        if lfam == "iCasp8":
                            triggered_backups.append("iCasp8-S347A")
                    if cname == "D_mitotic_cdk1_plk1" and lfam == "iCasp8":
                        triggered_backups.append("iCasp8-S305A")
            if cname == "C_cytokine_p38_ikkb":
                leak = ldata.get("ligand_free_basal_leak_pct")
                if not _is_finite_real(leak) or float(leak) < 0.0 or float(leak) > 100.0:
                    reasons.append(f"MISSING_OR_INVALID_CONDITION_C_BASAL_LEAK_PCT:{layer_id}")
                elif float(leak) > MAX_CONDITION_C_BASAL_LEAK_PCT:
                    reasons.append(f"CONDITION_C_BASAL_LEAK_GT_2PCT:{layer_id}:{float(leak):.3f}")
                    if lfam == "OSH2_Switch2":
                        triggered_backups.append("OpenSwitch-2[ESR1-S305A]")

    for lid, cset in evaluated_constructs_by_layer.items():
        if len(cset) > 1:
            reasons.append(f"INCONSISTENT_SWITCH_CONSTRUCT_ACROSS_CONDITIONS:{lid}:{sorted(cset)}")

    # 8-checkpoint (10-antibody capacity) Stage-0 phospho-panel completeness, condition & aliquot
    # attribution, duplex checks, panel capacity vs. applicable-measurement counting, and strict
    # source-protein resolution / typed inapplicability on CASP9_pS196 and ESR1_pS305.
    # Note: upstream p-p38 checkpoint leaves direct CASP8 S347 / CASP3 S150 occupancy unmeasured
    # until construct-resolved targeted phospho-occupancy is paired with G48-07.
    panel = record.get("phospho_panel_8chk")
    switch_site_attribution: Dict[str, str] = {}
    panel_aliquot_bindings: Dict[str, Dict[str, str]] = {}
    applicable_switch_site_modes: List[str] = []
    applicable_antibodies_measured_count = 0
    inapplicable_checkpoints: List[str] = []
    if not isinstance(panel, Mapping):
        reasons.append("MISSING_PHOSPHO_PANEL_8CHK")
    else:
        def _bind_panel_aliquot(chk_name: str, entry_obj: Mapping[str, Any]) -> None:
            al_id = entry_obj.get("aliquot_id")
            cond_id = entry_obj.get("condition")
            if not _is_nonempty_str(al_id):
                reasons.append(f"MISSING_PHOSPHO_CHECKPOINT_ALIQUOT_ID:{chk_name}")
            if not isinstance(cond_id, str) or cond_id not in MANDATORY_4_STRESS_CONDITIONS:
                reasons.append(f"INVALID_OR_MISSING_PHOSPHO_CHECKPOINT_CONDITION:{chk_name}:{cond_id!r}")
            if _is_nonempty_str(al_id) and isinstance(cond_id, str) and cond_id in MANDATORY_4_STRESS_CONDITIONS:
                panel_aliquot_bindings[chk_name] = {
                    "aliquot_id": str(al_id).strip(),
                    "condition": cond_id,
                }

        for chk in MANDATORY_8_CHECKPOINT_PANEL:
            val = panel.get(chk)
            if chk in SWITCH_SITE_CHECKPOINTS and product_spec is not None:
                carries_tg = bool(product_spec[SWITCH_SITE_CHECKPOINTS[chk]])
                if not carries_tg:
                    if isinstance(val, Mapping) and val.get("status") == "NOT_APPLICABLE_TRANSGENE_ABSENT":
                        switch_site_attribution[chk] = "NOT_APPLICABLE_TRANSGENE_ABSENT"
                        inapplicable_checkpoints.append(chk)
                    elif (
                        isinstance(val, Mapping)
                        and val.get("measured") is True
                        and val.get("signal_attribution_mode") == "ENDOGENOUS_ONLY_NO_TRANSGENE"
                    ):
                        _bind_panel_aliquot(chk, val)
                        switch_site_attribution[chk] = "ENDOGENOUS_ONLY_NO_TRANSGENE"
                        applicable_antibodies_measured_count += 1
                    else:
                        reasons.append(f"INVALID_OR_UNBOUND_INAPPLICABLE_SWITCH_SITE_CHECKPOINT:{chk}")
                    continue
                if not isinstance(val, Mapping) or val.get("measured") is not True:
                    reasons.append(f"UNMEASURED_PHOSPHO_CHECKPOINT:{chk}")
                    continue
                _bind_panel_aliquot(chk, val)
                mode = val.get("signal_attribution_mode")
                if not isinstance(mode, str) or mode not in ALLOWED_SWITCH_SIGNAL_ATTRIBUTION_MODES:
                    reasons.append(f"MISSING_OR_INVALID_SIGNAL_ATTRIBUTION_MODE:{chk}")
                else:
                    switch_site_attribution[chk] = mode
                    applicable_switch_site_modes.append(mode)
                    applicable_antibodies_measured_count += 1
                    if mode != "SOURCE_RESOLVED_CHIMERA_ASSAY":
                        reasons.append(f"UNRESOLVED_SWITCH_SITE_SIGNAL_ATTRIBUTION:{chk}:{mode}")
                continue

            if not isinstance(val, Mapping) or val.get("measured") is not True:
                reasons.append(f"UNMEASURED_PHOSPHO_CHECKPOINT:{chk}")
                continue
            _bind_panel_aliquot(chk, val)
            if chk in DUPLEX_CHECKPOINT_ANTIBODIES:
                ab_map = val.get("antibodies")
                if not isinstance(ab_map, Mapping):
                    reasons.append(f"MISSING_DUPLEX_ANTIBODY_MAP:{chk}")
                else:
                    for sub_ab in DUPLEX_CHECKPOINT_ANTIBODIES[chk]:
                        if ab_map.get(sub_ab) is not True:
                            reasons.append(f"UNMEASURED_DUPLEX_ANTIBODY:{chk}:{sub_ab}")
                        else:
                            applicable_antibodies_measured_count += 1
            else:
                applicable_antibodies_measured_count += 1

    if panel_aliquot_bindings:
        declared_evidence_references["phospho_panel_aliquots"] = panel_aliquot_bindings

    switch_site_occupancy_source_resolved: Optional[bool]
    if product_spec is None:
        switch_site_occupancy_source_resolved = None
    elif not applicable_switch_site_modes:
        switch_site_occupancy_source_resolved = None
    else:
        switch_site_occupancy_source_resolved = all(
            m == "SOURCE_RESOLVED_CHIMERA_ASSAY" for m in applicable_switch_site_modes
        )

    # Mandatory explicit concomitant medication inventory (None/omitted or blank string entry is HOLD)
    meds_raw = record.get("concomitant_medications")
    if meds_raw is None:
        reasons.append("MISSING_CONCOMITANT_MEDICATION_INVENTORY")
        meds: List[str] = []
    elif isinstance(meds_raw, list) and all(isinstance(x, str) for x in meds_raw):
        if any(len(x.strip()) == 0 for x in meds_raw):
            reasons.append("BLANK_CONCOMITANT_MEDICATION_ENTRY")
        meds = [x.strip() for x in meds_raw if x.strip()]
    else:
        reasons.append("INVALID_CONCOMITANT_MEDICATIONS_LIST")
        meds = []

    # Drug-interaction clearance linkage: separately identified drug-assay aliquot linkage
    # (specimen_id within declared bank_or_clone_id / paired_specimen_id) is a declared
    # attestation pending independent evidence review, NOT independently verified physical
    # sample lineage.
    drug_clearances = record.get("drug_interaction_clearances")
    if not isinstance(drug_clearances, Mapping):
        drug_clearances = {}

    any_drug_flag_applicable = False
    any_drug_flag_active = False
    linked_drug_clearances: Dict[str, Any] = {}
    drug_clearance_specimen_ids: set[str] = set()

    if (
        product_spec is not None
        and _drug_matches(meds, HARMINE_SYNONYM_TOKENS)
        and (product_spec["has_icasp9"] or product_spec["has_openswitch2"])
    ):
        any_drug_flag_applicable = True
        h_cleared = drug_clearances.get("harmine_specific_switch_kill_cleared") is True
        h_bind = drug_clearances.get("harmine_clearance_binding")
        h_bound_ok = False
        if h_cleared and isinstance(h_bind, Mapping):
            t_layer = h_bind.get("tested_switch_layer")
            t_cid = h_bind.get("tested_switch_construct_id")
            h_spec_raw = h_bind.get("specimen_id")
            h_spec_clean = str(h_spec_raw).strip() if _is_nonempty_str(h_spec_raw) else ""
            if h_spec_clean and h_spec_clean in bound_specimen_ids:
                reasons.append(f"HARMINE_CLEARANCE_REUSES_ROUTINE_STRESS_SPECIMEN_ID:{h_spec_clean}")
            eval_cids = evaluated_constructs_by_layer.get(t_layer, set()) if isinstance(t_layer, str) else set()
            pair_ok = (not is_dual_switch) or (
                _is_nonempty_str(paired_specimen_id) and h_bind.get("paired_specimen_id") == paired_specimen_id
            )
            if (
                h_bind.get("arm_id") == arm
                and h_bind.get("product_version") == product_version
                and _is_nonempty_str(bank_or_clone_id)
                and h_bind.get("bank_or_clone_id") == bank_or_clone_id
                and pair_ok
                and isinstance(t_layer, str)
                and t_layer in req_layers
                and _layer_family(t_layer) in ("iCasp9", "OSH2_Switch2")
                and isinstance(t_cid, str)
                and len(eval_cids) == 1
                and t_cid in eval_cids
                and bool(h_spec_clean)
                and h_spec_clean not in bound_specimen_ids
                and _is_nonempty_str(h_bind.get("evidence_id"))
            ):
                h_bound_ok = True
                drug_clearance_specimen_ids.add(h_spec_clean)
                h_entry: Dict[str, Any] = {
                    "arm_id": arm,
                    "product_version": product_version,
                    "bank_or_clone_id": str(bank_or_clone_id).strip(),
                    "tested_switch_layer": t_layer,
                    "tested_switch_construct_id": t_cid,
                    "specimen_id": h_spec_clean,
                    "evidence_id": str(h_bind["evidence_id"]).strip(),
                    "review_status": "DECLARED_LINKED_CLEARANCE_PENDING_INDEPENDENT_REVIEW",
                }
                if is_dual_switch:
                    h_entry["paired_specimen_id"] = str(paired_specimen_id).strip()
                linked_drug_clearances["harmine"] = h_entry
        if not h_bound_ok:
            any_drug_flag_active = True
            reasons.append("RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS")
            if h_cleared:
                reasons.append("UNBOUND_HARMINE_CLEARANCE_EVIDENCE")

    if (
        product_spec is not None
        and _drug_matches(meds, METFORMIN_SYNONYM_TOKENS)
        and product_spec["has_engineered_pdl1"]
    ):
        any_drug_flag_applicable = True
        m_cleared = drug_clearances.get("metformin_hypoxic_pdl1_surface_cleared") is True
        m_bind = drug_clearances.get("metformin_clearance_binding")
        m_bound_ok = False
        if m_cleared and isinstance(m_bind, Mapping):
            m_spec_raw = m_bind.get("specimen_id")
            m_spec_clean = str(m_spec_raw).strip() if _is_nonempty_str(m_spec_raw) else ""
            if m_spec_clean and (m_spec_clean in bound_specimen_ids or m_spec_clean in drug_clearance_specimen_ids):
                reasons.append(f"METFORMIN_CLEARANCE_REUSES_ROUTINE_OR_OTHER_SPECIMEN_ID:{m_spec_clean}")
            m_pair_ok = (not is_dual_switch) or (
                _is_nonempty_str(paired_specimen_id) and m_bind.get("paired_specimen_id") == paired_specimen_id
            )
            if (
                m_bind.get("arm_id") == arm
                and m_bind.get("product_version") == product_version
                and _is_nonempty_str(bank_or_clone_id)
                and m_bind.get("bank_or_clone_id") == bank_or_clone_id
                and m_pair_ok
                and m_bind.get("tested_switch_layer") == "engineered_PDL1_surface_axis"
                and bool(m_spec_clean)
                and m_spec_clean not in bound_specimen_ids
                and m_spec_clean not in drug_clearance_specimen_ids
                and _is_nonempty_str(m_bind.get("evidence_id"))
            ):
                m_bound_ok = True
                drug_clearance_specimen_ids.add(m_spec_clean)
                m_entry: Dict[str, Any] = {
                    "arm_id": arm,
                    "product_version": product_version,
                    "bank_or_clone_id": str(bank_or_clone_id).strip(),
                    "tested_switch_layer": "engineered_PDL1_surface_axis",
                    "specimen_id": m_spec_clean,
                    "evidence_id": str(m_bind["evidence_id"]).strip(),
                    "review_status": "DECLARED_LINKED_CLEARANCE_PENDING_INDEPENDENT_REVIEW",
                }
                if is_dual_switch:
                    m_entry["paired_specimen_id"] = str(paired_specimen_id).strip()
                linked_drug_clearances["metformin"] = m_entry
        if not m_bound_ok:
            any_drug_flag_active = True
            reasons.append("RESEARCH_INTERACTION_FLAG_METFORMIN_AMPK_ENGINEERED_PDL1_HYPOTHESIS")
            if m_cleared:
                reasons.append("UNBOUND_METFORMIN_CLEARANCE_EVIDENCE")

    if linked_drug_clearances:
        declared_evidence_references["drug_clearances"] = linked_drug_clearances

    if not any_drug_flag_applicable:
        drug_clearance_review_status = "NOT_APPLICABLE"
    elif any_drug_flag_active:
        drug_clearance_review_status = "FLAG_ACTIVE_UNLINKED_OR_UNCLEARED"
    else:
        drug_clearance_review_status = "DECLARED_LINKED_CLEARANCE_PENDING_INDEPENDENT_REVIEW"

    # Backup mutant compatibility, identity/evidence-bound qualifying failure trigger,
    # and version/comparator/canonical-allele-bound Rule C3 neoepitope screening.
    proposed_mutant = record.get("proposed_backup_mutant", "NONE")
    backup_status = "NOT_REQUESTED"
    neoepitope_scope_note: Optional[str] = None
    if not isinstance(proposed_mutant, str) or proposed_mutant not in ALLOWED_BACKUP_MUTANTS:
        reasons.append(f"INVALID_BACKUP_MUTANT:{proposed_mutant!r}")
        backup_status = "INVALID"
    elif proposed_mutant != "NONE":
        backup_status = "EVALUATED_WITH_QUALIFYING_TRIGGER"
        neoepitope_scope_note = "DECLARED_ALLELE_COVERAGE_ATTESTATION_BOUND_TO_PRODUCT_VERSION_AND_COMPARATOR_NON_CLINICAL_RELEASE"
        if product_spec is not None and proposed_mutant not in _product_compatible_mutants(product_spec):
            reasons.append(f"INCOMPATIBLE_BACKUP_MUTANT_FOR_PRODUCT:{arm}:{product_version}:{proposed_mutant}")

        in_record_trigger = proposed_mutant in triggered_backups
        qbf = record.get("qualifying_baseline_failure")
        ext_trigger_valid = False
        if isinstance(qbf, Mapping):
            ev_id = qbf.get("failure_event_id")
            ev_ref = qbf.get("evidence_ref")
            q_spec = qbf.get("specimen_id")
            q_bank = qbf.get("bank_or_clone_id")
            f_cond = qbf.get("failed_condition")
            f_layer = qbf.get("failed_switch_layer")
            f_cid = qbf.get("failed_switch_construct_id")
            allowed_f_cids = allowed_constructs_map.get(f_layer, ()) if isinstance(f_layer, str) else ()
            eval_f_cids = evaluated_constructs_by_layer.get(f_layer, set()) if isinstance(f_layer, str) else set()
            f_cid_valid = (
                isinstance(f_cid, str)
                and f_cid in allowed_f_cids
                and (not eval_f_cids or f_cid in eval_f_cids)
            )
            if (
                qbf.get("arm_id") == arm
                and qbf.get("product_version") == product_version
                and _is_nonempty_str(q_bank)
                and q_bank == bank_or_clone_id
                and _is_nonempty_str(q_spec)
                and _is_nonempty_str(ev_id)
                and _is_nonempty_str(ev_ref)
                and isinstance(f_cond, str)
                and isinstance(f_layer, str)
                and f_layer in req_layers
                and f_cid_valid
                and (f_cond, _layer_family(f_layer)) in BACKUP_MUTANT_TRIGGER_RULES.get(proposed_mutant, ())
            ):
                ext_trigger_valid = True
                declared_evidence_references["qualifying_baseline_failure"] = {
                    "arm_id": arm,
                    "product_version": product_version,
                    "bank_or_clone_id": str(q_bank).strip(),
                    "specimen_id": str(q_spec).strip(),
                    "failure_event_id": str(ev_id).strip(),
                    "evidence_ref": str(ev_ref).strip(),
                    "failed_condition": f_cond,
                    "failed_switch_layer": f_layer,
                    "failed_switch_construct_id": f_cid,
                }
            elif not in_record_trigger:
                reasons.append("QUALIFYING_BASELINE_FAILURE_IDENTITY_OR_EVIDENCE_UNBOUND")
                if isinstance(f_layer, str) and f_layer in req_layers and not f_cid_valid:
                    reasons.append(f"MISSING_OR_MISMATCHED_FAILED_SWITCH_CONSTRUCT_ID:{f_layer}:{f_cid!r}")
        if not (in_record_trigger or ext_trigger_valid):
            reasons.append(f"BACKUP_MUTANT_WITHOUT_QUALIFYING_STRESS_FAILURE:{proposed_mutant}")
            backup_status = "HOLD_UNQUALIFIED_NO_BASELINE_STRESS_FAILURE"

        neo = record.get("neoepitope_screen")
        if not isinstance(neo, Mapping):
            reasons.append("MISSING_NEOEPITOPE_SCREEN_FOR_BACKUP_MUTANT")
        else:
            tool = str(neo.get("tool", "")).strip()
            tool_low = tool.lower()
            if any(bad in tool_low for bad in FORBIDDEN_RULE_C3_TOOLS):
                reasons.append(f"RULE_C3_FORBIDDEN_TOOL:{tool}")
            elif APPROVED_MHCFLURRY_REGEX.match(tool) is None:
                reasons.append(f"UNAPPROVED_MHC_PREDICTOR_REQUIRE_MHCFLURRY:{tool}")
            if neo.get("passed") is not True:
                reasons.append("NEOEPITOPE_SCREEN_NOT_PASSED")
            if neo.get("iip0017_swissprot_subtraction_done") is not True:
                reasons.append("MISSING_IIP0017_SWISSPROT_SUBTRACTION")
            if arm_valid and neo.get("applicable_product") != arm:
                reasons.append(f"NEOEPITOPE_SCREEN_PRODUCT_MISMATCH:{neo.get('applicable_product')!r}!={arm!r}")
            if pv_valid_str and neo.get("applicable_product_version") != product_version:
                reasons.append(f"NEOEPITOPE_SCREEN_PRODUCT_VERSION_MISMATCH:{neo.get('applicable_product_version')!r}!={product_version!r}")
            if neo.get("evaluated_backup_mutant") != proposed_mutant:
                reasons.append(f"NEOEPITOPE_SCREEN_COMPARATOR_MISMATCH:{neo.get('evaluated_backup_mutant')!r}!={proposed_mutant!r}")
            if not _is_nonempty_str(neo.get("screen_evidence_ref")):
                reasons.append("MISSING_NEOEPITOPE_SCREEN_EVIDENCE_REF")

            screened_alleles = neo.get("screened_hla_alleles")
            alleles_valid = _is_canonical_hla_allele_list(screened_alleles, CANONICAL_HLA_ALLELE_RE)
            if not alleles_valid:
                reasons.append("MISSING_OR_NONCANONICAL_SCREENED_HLA_ALLELES")

            retained_c_alleles = neo.get("declared_retained_hla_c_alleles")
            if mhc1_tier == "MANDATORY_DIRECT_RETAINED_HLA_C":
                ret_c_valid = _is_canonical_hla_allele_list(retained_c_alleles, CANONICAL_HLA_C_ALLELE_RE)
                if (not ret_c_valid) or (not alleles_valid) or (not set(retained_c_alleles).issubset(set(screened_alleles))):
                    if arm == "X":
                        reasons.append("DESIGN_X_DECLARED_RETAINED_HLA_C_MISSING_OR_UNCOVERED")
                    else:
                        reasons.append(f"RETAINED_HLA_C_DECLARED_ALLELES_MISSING_OR_UNCOVERED:{arm}")

            if _is_nonempty_str(neo.get("screen_evidence_ref")) and alleles_valid:
                neo_ref_out: Dict[str, Any] = {
                    "applicable_product": neo.get("applicable_product"),
                    "applicable_product_version": neo.get("applicable_product_version"),
                    "evaluated_backup_mutant": neo.get("evaluated_backup_mutant"),
                    "screen_evidence_ref": str(neo["screen_evidence_ref"]).strip(),
                    "screened_hla_alleles": sorted(set(screened_alleles)),
                }
                if _is_canonical_hla_allele_list(retained_c_alleles, CANONICAL_HLA_C_ALLELE_RE):
                    neo_ref_out["declared_retained_hla_c_alleles"] = sorted(set(retained_c_alleles))
                declared_evidence_references["neoepitope_screen"] = neo_ref_out

    verdict = "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS" if not reasons else "HOLD_SHADOW_STRESSED_SWITCH_ACTION_REQUIRED"
    return {
        "schema_version": SCHEMA_VERSION,
        "decision_id": DECISION_ID,
        "contribution_id": CONTRIBUTION_ID,
        "graveyard_card_id": GRAVEYARD_CARD_ID,
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "arm_id": arm,
        "product_version": product_version,
        "bank_or_clone_id": bank_or_clone_id,
        "paired_specimen_id": paired_specimen_id if is_dual_switch else None,
        "required_whole_graft_layers": list(req_layers),
        "evaluated_switch_constructs": {k: sorted(v) for k, v in sorted(evaluated_constructs_by_layer.items())},
        "bound_specimen_ids": sorted(bound_specimen_ids),
        "evaluated_conditions": evaluated_conditions,
        "panel_designed_antibody_capacity": PANEL_DESIGNED_ANTIBODY_CAPACITY,
        "applicable_antibodies_measured_count": applicable_antibodies_measured_count,
        "inapplicable_checkpoints": sorted(inapplicable_checkpoints),
        "switch_site_attribution": switch_site_attribution,
        "switch_site_occupancy_source_resolved": switch_site_occupancy_source_resolved,
        "direct_casp8_s347_casp3_s150_occupancy_measured_by_upstream_p38_panel": False,
        "drug_clearance_review_status": drug_clearance_review_status,
        "mhc1_policy_tier": mhc1_tier,
        "neoepitope_screen_assessment_scope": neoepitope_scope_note,
        "backup_comparator_status": backup_status,
        "declared_evidence_references": declared_evidence_references,
        "independent_evidence_verification_status": "DECLARED_ATTESTATIONS_ONLY_NOT_INDEPENDENTLY_VERIFIED",
        "warning_retirement_status": (
            "HOLD_ATTESTATION_ONLY_PENDING_INDEPENDENT_EVIDENCE_REVIEW"
            if not reasons
            else "WARNING_REMAINS_OPEN"
        ),
        "warning_retirement_scope": (
            "BOUND_TO_DECLARED_PRODUCT_VERSION_BANK_CONSTRUCTS_AND_4_STRESS_CONDITIONS_REQUIRES_INDEPENDENT_EVIDENCE_REVIEW_PRESERVING_LIVE_GATE48_AND_OQ012"
            if not reasons
            else "WARNING_REMAINS_OPEN"
        ),
        "verdict": verdict,
        "triggered_backup_comparators": sorted(set(triggered_backups)),
        "reasons": reasons,
    }


def _inspect_manifest_public_entries(
    entries: Sequence[Any],
    scan_exts: set[str],
) -> Tuple[List[Mapping[str, Any]], List[str], List[str]]:
    """Pure in-memory manifest entry check for duplicate paths and unsupported public suffixes."""
    unique_entries: List[Mapping[str, Any]] = []
    seen_paths: set[str] = set()
    duplicates: List[str] = []
    unsupported: List[str] = []
    for e in entries:
        if not (isinstance(e, Mapping) and e.get("public_exportable") is True):
            continue
        rel = str(e.get("path", ""))
        if rel in seen_paths:
            duplicates.append(rel)
            continue
        seen_paths.add(rel)
        if Path(rel).suffix.lower() not in scan_exts:
            unsupported.append(rel)
        unique_entries.append(e)
    return unique_entries, sorted(duplicates), sorted(unsupported)


def _line_pmids(line: str) -> set[str]:
    return {pmid for block in re.findall(r"PMID:\s*[0-9,\s`]+", line)
            for pmid in re.findall(r"\b\d{7,8}\b", block)}


def _authored_draft_lines(lines: List[str]) -> List[str]:
    """Keep the submitted reference list separate from generated publication context."""
    sections = (
        ("<!-- OPENISLET_GENERATED_FACTS_START -->", "<!-- OPENISLET_GENERATED_FACTS_END -->", set()),
        ("<!-- OPENISLET_CURRENT_LAYER_SCOPE -->", "<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->", {"39382088"}),
    )
    authored = []
    cursor = 0
    for start, end, expected in sections:
        if start not in lines and end not in lines:
            continue  # A submission draft need not have been rendered yet.
        if lines.count(start) != 1 or lines.count(end) != 1:
            raise ValueError(f"Missing or duplicate citation scope marker {start}")
        lo, hi = lines.index(start), lines.index(end)
        if not cursor <= lo < hi:
            raise ValueError(f"Out-of-order citation scope marker {start}")
        found = {pid for line in lines[lo + 1:hi] for pid in _line_pmids(line)}
        if found != expected:
            raise ValueError(f"Generated citations {start} expected={sorted(expected)} found={sorted(found)}")
        authored.extend(lines[cursor:lo])
        cursor = hi + 1
    return authored + lines[cursor:]


def lint_cleanroom_directory(
    target_dir: Path,
    expected_draft_pmids: Optional[Sequence[str]] = None,
    manifest_path: Optional[Path] = None,
) -> Dict[str, Any]:
    """
    Recursive Rule C3 clean-room leak + orphan-PMID + required-draft + optional
    manifest-bound public export integrity linter. Scans 100% of .md, .txt, .json,
    and .py files verbatim with ZERO file-level exemptions; when bound to a manifest,
    rejects empty paths, absolute paths, and any '..' path component first, walks
    every relative component from target_dir down to leaf unconditionally to reject
    any symlinked intermediate directory or leaf file, and verifies canonical in-root
    containment, literal and canonical resolved-path uniqueness, byte lengths,
    SHA-256 digests, absence of unsupported public file formats, and exact
    scanned-file count equality.
    """
    require(target_dir.is_dir(), f"Clean-room lint directory does not exist: {target_dir}")
    root_resolved = target_dir.resolve()
    scan_exts = {".md", ".txt", ".json", ".py"}
    manifest_missing: List[str] = []
    manifest_duplicate_paths: List[str] = []
    manifest_duplicate_resolved_paths: List[str] = []
    manifest_escaped_root_paths: List[str] = []
    manifest_hash_mismatches: List[str] = []
    manifest_unsupported_files: List[str] = []
    manifest_expected_count: Optional[int] = None

    if manifest_path is not None:
        mdata = _load_json_strict(manifest_path)
        entries = mdata.get("files", [])
        require(isinstance(entries, list), "Manifest 'files' must be a list")
        pub_entries, manifest_duplicate_paths, manifest_unsupported_files = _inspect_manifest_public_entries(entries, scan_exts)
        declared_pub_count = sum(1 for e in entries if isinstance(e, Mapping) and e.get("public_exportable") is True)
        hdr_pub_count = mdata.get("public_exportable_count")
        if isinstance(hdr_pub_count, int) and not isinstance(hdr_pub_count, bool) and hdr_pub_count != declared_pub_count:
            manifest_expected_count = hdr_pub_count
        else:
            manifest_expected_count = declared_pub_count
        files: List[Path] = []
        seen_resolved_paths: set[str] = set()
        for e in pub_entries:
            rel = str(e.get("path", ""))
            rel_path = Path(rel)
            if (not rel) or rel_path.is_absolute() or (".." in rel_path.parts):
                manifest_escaped_root_paths.append(rel)
                continue
            cur = target_dir
            has_symlink_part = False
            for part in rel_path.parts:
                cur = cur / part
                if cur.is_symlink():
                    has_symlink_part = True
                    break
            fp = target_dir / rel_path
            resolved = fp.resolve()
            try:
                inside_root = (
                    os.path.commonpath([str(root_resolved), str(resolved)]) == str(root_resolved)
                    and resolved != root_resolved
                )
            except ValueError:
                inside_root = False
            if has_symlink_part or fp.is_symlink() or (not inside_root):
                manifest_escaped_root_paths.append(rel)
                continue
            resolved_str = str(resolved)
            if resolved_str in seen_resolved_paths:
                manifest_duplicate_resolved_paths.append(rel)
                continue
            seen_resolved_paths.add(resolved_str)
            if not resolved.is_file():
                manifest_missing.append(rel)
                continue
            raw_bytes = resolved.read_bytes()
            exp_bytes = e.get("bytes")
            exp_sha = e.get("sha256")
            if (not isinstance(exp_bytes, int)) or isinstance(exp_bytes, bool) or len(raw_bytes) != exp_bytes:
                manifest_hash_mismatches.append(f"{rel}:bytes={len(raw_bytes)}!=expected={exp_bytes!r}")
            actual_sha = _sha256_bytes(raw_bytes)
            if not isinstance(exp_sha, str) or actual_sha != exp_sha:
                manifest_hash_mismatches.append(f"{rel}:sha256={actual_sha}!=expected={exp_sha!r}")
            if resolved.suffix.lower() in scan_exts:
                files.append(resolved)
        files.sort()
    else:
        files = sorted(p for p in root_resolved.rglob("*") if p.is_file() and p.suffix.lower() in scan_exts)

    violations: List[Dict[str, str]] = []
    orphan_header_pmids: List[Dict[str, str]] = []
    draft_pmid_mismatch: List[str] = []
    all_pmids: set[str] = set()
    found_kw_a_draft = False

    for f in files:
        text = f.read_text(encoding="utf-8")
        # Scan EVERY file verbatim (including .py verifiers and tests — ZERO file-level exemptions)
        for pat_name, rx in FORBIDDEN_RULE_C3_PATTERNS:
            m = rx.search(text)
            if m is not None:
                violations.append({"file": str(f.relative_to(root_resolved)), "rule": pat_name, "match": m.group(0)})
        if f.suffix.lower() == ".md":
            lines = text.splitlines()
            check_draft = expected_draft_pmids is not None and f.name in (
                "IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md",
                "KW_A_SUBMISSION_DRAFT.md",
            )
            if check_draft:
                found_kw_a_draft = True
                # Count the entire publication, including independently checked generated citations.
                all_pmids.update(pid for line in lines for pid in _line_pmids(line))
                try:
                    lines = _authored_draft_lines(lines)
                except ValueError as exc:
                    draft_pmid_mismatch.append(str(exc))
            header_pmids: set[str] = set()
            body_pmids: set[str] = set()
            file_pmids: set[str] = set()
            in_body = False
            for idx, ln in enumerate(lines, start=1):
                if ln.startswith("## "):
                    in_body = True
                is_summary_hdr = (not in_body) and idx <= 8 and ("Rule C3" in ln or "Grounded" in ln)
                ids = _line_pmids(ln)
                all_pmids.update(ids)
                file_pmids.update(ids)
                if is_summary_hdr:
                    header_pmids.update(ids)
                else:
                    body_pmids.update(ids)
            for hp in sorted(header_pmids - body_pmids):
                orphan_header_pmids.append({"file": str(f.relative_to(root_resolved)), "pmid": hp})
            if check_draft:
                exp_set = set(expected_draft_pmids)
                if file_pmids != exp_set:
                    draft_pmid_mismatch.append(
                        f"missing={sorted(exp_set - file_pmids)} extra={sorted(file_pmids - exp_set)}"
                    )

    if expected_draft_pmids is not None and not found_kw_a_draft:
        draft_pmid_mismatch.append("MISSING_REQUIRED_DRAFT:IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md")

    manifest_count_ok = (manifest_expected_count is None) or (len(files) == manifest_expected_count)
    ok = (
        len(files) > 0
        and len(violations) == 0
        and len(orphan_header_pmids) == 0
        and len(draft_pmid_mismatch) == 0
        and len(manifest_missing) == 0
        and len(manifest_duplicate_paths) == 0
        and len(manifest_duplicate_resolved_paths) == 0
        and len(manifest_escaped_root_paths) == 0
        and len(manifest_hash_mismatches) == 0
        and len(manifest_unsupported_files) == 0
        and manifest_count_ok
    )
    return {
        "scanned_files": len(files),
        "manifest_bound": manifest_path is not None,
        "manifest_public_files_expected": manifest_expected_count,
        "manifest_missing_files": manifest_missing,
        "manifest_duplicate_paths": manifest_duplicate_paths,
        "manifest_duplicate_resolved_paths": sorted(manifest_duplicate_resolved_paths),
        "manifest_escaped_root_paths": sorted(manifest_escaped_root_paths),
        "manifest_hash_mismatches": manifest_hash_mismatches,
        "manifest_unsupported_files": manifest_unsupported_files,
        "rule_c3_violations": violations,
        "orphan_header_pmids": orphan_header_pmids,
        "draft_pmid_mismatch": draft_pmid_mismatch,
        "unique_pmids_found": len(all_pmids),
        "cleanroom_lint_verified": ok,
    }


def build_gy_tbd_graveyard_card_spec() -> Dict[str, Any]:
    return {
        "graveyard_card_id": GRAVEYARD_CARD_ID,
        "guardrail_id": GUARDRAIL_ID,
        "severity_level": "WARN",
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "gate_id": "GATE-48",
        "status": "REVOCABLE_PRECAUTIONARY_WARN_ZERO_SCORING_PENALTY",
        "live_odds_delta_pp": 0.0,
        "pmids": list(EXPECTED_GY_TBD_PMIDS),
        "cheapest_falsification_assay": (
            "Run the 4-condition Stressed Switch Kill-Parity assay per active whole-graft switch layer in paired "
            "specimens (Resting, High-Glucose/Exendin-4 AKT+PKA, 24-h IL-1b+TNF-a+IFN-g p38+IKKb +/- ligand, "
            "and G2/M CDK1/PLK1) paired with the 8-checkpoint (10-antibody) Stage-0 phospho-panel "
            "(planning-assumption cost estimate <$1,500/lot vs $15k-$30k untargeted phosphoproteomics; no dated "
            "vendor quote in this snapshot). Attestation-only shadow passes remain held at "
            "HOLD_ATTESTATION_ONLY_PENDING_INDEPENDENT_EVIDENCE_REVIEW; warning retirement requires independent "
            "evidence review scoped to the evaluated product version, bank/clone, switch constructs, and 4 stress "
            "conditions maintaining <=0.5-log10 attenuation, >=4-log10 acute kill, and <=2.0% ligand-free basal "
            "leak while preserving live GATE-48 and OQ-012."
        ),
        "summary": (
            "Post-translational twin of IIP-0080 (GY-042): Track 2 v2 dual whole-graft switches OSH1_Switch1 "
            "(iCasp8) and OSH2_Switch2 (revCasp3-ERT2 / OpenSwitch-2) share not only verified PGK1_300 promoter "
            "sequence identity (correlation unmeasured in IIP-0080) but also an unmeasured shared p38-MAPK motif "
            "hypothesis across iCasp8 S347 (PMID:14970175) and CASP3 S150 (PMID:14970175, 29414778), alongside a "
            "candidate ESR1 S305 basal-leak/conformational-shift hypothesis (delta-AF1/DBD ERT2; full-length model "
            "PMID:28306507, review PMID:30659843) and iCasp9 motifs: human-specific AKT site CASP9 S196 "
            "(PMID:9812896, 10529400; Design A 396aa=176, V090 395aa=175), human PKA biochemical site CASP9 S195 "
            "(Martin 2005 PMID:15703181; Serrano & Hardy 2018 PMID:29352269 distinguish phosphorylation from "
            "functional inhibition), and cross-species conserved PKA site CASP9 S183 (PMID:29352269; Design A "
            "396aa=163, V090 395aa=162). WT switches stay frozen pre-lab; conditional backup comparators require "
            "an identity/evidence-bound qualifying baseline stress failure plus MHCflurry (Apache-2.0, "
            "PMID:32711842) + IIP-0017 Swiss-Prot subtraction with canonical HLA alleles (NetMHCpan excluded)."
        ),
    }


def build_receipt(repo_root: Path) -> Dict[str, Any]:
    """Deterministic offline canonical receipt (independent of optional runtime --pdb-dir / --cleanroom-dir)."""
    frozen = verify_frozen_pins(repo_root)
    require(frozen["all_frozen_pins_verified"], f"Frozen pin mismatch: {frozen['mismatches']}")
    switches = audit_locked_switch_dna_and_proteins(repo_root)
    matrix = audit_12_design_kinase_orthogonality_matrix(repo_root)
    gy_spec = build_gy_tbd_graveyard_card_spec()

    supported_registry = [
        {
            "arm_id": arm_id,
            "product_version": pv,
            "layers": list(spec["layers"]),
            "allowed_constructs": {k: list(v) for k, v in sorted(spec["allowed_constructs"].items())},
            "mhc1_tier": spec["mhc1_tier"],
        }
        for (arm_id, pv), spec in sorted(SUPPORTED_KW_A_PRODUCTS.items())
    ]

    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "decision_id": DECISION_ID,
        "contribution_id": CONTRIBUTION_ID,
        "graveyard_card_id": GRAVEYARD_CARD_ID,
        "guardrail_id": GUARDRAIL_ID,
        "rule_c3_policy_declared": True,
        "rule_c3_cleanroom_scan_scope": "RUNTIME_VERIFIED_VIA_CLEANROOM_DIR_AND_OPTIONAL_MANIFEST",
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "frozen_pins": frozen,
        "blueprint_spec_registry_sha256": matrix["blueprint_spec_registry_sha256"],
        "direct_casp8_s347_casp3_s150_occupancy_measured_by_upstream_p38_panel": False,
        "supported_products_registry": supported_registry,
        "switch_dna_and_protein_audit": switches,
        "design_12_kinase_orthogonality_matrix": matrix,
        "pdb_structural_geometry_pinned": {
            "total_pinned_pdb_checks": len(PINNED_PDB_GEOMETRY),
            "note": "Pinned offline RCSB PDB geometry with explicit atom endpoints, REMARK 465 and DBREF bounds; pass --pdb-dir to recompute live from disk without mutating receipt_sha256",
            "checks": [dict(x) for x in PINNED_PDB_GEOMETRY],
        },
        "gy_tbd_graveyard_spec": gy_spec,
        "mandatory_8_checkpoint_panel": list(MANDATORY_8_CHECKPOINT_PANEL),
        "panel_designed_antibody_capacity": PANEL_DESIGNED_ANTIBODY_CAPACITY,
        "duplex_checkpoint_antibodies": {k: list(v) for k, v in DUPLEX_CHECKPOINT_ANTIBODIES.items()},
    }
    payload["receipt_sha256"] = _sha256_bytes(_canonical_json(payload).encode("utf-8"))
    return payload


def _make_complete_panel(
    arm: str = "Open-S",
    product_version: Optional[str] = None,
    attribution_mode: str = "SOURCE_RESOLVED_CHIMERA_ASSAY",
) -> Dict[str, Any]:
    pv = product_version or DEFAULT_PRODUCT_VERSION_BY_ARM[arm]
    spec = SUPPORTED_KW_A_PRODUCTS[(arm, pv)]
    panel: Dict[str, Any] = {}
    for idx, chk in enumerate(MANDATORY_8_CHECKPOINT_PANEL, start=1):
        if chk in SWITCH_SITE_CHECKPOINTS:
            carries = bool(spec[SWITCH_SITE_CHECKPOINTS[chk]])
            if carries:
                panel[chk] = {
                    "measured": True,
                    "fold_change": 1.1,
                    "signal_attribution_mode": attribution_mode,
                    "aliquot_id": f"ALIQ-{arm}-{idx:02d}-{chk}",
                    "condition": "C_cytokine_p38_ikkb",
                }
            else:
                panel[chk] = {"status": "NOT_APPLICABLE_TRANSGENE_ABSENT"}
            continue
        entry: Dict[str, Any] = {
            "measured": True,
            "fold_change": 1.1,
            "aliquot_id": f"ALIQ-{arm}-{idx:02d}-{chk}",
            "condition": "C_cytokine_p38_ikkb",
        }
        if chk in DUPLEX_CHECKPOINT_ANTIBODIES:
            entry["antibodies"] = {ab: True for ab in DUPLEX_CHECKPOINT_ANTIBODIES[chk]}
        panel[chk] = entry
    return panel


def _make_valid_record(
    arm: str = "Open-S",
    product_version: Optional[str] = None,
    attribution_mode: str = "SOURCE_RESOLVED_CHIMERA_ASSAY",
) -> Dict[str, Any]:
    pv = product_version or DEFAULT_PRODUCT_VERSION_BY_ARM[arm]
    spec = SUPPORTED_KW_A_PRODUCTS[(arm, pv)]
    layers = spec["layers"]
    is_dual = len(layers) > 1
    paired_id = "LOT-TEST-001-PAIRED"
    conds: Dict[str, Any] = {}
    for cname, kl in (
        ("A_resting", 4.8),
        ("B_akt_pka", 4.5),
        ("C_cytokine_p38_ikkb", 4.4),
        ("D_mitotic_cdk1_plk1", 4.4),
    ):
        lmap: Dict[str, Any] = {}
        for lid in layers:
            row: Dict[str, Any] = {
                "kill_log10": kl,
                "specimen_id": f"SPEC-{arm}-{cname}-{lid}",
                "switch_construct_id": spec["allowed_constructs"][lid][0],
            }
            if is_dual:
                row["paired_specimen_id"] = paired_id
            if cname == "C_cytokine_p38_ikkb":
                row["ligand_free_basal_leak_pct"] = 1.2
            lmap[lid] = row
        conds[cname] = {"switch_layer_results": lmap}
    rec: Dict[str, Any] = {
        "arm_id": arm,
        "product_version": pv,
        "bank_or_clone_id": f"MCB-{arm}-CLONE-01",
        "conditions": conds,
        "phospho_panel_8chk": _make_complete_panel(arm, pv, attribution_mode=attribution_mode),
        "concomitant_medications": [],
        "proposed_backup_mutant": "NONE",
    }
    if is_dual:
        rec["paired_specimen_id"] = paired_id
    return rec


def run_internal_self_tests(
    repo_root: Path,
    pdb_dir: Optional[Path] = None,
    cleanroom_dir: Optional[Path] = None,
    manifest_path: Optional[Path] = None,
) -> Dict[str, Any]:
    passed = 0

    def _expect(cond: bool, label: str) -> None:
        nonlocal passed
        require(cond, f"SELF-TEST FAILED: {label}")
        passed += 1

    # 1-2. AST audit: ZERO ast.Assert and ZERO bare except:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    _expect([n for n in ast.walk(tree) if isinstance(n, ast.Assert)] == [], "Zero ast.Assert nodes")
    _expect([n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None] == [], "Zero bare except:")

    # 3. Verifier source file itself triggers ZERO Rule C3 violations when scanned verbatim
    self_hits = [name for name, rx in FORBIDDEN_RULE_C3_PATTERNS if rx.search(src) is not None]
    _expect(self_hits == [], f"Verifier source must trigger zero Rule C3 patterns: {self_hits}")

    # 4-5. Strict JSON duplicate-key & NaN rejection
    dup_rejected = False
    try:
        json.loads('{"a":1,"a":2}', object_pairs_hook=_strict_pairs_hook)
    except ValueError:
        dup_rejected = True
    _expect(dup_rejected, "Duplicate JSON key rejected")

    nan_rejected = False
    try:
        json.loads('{"x":NaN}', parse_constant=_reject_nonfinite_constant)
    except ValueError:
        nan_rejected = True
    _expect(nan_rejected, "Non-finite NaN JSON rejected")

    # 6-10. Valid passing per-layer shadow record (Open-S) + non-auto-retiring warning status & bound identities
    good_rec = _make_valid_record("Open-S")
    ev_good = evaluate_stressed_switch_record(good_rec)
    _expect(ev_good["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS", "Valid Open-S per-layer stressed record passes")
    _expect(ev_good["release_authorizing"] is False and ev_good["live_odds_delta_pp"] == 0.0, "Shadow evaluator never authorizes release and +0.00 pp")
    _expect(ev_good["warning_retirement_status"] == "HOLD_ATTESTATION_ONLY_PENDING_INDEPENDENT_EVIDENCE_REVIEW", "Passing attestation record holds warning retirement pending independent evidence review")
    _expect(
        ev_good["switch_site_occupancy_source_resolved"] is True
        and ev_good["switch_site_attribution"]["CASP9_pS196"] == "NOT_APPLICABLE_TRANSGENE_ABSENT"
        and ev_good["panel_designed_antibody_capacity"] == 10
        and ev_good["applicable_antibodies_measured_count"] == 9
        and ev_good["inapplicable_checkpoints"] == ["CASP9_pS196"],
        "Source-resolved chimera attribution, panel capacity (10), applicable count (9), and typed inapplicability reported cleanly",
    )
    _expect(ev_good["evaluated_switch_constructs"]["OSH2_Switch2"] == ["OSH2_Switch2_C_Cterm"] and len(ev_good["bound_specimen_ids"]) == 8, "Bound switch constructs and specimen IDs emitted")

    ev_d_cap = evaluate_stressed_switch_record(_make_valid_record("D"))
    _expect(
        ev_d_cap["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS"
        and ev_d_cap["panel_designed_antibody_capacity"] == 10
        and ev_d_cap["applicable_antibodies_measured_count"] == 8
        and ev_d_cap["inapplicable_checkpoints"] == ["CASP9_pS196", "ESR1_pS305"],
        "Design D reports 8 applicable measured antibodies out of 10 designed capacity with 2 inapplicable checkpoints",
    )

    # 11-15. Unsupported product_version rejected; bulk mixed attribution emits False; Design A v0.9.0 candidate binds 395aa layer; missing construct/specimen holds
    bad_pv = json.loads(json.dumps(good_rec))
    bad_pv["product_version"] = "UNSUPPORTED-FAKE-V99"
    _expect("UNSUPPORTED_PRODUCT_VERSION:Open-S:UNSUPPORTED-FAKE-V99" in evaluate_stressed_switch_record(bad_pv)["reasons"], "Unsupported product_version rejected")

    bulk_rec = _make_valid_record("Open-S", attribution_mode="BULK_MIXED_ENDOGENOUS_AND_CHIMERA")
    ev_bulk = evaluate_stressed_switch_record(bulk_rec)
    _expect(
        ev_bulk["verdict"] == "HOLD_SHADOW_STRESSED_SWITCH_ACTION_REQUIRED"
        and ev_bulk["switch_site_occupancy_source_resolved"] is False
        and "UNRESOLVED_SWITCH_SITE_SIGNAL_ATTRIBUTION:ESR1_pS305:BULK_MIXED_ENDOGENOUS_AND_CHIMERA" in ev_bulk["reasons"],
        "Bulk mixed endogenous/chimera ESR1 attribution HOLDS rather than passing unresolved",
    )

    dup_spec = json.loads(json.dumps(good_rec))
    for cname in MANDATORY_4_STRESS_CONDITIONS:
        for lid in dup_spec["conditions"][cname]["switch_layer_results"]:
            dup_spec["conditions"][cname]["switch_layer_results"][lid]["specimen_id"] = "ONE-REUSED-SPEC-ID"
    ev_dup_spec = evaluate_stressed_switch_record(dup_spec)
    _expect(
        ev_dup_spec["verdict"] == "HOLD_SHADOW_STRESSED_SWITCH_ACTION_REQUIRED"
        and any("DUPLICATE_SPECIMEN_ID_ACROSS_CONDITION_LAYER_ROWS" in r for r in ev_dup_spec["reasons"]),
        "Reusing one specimen_id across distinct (condition, layer) rows HOLDS",
    )

    no_aliquot_panel = json.loads(json.dumps(good_rec))
    del no_aliquot_panel["phospho_panel_8chk"]["P38_pT180_Y182"]["aliquot_id"]
    _expect(
        "MISSING_PHOSPHO_CHECKPOINT_ALIQUOT_ID:P38_pT180_Y182" in evaluate_stressed_switch_record(no_aliquot_panel)["reasons"],
        "Phospho-panel checkpoint missing aliquot_id HOLDS",
    )

    a_v090 = _make_valid_record("A", product_version="ISLET1_DESIGN_A_V090_TBP_CANDIDATE")
    ev_a90 = evaluate_stressed_switch_record(a_v090)
    _expect(ev_a90["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS" and ev_a90["required_whole_graft_layers"] == ["V090_TBP_iCasp9_395aa"], "Design A v0.9.0 TBP candidate selects 395aa V090 layer")

    bad_cid = json.loads(json.dumps(good_rec))
    bad_cid["conditions"]["A_resting"]["switch_layer_results"]["OSH2_Switch2"]["switch_construct_id"] = "OSH2_WRONG_SWITCH"
    _expect(any("INVALID_OR_MISSING_SWITCH_CONSTRUCT_ID:A_resting:OSH2_Switch2" in r for r in evaluate_stressed_switch_record(bad_cid)["reasons"]), "Invalid per-layer switch_construct_id rejected")

    mix_cid = json.loads(json.dumps(good_rec))
    mix_cid["conditions"]["C_cytokine_p38_ikkb"]["switch_layer_results"]["OSH2_Switch2"]["switch_construct_id"] = "OSH2_Switch2_D_Cterm_DEVDGGSP"
    _expect(any("INCONSISTENT_SWITCH_CONSTRUCT_ACROSS_CONDITIONS:OSH2_Switch2" in r for r in evaluate_stressed_switch_record(mix_cid)["reasons"]), "Mixing Switch2_C and Switch2_D across conditions rejected")

    # 16-18. Dual-switch arm requires BOTH layers, paired_specimen_id, and per-layer paired_specimen_id match
    miss_layer = json.loads(json.dumps(good_rec))
    del miss_layer["conditions"]["C_cytokine_p38_ikkb"]["switch_layer_results"]["OSH2_Switch2"]
    _expect("MISSING_LAYER_RESULT:C_cytokine_p38_ikkb:OSH2_Switch2" in evaluate_stressed_switch_record(miss_layer)["reasons"], "Missing OSH2_Switch2 layer on Open-S holds")

    miss_pair = json.loads(json.dumps(good_rec))
    del miss_pair["paired_specimen_id"]
    _expect("MISSING_PAIRED_SPECIMEN_ID_FOR_DUAL_SWITCH_ARM" in evaluate_stressed_switch_record(miss_pair)["reasons"], "Missing paired_specimen_id on dual-switch arm holds")

    bad_row_pair = json.loads(json.dumps(good_rec))
    bad_row_pair["conditions"]["C_cytokine_p38_ikkb"]["switch_layer_results"]["OSH2_Switch2"]["paired_specimen_id"] = "DIFFERENT-PAIR"
    _expect("LAYER_PAIRED_SPECIMEN_MISMATCH:C_cytokine_p38_ikkb:OSH2_Switch2" in evaluate_stressed_switch_record(bad_row_pair)["reasons"], "Per-layer paired_specimen_id mismatch holds")

    # 19-21. Per-layer Condition C >0.5 log10 attenuation emits layer-specific round-trip-valid backup tokens
    c_fail = json.loads(json.dumps(good_rec))
    c_fail["conditions"]["C_cytokine_p38_ikkb"]["switch_layer_results"]["OSH2_Switch2"]["kill_log10"] = 4.1
    ev_cf = evaluate_stressed_switch_record(c_fail)
    _expect(ev_cf["verdict"] == "HOLD_SHADOW_STRESSED_SWITCH_ACTION_REQUIRED", "Attenuation >0.5 log10 holds")
    _expect(
        "OpenSwitch-2[CASP3-S150A]" in ev_cf["triggered_backup_comparators"]
        and "OpenSwitch-2[ESR1-S305A]" in ev_cf["triggered_backup_comparators"]
        and "iCasp8-S347A" not in ev_cf["triggered_backup_comparators"],
        "OSH2_Switch2 Condition C fail triggers only OpenSwitch-2 mutants",
    )
    _expect(all(m in ALLOWED_BACKUP_MUTANTS for m in ev_cf["triggered_backup_comparators"]), "All triggered mutants round-trip")

    # 22-25. Condition B failure on Open-S & Design A, basal leak > 2%, Condition D fail on Design D
    b_os = json.loads(json.dumps(good_rec))
    b_os["conditions"]["B_akt_pka"]["switch_layer_results"]["OSH2_Switch2"]["kill_log10"] = 4.1
    _expect("OpenSwitch-2[ESR1-S305A]" in evaluate_stressed_switch_record(b_os)["triggered_backup_comparators"], "Condition B fail on Open-S triggers ESR1-S305A")
    b_a = _make_valid_record("A")
    b_a["conditions"]["B_akt_pka"]["switch_layer_results"]["Design_A_v080_AAVS1_iCasp9_396aa"]["kill_log10"] = 4.1
    ev_ba = evaluate_stressed_switch_record(b_a)
    _expect("iCasp9-S196A" in ev_ba["triggered_backup_comparators"] and "iCasp9-S183A" in ev_ba["triggered_backup_comparators"], "Condition B fail on Design A triggers iCasp9-S196A & S183A")
    leak_fail = json.loads(json.dumps(good_rec))
    leak_fail["conditions"]["C_cytokine_p38_ikkb"]["switch_layer_results"]["OSH2_Switch2"]["ligand_free_basal_leak_pct"] = 2.6
    _expect(any("BASAL_LEAK_GT_2PCT" in r for r in evaluate_stressed_switch_record(leak_fail)["reasons"]), "Condition C basal leak >2% holds")
    d_fail = _make_valid_record("D")
    d_fail["conditions"]["D_mitotic_cdk1_plk1"]["switch_layer_results"]["ACTB_iCasp8"]["kill_log10"] = 4.1
    _expect("iCasp8-S305A" in evaluate_stressed_switch_record(d_fail)["triggered_backup_comparators"], "Design D Condition D fail triggers iCasp8-S305A")

    # 26-34. Medication inventory: missing holds, blank entry rejected, unbound clearance holds, bound clearance clears & echoes reference
    omit_meds = json.loads(json.dumps(good_rec))
    del omit_meds["concomitant_medications"]
    _expect("MISSING_CONCOMITANT_MEDICATION_INVENTORY" in evaluate_stressed_switch_record(omit_meds)["reasons"], "Omitted concomitant_medications holds")

    blank_med = json.loads(json.dumps(good_rec))
    blank_med["concomitant_medications"] = ["   "]
    _expect("BLANK_CONCOMITANT_MEDICATION_ENTRY" in evaluate_stressed_switch_record(blank_med)["reasons"], "Blank concomitant_medications entry rejected")

    h_rec = json.loads(json.dumps(good_rec))
    h_rec["concomitant_medications"] = ["Harmine HCl (10 mg/d)"]
    _expect("RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in evaluate_stressed_switch_record(h_rec)["reasons"], "Harmine HCl flagged on Open-S")

    h_unbound = json.loads(json.dumps(good_rec))
    h_unbound["concomitant_medications"] = ["Harmine HCl"]
    h_unbound["drug_interaction_clearances"] = {"harmine_specific_switch_kill_cleared": True, "harmine_assay_evidence_id": "UNBOUND-ID"}
    ev_hu = evaluate_stressed_switch_record(h_unbound)
    _expect("RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in ev_hu["reasons"] and "UNBOUND_HARMINE_CLEARANCE_EVIDENCE" in ev_hu["reasons"], "Unbound harmine clearance keeps flag pending")

    h_bound = json.loads(json.dumps(good_rec))
    h_bound["concomitant_medications"] = ["Harmine HCl"]
    h_bound["drug_interaction_clearances"] = {
        "harmine_specific_switch_kill_cleared": True,
        "harmine_clearance_binding": {
            "arm_id": "Open-S",
            "product_version": "D-Open-v2",
            "bank_or_clone_id": good_rec["bank_or_clone_id"],
            "paired_specimen_id": good_rec["paired_specimen_id"],
            "tested_switch_layer": "OSH2_Switch2",
            "tested_switch_construct_id": "OSH2_Switch2_C_Cterm",
            "specimen_id": "SPEC-HARM-ALIQUOT-01",
            "evidence_id": "ASSAY-HARMINE-01",
        },
    }
    ev_hb = evaluate_stressed_switch_record(h_bound)
    _expect(
        ev_hb["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS"
        and ev_hb["drug_clearance_review_status"] == "DECLARED_LINKED_CLEARANCE_PENDING_INDEPENDENT_REVIEW"
        and ev_hb["declared_evidence_references"]["drug_clearances"]["harmine"]["evidence_id"] == "ASSAY-HARMINE-01"
        and ev_hb["declared_evidence_references"]["drug_clearances"]["harmine"]["bank_or_clone_id"] == good_rec["bank_or_clone_id"]
        and ev_hb["declared_evidence_references"]["drug_clearances"]["harmine"]["paired_specimen_id"] == good_rec["paired_specimen_id"],
        "Bank/paired-group/construct-linked harmine clearance passes with pending-independent-review status",
    )

    h_bad_bank = json.loads(json.dumps(h_bound))
    h_bad_bank["drug_interaction_clearances"]["harmine_clearance_binding"]["bank_or_clone_id"] = "MCB-DIFFERENT-CLONE-99"
    ev_hbb = evaluate_stressed_switch_record(h_bad_bank)
    _expect(
        "RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in ev_hbb["reasons"]
        and "UNBOUND_HARMINE_CLEARANCE_EVIDENCE" in ev_hbb["reasons"]
        and ev_hbb["drug_clearance_review_status"] == "FLAG_ACTIVE_UNLINKED_OR_UNCLEARED",
        "Harmine clearance with mismatched bank_or_clone_id keeps drug flag active",
    )

    h_no_pair = json.loads(json.dumps(h_bound))
    del h_no_pair["drug_interaction_clearances"]["harmine_clearance_binding"]["paired_specimen_id"]
    ev_hnp = evaluate_stressed_switch_record(h_no_pair)
    _expect(
        "RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in ev_hnp["reasons"]
        and "UNBOUND_HARMINE_CLEARANCE_EVIDENCE" in ev_hnp["reasons"],
        "Harmine clearance missing paired_specimen_id on dual-switch arm keeps drug flag active",
    )

    h_bad_cid = json.loads(json.dumps(h_bound))
    h_bad_cid["drug_interaction_clearances"]["harmine_clearance_binding"]["tested_switch_construct_id"] = "OSH2_Switch2_D_Cterm_DEVDGGSP"
    ev_hbc = evaluate_stressed_switch_record(h_bad_cid)
    _expect(
        "RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in ev_hbc["reasons"]
        and "UNBOUND_HARMINE_CLEARANCE_EVIDENCE" in ev_hbc["reasons"],
        "Harmine clearance with mismatched tested_switch_construct_id keeps drug flag active",
    )

    h_reuse_spec = json.loads(json.dumps(h_bound))
    h_reuse_spec["drug_interaction_clearances"]["harmine_clearance_binding"]["specimen_id"] = "SPEC-Open-S-A_resting-OSH2_Switch2"
    ev_hrs = evaluate_stressed_switch_record(h_reuse_spec)
    _expect(
        any("HARMINE_CLEARANCE_REUSES_ROUTINE_STRESS_SPECIMEN_ID" in r for r in ev_hrs["reasons"])
        and "RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in ev_hrs["reasons"],
        "Harmine clearance reusing a routine stress aliquot HOLDS",
    )

    met_er = _make_valid_record("A")
    met_er["concomitant_medications"] = ["Metformin ER 500mg"]
    _expect("RESEARCH_INTERACTION_FLAG_METFORMIN_AMPK_ENGINEERED_PDL1_HYPOTHESIS" in evaluate_stressed_switch_record(met_er)["reasons"], "Metformin ER flagged on Design A")

    met_bound = _make_valid_record("A")
    met_bound["concomitant_medications"] = ["Metformin ER 500mg"]
    met_bound["drug_interaction_clearances"] = {
        "metformin_hypoxic_pdl1_surface_cleared": True,
        "metformin_clearance_binding": {
            "arm_id": "A",
            "product_version": "ISLET1_DESIGN_A_V080_REF",
            "bank_or_clone_id": met_bound["bank_or_clone_id"],
            "tested_switch_layer": "engineered_PDL1_surface_axis",
            "specimen_id": "SPEC-MET-ALIQUOT-01",
            "evidence_id": "ASSAY-MET-01",
        },
    }
    ev_mb = evaluate_stressed_switch_record(met_bound)
    _expect(
        ev_mb["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS"
        and ev_mb["drug_clearance_review_status"] == "DECLARED_LINKED_CLEARANCE_PENDING_INDEPENDENT_REVIEW"
        and ev_mb["declared_evidence_references"]["drug_clearances"]["metformin"]["evidence_id"] == "ASSAY-MET-01"
        and ev_mb["declared_evidence_references"]["drug_clearances"]["metformin"]["bank_or_clone_id"] == met_bound["bank_or_clone_id"],
        "Bank-linked metformin clearance passes on Design A with pending-independent-review status",
    )

    met_bad_bank = json.loads(json.dumps(met_bound))
    met_bad_bank["drug_interaction_clearances"]["metformin_clearance_binding"]["bank_or_clone_id"] = "MCB-OTHER-BANK-77"
    ev_mbb = evaluate_stressed_switch_record(met_bad_bank)
    _expect(
        "RESEARCH_INTERACTION_FLAG_METFORMIN_AMPK_ENGINEERED_PDL1_HYPOTHESIS" in ev_mbb["reasons"]
        and "UNBOUND_METFORMIN_CLEARANCE_EVIDENCE" in ev_mbb["reasons"],
        "Metformin clearance with mismatched bank_or_clone_id keeps drug flag active",
    )

    met_os = json.loads(json.dumps(good_rec))
    met_os["concomitant_medications"] = ["Metformin ER 500mg"]
    _expect(evaluate_stressed_switch_record(met_os)["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS", "Metformin not engineered-PD-L1-flagged on Open-S")

    # 35-45. Backup mutant: identity/evidence-bound qualifying failure, version/comparator/canonical HLA alleles, Design X retained HLA-C subset
    valid_neo_os = {
        "tool": "MHCflurry-2.3.28 (Apache-2.0)",
        "passed": True,
        "iip0017_swissprot_subtraction_done": True,
        "applicable_product": "Open-S",
        "applicable_product_version": "D-Open-v2",
        "evaluated_backup_mutant": "OpenSwitch-2[ESR1-S305A]",
        "screen_evidence_ref": "NEO-SCREEN-OS-01",
        "screened_hla_alleles": ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"],
    }
    no_trig = json.loads(json.dumps(good_rec))
    no_trig["proposed_backup_mutant"] = "OpenSwitch-2[ESR1-S305A]"
    no_trig["neoepitope_screen"] = dict(valid_neo_os)
    _expect(any("BACKUP_MUTANT_WITHOUT_QUALIFYING_STRESS_FAILURE" in r for r in evaluate_stressed_switch_record(no_trig)["reasons"]), "Backup mutant without qualifying failure holds")

    unbound_qbf = json.loads(json.dumps(no_trig))
    unbound_qbf["qualifying_baseline_failure"] = {
        "arm_id": "Open-S",
        "product_version": "WRONG-VERSION",
        "bank_or_clone_id": good_rec["bank_or_clone_id"],
        "specimen_id": "SPEC-FAIL-01",
        "failure_event_id": "STRESS-FAIL-001",
        "evidence_ref": "EVID-FAIL-001",
        "failed_condition": "C_cytokine_p38_ikkb",
        "failed_switch_layer": "OSH2_Switch2",
    }
    _expect("QUALIFYING_BASELINE_FAILURE_IDENTITY_OR_EVIDENCE_UNBOUND" in evaluate_stressed_switch_record(unbound_qbf)["reasons"], "Unbound qualifying_baseline_failure rejected")

    with_trig = json.loads(json.dumps(no_trig))
    with_trig["qualifying_baseline_failure"] = {
        "arm_id": "Open-S",
        "product_version": "D-Open-v2",
        "bank_or_clone_id": good_rec["bank_or_clone_id"],
        "specimen_id": "SPEC-FAIL-01",
        "failure_event_id": "STRESS-FAIL-001",
        "evidence_ref": "EVID-FAIL-001",
        "failed_condition": "C_cytokine_p38_ikkb",
        "failed_switch_layer": "OSH2_Switch2",
        "failed_switch_construct_id": "OSH2_Switch2_C_Cterm",
    }
    ev_wt = evaluate_stressed_switch_record(with_trig)
    _expect(
        ev_wt["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS"
        and ev_wt["declared_evidence_references"]["neoepitope_screen"]["screen_evidence_ref"] == "NEO-SCREEN-OS-01"
        and ev_wt["declared_evidence_references"]["qualifying_baseline_failure"]["failed_switch_construct_id"] == "OSH2_Switch2_C_Cterm",
        "Bound qualifying failure naming exact OpenSwitch-2 co-lead + canonical MHCflurry screen passes",
    )

    qbf_no_cid = json.loads(json.dumps(with_trig))
    del qbf_no_cid["qualifying_baseline_failure"]["failed_switch_construct_id"]
    _expect(
        any("MISSING_OR_MISMATCHED_FAILED_SWITCH_CONSTRUCT_ID:OSH2_Switch2" in r for r in evaluate_stressed_switch_record(qbf_no_cid)["reasons"]),
        "External qualifying failure omitting OpenSwitch-2 co-lead construct ID HOLDS",
    )

    cross_arm = _make_valid_record("A")
    cross_arm["proposed_backup_mutant"] = "OpenSwitch-2[CASP3-S150A]"
    cross_arm["neoepitope_screen"] = {
        "tool": "MHCflurry-2.3.28 (Apache-2.0)",
        "passed": True,
        "iip0017_swissprot_subtraction_done": True,
        "applicable_product": "A",
        "applicable_product_version": "ISLET1_DESIGN_A_V080_REF",
        "evaluated_backup_mutant": "OpenSwitch-2[CASP3-S150A]",
        "screen_evidence_ref": "NEO-A-01",
        "screened_hla_alleles": ["HLA-A*02:01"],
    }
    _expect(any("INCOMPATIBLE_BACKUP_MUTANT_FOR_PRODUCT" in r for r in evaluate_stressed_switch_record(cross_arm)["reasons"]), "Cross-arm mutant on Design A rejected")

    mut_bad = json.loads(json.dumps(with_trig))
    mut_bad["neoepitope_screen"]["tool"] = "NetMHCpan-4.1"
    _expect(any("RULE_C3_FORBIDDEN_TOOL" in r for r in evaluate_stressed_switch_record(mut_bad)["reasons"]), "NetMHCpan rejected under Rule C3")

    mut_fake = json.loads(json.dumps(with_trig))
    mut_fake["neoepitope_screen"]["tool"] = "mhcflurry_unrun_placeholder"
    _expect(any("UNAPPROVED_MHC_PREDICTOR" in r for r in evaluate_stressed_switch_record(mut_fake)["reasons"]), "Placeholder tool name rejected")

    mut_noncan = json.loads(json.dumps(with_trig))
    mut_noncan["neoepitope_screen"]["screened_hla_alleles"] = ["HLA-C free text"]
    _expect("MISSING_OR_NONCANONICAL_SCREENED_HLA_ALLELES" in evaluate_stressed_switch_record(mut_noncan)["reasons"], "Non-canonical HLA allele string rejected")

    mut_pv_mis = json.loads(json.dumps(with_trig))
    mut_pv_mis["neoepitope_screen"]["applicable_product_version"] = "X-Open-v2"
    _expect(any("NEOEPITOPE_SCREEN_PRODUCT_VERSION_MISMATCH" in r for r in evaluate_stressed_switch_record(mut_pv_mis)["reasons"]), "Product version mismatch in neoepitope screen rejected")

    dx_rec = _make_valid_record("X")
    dx_rec["proposed_backup_mutant"] = "iCasp9-S196A"
    dx_rec["qualifying_baseline_failure"] = {
        "arm_id": "X",
        "product_version": "ISLET1_DESIGN_X_V090",
        "bank_or_clone_id": dx_rec["bank_or_clone_id"],
        "specimen_id": "SPEC-DX-FAIL",
        "failure_event_id": "DX-FAIL-1",
        "evidence_ref": "EVID-DX-1",
        "failed_condition": "B_akt_pka",
        "failed_switch_layer": "V090_TBP_iCasp9_395aa",
        "failed_switch_construct_id": "V090_PROT_ICASP9_WT_395aa",
    }
    dx_rec["neoepitope_screen"] = {
        "tool": "MHCflurry-2.3.28 (Apache-2.0)",
        "passed": True,
        "iip0017_swissprot_subtraction_done": True,
        "applicable_product": "X",
        "applicable_product_version": "ISLET1_DESIGN_X_V090",
        "evaluated_backup_mutant": "iCasp9-S196A",
        "screen_evidence_ref": "NEO-DX-01",
        "screened_hla_alleles": ["HLA-A*02:01", "HLA-C*04:01"],
        "declared_retained_hla_c_alleles": ["HLA-C*07:02"],
    }
    ev_dx = evaluate_stressed_switch_record(dx_rec)
    _expect(ev_dx["mhc1_policy_tier"] == "MANDATORY_DIRECT_RETAINED_HLA_C" and "DESIGN_X_DECLARED_RETAINED_HLA_C_MISSING_OR_UNCOVERED" in ev_dx["reasons"], "Design X rejects uncovered declared retained HLA-C allele")

    dx_pass = json.loads(json.dumps(dx_rec))
    dx_pass["neoepitope_screen"]["screened_hla_alleles"] = ["HLA-A*02:01", "HLA-C*04:01", "HLA-C*07:02"]
    _expect(evaluate_stressed_switch_record(dx_pass)["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS", "Design X passes when declared retained HLA-C alleles are covered")

    # 46-52. Overflow huge int, negative/bool kill, missing duplex sub-antibody, inapplicable switch site misuse, manifest helper checks
    huge_rec = json.loads(json.dumps(good_rec))
    huge_rec["conditions"]["A_resting"]["switch_layer_results"]["OSH1_Switch1"]["kill_log10"] = 10**400
    _expect("INVALID_KILL_LOG10:A_resting:OSH1_Switch1" in evaluate_stressed_switch_record(huge_rec)["reasons"], "Out-of-range integer 10**400 returns structured HOLD")

    neg_a = json.loads(json.dumps(good_rec))
    neg_a["conditions"]["A_resting"]["switch_layer_results"]["OSH1_Switch1"]["kill_log10"] = -1.0
    _expect("INVALID_KILL_LOG10:A_resting:OSH1_Switch1" in evaluate_stressed_switch_record(neg_a)["reasons"], "Negative kill_log10 emits clean reason")

    bool_kill = json.loads(json.dumps(good_rec))
    bool_kill["conditions"]["A_resting"]["switch_layer_results"]["OSH1_Switch1"]["kill_log10"] = True
    _expect("INVALID_KILL_LOG10:A_resting:OSH1_Switch1" in evaluate_stressed_switch_record(bool_kill)["reasons"], "Boolean kill_log10 rejected")

    miss_duplex = json.loads(json.dumps(good_rec))
    miss_duplex["phospho_panel_8chk"]["JNK1_2_pT183_Y185_AND_TOTAL_BIM_EL"]["antibodies"]["TOTAL_BIM_EL"] = False
    _expect("UNMEASURED_DUPLEX_ANTIBODY:JNK1_2_pT183_Y185_AND_TOTAL_BIM_EL:TOTAL_BIM_EL" in evaluate_stressed_switch_record(miss_duplex)["reasons"], "Missing individual antibody in duplex holds")

    bad_inapp = json.loads(json.dumps(good_rec))
    bad_inapp["phospho_panel_8chk"]["CASP9_pS196"] = {"measured": True, "signal_attribution_mode": "SOURCE_RESOLVED_CHIMERA_ASSAY"}
    _expect("INVALID_OR_UNBOUND_INAPPLICABLE_SWITCH_SITE_CHECKPOINT:CASP9_pS196" in evaluate_stressed_switch_record(bad_inapp)["reasons"], "Claiming chimera CASP9_pS196 on iCasp9-absent Open-S rejected")

    mock_entries = [
        {"path": "a.md", "public_exportable": True},
        {"path": "a.md", "public_exportable": True},
        {"path": "data.csv", "public_exportable": True},
    ]
    _, mock_dups, mock_unsup = _inspect_manifest_public_entries(mock_entries, {".md", ".txt", ".json", ".py"})
    _expect(mock_dups == ["a.md"] and mock_unsup == ["data.csv"], "Manifest entry inspector catches duplicate paths and unsupported suffixes")

    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        outside = td_p / "outside.md"
        outside.write_text("# outside\n", encoding="utf-8")
        sub_root = td_p / "snap"
        sub_root.mkdir()
        a_file = sub_root / "a.md"
        a_bytes = b"# clean\n"
        a_file.write_bytes(a_bytes)
        a_sha = _sha256_bytes(a_bytes)
        out_bytes = outside.read_bytes()
        out_sha = _sha256_bytes(out_bytes)
        m_esc = sub_root / "m_escape.json"
        m_esc.write_text(
            json.dumps({
                "files": [
                    {"path": "../outside.md", "bytes": len(out_bytes), "sha256": out_sha, "public_exportable": True},
                ]
            }),
            encoding="utf-8",
        )
        res_esc = lint_cleanroom_directory(sub_root, expected_draft_pmids=None, manifest_path=m_esc)
        _expect(
            res_esc["cleanroom_lint_verified"] is False and "../outside.md" in res_esc["manifest_escaped_root_paths"],
            "Manifest linter rejects parent-traversal path escape ../outside.md",
        )

        m_dup = sub_root / "m_dup_resolved.json"
        m_dup.write_text(
            json.dumps({
                "files": [
                    {"path": "a.md", "bytes": len(a_bytes), "sha256": a_sha, "public_exportable": True},
                    {"path": "./a.md", "bytes": len(a_bytes), "sha256": a_sha, "public_exportable": True},
                ]
            }),
            encoding="utf-8",
        )
        res_dup = lint_cleanroom_directory(sub_root, expected_draft_pmids=None, manifest_path=m_dup)
        _expect(
            res_dup["cleanroom_lint_verified"] is False and "./a.md" in res_dup["manifest_duplicate_resolved_paths"],
            "Manifest linter rejects canonical resolved-path duplicate a.md + ./a.md",
        )

        sym_link = sub_root / "link_out.md"
        os.symlink(outside, sym_link)
        m_sym = sub_root / "m_sym.json"
        m_sym.write_text(
            json.dumps({
                "files": [
                    {"path": "link_out.md", "bytes": len(out_bytes), "sha256": out_sha, "public_exportable": True},
                ]
            }),
            encoding="utf-8",
        )
        res_sym = lint_cleanroom_directory(sub_root, expected_draft_pmids=None, manifest_path=m_sym)
        _expect(
            res_sym["cleanroom_lint_verified"] is False and "link_out.md" in res_sym["manifest_escaped_root_paths"],
            "Manifest linter rejects symlink escaping or referencing external file",
        )

        # Symlinked intermediate directory (even when pointing inside root) and in-root '..' component MUST fail
        real_dir = sub_root / "real_dir"
        real_dir.mkdir()
        nested_file = real_dir / "nested.md"
        nested_bytes = b"# nested\n"
        nested_file.write_bytes(nested_bytes)
        nested_sha = _sha256_bytes(nested_bytes)
        sym_dir = sub_root / "sym_dir"
        os.symlink(real_dir, sym_dir)
        m_sym_dir = sub_root / "m_sym_dir.json"
        m_sym_dir.write_text(
            json.dumps({
                "files": [
                    {"path": "sym_dir/nested.md", "bytes": len(nested_bytes), "sha256": nested_sha, "public_exportable": True},
                ]
            }),
            encoding="utf-8",
        )
        res_sym_dir = lint_cleanroom_directory(sub_root, expected_draft_pmids=None, manifest_path=m_sym_dir)
        _expect(
            res_sym_dir["cleanroom_lint_verified"] is False
            and "sym_dir/nested.md" in res_sym_dir["manifest_escaped_root_paths"],
            "Manifest linter rejects symlinked intermediate directory unconditionally",
        )

        m_dotdot = sub_root / "m_dotdot.json"
        m_dotdot.write_text(
            json.dumps({
                "files": [
                    {"path": "real_dir/../a.md", "bytes": len(a_bytes), "sha256": a_sha, "public_exportable": True},
                ]
            }),
            encoding="utf-8",
        )
        res_dotdot = lint_cleanroom_directory(sub_root, expected_draft_pmids=None, manifest_path=m_dotdot)
        _expect(
            res_dotdot["cleanroom_lint_verified"] is False
            and "real_dir/../a.md" in res_dotdot["manifest_escaped_root_paths"],
            "Manifest linter rejects in-root '..' parent-traversal path component",
        )

    # 53-55. Rule C3 pattern detectors catch dynamically-assembled synthetic leaks
    syn_url = "".join(("https://", "alpha", "fold", ".ebi.ac.uk", "/api/", "kinase-", "synthetic-test/X00000"))
    syn_qual = "".join(("without ", "high-confidence ", "inhibitory S/T stress sites"))
    syn_ag = "".join(("avi_", "phred", ": 23.45"))
    _expect(FORBIDDEN_RULE_C3_PATTERNS[0][1].search(syn_url) is not None, "Synthetic AFK API URL pattern caught")
    _expect(FORBIDDEN_RULE_C3_PATTERNS[3][1].search(syn_qual) is not None, "Synthetic qualitative tier paraphrase caught")
    _expect(FORBIDDEN_RULE_C3_PATTERNS[4][1].search(syn_ag) is not None, "Synthetic AlphaGenome numeric leak caught")

    # 56-60. Full offline deterministic receipt verification (+ optional live PDB & cleanroom dir checks)
    rec = build_receipt(repo_root)
    _expect(rec["frozen_pins"]["all_frozen_pins_verified"] is True, "All 8 frozen SHA-256 pins verified")
    _expect(rec["switch_dna_and_protein_audit"]["total_construct_site_checks"] == 43, "43 construct-site checks passed")
    _expect(rec["pdb_structural_geometry_pinned"]["total_pinned_pdb_checks"] == 12, "12 pinned PDB geometry checks present")
    _expect(len(rec["design_12_kinase_orthogonality_matrix"]["double_common_mode_hypothesis_without_dividing_backup"]) == 4, "4 Track 2 v2 arms lack dividing-cell backup")
    _expect(rec["design_12_kinase_orthogonality_matrix"]["motif_distinct_dividing_cell_backup_arms"] == ["Y", "Z", "Open-N"], "Exact 3 arms with motif-distinct dividing-cell backup")

    if pdb_dir is not None:
        pdb_live = verify_pdb_geometry_on_disk(pdb_dir)
        require(pdb_live["live_pdb_checks_passed"] == 12, "Expected 12 live PDB checks")
    if cleanroom_dir is not None:
        lint_live = lint_cleanroom_directory(cleanroom_dir, expected_draft_pmids=EXPECTED_GY_TBD_PMIDS, manifest_path=manifest_path)
        require(lint_live["cleanroom_lint_verified"], f"Cleanroom lint failed: {lint_live}")

    return {"self_tests_passed": passed, "status": "PASS"}


def _ranker_successor(archive: bytes, repo_root: Path) -> bytes:
    """Derive the only admissible current receipt from fixed historical evidence."""
    if _sha256_bytes(archive) != ARCHIVED_RECEIPT_SHA256:
        raise ValueError("Historical receipt byte mismatch")
    receipt = json.loads(archive)
    row = receipt["frozen_pins"]["pins"]["scripts/rank_islet1_stacks.py"]
    for field in ("expected_sha256", "actual_sha256"):
        if row[field] != ARCHIVED_RANKER_SHA256:
            raise ValueError("Unexpected archived ranker")
        row[field] = CURRENT_RANKER_SHA256
    registry = (repo_root / "data" / "protocols" / "blueprint_spec_registry.json").read_bytes()
    require(_sha256_bytes(registry) == CURRENT_REGISTRY_SHA256, "Unexpected registry revision")
    catalog = json.loads(registry)["design_catalog"]["open_track"]
    matrix = receipt["design_12_kinase_orthogonality_matrix"]
    archived_registry = "ff42c4d3f68cf72b9fb611d8f1de92f2354d10869c041c49857abfd6717b3567"
    for section in (receipt, matrix):
        require(section["blueprint_spec_registry_sha256"] == archived_registry, "Unexpected archived registry")
        section["blueprint_spec_registry_sha256"] = CURRENT_REGISTRY_SHA256
    for record, arm in zip(matrix["matrix"][6:9], catalog["core_public_families"][:3], strict=True):
        require(record["arm"] == arm["canonical_id"], "Unexpected registry arm order")
        record["registry_safety_switch_raw"] = arm["safety_switch"]
    del receipt["receipt_sha256"]
    receipt["receipt_sha256"] = _sha256_bytes(_canonical_json(receipt).encode("utf-8"))
    data = (json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n").encode("utf-8")
    if _sha256_bytes(data) != CURRENT_RECEIPT_SHA256:
        raise ValueError("Successor receipt byte mismatch")
    return data


def main(argv: Optional[Sequence[str]] = None) -> int:
    class SinglePath(argparse.Action):
        """Reject ambiguous path selections before any computation or output."""
        def __call__(self, parser, namespace, values, option_string=None):
            if not values.strip() or "\x00" in values:
                parser.error(f"{option_string} requires a non-blank path")
            if getattr(namespace, self.dest, None) is not None:
                parser.error(f"{option_string} may only be supplied once")
            setattr(namespace, self.dest, values)

    ap = argparse.ArgumentParser(allow_abbrev=False, description="IIP-0082 / GY-044 fail-closed deterministic verifier")
    ap.add_argument("--repo-root", action=SinglePath, default=None, help="Path to OpenIslet repository")
    ap.add_argument("--pdb-dir", action=SinglePath, default=None, help="Optional directory containing the 6 public RCSB PDB files (defaults to data/structures when present)")
    ap.add_argument("--cleanroom-dir", action=SinglePath, default=None, help="Optional directory to recursively Rule-C3 lint (runs live without mutating receipt_sha256)")
    ap.add_argument("--manifest", action=SinglePath, default=None, help="Optional round manifest JSON binding clean-room lint to all declared public_exportable files")
    action = ap.add_mutually_exclusive_group()
    action.add_argument("--write-receipt", action=SinglePath, default=None, help="Write canonical offline JSON receipt to path")
    action.add_argument("--check", action=SinglePath, default=None, help="Check the installed archive, or a current successor at another path, without writing")
    action.add_argument("--evaluate-stressed-switch-record", action=SinglePath, default=None, help="Evaluate a shadow Stage-0 stressed switch JSON record")
    action.add_argument("--self-test", action="store_true", help="Run all internal self-tests")
    args = ap.parse_args(argv)

    repo_root = _resolve_repo_root(args.repo_root)
    if args.pdb_dir:
        pdb_dir: Optional[Path] = Path(args.pdb_dir).expanduser().resolve()
    elif (repo_root / "data" / "structures" / "1QTN.pdb").is_file():
        pdb_dir = (repo_root / "data" / "structures").resolve()
    else:
        pdb_dir = None
    cleanroom_dir = Path(args.cleanroom_dir).expanduser().resolve() if args.cleanroom_dir else None
    manifest_path = Path(args.manifest).expanduser().resolve() if args.manifest else None

    if args.evaluate_stressed_switch_record is not None:
        rec = _load_json_strict(Path(args.evaluate_stressed_switch_record))
        out = evaluate_stressed_switch_record(rec)
        print(json.dumps(out, indent=2, sort_keys=True))
        return 0 if out["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS" else 2

    if args.self_test:
        st = run_internal_self_tests(repo_root, pdb_dir=pdb_dir, cleanroom_dir=cleanroom_dir, manifest_path=manifest_path)
        print(json.dumps(st, indent=2, sort_keys=True))
        return 0

    archive_path = repo_root / "data" / "extracted" / "iip0082_posttranslational_switch_escape_and_phospho_panel_v0.9.1.json"
    if args.check is not None:
        # The installed name in its resolved parent selects the archive. Other names select successors.
        supplied = Path(args.check).expanduser()
        is_archive = supplied.name == archive_path.name and supplied.parent.resolve() == archive_path.parent.resolve()
        archive_bytes = _read_bytes_lf(archive_path)
        expected = _ranker_successor(archive_bytes, repo_root)
        checked_bytes = _read_bytes_lf(supplied)
        require(checked_bytes == (archive_bytes if is_archive else expected), "Checked receipt byte mismatch")
        checked = json.loads(checked_bytes, object_pairs_hook=_strict_pairs_hook, parse_constant=_reject_nonfinite_constant)
        pinned = json.loads(expected) if is_archive else checked

    receipt = build_receipt(repo_root)
    live_pdb = verify_pdb_geometry_on_disk(pdb_dir) if pdb_dir is not None else None
    live_lint = (
        lint_cleanroom_directory(cleanroom_dir, expected_draft_pmids=EXPECTED_GY_TBD_PMIDS, manifest_path=manifest_path)
        if cleanroom_dir is not None
        else None
    )
    if live_lint is not None:
        require(live_lint["cleanroom_lint_verified"], f"Cleanroom lint failed: {live_lint}")

    if args.write_receipt is not None:
        out_path = Path(args.write_receipt).expanduser().resolve()
        require(out_path != archive_path.resolve() and
                (not out_path.exists() or _sha256_file(out_path) != ARCHIVED_RECEIPT_SHA256),
                "Historical receipt is immutable")
        expected = _ranker_successor(archive_path.read_bytes(), repo_root)
        require((json.dumps(receipt, indent=2, sort_keys=True) + "\n").encode("utf-8") == expected,
                "Current ranker replay mismatch")
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({"status": "WROTE_RECEIPT", "path": str(out_path), "receipt_sha256": receipt["receipt_sha256"]}, indent=2))
        return 0

    if args.check is not None:
        require(
            pinned.get("receipt_sha256") == receipt["receipt_sha256"],
            f"Receipt SHA-256 mismatch: pinned={pinned.get('receipt_sha256')} vs recomputed={receipt['receipt_sha256']}",
        )
        require(_canonical_json(pinned) == _canonical_json(receipt), "Canonical JSON body mismatch on --check")
        st = run_internal_self_tests(repo_root, pdb_dir=pdb_dir, cleanroom_dir=cleanroom_dir, manifest_path=manifest_path)
        print(
            json.dumps(
                {
                    "status": "PASS",
                    "checked_role": "archive" if is_archive else "successor",
                    "checked_file_sha256": _sha256_bytes(checked_bytes),
                    "receipt_sha256": checked["receipt_sha256"],
                    "successor_receipt_sha256": receipt["receipt_sha256"],
                    "self_tests_passed": st["self_tests_passed"],
                    "live_pdb_checks_passed": live_pdb["live_pdb_checks_passed"] if live_pdb else None,
                    "cleanroom_lint_verified": live_lint["cleanroom_lint_verified"] if live_lint else None,
                    "cleanroom_scanned_files": live_lint["scanned_files"] if live_lint else None,
                    "cleanroom_manifest_bound": live_lint["manifest_bound"] if live_lint else None,
                },
                indent=2,
            )
        )
        return 0

    print(json.dumps(receipt, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
