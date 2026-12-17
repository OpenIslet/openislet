#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
IIP-0083 / DEC-165:
Offline Deterministic Cross-Species Phosphosite Conservation Verifier
(Human 9606 vs. Mouse 10090 vs. Canine 9615 `cIslet-1`), `OQ-001` / `Decision
Experiment #1` `HLA-E` Cytoplasmic-Tail Comparator Hardening, and Additive
Primed Host-Effector Co-Culture Hardening (`GATE-51` / `GATE-52` / `OQ-001` / `OQ-009`).

Pure Python stdlib ONLY, ZERO `ast.Assert` nodes, ZERO bare `except:` handlers,
ZERO live HTTP calls during `--check` or `--write-receipt`, ZERO disk writes
during `--check`, strict duplicate-key, non-finite & overflow JSON rejection,
deterministic `-B` vs `-O -B` parity, and strict Zero-LIMS-Touch frozen pins:
  1. Verifies SHA-256 pins of 5 frozen OpenIslet contract/registry files.
  2. Verifies integrity (`snapshot_sha256`, per-accession `sequence_sha256`,
     exact expected `organism_taxid` [9606/10090/9615], and `aa_len`) of all
     58 pinned public UniProtKB (`CC BY 4.0`) ortholog accessions across 20 core
     OpenIslet proteins (`19` aligned human/mouse/dog protein triples + `1`
     human-only `HLA-E` entry without pinned `H2-Qa1`/`DLA-E` accessions).
  3. Replays pure-Python linear Needleman-Wunsch (`match=+4, similar=+1,
     mismatch=-2, gap=-4`, tie-break `diag >= up >= left`), exact linear
     forward-backward optimal-tie ambiguity detection, AND executable Gotoh
     affine-gap sensitivity (selected deterministic affine traces plus exact
     Gotoh forward-backward optimal-tie detection at `gap_open=-10, gap_ext=-1`
     and `gap_open=-8, gap_ext=-1`) across ALL `38` unique human/nonhuman
     protein alignments (`62` aligned sites = `124` aligned site-species
     comparisons; target-sequence `+1 P` adjacency checked directly in the
     target sequence after center mapping), separating them cleanly from the
     `2` curated human-only `HLA-E` cytoplasmic-tail sequence landmarks
     (`S347`, `S357`; `4` mouse/dog slots labeled
     `UNASSESSED_NO_PINNED_ORTHOLOG`):
     - `13` alignment-derived divergent sites: `7` published phosphorylation
       traps (`CASP9 S195/S196/T125`, `CASP8 S305/S387`, `CD274 S283/T285`,
       restoring `Martin et al. 2005 PMID:15703181` for human `CASP9 S195`
       alongside `Serrano & Hardy 2018 PMID:29352269`) + `6` exploratory
       sequence-motif traps (`CASP9 T301`, `ESR1 S559`, `CASP3 S32`,
       `CD47 S316`, `SERPINB9 S72`, `STAT1 S532`).
     - `49` conserved aligned sites: `17` §3A direct canonical-isoform
       published candidate kinase sites (`PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE`,
       incl. `BCL2L11:T116` combining `Luo et al. 2012 PMID:22742832` Fig. 5E
       canonical `BimEL T116` starvation site-level measurement with
       `Lei & Davis 2003 PMID:12591950` `JNK`-mediated `BimL T56` mapping)
       + `1` §3A-ambiguous published candidate with unresolved single-site
       localization (`PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION`:
       `PDX1:S66`, `Boucher et al. 2006 PMID:16407209` `S61` and/or `S66`)
       + `3` §3A-isoform cross-isoform-mapped candidates
       (`CROSS_ISOFORM_MAPPED_CANDIDATE`: `CASP8:S347` mapped from `Q14790-4:S364`
       via exact `+17 aa` shared catalytic-domain suffix crosswalk in
       `Alvarado-Kristensson et al. 2004 PMID:14970175`; `BCL2L11:S104` mapped
       from `O43521-2` `BimL S44` via exact `+60 aa` splice crosswalk in
       `Mac Fhearraigh & Mc Gee 2011 PMID:22071694`; `PTPN2:S52` mapped from
       `P17706-2` `TC45` plasmids via the `381-aa` shared N-terminal sequence
       containing the catalytic domain against canonical `P17706-1` `TC48` in
       `Gao et al. 2023 PMID:37000627`)
       + `8` §3A-species/paralog/multi-site candidates
       (`CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE`: `BCL2L11:S77`,
       `Hubner et al. 2008 PMID:18498746` mouse `BimEL S73` three-serine
       knock-in; `MAFA:T53/T57/S61/S65/T134`, avian `MafA` (`T57`/`T113`)
       mapping in `Sii-Felice et al. 2005 PMID:15963504`, mouse `MafA` mapping
       in `Guo et al. 2010 PMID:20208071` & `Kanai et al. 2011 PMID:21830322`,
       and human functional or joint `T53/T57` readouts in `Kondo et al. 2009`,
       joint human `T53/T57` readout in `Herath et al. 2014 PMID:24442204`,
       functional human `S65` substitution in `El Khattabi et al. 2013
       PMID:23660596`; `MAFB:S70`, family/paralog rationale across `MAFA`
       [`PMID:18042454`], downstream human `MAFB` phosphothreonines
       [`PMID:24442204`], and `c-MAF` [`PMID:25865493`]; `PDX1:T11`, human
       protein-level total-phosphate assay combined with mouse `Pdx1`
       `T11`-localizing constructs in `Ardestani et al. 2014 PMID:24633305`)
       + `20` §3B exploratory conserved sequence-level S/T motifs.
     - `2` separately curated human `HLA-E` cytoplasmic-tail sequence landmarks
       (`S347`, `S357`; NOT the `K/W` determinant tested in `He et al. 2025`
       `PMID:41134633` / `PMC12582296`, reconciled directly against RefSeq
       `NM_005516.6` exon 5/6/7 coordinates where `W346` [mature `W325`]
       straddles exon 6/7 `1059..1061`, `347-353` [mature `326-332`] is the
       conserved central subregion inside exon 7, and `S357` [mature `S336`,
       `1092..1094`] also lies inside exon 7 `1060..1102`).
  4. Provides a hardened fail-closed read-only shadow diagnostic evaluator
     (`release_authorizing = False`, `authority_scope = "SHADOW_DIAGNOSTIC_ONLY"`,
     `live_odds_delta_pp = 0.0`) enforcing a pinned `(arm_id, product_version)`
     registry matched verbatim to committed `4cb3f55` (distinguishing legacy
     `ISLET1_DESIGN_X_V080_REF` [`has_hla_e=True`] from Wave-6
     `ISLET1_DESIGN_X_V090` [`has_hla_e=False`, omits engineered `HLA-E` SCT
     transgene], and `("Open-M", "ISLET1_OPEN_OHAPLO_V1")`), live `GATE-51`
     scope distinguishing canonical live Reference products
     (`LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT`) from retained legacy/candidate
     Reference shadow extensions
     (`PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT`) and excluded Open
     Track arms (`INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY`), a replicate-aware
     proposed shadow completeness/cap mirror of `wetlab_contract.py`'s
     `IL-12/18 SIRPalpha-low CD94-blocked` NK endpoint (exact one-sided 95%
     Student-t multiplier when integer `obs_stage0_independent_lot_replicates_n`
     in `[6, 10000]` is supplied, default normal `1.644854` when omitted,
     unrounded cap comparison `<= 10.0%`, `0.001 <= se <= 3.0` pp, symmetric
     supplied `upper95` agreement `abs(supplied - recomputed) <= 1e-6`, OR
     strictly mutually exclusive typed deferral
     `UNMEASURED_PROVISIONAL_CORE14_DEFERRED_TO_WETLAB_CONTRACT` rejecting any
     simultaneously supplied measured NK keys; authoritative adjudication
     remains in `scripts/wetlab_contract.py`), truly non-holding supplemental
     observation warnings, declared evidence reference echoes, and
     `PASS_SHADOW_ATTESTATION_COMPLETENESS_ONLY` pass semantics.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import os
from pathlib import Path
import sys
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

sys.dont_write_bytecode = True

SCHEMA_VERSION = "iip0083_cross_species_translation_traps_and_effector_priming_v0.9.1"
DECISION_ID = "DEC-165"
CONTRIBUTION_ID = "IIP-0083"

# The archived v0.9.1 receipt stays byte-for-byte intact. The current
# replay may differ only in its ranker provenance and derived digest.
ARCHIVED_RANKER_SHA256 = "80503de41a3cb8dce6cb070feda0cd5c3e586fa44fcb997b20f3b99b8f25cf85"
CURRENT_RANKER_SHA256 = "33da037ac21e7bc9db8755fa3a0e245878eba5974eb76477ab952b72aaa96124"
ARCHIVED_RECEIPT_SHA256 = "bbe97bace258744d8d43e062f8b7846c377727dcf948b03cd76b467a1faa2222"
CURRENT_RECEIPT_SHA256 = "742ec34f9a7f5292ddc819358000fa733ccd7a1eaaa6551cd5db9b90f640b266"

FROZEN_SHA256_PINS: Dict[str, str] = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/rank_islet1_stacks.py": CURRENT_RANKER_SHA256,
    "scripts/verify_track2_v2_open80.py": "8490c7b2ffe1fa9c96b684bb88dedb03fa1dd351fb6faae88f61d737dbe5d61b",
    "data/extracted/ws3_public_section9p1_metadata.json": "24582cbe37dd243bc879eb844d41382951940962b8c2ecdd1e9f31abd0af7d7f",
    "data/extracted/ws7_open80_receipt.json": "149d0e38331e2e12f4e45691ef43f184854381a7cd74725f50fc4e468dcef8d9",
}

# Verified directly against committed stage0_master_gate_topology_v0.9.1.json (4cb3f55):
# GATE-51 applies ONLY to the 6 Reference Track arms and is explicitly forbidden/excluded on the 6 Open Track arms.
REFERENCE_TRACK_ARMS: Tuple[str, ...] = ("A", "B", "X", "Y", "D", "Z")
OPEN_TRACK_ARMS: Tuple[str, ...] = ("Open-S", "Open-N", "Open-C", "Open-M", "O-miR-Open", "Arm-Z-Open-EP")
ALL_12_ARMS: Tuple[str, ...] = REFERENCE_TRACK_ARMS + OPEN_TRACK_ARMS

# Pinned supported (arm_id, product_version) registry matched verbatim to OpenIslet commit 19d0c69 (IIP-0081 / GATE-52)
# (stage0_master_gate_topology_v0.9.1.json, blueprint_spec_registry.json, iip0059 & iip0060 side contracts).
SUPPORTED_KW_B_PRODUCTS: Dict[Tuple[str, str], Dict[str, Any]] = {
    ("A", "ISLET1_DESIGN_A_V080_REF"): {"track": "reference", "has_hla_e": True, "gate51_applicable": True, "gate51_scope_basis": "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("A", "ISLET1_DESIGN_A_V090_TBP_CANDIDATE"): {"track": "reference", "has_hla_e": True, "gate51_applicable": True, "gate51_scope_basis": "PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("B", "ISLET1_DESIGN_B_V090"): {"track": "reference", "has_hla_e": False, "gate51_applicable": True, "gate51_scope_basis": "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("B", "ISLET1_DESIGN_B_V080_CORE"): {"track": "reference", "has_hla_e": False, "gate51_applicable": True, "gate51_scope_basis": "PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("X", "ISLET1_DESIGN_X_V090"): {"track": "reference", "has_hla_e": False, "gate51_applicable": True, "gate51_scope_basis": "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("X", "ISLET1_DESIGN_X_V080_REF"): {"track": "reference", "has_hla_e": True, "gate51_applicable": True, "gate51_scope_basis": "PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("Y", "ISLET1_DESIGN_Y_V3"): {"track": "reference", "has_hla_e": True, "gate51_applicable": True, "gate51_scope_basis": "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("D", "ISLET1_DESIGN_D1B_LEAN_K2"): {"track": "reference", "has_hla_e": False, "gate51_applicable": True, "gate51_scope_basis": "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("Z", "ISLET1_ARM_Z_ENSC_V090"): {"track": "reference", "has_hla_e": True, "gate51_applicable": True, "gate51_scope_basis": "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("Open-S", "D-Open-v2"): {"track": "open", "has_hla_e": False, "gate51_applicable": False, "gate51_scope_basis": "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("Open-N", "O-Null-v2"): {"track": "open", "has_hla_e": False, "gate51_applicable": False, "gate51_scope_basis": "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY", "gate52_applicable": True, "omir_tcell_applicable": False},
    ("Open-C", "X-Open-v2"): {"track": "open", "has_hla_e": False, "gate51_applicable": False, "gate51_scope_basis": "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("Open-M", "ISLET1_OPEN_OHAPLO_V1"): {"track": "open", "has_hla_e": False, "gate51_applicable": False, "gate51_scope_basis": "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY", "gate52_applicable": False, "omir_tcell_applicable": False},
    ("O-miR-Open", "O-miR-Open"): {"track": "open", "has_hla_e": False, "gate51_applicable": False, "gate51_scope_basis": "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY", "gate52_applicable": False, "omir_tcell_applicable": True},
    ("Arm-Z-Open-EP", "Arm-Z-Open-EP"): {"track": "open", "has_hla_e": False, "gate51_applicable": False, "gate51_scope_basis": "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY", "gate52_applicable": True, "omir_tcell_applicable": False},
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

# Proposed shadow completeness/cap mirror of frozen wetlab_contract.py (lines 20, 121, 332, 2446-2532, 3482-3495, 3534-3546, 4078-4108, 4147-4151)
# and wetlab_endpoint_contract_v0.9.0.json (lines 1267-1276):
# Authoritative adjudication and routing/compatibility logic remain strictly in scripts/wetlab_contract.py.
BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MAX_PCT = 10.0
BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MIN_SE_PCT = 0.001
BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MAX_SE_PCT = 3.0
STAGE0_MIN_INDEPENDENT_LOT_REPLICATES = 6
STAGE0_MAX_INDEPENDENT_LOT_REPLICATES = 10000
SUPPLIED_NK_UPPER95_TOL = 1e-6
WETLAB_CONTRACT_CRIT_95_MULT = 1.644854
NK_SHADOW_DEFERRED_STATUS = "UNMEASURED_PROVISIONAL_CORE14_DEFERRED_TO_WETLAB_CONTRACT"

MEASURED_NK_KEYS: frozenset[str] = frozenset({
    "obs_il12_il18_sirpa_low_nk_lysis_pct",
    "obs_il12_il18_sirpa_low_nk_lysis_se",
    "obs_il12_il18_sirpa_low_nk_lysis_upper95",
    "obs_il12_il18_sirpa_low_nk_lysis_upper95_pct",
    "obs_stage0_independent_lot_replicates_n",
    "cd94_blocked_sirpa_low_provenance",
    "nk_assay_evidence_id",
    "nk_counterscreen_evidence_id",
})

# Pinned UniProtKB human BIM_L (O43521-2, 138 aa) isoform sequence for deterministic splice crosswalk
# against O43521-1 (BIM_EL, 198 aa, stored in kw_b_uniprot_ortholog_sequences_v0.9.1.json):
# O43521-2 == O43521-1[:41] + O43521-1[101:] (exact 60-aa internal exon O43521-1[42..101] spliced out).
HUMAN_BIM_L_ISOFORM_ACCESSION = "O43521-2"
HUMAN_BIM_L_ISOFORM_LEN = 138
HUMAN_BIM_L_ISOFORM_SHA256 = "b93bad2d0b216633c3deea0332064fd2932ad74e2c6c83526628edfc0e45227f"
HUMAN_BIM_L_ISOFORM_SEQUENCE = (
    "MAKQPSDVSSECDREGRQLQPAERPPQLRPGAPTSLQTEPQDRSPAPMSCDKSTQTPSPPCQAFNHYLS"
    "AMASMRQAEPADMRPEIWIAQELRRIGDEFNAYYARRVFLNNYQAAEDHPRMVILRLLRYIVRLVWRMH"
)

# Pinned UniProtKB human CASP8 Isoform 4 (Q14790-4, 496 aa) sequence for deterministic
# isoform crosswalk against canonical Q14790-1 (479 aa, stored in kw_b_uniprot_ortholog_sequences_v0.9.1.json):
# exact 281-aa shared catalytic-domain suffix Q14790-1[198:] == Q14790-4[215:] (+17 aa offset),
# mapping Alvarado-Kristensson et al. 2004 (PMID:14970175) Q14790-4:S364 -> Q14790-1:S347 (LKCPSLAGK).
HUMAN_CASP8_ISOFORM4_ACCESSION = "Q14790-4"
HUMAN_CASP8_ISOFORM4_LEN = 496
HUMAN_CASP8_ISOFORM4_SHA256 = "7fcb36afe4921f198328fef145e10e3b05efae0cb055a2fa28c8d57d9921aa6f"
HUMAN_CASP8_ISOFORM4_SEQUENCE = (
    "MDFSRNLYDIGEQLDSEDLASLKFLSLDYIPQRKQEPIKDALMLFQRLQEKRMLEESNLS"
    "FLKELLFRINRLDLLITYLNTRKEEMERELQTPGRAQISAYRFHFCRMSWAEANSQCQTQ"
    "SVPFWRRVDHLLIRVMLYQISEEVSRSELRSFKFLLQEEISKCKLDDDMNLLDIFIEMEK"
    "RVILGEGKLDILKRVCAQINKSLLKIINDYEEFSKGEELCGVMTISDSPREQDSESQTLD"
    "KVYQMKSKPRGYCLIINNHNFAKAREKVPKLHSIRDRNGTHLDAGALTTTFEELHFEIKP"
    "HDDCTVEQIYEILKIYQLMDHSNMDCFICCILSHGDKGIIYGTDGQEAPIYELTSQFTGL"
    "KCPSLAGKPKVFFIQACQGDNYQKGIPVETDSEEQPYLEMDLSSPQTRYIPDEADFLLGM"
    "ATVNNCVSYRNPAEGTWYIQSLCQSLRERCPRGDDILTILTEVNYEVSNKDDKKNMGKQM"
    "PQPTFTLRKKLVFPSD"
)

# Pinned UniProtKB human PTPN2 Isoform 2 (TC45, P17706-2, 387 aa) sequence for deterministic
# isoform crosswalk against canonical P17706-1 (TC48, 415 aa, stored in kw_b_uniprot_ortholog_sequences_v0.9.1.json):
# exact 381-residue shared N-terminal sequence containing the catalytic domain P17706-1[:381] == P17706-2[:381] (offset 0;
# UniProt P17706-1 phosphatase domain aa 5..275, extending into the regulatory tail),
# mapping Gao et al. 2023 (Cell Rep, PMID:37000627, PMC10544673, Key Resources / Fig. 4) TC45 (P17706-2:S52)
# plasmids -> canonical TC48 (P17706-1:S52, identical 9-mer YRDVSPYDH).
HUMAN_PTPN2_TC45_ISOFORM_ACCESSION = "P17706-2"
HUMAN_PTPN2_TC45_ISOFORM_LEN = 387
HUMAN_PTPN2_TC45_ISOFORM_SHA256 = "b8ef29fabf5c79b589545cb673dcddd6d523416cbf720ccf3451fd051a542804"
HUMAN_PTPN2_TC45_ISOFORM_SEQUENCE = (
    "MPTTIEREFEELDTQRRWQPLYLEIRNESHDYPHRVAKFPENRNRNRYRDVSPYDHSRVK"
    "LQNAENDYINASLVDIEEAQRSYILTQGPLPNTCCHFWLMVWQQKTKAVVMLNRIVEKES"
    "VKCAQYWPTDDQEMLFKETGFSVKLLSEDVKSYYTVHLLQLENINSGETRTISHFHYTTW"
    "PDFGVPESPASFLNFLFKVRESGSLNPDHGPAVIHCSAGIGRSGTFSLVDTCLVLMEKGD"
    "DINIKQVLLNMRKYRMGLIQTPDQLRFSYMAIIEGAKCIKGDSSIQKRWKELSKEDLSPA"
    "FDHSPNKIMTEKYNGNRIGLEEEKLTGDRCTGLSSKMQDTMEENSESALRKRIREDRKAT"
    "TAQKVQQMKQRLNENERKRKRPRLTDT"
)

PASS_VERDICT = "PASS_SHADOW_ATTESTATION_COMPLETENESS_ONLY"
HOLD_VERDICT = "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"

# (gene, human_acc, mouse_acc, dog_acc, [(site, pos_1based, req_proline, provenance_tier, pmids)])
# provenance_tier:
#   - "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE": published direct canonical-isoform phosphorylation site with
#     live-verified PubMed PMIDs (note: conserved alignment does NOT validate species-level phosphorylation
#     transfer or exact-chimera response)
#   - "PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION": published candidate phosphorylation locus where the
#     cited primary study reports phosphorylation across two neighboring sites without resolving single-residue
#     exclusivity (e.g., PDX1 S61 and/or S66 in Boucher et al. 2006 PMID:16407209)
#   - "CROSS_ISOFORM_MAPPED_CANDIDATE": published biochemical phosphorylation resolved on a non-canonical isoform
#     and mapped by exact verified isoform correspondence to the canonical isoform tracked here (e.g., Q14790-4
#     CASP8 S364 -> Q14790-1 S347 via +17 aa shared catalytic-domain suffix in Alvarado-Kristensson et al. 2004
#     PMID:14970175; O43521-2 BimL S44 -> O43521-1 BimEL S104 via +60 aa splice offset in Mac Fhearraigh & Mc Gee
#     2011 PMID:22071694; P17706-2 PTPN2 TC45 S52 -> P17706-1 TC48 S52 via the 381-residue shared N-terminal
#     sequence containing the catalytic domain in Gao et al. 2023 PMID:37000627; direct canonical-isoform site resolution pending)
#   - "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE": published phosphorylation candidate whose site-resolving
#     evidence comes from a non-human ortholog substrate, a paralog/family member, a multi-site knock-in or joint
#     phospho-readout, and/or functional substitution without an isolated direct single-site measurement on the
#     canonical human protein (BCL2L11:S77, MAFA:T53/T57/S61/S65/T134, MAFB:S70, PDX1:T11)
#   - "CURATED_HUMAN_HLAE_TAIL_LANDMARK": human HLA-E cytoplasmic-tail sequence landmark only (NOT the K/W determinant
#     tested in He et al. 2025 PMID:41134633 / PMC12582296; no pinned mouse/dog comparator accession in snapshot)
#   - "EXPLORATORY_SEQUENCE_MOTIF": sequence-level S/T conservation record only (no distinct published kinase PTM)
TARGETS: Tuple[Tuple[str, str, Optional[str], Optional[str], Tuple[Tuple[str, int, bool, str, Tuple[str, ...]], ...]], ...] = (
    ("CASP3", "P42574", "P70677", "Q8MKI5", (
        ("S29", 29, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S32", 32, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S150", 150, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("14970175", "29414778")),
        ("T174", 174, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("23599180",)),
        ("S176", 176, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("23599180",)),
    )),
    ("ESR1", "P03372", "P19785", "A0A8I3MAV6", (
        ("S305", 305, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("28306507", "30659843")),
        ("T311", 311, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("12138194",)),
        ("S341", 341, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S559", 559, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("CASP8", "Q14790", "O89110", "Q38JA9", (
        ("T263", 263, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("21183680",)),
        ("S305", 305, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("24484936",)),
        ("S347", 347, False, "CROSS_ISOFORM_MAPPED_CANDIDATE", ("14970175",)),
        ("S387", 387, True, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("20937773", "24484936")),
    )),
    ("CASP9", "P55211", "Q8C3Q9", "A0A8I3MCG3", (
        ("T125", 125, True, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("12792650", "17466630")),
        ("S183", 183, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("29352269",)),
        ("S195", 195, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("15703181", "29352269")),
        ("S196", 196, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("9812896", "10529400")),
        ("T301", 301, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("FKBP1A", "P62942", "P26883", "A0A8I3NXR7", (
        ("S9", 9, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S78", 78, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("T86", 86, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("SERPINB9", "P50453", "O08797", "A0A8I3RZQ3", (
        ("S72", 72, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S366", 366, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("CD274", "Q9NZQ7", "Q9EP73", "E2RKZ5", (
        ("S195", 195, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("30118680",)),
        ("T210", 210, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("34315872",)),
        ("S279", 279, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("33879767",)),
        ("S283", 283, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("33879767",)),
        ("T285", 285, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("35385574",)),
    )),
    ("CD47", "Q08722", "A0A2R8VK70", "A0A8I3PM61", (
        ("S316", 316, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("HLA-E", "P13747", None, None, (
        ("S347", 347, False, "CURATED_HUMAN_HLAE_TAIL_LANDMARK", ("37140910", "41134633")),
        ("S357", 357, False, "CURATED_HUMAN_HLAE_TAIL_LANDMARK", ("37140910", "41134633")),
    )),
    ("STAT1", "P42224", "P42225", "A0A8I3PX00", (
        ("T54", 54, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S532", 532, True, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S727", 727, True, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("21937453", "41522348")),
        ("S745", 745, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("BCL2L11", "O43521", "O54918", "A0A8I3N200", (
        ("S69", 69, True, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("14555991", "18498746")),
        ("S77", 77, True, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("18498746",)),
        ("S104", 104, True, "CROSS_ISOFORM_MAPPED_CANDIDATE", ("22071694",)),
        ("T116", 116, True, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("22742832", "12591950")),
    )),
    ("BBC3", "Q9BXH1", "Q99ML1", "A0A8I3MGC5", (
        ("S10", 10, True, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("21364664", "21997190")),
        ("S96", 96, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S106", 106, True, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("MAFA", "Q8NHW3", "Q8CF90", "A0A8I3NWP4", (
        ("T53", 53, True, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("20208071", "21830322", "24442204")),
        ("T57", 57, True, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("15963504", "19407223", "20208071", "24442204")),
        ("S61", 61, False, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("20208071", "21830322")),
        ("S65", 65, True, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("20208071", "21830322", "23660596")),
        ("T134", 134, True, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("15963504", "19407223", "23660596")),
    )),
    ("MAFB", "Q9Y5Q3", "P54841", "A0A8I3Q7X9", (
        ("S70", 70, True, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("18042454", "24442204", "25865493")),
    )),
    ("PDX1", "P52945", "P52946", "E2RI92", (
        ("T11", 11, False, "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE", ("24633305",)),
        ("S66", 66, True, "PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION", ("16407209",)),
    )),
    ("TXNIP", "Q9H3M7", "Q8BG60", "A0A8I3NKV1", (
        ("S113", 113, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("T153", 153, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S308", 308, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("23453806",)),
        ("S346", 346, True, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S358", 358, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("TNFAIP3", "P21580", "Q60769", "A0A8I3RUY7", (
        ("S220", 220, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S381", 381, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("17709380",)),
    )),
    ("PTPN2", "P17706", "Q06180", "A0A8I3MZ64", (
        ("S52", 52, False, "CROSS_ISOFORM_MAPPED_CANDIDATE", ("37000627",)),
        ("S72", 72, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("EIF2S1", "P05198", "Q6ZWX6", "A0A8I3MV19", (
        ("S52", 52, False, "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", ("9930704",)),
        ("S86", 86, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
    ("SIRPA", "P78324", "P97797", "A0A8I3S2M3", (
        ("S406", 406, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("S407", 407, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
        ("T428", 428, False, "EXPLORATORY_SEQUENCE_MOTIF", ()),
    )),
)

SITE_SOURCE_NOTES: Dict[Tuple[str, str], str] = {
    ("BCL2L11", "S77"): "Cross-species / paralog / multi-site mapped candidate: Hubner et al. 2008 (Mol Cell, PMID:18498746, PMC2453504) tested mouse BimEL S73 (UniProt O54918:S73, 9-mer FATRSPLFI, aligned to canonical human O43521-1:S77, identical 9-mer FATRSPLFI) as part of a three-serine ERK1/2 phosphorylation-site knock-in mutant rather than as an isolated canonical human single-site mutation; isolated canonical human single-site characterization and cross-species transfer remain unvalidated.",
    ("BCL2L11", "S104"): "Cross-isoform-mapped candidate: Mac Fhearraigh & Mc Gee 2011 (Cell Cycle, PMID:22071694) report in-vitro Cdk1/cyclin B1 phosphorylation of BimEL and BimL with exact site identification at BimL Ser44 (UniProt O43521-2:S44, 138 aa, 9-mer PQDRSPAPM), mapped via the exact +60 aa splice crosswalk (O43521-1[42..101] spliced out) to canonical BimEL S104 (O43521-1:S104, 198 aa, 9-mer DTDRSPAPM; downstream DRSPAPM conserved, upstream -4..-3 spans the splice junction PQ vs DT); direct residue-resolved mapping on full-length BimEL and cross-species transfer remain unvalidated.",
    ("BCL2L11", "T116"): "Canonical BIM_EL T116 site measurement plus short-isoform JNK kinase assignment: Luo et al. 2012 (Mol Cell, PMID:22742832, PMC3419265, Fig. 5E) provide canonical BIM_EL T116 (O43521-1:T116, 9-mer KSTQTPSPP) site-level phosphorylation measurement during starvation (anti-pT116 blot on transfected BimEL vs BimEL-T116A; Fig. 5E does not itself assign direct JNK1 enzyme causality); Lei & Davis 2003 (PNAS, PMID:12591950, PMC151358) established JNK-mediated phosphorylation mapped to short-isoform BIM_L T56 (O43521-2:T56, identical 9-mer KSTQTPSPP -> O43521-1:T116 via +60 aa splice crosswalk).",
    ("CASP8", "S305"): "Matthess 2014 (PMID:24484936) reports sequential Cdk1/Plk1 phosphorylation regulating mitotic cell death; cross-species and chimeric iCasp8 functional polarity remain unmeasured.",
    ("CASP8", "S347"): "Cross-isoform-mapped candidate: Alvarado-Kristensson et al. 2004 (J Exp Med, PMID:14970175) identified p38-MAPK phosphorylation at S364 on human CASP8 isoform 4 (UniProt Q14790-4:S364, 496 aa, 9-mer LKCPSLAGK), mapped via the verified exact +17 aa shared catalytic-domain suffix crosswalk (Q14790-1[198:] == Q14790-4[215:], 281 aa) to canonical CASP8 isoform 1 S347 (Q14790-1:S347, 479 aa, identical 9-mer LKCPSLAGK); direct canonical-isoform and chimeric iCasp8 transfer remain unvalidated.",
    ("CASP8", "S387"): "Matthess 2010/2014 (PMID:20937773, 24484936) report mitotic procaspase-8 regulation via Cdk1/cyclin B1; cross-species and chimeric iCasp8 functional polarity remain unmeasured.",
    ("CASP9", "S183"): "Serrano & Hardy 2018 (PMID:29352269) report PKA phosphorylation at conserved S183 while separating direct phosphorylation from measured functional inhibition; maps to Design A v0.8.0 aa 163 vs V090 aa 162.",
    ("CASP9", "S195"): "Martin et al. 2005 (J Biol Chem, PMID:15703181) directly reported human PKA phosphorylation at S195, while Serrano & Hardy 2018 (PMID:29352269) distinguish biochemical phosphorylation from functional inhibition; PDB 1JXQ REMARK 999 SER195 denotes canonical S196.",
    ("CASP9", "S196"): "Human-specific AKT site (PMID:9812896, 10529400); maps to Design A v0.8.0 aa 176 (396 aa) vs V090 aa 175 (395 aa).",
    ("CD47", "S316"): "Canine accession A0A8I3PM61 (310 aa) is an unreviewed TrEMBL record terminating at KAVEEPLNE; a single unreviewed TrEMBL entry does not establish whole-species Form-4 exon absence without transcript or curated isoform evidence.",
    ("HLA-E", "S347"): "Curated human P13747 cytoplasmic-tail landmark (precursor S347 = mature S326; RefSeq NM_005516.6 mRNA 1062..1064 inside exon 7 [1060..1102], N-terminus of the conserved central cytoplasmic-tail subregion 347-353 / mature 326-332 in He et al. 2025 Fig. 1). Neither S347 nor S357 is the K/W determinant tested in He et al. 2025 (PMID:41134633 / PMC12582296); mouse H2-Qa1 and canine DLA-E are omitted from the 58-accession snapshot (UNASSESSED_NO_PINNED_ORTHOLOG).",
    ("HLA-E", "S357"): "Curated human P13747 C-terminal 6-mer landmark (precursor S357 = mature S336, SESHSL; RefSeq NM_005516.6 mRNA 1092..1094), lying INSIDE exon 7 (1060..1102) downstream of the conserved 347-353 (mature 326-332) central subregion. Neither S347 nor S357 is the K/W determinant tested in He et al. 2025 (PMID:41134633 / PMC12582296); mouse/dog comparators omitted from snapshot (UNASSESSED_NO_PINNED_ORTHOLOG).",
    ("MAFA", "T53"): "Cross-species / paralog / multi-site mapped candidate: Guo et al. 2010 (J Biol Chem, PMID:20208071, Fig. 1) and Kanai et al. 2011 (J Mol Endocrinol, PMID:21830322, Methods p. 120) analyzed mouse MafA (UniProt Q8CF90:T53, SLSSTPLST) substrates mapped to conserved human MAFA Q8NHW3:T53; Herath et al. 2014 (Blood Cancer J, PMID:24442204, Fig. 1d) reported a joint T53/T57 phospho-readout on human MAFA rather than an isolated single-site human T53 measurement.",
    ("MAFA", "T57"): "Cross-species / paralog / multi-site mapped candidate: Sii-Felice et al. 2005 (FEBS Lett, PMID:15963504) mapped avian MafA T57 and T113, corresponding to human T57 and T134. Kondo et al. 2009 (Mol Endocrinol, PMID:19407223, citing Sii-Felice et al. as ref. 43) tested functional effects of substitutions in human MAFA on reporter activity, protein abundance, and degradation (leaving direct p38 action unresolved); Guo et al. 2010 (J Biol Chem, PMID:20208071) analyzed mouse MafA (Q8CF90); Herath et al. 2014 (Blood Cancer J, PMID:24442204, Fig. 1d) reported a joint T53/T57 phosphoepitope on human MAFA rather than an isolated single-site human T57 phosphosite measurement.",
    ("MAFA", "S61"): "Cross-species / paralog / multi-site mapped candidate: Guo et al. 2010 (J Biol Chem, PMID:20208071, Fig. 1) and Kanai et al. 2011 (J Mol Endocrinol, PMID:21830322, Methods p. 120) analyzed mouse MafA (UniProt Q8CF90:S61, TPCSSVPSS) substrates mapped to conserved human MAFA Q8NHW3:S61; direct single-site measurement on human MAFA remains pending.",
    ("MAFA", "S65"): "Cross-species / paralog / multi-site mapped candidate: Guo et al. 2010 (J Biol Chem, PMID:20208071, Fig. 1) and Kanai et al. 2011 (J Mol Endocrinol, PMID:21830322, Methods p. 120) analyzed mouse MafA (UniProt Q8CF90:S65, SVPSSPSFC) substrates mapped to conserved human MAFA Q8NHW3:S65; El Khattabi et al. 2013 (Mol Endocrinol, PMID:23660596) tested human MAFA S65 substitution functionally rather than direct site-specific human S65 phosphorylation measurement.",
    ("MAFA", "T134"): "Cross-species / paralog / multi-site mapped candidate: Sii-Felice et al. 2005 (FEBS Lett, PMID:15963504) mapped avian MafA T57 and T113, corresponding to human T57 and T134. Kondo et al. 2009 (Mol Endocrinol, PMID:19407223, citing Sii-Felice et al. as ref. 43) tested functional effects of substitutions in human MAFA on stability and degradation (leaving direct p38 action unresolved); El Khattabi & Sharma 2013 (Mol Endocrinol, PMID:23660596, Figs. 1, 4-6) demonstrated residue-dependent human MAFA degradation and ubiquitination responses rather than isolated direct human T134 phosphosite measurement.",
    ("MAFB", "S70"): "Cross-species / paralog / multi-site mapped candidate (paralog/family-mapped rationale): Rocques et al. 2007 (Mol Cell, PMID:18042454) mapped sequential GSK3 sites on paralog MAFA, Herath et al. 2014 (Blood Cancer J, PMID:24442204, Fig. 1c) measured two downstream phosphothreonines on human MAFB (not S70 directly), and Niceta et al. 2015 (Am J Hum Genet, PMID:25865493, Fig. 2) examined paralog c-MAF (including modeling its priming site). The priming-site interpretation FOR sequential GSK3 phosphorylation (not phosphorylated by GSK3 itself) is family-level; direct measurement of human MAFB S70 (Q9Y5Q3:S70, SVPSSPSFS) and cross-species transfer remain pending.",
    ("PDX1", "T11"): "Cross-species / paralog / multi-site mapped candidate: Ardestani et al. 2014 (Nat Med, PMID:24633305) reported total-phosphate phosphorylation on purified human PDX1 (Suppl. Fig. 4f), whereas T11-specific localization (Suppl. Fig. 4h, GST-PDX1 WT/variants) used mouse Pdx1 (UniProt P52946:T11, YYAATQLYK) constructs mapped to conserved human PDX1 P52945:T11 (YYAATQLYK); site-resolved phosphorylation on human PDX1 substrate remains pending.",
    ("PDX1", "S66"): "Ambiguous site localization: Boucher et al. 2006 (J Biol Chem, PMID:16407209) report GSK3-dependent degradation mediated by phosphorylation on Ser61 and/or Ser66 in pancreatic beta-cells without resolving single-residue exclusivity; tracked in dedicated PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION tier, and conserved alignment does not validate cross-species phosphorylation transfer.",
    ("PTPN2", "S52"): "Cross-isoform-mapped candidate: Gao et al. 2023 (Cell Rep, PMID:37000627, PMC10544673, Key Resources / Fig. 4) tested human TCPTP TC45 (UniProt P17706-2, 387 aa) plasmids rather than canonical TC48 (UniProt P17706-1, 415 aa). Both share the 381-residue shared N-terminal sequence containing the catalytic domain (P17706-1[:381] == P17706-2[:381]; UniProt phosphatase domain 5..275, extending into the regulatory tail) and identical 9-mer YRDVSPYDH at S52 (pinned under ptpn2_isoform_crosswalk), while the shared peptide does not resolve canonical TC48 in an endogenous sample without a TC48-specific assay.",
}

SIMILAR = {
    frozenset(("S", "T")), frozenset(("D", "E")), frozenset(("K", "R")),
    frozenset(("I", "L")), frozenset(("I", "V")), frozenset(("L", "V")),
    frozenset(("F", "Y")), frozenset(("N", "Q")), frozenset(("A", "G")),
}
SIMILAR_PAIRS: Set[Tuple[str, str]] = {(x, y) for p in SIMILAR for x in p for y in p if x != y}

AFFINE_TEST_SETTINGS: Tuple[Tuple[int, int], ...] = (
    (-10, -1),
    (-8, -1),
)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED IIP-0083 VERIFIER ERROR: {msg}")


def _strict_pairs_hook(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"DUPLICATE_JSON_KEY: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"NONFINITE_JSON_CONSTANT: {token!r}")


def _is_nonempty_str(val: Any) -> bool:
    return isinstance(val, str) and len(val.strip()) > 0


def _is_finite_real(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    try:
        fv = float(val)
    except OverflowError:
        return False
    return math.isfinite(fv)


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for regularized incomplete beta (verbatim float path from 4cb3f55:scripts/wetlab_contract.py:2446-2486)."""
    max_it = 240
    eps = 3.0e-15
    fpmin = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_it + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        del_v = d * c
        h *= del_v
        if abs(del_v - 1.0) < eps:
            return h
    return h


def _reg_inc_beta(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def student_t_cdf(t_val: float, df: float) -> float:
    if df <= 0.0 or not math.isfinite(df) or not math.isfinite(t_val):
        raise ValueError("student_t_cdf requires finite positive df and finite t_val")
    x = df / (df + t_val * t_val)
    ib = _reg_inc_beta(0.5 * df, 0.5, x)
    return 1.0 - 0.5 * ib if t_val >= 0.0 else 0.5 * ib


def student_t_ppf(p: float, df: float) -> float:
    if not (0.0 < p < 1.0) or not math.isfinite(df) or df <= 0.0:
        raise ValueError("student_t_ppf requires p in (0, 1) and finite df > 0")
    if abs(p - 0.5) < 1e-15:
        return 0.0
    if p < 0.5:
        return -student_t_ppf(1.0 - p, df)
    lo, hi = 0.0, 200.0
    while student_t_cdf(hi, df) < p:
        hi *= 2.0
    for _ in range(96):
        mid = 0.5 * (lo + hi)
        if student_t_cdf(mid, df) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def student_t_ppf_one_sided_95(df: float) -> float:
    """Exact one-sided 95% Student-t critical value t_{0.95, df} matching 4cb3f55:scripts/wetlab_contract.py:2530-2532."""
    return student_t_ppf(0.95, df)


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


def _resolve_snapshot_path(explicit: Optional[str], repo_root: Path) -> Path:
    if explicit:
        return Path(explicit).expanduser().resolve()
    for name in ("iip0083_uniprot_ortholog_sequences_v0.9.1.json", "kw_b_uniprot_ortholog_sequences_v0.9.1.json"):
        sibling = Path(__file__).resolve().parent / name
        if sibling.is_file():
            return sibling
        in_repo = repo_root / "data" / "extracted" / name
        if in_repo.is_file():
            return in_repo
    require(False, f"Missing pinned UniProt snapshot in {Path(__file__).resolve().parent} or {repo_root / 'data' / 'extracted'}")
    return repo_root / "data" / "extracted" / "iip0083_uniprot_ortholog_sequences_v0.9.1.json"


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


def _expected_taxid_map() -> Dict[str, int]:
    out: Dict[str, int] = {}
    for _, h_acc, m_acc, d_acc, _ in TARGETS:
        out[h_acc] = 9606
        if m_acc:
            out[m_acc] = 10090
        if d_acc:
            out[d_acc] = 9615
    return out


def verify_uniprot_snapshot_doc(doc: Mapping[str, Any], snapshot_name: str = "<in-memory>") -> Tuple[Dict[str, str], Dict[str, Any]]:
    require(isinstance(doc, Mapping), "UniProt snapshot must be a JSON object")
    claimed_sha = str(doc.get("snapshot_sha256", ""))
    body = {k: v for k, v in doc.items() if k != "snapshot_sha256"}
    actual_sha = _sha256_bytes(_canonical_json(body).encode("utf-8"))
    require(claimed_sha == actual_sha, f"UniProt snapshot_sha256 mismatch: {claimed_sha} != {actual_sha}")

    entries = doc.get("entries")
    require(isinstance(entries, Mapping), "Missing entries map in UniProt snapshot")
    expected_taxids = _expected_taxid_map()
    require(len(entries) == len(expected_taxids), f"Expected {len(expected_taxids)} accessions, got {len(entries)}")

    seqs: Dict[str, str] = {}
    canine_trembl_count = 0
    canine_total = 0
    for acc, exp_taxid in sorted(expected_taxids.items()):
        require(acc in entries, f"Missing accession {acc} in UniProt snapshot")
        ent = entries[acc]
        require(isinstance(ent, Mapping), f"{acc}: entry must be a JSON object")
        got_taxid = ent.get("organism_taxid")
        require(
            isinstance(got_taxid, int) and not isinstance(got_taxid, bool) and got_taxid == exp_taxid,
            f"{acc}: expected organism_taxid {exp_taxid}, got {got_taxid!r}",
        )
        seq = str(ent["sequence"])
        require(len(seq) == int(ent["aa_len"]), f"{acc}: aa_len mismatch")
        require(_sha256_bytes(seq.encode("ascii")) == str(ent["sequence_sha256"]), f"{acc}: sequence_sha256 mismatch")
        seqs[acc] = seq
        if exp_taxid == 9615:
            canine_total += 1
            if "trembl" in str(ent.get("entry_type", "")).lower() or "unreviewed" in str(ent.get("entry_type", "")).lower():
                canine_trembl_count += 1

    return seqs, {
        "snapshot_file": snapshot_name,
        "fetched_utc": doc.get("fetched_utc"),
        "total_accessions_verified": len(seqs),
        "human_accessions": 20,
        "mouse_accessions": 19,
        "canine_accessions": canine_total,
        "canine_unreviewed_trembl_count": canine_trembl_count,
        "omitted_orthologs_note": (
            "Mouse H2-Qa1 and canine non-classical MHC-E/DLA-79 comparators (DEC-009 names DLA-79 as the proposed "
            "cIslet-1 SCT component while leaving functional equivalence open; DLA-E is also unpinned) are omitted "
            "from the 58-accession snapshot; HLA-E comparator slots are labeled UNASSESSED_NO_PINNED_ORTHOLOG."
        ),
        "taxids_verified": True,
        "snapshot_sha256": claimed_sha,
    }


def load_and_verify_uniprot_snapshot(snapshot_path: Path) -> Tuple[Dict[str, str], Dict[str, Any]]:
    doc = _load_json_strict(snapshot_path)
    return verify_uniprot_snapshot_doc(doc, snapshot_name=snapshot_path.name)


def nw_global_align(a: str, b: str, gap: int = -4) -> Tuple[str, str]:
    """
    Pure-Python linear-gap Needleman-Wunsch global pairwise alignment.
    Scoring: match=+4, similar=+1 (9 physicochemical pairs), mismatch=-2, gap=-4.
    Deterministic traceback tie-break: diag >= up (gap in b) >= left (gap in a).
    """
    n, m = len(a), len(b)
    dp = [gap * j for j in range(m + 1)]
    tb = [bytearray(m + 1) for _ in range(n + 1)]
    sim = SIMILAR_PAIRS
    tb0 = tb[0]
    for j in range(1, m + 1):
        tb0[j] = 2
    for i in range(1, n + 1):
        ai = a[i - 1]
        prev_diag = dp[0]
        dp[0] = gap * i
        tbi = tb[i]
        tbi[0] = 1
        for j in range(1, m + 1):
            bj = b[j - 1]
            sub = 4 if ai == bj else (1 if (ai, bj) in sim else -2)
            s_diag = prev_diag + sub
            s_up = dp[j] + gap
            s_left = dp[j - 1] + gap
            prev_diag = dp[j]
            if s_diag >= s_up and s_diag >= s_left:
                dp[j] = s_diag
                tbi[j] = 0
            elif s_up >= s_left:
                dp[j] = s_up
                tbi[j] = 1
            else:
                dp[j] = s_left
                tbi[j] = 2
    al_a: List[str] = []
    al_b: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        code = tb[i][j]
        if code == 0:
            al_a.append(a[i - 1])
            al_b.append(b[j - 1])
            i -= 1
            j -= 1
        elif code == 1:
            al_a.append(a[i - 1])
            al_b.append("-")
            i -= 1
        else:
            al_a.append("-")
            al_b.append(b[j - 1])
            j -= 1
    return "".join(reversed(al_a)), "".join(reversed(al_b))


def nw_affine_global_align(a: str, b: str, gap_open: int = -10, gap_ext: int = -1) -> Tuple[str, str]:
    """
    Pure-Python Gotoh affine-gap global pairwise alignment.
    Gap of length k >= 1 has penalty gap_open + (k - 1) * gap_ext.
    Substitution scoring matches linear NW: match=+4, similar=+1, mismatch=-2.
    Deterministic tie-break: Match/Mismatch >= Ins(gap in b) >= Del(gap in a).
    """
    neg_inf = -10**9
    n, m = len(a), len(b)
    m_prev = [neg_inf] * (m + 1)
    i_prev = [neg_inf] * (m + 1)
    d_prev = [neg_inf] * (m + 1)
    m_prev[0] = 0
    for j in range(1, m + 1):
        d_prev[j] = gap_open + (j - 1) * gap_ext

    tb_m = [bytearray(m + 1) for _ in range(n + 1)]
    tb_i = [bytearray(m + 1) for _ in range(n + 1)]
    tb_d = [bytearray(m + 1) for _ in range(n + 1)]
    tbd0 = tb_d[0]
    for j in range(1, m + 1):
        tbd0[j] = 0 if j == 1 else 2

    sim = SIMILAR_PAIRS
    for i in range(1, n + 1):
        ai = a[i - 1]
        m_curr = [neg_inf] * (m + 1)
        i_curr = [neg_inf] * (m + 1)
        d_curr = [neg_inf] * (m + 1)
        i_curr[0] = gap_open + (i - 1) * gap_ext
        tbmi = tb_m[i]
        tbii = tb_i[i]
        tbdi = tb_d[i]
        tbii[0] = 0 if i == 1 else 1
        m_left = neg_inf
        i_left = i_curr[0]
        d_left = neg_inf
        for j in range(1, m + 1):
            bj = b[j - 1]
            sub = 4 if ai == bj else (1 if (ai, bj) in sim else -2)

            v0 = m_prev[j - 1]
            v1 = i_prev[j - 1]
            v2 = d_prev[j - 1]
            if v0 >= v1 and v0 >= v2:
                m_val = v0 + sub
                tbmi[j] = 0
            elif v1 >= v2:
                m_val = v1 + sub
                tbmi[j] = 1
            else:
                m_val = v2 + sub
                tbmi[j] = 2
            m_curr[j] = m_val

            u0 = m_prev[j] + gap_open
            u1 = i_prev[j] + gap_ext
            u2 = d_prev[j] + gap_open
            if u0 >= u1 and u0 >= u2:
                i_val = u0
                tbii[j] = 0
            elif u1 >= u2:
                i_val = u1
                tbii[j] = 1
            else:
                i_val = u2
                tbii[j] = 2
            i_curr[j] = i_val

            l0 = m_left + gap_open
            l1 = i_left + gap_open
            l2 = d_left + gap_ext
            if l0 >= l1 and l0 >= l2:
                d_val = l0
                tbdi[j] = 0
            elif l1 >= l2:
                d_val = l1
                tbdi[j] = 1
            else:
                d_val = l2
                tbdi[j] = 2
            d_curr[j] = d_val

            m_left = m_val
            i_left = i_val
            d_left = d_val
        m_prev = m_curr
        i_prev = i_curr
        d_prev = d_curr

    v0, v1, v2 = m_prev[m], i_prev[m], d_prev[m]
    state = 0 if (v0 >= v1 and v0 >= v2) else (1 if v1 >= v2 else 2)
    al_a: List[str] = []
    al_b: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0:
            state = tb_m[i][j]
            al_a.append(a[i - 1])
            al_b.append(b[j - 1])
            i -= 1
            j -= 1
        elif state == 1:
            state = tb_i[i][j]
            al_a.append(a[i - 1])
            al_b.append("-")
            i -= 1
        else:
            state = tb_d[i][j]
            al_a.append("-")
            al_b.append(b[j - 1])
            j -= 1
    return "".join(reversed(al_a)), "".join(reversed(al_b))


def nw_linear_optimal_target_mappings(
    a: str,
    b: str,
    positions_1based: Sequence[int],
    gap: int = -4,
) -> Dict[int, List[Dict[str, Any]]]:
    """
    Exact forward-backward DP enumerating ALL target residue/gap mappings
    participating in ANY globally optimal linear NW alignment at each queried
    1-based position in sequence `a`.
    """
    n, m = len(a), len(b)
    sim = SIMILAR_PAIRS
    need_prev = {p - 1 for p in positions_1based}
    saved_f: Dict[int, List[int]] = {}
    f_row = [gap * j for j in range(m + 1)]
    if 0 in need_prev:
        saved_f[0] = list(f_row)
    for i in range(1, n + 1):
        ai = a[i - 1]
        prev_diag = f_row[0]
        f_row[0] = gap * i
        for j in range(1, m + 1):
            bj = b[j - 1]
            sub = 4 if ai == bj else (1 if (ai, bj) in sim else -2)
            v0 = prev_diag + sub
            v1 = f_row[j] + gap
            v2 = f_row[j - 1] + gap
            prev_diag = f_row[j]
            f_row[j] = v0 if (v0 >= v1 and v0 >= v2) else (v1 if v1 >= v2 else v2)
        if i in need_prev:
            saved_f[i] = list(f_row)
    opt_score = f_row[m]

    need_b = set(positions_1based)
    saved_b: Dict[int, List[int]] = {}
    b_row = [gap * (m - j) for j in range(m + 1)]
    if n in need_b:
        saved_b[n] = list(b_row)
    for i in range(n - 1, -1, -1):
        ai = a[i]
        prev_diag = b_row[m]
        b_row[m] = gap * (n - i)
        for j in range(m - 1, -1, -1):
            bj = b[j]
            sub = 4 if ai == bj else (1 if (ai, bj) in sim else -2)
            v0 = prev_diag + sub
            v1 = b_row[j] + gap
            v2 = b_row[j + 1] + gap
            prev_diag = b_row[j]
            b_row[j] = v0 if (v0 >= v1 and v0 >= v2) else (v1 if v1 >= v2 else v2)
        if i in need_b:
            saved_b[i] = list(b_row)

    out: Dict[int, List[Dict[str, Any]]] = {}
    for pos in positions_1based:
        ai = a[pos - 1]
        fp = saved_f[pos - 1]
        bn = saved_b[pos]
        seen: Set[Tuple[Optional[int], str, Optional[str]]] = set()
        for j in range(1, m + 1):
            bj = b[j - 1]
            sub = 4 if ai == bj else (1 if (ai, bj) in sim else -2)
            if fp[j - 1] + sub + bn[j] == opt_score:
                p1_t = b[j] if j < m else "END"
                seen.add((j, bj, p1_t))
        for j in range(0, m + 1):
            if fp[j] + gap + bn[j] == opt_score:
                seen.add((None, "-", None))
        entries: List[Dict[str, Any]] = []
        for tpos, tch, tp1 in sorted(seen, key=lambda x: (-1 if x[0] is None else x[0], x[1])):
            entries.append({
                "target_pos_1based": tpos,
                "target_aa": tch,
                "target_next_aa": tp1,
            })
        out[pos] = entries
    return out


def extract_aligned_site(al_h: str, al_t: str, pos_1based: int, require_proline: bool) -> Tuple[str, str, Optional[int]]:
    """
    Extract the 9-mer aligned target window, status call, and 1-based target
    residue coordinate (or None if gapped).
    For `+1 P` motif verification, adjacency is determined directly in the
    TARGET sequence (advancing past any gaps in `al_t` after `col`) so that a
    target insertion or deletion cannot pick a nonadjacent target residue.
    """
    require(len(al_h) == len(al_t), "Aligned sequence lengths must match")
    h_idx = 0
    t_idx = 0
    col = -1
    t_pos: Optional[int] = None
    for c, ch in enumerate(al_h):
        ct = al_t[c]
        if ct != "-":
            t_idx += 1
        if ch != "-":
            h_idx += 1
            if h_idx == pos_1based:
                col = c
                t_pos = t_idx if ct != "-" else None
                break
    require(col != -1, f"Position {pos_1based} not found in alignment")

    lo = max(0, col - 4)
    hi = min(len(al_h), col + 5)
    t_win = al_t[lo:hi]
    c_h = al_h[col]
    c_t = al_t[col]

    # Human +1 adjacent residue in human sequence
    nh = col + 1
    while nh < len(al_h) and al_h[nh] == "-":
        nh += 1
    p1_h = al_h[nh] if nh < len(al_h) else ""

    # Target +1 adjacent residue directly in target sequence after mapped center
    nt = col + 1
    while nt < len(al_t) and al_t[nt] == "-":
        nt += 1
    p1_t = al_t[nt] if nt < len(al_t) else "END"

    if c_t == "-":
        return t_win, f"DELETED({c_h}->-)", None
    if c_t not in ("S", "T"):
        return t_win, f"LOST({c_h}->{c_t})", t_pos
    if require_proline and p1_h == "P" and p1_t != "P":
        if c_h != c_t:
            return t_win, f"MOTIF_LOST(+1P->{p1_t},ST_SWAP({c_h}->{c_t}))", t_pos
        return t_win, f"MOTIF_LOST(+1P->{p1_t})", t_pos
    if c_h == c_t:
        return t_win, "CONSERVED", t_pos
    return t_win, f"ST_SWAP({c_h}->{c_t})", t_pos


def _affine_fwd_saved_rows(
    a: str,
    b: str,
    save_rows: Set[int],
    gap_open: int,
    gap_ext: int,
) -> Tuple[int, Dict[int, Tuple[List[int], List[int], List[int]]]]:
    neg_inf = -10**9
    n, m = len(a), len(b)
    sim = SIMILAR_PAIRS
    m_row = [neg_inf] * (m + 1)
    i_row = [neg_inf] * (m + 1)
    d_row = [neg_inf] * (m + 1)
    m_row[0] = 0
    for j in range(1, m + 1):
        d_row[j] = gap_open + (j - 1) * gap_ext
    saved: Dict[int, Tuple[List[int], List[int], List[int]]] = {}
    if 0 in save_rows:
        saved[0] = (list(m_row), list(i_row), list(d_row))
    for i in range(1, n + 1):
        ai = a[i - 1]
        mn = [neg_inf] * (m + 1)
        in_ = [neg_inf] * (m + 1)
        dn = [neg_inf] * (m + 1)
        in_[0] = gap_open + (i - 1) * gap_ext
        for j in range(1, m + 1):
            bj = b[j - 1]
            sub = 4 if ai == bj else (1 if (ai, bj) in sim else -2)
            v0, v1, v2 = m_row[j - 1], i_row[j - 1], d_row[j - 1]
            mn[j] = (v0 if (v0 >= v1 and v0 >= v2) else (v1 if v1 >= v2 else v2)) + sub
            u0, u1, u2 = m_row[j] + gap_open, i_row[j] + gap_ext, d_row[j] + gap_open
            in_[j] = u0 if (u0 >= u1 and u0 >= u2) else (u1 if u1 >= u2 else u2)
            l0, l1, l2 = mn[j - 1] + gap_open, in_[j - 1] + gap_open, dn[j - 1] + gap_ext
            dn[j] = l0 if (l0 >= l1 and l0 >= l2) else (l1 if l1 >= l2 else l2)
        m_row, i_row, d_row = mn, in_, dn
        if i in save_rows:
            saved[i] = (list(m_row), list(i_row), list(d_row))
    opt = m_row[m]
    if i_row[m] > opt:
        opt = i_row[m]
    if d_row[m] > opt:
        opt = d_row[m]
    return opt, saved


def nw_affine_optimal_target_mappings(
    a: str,
    b: str,
    positions_1based: Sequence[int],
    gap_open: int = -10,
    gap_ext: int = -1,
) -> Dict[int, List[Dict[str, Any]]]:
    """
    Exact Gotoh affine-gap forward-backward DP enumerating ALL target residue/gap
    mappings participating in ANY globally optimal affine alignment at each queried
    1-based position in sequence `a`.
    """
    n, m = len(a), len(b)
    sim = SIMILAR_PAIRS
    neg_inf = -10**9
    f_save = {p - 1 for p in positions_1based} | set(positions_1based)
    b_save = {n - p for p in positions_1based}
    opt, sf = _affine_fwd_saved_rows(a, b, f_save, gap_open, gap_ext)
    opt_r, sb = _affine_fwd_saved_rows(a[::-1], b[::-1], b_save, gap_open, gap_ext)
    require(opt == opt_r, f"Gotoh forward/reverse optimal score mismatch: {opt} != {opt_r}")

    out: Dict[int, List[Dict[str, Any]]] = {}
    for pos in positions_1based:
        ai = a[pos - 1]
        mf, if_, df = sf[pos - 1]
        _, if_at, _ = sf[pos]
        mb, ib, db = sb[n - pos]
        seen: Set[Tuple[Optional[int], str, Optional[str]]] = set()
        for j in range(1, m + 1):
            bj = b[j - 1]
            sub = 4 if ai == bj else (1 if (ai, bj) in sim else -2)
            p_prev = mf[j - 1]
            if if_[j - 1] > p_prev:
                p_prev = if_[j - 1]
            if df[j - 1] > p_prev:
                p_prev = df[j - 1]
            rj = m - j
            s_next = mb[rj]
            if ib[rj] > s_next:
                s_next = ib[rj]
            if db[rj] > s_next:
                s_next = db[rj]
            if p_prev + sub + s_next == opt:
                p1_t = b[j] if j < m else "END"
                seen.add((j, bj, p1_t))
        for j in range(0, m + 1):
            rj = m - j
            s_cont = (ib[rj] - gap_open + gap_ext) if ib[rj] > (neg_inf // 2) else neg_inf
            s_best = mb[rj]
            if db[rj] > s_best:
                s_best = db[rj]
            if s_cont > s_best:
                s_best = s_cont
            if if_at[j] + s_best == opt:
                seen.add((None, "-", None))
        entries: List[Dict[str, Any]] = []
        for tpos, tch, tp1 in sorted(seen, key=lambda x: (-1 if x[0] is None else x[0], x[1])):
            entries.append({
                "target_pos_1based": tpos,
                "target_aa": tch,
                "target_next_aa": tp1,
            })
        out[pos] = entries
    return out


def build_hlae_tail_coordinate_reconciliation(p13747_seq: str) -> Dict[str, Any]:
    """Explicit coordinate crosswalk across RefSeq NM_005516.6, UniProt P13747 precursor, mature HLA-E (-21 aa), and Blueprint line 139."""
    require(len(p13747_seq) == 358, f"Expected P13747 length 358, got {len(p13747_seq)}")
    require(p13747_seq[330] == "K" and p13747_seq[331] == "K", "P13747 K331/K332 check failed")
    require(p13747_seq[342] == "K" and p13747_seq[345] == "W", "P13747 K343/W346 check failed")
    require(p13747_seq[346:353] == "SDSAQGS", "P13747 conserved central subregion 347-353 check failed")
    require(p13747_seq[352:358] == "SESHSL", "P13747 C-terminal 6-mer check failed")
    return {
        "uniprot_accession": "P13747",
        "refseq_transcript_accession": "NM_005516.6",
        "refseq_nm_005516_6_coordinates": {
            "cds_mrna_1based": "24..1100",
            "sig_peptide_mrna_1based": "24..86 (21 aa)",
            "mat_peptide_mrna_1based": "87..1097 (337 aa)",
            "exon_5_mrna_1based": "910..1026",
            "exon_6_mrna_1based": "1027..1059",
            "exon_7_mrna_1based": "1060..1102",
            "K331_mature_K310_codon": "1014..1016 (AAG; exon 5 in NM_005516.6)",
            "K332_mature_K311_codon": "1017..1019 (AAG; exon 5 in NM_005516.6)",
            "K343_mature_K322_codon": "1050..1052 (AAG; exon 6 in NM_005516.6)",
            "W346_mature_W325_codon": "1059..1061 (TGG; straddles exon 6/exon 7 splice junction: nt 1059 in exon 6, nt 1060..1061 in exon 7)",
            "conserved_central_subregion_347_353_mature_326_332_mrna": "1062..1082 (SDSAQGS; inside exon 7, NOT the entire exon 7)",
            "S347_mature_S326_codon": "1062..1064 (AGC; inside exon 7, N-terminus of conserved central subregion 347-353 / mature 326-332)",
            "S357_mature_S336_codon": "1092..1094 (AGC; inside exon 7 [1060..1102], downstream of conserved central subregion 347-353 / mature 326-332)",
        },
        "precursor_aa_len": 358,
        "signal_peptide_aa_len": 21,
        "mature_aa_len": 337,
        "mature_slice_0based": "21:358",
        "he_et_al_2025_pmid": "41134633",
        "he_et_al_2025_pmcid": "PMC12582296",
        "he_et_al_2025_model_context": "Human cell-line trafficking assays (HEK293T/HeLa/THP-1, 1-h internalization/recycling; no functional NK or SC-islet 72-h hypoxia challenge).",
        "tested_kw_determinants_mature_numbering": {
            "double_lysine_E_2K": ["K310 (NM_005516.6 exon 5)", "K322 (NM_005516.6 exon 6)"],
            "splice_junction_tryptophan": "W325 (mutated as W325S; straddles NM_005516.6 exon 6/7 junction 1059..1061)",
            "conserved_central_subregion_he2025_fig1": "326-332 (SDSAQGS; inside NM_005516.6 exon 7 [1060..1102], NOT the entire exon 7)",
        },
        "tested_kw_determinants_p13747_precursor_numbering": {
            "double_lysine_E_2K": ["K331 (exon 5)", "K343 (exon 6)"],
            "adjacent_lysine_also_present": "K332 (mature K311, exon 5)",
            "splice_junction_tryptophan": "W346 (straddles NM_005516.6 exon 6/7 junction 1059..1061)",
            "conserved_central_subregion": "347-353 (SDSAQGS; inside NM_005516.6 exon 7 [1060..1102])",
        },
        "baseline_blueprint_line139_reconciliation": (
            "ISLET-1-BLUEPRINT.md:139 cites 'K332/W336', which differs from both UniProt P13747 precursor "
            "(K331/K343, W346) and mature He et al. 2025 (K310/K322, W325) numbering (discrepancy already "
            "noted in committed context_evidence_graph_v1.json M1894:L1); construct edits must align directly to the exact cassette."
        ),
        "curated_human_landmarks_disambiguation": {
            "S347": "Precursor S347 = mature S326 (NM_005516.6 mRNA 1062..1064 inside exon 7 [1060..1102], N-terminal residue of the conserved central subregion 347-353 / mature 326-332); curated human sequence landmark only, NOT the K/W determinant tested in He et al. 2025.",
            "S357": "Precursor S357 = mature S336 (NM_005516.6 mRNA 1092..1094 in C-terminal 6-mer SESHSL); lies INSIDE NM_005516.6 exon 7 (1060..1102) downstream of the conserved central subregion 347-353 / mature 326-332; curated human sequence landmark only, NOT the K/W determinant tested in He et al. 2025.",
        },
        "design_a_model_framing_note": (
            "Design A Arm 1B Hour-0 (11,772/cell) and 24-h IFN-gamma (75,456/cell) HLA-E densities are Layer-2 simulated "
            "model priors (ISLET-1-BLUEPRINT.md:53), Syn_5xISRE_minP promoter attribution is a model prediction, and 72-h "
            "hypoxic AP-2 turnover on exact SCT grafts is an unmeasured comparator hypothesis evaluated in Decision Experiment #1."
        ),
    }


def build_bim_isoform_crosswalk(o43521_el_seq: str) -> Dict[str, Any]:
    """
    Deterministic isoform splice crosswalk pinning human BIM_EL (UniProt O43521-1, 198 aa,
    from kw_b_uniprot_ortholog_sequences_v0.9.1.json) against human BIM_L (UniProt O43521-2,
    138 aa) where the 60-aa internal exon O43521-1[42..101] is spliced out.
    """
    seq_l = HUMAN_BIM_L_ISOFORM_SEQUENCE
    require(len(o43521_el_seq) == 198, f"Expected O43521-1 length 198, got {len(o43521_el_seq)}")
    require(len(seq_l) == HUMAN_BIM_L_ISOFORM_LEN == 138, f"Expected O43521-2 length 138, got {len(seq_l)}")
    el_sha = _sha256_bytes(o43521_el_seq.encode("ascii"))
    l_sha = _sha256_bytes(seq_l.encode("ascii"))
    require(l_sha == HUMAN_BIM_L_ISOFORM_SHA256, f"O43521-2 SHA-256 mismatch: {l_sha} != {HUMAN_BIM_L_ISOFORM_SHA256}")
    require(
        o43521_el_seq[:41] == seq_l[:41]
        and o43521_el_seq[101:] == seq_l[41:]
        and len(o43521_el_seq[41:101]) == 60,
        "O43521-1 vs O43521-2 exact 60-aa internal splice crosswalk failed",
    )
    el_s104_win = o43521_el_seq[104 - 5 : 104 + 4]
    l_s44_win = seq_l[44 - 5 : 44 + 4]
    el_t116_win = o43521_el_seq[116 - 5 : 116 + 4]
    l_t56_win = seq_l[56 - 5 : 56 + 4]
    require(o43521_el_seq[103] == "S" and seq_l[43] == "S", "BIM S104/S44 center residue check failed")
    require(el_s104_win == "DTDRSPAPM" and l_s44_win == "PQDRSPAPM", f"BIM S104/S44 9-mer mismatch: {el_s104_win} vs {l_s44_win}")
    require(el_s104_win[2:] == l_s44_win[2:] == "DRSPAPM", "BIM S104/S44 downstream 7-mer DRSPAPM check failed")
    require(o43521_el_seq[115] == "T" and seq_l[55] == "T", "BIM T116/T56 center residue check failed")
    require(el_t116_win == "KSTQTPSPP" and l_t56_win == "KSTQTPSPP", f"BIM T116/T56 9-mer mismatch: {el_t116_win} vs {l_t56_win}")
    return {
        "canonical_isoform": {
            "accession": "O43521-1",
            "isoform_name": "BimEL",
            "aa_len": len(o43521_el_seq),
            "sequence_sha256": el_sha,
        },
        "short_isoform": {
            "accession": HUMAN_BIM_L_ISOFORM_ACCESSION,
            "isoform_name": "BimL",
            "aa_len": len(seq_l),
            "sequence_sha256": l_sha,
        },
        "splice_deletion_1based_in_o43521_1": "42..101",
        "splice_deletion_aa_len": 60,
        "splice_identity_verified": True,
        "downstream_coordinate_offset_el_minus_l": 60,
        "sites": {
            "S104_vs_S44": {
                "canonical_site": "O43521-1:S104",
                "canonical_9mer": el_s104_win,
                "short_isoform_site": "O43521-2:S44",
                "short_isoform_9mer": l_s44_win,
                "conserved_downstream_7mer": "DRSPAPM",
                "upstream_splice_junction_flank": {"O43521-1": "DT", "O43521-2": "PQ"},
                "provenance_tier": "CROSS_ISOFORM_MAPPED_CANDIDATE",
                "pmids": ["22071694"],
                "source_summary": (
                    "Mac Fhearraigh & Mc Gee 2011 (Cell Cycle, PMID:22071694) report in-vitro Cdk1/cyclin B1 "
                    "phosphorylation of BimEL and BimL with exact site identification at BimL Ser44 (O43521-2:S44 -> "
                    "O43521-1:S104 via +60 aa splice crosswalk; downstream DRSPAPM conserved, upstream -4..-3 spans "
                    "the splice junction PQ vs DT)."
                ),
            },
            "T116_vs_T56": {
                "canonical_site": "O43521-1:T116",
                "canonical_9mer": el_t116_win,
                "short_isoform_site": "O43521-2:T56",
                "short_isoform_9mer": l_t56_win,
                "identical_9mer_verified": True,
                "provenance_tier": "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE",
                "pmids": ["22742832", "12591950"],
                "source_summary": (
                    "Luo et al. 2012 (Mol Cell, PMID:22742832, PMC3419265, Fig. 5E) provide canonical BIM_EL T116 "
                    "(O43521-1:T116) site-level phosphorylation measurement during starvation (anti-pT116 blot on "
                    "BimEL vs BimEL-T116A; Fig. 5E does not itself assign direct JNK1 enzyme causality); "
                    "Lei & Davis 2003 (PNAS, PMID:12591950, PMC151358) established JNK-mediated phosphorylation "
                    "mapped to short-isoform BIM_L T56 (O43521-2:T56 -> O43521-1:T116 via +60 aa splice crosswalk, "
                    "identical 9-mer KSTQTPSPP)."
                ),
            },
        },
    }


def build_casp8_isoform_crosswalk(q14790_1_seq: str) -> Dict[str, Any]:
    """
    Deterministic isoform crosswalk pinning canonical human CASP8 isoform 1 (UniProt Q14790-1,
    479 aa, from kw_b_uniprot_ortholog_sequences_v0.9.1.json) against human CASP8 isoform 4
    (UniProt Q14790-4, 496 aa) across their exact 281-aa shared catalytic-domain suffix
    Q14790-1[198:] == Q14790-4[215:] (+17 aa coordinate offset).
    """
    seq_4 = HUMAN_CASP8_ISOFORM4_SEQUENCE
    require(len(q14790_1_seq) == 479, f"Expected Q14790-1 length 479, got {len(q14790_1_seq)}")
    require(len(seq_4) == HUMAN_CASP8_ISOFORM4_LEN == 496, f"Expected Q14790-4 length 496, got {len(seq_4)}")
    c1_sha = _sha256_bytes(q14790_1_seq.encode("ascii"))
    c4_sha = _sha256_bytes(seq_4.encode("ascii"))
    require(c4_sha == HUMAN_CASP8_ISOFORM4_SHA256, f"Q14790-4 SHA-256 mismatch: {c4_sha} != {HUMAN_CASP8_ISOFORM4_SHA256}")
    require(
        q14790_1_seq[198:] == seq_4[215:] and len(q14790_1_seq[198:]) == 281,
        "Q14790-1[198:] vs Q14790-4[215:] exact 281-aa shared catalytic-domain suffix crosswalk failed",
    )
    c1_s347_win = q14790_1_seq[347 - 5 : 347 + 4]
    c4_s364_win = seq_4[364 - 5 : 364 + 4]
    require(q14790_1_seq[346] == "S" and seq_4[363] == "S", "CASP8 S347/S364 center residue check failed")
    require(
        c1_s347_win == "LKCPSLAGK" and c4_s364_win == "LKCPSLAGK",
        f"CASP8 S347/S364 9-mer mismatch: {c1_s347_win} vs {c4_s364_win}",
    )
    return {
        "canonical_isoform": {
            "accession": "Q14790-1",
            "isoform_name": "CASP8_isoform_1",
            "aa_len": len(q14790_1_seq),
            "sequence_sha256": c1_sha,
        },
        "mapped_isoform": {
            "accession": HUMAN_CASP8_ISOFORM4_ACCESSION,
            "isoform_name": "CASP8_isoform_4",
            "aa_len": len(seq_4),
            "sequence_sha256": c4_sha,
        },
        "shared_catalytic_suffix_0based_slices": {
            "Q14790-1": "198:479",
            "Q14790-4": "215:496",
        },
        "shared_catalytic_suffix_aa_len": len(q14790_1_seq[198:]),
        "shared_catalytic_suffix_identity_verified": True,
        "coordinate_offset_isoform4_minus_canonical": 17,
        "sites": {
            "S347_vs_S364": {
                "canonical_site": "Q14790-1:S347",
                "canonical_9mer": c1_s347_win,
                "mapped_isoform_site": "Q14790-4:S364",
                "mapped_isoform_9mer": c4_s364_win,
                "identical_9mer_verified": True,
                "provenance_tier": "CROSS_ISOFORM_MAPPED_CANDIDATE",
                "pmids": ["14970175"],
                "source_summary": (
                    "Alvarado-Kristensson et al. 2004 (J Exp Med, PMID:14970175) identified p38-MAPK "
                    "phosphorylation at S364 on human CASP8 isoform 4 (Q14790-4:S364, 496 aa), mapped "
                    "to canonical CASP8 isoform 1 S347 (Q14790-1:S347, 479 aa) via the verified exact "
                    "+17 aa shared catalytic-domain suffix Q14790-1[198:] == Q14790-4[215:] (identical "
                    "9-mer LKCPSLAGK)."
                ),
            },
        },
    }


def build_ptpn2_isoform_crosswalk(p17706_1_seq: str) -> Dict[str, Any]:
    """
    Deterministic isoform crosswalk pinning canonical human PTPN2 isoform 1 (TC48, UniProt P17706-1,
    415 aa, from kw_b_uniprot_ortholog_sequences_v0.9.1.json) against human PTPN2 isoform 2
    (TC45, UniProt P17706-2, 387 aa) across their 381-residue shared N-terminal sequence containing
    the catalytic domain (UniProt phosphatase domain aa 5..275, extending into the regulatory tail:
    P17706-1[:381] == P17706-2[:381]; coordinate offset 0; diverging at 1-based aa 382).
    """
    seq_tc45 = HUMAN_PTPN2_TC45_ISOFORM_SEQUENCE
    require(len(p17706_1_seq) == 415, f"Expected P17706-1 (TC48) length 415, got {len(p17706_1_seq)}")
    require(len(seq_tc45) == HUMAN_PTPN2_TC45_ISOFORM_LEN == 387, f"Expected P17706-2 (TC45) length 387, got {len(seq_tc45)}")
    tc48_sha = _sha256_bytes(p17706_1_seq.encode("ascii"))
    tc45_sha = _sha256_bytes(seq_tc45.encode("ascii"))
    require(tc45_sha == HUMAN_PTPN2_TC45_ISOFORM_SHA256, f"P17706-2 SHA-256 mismatch: {tc45_sha} != {HUMAN_PTPN2_TC45_ISOFORM_SHA256}")
    require(
        p17706_1_seq[:381] == seq_tc45[:381] and len(p17706_1_seq[:381]) == 381 and p17706_1_seq[381] != seq_tc45[381],
        "P17706-1[:381] vs P17706-2[:381] 381-residue shared N-terminal sequence crosswalk failed",
    )
    tc48_s52_win = p17706_1_seq[52 - 5 : 52 + 4]
    tc45_s52_win = seq_tc45[52 - 5 : 52 + 4]
    require(p17706_1_seq[51] == "S" and seq_tc45[51] == "S", "PTPN2 S52 center residue check failed")
    require(
        tc48_s52_win == "YRDVSPYDH" and tc45_s52_win == "YRDVSPYDH",
        f"PTPN2 S52 9-mer mismatch: {tc48_s52_win} vs {tc45_s52_win}",
    )
    return {
        "canonical_isoform": {
            "accession": "P17706-1",
            "isoform_name": "PTPN2_TC48_isoform_1",
            "aa_len": len(p17706_1_seq),
            "sequence_sha256": tc48_sha,
        },
        "mapped_isoform": {
            "accession": HUMAN_PTPN2_TC45_ISOFORM_ACCESSION,
            "isoform_name": "PTPN2_TC45_isoform_2",
            "aa_len": len(seq_tc45),
            "sequence_sha256": tc45_sha,
        },
        "shared_n_terminal_sequence_0based_slices": {
            "P17706-1": "0:381",
            "P17706-2": "0:381",
        },
        "shared_n_terminal_sequence_aa_len": len(p17706_1_seq[:381]),
        "shared_n_terminal_sequence_description": "381-residue shared N-terminal sequence containing the catalytic domain (UniProt P17706-1 phosphatase domain aa 5..275; shared region 1..381 extends into the regulatory tail)",
        "shared_n_terminal_sequence_identity_verified": True,
        "divergent_c_terminal_tails": {
            "P17706-1_aa_382_to_415": p17706_1_seq[381:],
            "P17706-2_aa_382_to_387": seq_tc45[381:],
        },
        "coordinate_offset_tc45_minus_tc48": 0,
        "sites": {
            "S52_vs_S52": {
                "canonical_site": "P17706-1:S52",
                "canonical_9mer": tc48_s52_win,
                "mapped_isoform_site": "P17706-2:S52",
                "mapped_isoform_9mer": tc45_s52_win,
                "identical_9mer_verified": True,
                "provenance_tier": "CROSS_ISOFORM_MAPPED_CANDIDATE",
                "pmids": ["37000627"],
                "source_summary": (
                    "Gao et al. 2023 (Cell Rep, PMID:37000627, PMC10544673, Key Resources / Fig. 4) tested "
                    "human TCPTP TC45 (UniProt P17706-2, 387 aa) plasmids rather than canonical TC48 "
                    "(UniProt P17706-1, 415 aa). Both isoforms share the 381-residue shared N-terminal "
                    "sequence containing the catalytic domain (P17706-1[:381] == P17706-2[:381], extending "
                    "past phosphatase domain aa 5..275 into the regulatory tail) and identical 9-mer "
                    "YRDVSPYDH at S52, while the shared peptide does not resolve canonical TC48 in an "
                    "endogenous sample without a TC48-specific assay."
                ),
            },
        },
    }


def run_cross_species_audit(seqs: Mapping[str, str]) -> Dict[str, Any]:
    aligned_rows: List[Dict[str, Any]] = []
    curated_human_landmarks: List[Dict[str, Any]] = []
    linear_tie_ambiguities: List[Dict[str, Any]] = []
    affine_tie_ambiguities: List[Dict[str, Any]] = []
    affine_window_diffs: List[Dict[str, Any]] = []
    affine_status_mismatches = 0
    affine_pos_mismatches = 0
    unique_alignments = 0
    aligned_site_species_calls = 0
    unassessed_comparator_slots = 0

    for gene, h_acc, m_acc, d_acc, sites in TARGETS:
        h_seq = seqs[h_acc]
        if m_acc is not None and d_acc is not None:
            unique_alignments += 2
            m_seq = seqs[m_acc]
            d_seq = seqs[d_acc]
            pos_list = [s[1] for s in sites]

            al_hm = nw_global_align(h_seq, m_seq)
            al_hd = nw_global_align(h_seq, d_seq)
            ties_hm = nw_linear_optimal_target_mappings(h_seq, m_seq, pos_list)
            ties_hd = nw_linear_optimal_target_mappings(h_seq, d_seq, pos_list)

            affine_hm = {cfg: nw_affine_global_align(h_seq, m_seq, cfg[0], cfg[1]) for cfg in AFFINE_TEST_SETTINGS}
            affine_hd = {cfg: nw_affine_global_align(h_seq, d_seq, cfg[0], cfg[1]) for cfg in AFFINE_TEST_SETTINGS}
            aff_ties_hm = {cfg: nw_affine_optimal_target_mappings(h_seq, m_seq, pos_list, cfg[0], cfg[1]) for cfg in AFFINE_TEST_SETTINGS}
            aff_ties_hd = {cfg: nw_affine_optimal_target_mappings(h_seq, d_seq, pos_list, cfg[0], cfg[1]) for cfg in AFFINE_TEST_SETTINGS}

            for slabel, pos, req_p, tier, pmids in sites:
                require(1 <= pos <= len(h_seq), f"{gene} {slabel} out of range")
                require(h_seq[pos - 1] == slabel[0], f"{gene} {slabel}: expected {slabel[0]}, got {h_seq[pos - 1]}")
                h_win = h_seq[max(0, pos - 5) : min(len(h_seq), pos + 4)]

                m_win, m_st, m_pos = extract_aligned_site(al_hm[0], al_hm[1], pos, req_p)
                d_win, d_st, d_pos = extract_aligned_site(al_hd[0], al_hd[1], pos, req_p)
                aligned_site_species_calls += 2

                m_tied = len(ties_hm[pos]) > 1
                d_tied = len(ties_hd[pos]) > 1
                if m_tied:
                    linear_tie_ambiguities.append({
                        "gene": gene,
                        "site": slabel,
                        "species": "mouse",
                        "selected_by_tie_policy": {"target_pos_1based": m_pos, "status": m_st, "window": m_win},
                        "all_optimal_linear_mappings": ties_hm[pos],
                    })
                if d_tied:
                    linear_tie_ambiguities.append({
                        "gene": gene,
                        "site": slabel,
                        "species": "dog",
                        "selected_by_tie_policy": {"target_pos_1based": d_pos, "status": d_st, "window": d_win},
                        "all_optimal_linear_mappings": ties_hd[pos],
                    })

                for cfg in AFFINE_TEST_SETTINGS:
                    am_win, am_st, am_pos = extract_aligned_site(affine_hm[cfg][0], affine_hm[cfg][1], pos, req_p)
                    ad_win, ad_st, ad_pos = extract_aligned_site(affine_hd[cfg][0], affine_hd[cfg][1], pos, req_p)
                    if len(aff_ties_hm[cfg][pos]) > 1:
                        affine_tie_ambiguities.append({
                            "gene": gene,
                            "site": slabel,
                            "species": "mouse",
                            "gap_open": cfg[0],
                            "gap_ext": cfg[1],
                            "selected_deterministic_affine_trace": {"target_pos_1based": am_pos, "status": am_st, "window": am_win},
                            "all_optimal_affine_mappings": aff_ties_hm[cfg][pos],
                        })
                    if len(aff_ties_hd[cfg][pos]) > 1:
                        affine_tie_ambiguities.append({
                            "gene": gene,
                            "site": slabel,
                            "species": "dog",
                            "gap_open": cfg[0],
                            "gap_ext": cfg[1],
                            "selected_deterministic_affine_trace": {"target_pos_1based": ad_pos, "status": ad_st, "window": ad_win},
                            "all_optimal_affine_mappings": aff_ties_hd[cfg][pos],
                        })
                    if am_st != m_st:
                        affine_status_mismatches += 1
                    if am_pos != m_pos:
                        affine_pos_mismatches += 1
                    if am_win != m_win or am_st != m_st or am_pos != m_pos:
                        affine_window_diffs.append({
                            "gene": gene,
                            "site": slabel,
                            "species": "mouse",
                            "gap_open": cfg[0],
                            "gap_ext": cfg[1],
                            "linear_win": m_win,
                            "affine_win": am_win,
                            "linear_status": m_st,
                            "affine_status": am_st,
                            "linear_target_pos": m_pos,
                            "affine_target_pos": am_pos,
                        })
                    if ad_st != d_st:
                        affine_status_mismatches += 1
                    if ad_pos != d_pos:
                        affine_pos_mismatches += 1
                    if ad_win != d_win or ad_st != d_st or ad_pos != d_pos:
                        affine_window_diffs.append({
                            "gene": gene,
                            "site": slabel,
                            "species": "dog",
                            "gap_open": cfg[0],
                            "gap_ext": cfg[1],
                            "linear_win": d_win,
                            "affine_win": ad_win,
                            "linear_status": d_st,
                            "affine_status": ad_st,
                            "linear_target_pos": d_pos,
                            "affine_target_pos": ad_pos,
                        })

                is_trap = any(k in st for st in (m_st, d_st) for k in ("LOST", "DELETED"))
                row: Dict[str, Any] = {
                    "gene": gene,
                    "site": slabel,
                    "alignment_derived": True,
                    "provenance_tier": tier,
                    "pmids": list(pmids),
                    "human_acc": h_acc,
                    "human_win": h_win,
                    "mouse_acc": m_acc,
                    "mouse_target_pos_1based": m_pos,
                    "mouse_win": m_win,
                    "mouse_status": m_st,
                    "mouse_linear_tie_ambiguous": m_tied,
                    "dog_acc": d_acc,
                    "dog_target_pos_1based": d_pos,
                    "dog_win": d_win,
                    "dog_status": d_st,
                    "dog_linear_tie_ambiguous": d_tied,
                    "trap": is_trap,
                }
                if (gene, slabel) in SITE_SOURCE_NOTES:
                    row["source_context_note"] = SITE_SOURCE_NOTES[(gene, slabel)]
                aligned_rows.append(row)
        else:
            for slabel, pos, _, tier, pmids in sites:
                require(1 <= pos <= len(h_seq), f"{gene} {slabel} out of range")
                require(h_seq[pos - 1] == slabel[0], f"{gene} {slabel}: expected {slabel[0]}, got {h_seq[pos - 1]}")
                h_win = h_seq[max(0, pos - 5) : min(len(h_seq), pos + 4)]
                unassessed_comparator_slots += 2
                curated_human_landmarks.append({
                    "gene": gene,
                    "site": slabel,
                    "alignment_derived": False,
                    "provenance_tier": tier,
                    "background_locus_pmids": list(pmids),
                    "human_acc": h_acc,
                    "human_precursor_pos_1based": pos,
                    "human_mature_pos_1based": pos - 21,
                    "human_win": h_win,
                    "mouse_acc": None,
                    "mouse_win": None,
                    "mouse_status": "UNASSESSED_NO_PINNED_ORTHOLOG",
                    "dog_acc": None,
                    "dog_win": None,
                    "dog_status": "UNASSESSED_NO_PINNED_ORTHOLOG",
                    "source_context_note": SITE_SOURCE_NOTES[(gene, slabel)],
                })

    require(unique_alignments == 38, f"Expected 38 unique pairwise alignments, got {unique_alignments}")
    require(len(aligned_rows) == 62 and aligned_site_species_calls == 124, f"Expected 62 aligned sites / 124 calls, got {len(aligned_rows)} / {aligned_site_species_calls}")
    require(len(curated_human_landmarks) == 2 and unassessed_comparator_slots == 4, f"Expected 2 curated human HLA-E landmarks / 4 unassessed slots")
    require(len(aligned_rows) + len(curated_human_landmarks) == 64, "Total audited entries must equal 64 (62 aligned + 2 human HLA-E landmarks)")

    by_key = {(r["gene"], r["site"]): r for r in aligned_rows}
    require(
        by_key[("CASP9", "S195")]["provenance_tier"] == "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE"
        and by_key[("CASP9", "S195")]["pmids"] == ["15703181", "29352269"],
        "CASP9 S195 must be PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE with PMIDs 15703181 and 29352269",
    )
    require(by_key[("CASP9", "S195")]["mouse_status"] == "LOST(S->R)", "CASP9 S195 mouse regression")
    require(by_key[("CASP9", "S195")]["dog_status"] == "LOST(S->C)", "CASP9 S195 dog regression")
    require(by_key[("CASP9", "S196")]["provenance_tier"] == "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE", "CASP9 S196 published AKT regression")
    require(by_key[("CASP9", "S196")]["mouse_status"] == "LOST(S->W)", "CASP9 S196 mouse regression")
    require(by_key[("CASP9", "S196")]["dog_status"] == "LOST(S->L)", "CASP9 S196 dog regression")
    require(by_key[("CASP9", "S183")]["mouse_status"] == "CONSERVED" and by_key[("CASP9", "S183")]["dog_status"] == "CONSERVED", "CASP9 S183 conserved PKA regression")
    require(by_key[("CASP9", "T125")]["mouse_status"] == "CONSERVED", "CASP9 T125 mouse regression")
    require(by_key[("CASP9", "T125")]["dog_status"] == "LOST(T->V)", "CASP9 T125 dog regression")
    require(by_key[("CASP8", "S305")]["mouse_status"] == "LOST(S->K)", "CASP8 S305 mouse regression")
    require(by_key[("CASP8", "S305")]["dog_status"] == "CONSERVED", "CASP8 S305 dog regression")
    require(
        by_key[("CASP8", "S347")]["provenance_tier"] == "CROSS_ISOFORM_MAPPED_CANDIDATE"
        and by_key[("CASP8", "S347")]["pmids"] == ["14970175"]
        and by_key[("CASP8", "S347")]["mouse_status"] == "CONSERVED"
        and by_key[("CASP8", "S347")]["dog_status"] == "CONSERVED",
        "CASP8 S347 must be CROSS_ISOFORM_MAPPED_CANDIDATE (PMID 14970175) and conserved across mouse/dog",
    )
    require(by_key[("CASP8", "S387")]["mouse_status"] == "MOTIF_LOST(+1P->S)" and by_key[("CASP8", "S387")]["mouse_win"] == "VD-SSSHKN", "CASP8 S387 mouse regression")
    require(by_key[("CASP8", "S387")]["mouse_linear_tie_ambiguous"] is True, "CASP8 S387 mouse tie ambiguity must be flagged")
    require(by_key[("CASP8", "S387")]["dog_status"] == "MOTIF_LOST(+1P->Y)", "CASP8 S387 dog regression")
    require(by_key[("CD274", "S283")]["mouse_status"] == "LOST(S->N)" and by_key[("CD274", "S283")]["mouse_linear_tie_ambiguous"] is True, "CD274 S283 mouse regression + tie flag")
    require(by_key[("CD274", "S283")]["dog_status"] == "LOST(S->N)", "CD274 S283 dog regression")
    require(by_key[("CD274", "T285")]["mouse_status"] == "CONSERVED" and by_key[("CD274", "T285")]["dog_status"] == "LOST(T->I)", "CD274 T285 regression")
    require(by_key[("CD47", "S316")]["mouse_status"] == "CONSERVED" and by_key[("CD47", "S316")]["dog_status"] == "DELETED(S->-)", "CD47 S316 regression")
    require(
        by_key[("MAFA", "T53")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("MAFA", "T53")]["pmids"] == ["20208071", "21830322", "24442204"],
        "MAFA T53 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMIDs 20208071, 21830322, 24442204)",
    )
    require(
        by_key[("MAFA", "T57")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("MAFA", "T57")]["pmids"] == ["15963504", "19407223", "20208071", "24442204"],
        "MAFA T57 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMIDs 15963504, 19407223, 20208071, 24442204)",
    )
    require(
        by_key[("MAFA", "S61")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("MAFA", "S61")]["pmids"] == ["20208071", "21830322"],
        "MAFA S61 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMIDs 20208071, 21830322)",
    )
    require(
        by_key[("MAFA", "S65")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("MAFA", "S65")]["pmids"] == ["20208071", "21830322", "23660596"],
        "MAFA S65 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMIDs 20208071, 21830322, 23660596)",
    )
    require(
        by_key[("MAFA", "T134")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("MAFA", "T134")]["pmids"] == ["15963504", "19407223", "23660596"],
        "MAFA T134 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMIDs 15963504, 19407223, 23660596)",
    )
    require(
        by_key[("MAFB", "S70")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("MAFB", "S70")]["pmids"] == ["18042454", "24442204", "25865493"]
        and by_key[("MAFB", "S70")]["dog_status"] == "CONSERVED",
        "MAFB S70 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMIDs 18042454, 24442204, 25865493) and dog conserved",
    )
    require(
        by_key[("BCL2L11", "S77")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("BCL2L11", "S77")]["pmids"] == ["18498746"]
        and by_key[("BCL2L11", "S77")]["mouse_status"] == "CONSERVED"
        and by_key[("BCL2L11", "S77")]["dog_status"] == "CONSERVED",
        "BCL2L11 S77 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMID 18498746) and conserved",
    )
    require(
        by_key[("BCL2L11", "S104")]["provenance_tier"] == "CROSS_ISOFORM_MAPPED_CANDIDATE"
        and by_key[("BCL2L11", "S104")]["pmids"] == ["22071694"],
        "BCL2L11 S104 must be CROSS_ISOFORM_MAPPED_CANDIDATE with PMID 22071694",
    )
    require(
        by_key[("BCL2L11", "T116")]["provenance_tier"] == "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE"
        and by_key[("BCL2L11", "T116")]["pmids"] == ["22742832", "12591950"],
        "BCL2L11 T116 must be PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE with PMIDs 22742832 and 12591950",
    )
    require(
        by_key[("PDX1", "T11")]["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
        and by_key[("PDX1", "T11")]["pmids"] == ["24633305"]
        and by_key[("PDX1", "T11")]["mouse_status"] == "CONSERVED"
        and by_key[("PDX1", "T11")]["dog_status"] == "CONSERVED",
        "PDX1 T11 must be CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE (PMID 24633305) and conserved",
    )
    require(
        by_key[("PDX1", "S66")]["provenance_tier"] == "PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION"
        and by_key[("PDX1", "S66")]["pmids"] == ["16407209"],
        "PDX1 S66 must be PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION with PMID 16407209",
    )
    require(
        by_key[("PTPN2", "S52")]["provenance_tier"] == "CROSS_ISOFORM_MAPPED_CANDIDATE"
        and by_key[("PTPN2", "S52")]["pmids"] == ["37000627"]
        and by_key[("PTPN2", "S52")]["mouse_status"] == "CONSERVED"
        and by_key[("PTPN2", "S52")]["dog_status"] == "CONSERVED",
        "PTPN2 S52 must be CROSS_ISOFORM_MAPPED_CANDIDATE (PMID 37000627, TC45 P17706-2 -> TC48 P17706-1) and conserved",
    )
    require(by_key[("TXNIP", "S308")]["mouse_status"] == "CONSERVED" and by_key[("TXNIP", "S308")]["dog_status"] == "CONSERVED", "TXNIP S308 regression")

    require(affine_status_mismatches == 0, f"Affine sensitivity status mismatches: {affine_status_mismatches}")
    require(affine_pos_mismatches == 0, f"Affine sensitivity target-position mismatches: {affine_pos_mismatches}")
    require(len(linear_tie_ambiguities) == 2, f"Expected exactly 2 linear optimal-tie sites (CASP8 S387 mouse, CD274 S283 mouse), got {len(linear_tie_ambiguities)}")
    require(
        len(affine_tie_ambiguities) == 2
        and all(t["gene"] == "CASP8" and t["site"] == "S387" and t["species"] == "mouse" for t in affine_tie_ambiguities),
        f"Expected exactly 2 affine optimal-tie entries (CASP8 S387 mouse under both affine settings), got {affine_tie_ambiguities}",
    )

    traps = [r for r in aligned_rows if r["trap"]]
    conserved = [r for r in aligned_rows if not r["trap"]]
    sec3a = [r for r in conserved if r["provenance_tier"] == "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE"]
    sec3a_ambig = [r for r in conserved if r["provenance_tier"] == "PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION"]
    sec3a_iso = [r for r in conserved if r["provenance_tier"] == "CROSS_ISOFORM_MAPPED_CANDIDATE"]
    sec3a_species_paralog_multi = [
        r for r in conserved if r["provenance_tier"] == "CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE"
    ]
    sec3b = [r for r in conserved if r["provenance_tier"] == "EXPLORATORY_SEQUENCE_MOTIF"]
    trap_kinase = [r for r in traps if r["provenance_tier"] == "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE"]
    trap_exploratory = [r for r in traps if r["provenance_tier"] == "EXPLORATORY_SEQUENCE_MOTIF"]
    st_swaps = [r for r in aligned_rows if "ST_SWAP" in r["mouse_status"] or "ST_SWAP" in r["dog_status"]]

    require(len(traps) == 13, f"Expected 13 alignment-derived divergent sites, got {len(traps)}")
    require(len(trap_kinase) == 7, f"Expected 7 published canonical-isoform alignment traps, got {len(trap_kinase)}")
    require(len(trap_exploratory) == 6, f"Expected 6 exploratory sequence alignment traps, got {len(trap_exploratory)}")
    require(len(conserved) == 49, f"Expected 49 conserved aligned sites, got {len(conserved)}")
    require(len(sec3a) == 17, f"Expected 17 §3A direct canonical-isoform published candidate kinase sites, got {len(sec3a)}")
    require(len(sec3a_ambig) == 1, f"Expected 1 §3A-ambiguous published site (PDX1 S66), got {len(sec3a_ambig)}")
    require(len(sec3a_iso) == 3, f"Expected 3 §3A-isoform cross-isoform-mapped candidates (CASP8 S347, BCL2L11 S104, PTPN2 S52), got {len(sec3a_iso)}")
    require(
        len(sec3a_species_paralog_multi) == 8,
        f"Expected 8 §3A-species/paralog/multi-site mapped candidates (BCL2L11 S77, MAFA T53/T57/S61/S65/T134, MAFB S70, PDX1 T11), got {len(sec3a_species_paralog_multi)}",
    )
    require(len(sec3b) == 20, f"Expected 20 §3B exploratory conserved sequence motifs, got {len(sec3b)}")
    require(len(st_swaps) == 0, f"Unexpected ST_SWAP rows: {st_swaps}")

    bim_crosswalk = build_bim_isoform_crosswalk(seqs["O43521"])
    casp8_crosswalk = build_casp8_isoform_crosswalk(seqs["Q14790"])
    ptpn2_crosswalk = build_ptpn2_isoform_crosswalk(seqs["P17706"])
    conserved_non_direct_mapped_provenance = [
        {
            "gene": r["gene"],
            "site": r["site"],
            "provenance_tier": r["provenance_tier"],
            "pmids": r["pmids"],
            "human_acc": r["human_acc"],
            "human_win": r["human_win"],
            "mouse_acc": r["mouse_acc"],
            "mouse_target_pos_1based": r["mouse_target_pos_1based"],
            "dog_acc": r["dog_acc"],
            "dog_target_pos_1based": r["dog_target_pos_1based"],
            "source_context_note": r["source_context_note"],
        }
        for r in (sec3a_ambig + sec3a_iso + sec3a_species_paralog_multi)
    ]

    return {
        "alignment_method": {
            "primary_algorithm": "Pure-Python Needleman-Wunsch global pairwise DP (offline pinned UniProtKB)",
            "scoring_parameters": {"match": 4, "similar": 1, "mismatch": -2, "linear_gap": -4},
            "tie_breaking_policy": "diag >= up (gap in target) >= left (gap in human)",
            "plus1_proline_adjacency_rule": "Evaluated directly on the next non-gap residue in the TARGET sequence after mapping the center site",
            "unique_human_vs_nonhuman_alignments": unique_alignments,
            "aligned_site_species_comparisons": aligned_site_species_calls,
            "unassessed_comparator_slots": unassessed_comparator_slots,
        },
        "affine_sensitivity_audit": {
            "algorithm": "Pure-Python Gotoh affine-gap global DP (selected deterministic affine traces + exact forward-backward optimal-tie enumeration; gap_len k costs gap_open + (k-1)*gap_ext)",
            "tested_settings": [{"gap_open": o, "gap_ext": e} for o, e in AFFINE_TEST_SETTINGS],
            "unique_alignments_checked_per_setting": unique_alignments,
            "site_species_comparisons_checked_per_setting": aligned_site_species_calls,
            "status_classification_mismatches_on_selected_traces": affine_status_mismatches,
            "mapped_target_position_mismatches_on_selected_traces": affine_pos_mismatches,
            "flanking_window_differences": affine_window_diffs,
            "affine_optimal_tie_ambiguities": affine_tie_ambiguities,
            "persistent_affine_tie_note": "Mouse CASP8 S387 retains equally optimal placements S389(+1=S) and S390(+1=H) under BOTH (-10,-1) and (-8,-1) affine settings (both MOTIF_LOST), whereas Mouse CD274 S283 resolves uniquely to N283; broad trap classifications remain invariant across all optimal traces.",
            "all_broad_classifications_invariant": affine_status_mismatches == 0 and affine_pos_mismatches == 0,
        },
        "linear_optimal_tie_ambiguities": linear_tie_ambiguities,
        "total_proteins": len(TARGETS),
        "aligned_proteins_count": 19,
        "unaligned_human_only_proteins_count": 1,
        "total_entries_audited": len(aligned_rows) + len(curated_human_landmarks),
        "aligned_sites_audited": len(aligned_rows),
        "alignment_derived_traps_detected": len(traps),
        "alignment_traps_published_kinase_sites": len(trap_kinase),
        "alignment_traps_exploratory_sequence_motifs": len(trap_exploratory),
        "curated_human_hlae_tail_landmarks_count": len(curated_human_landmarks),
        "conserved_aligned_sites_count": len(conserved),
        "conserved_published_canonical_direct_sites_sec3a": len(sec3a),
        "conserved_published_ambiguous_localization_sites_sec3a_ambiguous": len(sec3a_ambig),
        "conserved_cross_isoform_mapped_candidates_sec3a_isoform": len(sec3a_iso),
        "conserved_cross_species_paralog_or_multi_site_mapped_candidates_sec3a_species_paralog_multi": len(sec3a_species_paralog_multi),
        "conserved_sec3a_validation_caveat": (
            "Conserved aligned sites partition into 17 PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE (incl. BCL2L11:T116 "
            "combining Luo et al. 2012 PMID:22742832 Fig. 5E canonical BimEL T116 starvation site-level measurement "
            "[without assigning direct JNK1 enzyme causality to Fig. 5E] with Lei & Davis 2003 PMID:12591950 JNK-mediated "
            "BimL T56 mapping), "
            "1 PUBLISHED_CANDIDATE_AMBIGUOUS_SITE_LOCALIZATION (PDX1:S66, Boucher et al. 2006 PMID:16407209 S61 and/or S66), "
            "3 CROSS_ISOFORM_MAPPED_CANDIDATE (CASP8:S347 mapped from Q14790-4:S364 via +17 aa shared catalytic-domain "
            "suffix in Alvarado-Kristensson et al. 2004 PMID:14970175; BCL2L11:S104 mapped from O43521-2 BimL S44 via "
            "+60 aa splice crosswalk in Mac Fhearraigh & Mc Gee 2011 PMID:22071694; PTPN2:S52 mapped from P17706-2 TC45 "
            "plasmids via the 381-residue shared N-terminal sequence containing the catalytic domain against canonical "
            "TC48 P17706-1 in Gao et al. 2023 PMID:37000627), 8 CROSS_SPECIES_PARALOG_OR_MULTI_SITE_MAPPED_CANDIDATE "
            "(BCL2L11:S77 mouse BimEL S73 three-serine knock-in in Hubner et al. 2008 PMID:18498746; "
            "MAFA:T53/T57/S61/S65/T134 avian MafA (T57/T113) mapping in Sii-Felice et al. 2005 PMID:15963504, mouse MafA mapping in "
            "Guo et al. 2010 PMID:20208071 & Kanai et al. 2011 PMID:21830322, and human functional or joint T53/T57 "
            "readouts in Kondo et al. 2009 PMID:19407223, El Khattabi & Sharma 2013 PMID:23660596, and Herath et al. 2014 PMID:24442204; MAFB:S70 "
            "family/paralog rationale across MAFA PMID:18042454, downstream human MAFB phosphothreonines PMID:24442204, and "
            "c-MAF PMID:25865493; PDX1:T11 human protein-level total-phosphate assay paired with mouse Pdx1 T11-localizing "
            "constructs in Ardestani et al. 2014 PMID:24633305), and 20 EXPLORATORY_SEQUENCE_MOTIF. "
            "Species-level phosphorylation transfer, exact-chimera response, antibody cross-reactivity, and functional "
            "equivalence remain unvalidated."
        ),
        "conserved_exploratory_sequence_motifs_sec3b": len(sec3b),
        "st_swaps": st_swaps,
        "alignment_derived_traps": traps,
        "curated_human_hlae_tail_landmarks": curated_human_landmarks,
        "hlae_tail_coordinate_reconciliation": build_hlae_tail_coordinate_reconciliation(seqs["P13747"]),
        "bim_isoform_crosswalk": bim_crosswalk,
        "casp8_isoform_crosswalk": casp8_crosswalk,
        "ptpn2_isoform_crosswalk": ptpn2_crosswalk,
        "conserved_non_direct_mapped_site_provenance": conserved_non_direct_mapped_provenance,
        "conserved_sec3a_ids": [f"{r['gene']}:{r['site']}" for r in sec3a],
        "conserved_sec3a_ambiguous_ids": [f"{r['gene']}:{r['site']}" for r in sec3a_ambig],
        "conserved_sec3a_isoform_ids": [f"{r['gene']}:{r['site']}" for r in sec3a_iso],
        "conserved_sec3a_species_paralog_multi_ids": [f"{r['gene']}:{r['site']}" for r in sec3a_species_paralog_multi],
        "conserved_sec3b_ids": [f"{r['gene']}:{r['site']}" for r in sec3b],
    }


def _require_strict_bool(mapping: Mapping[str, Any], key: str, missing_code: str, nonbool_code: str, reasons: List[str]) -> Optional[bool]:
    if key not in mapping:
        reasons.append(missing_code)
        return None
    val = mapping[key]
    if not isinstance(val, bool):
        reasons.append(f"{nonbool_code}:{val!r}")
        return None
    return val


def evaluate_preclinical_and_effector_record(
    record: Mapping[str, Any],
    *,
    verify_pins_repo_root: Optional[Path] = None,
) -> Dict[str, Any]:
    """
    Hardened fail-closed read-only shadow diagnostic evaluator for IIP-0083 (DEC-165).
    Reconciled with IIP-0081 / DEC-163 / GATE-52 (GY-043) and DEC-009 (DLA-79).
    Enforces a pinned supported (arm_id, product_version) registry, live GATE-51 and
    GATE-52 innate scope (blocking typed NK deferral on cloak-free Open-N and
    Arm-Z-Open-EP), strict integer replicate counts in [6, 10000] (rejecting floats,
    explicit null, and UNAVAILABLE sentinels), contradictory macrophage/NK cross-checks,
    complete evidence-ID and same-lot linkage across HLA-E, GATE-51, GATE-52, and O-miR,
    and optional frozen-pin verification. Always returns release_authorizing = False and
    live_odds_delta_pp = 0.0.
    """
    reasons: List[str] = []
    supplemental_warnings: List[str] = []
    declared_evidence_references: Dict[str, Any] = {}
    if verify_pins_repo_root is not None:
        pin_check = verify_frozen_pins(verify_pins_repo_root)
        if not pin_check["all_frozen_pins_verified"]:
            reasons.append(f"FROZEN_PIN_MISMATCH:{','.join(pin_check['mismatches'])}")
    if not isinstance(record, Mapping):
        return {
            "schema_version": SCHEMA_VERSION,
            "decision_id": DECISION_ID,
            "contribution_id": CONTRIBUTION_ID,
            "release_authorizing": False,
            "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
            "live_odds_delta_pp": 0.0,
            "verdict": "REJECT_INVALID_SCHEMA",
            "verdict_interpretation": "INVALID_INPUT_SCHEMA",
            "reasons": ["Record must be a JSON object"],
            "supplemental_validation_warnings": [],
        }

    # 1. Strict canonical (arm_id, product_version) registry lookup + declared evidence-receipt binding
    arm_raw = record.get("arm_id")
    arm_valid = isinstance(arm_raw, str) and arm_raw == arm_raw.strip() and arm_raw in ALL_12_ARMS
    if not arm_valid:
        reasons.append(f"INVALID_OR_UNNORMALIZED_ARM_ID:{arm_raw!r}")
    arm_id = str(arm_raw).strip() if isinstance(arm_raw, str) else ""

    product_version = record.get("product_version")
    pv_valid_str = isinstance(product_version, str) and len(product_version.strip()) > 0 and product_version == product_version.strip()
    if not pv_valid_str:
        reasons.append("MISSING_PRODUCT_VERSION")

    product_spec: Optional[Dict[str, Any]] = None
    if arm_valid and pv_valid_str:
        product_spec = SUPPORTED_KW_B_PRODUCTS.get((arm_id, str(product_version)))
        if product_spec is None:
            reasons.append(f"UNSUPPORTED_PRODUCT_VERSION:{arm_id}:{product_version}")

    is_ref_arm = bool(product_spec["gate51_applicable"]) if product_spec is not None else False
    is_open_arm = bool(product_spec["track"] == "open") if product_spec is not None else False
    is_gate52_arm = bool(product_spec["gate52_applicable"]) if product_spec is not None else False
    is_hlae_product = bool(product_spec["has_hla_e"]) if product_spec is not None else False
    is_omir_tcell = bool(product_spec["omir_tcell_applicable"]) if product_spec is not None else False

    evidence_receipt_id = record.get("evidence_receipt_id")
    if not _is_nonempty_str(evidence_receipt_id):
        reasons.append("MISSING_EVIDENCE_RECEIPT_ID")
    else:
        declared_evidence_references["evidence_receipt_id"] = str(evidence_receipt_id).strip()
    top_lot_id = str(record["lot_id"]).strip() if _is_nonempty_str(record.get("lot_id")) else None
    if top_lot_id is not None:
        declared_evidence_references["lot_id"] = top_lot_id

    # 2. Stage-3 species surrogate traps (strict bool enforcement on extrapolation declarations)
    model_species = record.get("switch_transgene_species")
    if not isinstance(model_species, str) or model_species.strip().lower() != "human_exact_in_human_sc_islet":
        reasons.append(f"SPECIES_TRAP_NON_HUMAN_SWITCH_SURROGATE:{model_species!r}")

    extrap_hlae = _require_strict_bool(
        record,
        "extrapolates_rodent_or_canine_mhc_e_to_human_hla_e",
        "MISSING_BOOL:extrapolates_rodent_or_canine_mhc_e_to_human_hla_e",
        "NON_BOOL:extrapolates_rodent_or_canine_mhc_e_to_human_hla_e",
        reasons,
    )
    if extrap_hlae is True:
        reasons.append("SPECIES_TRAP_UNASSESSED_RODENT_OR_CANINE_MHC_E_EXTRAPOLATION")

    extrap_mafb = _require_strict_bool(
        record,
        "extrapolates_adult_mouse_mafb_to_human",
        "MISSING_BOOL:extrapolates_adult_mouse_mafb_to_human",
        "NON_BOOL:extrapolates_adult_mouse_mafb_to_human",
        reasons,
    )
    if extrap_mafb is True:
        reasons.append("SPECIES_TRAP_ADULT_MOUSE_MAFB_SILENCING")

    # 3. Primed host-effector co-culture & live topology/contract-reconciled shadow checks
    gate51_scope = (
        "APPLICABLE_REFERENCE_TRACK_GATE51"
        if is_ref_arm
        else ("INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY" if is_open_arm else "UNSUPPORTED_OR_UNKNOWN_PRODUCT_SCOPE")
    )
    gate51_scope_basis = (
        str(product_spec["gate51_scope_basis"])
        if product_spec is not None
        else "UNSUPPORTED_OR_UNKNOWN_PRODUCT_SCOPE"
    )
    optional_observations: Dict[str, Any] = {
        "open_arm_macrophage_observation": "NOT_SUBMITTED",
        "supplemental_il12_15_18_nk_observation": "NOT_SUBMITTED",
    }
    nk_shadow_endpoint_status = "MISSING_OR_INVALID"
    nk_uncertainty_regime = "MISSING_OR_INVALID"
    nk_crit_95_mult: Optional[float] = None
    nk_recomputed_u95: Optional[float] = None

    eff = record.get("host_effector_priming")
    if not isinstance(eff, Mapping):
        reasons.append("MISSING_HOST_EFFECTOR_PRIMING_BLOCK")
    else:
        # 3a. GATE-51 macrophage checks apply ONLY on GATE-51-applicable Reference products;
        # GATE-52 (IIP-0081 / DEC-163 / GY-043) applies to cloak-free Open-N and Arm-Z-Open-EP.
        if is_ref_arm:
            g51_pres = _require_strict_bool(
                eff,
                "gate51_macrophage_phagocytosis_criteria_preserved",
                "MISSING_GATE51_ORDINARY_AND_C3B_PHAGOCYTOSIS_CRITERIA_ATTESTATION",
                "NON_BOOL:gate51_macrophage_phagocytosis_criteria_preserved",
                reasons,
            )
            if g51_pres is False:
                reasons.append("GATE51_ORDINARY_AND_C3B_PHAGOCYTOSIS_CRITERIA_NOT_PRESERVED")

            mac_ok = _require_strict_bool(
                eff,
                "macrophage_m1_and_il12_il18_paired_with_m0",
                "MISSING_PRIMED_MACROPHAGE_CO_CULTURE_ON_GATE51_REFERENCE_ARM",
                "NON_BOOL_PRIMED_MACROPHAGE_CO_CULTURE",
                reasons,
            )
            if mac_ok is False:
                reasons.append("MISSING_PRIMED_MACROPHAGE_CO_CULTURE_ON_GATE51_REFERENCE_ARM")

            mac_ev_id = eff.get("macrophage_assay_evidence_id")
            if not _is_nonempty_str(mac_ev_id):
                reasons.append("MISSING_GATE51_MACROPHAGE_ASSAY_EVIDENCE_ID")
            else:
                declared_evidence_references["gate51_macrophage_assay_evidence_id"] = str(mac_ev_id).strip()

            # Contradictory numeric GATE-51 macrophage metrics (> 5.0% point/upper95 or SE > 2.5 pp) MUST HOLD even when booleans are True
            for mac_prefix in ("ordinary", "c3b"):
                pt_key = f"obs_{mac_prefix}_phagocytosis_pct"
                se_key = f"obs_{mac_prefix}_phagocytosis_se"
                u95_key = f"obs_{mac_prefix}_phagocytosis_upper95_pct"
                pt_v = eff.get(pt_key)
                se_v = eff.get(se_key)
                u95_v = eff.get(u95_key)
                if pt_key in eff:
                    if not _is_finite_real(pt_v) or float(pt_v) < 0.0 or float(pt_v) > 100.0:
                        reasons.append(f"INVALID_GATE51_MACROPHAGE_METRIC:{pt_key}")
                    elif float(pt_v) > 5.0:
                        reasons.append(f"CONTRADICTORY_GATE51_MACROPHAGE_POINT_GT_5PCT:{pt_key}:{float(pt_v):.4f}")
                if se_key in eff:
                    if not _is_finite_real(se_v) or float(se_v) < 0.0 or float(se_v) > 2.5:
                        reasons.append(f"CONTRADICTORY_GATE51_MACROPHAGE_SE_OUT_OF_RANGE_0_TO_2P5:{se_key}:{se_v!r}")
                if pt_key in eff and se_key in eff and _is_finite_real(pt_v) and _is_finite_real(se_v) and float(se_v) >= 0.0:
                    recomp_mac_u95 = float(pt_v) + WETLAB_CONTRACT_CRIT_95_MULT * float(se_v)
                    if recomp_mac_u95 > 5.0:
                        reasons.append(f"CONTRADICTORY_GATE51_MACROPHAGE_UPPER95_GT_5PCT:{mac_prefix}:{recomp_mac_u95:.4f}")
                if u95_key in eff:
                    if not _is_finite_real(u95_v) or float(u95_v) < 0.0 or float(u95_v) > 100.0:
                        reasons.append(f"INVALID_GATE51_MACROPHAGE_METRIC:{u95_key}")
                    elif float(u95_v) > 5.0:
                        reasons.append(f"CONTRADICTORY_GATE51_MACROPHAGE_SUPPLIED_UPPER95_GT_5PCT:{u95_key}:{float(u95_v):.4f}")
        elif is_open_arm:
            if is_gate52_arm:
                g52_mac_id = eff.get("gate52_same_lot_macrophage_assay_evidence_id")
                if not _is_nonempty_str(g52_mac_id):
                    reasons.append("HOLD:GATE52_CLOAK_FREE_ARM_MISSING_SAME_LOT_MACROPHAGE_EVIDENCE_ID")
                else:
                    declared_evidence_references["gate52_same_lot_macrophage_assay_evidence_id"] = str(g52_mac_id).strip()
            # GATE-51 is explicitly excluded on Open Track arms; optional truly non-holding observation slot
            # Validation issues go strictly to supplemental_validation_warnings (NEVER mandatory reasons).
            opt_mac = eff.get("optional_open_arm_macrophage_observation")
            if opt_mac is not None:
                if not isinstance(opt_mac, Mapping):
                    supplemental_warnings.append("INVALID_OPTIONAL_OPEN_ARM_MACROPHAGE_OBSERVATION_SCHEMA")
                    optional_observations["open_arm_macrophage_observation"] = "MALFORMED_SUPPLEMENTAL_NON_HOLDING"
                else:
                    ev_mac = opt_mac.get("evaluated")
                    if not isinstance(ev_mac, bool):
                        supplemental_warnings.append("NON_BOOL:optional_open_arm_macrophage_observation.evaluated")
                        optional_observations["open_arm_macrophage_observation"] = "MALFORMED_SUPPLEMENTAL_NON_HOLDING"
                    else:
                        optional_observations["open_arm_macrophage_observation"] = "RECORDED_NON_HOLDING" if ev_mac else "NOT_EVALUATED_NON_HOLDING"
                        opt_mac_id = opt_mac.get("assay_evidence_id")
                        if _is_nonempty_str(opt_mac_id):
                            declared_evidence_references["open_arm_macrophage_assay_evidence_id"] = str(opt_mac_id).strip()

        # 3b. Replicate-aware proposed shadow completeness/cap mirror of wetlab_contract.py
        # IL-12/18 SIRPalpha-low CD94-blocked NK endpoint (strictly mutually exclusive measured
        # vs. deferred states; cloak-free GATE-52 arms cannot defer NK; strict integer n in [6, 10000]).
        nk_mirror = eff.get("il12_il18_sirpa_low_nk_shadow_mirror")
        if not isinstance(nk_mirror, Mapping):
            reasons.append("MISSING_IL12_IL18_SIRPA_LOW_NK_SHADOW_MIRROR_BLOCK")
        else:
            nk_status = nk_mirror.get("status")
            if nk_status == NK_SHADOW_DEFERRED_STATUS:
                if is_gate52_arm:
                    nk_shadow_endpoint_status = "BLOCKED_DEFERRED_ON_GATE52_ARM"
                    nk_uncertainty_regime = "GATE52_REQUIRES_MEASURED_NK"
                    reasons.append("HOLD:GATE52_CLOAK_FREE_ARM_CANNOT_DEFER_NK_UNDER_IIP0081")
                contradictory_nk_keys = sorted(
                    k for k in MEASURED_NK_KEYS
                    if (k in nk_mirror) or (k in eff) or (k in record)
                )
                if contradictory_nk_keys:
                    nk_shadow_endpoint_status = "CONTRADICTORY_DEFERRED_WITH_MEASURED_FIELDS"
                    nk_uncertainty_regime = "CONTRADICTORY_DEFERRED_WITH_MEASURED_FIELDS"
                    reasons.append(
                        f"HOLD:CONTRADICTORY_DEFERRED_NK_CONTAINS_MEASURED_FIELDS:{','.join(contradictory_nk_keys)}"
                    )
                elif not is_gate52_arm:
                    nk_shadow_endpoint_status = NK_SHADOW_DEFERRED_STATUS
                    nk_uncertainty_regime = "DEFERRED_UNMEASURED_PROVISIONAL_CORE14"
            elif nk_status == "UNAVAILABLE":
                nk_shadow_endpoint_status = "UNAVAILABLE"
                nk_uncertainty_regime = "UNAVAILABLE_SENTINEL_HELD_IN_SHADOW"
                reasons.append("HOLD_NK_UNAVAILABLE_SENTINEL_UNRESOLVED_FOR_SHADOW")
            elif nk_status == "MEASURED":
                nk_shadow_endpoint_status = "MEASURED"
                prov = _require_strict_bool(
                    nk_mirror,
                    "cd94_blocked_sirpa_low_provenance",
                    "MISSING_CD94_BLOCKED_SIRPA_LOW_PROVENANCE",
                    "NON_BOOL:cd94_blocked_sirpa_low_provenance",
                    reasons,
                )
                if prov is False:
                    reasons.append("FALSE_CD94_BLOCKED_SIRPA_LOW_PROVENANCE")

                nk_ev_id = nk_mirror.get("nk_assay_evidence_id")
                if not _is_nonempty_str(nk_ev_id):
                    reasons.append("MISSING_NK_ASSAY_EVIDENCE_ID")
                else:
                    declared_evidence_references["nk_assay_evidence_id"] = str(nk_ev_id).strip()

                # Replicate-aware critical multiplier matching scripts/wetlab_contract.py strictly:
                # strict integer n in [6, 10000] (rejects floats, near-integers, bools, explicit null).
                crit_95_mult: Optional[float] = WETLAB_CONTRACT_CRIT_95_MULT
                nk_uncertainty_regime = "DEFAULT_NORMAL_1P644854_REPLICATES_OMITTED"
                if "obs_stage0_independent_lot_replicates_n" in nk_mirror:
                    n_rep_raw = nk_mirror["obs_stage0_independent_lot_replicates_n"]
                    if n_rep_raw is None:
                        reasons.append("HOLD_NK_STAGE0_REPLICATES_EXPLICIT_NULL_NOT_OMITTED")
                        nk_uncertainty_regime = "INVALID_EXPLICIT_NULL_STAGE0_REPLICATES"
                        crit_95_mult = None
                    else:
                        n_rep_int: Optional[int] = None
                        if isinstance(n_rep_raw, int) and not isinstance(n_rep_raw, bool):
                            if STAGE0_MIN_INDEPENDENT_LOT_REPLICATES <= n_rep_raw <= STAGE0_MAX_INDEPENDENT_LOT_REPLICATES:
                                n_rep_int = n_rep_raw
                        if n_rep_int is None:
                            n_rep_label = (
                                f"<int:bit_length={n_rep_raw.bit_length()}>"
                                if isinstance(n_rep_raw, int) and not isinstance(n_rep_raw, bool) and n_rep_raw.bit_length() > 10000
                                else repr(n_rep_raw)
                            )
                            reasons.append(f"HOLD_NK_STAGE0_REPLICATES_OUT_OF_RANGE_6_TO_10000:{n_rep_label}")
                            nk_uncertainty_regime = "INVALID_OR_OUT_OF_RANGE_STAGE0_REPLICATES_6_TO_10000"
                            crit_95_mult = None
                        else:
                            crit_95_mult = student_t_ppf_one_sided_95(float(n_rep_int - 1))
                            nk_uncertainty_regime = f"ONE_SIDED_STUDENT_T_DF_{n_rep_int - 1}"
                nk_crit_95_mult = crit_95_mult

                nk_pt = nk_mirror.get("obs_il12_il18_sirpa_low_nk_lysis_pct")
                nk_se = nk_mirror.get("obs_il12_il18_sirpa_low_nk_lysis_se")
                nk_pt_valid = _is_finite_real(nk_pt) and 0.0 <= float(nk_pt) <= 100.0
                nk_se_is_num = _is_finite_real(nk_se)
                nk_se_in_frozen_range = (
                    nk_se_is_num
                    and BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MIN_SE_PCT
                    <= float(nk_se)
                    <= BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MAX_SE_PCT
                )
                if not nk_pt_valid:
                    reasons.append("MISSING_OR_INVALID_OBS_IL12_IL18_SIRPA_LOW_NK_LYSIS_PCT")
                if not nk_se_is_num:
                    reasons.append("MISSING_OR_INVALID_OBS_IL12_IL18_SIRPA_LOW_NK_LYSIS_SE")
                elif not nk_se_in_frozen_range:
                    reasons.append(f"HOLD_NK_SE_OUT_OF_FROZEN_RANGE_0P001_TO_3P0:{float(nk_se):.6f}")
                if nk_pt_valid:
                    pt_f = float(nk_pt)
                    if pt_f > BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MAX_PCT:
                        reasons.append(f"BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_GT_10PCT:{pt_f:.6f}")
                    if nk_se_is_num and 0.0 <= float(nk_se) <= 100.0 and crit_95_mult is not None:
                        se_f = float(nk_se)
                        # Unrounded comparison matching 4cb3f55:scripts/wetlab_contract.py:3546,4105,4151
                        nk_recomputed_u95 = pt_f + crit_95_mult * se_f
                        if nk_recomputed_u95 > BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MAX_PCT:
                            reasons.append(f"BASELINE_IL12_IL18_SIRPA_LOW_NK_RECOMPUTED_UPPER95_GT_10PCT:{nk_recomputed_u95:.6f}")
                    supplied_u95_vals: List[float] = []
                    for sup_key in (
                        "obs_il12_il18_sirpa_low_nk_lysis_upper95",
                        "obs_il12_il18_sirpa_low_nk_lysis_upper95_pct",
                    ):
                        if sup_key in nk_mirror:
                            sup_u95 = nk_mirror.get(sup_key)
                            if not _is_finite_real(sup_u95) or float(sup_u95) < 0.0 or float(sup_u95) > 100.0:
                                reasons.append(f"INVALID_SUPPLIED_IL12_IL18_SIRPA_LOW_NK_UPPER95:{sup_key}")
                            else:
                                u95_f = float(sup_u95)
                                supplied_u95_vals.append(u95_f)
                                if u95_f < pt_f:
                                    reasons.append(f"INVALID_BASELINE_NK_UPPER95_BELOW_POINT:{u95_f:.6f}<{pt_f:.6f}")
                                if nk_recomputed_u95 is not None and abs(u95_f - nk_recomputed_u95) > SUPPLIED_NK_UPPER95_TOL:
                                    reasons.append(
                                        f"HOLD_NK_SUPPLIED_UPPER95_MISMATCH:{sup_key}:{u95_f:.6f}!={nk_recomputed_u95:.6f}"
                                    )
                                if u95_f > BASELINE_IL12_IL18_SIRPA_LOW_NK_LYSIS_MAX_PCT:
                                    reasons.append(f"BASELINE_IL12_IL18_SIRPA_LOW_NK_UPPER95_GT_10PCT:{u95_f:.6f}")
                    if len(supplied_u95_vals) == 2 and abs(supplied_u95_vals[0] - supplied_u95_vals[1]) > 1e-9:
                        reasons.append("CONFLICTING_SUPPLIED_NK_UPPER95_KEYS")
            else:
                reasons.append(f"INVALID_IL12_IL18_SIRPA_LOW_NK_SHADOW_MIRROR_STATUS:{nk_status!r}")

        # 3c. Optional supplemental 3-cytokine IL-12/15/18 NK observation (truly non-holding: malformed entries
        # are reported strictly in supplemental_validation_warnings and NEVER appended to mandatory reasons).
        opt_nk3 = eff.get("optional_supplemental_il12_15_18_nk_observation")
        if opt_nk3 is not None:
            if not isinstance(opt_nk3, Mapping):
                supplemental_warnings.append("INVALID_OPTIONAL_SUPPLEMENTAL_IL12_15_18_NK_OBSERVATION_SCHEMA")
                optional_observations["supplemental_il12_15_18_nk_observation"] = "MALFORMED_SUPPLEMENTAL_NON_HOLDING"
            else:
                ev_nk3 = opt_nk3.get("evaluated")
                if not isinstance(ev_nk3, bool):
                    supplemental_warnings.append("NON_BOOL:optional_supplemental_il12_15_18_nk_observation.evaluated")
                    optional_observations["supplemental_il12_15_18_nk_observation"] = "MALFORMED_SUPPLEMENTAL_NON_HOLDING"
                elif ev_nk3 is True:
                    paired_ok = opt_nk3.get("paired_with_resting")
                    ev_id = opt_nk3.get("assay_evidence_id")
                    sup_bad = False
                    if not isinstance(paired_ok, bool):
                        supplemental_warnings.append("NON_BOOL:optional_supplemental_il12_15_18_nk_observation.paired_with_resting")
                        sup_bad = True
                    if not _is_nonempty_str(ev_id):
                        supplemental_warnings.append("MISSING_EVIDENCE_ID:optional_supplemental_il12_15_18_nk_observation")
                        sup_bad = True
                    else:
                        declared_evidence_references["supplemental_il12_15_18_nk_assay_evidence_id"] = str(ev_id).strip()
                    optional_observations["supplemental_il12_15_18_nk_observation"] = (
                        "RECORDED_WITH_SUPPLEMENTAL_WARNINGS_NON_HOLDING" if sup_bad else "RECORDED_SUPPLEMENTAL_NON_BASELINE"
                    )
                else:
                    optional_observations["supplemental_il12_15_18_nk_observation"] = "NOT_EVALUATED_OPTIONAL"

        # 3d. Proposed O-miR-Open CD8+ ILT2+ hypothesis check (PMID:41800033 review; PMID:42258315 RCC bystander model)
        if is_omir_tcell:
            ilt2_ok = _require_strict_bool(
                eff,
                "cd8_ilt2_ifng_tnfa_primed_tested",
                "MISSING_OMIR_PROPOSED_PRIMED_CD8_ILT2_CO_CULTURE",
                "NON_BOOL_OMIR_PROPOSED_PRIMED_CD8_ILT2_CO_CULTURE",
                reasons,
            )
            if ilt2_ok is False:
                reasons.append("MISSING_OMIR_PROPOSED_PRIMED_CD8_ILT2_CO_CULTURE")
            elif ilt2_ok is True:
                ilt2_id = eff.get("cd8_ilt2_assay_evidence_id")
                if not _is_nonempty_str(ilt2_id):
                    reasons.append("MISSING_OMIR_CD8_ILT2_ASSAY_EVIDENCE_ID")
                else:
                    declared_evidence_references["cd8_ilt2_assay_evidence_id"] = str(ilt2_id).strip()

    # 4. OQ-001 / Decision Exp #1 HLA-E cytoplasmic-tail comparator guard (version-scoped: mandatory on all products
    # encoding an engineered HLA-E SCT transgene including A v0.8.0/v0.9.0, legacy ISLET1_DESIGN_X_V080_REF, Y, and Z;
    # NOT required on Wave-6 ISLET1_DESIGN_X_V090 which omits an engineered HLA-E SCT transgene)
    hlae_comp = record.get("hlae_tail_comparator")
    if hlae_comp is None:
        if is_hlae_product:
            reasons.append("MISSING_HLAE_TAIL_COMPARATOR_ON_HLAE_PRODUCT")
    elif not isinstance(hlae_comp, Mapping):
        reasons.append("INVALID_HLAE_TAIL_COMPARATOR_BLOCK")
    else:
        ev_flag = _require_strict_bool(
            hlae_comp,
            "evaluated",
            "MISSING_BOOL:hlae_tail_comparator.evaluated",
            "NON_BOOL:hlae_tail_comparator.evaluated",
            reasons,
        )
        if is_hlae_product and ev_flag is False:
            reasons.append("HLAE_TAIL_COMPARATOR_NOT_EVALUATED_ON_HLAE_PRODUCT")
        if ev_flag is True:
            comp_id = hlae_comp.get("comparator_construct_id")
            if not _is_nonempty_str(comp_id):
                reasons.append("MISSING_HLAE_COMPARATOR_CONSTRUCT_ID")
            qb_id = hlae_comp.get("quantibrite_evidence_id")
            if not _is_nonempty_str(qb_id):
                reasons.append("MISSING_HLAE_QUANTIBRITE_EVIDENCE_ID")
            comp_lot = hlae_comp.get("same_lot_id")
            if not _is_nonempty_str(comp_lot):
                reasons.append("MISSING_HLAE_COMPARATOR_SAME_LOT_ID")
            elif top_lot_id is not None and str(comp_lot).strip() != top_lot_id:
                reasons.append(f"HLAE_COMPARATOR_LOT_MISMATCH:{str(comp_lot).strip()}!={top_lot_id}")
            hyp_ok = _require_strict_bool(
                hlae_comp,
                "hypoxic_72h_1pct_o2_quantibrite_measured",
                "MISSING_HLAE_TAIL_72H_HYPOXIC_QUANTIBRITE",
                "NON_BOOL:hypoxic_72h_1pct_o2_quantibrite_measured",
                reasons,
            )
            if hyp_ok is False:
                reasons.append("MISSING_HLAE_TAIL_72H_HYPOXIC_QUANTIBRITE")
            nkg2c_ok = _require_strict_bool(
                hlae_comp,
                "nkg2c_adaptive_nk_counter_screen_passed",
                "GY009_BLOCK_HLAE_TAIL_WITHOUT_NKG2C_COUNTER_SCREEN",
                "NON_BOOL:nkg2c_adaptive_nk_counter_screen_passed",
                reasons,
            )
            if nkg2c_ok is False:
                reasons.append("GY009_BLOCK_HLAE_TAIL_WITHOUT_NKG2C_COUNTER_SCREEN")
            nk_cs_id = hlae_comp.get("nk_counterscreen_evidence_id")
            if nkg2c_ok is True and not _is_nonempty_str(nk_cs_id):
                reasons.append("MISSING_NK_COUNTERSCREEN_EVIDENCE_ID")
            elif _is_nonempty_str(nk_cs_id):
                declared_evidence_references["nk_counterscreen_evidence_id"] = str(nk_cs_id).strip()
            if _is_nonempty_str(comp_id) and _is_nonempty_str(qb_id) and _is_nonempty_str(comp_lot):
                declared_evidence_references["hlae_tail_comparator"] = {
                    "comparator_construct_id": str(comp_id).strip(),
                    "quantibrite_evidence_id": str(qb_id).strip(),
                    "same_lot_id": str(comp_lot).strip(),
                }

    verdict = PASS_VERDICT if not reasons else HOLD_VERDICT
    return {
        "schema_version": SCHEMA_VERSION,
        "decision_id": DECISION_ID,
        "contribution_id": CONTRIBUTION_ID,
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "arm_id": arm_raw,
        "product_version": product_version,
        "hlae_comparator_applicable": is_hlae_product,
        "gate51_macrophage_scope": gate51_scope,
        "gate51_scope_basis": gate51_scope_basis,
        "gate52_innate_applicable": is_gate52_arm,
        "nk_shadow_check_scope": "PROPOSED_SHADOW_COMPLETENESS_AND_CAP_MIRROR_AUTHORITATIVE_ADJUDICATION_IN_WETLAB_CONTRACT_PY",
        "nk_shadow_endpoint_status": nk_shadow_endpoint_status,
        "nk_uncertainty_regime": nk_uncertainty_regime,
        "nk_crit_95_multiplier": nk_crit_95_mult,
        "nk_shadow_recomputed_upper95_pct": nk_recomputed_u95,
        "declared_evidence_references": declared_evidence_references,
        "independent_evidence_verification_status": "DECLARED_ONLY_NOT_INDEPENDENTLY_VERIFIED",
        "optional_shadow_observations": optional_observations,
        "supplemental_validation_warnings": supplemental_warnings,
        "verdict": verdict,
        "verdict_interpretation": (
            "ATTESTATION_AND_DECLARED_METRIC_COMPLETENESS_ONLY_NOT_INDEPENDENTLY_ADJUDICATED_WETLAB_RELEASE"
            if not reasons
            else "HOLD_MISSING_OR_FAILED_SHADOW_REQUIREMENT"
        ),
        "reasons": reasons,
    }


def build_receipt(repo_root: Path, snapshot_path: Path) -> Dict[str, Any]:
    frozen = verify_frozen_pins(repo_root)
    require(frozen["all_frozen_pins_verified"], f"Frozen pin mismatch: {frozen['mismatches']}")
    seqs, snap_meta = load_and_verify_uniprot_snapshot(snapshot_path)
    audit = run_cross_species_audit(seqs)
    supported_registry = [
        {"arm_id": arm_id, "product_version": pv, **spec}
        for (arm_id, pv), spec in sorted(SUPPORTED_KW_B_PRODUCTS.items())
    ]
    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "decision_id": DECISION_ID,
        "contribution_id": CONTRIBUTION_ID,
        "rule_c3_cleanroom": True,
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "frozen_pins": frozen,
        "supported_products_registry": supported_registry,
        "uniprot_snapshot": snap_meta,
        "cross_species_audit": audit,
    }
    payload["receipt_sha256"] = _sha256_bytes(_canonical_json(payload).encode("utf-8"))
    return payload


def _make_valid_nk_mirror(point: float = 6.2, se: float = 1.3) -> Dict[str, Any]:
    return {
        "status": "MEASURED",
        "cd94_blocked_sirpa_low_provenance": True,
        "obs_il12_il18_sirpa_low_nk_lysis_pct": point,
        "obs_il12_il18_sirpa_low_nk_lysis_se": se,
        "nk_assay_evidence_id": "NK-IL12-18-ASSAY-001",
    }


def _make_valid_ref_record(arm: str = "A", product_version: Optional[str] = None) -> Dict[str, Any]:
    pv = product_version or DEFAULT_PRODUCT_VERSION_BY_ARM[arm]
    spec = SUPPORTED_KW_B_PRODUCTS[(arm, pv)]
    rec: Dict[str, Any] = {
        "arm_id": arm,
        "product_version": pv,
        "evidence_receipt_id": "RCPT-STAGE0-SHADOW-001",
        "lot_id": f"LOT-{arm}-001",
        "switch_transgene_species": "human_exact_in_human_sc_islet",
        "extrapolates_rodent_or_canine_mhc_e_to_human_hla_e": False,
        "extrapolates_adult_mouse_mafb_to_human": False,
        "host_effector_priming": {
            "gate51_macrophage_phagocytosis_criteria_preserved": True,
            "macrophage_m1_and_il12_il18_paired_with_m0": True,
            "macrophage_assay_evidence_id": "G51-MAC-ASSAY-001",
            "il12_il18_sirpa_low_nk_shadow_mirror": _make_valid_nk_mirror(6.2, 1.3),
        },
    }
    if spec["has_hla_e"]:
        rec["hlae_tail_comparator"] = {
            "evaluated": True,
            "comparator_construct_id": f"{pv}_HLAE_TAIL_WT_VS_KW",
            "quantibrite_evidence_id": "QB-HYPOXIA-72H-001",
            "same_lot_id": f"LOT-{arm}-001",
            "hypoxic_72h_1pct_o2_quantibrite_measured": True,
            "nkg2c_adaptive_nk_counter_screen_passed": True,
            "nk_counterscreen_evidence_id": "NK-NKG2C-SCREEN-001",
        }
    return rec


def _make_valid_open_record(arm: str = "Open-S", product_version: Optional[str] = None) -> Dict[str, Any]:
    pv = product_version or DEFAULT_PRODUCT_VERSION_BY_ARM[arm]
    spec = SUPPORTED_KW_B_PRODUCTS[(arm, pv)]
    eff: Dict[str, Any] = {
        "il12_il18_sirpa_low_nk_shadow_mirror": _make_valid_nk_mirror(5.8, 1.2),
    }
    if spec["gate52_applicable"]:
        eff["gate52_same_lot_macrophage_assay_evidence_id"] = f"G52-MAC-{arm}-001"
    if spec["omir_tcell_applicable"]:
        eff["cd8_ilt2_ifng_tnfa_primed_tested"] = True
        eff["cd8_ilt2_assay_evidence_id"] = "OMIR-CD8-ILT2-001"
    return {
        "arm_id": arm,
        "product_version": pv,
        "evidence_receipt_id": "RCPT-OPEN-SHADOW-001",
        "lot_id": f"LOT-{arm}-001",
        "switch_transgene_species": "human_exact_in_human_sc_islet",
        "extrapolates_rodent_or_canine_mhc_e_to_human_hla_e": False,
        "extrapolates_adult_mouse_mafb_to_human": False,
        "host_effector_priming": eff,
    }


def run_internal_self_tests(
    repo_root: Path,
    snapshot_path: Path,
    prebuilt_receipt: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    passed = 0

    def _expect(cond: bool, label: str) -> None:
        nonlocal passed
        require(cond, f"SELF-TEST FAILED: {label}")
        passed += 1

    # 1-2. AST checks: zero ast.Assert and zero bare except:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    _expect([n for n in ast.walk(tree) if isinstance(n, ast.Assert)] == [], "Zero ast.Assert nodes")
    _expect([n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None] == [], "Zero bare except:")

    # 3-4. Strict JSON duplicate-key & Infinity rejection
    dup_err = False
    try:
        json.loads('{"k":1,"k":2}', object_pairs_hook=_strict_pairs_hook)
    except ValueError:
        dup_err = True
    _expect(dup_err, "Duplicate JSON key rejected")

    nan_err = False
    try:
        json.loads('{"k":Infinity}', parse_constant=_reject_nonfinite_constant)
    except ValueError:
        nan_err = True
    _expect(nan_err, "Infinity JSON constant rejected")

    # 5-13. Pure-Python NW & Gotoh affine unit checks (incl. +1P target-sequence adjacency with intervening gaps!)
    al_a, al_b = nw_global_align("MDLSSPQTR", "VDSSSHKN")
    _, st_p, _ = extract_aligned_site(al_a, al_b, 5, True)
    _expect("MOTIF_LOST(+1P->" in st_p, "NW catches +1P CDK1 proline motif loss")

    _, st_ins, _ = extract_aligned_site("MDLS-PQTR", "MDLSAPQTR", 4, True)
    _expect(st_ins == "MOTIF_LOST(+1P->A)", "Target insertion between S and P caught as MOTIF_LOST(+1P->A)")

    _, st_del_q, _ = extract_aligned_site("MDLSPQTR", "MDLS-QTR", 4, True)
    _expect(st_del_q == "MOTIF_LOST(+1P->Q)", "Target deletion of P resolves true target +1 neighbor Q")
    _, st_del_p, _ = extract_aligned_site("MDLSP-TR", "MDLS-PTR", 4, True)
    _expect(st_del_p == "CONSERVED", "Contiguous target SP across alignment gap stays CONSERVED")

    _, st_both, _ = extract_aligned_site("MDLSSPQTR", "MDLSTY-TR", 5, True)
    _expect(st_both == "MOTIF_LOST(+1P->Y,ST_SWAP(S->T))", "Simultaneous +1P loss + ST_SWAP reported cleanly")

    al_aff_a, al_aff_b = nw_affine_global_align("MDLSSPQTR", "EVDSSSHKN", -10, -1)
    _, st_aff, _ = extract_aligned_site(al_aff_a, al_aff_b, 5, True)
    _expect(st_aff == "MOTIF_LOST(+1P->S)", "Gotoh affine alignment reproduces CASP8 S387 +1P loss")

    al_a2, al_b2 = nw_global_align("SKKQSDTHL", "SKNRNDTQF")
    _, st_n, _ = extract_aligned_site(al_a2, al_b2, 5, False)
    _expect(st_n == "LOST(S->N)", "NW catches CD274 S283 S->N loss")

    al_a3, al_b3 = nw_global_align("SESHSL", "SESHSL")
    _, st_end, _ = extract_aligned_site(al_a3, al_b3, 5, False)
    _expect(st_end == "CONSERVED", "C-terminal 6-mer edge site handled cleanly")

    al_a4, al_b4 = nw_global_align("KAVEEPLNAFKESKGMM", "KAVEEPLNE")
    _, st_del, _ = extract_aligned_site(al_a4, al_b4, 13, False)
    _expect(st_del == "DELETED(S->-)", "C-terminal truncation reported as DELETED(S->-)")

    # 14. Taxid tamper check on snapshot verifier
    raw_snap = _load_json_strict(snapshot_path)
    tampered = json.loads(json.dumps(raw_snap))
    tampered["entries"]["P55211"]["organism_taxid"] = 10090
    tb = {k: v for k, v in tampered.items() if k != "snapshot_sha256"}
    tampered["snapshot_sha256"] = _sha256_bytes(_canonical_json(tb).encode("utf-8"))
    taxid_rejected = False
    try:
        verify_uniprot_snapshot_doc(tampered)
    except RuntimeError:
        taxid_rejected = True
    _expect(taxid_rejected, "Tampered organism_taxid rejected")

    # 15-48. Hardened shadow evaluator tests
    _expect(evaluate_preclinical_and_effector_record("not_a_dict")["verdict"] == "REJECT_INVALID_SCHEMA", "Non-dict record rejected")  # type: ignore[arg-type]

    good_a = _make_valid_ref_record("A")
    ev_a = evaluate_preclinical_and_effector_record(good_a)
    _expect(ev_a["verdict"] == PASS_VERDICT, "Valid Design A record passes with attestation-completeness-only verdict")
    _expect(ev_a["release_authorizing"] is False and ev_a["live_odds_delta_pp"] == 0.0, "Shadow mode & +0.00 pp")
    _expect(ev_a["gate51_macrophage_scope"] == "APPLICABLE_REFERENCE_TRACK_GATE51" and ev_a["gate51_scope_basis"] == "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "Design A tagged as canonical live GATE-51 Reference scope")
    _expect(
        ev_a["declared_evidence_references"]["nk_counterscreen_evidence_id"] == "NK-NKG2C-SCREEN-001"
        and ev_a["declared_evidence_references"]["nk_assay_evidence_id"] == "NK-IL12-18-ASSAY-001"
        and ev_a["independent_evidence_verification_status"] == "DECLARED_ONLY_NOT_INDEPENDENTLY_VERIFIED",
        "All declared evidence references echoed with non-independent verification label",
    )

    # Legacy/candidate Reference variants tagged PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT
    ev_dx80_ok = evaluate_preclinical_and_effector_record(_make_valid_ref_record("X", "ISLET1_DESIGN_X_V080_REF"))
    _expect(
        ev_dx80_ok["verdict"] == PASS_VERDICT
        and ev_dx80_ok["gate51_scope_basis"] == "PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT",
        "Legacy ISLET1_DESIGN_X_V080_REF tagged as PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT",
    )

    # Legacy Design X (ISLET1_DESIGN_X_V080_REF) requires HLA-E comparator; Wave-6 ISLET1_DESIGN_X_V090 omits engineered HLA-E SCT
    dx_v090 = _make_valid_ref_record("X", "ISLET1_DESIGN_X_V090")
    ev_dx90 = evaluate_preclinical_and_effector_record(dx_v090)
    _expect(ev_dx90["verdict"] == PASS_VERDICT and ev_dx90["hlae_comparator_applicable"] is False and ev_dx90["gate51_scope_basis"] == "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT", "Wave-6 ISLET1_DESIGN_X_V090 passes without HLA-E comparator under live GATE-51 scope")

    dx_v080_no_hlae = _make_valid_ref_record("X", "ISLET1_DESIGN_X_V080_REF")
    del dx_v080_no_hlae["hlae_tail_comparator"]
    ev_dx80 = evaluate_preclinical_and_effector_record(dx_v080_no_hlae)
    _expect(ev_dx80["verdict"] == HOLD_VERDICT and "MISSING_HLAE_TAIL_COMPARATOR_ON_HLAE_PRODUCT" in ev_dx80["reasons"], "Legacy ISLET1_DESIGN_X_V080_REF HOLDS without HLA-E comparator")

    # Unsupported product_version rejected
    bad_pv = dict(good_a, product_version="UNSUPPORTED-FAKE-V99")
    _expect("UNSUPPORTED_PRODUCT_VERSION:A:UNSUPPORTED-FAKE-V99" in evaluate_preclinical_and_effector_record(bad_pv)["reasons"], "Unsupported product_version rejected")

    # Missing product_version / evidence_receipt_id / nk_counterscreen_evidence_id rejected
    no_pv = {k: v for k, v in good_a.items() if k != "product_version"}
    _expect("MISSING_PRODUCT_VERSION" in evaluate_preclinical_and_effector_record(no_pv)["reasons"], "Missing product_version holds")
    no_rid = {k: v for k, v in good_a.items() if k != "evidence_receipt_id"}
    _expect("MISSING_EVIDENCE_RECEIPT_ID" in evaluate_preclinical_and_effector_record(no_rid)["reasons"], "Missing evidence_receipt_id holds")
    no_nk_id = json.loads(json.dumps(good_a))
    del no_nk_id["hlae_tail_comparator"]["nk_counterscreen_evidence_id"]
    _expect("MISSING_NK_COUNTERSCREEN_EVIDENCE_ID" in evaluate_preclinical_and_effector_record(no_nk_id)["reasons"], "Missing NK counterscreen evidence_id holds")

    # Whitespace/unknown arm_id rejected
    _expect(any("INVALID_OR_UNNORMALIZED_ARM_ID" in r for r in evaluate_preclinical_and_effector_record(dict(good_a, arm_id=" O-miR-Open "))["reasons"]), "Whitespace-padded arm_id rejected")
    _expect(any("INVALID_OR_UNNORMALIZED_ARM_ID" in r for r in evaluate_preclinical_and_effector_record(dict(good_a, arm_id="FAKE_ARM"))["reasons"]), "Unknown arm_id rejected")

    # Missing/non-bool extrapolation keys rejected
    no_extrap = {k: v for k, v in good_a.items() if k != "extrapolates_adult_mouse_mafb_to_human"}
    _expect(any("MISSING_BOOL:extrapolates_adult_mouse_mafb_to_human" in r for r in evaluate_preclinical_and_effector_record(no_extrap)["reasons"]), "Omitted extrapolation bool rejected")
    str_extrap = dict(good_a, extrapolates_rodent_or_canine_mhc_e_to_human_hla_e="true")
    _expect(any("NON_BOOL:extrapolates_rodent_or_canine_mhc_e_to_human_hla_e" in r for r in evaluate_preclinical_and_effector_record(str_extrap)["reasons"]), "String 'true' rejected")

    # Open-S (Open Track) passes cleanly with measured NK mirror OR typed provisional core-panel deferral
    good_os = _make_valid_open_record("Open-S")
    ev_os = evaluate_preclinical_and_effector_record(good_os)
    _expect(ev_os["verdict"] == PASS_VERDICT and ev_os["gate51_macrophage_scope"] == "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY", "Open-S passes cleanly without GATE-51")

    os_def = json.loads(json.dumps(good_os))
    os_def["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {"status": NK_SHADOW_DEFERRED_STATUS}
    ev_def = evaluate_preclinical_and_effector_record(os_def)
    _expect(ev_def["verdict"] == PASS_VERDICT and ev_def["nk_shadow_endpoint_status"] == NK_SHADOW_DEFERRED_STATUS, "Typed deferral preserves provisional core-panel compatibility without false HOLD")

    # Mutually exclusive measured vs deferred NK state: deferred + any measured field MUST HOLD
    os_contra = json.loads(json.dumps(good_os))
    os_contra["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        "status": NK_SHADOW_DEFERRED_STATUS,
        "obs_il12_il18_sirpa_low_nk_lysis_pct": 15.0,
    }
    ev_contra = evaluate_preclinical_and_effector_record(os_contra)
    _expect(
        ev_contra["verdict"] == HOLD_VERDICT
        and any("HOLD:CONTRADICTORY_DEFERRED_NK_CONTAINS_MEASURED_FIELDS" in r for r in ev_contra["reasons"]),
        "Contradictory deferred NK record containing measured obs_il12_il18_sirpa_low_nk_lysis_pct=15.0 holds",
    )

    # Replicate-aware Student-t (n=6 -> df=5, t_{0.95,5}=2.015048...) vs default normal (1.644854) and unrounded cap comparison
    t5 = student_t_ppf_one_sided_95(5.0)
    _expect(abs(t5 - 2.015048372669157) < 1e-9, f"Exact Student-t t_{{0.95,5}} verified: {t5}")

    nk_norm_ok = json.loads(json.dumps(good_os))
    nk_norm_ok["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = _make_valid_nk_mirror(7.0, 1.6)
    ev_n_norm = evaluate_preclinical_and_effector_record(nk_norm_ok)
    _expect(
        ev_n_norm["verdict"] == PASS_VERDICT
        and ev_n_norm["nk_uncertainty_regime"] == "DEFAULT_NORMAL_1P644854_REPLICATES_OMITTED",
        "point=7.0, se=1.6 passes under default normal when replicates omitted (9.6318 <= 10.0)",
    )

    nk_t6_hold = json.loads(json.dumps(nk_norm_ok))
    nk_t6_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_stage0_independent_lot_replicates_n"] = 6
    ev_t6 = evaluate_preclinical_and_effector_record(nk_t6_hold)
    _expect(
        ev_t6["verdict"] == HOLD_VERDICT
        and ev_t6["nk_uncertainty_regime"] == "ONE_SIDED_STUDENT_T_DF_5"
        and any("BASELINE_IL12_IL18_SIRPA_LOW_NK_RECOMPUTED_UPPER95_GT_10PCT" in r for r in ev_t6["reasons"]),
        "point=7.0, se=1.6 with n=6 replicates HOLDS under exact Student-t df=5 (10.224 > 10.0)",
    )

    nk_unround_hold = json.loads(json.dumps(good_os))
    nk_unround_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = _make_valid_nk_mirror(
        10.0 - WETLAB_CONTRACT_CRIT_95_MULT * 1.0 + 0.0004, 1.0
    )
    ev_ur = evaluate_preclinical_and_effector_record(nk_unround_hold)
    _expect(
        ev_ur["verdict"] == HOLD_VERDICT
        and any("BASELINE_IL12_IL18_SIRPA_LOW_NK_RECOMPUTED_UPPER95_GT_10PCT" in r for r in ev_ur["reasons"]),
        "Unrounded upper95=10.0004 (which rounds to 10.00 at 2 decimals) HOLDS via unrounded comparison",
    )

    nk_tiny_hold = json.loads(json.dumps(good_os))
    nk_tiny_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = _make_valid_nk_mirror(
        10.0 - WETLAB_CONTRACT_CRIT_95_MULT * 1.0 + 1e-7, 1.0
    )
    ev_ut = evaluate_preclinical_and_effector_record(nk_tiny_hold)
    _expect(
        ev_ut["verdict"] == HOLD_VERDICT
        and any("BASELINE_IL12_IL18_SIRPA_LOW_NK_RECOMPUTED_UPPER95_GT_10PCT" in r for r in ev_ut["reasons"]),
        "Unrounded upper95=10.0000001 HOLDS without rounding truncation",
    )

    nk_n5_hold = json.loads(json.dumps(good_os))
    nk_n5_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_stage0_independent_lot_replicates_n"] = 5
    ev_n5 = evaluate_preclinical_and_effector_record(nk_n5_hold)
    _expect(
        ev_n5["verdict"] == HOLD_VERDICT
        and any("HOLD_NK_STAGE0_REPLICATES_OUT_OF_RANGE_6_TO_10000" in r for r in ev_n5["reasons"]),
        "obs_stage0_independent_lot_replicates_n=5 HOLDS (below 6 minimum)",
    )

    nk_n6_pass = json.loads(json.dumps(good_os))
    nk_n6_pass["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        **_make_valid_nk_mirror(6.0, 1.5),
        "obs_stage0_independent_lot_replicates_n": 6,
    }
    ev_n6_pass = evaluate_preclinical_and_effector_record(nk_n6_pass)
    _expect(
        ev_n6_pass["verdict"] == PASS_VERDICT and ev_n6_pass["nk_uncertainty_regime"] == "ONE_SIDED_STUDENT_T_DF_5",
        "obs_stage0_independent_lot_replicates_n=6 passes within [6, 10000] when upper95 <= 10.0",
    )

    nk_n10000_pass = json.loads(json.dumps(good_os))
    nk_n10000_pass["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        **_make_valid_nk_mirror(6.0, 1.5),
        "obs_stage0_independent_lot_replicates_n": 10000,
    }
    ev_n10k = evaluate_preclinical_and_effector_record(nk_n10000_pass)
    _expect(
        ev_n10k["verdict"] == PASS_VERDICT and ev_n10k["nk_uncertainty_regime"] == "ONE_SIDED_STUDENT_T_DF_9999",
        "obs_stage0_independent_lot_replicates_n=10000 passes at upper frozen bound",
    )

    nk_n10001_hold = json.loads(json.dumps(good_os))
    nk_n10001_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_stage0_independent_lot_replicates_n"] = 10001
    ev_n10k1 = evaluate_preclinical_and_effector_record(nk_n10001_hold)
    _expect(
        ev_n10k1["verdict"] == HOLD_VERDICT
        and any("HOLD_NK_STAGE0_REPLICATES_OUT_OF_RANGE_6_TO_10000" in r for r in ev_n10k1["reasons"]),
        "obs_stage0_independent_lot_replicates_n=10001 HOLDS (above 10000 cap)",
    )

    nk_nhuge_hold = json.loads(json.dumps(good_os))
    nk_nhuge_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_stage0_independent_lot_replicates_n"] = 10**100
    ev_nhuge = evaluate_preclinical_and_effector_record(nk_nhuge_hold)
    _expect(
        ev_nhuge["verdict"] == HOLD_VERDICT
        and any("HOLD_NK_STAGE0_REPLICATES_OUT_OF_RANGE_6_TO_10000" in r for r in ev_nhuge["reasons"]),
        "obs_stage0_independent_lot_replicates_n=10**100 returns structured HOLD without exception",
    )

    # Blind-review hardening: float n > 10000, explicit null n, UNAVAILABLE sentinel, top-level contradictory NK,
    # contradictory GATE-51 macrophage 10% values, GATE-52 cloak-free deferral block, HLA-E & O-miR & optional Open assay IDs
    nk_float_hold = json.loads(json.dumps(good_os))
    nk_float_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_stage0_independent_lot_replicates_n"] = 10000.0 + 5e-10
    _expect(
        any("HOLD_NK_STAGE0_REPLICATES_OUT_OF_RANGE_6_TO_10000" in r for r in evaluate_preclinical_and_effector_record(nk_float_hold)["reasons"]),
        "Float replicate count 10000 + 5e-10 strictly rejected",
    )
    nk_null_hold = json.loads(json.dumps(good_os))
    nk_null_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_stage0_independent_lot_replicates_n"] = None
    _expect(
        "HOLD_NK_STAGE0_REPLICATES_EXPLICIT_NULL_NOT_OMITTED" in evaluate_preclinical_and_effector_record(nk_null_hold)["reasons"],
        "Explicit null replicate count strictly rejected instead of treated as omitted",
    )
    nk_unavail_hold = json.loads(json.dumps(good_os))
    nk_unavail_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {"status": "UNAVAILABLE"}
    _expect(
        "HOLD_NK_UNAVAILABLE_SENTINEL_UNRESOLVED_FOR_SHADOW" in evaluate_preclinical_and_effector_record(nk_unavail_hold)["reasons"],
        "UNAVAILABLE NK sentinel explicitly held in shadow",
    )
    nk_top_contra = json.loads(json.dumps(os_def))
    nk_top_contra["obs_il12_il18_sirpa_low_nk_lysis_pct"] = 14.0
    _expect(
        any("HOLD:CONTRADICTORY_DEFERRED_NK_CONTAINS_MEASURED_FIELDS" in r for r in evaluate_preclinical_and_effector_record(nk_top_contra)["reasons"]),
        "Contradictory top-level measured NK value beside deferred mirror HOLDS",
    )
    mac_contra = json.loads(json.dumps(good_a))
    mac_contra["host_effector_priming"]["obs_ordinary_phagocytosis_pct"] = 10.0
    mac_contra["host_effector_priming"]["obs_c3b_phagocytosis_pct"] = 10.0
    ev_mc = evaluate_preclinical_and_effector_record(mac_contra)
    _expect(
        ev_mc["verdict"] == HOLD_VERDICT
        and any("CONTRADICTORY_GATE51_MACROPHAGE_POINT_GT_5PCT:obs_ordinary_phagocytosis_pct" in r for r in ev_mc["reasons"])
        and any("CONTRADICTORY_GATE51_MACROPHAGE_POINT_GT_5PCT:obs_c3b_phagocytosis_pct" in r for r in ev_mc["reasons"]),
        "Contradictory 10% ordinary/C3b phagocytosis values HOLD even with GATE-51 booleans True",
    )
    onull_def = _make_valid_open_record("Open-N")
    onull_def["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {"status": NK_SHADOW_DEFERRED_STATUS}
    ev_onull_def = evaluate_preclinical_and_effector_record(onull_def)
    _expect(
        ev_onull_def["verdict"] == HOLD_VERDICT
        and "HOLD:GATE52_CLOAK_FREE_ARM_CANNOT_DEFER_NK_UNDER_IIP0081" in ev_onull_def["reasons"],
        "Cloak-free GATE-52 Open-N arm cannot pass with typed NK deferral",
    )
    _expect(
        evaluate_preclinical_and_effector_record(_make_valid_open_record("Open-N"))["verdict"] == PASS_VERDICT
        and evaluate_preclinical_and_effector_record(_make_valid_open_record("Arm-Z-Open-EP"))["verdict"] == PASS_VERDICT,
        "Measured GATE-52 Open-N and Arm-Z-Open-EP with same-lot macrophage evidence pass cleanly",
    )
    os_mac_echo = json.loads(json.dumps(good_os))
    os_mac_echo["host_effector_priming"]["optional_open_arm_macrophage_observation"] = {
        "evaluated": True,
        "assay_evidence_id": "OPEN-MAC-OBS-01",
    }
    _expect(
        evaluate_preclinical_and_effector_record(os_mac_echo)["declared_evidence_references"].get("open_arm_macrophage_assay_evidence_id") == "OPEN-MAC-OBS-01",
        "Optional Open-arm macrophage branch echoes supplied assay_evidence_id",
    )
    hlae_bad_lot = json.loads(json.dumps(good_a))
    hlae_bad_lot["hlae_tail_comparator"]["same_lot_id"] = "LOT-WRONG-999"
    _expect(
        any("HLAE_COMPARATOR_LOT_MISMATCH" in r for r in evaluate_preclinical_and_effector_record(hlae_bad_lot)["reasons"]),
        "HLA-E comparator lot mismatch HOLDS",
    )
    omir_no_id = _make_valid_open_record("O-miR-Open")
    del omir_no_id["host_effector_priming"]["cd8_ilt2_assay_evidence_id"]
    _expect(
        "MISSING_OMIR_CD8_ILT2_ASSAY_EVIDENCE_ID" in evaluate_preclinical_and_effector_record(omir_no_id)["reasons"],
        "O-miR-Open tested=True without assay ID HOLDS",
    )

    nk_se_min_pass = json.loads(json.dumps(good_os))
    nk_se_min_pass["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = _make_valid_nk_mirror(6.0, 0.001)
    _expect(
        evaluate_preclinical_and_effector_record(nk_se_min_pass)["verdict"] == PASS_VERDICT,
        "NK lysis SE=0.001 passes at frozen minimum_se lower bound",
    )

    nk_se_low_hold = json.loads(json.dumps(good_os))
    nk_se_low_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = _make_valid_nk_mirror(6.0, 0.0009)
    ev_se_low = evaluate_preclinical_and_effector_record(nk_se_low_hold)
    _expect(
        ev_se_low["verdict"] == HOLD_VERDICT
        and any("HOLD_NK_SE_OUT_OF_FROZEN_RANGE_0P001_TO_3P0" in r for r in ev_se_low["reasons"]),
        "NK lysis SE=0.0009 HOLDS (below frozen minimum_se 0.001)",
    )

    nk_se_zero_hold = json.loads(json.dumps(good_os))
    nk_se_zero_hold["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = _make_valid_nk_mirror(6.0, 0.0)
    ev_se_zero = evaluate_preclinical_and_effector_record(nk_se_zero_hold)
    _expect(
        ev_se_zero["verdict"] == HOLD_VERDICT
        and any("HOLD_NK_SE_OUT_OF_FROZEN_RANGE_0P001_TO_3P0" in r for r in ev_se_zero["reasons"]),
        "NK lysis SE=0.0 HOLDS (below frozen minimum_se 0.001)",
    )

    # Malformed optional supplemental observations emit supplemental_validation_warnings WITHOUT causing HOLD!
    os_bad_supp = json.loads(json.dumps(good_os))
    os_bad_supp["host_effector_priming"]["optional_open_arm_macrophage_observation"] = "malformed_not_a_dict"
    os_bad_supp["host_effector_priming"]["optional_supplemental_il12_15_18_nk_observation"] = {"evaluated": True, "paired_with_resting": "yes"}
    ev_bs = evaluate_preclinical_and_effector_record(os_bad_supp)
    _expect(
        ev_bs["verdict"] == PASS_VERDICT
        and len(ev_bs["reasons"]) == 0
        and len(ev_bs["supplemental_validation_warnings"]) == 3,
        "Malformed supplemental observations populate supplemental_validation_warnings while preserving PASS verdict",
    )

    # Reference arm missing GATE-51 phagocytosis preservation holds
    bad_g51 = json.loads(json.dumps(good_a))
    bad_g51["host_effector_priming"]["gate51_macrophage_phagocytosis_criteria_preserved"] = False
    _expect("GATE51_ORDINARY_AND_C3B_PHAGOCYTOSIS_CRITERIA_NOT_PRESERVED" in evaluate_preclinical_and_effector_record(bad_g51)["reasons"], "GATE-51 ordinary/C3b preservation enforced on Reference arm")

    # Quantitative NK shadow mirror checks: missing provenance, SE > 3.0%, recomputed upper95 > 10%, symmetric supplied upper95 agreement, huge int 10**400
    no_prov = json.loads(json.dumps(good_os))
    no_prov["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["cd94_blocked_sirpa_low_provenance"] = False
    _expect("FALSE_CD94_BLOCKED_SIRPA_LOW_PROVENANCE" in evaluate_preclinical_and_effector_record(no_prov)["reasons"], "CD94-blocked SIRPalpha-low provenance required")

    high_se = json.loads(json.dumps(good_os))
    high_se["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_il12_il18_sirpa_low_nk_lysis_pct"] = 4.0
    high_se["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_il12_il18_sirpa_low_nk_lysis_se"] = 3.5
    _expect(any("HOLD_NK_SE_OUT_OF_FROZEN_RANGE_0P001_TO_3P0" in r for r in evaluate_preclinical_and_effector_record(high_se)["reasons"]), "NK lysis SE > 3.0% cap enforced (wetlab_contract parity)")

    bad_nk_u95 = json.loads(json.dumps(good_os))
    bad_nk_u95["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_il12_il18_sirpa_low_nk_lysis_pct"] = 8.0
    bad_nk_u95["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_il12_il18_sirpa_low_nk_lysis_se"] = 1.5
    _expect(any("BASELINE_IL12_IL18_SIRPA_LOW_NK_RECOMPUTED_UPPER95_GT_10PCT" in r for r in evaluate_preclinical_and_effector_record(bad_nk_u95)["reasons"]), "Recomputed NK upper95 > 10% holds")

    under_u95 = json.loads(json.dumps(good_os))
    under_u95["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_il12_il18_sirpa_low_nk_lysis_upper95_pct"] = 6.0
    _expect(any("HOLD_NK_SUPPLIED_UPPER95_MISMATCH" in r for r in evaluate_preclinical_and_effector_record(under_u95)["reasons"]), "Supplied upper95 understating recomputed holds with HOLD_NK_SUPPLIED_UPPER95_MISMATCH")

    over_u95 = json.loads(json.dumps(good_os))
    over_u95["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        **_make_valid_nk_mirror(9.0 - WETLAB_CONTRACT_CRIT_95_MULT * 1.0, 1.0),
        "obs_il12_il18_sirpa_low_nk_lysis_upper95": 9.5,
    }
    ev_over = evaluate_preclinical_and_effector_record(over_u95)
    _expect(
        ev_over["verdict"] == HOLD_VERDICT
        and any("HOLD_NK_SUPPLIED_UPPER95_MISMATCH" in r for r in ev_over["reasons"]),
        "Conservatively overstated supplied upper95 (9.5 vs recomputed 9.0, inside 10.0% cap) holds with HOLD_NK_SUPPLIED_UPPER95_MISMATCH",
    )

    exact_u95 = json.loads(json.dumps(good_os))
    exact_u95["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        **_make_valid_nk_mirror(9.0 - WETLAB_CONTRACT_CRIT_95_MULT * 1.0, 1.0),
        "obs_il12_il18_sirpa_low_nk_lysis_upper95": 9.0,
    }
    _expect(
        evaluate_preclinical_and_effector_record(exact_u95)["verdict"] == PASS_VERDICT,
        "Supplied upper95 matching recomputed within 1e-6 passes",
    )

    huge_nk = json.loads(json.dumps(good_os))
    huge_nk["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_il12_il18_sirpa_low_nk_lysis_pct"] = 10**400
    _expect("MISSING_OR_INVALID_OBS_IL12_IL18_SIRPA_LOW_NK_LYSIS_PCT" in evaluate_preclinical_and_effector_record(huge_nk)["reasons"], "Huge int 10**400 returns structured HOLD without OverflowError")

    # HLA-E product (Design A) rejects omitted / evaluated=False / hypoxic=False / nkg2c=False comparator
    no_hlae_comp = {k: v for k, v in good_a.items() if k != "hlae_tail_comparator"}
    _expect("MISSING_HLAE_TAIL_COMPARATOR_ON_HLAE_PRODUCT" in evaluate_preclinical_and_effector_record(no_hlae_comp)["reasons"], "Omitted HLA-E comparator on Design A holds")
    unev_hlae = json.loads(json.dumps(good_a))
    unev_hlae["hlae_tail_comparator"]["evaluated"] = False
    _expect("HLAE_TAIL_COMPARATOR_NOT_EVALUATED_ON_HLAE_PRODUCT" in evaluate_preclinical_and_effector_record(unev_hlae)["reasons"], "evaluated=False HLA-E comparator on Design A holds")
    bad_hyp = json.loads(json.dumps(good_a))
    bad_hyp["hlae_tail_comparator"]["hypoxic_72h_1pct_o2_quantibrite_measured"] = False
    _expect("MISSING_HLAE_TAIL_72H_HYPOXIC_QUANTIBRITE" in evaluate_preclinical_and_effector_record(bad_hyp)["reasons"], "Missing 72h hypoxic QuantiBRITE holds")
    bad_nkg2c = json.loads(json.dumps(good_a))
    bad_nkg2c["hlae_tail_comparator"]["nkg2c_adaptive_nk_counter_screen_passed"] = False
    _expect("GY009_BLOCK_HLAE_TAIL_WITHOUT_NKG2C_COUNTER_SCREEN" in evaluate_preclinical_and_effector_record(bad_nkg2c)["reasons"], "Missing NKG2C counter-screen holds")

    # Surrogates & O-miR-Open proposed T-cell check & Open-M ISLET1_OPEN_OHAPLO_V1
    _expect(any("SPECIES_TRAP_NON_HUMAN_SWITCH_SURROGATE" in r for r in evaluate_preclinical_and_effector_record(dict(good_a, switch_transgene_species="mouse_casp9_surrogate"))["reasons"]), "Mouse Casp9 surrogate blocked")
    _expect("SPECIES_TRAP_UNASSESSED_RODENT_OR_CANINE_MHC_E_EXTRAPOLATION" in evaluate_preclinical_and_effector_record(dict(good_a, extrapolates_rodent_or_canine_mhc_e_to_human_hla_e=True))["reasons"], "H2-Qa1/DLA-E extrapolation blocked")
    _expect("SPECIES_TRAP_ADULT_MOUSE_MAFB_SILENCING" in evaluate_preclinical_and_effector_record(dict(good_a, extrapolates_adult_mouse_mafb_to_human=True))["reasons"], "Mouse adult Mafb extrapolation blocked")

    bad_omir = _make_valid_open_record("O-miR-Open")
    del bad_omir["host_effector_priming"]["cd8_ilt2_ifng_tnfa_primed_tested"]
    _expect("MISSING_OMIR_PROPOSED_PRIMED_CD8_ILT2_CO_CULTURE" in evaluate_preclinical_and_effector_record(bad_omir)["reasons"], "O-miR-Open requires proposed primed CD8+ ILT2+ hypothesis check")
    good_omir = _make_valid_open_record("O-miR-Open")
    _expect(evaluate_preclinical_and_effector_record(good_omir)["verdict"] == PASS_VERDICT, "Complete O-miR-Open passes cleanly without GATE-51")
    good_om = _make_valid_open_record("Open-M", "ISLET1_OPEN_OHAPLO_V1")
    _expect(evaluate_preclinical_and_effector_record(good_om)["verdict"] == PASS_VERDICT, "Open-M ISLET1_OPEN_OHAPLO_V1 passes cleanly")

    # 49-58. Full offline snapshot, 38 alignments / 124 comparisons, affine sensitivity + ties, CASP9 S195 & BIM S104, HLA-E landmarks
    rec = prebuilt_receipt if prebuilt_receipt is not None else build_receipt(repo_root, snapshot_path)
    ca = rec["cross_species_audit"]
    _expect(rec["frozen_pins"]["all_frozen_pins_verified"] is True, "Frozen SHA-256 pins verified")
    _expect(rec["uniprot_snapshot"]["total_accessions_verified"] == 58 and rec["uniprot_snapshot"]["taxids_verified"] is True, "58 UniProt accessions + taxids verified offline")
    _expect(ca["alignment_method"]["unique_human_vs_nonhuman_alignments"] == 38 and ca["alignment_method"]["aligned_site_species_comparisons"] == 124, "38 unique alignments / 124 site-species calls verified")
    _expect(ca["aligned_sites_audited"] == 62 and ca["curated_human_hlae_tail_landmarks_count"] == 2 and ca["total_entries_audited"] == 64, "Exact 62 aligned + 2 human HLA-E landmarks = 64 entries")
    _expect(ca["alignment_derived_traps_detected"] == 13 and ca["alignment_traps_published_kinase_sites"] == 7 and ca["alignment_traps_exploratory_sequence_motifs"] == 6, "Exact 13 alignment traps (7 published kinase + 6 exploratory)")
    _expect(
        ca["conserved_published_canonical_direct_sites_sec3a"] == 17
        and ca["conserved_published_ambiguous_localization_sites_sec3a_ambiguous"] == 1
        and ca["conserved_cross_isoform_mapped_candidates_sec3a_isoform"] == 3
        and ca["conserved_cross_species_paralog_or_multi_site_mapped_candidates_sec3a_species_paralog_multi"] == 8
        and ca["conserved_exploratory_sequence_motifs_sec3b"] == 20
        and ca["conserved_sec3a_isoform_ids"] == ["CASP8:S347", "BCL2L11:S104", "PTPN2:S52"]
        and ca["conserved_sec3a_species_paralog_multi_ids"] == [
            "BCL2L11:S77", "MAFA:T53", "MAFA:T57", "MAFA:S61", "MAFA:S65", "MAFA:T134", "MAFB:S70", "PDX1:T11",
        ]
        and len(ca["conserved_non_direct_mapped_site_provenance"]) == 12
        and ca["bim_isoform_crosswalk"]["short_isoform"]["accession"] == "O43521-2"
        and ca["bim_isoform_crosswalk"]["splice_deletion_aa_len"] == 60
        and ca["casp8_isoform_crosswalk"]["mapped_isoform"]["accession"] == "Q14790-4"
        and ca["casp8_isoform_crosswalk"]["mapped_isoform"]["aa_len"] == 496
        and ca["casp8_isoform_crosswalk"]["coordinate_offset_isoform4_minus_canonical"] == 17
        and ca["casp8_isoform_crosswalk"]["sites"]["S347_vs_S364"]["canonical_9mer"] == "LKCPSLAGK"
        and ca["ptpn2_isoform_crosswalk"]["mapped_isoform"]["accession"] == "P17706-2"
        and ca["ptpn2_isoform_crosswalk"]["mapped_isoform"]["aa_len"] == 387
        and ca["ptpn2_isoform_crosswalk"]["mapped_isoform"]["sequence_sha256"] == HUMAN_PTPN2_TC45_ISOFORM_SHA256
        and ca["ptpn2_isoform_crosswalk"]["shared_n_terminal_sequence_aa_len"] == 381
        and ca["ptpn2_isoform_crosswalk"]["coordinate_offset_tc45_minus_tc48"] == 0
        and ca["ptpn2_isoform_crosswalk"]["sites"]["S52_vs_S52"]["canonical_9mer"] == "YRDVSPYDH"
        and ca["ptpn2_isoform_crosswalk"]["sites"]["S52_vs_S52"]["mapped_isoform_9mer"] == "YRDVSPYDH",
        "Exact 17 §3A direct canonical + 1 §3A-ambiguous (PDX1 S66) + 3 §3A-isoform (CASP8 S347, BCL2L11 S104, PTPN2 S52) + 8 §3A-species/paralog/multi-site (BCL2L11 S77, MAFA T53/T57/S61/S65/T134, MAFB S70, PDX1 T11) + 20 §3B = 49 conserved aligned sites & O43521-2 / Q14790-4 / P17706-2 crosswalks verified",
    )
    _expect(
        ca["affine_sensitivity_audit"]["all_broad_classifications_invariant"] is True
        and ca["affine_sensitivity_audit"]["status_classification_mismatches_on_selected_traces"] == 0
        and len(ca["affine_sensitivity_audit"]["affine_optimal_tie_ambiguities"]) == 2,
        "Selected affine traces 124/124 invariant with persistent Mouse CASP8 S387 tie reported under both settings",
    )
    _expect(len(ca["linear_optimal_tie_ambiguities"]) == 2, "Per-site linear optimal-tie ambiguity flags reported for CASP8 S387 & CD274 S283 mouse")
    _expect(
        ca["hlae_tail_coordinate_reconciliation"]["refseq_transcript_accession"] == "NM_005516.6"
        and all(lm["mouse_status"] == "UNASSESSED_NO_PINNED_ORTHOLOG" and lm["dog_status"] == "UNASSESSED_NO_PINNED_ORTHOLOG" for lm in ca["curated_human_hlae_tail_landmarks"]),
        "NM_005516.6 exon coordinates pinned and HLA-E landmarks labeled UNASSESSED_NO_PINNED_ORTHOLOG",
    )

    return {"self_tests_passed": passed, "status": "PASS"}


def _ranker_successor(archive: bytes) -> bytes:
    """Derive the only admissible current receipt from fixed historical evidence."""
    if _sha256_bytes(archive) != ARCHIVED_RECEIPT_SHA256:
        raise ValueError("Historical receipt byte mismatch")
    receipt = json.loads(archive)
    row = receipt["frozen_pins"]["pins"]["scripts/rank_islet1_stacks.py"]
    for field in ("expected_sha256", "actual_sha256"):
        if row[field] != ARCHIVED_RANKER_SHA256:
            raise ValueError("Unexpected archived ranker")
        row[field] = CURRENT_RANKER_SHA256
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

    ap = argparse.ArgumentParser(allow_abbrev=False, description="IIP-0083 / DEC-165 offline cross-species phosphosite & priming verifier")
    ap.add_argument("--repo-root", action=SinglePath, default=None, help="Path to OpenIslet repository")
    ap.add_argument("--snapshot", action=SinglePath, default=None, help="Path to pinned UniProt ortholog JSON snapshot")
    action = ap.add_mutually_exclusive_group()
    action.add_argument("--write-receipt", action=SinglePath, default=None, help="Write canonical JSON receipt to path")
    action.add_argument("--check", action=SinglePath, default=None, help="Check the installed archive, or a current successor at another path, without writing")
    action.add_argument("--evaluate-preclinical-record", action=SinglePath, default=None, help="Evaluate a shadow Stage-3/priming JSON record")
    action.add_argument("--self-test", action="store_true", help="Run all internal self-tests")
    args = ap.parse_args(argv)

    repo_root = _resolve_repo_root(args.repo_root)
    snapshot_path = _resolve_snapshot_path(args.snapshot, repo_root)

    if args.evaluate_preclinical_record is not None:
        rec = _load_json_strict(Path(args.evaluate_preclinical_record))
        out = evaluate_preclinical_and_effector_record(rec, verify_pins_repo_root=repo_root)
        print(json.dumps(out, indent=2, sort_keys=True))
        return 0 if out["verdict"] == PASS_VERDICT else 2

    if args.self_test:
        st = run_internal_self_tests(repo_root, snapshot_path)
        print(json.dumps(st, indent=2, sort_keys=True))
        return 0

    archive_path = repo_root / "data" / "extracted" / "iip0083_cross_species_translation_traps_and_effector_priming_v0.9.1.json"
    if args.check is not None:
        # The installed name in its resolved parent selects the archive. Other names select successors.
        supplied = Path(args.check).expanduser()
        is_archive = supplied.name == archive_path.name and supplied.parent.resolve() == archive_path.parent.resolve()
        archive_bytes = _read_bytes_lf(archive_path)
        expected = _ranker_successor(archive_bytes)
        checked_bytes = _read_bytes_lf(supplied)
        require(checked_bytes == (archive_bytes if is_archive else expected), "Checked receipt byte mismatch")
        checked = json.loads(checked_bytes, object_pairs_hook=_strict_pairs_hook, parse_constant=_reject_nonfinite_constant)
        pinned = json.loads(expected) if is_archive else checked

    receipt = build_receipt(repo_root, snapshot_path)
    if args.write_receipt is not None:
        out_path = Path(args.write_receipt).expanduser().resolve()
        require(out_path != archive_path.resolve() and
                (not out_path.exists() or _sha256_file(out_path) != ARCHIVED_RECEIPT_SHA256),
                "Historical receipt is immutable")
        expected = _ranker_successor(archive_path.read_bytes())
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
        st = run_internal_self_tests(repo_root, snapshot_path, prebuilt_receipt=receipt)
        print(json.dumps({
            "status": "PASS",
            "checked_role": "archive" if is_archive else "successor",
            "checked_file_sha256": _sha256_bytes(checked_bytes),
            "receipt_sha256": checked["receipt_sha256"],
            "successor_receipt_sha256": receipt["receipt_sha256"],
            "self_tests_passed": st["self_tests_passed"],
        }, indent=2))
        return 0

    print(json.dumps(receipt, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
