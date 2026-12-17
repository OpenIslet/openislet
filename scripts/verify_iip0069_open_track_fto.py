#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
IIP-0069 / DEC-151 / GATE-46 (GATE-46-FTO) Stage-0 Pre-Lab Verifier (v2.0.0):
- Strict duplicate-key-rejecting lossless Decimal -> exact Fraction JSON parser
- Shared Phase-1 v1.5.0 receipt parity & Booking A / Design A invariance binder
- Exact 2^(4n) Track-2 portfolio probability & Strassen/Frechet engine
- Exact rational (Fraction) + 50-digit outward isqrt-ceiling linear brush & Krogh/Fick O2 pre-check
  (nominal assumption-dependent Stage-0 diagnostic; verified Student-t df in [1, 100_000], alpha in [1e-6, 0.25])
- Track-2 policy firewall (GATE-46-BLK-01..07, closed canonical Track-2 fallback allowlist),
  variant-specific construct-loci binding, & governed 22-allele HLA-C -> KIR C1/C2 screen
- Read-once lexical-root & relative-descendant symlink-free SHA-256 pinning of live
  owning GATE-39 / GATE-45 / GATE-32 files (zero local proxy re-implementation), exposed distinctly
  via `--verify-live-owners --openislet-root <path>` and `verify_pinned_live_owning_gate_pins()`
- Exact normalized Markdown table, per-row 15-docket patent/assignee binding, normative drug-exclusion
  contradiction guard, & 27-term documentary token/format parity checks

Pre-lab scope: strictly non-authorizing (passed, archive_verified, qualification_authorized,
qualified, cleared, promotion_authorized, and release_authorizing are permanently False).
Live GATE-39 (verify_iip0060) and live GATE-45/GATE-32 (verify_iip0068 / verify_iip0050) are
the sole binding evaluators for those prerequisites; per-family, per-jurisdiction patent FTO
clearance (FTO-01..15) requires executed written patent-counsel claim charts & license grants
under GATE-46-FTO-LEGAL; physical Stage-0 lot/cohort qualification is a post-data deliverable.

Zero AST assert statements; zero bare except handlers; zero tempfile/disk writes during bare,
--check, or --verify-live-owners runs; pure Python stdlib; raw-byte LF-only --check supporting
--mode frozen and --mode installed; deterministic portable_payload_sha256 under:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_iip0069_open_track_fto.py --check
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_iip0069_open_track_fto.py --generate [--out <path>]
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_iip0069_open_track_fto.py --verify-live-owners --openislet-root <path>
"""

from __future__ import annotations

import argparse
import ast
import copy
import hashlib
import json
import math
import random
import re
from decimal import Decimal, InvalidOperation, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable, FrozenSet, Mapping, Sequence

VERIFIER_VERSION = "2.0.0"
SCHEMA_VERSION = "iip0069_open_track_fto_receipt_v2.0.0"

BASE_DIR = Path(__file__).resolve().parent

if __package__:
    from . import engineering_priors as resp1
else:
    import engineering_priors as resp1

# Pinned Shared Phase-1 Verified Receipt Reference (unchanged v1.5.0)
PINNED_PHASE1_SCHEMA = "openislet_phase1_megawave_w8_w9_receipt_v1.5.0"
PINNED_PHASE1_PORTABLE_SHA256 = "b50d6c6ff524ce9c271307979a0ffac3801aad0ba5938c9c3cfb562fe9b0e454"
PINNED_PHASE1_FILE_SHA256 = "00632b86f0f4b183f52a657668358cce3310889ff92084cf38a6a05806b6af3c"

# Pinned Live OpenIslet Owning-Gate Scripts & Side Contracts (sole binding GATE-39 / GATE-45 / GATE-32 owners)
PINNED_LIVE_OWNING_GATE_FILES: Mapping[str, str] = {
    "scripts/verify_iip0060_cuff_stratum_coverage_gate.py": "7f052f003812e24e6c2b0a59c15d79c3d5623b5a9a44554a0d247b3be2c5ce9c",
    "data/protocols/iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json": "6f70620ac31fa06445738f4bb503c920cef805c9c3db8547b2511b0899d1d920",
    "scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py": "a4a5073f003a8ebddb0f06c86607d300b62a9e493ec53119d1a895d23dda14f0",
    "data/protocols/iip0068_gate32_parta_stratified_and_gate36_bridge_side_contract_v0.9.0.json": "4078b1b035e967710fa06ce09746faebd601ad82a12b54eb497b347c3d7bbd7a",
    "scripts/verify_iip0050_islet_shield_coverage_and_debris_gate.py": "6a1666b0b6776b596c93ca7d3341efad19095b4e2ae0193bdec6ce22ef8791d8",
}

# Canonical OpenIslet Booking A / Track-1 / Core / Design-A Reference Parity Values
BOOKING_A_TRACK1_EXACT = {
    "wave7_6arm_modular_pct": 73.5239,
    "wave7_6arm_modular_exact_pct": 73.52394775071282,
    "wave7_6arm_locked_pct": 72.4180,
    "wave7_6arm_locked_exact_pct": 72.4179690072291,
    "wave7_6arm_ceiling_pct": 76.7345,
    "wave7_6arm_ceiling_exact_pct": 76.73453639845971,
    "wave7_192state_ev_pct": 64.4372,
    "wave7_192state_ev_exact_pct": 64.43720559711178,
    "core_3arm_modular_pct": 54.1163,
    "core_3arm_modular_exact_pct": 54.116275172928866,
    "core_3arm_locked_pct": 50.7782,
    "core_3arm_locked_exact_pct": 50.778198035232116,
    "gate28a_h1_allo_locked_pct": 88.0,
    "track1_delta_from_iip0069_pp": 0.0,
    "design_a_marginals": (0.88, 0.78, 0.57, 0.69),
    "design_a_standalone_pct": 26.9961,
    "design_a_leak_pp": 0.0,
}

DESIGN_A_ALIASES: FrozenSet[str] = frozenset({
    "A",
    "DESIGN_A",
    "ISLET1_A4_ARM1B",
    "ISLET1_DESIGN_A_V080_REF",
    "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
})

TRACK2_V1_ARCHIVAL_PRODUCTS: FrozenSet[str] = frozenset({
    "ISLET1_OPEN_DOPEN_V1",
    "ISLET1_OPEN_OHAPLO_V1",
    "ISLET1_OPEN_XOPEN_V1",
    "ISLET1_OPEN_ONULL_V1",
})

# R2-LATE-03: Track 2 v2 active products covering all 18 topology pairs in stage0_master_gate_topology_v0.9.1.json
# while keeping v1 archival vs v2 active construct IDs and target_arms strictly non-interchangeable.
TRACK2_V2_ACTIVE_PRODUCTS: FrozenSet[str] = frozenset({
    "D-Open-v2",
    "O-Null-v2",
    "X-Open-v2",
    "O-miR-Open",
    "Arm-Z-Open-EP",
})

ALLOWED_TRACK2_PRODUCTS: FrozenSet[str] = TRACK2_V1_ARCHIVAL_PRODUCTS | TRACK2_V2_ACTIVE_PRODUCTS

PRODUCT_EXPECTED_BANK_ORIGIN: Mapping[str, str] = {
    "ISLET1_OPEN_DOPEN_V1": "autologous_hiPSC",
    "ISLET1_OPEN_OHAPLO_V1": "allogeneic_hiPSC",
    "ISLET1_OPEN_XOPEN_V1": "allogeneic_hiPSC",
    "ISLET1_OPEN_ONULL_V1": "allogeneic_hiPSC",
    "D-Open-v2": "autologous_hiPSC",
    "O-Null-v2": "allogeneic_hiPSC",
    "X-Open-v2": "allogeneic_hiPSC",
    "O-miR-Open": "allogeneic_hiPSC",
    "Arm-Z-Open-EP": "allogeneic_EnSC",
}

PRODUCT_EXPECTED_TARGET_ARM: Mapping[str, str] = {
    "ISLET1_OPEN_DOPEN_V1": "D-OPEN",
    "ISLET1_OPEN_OHAPLO_V1": "O-HAPLO",
    "ISLET1_OPEN_XOPEN_V1": "X-OPEN",
    "ISLET1_OPEN_ONULL_V1": "O-NULL",
    "D-Open-v2": "Open-S",
    "O-Null-v2": "Open-N",
    "X-Open-v2": "Open-C",
    "O-miR-Open": "O-miR-Open",
    "Arm-Z-Open-EP": "Arm-Z-Open-EP",
}

PRODUCT_ALLOWED_TARGET_ARMS: Mapping[str, FrozenSet[str]] = {
    "ISLET1_OPEN_DOPEN_V1": frozenset({"D-OPEN"}),
    "ISLET1_OPEN_OHAPLO_V1": frozenset({"O-HAPLO", "Open-M"}),
    "ISLET1_OPEN_XOPEN_V1": frozenset({"X-OPEN"}),
    "ISLET1_OPEN_ONULL_V1": frozenset({"O-NULL"}),
    "D-Open-v2": frozenset({"Open-S", "D-Open-v2"}),
    "O-Null-v2": frozenset({"Open-N", "O-Null-v2"}),
    "X-Open-v2": frozenset({"Open-C", "X-Open-v2"}),
    "O-miR-Open": frozenset({"O-miR-Open"}),
    "Arm-Z-Open-EP": frozenset({"Arm-Z-Open-EP"}),
}

# A WS7 model key binds an existing frozen declaration, never a donor sequence.
# Hash the ordered token list separately from inherited identity metadata.
WS7_V2_IDENTITY = {
    "D-Open-v2": ("MHC1_INTACT_AUTOLOGOUS", "ded16fdf3381cb8e0336f444512efb749e23e87c52914e4f93547d8fcda57f2b"),
    "O-Null-v2": ("B2M_NULL_CIITA_NULL", "d9a06454dae31c2a9d662eb90c9b6823747b5b3910344b455e14eeddbaf3e8af"),
    "X-Open-v2": ("MHC1_INTACT_HLA_C_RETAINED", "101c88593413da9d6e683f84cffd2c530ac626ee0ccd3be8f0ca2daeedcbe849"),
    "O-miR-Open": ("MHC1_ATTENUATED_HLAG1", "b6dd6cd888e7ebf19721184655a352627aad0e953c651e47924c48c0353ed8a2"),
    "Arm-Z-Open-EP": ("MHC1_INTACT_ALLO_EP", "8e8c154dcee2b23d24673e83bbdcf3e4af5d4b07447f23de32608465d2fc164f"),
}
DEFERRED_V2_PRODUCTS = frozenset({"O-miR-Open", "Arm-Z-Open-EP"})
OPEN_WEIGHTS_V13 = "OPEN_WEIGHTS_RELEASE_V1_3"
FORBIDDEN_SHIELD = "SHIELD_V3_WAVE2"
CLASS0 = "CLASS_0_BIOLOGIC_FREE"


def _inherited_identity(product_id: str) -> dict[str, Any]:
    state, fingerprint = WS7_V2_IDENTITY[product_id]
    return {
        "model": "WS7_TRACK2_V2",
        "product_id": product_id,
        "immune_state": state,
        "declared_constructs_sha256": fingerprint,
        "inherited_edits": ["HLA_A_KO", "HLA_B_KO", "CIITA_KO"] if product_id == "X-Open-v2" else [],
        "loci": ["OSH-1", "OSH-2"],
        "companion_regimen": OPEN_WEIGHTS_V13,
    }


PRODUCT_ALLOWED_CONSTRUCT_IDS: Mapping[str, FrozenSet[str]] = {
    "ISLET1_OPEN_DOPEN_V1": frozenset({
        "DOPEN_ACTB_ICASP8_CXCL10_SERPINB9_V1",
        "DOPEN_TBP_ICASP9_CXCL10_SERPINB9_V1",
    }),
    "ISLET1_OPEN_OHAPLO_V1": frozenset({
        "OHAPLO_TBP_ICASP9_CXCL10_SERPINB9_V1",
    }),
    "ISLET1_OPEN_XOPEN_V1": frozenset({
        "XOPEN_ACTB_ICASP9_HLAA_HLAB_SEQKO_SP1C_CXCL10_SERPINB9_V1",
    }),
    "ISLET1_OPEN_ONULL_V1": frozenset({
        "ONULL_ACTB_ICASP9_B2M_CIITA_KO_CXCL10_SERPINB9_V1",
    }),
    **{pid: frozenset({f"WS7_V2:{pid}"}) for pid in WS7_V2_IDENTITY},
}

# Variant-specific 1:1 construct -> canonical edited loci binding (separates D-Open lead ACTB::iCasp8 vs TBP::iCasp9 comparator!)
CONSTRUCT_CANONICAL_EDITED_LOCI: Mapping[str, tuple[str, ...]] = {
    "DOPEN_ACTB_ICASP8_CXCL10_SERPINB9_V1": (
        "chr7:ACTB_3UTR_EMCV-IRES_iCasp8",
        "chr4:CXCL10_KI(SERPINB9)",
    ),
    "DOPEN_TBP_ICASP9_CXCL10_SERPINB9_V1": (
        "chr6:TBP_3UTR_EMCV-IRES_iCasp9",
        "chr4:CXCL10_KI(SERPINB9)",
    ),
    "OHAPLO_TBP_ICASP9_CXCL10_SERPINB9_V1": (
        "chr6:TBP_3UTR_EMCV-IRES_iCasp9",
        "chr4:CXCL10_KI(SERPINB9)",
    ),
    "XOPEN_ACTB_ICASP9_HLAA_HLAB_SEQKO_SP1C_CXCL10_SERPINB9_V1": (
        "chr7:ACTB_3UTR_EMCV-IRES_iCasp9",
        "chr6:HLA-A_HLA-B_SEQ_KO_SP1C",
        "chr4:CXCL10_KI(SERPINB9)",
    ),
    "ONULL_ACTB_ICASP9_B2M_CIITA_KO_CXCL10_SERPINB9_V1": (
        "chr7:ACTB_3UTR_EMCV-IRES_iCasp9",
        "chr15:B2M_KO",
        "chr16:CIITA_KO",
        "chr4:CXCL10_KI(SERPINB9)",
    ),
    **{f"WS7_V2:{pid}": ("OSH-1", "OSH-2") for pid in WS7_V2_IDENTITY},
}

PRODUCT_DEFAULT_CONSTRUCT_ID: Mapping[str, str] = {
    "ISLET1_OPEN_DOPEN_V1": "DOPEN_ACTB_ICASP8_CXCL10_SERPINB9_V1",
    "ISLET1_OPEN_OHAPLO_V1": "OHAPLO_TBP_ICASP9_CXCL10_SERPINB9_V1",
    "ISLET1_OPEN_XOPEN_V1": "XOPEN_ACTB_ICASP9_HLAA_HLAB_SEQKO_SP1C_CXCL10_SERPINB9_V1",
    "ISLET1_OPEN_ONULL_V1": "ONULL_ACTB_ICASP9_B2M_CIITA_KO_CXCL10_SERPINB9_V1",
    **{pid: f"WS7_V2:{pid}" for pid in WS7_V2_IDENTITY},
}

PRODUCT_EXPECTED_HLA_POLICY: Mapping[str, str] = {
    "ISLET1_OPEN_DOPEN_V1": "AUTOLOGOUS_SELF_HLA",
    "ISLET1_OPEN_OHAPLO_V1": "FOUR_LOCUS_HLA_HOMOZYGOUS_HAPLOBANK_KIR_COMPATIBLE",
    "ISLET1_OPEN_XOPEN_V1": "SP1C_HLA_C_RETAINED_HLA_AB_SEQ_KO",
    "ISLET1_OPEN_ONULL_V1": "UNIVERSAL_HLA_NULL_B2M_CIITA_KO",
    "D-Open-v2": "AUTOLOGOUS_SELF_HLA",
    "O-Null-v2": "UNIVERSAL_HLA_NULL_B2M_CIITA_KO",
    "X-Open-v2": "SP1C_HLA_C_RETAINED_HLA_AB_SEQ_KO",
    "O-miR-Open": "MHC1_ATTENUATED_HLAG1",
    "Arm-Z-Open-EP": "MHC1_INTACT_ALLO_EP",
}

ALLOWED_TRACK2_ROUTES: FrozenSet[str] = frozenset({"R3P-Open", "R4", "R2-Open", "R4-Open", "4A-OpenV3"})
ALLOWED_BANK_ORIGINS: FrozenSet[str] = frozenset({"allogeneic_hiPSC", "autologous_hiPSC", "allogeneic_EnSC"})
ALLOWED_GATE46_SOURCES: FrozenSet[str] = frozenset({
    "GATE-46-FTO",
    "GATE-46-DOPEN",
    "GATE-46-OHAPLO",
    "GATE-46-CUFF-OPEN",
    "GATE-46-CRISPR-OPEN",
})

PRODUCT_ROUTE_ALLOWED_GATE_SOURCES: Mapping[tuple[str, str], FrozenSet[str]] = {
    # Track 2 v1 archival pairs (strictly isolated from v2 identities)
    ("ISLET1_OPEN_DOPEN_V1", "R4"): frozenset({"GATE-46-FTO", "GATE-46-DOPEN", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("ISLET1_OPEN_DOPEN_V1", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-DOPEN", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("ISLET1_OPEN_OHAPLO_V1", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-OHAPLO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("ISLET1_OPEN_OHAPLO_V1", "R2-Open"): frozenset({"GATE-46-FTO", "GATE-46-OHAPLO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("ISLET1_OPEN_OHAPLO_V1", "R4"): frozenset({"GATE-46-FTO", "GATE-46-OHAPLO"}),
    ("ISLET1_OPEN_XOPEN_V1", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("ISLET1_OPEN_XOPEN_V1", "R4"): frozenset({"GATE-46-FTO"}),
    ("ISLET1_OPEN_ONULL_V1", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("ISLET1_OPEN_ONULL_V1", "R4"): frozenset({"GATE-46-FTO"}),
    # Track 2 v2 active topology pairs (all 16 non-OHAPLO pairs + 2 OHAPLO pairs above = 18/18 coverage!)
    ("D-Open-v2", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-DOPEN", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("D-Open-v2", "R2-Open"): frozenset({"GATE-46-FTO", "GATE-46-DOPEN", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("D-Open-v2", "R4-Open"): frozenset({"GATE-46-FTO", "GATE-46-DOPEN", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("D-Open-v2", "4A-OpenV3"): frozenset({"GATE-46-FTO", "GATE-46-DOPEN", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("O-Null-v2", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("O-Null-v2", "R2-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("O-Null-v2", "4A-OpenV3"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("X-Open-v2", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("X-Open-v2", "R2-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("X-Open-v2", "4A-OpenV3"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("O-miR-Open", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("O-miR-Open", "R2-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("O-miR-Open", "4A-OpenV3"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("Arm-Z-Open-EP", "R3P-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("Arm-Z-Open-EP", "R2-Open"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
    ("Arm-Z-Open-EP", "4A-OpenV3"): frozenset({"GATE-46-FTO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"}),
}

ALLOWED_TRACK2_CUFF_CONSTRUCTS: FrozenSet[str] = frozenset({"sCR1-FL", "FACTOR_H_C4BP_BACKUP"})
CUFF_CONSTRUCT_TO_CUFF_ID: Mapping[str, str] = {
    "sCR1-FL": "CUFF_V2_OPEN_ACELLULAR_SCR1FL_THBD_CD200",
    "FACTOR_H_C4BP_BACKUP": "CUFF_V2_OPEN_FACTOR_H_C4BP_BACKUP",
}

# Closed canonical Track-2-only drug-free contingency fallback allowlist (empty list [] is default).
# Any Track-1 GATE-41 stage (B-0a..B-4, GATE-41, OFFGRID_GUARD_029), retired GATE-40/pirfenidone,
# whitespace-padded string, qualified name, or unrecognized policy ID fails closed!
ALLOWED_TRACK2_CONTINGENCY_FALLBACKS: FrozenSet[str] = frozenset({
    "TRACK2_LINEAR_BRUSH_REOPTIMIZATION",
    "TRACK2_PORE_GEOMETRY_REOPTIMIZATION",
    "TRACK2_FACTOR_H_C4BP_CUFF_BACKUP",
})
_FORBIDDEN_TRACK1_BMS_FALLBACK_RE = re.compile(
    r"(?:GATE[\s_-]*41|\bB[\s_-]*[0-4][A-Z]?\b|OFFGRID[\s_-]*GUARD[\s_-]*029|DEUCRAVACITINIB|BMS[\s_-]*986165|SOTYKTU|TYK2)",
    re.IGNORECASE,
)
_FORBIDDEN_RETIRED_PIRFENIDONE_FALLBACK_RE = re.compile(
    r"(?:GATE[\s_-]*40|PIRFENIDONE)",
    re.IGNORECASE,
)

ALLOWED_XOPEN_SP1C_ALLELES: FrozenSet[str] = frozenset({
    "HLA-C*01:02",
    "HLA-C*03:04",
    "HLA-C*04:01",
    "HLA-C*06:02",
})
# Governed 22-allele HLA-C -> KIR ligand group (IPD-IMGT/HLA Asn80 = C1, Lys80 = C2; HLA-C*07:02 banned via BLK-06)
GOVERNED_HLAC_ALLELE_KIR_MAP: Mapping[str, str] = {
    "HLA-C*01:02": "C1",
    "HLA-C*02:02": "C2",
    "HLA-C*03:02": "C1",
    "HLA-C*03:03": "C1",
    "HLA-C*03:04": "C1",
    "HLA-C*04:01": "C2",
    "HLA-C*05:01": "C2",
    "HLA-C*06:02": "C2",
    "HLA-C*07:01": "C1",
    "HLA-C*07:04": "C1",
    "HLA-C*08:01": "C1",
    "HLA-C*08:02": "C1",
    "HLA-C*12:02": "C1",
    "HLA-C*12:03": "C1",
    "HLA-C*14:02": "C1",
    "HLA-C*14:03": "C1",
    "HLA-C*15:02": "C2",
    "HLA-C*15:05": "C2",
    "HLA-C*16:01": "C1",
    "HLA-C*16:02": "C2",
    "HLA-C*17:01": "C2",
    "HLA-C*18:01": "C2",
}

REQUIRED_15_FTO_DOCKET_IDS: tuple[str, ...] = tuple(f"FTO-{i:02d}" for i in range(1, 16))

ASCII_ID_RE = re.compile(r"\A[A-Za-z0-9][A-Za-z0-9._:-]{0,63}\Z")
HLA_ALLELE_RE = re.compile(r"\A[A-Za-z0-9][A-Za-z0-9_:*.-]{0,63}\Z")
ALLO_HLAC_RE = re.compile(r"\AHLA-C\*\d{2}:\d{2}\Z")

ALLOWED_OCR_DENOMINATORS: FrozenSet[str] = frozenset({"PURE_ENDOCRINE", "WHOLE_PREP"})
ALLOWED_PERMEABILITY_MODES: FrozenSet[str] = frozenset({
    "DIRECT_EFFECTIVE_PERMEABILITY",
    "DIFFUSIVITY_TIMES_PARTITION",
})
ALLOWED_UNCERTAINTY_METHODS: FrozenSet[str] = frozenset({
    "BONFERRONI_SIMULTANEOUS_97P5_EACH",
    "JOINT_BOOTSTRAP_95_CONSERVATIVE",
})

ALLOWED_POLICY_SCREEN_KEYS: FrozenSet[str] = frozenset({
    "gate_source",
    "product_id",
    "target_arm",
    "bank_origin",
    "route",
    "construct_id",
    "edited_loci",
    "cuff_scr1_construct",
    "cuff_id",
    "hla_c_allele",
    "hla_context",
    "design_a_exposed",
    "uses_bms_deucravacitinib",
    "uses_pirfenidone_coating",
    "small_molecule_drugs",
    "contingency_fallback_gates",
    "cuff_uses_hic_purification",
    "uses_huegfrt_or_igg1_adcc_switch",
    "uses_htmpk_f105y",
    "uses_tmtd_alginate_spheres",
    "ccl22_activated",
    "ccl22_counsel_clearance_verified",
    "uses_sec287c_for_product_exemption",
    "stacks_iip0064_on_coated_or_shield",
    "claims_ohaplo_global_equity_without_dopen_or_kir",
    "ohaplo_claimed_zero_is_h2",
    "companion_regimen",
    "inherited_identity",
    "dual_switch_qualified",
})

ALLOWED_POLYMER_SCREEN_KEYS: FrozenSet[str] = frozenset({
    "product_id",
    "lot_id",
    "route",
    "coating_lot_ids",
    "lot_site_ids",
    "spatial_sites_per_face_per_lot",
    "polymer_architecture",
    "crosslinker_feed_mol_pct",
    "nmr_crosslinker_below_llod",
    "nmr_llod_mol_pct",
    "atr_ftir_linear_brush_confirmed",
    "atr_ftir_vinyl_and_crosslink_absent",
    "cleaved_gel_fraction_u95_pct",
    "cleaved_linear_recovery_l95_pct",
    "sec_mals_pdi_u95",
    "sec_mals_linear_chain_confirmed",
    "equilibrium_hydration_pct",
    "day30_chain_retention_l95_pct",
    "day30_delamination_observed",
    "structural_fiber_zwitterionic_backbone",
    "exterior_surface_grafted_on_standard_eptfe",
    "xps_edx_interior_zwitterionic_at_pct",
    "uncertainty_method",
    "permeability_input_mode",
    "hydrated_thickness_u975_um",
    "measured_relative_permeability_l975_p_over_pw",
    "measured_relative_permeability_mean_p_over_pw",
    "measured_relative_diffusivity_l975_d_over_dw",
    "oxygen_partition_coeff_k_o2",
    "paired_bootstrap_h_weq_u95_um",
    "paired_thickness_permeability_replicates",
    "bare_pore_aperture_l95_um",
    "measured_lot_ocr_mult",
    "measured_ocr_denominator",
    "measured_lot_ocr_pmol_min_ieq",
    "oxygen_assay_conditions",
    "face_measurements",
    "measured_coated_worst_face_po2_mmhg",
})

# Canonical OpenIslet Fickian O2 Transport Constants (exact Decimal & exact Fraction representations)
PLANAR_FACE_DENSITY_DEC = Decimal("750")
Q_IEQ_DEC = resp1.RESP1_PURE_CAP  # Conservative transport reference, already 1.097× nominal.
Q_IEQ_1P097X_DEC = Q_IEQ_DEC
Q_IEQ_WHOLE_PREP_DEC = resp1.RESP1_WHOLE_CAP
D_O2_WATER_DEC = Decimal("2.75e-5")
ALPHA_O2_DEC = Decimal("1.27e-9")
FICK_SLOPE_NUM_DEC = PLANAR_FACE_DENSITY_DEC * Q_IEQ_DEC * Decimal("1e-16")
FICK_SLOPE_DEN_DEC = Decimal("60") * D_O2_WATER_DEC * ALPHA_O2_DEC

PLANAR_FACE_DENSITY_FRAC = Fraction(750, 1)
Q_IEQ_FRAC = Fraction(Q_IEQ_DEC)
Q_IEQ_WHOLE_PREP_FRAC = Fraction(Q_IEQ_WHOLE_PREP_DEC)
D_O2_WATER_FRAC = Fraction(275, 10 ** 7)
ALPHA_O2_FRAC = Fraction(127, 10 ** 11)
FICK_SLOPE_FRAC = (PLANAR_FACE_DENSITY_FRAC * Q_IEQ_FRAC * Fraction(1, 10 ** 16)) / (
    Fraction(60, 1) * D_O2_WATER_FRAC * ALPHA_O2_FRAC
)

OCR_REF_DEC_BY_DENOM: Mapping[str, Decimal] = {
    "PURE_ENDOCRINE": Q_IEQ_DEC,
    "WHOLE_PREP": Q_IEQ_WHOLE_PREP_DEC,
}
OCR_MAX_MULT_DEC_BY_DENOM: Mapping[str, Decimal] = {
    "PURE_ENDOCRINE": Decimal("1.000"),
    "WHOLE_PREP": Decimal("1.000"),
}
OCR_REF_FRAC_BY_DENOM: Mapping[str, Fraction] = {
    "PURE_ENDOCRINE": Q_IEQ_FRAC,
    "WHOLE_PREP": Q_IEQ_WHOLE_PREP_FRAC,
}
OCR_MAX_MULT_FRAC_BY_DENOM: Mapping[str, Fraction] = {
    "PURE_ENDOCRINE": Fraction(1, 1),
    "WHOLE_PREP": Fraction(1, 1),
}

BRUSH_MAX_THICKNESS_DEC = Decimal("3.50")
BRUSH_MAX_H_WEQ_DEC = Decimal("4.67")
GATE_A0B_MAX_H_WEQ_DEC = Decimal("5.00")
BRUSH_MAX_DP_O2_DEC = Decimal("0.65")
BARE_PORE_APERTURE_MIN_UM_DEC = Decimal("17.0")
BARE_PORE_APERTURE_MAX_UM_DEC = Decimal("100.0")
MAX_LOADING_IEQ_PER_CM2_PER_FACE_DEC = Decimal("5000.0")

BRUSH_MAX_THICKNESS_FRAC = Fraction(7, 2)
BRUSH_MAX_H_WEQ_FRAC = Fraction(467, 100)
GATE_A0B_MAX_H_WEQ_FRAC = Fraction(5, 1)
BRUSH_MAX_DP_O2_FRAC = Fraction(65, 100)
BARE_PORE_MIN_FRAC = Fraction(17, 1)
BARE_PORE_MAX_FRAC = Fraction(100, 1)
MAX_LOADING_FRAC = Fraction(5000, 1)

BRUSH_MIN_LOTS = 3
BRUSH_MIN_SITES_PER_FACE = 5

# Supported lossless rational input precision & verified Student-t domain
MAX_EXACT_INPUT_SIGNIFICANT_DIGITS = 120
MAX_EXACT_INPUT_ABS_EXPONENT = 100
STUDENT_T_DF_MIN = 1
STUDENT_T_DF_MAX = 100_000
STUDENT_T_ALPHA_MIN = 1e-6
STUDENT_T_ALPHA_MAX = 0.25

CITATION_PROVENANCE_REGISTRY: Mapping[str, Any] = {
    "frozen_shared_pubmed_positive_pmids": ["23666011", "30853558", "31748525", "34363254"],
    "frozen_shared_pubmed_excluded_pmids": ["32201714"],
    "live_openislet_additional_pmids": ["37264229", "35953586"],
    "external_bibliographic_pmids_pending_frozen_ingestion": [
        "17490628",
        "18337601",
        "18593896",
        "22045598",
        "22862941",
        "25926330",
        "26905198",
        "27641646",
        "27641649",
        "28867344",
        "29563915",
        "30833470",
        "33334893",
        "36395757",
        "40739342",
    ],
    "total_positive_references": 21,
    "total_frozen_shared_title_records": 4,
}


# ---------------------------------------------------------------------------
# 1. Core Fail-Closed Helpers, Strict Duplicate-Key Decimal JSON & Exact Student-t
# ---------------------------------------------------------------------------

def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED IIP-0069 ERROR: {msg}")


def is_strict_bool(v: Any) -> bool:
    return isinstance(v, bool)


def is_strict_int(v: Any) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _to_exact_decimal(val: Any) -> Decimal | None:
    """Lossless conversion of int/float/Decimal (rejecting bool/NaN/Inf/overflow) to exact Decimal."""
    if isinstance(val, bool) or val is None:
        return None
    if isinstance(val, Decimal):
        return val if (val.is_finite() and abs(val) <= Decimal("1e300")) else None
    if isinstance(val, int):
        return Decimal(val) if abs(val) <= 10 ** 300 else None
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        try:
            d = Decimal(str(val))
            return d if (d.is_finite() and abs(d) <= Decimal("1e300")) else None
        except InvalidOperation:
            return None
    return None


def _to_exact_fraction(val: Any) -> Fraction | None:
    """Lossless conversion of int/float/Decimal/Fraction to exact rational Fraction within supported precision.

    Supported measured-input precision: up to 120 significant decimal digits and |exponent| <= 100
    (zero ambient Decimal rounding; rejects bool, NaN, Inf, non-numeric types, and pathological scale).
    """
    if isinstance(val, bool) or val is None:
        return None
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val, 1) if abs(val) <= 10 ** MAX_EXACT_INPUT_ABS_EXPONENT else None
    if isinstance(val, Decimal):
        if not val.is_finite():
            return None
        if val == 0:
            return Fraction(0, 1)
        tup = val.as_tuple()
        if len(tup.digits) > MAX_EXACT_INPUT_SIGNIFICANT_DIGITS or abs(val.adjusted()) > MAX_EXACT_INPUT_ABS_EXPONENT:
            return None
        return Fraction(val)
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        try:
            d = Decimal(str(val))
        except InvalidOperation:
            return None
        return _to_exact_fraction(d)
    return None


def _isqrt_ceil_fraction(x: Fraction, scale_pow10: int = 50) -> Fraction:
    """Certified outward rational upper bound r >= sqrt(x) with 0 <= r - sqrt(x) < 10^(-scale_pow10)."""
    require(x >= 0, f"Cannot take sqrt of negative rational {x!r}")
    if x == 0:
        return Fraction(0, 1)
    scale = 10 ** scale_pow10
    num_scaled = x.numerator * (scale * scale)
    den = x.denominator
    target = (num_scaled + den - 1) // den
    k = math.isqrt(target)
    if k * k * den < num_scaled:
        k += 1
    return Fraction(k, scale)


def is_finite_num(v: Any) -> bool:
    return _to_exact_decimal(v) is not None


def is_sha256_hex(v: Any) -> bool:
    if not isinstance(v, str) or len(v) != 64:
        return False
    low = v.lower()
    return all(ch in "0123456789abcdef" for ch in low) and low != ("0" * 64)


def is_ascii_id(v: Any) -> bool:
    return isinstance(v, str) and bool(ASCII_ID_RE.fullmatch(v))


def _reject_duplicate_keys_hook(pairs: Sequence[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"DUPLICATE_JSON_KEY:{k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"NONFINITE_JSON_CONSTANT:{token!r}")


def strict_json_loads(raw: bytes | str, *, parse_float_decimal: bool = True) -> Any:
    """Parse UTF-8 JSON rejecting duplicate keys at every nesting depth and non-finite constants."""
    text = raw.decode("utf-8") if isinstance(raw, bytes) else raw
    if parse_float_decimal:
        return json.loads(
            text,
            object_pairs_hook=_reject_duplicate_keys_hook,
            parse_float=Decimal,
            parse_constant=_reject_nonfinite_constant,
        )
    return json.loads(
        text,
        object_pairs_hook=_reject_duplicate_keys_hook,
        parse_constant=_reject_nonfinite_constant,
    )


def _is_valid_finite_json(obj: Any, *, _depth: int = 0) -> bool:
    if _depth > 32:
        return False
    if obj is None or isinstance(obj, (bool, str)):
        return True
    if isinstance(obj, (int, float, Decimal)):
        return is_finite_num(obj)
    if isinstance(obj, list):
        return all(_is_valid_finite_json(item, _depth=_depth + 1) for item in obj)
    if isinstance(obj, dict):
        return all(
            isinstance(k, str) and _is_valid_finite_json(v, _depth=_depth + 1)
            for k, v in obj.items()
        )
    return False


def _find_unknown_keys(mapping: Mapping[str, Any], allowed: FrozenSet[str]) -> list[str]:
    return sorted(k for k in mapping.keys() if k not in allowed)


def _fail_result(verdict: str, **extra: Any) -> dict[str, Any]:
    out: dict[str, Any] = {
        "verdict": verdict,
        "passed": False,
        "structural_check_passed": False,
        "archive_verified": False,
        "qualification_authorized": False,
        "qualified": False,
        "cleared": False,
        "promotion_authorized": False,
        "release_authorizing": False,
        "test_mode_non_authorizing": True,
    }
    out.update(extra)
    return out


def _non_authorizing_precheck_pass(verdict: str, **extra: Any) -> dict[str, Any]:
    out: dict[str, Any] = {
        "verdict": verdict,
        "passed": False,
        "structural_check_passed": True,
        "archive_verified": False,
        "qualification_authorized": False,
        "qualified": False,
        "cleared": False,
        "promotion_authorized": False,
        "release_authorizing": False,
        "test_mode_non_authorizing": True,
    }
    out.update(extra)
    return out


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")


def check_all_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return
    if isinstance(obj, (int, float)):
        require(is_finite_num(obj), f"Non-finite number at {path}: {obj!r}")
        return
    if isinstance(obj, list):
        for idx, item in enumerate(obj):
            check_all_finite(item, f"{path}[{idx}]")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            require(isinstance(k, str), f"Non-string JSON key at {path}: {k!r}")
            check_all_finite(v, f"{path}.{k}")
        return
    raise RuntimeError(f"Unsupported JSON value type at {path}: {type(obj).__name__}")


def _betacf(a: float, b: float, x: float) -> float:
    """Modified Lentz continued fraction for regularized incomplete beta I_x(a, b)."""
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
    for m in range(1, 400):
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
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return h


def _reg_incomplete_beta(a: float, b: float, x: float, one_minus_x: float | None = None) -> float:
    """Pure-stdlib regularized incomplete beta I_x(a, b) in [0, 1] with cancellation-safe 1-x."""
    omx = (1.0 - x) if one_minus_x is None else one_minus_x
    if x <= 0.0:
        return 0.0
    if omx <= 0.0:
        return 1.0
    log_x = math.log1p(-omx) if x > 0.5 else math.log(x)
    log_1mx = math.log1p(-x) if omx > 0.5 else math.log(omx)
    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * log_x
        + b * log_1mx
    )
    bt = math.exp(log_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, omx) / b


def _student_t_quantile(df: int, alpha: float) -> float:
    """Verified-domain pure-stdlib upper-tail Student-t quantile for df in [1, 100_000] and alpha in [1e-6, 0.25].

    Raises ValueError outside the verified domain (df not in [1, 100_000] or alpha not in [1e-6, 0.25])
    and verifies an explicit bracket tail_prob(hi) <= alpha <= tail_prob(lo) before bisection; returns
    the conservative upper bracket endpoint `hi`.
    """
    if not is_strict_int(df) or not (STUDENT_T_DF_MIN <= df <= STUDENT_T_DF_MAX):
        raise ValueError(
            f"df={df!r} outside verified supported domain [{STUDENT_T_DF_MIN}, {STUDENT_T_DF_MAX}]"
        )
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)) or not math.isfinite(float(alpha)):
        raise ValueError(f"alpha must be finite real, got {alpha!r}")
    alpha_f = float(alpha)
    if not (STUDENT_T_ALPHA_MIN <= alpha_f <= STUDENT_T_ALPHA_MAX):
        raise ValueError(
            f"alpha={alpha_f!r} outside verified supported domain [{STUDENT_T_ALPHA_MIN}, {STUDENT_T_ALPHA_MAX}]"
        )
    df_f = float(df)

    def upper_tail_prob(t_val: float) -> float:
        t2 = t_val * t_val
        denom = df_f + t2
        x = df_f / denom
        omx = t2 / denom
        return 0.5 * _reg_incomplete_beta(0.5 * df_f, 0.5, x, omx)

    lo = 0.0
    hi = 1.0
    while upper_tail_prob(hi) > alpha_f:
        hi *= 2.0
        if hi > 1e12:
            raise RuntimeError(f"Failed to bracket Student-t quantile for df={df}, alpha={alpha_f}")
    if not (upper_tail_prob(hi) <= alpha_f <= upper_tail_prob(lo)):
        raise RuntimeError(f"Invalid Student-t bracket for df={df}, alpha={alpha_f}")

    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if upper_tail_prob(mid) > alpha_f:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-14 * max(1.0, hi):
            break
    return hi


def _student_t975_bounds_exact(values: Sequence[Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    """Return certified outward exact rational (mean, L975_floor, U975_ceil) preserving exact Fraction operands."""
    n = len(values)
    require(2 <= n <= STUDENT_T_DF_MAX + 1, f"Need 2 <= n <= {STUDENT_T_DF_MAX + 1} observations, got {n}")
    if all(v == values[0] for v in values):
        v0 = values[0]
        return v0, v0, v0
    mean_f = sum(values, Fraction(0, 1)) / n
    ssq_f = sum((v - mean_f) ** 2 for v in values)
    se_sq_f = ssq_f / (n * (n - 1))
    se_hi_f = _isqrt_ceil_fraction(se_sq_f, scale_pow10=50)
    # Certified strictly-outward upper bound on exact t_{0.975, n-1} across verified df in [1, 100_000]
    t_crit_hi_f = Fraction(Decimal(str(_student_t_quantile(n - 1, 0.025)))) + Fraction(1, 10 ** 10)
    margin_f = t_crit_hi_f * se_hi_f
    return mean_f, mean_f - margin_f, mean_f + margin_f


def _student_t975_bounds_decimal(values: Sequence[Decimal | Fraction]) -> tuple[Decimal, Decimal, Decimal]:
    """Compatibility wrapper returning outward 50-digit Decimal (mean, L975_floor, U975_ceil)."""
    fracs = [_to_exact_fraction(v) for v in values]
    require(all(f is not None for f in fracs), "Invalid numeric observation for Student-t bounds")
    mean_f, lo_f, hi_f = _student_t975_bounds_exact([f for f in fracs if f is not None])
    with localcontext() as ctx:
        ctx.prec = 50
        mean_d = Decimal(mean_f.numerator) / Decimal(mean_f.denominator)
        ctx.rounding = ROUND_FLOOR
        lo_d = Decimal(lo_f.numerator) / Decimal(lo_f.denominator)
        ctx.rounding = ROUND_CEILING
        hi_d = Decimal(hi_f.numerator) / Decimal(hi_f.denominator)
    return mean_d, lo_d, hi_d


def _deterministic_paired_bootstrap_h_weq_u95_exact(
    h_vals: Sequence[Fraction],
    p_vals: Sequence[Fraction],
    *,
    site_keys: Sequence[tuple[str, str, str]],
    n_resamples: int = 1000,
    seed: int = 2026046,
) -> Fraction:
    """Permutation-invariant exact rational (Fraction) paired bootstrap nominal 95% upper bound on mean(h_i / P_rel,i)."""
    n = len(h_vals)
    require(n >= 2 and len(p_vals) == n and len(site_keys) == n, "Invalid paired bootstrap inputs")
    ordered = sorted(zip(site_keys, h_vals, p_vals), key=lambda item: item[0])
    ratios = [h / p for _, h, p in ordered]
    rng = random.Random(seed)
    boot_means: list[Fraction] = []
    for _ in range(n_resamples):
        acc = Fraction(0, 1)
        for _ in range(n):
            acc += ratios[rng.randrange(n)]
        boot_means.append(acc / n)
    boot_means.sort()
    idx_95 = min(n_resamples - 1, int(math.ceil(0.95 * n_resamples)) - 1)
    return boot_means[idx_95]


def _deterministic_paired_bootstrap_h_weq_u95_decimal(
    h_vals: Sequence[Decimal | Fraction],
    p_vals: Sequence[Decimal | Fraction],
    *,
    site_keys: Sequence[tuple[str, str, str]],
    n_resamples: int = 1000,
    seed: int = 2026046,
) -> Decimal:
    """Compatibility wrapper returning outward 50-digit Decimal paired bootstrap nominal 95% upper bound."""
    h_f = [_to_exact_fraction(v) for v in h_vals]
    p_f = [_to_exact_fraction(v) for v in p_vals]
    require(all(x is not None for x in h_f) and all(x is not None for x in p_f), "Invalid bootstrap inputs")
    res_f = _deterministic_paired_bootstrap_h_weq_u95_exact(
        [x for x in h_f if x is not None],
        [x for x in p_f if x is not None],
        site_keys=site_keys,
        n_resamples=n_resamples,
        seed=seed,
    )
    with localcontext() as ctx:
        ctx.prec = 50
        ctx.rounding = ROUND_CEILING
        return Decimal(res_f.numerator) / Decimal(res_f.denominator)


# ---------------------------------------------------------------------------
# 2. Read-Once Lexical-Symlink-Free SHA-256 Pinning & Layout Resolution
# ---------------------------------------------------------------------------

def load_pinned_live_owning_file_bytes(
    openislet_root: Path | str,
    rel_path: str,
) -> tuple[Path, bytes]:
    """Read-once + lexical root & descendant symlink check + containment + exact SHA-256 verification.

    Enforced scope: rejects a symlinked lexical `openislet_root` entry and rejects any symlink
    along the relative path segments both under the lexical `openislet_root` and within the
    resolved `root_real` tree (does not claim OS-mount ancestor checks above `openislet_root`),
    verifies `child_real.is_relative_to(root_real)` after `resolve(strict=True)`, reads raw bytes
    once, and verifies exact SHA-256 against `PINNED_LIVE_OWNING_GATE_FILES`.
    """
    expected_sha = PINNED_LIVE_OWNING_GATE_FILES.get(rel_path)
    if expected_sha is None:
        raise RuntimeError(f"UNPINNED_OWNING_GATE_FILE: {rel_path!r}")
    root_p = Path(openislet_root)
    if root_p.is_symlink():
        raise RuntimeError(f"UNVERIFIED_OWNING_GATE_SYMLINK_ROOT: {root_p.name}")
    try:
        root_real = root_p.resolve(strict=True)
    except OSError as exc:
        raise RuntimeError(f"UNVERIFIED_OWNING_GATE_ROOT_MISSING: {exc}") from exc
    if not root_real.is_dir():
        raise RuntimeError("UNVERIFIED_OWNING_GATE_ROOT_NOT_DIR")

    cur_lex = root_p
    cur_real = root_real
    for part in rel_path.split("/"):
        if part in ("", ".", ".."):
            raise RuntimeError(f"UNVERIFIED_OWNING_GATE_RELPATH: {rel_path!r}")
        cur_lex = cur_lex / part
        cur_real = cur_real / part
        if cur_lex.is_symlink() or cur_real.is_symlink():
            raise RuntimeError(f"UNVERIFIED_OWNING_GATE_SYMLINK_COMPONENT: {rel_path}")
    try:
        child_real = cur_real.resolve(strict=True)
    except OSError as exc:
        raise RuntimeError(f"UNVERIFIED_OWNING_GATE_FILE_MISSING: {rel_path}") from exc
    if not child_real.is_relative_to(root_real) or not child_real.is_file():
        raise RuntimeError(f"UNVERIFIED_OWNING_GATE_CONTAINMENT_BREACH: {rel_path}")

    raw_bytes = child_real.read_bytes()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    if actual_sha != expected_sha:
        raise RuntimeError(
            f"UNVERIFIED_OWNING_GATE_SHA256: {rel_path} got={actual_sha} expected={expected_sha}"
        )
    return child_real, raw_bytes


def verify_pinned_live_owning_gate_pins(openislet_root: Path | str) -> dict[str, Any]:
    """Verify read-once lexical-symlink-free SHA-256 integrity of all 5 live GATE-39/GATE-45/GATE-32 files."""
    verified_files: dict[str, str] = {}
    for rel_path, expected_sha in PINNED_LIVE_OWNING_GATE_FILES.items():
        try:
            _, raw_bytes = load_pinned_live_owning_file_bytes(openislet_root, rel_path)
            if rel_path.endswith(".json"):
                strict_json_loads(raw_bytes, parse_float_decimal=True)
        except (RuntimeError, ValueError, UnicodeDecodeError, json.JSONDecodeError) as exc:
            return _fail_result("FAIL_GATE46_UNVERIFIED_OWNING_GATE_SHA256", failed_file=rel_path, detail=str(exc))
        verified_files[rel_path] = expected_sha
    return _non_authorizing_precheck_pass(
        "PINNED_LIVE_OWNING_GATES_VERIFIED_NON_AUTHORIZING",
        verified_pinned_files=verified_files,
        gate39_track2_registration_deferred=True,
        gate39_current_track2_product_verdict="HOLD_UNDECLARED_PRODUCT_ID",
        sole_binding_owners_note=(
            "Live GATE-39 (verify_iip0060) and live GATE-45/GATE-32 (verify_iip0068 / verify_iip0050) "
            "are the sole binding evaluators for those prerequisites; zero local proxy is implemented. "
            "This pre-lab check verifies pinned owner file SHA-256 identity only; registering proposed "
            "Track-2 product IDs and Cuff v2.0 Open arms in live GATE-39 (which currently returns "
            "HOLD_UNDECLARED_PRODUCT_ID) is an explicit deferred pre-lab prerequisite."
        ),
    )


def read_utf8_lf_only(path: Path) -> str:
    """Read raw bytes and reject any CR/CRLF bytes before strict UTF-8 decode."""
    raw = path.read_bytes()
    require(b"\r" not in raw, f"File contains forbidden CR/CRLF bytes; canonical LF-only UTF-8 required: {path.name}")
    return raw.decode("utf-8")


def verify_receipt_raw_bytes(existing_bytes: bytes, expected_bytes: bytes) -> None:
    """Fail-closed raw-byte UTF-8 LF-only comparison (explicitly rejects CRLF/CR)."""
    require(b"\r" not in existing_bytes, "Receipt contains forbidden CR/CRLF bytes; canonical LF-only UTF-8 required!")
    require(existing_bytes == expected_bytes, "Raw receipt bytes mismatch recomputed deterministic UTF-8 payload!")


def resolve_layout_paths(
    mode: str,
    repo_root: Path | None = None,
    phase1_receipt: Path | None = None,
) -> dict[str, Path]:
    require(mode in ("frozen", "installed"), f"Unsupported mode={mode!r}")
    if mode == "frozen":
        if phase1_receipt is not None:
            p1_path = phase1_receipt.resolve()
        else:
            candidates = [
                BASE_DIR.parent / "shared" / "phase1_megawave_receipt.json",
                BASE_DIR.parent.parent / "phase1_megawave_receipt.json",
            ]
            p1_path = next((c for c in candidates if c.is_file()), candidates[0])
        return {
            "iip_md": BASE_DIR / "IIP_0069_OPEN_TRACK_FTO_CLEAN_CURE_ARCHITECTURE.md",
            "gate_md": BASE_DIR / "GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md",
            "dec_md": BASE_DIR / "DEC_151_ENTRY.md",
            "receipt": BASE_DIR / "receipt_iip0069.json",
            "phase1_receipt": p1_path,
            "scan_root": BASE_DIR,
        }
    root = repo_root.resolve() if repo_root is not None else BASE_DIR.parent
    if phase1_receipt is not None:
        p1_path = phase1_receipt.resolve()
    else:
        inst_candidates = [
            root / "data" / "protocols" / "phase1_megawave_receipt_v1_5_0.json",
            root / "data" / "protocols" / "phase1_megawave_receipt.json",
            root / "data" / "extracted" / "phase1_megawave_receipt.json",
        ]
        p1_path = next((c for c in inst_candidates if c.is_file()), inst_candidates[0])
    return {
        "iip_md": root / "docs" / "IIP_0069_OPEN_TRACK_FTO_CLEAN_CURE_ARCHITECTURE.md",
        "gate_md": root / "docs" / "GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md",
        "dec_md": root / "docs" / (
            "DEC_151_ENTRY.md" if (root / ".openislet_public_bundle").is_file()
            else "PROJECT-DECISIONS-LOG.md"
        ),
        "receipt": root / "data" / "extracted" / "receipt_iip0069.json",
        "phase1_receipt": p1_path,
        "scan_root": root / "docs",
    }


def validate_shared_phase1_receipt_dict(
    data: Mapping[str, Any],
    *,
    raw_file_sha256: str | None = None,
    require_pinned_sha: bool = True,
) -> dict[str, Any]:
    """Verify shared Phase-1 verified receipt canonical payload digest and live_baseline_parity invariance."""
    require(isinstance(data, Mapping), "Phase-1 receipt must be a JSON object")
    require(
        data.get("schema_version") == PINNED_PHASE1_SCHEMA,
        f"Phase-1 receipt schema mismatch: got {data.get('schema_version')!r}, expected {PINNED_PHASE1_SCHEMA!r}",
    )
    claimed_sha = data.get("portable_payload_sha256")
    require(is_sha256_hex(claimed_sha), f"Invalid Phase-1 portable_payload_sha256: {claimed_sha!r}")
    body = {k: v for k, v in data.items() if k != "portable_payload_sha256"}
    recomputed_sha = hashlib.sha256(canonical_json_bytes(body)).hexdigest()
    require(
        recomputed_sha == claimed_sha,
        f"Phase-1 receipt canonical digest tampered: recomputed={recomputed_sha} vs claimed={claimed_sha}",
    )
    if require_pinned_sha:
        require(
            recomputed_sha == PINNED_PHASE1_PORTABLE_SHA256,
            f"Phase-1 portable_payload_sha256 mismatch vs pinned receipt: {recomputed_sha}",
        )
        if raw_file_sha256 is not None:
            require(
                raw_file_sha256 == PINNED_PHASE1_FILE_SHA256,
                f"Phase-1 file_sha256 mismatch vs pinned receipt: {raw_file_sha256}",
            )

    for flag in (
        "design_a_firewall_global_pass",
        "strict_gate42_uncoated_only_operative_verified",
        "zero_assert_fail_closed_verified",
        "tristate_hold_aware_2304state_ev_verified",
        "raw_byte_crlf_rejecting_check_verified",
        "zero_disk_io_check_mode_verified",
    ):
        require(data.get(flag) is True, f"Phase-1 receipt flag {flag!r} is not True")

    lbp = data.get("live_baseline_parity")
    require(isinstance(lbp, Mapping), "Phase-1 receipt missing live_baseline_parity")
    w7 = lbp.get("Wave7_6Arm_Central")
    l0 = lbp.get("L0_core_3arm")
    w7_ev = lbp.get("Wave7_192state_EV_exact")
    require(isinstance(w7, Mapping) and isinstance(l0, Mapping) and isinstance(w7_ev, Mapping), "Incomplete live_baseline_parity")

    checks = [
        ("Wave7_6Arm_Central.modular_exact", w7.get("modular_exact"), BOOKING_A_TRACK1_EXACT["wave7_6arm_modular_exact_pct"]),
        ("Wave7_6Arm_Central.locked_exact", w7.get("locked_exact"), BOOKING_A_TRACK1_EXACT["wave7_6arm_locked_exact_pct"]),
        ("Wave7_6Arm_Central.ceiling_exact", w7.get("ceiling_exact"), BOOKING_A_TRACK1_EXACT["wave7_6arm_ceiling_exact_pct"]),
        ("Wave7_192state_EV_exact.Central", w7_ev.get("Central"), BOOKING_A_TRACK1_EXACT["wave7_192state_ev_exact_pct"]),
        ("L0_core_3arm.modular_exact", l0.get("modular_exact"), BOOKING_A_TRACK1_EXACT["core_3arm_modular_exact_pct"]),
        ("L0_core_3arm.locked_exact", l0.get("locked_exact"), BOOKING_A_TRACK1_EXACT["core_3arm_locked_exact_pct"]),
        ("Wave7_6Arm_Central.design_a_standalone_pct", w7.get("design_a_standalone_pct"), BOOKING_A_TRACK1_EXACT["design_a_standalone_pct"]),
        ("Wave7_6Arm_Central.design_a_only_coated_route_leak_pp", w7.get("design_a_only_coated_route_leak_pp"), 0.0),
    ]
    for label, actual, expected in checks:
        require(is_finite_num(actual), f"Phase-1 {label} missing/non-finite: {actual!r}")
        require(abs(float(actual) - float(expected)) < 1e-9, f"Phase-1 {label} mismatch: got {actual}, expected {expected}")
    require(w7.get("design_a_firewall_verified") is True, "Phase-1 Wave7 design_a_firewall_verified is not True")

    return {
        "source_schema_version": PINNED_PHASE1_SCHEMA,
        "recomputed_portable_payload_sha256": recomputed_sha,
        "recomputed_file_sha256": raw_file_sha256,
        "tristate_hold_aware_2304state_ev_verified": True,
        "zero_disk_io_check_mode_verified": True,
        "live_baseline_parity_verified": True,
        "parity_scope_note": (
            "Track-1 baseline and Design-A invariance are verified directly against the pinned shared "
            "Phase-1 receipt canonical digest and live_baseline_parity entries; Track-1 portfolio "
            "model recomputation is owned by verify_phase1_megawave_2p24.py."
        ),
    }


def load_and_verify_shared_phase1_receipt(p1_path: Path) -> dict[str, Any]:
    require(p1_path.is_file(), f"Missing shared Phase-1 receipt: {p1_path.name}")
    raw = p1_path.read_bytes()
    require(b"\r" not in raw, f"Shared Phase-1 receipt contains forbidden CR/CRLF bytes: {p1_path.name}")
    file_sha = hashlib.sha256(raw).hexdigest()
    # Reject duplicate keys & non-finite constants on Phase-1 receipt JSON!
    data = strict_json_loads(raw, parse_float_decimal=False)
    return validate_shared_phase1_receipt_dict(data, raw_file_sha256=file_sha, require_pinned_sha=True)


# ---------------------------------------------------------------------------
# 3. Pure-Stdlib Exact 2^(4n) Track-2 Portfolio Probability & Strassen Engine
# ---------------------------------------------------------------------------

def biv_bern(p1: float, p2: float, phi: float) -> dict[tuple[int, int], float]:
    require(-1e-12 <= p1 <= 1.0 + 1e-12 and -1e-12 <= p2 <= 1.0 + 1e-12, f"biv_bern domain: {p1}, {p2}")
    require(0.0 <= phi <= 1.0, f"biv_bern phi={phi}")
    p1 = min(1.0, max(0.0, float(p1)))
    p2 = min(1.0, max(0.0, float(p2)))
    p11 = (1.0 - phi) * (p1 * p2) + phi * min(p1, p2)
    return {
        (0, 0): max(0.0, 1.0 - p1 - p2 + p11),
        (1, 0): max(0.0, p1 - p11),
        (0, 1): max(0.0, p2 - p11),
        (1, 1): max(0.0, p11),
    }


def frechet_joint(probs: Sequence[float], phi: float) -> list[float]:
    m = len(probs)
    n = 1 << m
    p_clamped: list[float] = []
    for p in probs:
        require(-1e-12 <= p <= 1.0 + 1e-12, f"frechet_joint domain: {p}")
        p_clamped.append(min(1.0, max(0.0, float(p))))
    d_ind = [0.0] * n
    for mask in range(n):
        w = 1.0
        for i in range(m):
            w *= p_clamped[i] if (mask & (1 << i)) else (1.0 - p_clamped[i])
        d_ind[mask] = w
    if phi == 0.0:
        return d_ind
    order = sorted(range(m), key=lambda i: p_clamped[i])
    d_pos = [0.0] * n
    prev = 0.0
    for idx, i in enumerate(order):
        w = p_clamped[i] - prev
        if w > 0.0:
            d_pos[sum(1 << j for j in order[idx:])] += w
        prev = p_clamped[i]
    d_pos[0] += 1.0 - prev
    return [(1.0 - phi) * d_ind[s] + phi * d_pos[s] for s in range(n)]


def _max_flow_dinic(n_nodes: int, edges: list[tuple[int, int, float]], src: int, snk: int) -> float:
    adj: list[list[list[Any]]] = [[] for _ in range(n_nodes)]
    for u, v, cap in edges:
        fwd = [v, float(cap), len(adj[v])]
        rev = [u, 0.0, len(adj[u])]
        adj[u].append(fwd)
        adj[v].append(rev)
    eps = 1e-14
    total = 0.0
    while True:
        level = [-1] * n_nodes
        level[src] = 0
        q = [src]
        qi = 0
        while qi < len(q):
            u = q[qi]
            qi += 1
            for v, cap, _ in adj[u]:
                if cap > eps and level[v] < 0:
                    level[v] = level[u] + 1
                    q.append(v)
        if level[snk] < 0:
            break
        it = [0] * n_nodes

        def dfs(u: int, pushed: float) -> float:
            if u == snk:
                return pushed
            while it[u] < len(adj[u]):
                e = adj[u][it[u]]
                v, cap, rev_i = e
                if cap > eps and level[v] == level[u] + 1:
                    tr = dfs(v, min(pushed, cap))
                    if tr > eps:
                        e[1] -= tr
                        adj[v][rev_i][1] += tr
                        return tr
                it[u] += 1
            return 0.0

        while True:
            p = dfs(src, 1e18)
            if p <= eps:
                break
            total += p
    return total


def bipartite_strassen_bounds(
    p_left: Mapping[Any, float],
    p_right: Mapping[Any, float],
    compat_fn: Callable[[Any, Any], bool],
) -> tuple[float, float]:
    l_keys = [k for k, v in p_left.items() if v > 1e-15]
    r_keys = [k for k, v in p_right.items() if v > 1e-15]
    nl, nr = len(l_keys), len(r_keys)
    src, snk = 0, 1 + nl + nr

    def solve(match_good: bool) -> float:
        edges: list[tuple[int, int, float]] = []
        for i, lk in enumerate(l_keys):
            edges.append((src, 1 + i, float(p_left[lk])))
        for j, rk in enumerate(r_keys):
            edges.append((1 + nl + j, snk, float(p_right[rk])))
        for i, lk in enumerate(l_keys):
            for j, rk in enumerate(r_keys):
                if compat_fn(lk, rk) == match_good:
                    edges.append((1 + i, 1 + nl + j, 1.0))
        return _max_flow_dinic(snk + 1, edges, src, snk)

    return max(0.0, 1.0 - solve(False)), min(1.0, solve(True))


def evaluate_track2_portfolio(
    arms: Sequence[Mapping[str, Any]],
    phi_inc: float = 0.50,
    phi_c: float = 0.25,
    phi_r4: float = 0.30,
) -> dict[str, float]:
    n = len(arms)
    require(n >= 1, "Track-2 portfolio requires >= 1 arm")
    c1 = 0.88
    c2_allo, c2_auto, c2_u = 0.87, 0.93, 0.95
    c3 = 0.942
    c4_r3p, c4_r4, c4_u = 0.850, 0.870, 0.950

    j1 = frechet_joint([a["h1"] / c1 for a in arms], phi_inc)
    d1 = [1.0 - c1 + c1 * j1[0]] + [c1 * j1[m] for m in range(1, 1 << n)]
    require(abs(sum(d1) - 1.0) < 1e-12, "d1 mass normalization error")

    auto_idx = [i for i, a in enumerate(arms) if a["is_auto"]]
    allo_idx = [i for i, a in enumerate(arms) if not a["is_auto"]]
    d2 = [0.0] * (1 << n)
    if auto_idx and allo_idx:
        b2 = biv_bern(c2_auto / c2_u, c2_allo / c2_u, phi_c)
        j_auto = frechet_joint([arms[i]["h2"] / c2_auto for i in auto_idx], phi_inc)
        j_allo = frechet_joint([arms[i]["h2"] / c2_allo for i in allo_idx], phi_inc)
        d2[0] += 1.0 - c2_u
        for (ba, bl), wb in b2.items():
            for ma, wa in enumerate(j_auto):
                if ba == 0 and ma != 0:
                    continue
                pa = 1.0 if ba == 0 else wa
                for ml, wl in enumerate(j_allo):
                    if bl == 0 and ml != 0:
                        continue
                    pl = 1.0 if bl == 0 else wl
                    mask = 0
                    if ba:
                        for k, idx in enumerate(auto_idx):
                            if ma & (1 << k):
                                mask |= (1 << idx)
                    if bl:
                        for k, idx in enumerate(allo_idx):
                            if ml & (1 << k):
                                mask |= (1 << idx)
                    d2[mask] += c2_u * wb * pa * pl
    elif auto_idx:
        j_auto = frechet_joint([arms[i]["h2"] / c2_auto for i in auto_idx], phi_inc)
        d2 = [1.0 - c2_auto + c2_auto * j_auto[0]] + [c2_auto * j_auto[m] for m in range(1, 1 << n)]
    else:
        j_allo = frechet_joint([arms[i]["h2"] / c2_allo for i in allo_idx], phi_inc)
        d2 = [1.0 - c2_allo + c2_allo * j_allo[0]] + [c2_allo * j_allo[m] for m in range(1, 1 << n)]
    require(abs(sum(d2) - 1.0) < 1e-12, "d2 mass normalization error")

    j3 = frechet_joint([a["h3"] / c3 for a in arms], phi_inc)
    d3 = [1.0 - c3 + c3 * j3[0]] + [c3 * j3[m] for m in range(1, 1 << n)]
    require(abs(sum(d3) - 1.0) < 1e-12, "d3 mass normalization error")

    b4 = biv_bern(c4_r3p / c4_u, c4_r4 / c4_u, phi_r4)
    p_r3p_cond, p_r4_cond = 0.72 / c4_r3p, 0.80 / c4_r4
    d4_route = [0.0] * 4
    d4_route[0] += 1.0 - c4_u
    for (br3, br4), wb in b4.items():
        for r3 in ([0, 1] if br3 else [0]):
            p3 = (p_r3p_cond if r3 else 1.0 - p_r3p_cond) if br3 else 1.0
            for r4 in ([0, 1] if br4 else [0]):
                p4 = (p_r4_cond if r4 else 1.0 - p_r4_cond) if br4 else 1.0
                d4_route[r3 | (r4 << 1)] += c4_u * wb * p3 * p4
    require(abs(sum(d4_route) - 1.0) < 1e-12, "d4_route mass normalization error")

    d4_mod = [0.0] * (1 << n)
    d4_lock = [0.0] * (1 << n)
    for rmask, w in enumerate(d4_route):
        r3_ok, r4_ok = bool(rmask & 1), bool(rmask & 2)
        m_mod = 0
        m_lock = 0
        for i, a in enumerate(arms):
            if (r3_ok and "R3P" in a["routes"]) or (r4_ok and "R4" in a["routes"]):
                m_mod |= (1 << i)
            if r3_ok if a["home"] == "R3P" else r4_ok:
                m_lock |= (1 << i)
        d4_mod[m_mod] += w
        d4_lock[m_lock] += w

    d123 = [0.0] * (1 << n)
    for m1, w1 in enumerate(d1):
        if w1 == 0.0:
            continue
        for m2, w2 in enumerate(d2):
            w12 = w1 * w2
            if w12 == 0.0:
                continue
            m12 = m1 & m2
            for m3, w3 in enumerate(d3):
                d123[m12 & m3] += w12 * w3
    require(abs(sum(d123) - 1.0) < 1e-12, "d123 mass normalization error")

    p_mod = sum(d123[a] * d4_mod[b] for a in range(1 << n) for b in range(1 << n) if (a & b))
    p_lock = sum(d123[a] * d4_lock[b] for a in range(1 << n) for b in range(1 << n) if (a & b))
    lo, hi = bipartite_strassen_bounds(
        {k: v for k, v in enumerate(d123)},
        {k: v for k, v in enumerate(d4_mod)},
        lambda a, b: bool(a & b),
    )
    require(lo - 1e-12 <= p_mod <= hi + 1e-12, f"Strassen containment failed: {p_mod} not in [{lo}, {hi}]")
    return {
        "modular_exact_pct": p_mod * 100.0,
        "locked_exact_pct": p_lock * 100.0,
        "modular_pct": round(p_mod * 100.0, 4),
        "locked_pct": round(p_lock * 100.0, 4),
        "strassen_min_exact_pct": lo * 100.0,
        "strassen_max_exact_pct": hi * 100.0,
        "strassen_min_pct": round(lo * 100.0, 4),
        "strassen_max_pct": round(hi * 100.0, 4),
    }


def compute_all_track2_scenarios() -> dict[str, Any]:
    d0 = {"name": "D-Open", "h1": 0.78, "h2": 0.92, "h3": 0.68, "routes": ["R4", "R3P"], "home": "R4", "is_auto": True}
    ds = {**d0, "h3": 0.78}
    o0 = {"name": "O-Haplo", "h1": 0.75, "h2": 0.45, "h3": 0.64, "routes": ["R3P"], "home": "R3P", "is_auto": False}
    os_ = {**o0, "h3": 0.72}
    x0 = {"name": "X-Open", "h1": 0.82, "h2": 0.82, "h3": 0.68, "routes": ["R3P"], "home": "R3P", "is_auto": False}
    xs = {**x0, "h3": 0.78}
    xs_r4 = {**xs, "routes": ["R4", "R3P"], "home": "R3P"}
    n0 = {"name": "O-Null", "h1": 0.88, "h2": 0.80, "h3": 0.72, "routes": ["R3P"], "home": "R3P", "is_auto": False}
    n0_r4 = {**n0, "routes": ["R4", "R3P"], "home": "R4"}
    ns = {**n0, "h3": 0.82}
    ns_r4 = {**ns, "routes": ["R4", "R3P"], "home": "R4"}

    # (code, label, arms, requires_x_eligibility, pending_fto_13_b2m_pdl1_dependency)
    specs = [
        ("T2A-1", "D-Open Only (PD-L1-free)", [d0], False, False),
        ("T2A-2", "D-Open + O-Haplo (PD-L1-free)", [d0, o0], False, False),
        ("T2A-3", "D-Open + Acad Salk PD-L1", [ds], False, False),
        ("T2A-4", "D+Salk + O-Haplo+Salk", [ds, os_], False, False),
        ("T2B-1", "D + O + X-Open (PD-L1-free)", [d0, o0, x0], True, False),
        ("T2B-2", "D + O + X-Open (+Salk PD-L1)", [ds, os_, xs], True, False),
        ("T2C-1", "Post-2033 D + O-Null (PD-L1-free, no-X, FTO-13-free)", [d0, n0], False, False),
        ("T2C-2-noX-noFTO13", "Post-2033 D+Salk + O-Null (O-Null PD-L1-free, R3P, no-X, FTO-13-excl)", [ds, n0], False, False),
        ("T2C-2-noFTO13", "Post-2033 D+Salk + X+Salk + O-Null (O-Null PD-L1-free, R3P, X-eligible, FTO-13-excl)", [ds, xs, n0], True, False),
        ("T2C-2-noX", "Post-2033 D + O-Null (+Salk incl. O-Null, R3P, no-X, pending FTO-13)", [ds, ns], False, True),
        ("T2C-2", "Post-2033 D + X + O-Null (+Salk incl. O-Null, R3P, X-eligible, pending FTO-13)", [ds, xs, ns], True, True),
        ("T2C-3-noX-noFTO13", "Post-2035 D+Salk + O-Null (O-Null PD-L1-free, +R4, no-X, FTO-13-excl)", [ds, n0_r4], False, False),
        ("T2C-3-noFTO13", "Post-2035 D+Salk + X+Salk + O-Null (O-Null PD-L1-free, +R4, X-eligible, FTO-13-excl)", [ds, xs_r4, n0_r4], True, False),
        ("T2C-3-noX", "Post-2035 D + O-Null (+Salk incl. O-Null + R4, no-X, pending FTO-13)", [ds, ns_r4], False, True),
        ("T2C-3", "Post-2035 D + X + O-Null (+Salk incl. O-Null + R4, X-eligible, pending FTO-13)", [ds, xs_r4, ns_r4], True, True),
    ]

    rows: dict[str, Any] = {}
    raw_50: dict[str, float] = {}
    # Format the two-decimal displays from full precision, independently
    # of the four-decimal values stored in the shared receipt.
    display: dict[str, Any] = {}
    for code, label, arms, requires_x_eligibility, pending_fto13 in specs:
        r50 = evaluate_track2_portfolio(arms, phi_inc=0.50)
        r25 = evaluate_track2_portfolio(arms, phi_inc=0.25)
        r75 = evaluate_track2_portfolio(arms, phi_inc=0.75)
        raw_50[code] = r50["modular_exact_pct"]
        display[code] = {
            phi: {key: f"{row[key + '_exact_pct']:.2f}%" for key in ("modular", "locked", "strassen_min", "strassen_max")}
            for phi, row in (("phi_0p50", r50), ("phi_0p25", r25), ("phi_0p75", r75))
        }
        rows[code] = {
            "label": label,
            "requires_x_eligibility": requires_x_eligibility,
            "pending_fto_13_b2m_pdl1_dependency": pending_fto13,
            "phi_0p50": {k: v for k, v in r50.items() if not k.endswith("_exact_pct")},
            "phi_0p25": {k: v for k, v in r25.items() if not k.endswith("_exact_pct")},
            "phi_0p75": {k: v for k, v in r75.items() if not k.endswith("_exact_pct")},
        }

    p_d0, p_do0, p_ds, p_dos = raw_50["T2A-1"], raw_50["T2A-2"], raw_50["T2A-3"], raw_50["T2A-4"]
    p_dox0, p_doxs = raw_50["T2B-1"], raw_50["T2B-2"]
    p_dx0 = evaluate_track2_portfolio([d0, x0], phi_inc=0.50)["modular_exact_pct"]
    p_dxs = evaluate_track2_portfolio([ds, xs], phi_inc=0.50)["modular_exact_pct"]

    def overlap_sensitivity(f_o: float, f_x: float, pd: float, pdo: float, pdx: float, pdox: float) -> dict[str, float]:
        def blend(p_ox: float) -> float:
            return p_ox * pdox + (f_o - p_ox) * pdo + (f_x - p_ox) * pdx + (1.0 - f_o - f_x + p_ox) * pd

        return {
            "complete_nesting_pct": round(blend(min(f_o, f_x)), 4),
            "independent_overlap_pct": round(blend(f_o * f_x), 4),
            "minimum_frechet_overlap_pct": round(blend(max(0.0, f_o + f_x - 1.0)), 4),
        }

    fto13_pairs = [
        ("T2C-2-noX", "T2C-2-noX-noFTO13"),
        ("T2C-2", "T2C-2-noFTO13"),
        ("T2C-3-noX", "T2C-3-noX-noFTO13"),
        ("T2C-3", "T2C-3-noFTO13"),
    ]
    fto13_pair_deltas: dict[str, dict[str, float]] = {}
    abs_deltas: list[float] = []
    for with_k, excl_k in fto13_pairs:
        d_pp = round(raw_50[excl_k] - raw_50[with_k], 4)
        abs_deltas.append(abs(d_pp))
        fto13_pair_deltas[with_k] = {
            "with_fto13_onull_pdl1_modular_pct": rows[with_k]["phi_0p50"]["modular_pct"],
            "fto13_excluded_modular_pct": rows[excl_k]["phi_0p50"]["modular_pct"],
            "delta_pp": d_pp,
        }

    ancestry_f = {"UK": 0.49, "JP": 0.34, "US": 0.13, "AA": 0.11}
    ancestry = {
        "epistemic_note": (
            "Conditional modeled scenarios only (NOT clinical coverage or completed FTO clearance). "
            "Track 2A ancestry_f uses illustrative independent products (UK 0.49, JP 0.34, US 0.13, AA 0.11). "
            "Source estimates differ by population and bank: Japan CiRA 27 lines ~40% (PMID:36395757), "
            "UK model 150 lines 93% (PMID:22862941), African American model 20/100 lines 22%/45% "
            "(PMID:22045598), California simulation ~207 lines >50% cis matching (PMID:25926330). "
            "No joint rates are established. Same-population marginals a,b permit Frechet overlap "
            "[max(0,a+b-1),min(a,b)], e.g. 0-22% for 22% and 50%. The Track 2B US overlap exercise is separate. "
            "PMID:30853558 >90% coverage was modeled for 12 HLA-A/B-KO HLA-C-retained + HLA-II-KO lines, "
            "not measured for SP-1C-restricted X-Open. X-eligible Track 2C totals are exposed separately "
            "from independent no-X universal totals, and the four conditional +Salk PD-L1 O-Null rows "
            "(T2C-2-noX 59.8592%, T2C-2 60.8210%, T2C-3-noX 62.2319%, T2C-3 63.4301%, carrying separate "
            "pending FTO-13 CRISPR Therapeutics AG B2M+PD-L1 dependency) are reported alongside paired "
            "FTO-13-excluded comparisons keeping O-Null PD-L1-free (57.9137%, 59.5131%, 59.8083%, 61.8007%; "
            "-1.3079 to -2.4236 pp). Documentary and accounting dependency disclosure only; establishes no "
            "legal conclusion regarding infringement, expiry, licensing, or formal clearance."
        ),
        "T2A-2_by_ancestry_pct": {k: round(f * p_do0 + (1.0 - f) * p_d0, 2) for k, f in ancestry_f.items()},
        "T2A-2_gain_by_ancestry_pp": {k: round(f * (p_do0 - p_d0), 2) for k, f in ancestry_f.items()},
        "T2A-4_by_ancestry_pct": {k: round(f * p_dos + (1.0 - f) * p_ds, 2) for k, f in ancestry_f.items()},
        "T2B-1_DX_matched_pct": round(p_dx0, 2),
        "T2B-1_upper_90pct_bundle_pct": round(0.90 * p_dox0 + 0.10 * p_d0, 2),
        "T2B-1_US_overlap_sensitivity_fO0p13_fX0p90": overlap_sensitivity(0.13, 0.90, p_d0, p_do0, p_dx0, p_dox0),
        "T2B-2_DX_matched_pct": round(p_dxs, 2),
        "T2B-2_upper_90pct_bundle_pct": round(0.90 * p_doxs + 0.10 * p_ds, 2),
        "T2B-2_US_overlap_sensitivity_fO0p13_fX0p90": overlap_sensitivity(0.13, 0.90, p_ds, p_dos, p_dxs, p_doxs),
        "T2C-2_x_eligible_vs_noX_pct": {
            "x_eligible_pct": rows["T2C-2"]["phi_0p50"]["modular_pct"],
            "no_x_universal_pct": rows["T2C-2-noX"]["phi_0p50"]["modular_pct"],
            "x_eligible_fto13_excluded_pct": rows["T2C-2-noFTO13"]["phi_0p50"]["modular_pct"],
            "no_x_universal_fto13_excluded_pct": rows["T2C-2-noX-noFTO13"]["phi_0p50"]["modular_pct"],
        },
        "T2C-3_x_eligible_vs_noX_pct": {
            "x_eligible_pct": rows["T2C-3"]["phi_0p50"]["modular_pct"],
            "no_x_universal_pct": rows["T2C-3-noX"]["phi_0p50"]["modular_pct"],
            "x_eligible_fto13_excluded_pct": rows["T2C-3-noFTO13"]["phi_0p50"]["modular_pct"],
            "no_x_universal_fto13_excluded_pct": rows["T2C-3-noX-noFTO13"]["phi_0p50"]["modular_pct"],
        },
        "fto_13_b2m_pdl1_sensitivity": {
            "docket_id": "FTO-13",
            "affected_conditional_scenarios": [k for k, _ in fto13_pairs],
            "paired_deltas_phi_0p50": fto13_pair_deltas,
            "min_abs_delta_pp": min(abs_deltas),
            "max_abs_delta_pp": max(abs_deltas),
            "top_x_eligible_with_fto13_pct": rows["T2C-3"]["phi_0p50"]["modular_pct"],
            "top_x_eligible_fto13_excluded_pct": rows["T2C-3-noFTO13"]["phi_0p50"]["modular_pct"],
            "top_no_x_with_fto13_pct": rows["T2C-3-noX"]["phi_0p50"]["modular_pct"],
            "top_no_x_fto13_excluded_pct": rows["T2C-3-noX-noFTO13"]["phi_0p50"]["modular_pct"],
        },
        "salk_pdl1_lift_on_dopen_pp": round(p_ds - p_d0, 2),
    }
    return {"scenarios": rows, "ancestry_patient_cure": ancestry, "display_2dp": display}


# ---------------------------------------------------------------------------
# 4. Exact 50-Digit Decimal Linear Brush & Krogh/Fick O2 Biophysics Engine
# ---------------------------------------------------------------------------

def compute_planar_brush_o2_decimal(
    h_u975_um: Fraction | Decimal | float | int,
    effective_relative_permeability: Fraction | Decimal | float | int,
) -> dict[str, Any]:
    """Exact rational (Fraction) planar Fickian O2 drop using ONE unambiguous P_rel = P_eff / P_w."""
    h_f = _to_exact_fraction(h_u975_um)
    p_f = _to_exact_fraction(effective_relative_permeability)
    require(
        h_f is not None and Fraction(1, 1000) <= h_f <= Fraction(10000, 1),
        f"Out-of-bounds brush thickness h_u975_um={h_u975_um!r}",
    )
    require(
        p_f is not None and Fraction(1, 10 ** 6) <= p_f <= Fraction(1, 1),
        f"Out-of-bounds effective relative permeability={effective_relative_permeability!r}",
    )
    h_weq_f = h_f / p_f
    dp_base_f = h_weq_f * FICK_SLOPE_FRAC
    dp_stress_f = dp_base_f * Fraction(resp1.BRUSH_STRESS_OCR) / Q_IEQ_FRAC
    dp_whole_f = (dp_base_f * Q_IEQ_WHOLE_PREP_FRAC) / Q_IEQ_FRAC

    return {
        "planar_fickian_diagnostic_only": True,
        "h_um": round(float(h_f), 4),
        "effective_relative_permeability_p_over_pw": round(float(p_f), 6),
        "h_weq_um": round(float(h_weq_f), 4),
        "dp_o2_mmhg": round(float(dp_base_f), 4),
        "dp_o2_1p097x_pure_mmhg": round(float(dp_base_f), 4),
        "dp_o2_above_cap_stress_only_mmhg": round(float(dp_stress_f), 4),
        "dp_o2_whole_prep_mmhg": round(float(dp_whole_f), 4),
        "passes_thickness_le_3p50": h_f <= BRUSH_MAX_THICKNESS_FRAC,
        "passes_h_weq_le_4p67": h_weq_f <= BRUSH_MAX_H_WEQ_FRAC,
        "passes_gate_a0b_le_5p00": h_weq_f <= GATE_A0B_MAX_H_WEQ_FRAC,
        "passes_dp_o2_baseline_le_0p65": dp_base_f <= BRUSH_MAX_DP_O2_FRAC,
    }


def compute_brush_biophysics_table() -> dict[str, Any]:
    points = {
        "nominal_3p00um_0p80Pw": compute_planar_brush_o2_decimal(Decimal("3.00"), Decimal("0.80")),
        "max_spec_3p50um_0p80Pw": compute_planar_brush_o2_decimal(Decimal("3.50"), Decimal("0.80")),
        "conservative_cap_3p44um_0p75Pw": compute_planar_brush_o2_decimal(Decimal("3.44"), Decimal("0.75")),
        "conservative_stress_3p50um_0p75Pw": compute_planar_brush_o2_decimal(Decimal("3.50"), Decimal("0.75")),
        "rejected_5p00um_0p75Pw": compute_planar_brush_o2_decimal(Decimal("5.00"), Decimal("0.75")),
        "retired_pirfenidone_10p0um_0p40Pw": compute_planar_brush_o2_decimal(Decimal("10.00"), Decimal("0.40")),
        "unmitigated_fbr_100p0um_0p30Pw": compute_planar_brush_o2_decimal(Decimal("100.00"), Decimal("0.30")),
    }
    partition_sens = {
        "input_mode": "DIFFUSIVITY_TIMES_PARTITION",
        "diffusivity_ratio_d_over_dw": 0.80,
        "oxygen_partition_coeff_k_o2": 0.80,
        **compute_planar_brush_o2_decimal(Decimal("3.00"), Decimal("0.80") * Decimal("0.80")),
    }
    require(abs(partition_sens["dp_o2_mmhg"] - 0.6635) < 1e-4, f"K_O2=0.80 mismatch: {partition_sens['dp_o2_mmhg']}")
    require(points["nominal_3p00um_0p80Pw"]["passes_dp_o2_baseline_le_0p65"], "Nominal brush failed")
    require(points["max_spec_3p50um_0p80Pw"]["passes_dp_o2_baseline_le_0p65"], "3.50/0.80 failed")
    require(points["conservative_cap_3p44um_0p75Pw"]["passes_dp_o2_baseline_le_0p65"], "3.44/0.75 failed")
    require(points["conservative_stress_3p50um_0p75Pw"]["passes_h_weq_le_4p67"], "3.50/0.75 h_weq failed")
    require(not points["conservative_stress_3p50um_0p75Pw"]["passes_dp_o2_baseline_le_0p65"], "3.50/0.75 must exceed 0.65")
    require(not points["rejected_5p00um_0p75Pw"]["passes_gate_a0b_le_5p00"], "5.0 um must breach Gate A-0b")

    h_max_0p75_f = (BRUSH_MAX_DP_O2_FRAC * Fraction(3, 4)) / FICK_SLOPE_FRAC
    h_weq_max_dp0p65_f = BRUSH_MAX_DP_O2_FRAC / FICK_SLOPE_FRAC
    require(h_max_0p75_f == Fraction(272415, 79094), f"Unexpected exact h_max@0.75: {h_max_0p75_f}")
    require(h_weq_max_dp0p65_f == Fraction(181610, 39547), f"Unexpected exact h_weq_max@0.65: {h_weq_max_dp0p65_f}")

    with localcontext() as ctx:
        ctx.prec = 50
        slope_f = float(FICK_SLOPE_NUM_DEC / FICK_SLOPE_DEN_DEC)
    nom_dp = points["nominal_3p00um_0p80Pw"]["dp_o2_mmhg"]
    return {
        "transport_model_scope_note": (
            "Planar Fickian calculation is a nominal, assumption-dependent Stage-0 diagnostic transport "
            "screen only using ONE unambiguous effective relative oxygen permeability P_rel = P_eff / P_w "
            "(DIRECT_EFFECTIVE_PERMEABILITY or exact rational DIFFUSIVITY_TIMES_PARTITION K_O2 * [D/Dw], "
            "never double-multiplied) evaluated with lossless rational Fraction arithmetic (supported "
            "measured-input precision up to 120 significant decimal digits, |exp| <= 100; 50-digit outward "
            "isqrt-ceiling SE bounds; verified Student-t domain df in [1, 100_000], alpha in [1e-6, 0.25]). "
            "At P_L975 = 0.75 Pw, the enforced analytical conjunction ceiling is exact Fraction(272415, 79094) "
            "= 3.44419298556... um (h_weq <= Fraction(181610, 39547) = 4.59225731408... um); 3.44 um / 4.59 um "
            "are rounded 2-decimal conservative display targets. Bonferroni Student-t and paired empirical "
            "bootstrap bounds target the fixed-tested-lots / fixed-tested-sites mean estimand under i.i.d. "
            "regular/unimodal site assumptions and do NOT guarantee finite-sample population-wide 95% coverage "
            "against rare localized low-permeability defect subpopulations (e.g., 5% defect patches). Physical "
            "qualification requires Stage-0 multi-lot measurements including bare pore in [17.0, 100.0] um, "
            "consistent derived OCR, and coated worst-face pO2 >= 15.0 mmHg."
        ),
        "constants": {
            "planar_face_ieq_cm2": float(PLANAR_FACE_DENSITY_DEC),
            "q_ieq_nominal_pure_pmol_min": float(resp1.RESP1_NOMINAL_PURE),
            "q_ieq_above_cap_stress_only_pmol_min": float(resp1.BRUSH_STRESS_OCR),
            "q_ieq_pmol_min": float(Q_IEQ_DEC),
            "q_ieq_1p097x_pmol_min": round(float(Q_IEQ_1P097X_DEC), 4),
            "q_ieq_whole_prep_pmol_min": float(Q_IEQ_WHOLE_PREP_DEC),
            "d_o2_water_cm2_s": float(D_O2_WATER_DEC),
            "alpha_o2_mol_cm3_mmhg": float(ALPHA_O2_DEC),
            "dp_per_um_weq_mmhg": round(slope_f, 8),
            "exact_conjunction_h_max_at_0p75_pw_um_fraction": f"{h_max_0p75_f.numerator}/{h_max_0p75_f.denominator}",
            "exact_conjunction_h_max_at_0p75_pw_um": round(float(h_max_0p75_f), 11),
            "rounded_2dec_display_target_at_0p75_pw_um": 3.44,
            "exact_conjunction_h_weq_max_at_0p65_mmhg_um_fraction": f"{h_weq_max_dp0p65_f.numerator}/{h_weq_max_dp0p65_f.denominator}",
            "exact_conjunction_h_weq_max_at_0p65_mmhg_um": round(float(h_weq_max_dp0p65_f), 11),
        },
        "operating_points": points,
        "illustrative_partition_sensitivity_d0p80_kO2_0p80": partition_sens,
        "ratio_pirfenidone_vs_nominal_brush": round(points["retired_pirfenidone_10p0um_0p40Pw"]["dp_o2_mmhg"] / nom_dp, 2),
        "ratio_fbr_100um_vs_nominal_brush": round(points["unmitigated_fbr_100p0um_0p30Pw"]["dp_o2_mmhg"] / nom_dp, 2),
    }


def evaluate_polymer_brush_physics_screen(
    payload_or_json: Mapping[str, Any] | bytes | str,
) -> dict[str, Any]:
    """Exact 50-digit outward-rounded Decimal Stage-0 polymer-brush chemistry & O2 pre-check (POLY-01..06).

    Accepts raw JSON bytes/str (strict duplicate-key rejection + parse_float=Decimal) or a Mapping.
    Preserves exact Decimal operands end-to-end across per-lot, per-face, and pooled Bonferroni &
    paired bootstrap bounds (zero binary64 truncation on boundary cutoffs). Strictly non-authorizing.
    """
    if isinstance(payload_or_json, (bytes, str)):
        try:
            parsed = strict_json_loads(payload_or_json, parse_float_decimal=True)
        except (ValueError, UnicodeDecodeError, json.JSONDecodeError, InvalidOperation) as exc:
            return _fail_result("FAIL_GATE46_DUPLICATE_OR_MALFORMED_JSON", detail=str(exc))
        payload: Any = parsed
    else:
        payload = payload_or_json

    if not isinstance(payload, Mapping) or not _is_valid_finite_json(payload):
        return _fail_result("FAIL_GATE46_MALFORMED_OR_NONFINITE_PAYLOAD")
    unknown = _find_unknown_keys(payload, ALLOWED_POLYMER_SCREEN_KEYS)
    if unknown:
        return _fail_result("FAIL_GATE46_UNSUPPORTED_OR_UNKNOWN_FIELD", unknown_fields=unknown)

    prod_id = payload.get("product_id")
    lot_id = payload.get("lot_id")
    route = payload.get("route")
    if (
        not isinstance(prod_id, str)
        or prod_id not in ALLOWED_TRACK2_PRODUCTS
        or not is_ascii_id(lot_id)
        or not isinstance(route, str)
        or route != "R3P-Open"
    ):
        return _fail_result("FAIL_GATE46_POLYMER_ARTICLE_MISMATCH")

    # Unique coating lots (>= 3 unique IDs, containing evaluated lot_id) & >= 5 unique sites/face/lot
    lot_ids = payload.get("coating_lot_ids")
    if not isinstance(lot_ids, list) or len(lot_ids) < BRUSH_MIN_LOTS:
        return _fail_result("HOLD_GATE46_INSUFFICIENT_LOT_REPLICATION")
    if not all(is_ascii_id(lid) for lid in lot_ids):
        return _fail_result("FAIL_GATE46_INVALID_ASCII_IDENTIFIER")
    if len(set(lot_ids)) != len(lot_ids):
        return _fail_result("FAIL_GATE46_DUPLICATE_LOT_OR_SITE_ID")
    if lot_id not in lot_ids:
        return _fail_result("FAIL_GATE46_POLYMER_ARTICLE_MISMATCH", reason="evaluated_lot_not_in_coating_lot_ids")

    sites_count = payload.get("spatial_sites_per_face_per_lot")
    lot_site_ids = payload.get("lot_site_ids")
    if not is_strict_int(sites_count) or sites_count < BRUSH_MIN_SITES_PER_FACE:
        return _fail_result("HOLD_GATE46_INSUFFICIENT_SITE_SAMPLING")
    if not isinstance(lot_site_ids, Mapping) or set(lot_site_ids.keys()) != set(lot_ids):
        return _fail_result("HOLD_GATE46_INSUFFICIENT_SITE_SAMPLING")
    expected_site_triples: set[tuple[str, str, str]] = set()
    for lid in lot_ids:
        fmap = lot_site_ids.get(lid)
        if not isinstance(fmap, Mapping) or set(fmap.keys()) != {"face_a", "face_b"}:
            return _fail_result("HOLD_GATE46_INSUFFICIENT_SITE_SAMPLING")
        seen_lot_sites: set[str] = set()
        for fk in ("face_a", "face_b"):
            s_list = fmap.get(fk)
            if not isinstance(s_list, list) or len(s_list) < sites_count:
                return _fail_result("HOLD_GATE46_INSUFFICIENT_SITE_SAMPLING")
            if not all(is_ascii_id(sid) for sid in s_list):
                return _fail_result("FAIL_GATE46_INVALID_ASCII_IDENTIFIER")
            if len(set(s_list)) != len(s_list):
                return _fail_result("FAIL_GATE46_DUPLICATE_LOT_OR_SITE_ID")
            for sid in s_list:
                if sid in seen_lot_sites:
                    return _fail_result("FAIL_GATE46_DUPLICATE_LOT_OR_SITE_ID")
                seen_lot_sites.add(sid)
                expected_site_triples.add((lid, fk, sid))
    if len(expected_site_triples) > STUDENT_T_DF_MAX + 1:
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS", reason="sample_count_exceeds_verified_student_t_df_domain")

    # POLY-01..05: UIRF US 11,814,526 B2 & Cornell US 12,559,867 exact rational chemistry checks
    arch = payload.get("polymer_architecture")
    if not isinstance(arch, str) or arch != "NON_CROSSLINKED_LINEAR_ZWITTERIONIC_BRUSH":
        return _fail_result("FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN")

    raw_xl = payload.get("crosslinker_feed_mol_pct")
    nmr_ok = payload.get("nmr_crosslinker_below_llod")
    raw_llod = payload.get("nmr_llod_mol_pct")
    ftir_ok = payload.get("atr_ftir_linear_brush_confirmed")
    ftir_no_xl = payload.get("atr_ftir_vinyl_and_crosslink_absent")
    raw_gel = payload.get("cleaved_gel_fraction_u95_pct")
    raw_lin = payload.get("cleaved_linear_recovery_l95_pct")
    raw_pdi = payload.get("sec_mals_pdi_u95")
    sec_lin = payload.get("sec_mals_linear_chain_confirmed")
    if (
        raw_xl is None or not is_strict_bool(nmr_ok) or raw_llod is None
        or not is_strict_bool(ftir_ok) or not is_strict_bool(ftir_no_xl)
        or raw_gel is None or raw_lin is None or raw_pdi is None or not is_strict_bool(sec_lin)
    ):
        return _fail_result("HOLD_GATE46_MISSING_POLYMER_EVIDENCE")
    xl_feed_f = _to_exact_fraction(raw_xl)
    nmr_llod_f = _to_exact_fraction(raw_llod)
    gel_f = _to_exact_fraction(raw_gel)
    lin_rec_f = _to_exact_fraction(raw_lin)
    sec_pdi_f = _to_exact_fraction(raw_pdi)
    if xl_feed_f is None or nmr_llod_f is None or gel_f is None or lin_rec_f is None or sec_pdi_f is None:
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
    if (
        xl_feed_f != Fraction(0, 1)
        or nmr_llod_f <= Fraction(0, 1) or nmr_llod_f > Fraction(5, 100) or not nmr_ok
        or not (ftir_ok and ftir_no_xl)
        or gel_f < Fraction(0, 1) or gel_f > Fraction(1, 2)
        or lin_rec_f < Fraction(995, 10) or lin_rec_f > Fraction(100, 1)
        or sec_pdi_f < Fraction(1, 1) or sec_pdi_f > Fraction(9, 5) or not sec_lin
    ):
        return _fail_result("FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN")

    raw_hyd = payload.get("equilibrium_hydration_pct")
    raw_ret30 = payload.get("day30_chain_retention_l95_pct")
    delam = payload.get("day30_delamination_observed")
    if raw_hyd is None or raw_ret30 is None or not is_strict_bool(delam):
        return _fail_result("HOLD_GATE46_MISSING_POLYMER_EVIDENCE")
    hyd_f = _to_exact_fraction(raw_hyd)
    ret30_f = _to_exact_fraction(raw_ret30)
    if hyd_f is None or ret30_f is None:
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
    if hyd_f < Fraction(85, 1) or hyd_f > Fraction(90, 1) or ret30_f < Fraction(95, 1) or ret30_f > Fraction(100, 1) or delam:
        return _fail_result("FAIL_GATE46_POLYMER_DURABILITY_OR_HYDRATION_BREACH")

    zwit_bb = payload.get("structural_fiber_zwitterionic_backbone")
    ext_only = payload.get("exterior_surface_grafted_on_standard_eptfe")
    raw_int_at = payload.get("xps_edx_interior_zwitterionic_at_pct")
    if not is_strict_bool(zwit_bb) or not is_strict_bool(ext_only) or raw_int_at is None:
        return _fail_result("HOLD_GATE46_MISSING_POLYMER_EVIDENCE")
    int_at_f = _to_exact_fraction(raw_int_at)
    if int_at_f is None:
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
    if zwit_bb or not ext_only or int_at_f < Fraction(0, 1) or int_at_f > Fraction(1, 10):
        return _fail_result("FAIL_CORNELL_12559867_ZWITTERIONIC_STRUCTURAL_FIBER_FORBIDDEN")

    # POLY-06: Single unambiguous permeability mode & exact rational Fraction pore/OCR/assay checks
    unc_method = payload.get("uncertainty_method")
    if not isinstance(unc_method, str) or unc_method not in ALLOWED_UNCERTAINTY_METHODS:
        return _fail_result("HOLD_GATE46_SIMULTANEOUS_UNCERTAINTY_REQUIRED")
    perm_mode = payload.get("permeability_input_mode")
    if not isinstance(perm_mode, str) or perm_mode not in ALLOWED_PERMEABILITY_MODES:
        return _fail_result("HOLD_GATE46_MISSING_PERMEABILITY_UNCERTAINTY")

    h_decl_f = _to_exact_fraction(payload.get("hydrated_thickness_u975_um"))
    if h_decl_f is None or not (Fraction(1, 20) <= h_decl_f <= Fraction(500, 1)):
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")

    p_l975 = payload.get("measured_relative_permeability_l975_p_over_pw")
    p_mean = payload.get("measured_relative_permeability_mean_p_over_pw")
    d_l975 = payload.get("measured_relative_diffusivity_l975_d_over_dw")
    k_o2 = payload.get("oxygen_partition_coeff_k_o2")
    if perm_mode == "DIRECT_EFFECTIVE_PERMEABILITY":
        if p_l975 is None:
            return _fail_result("HOLD_GATE46_MISSING_PERMEABILITY_UNCERTAINTY")
        p_f = _to_exact_fraction(p_l975)
        if p_f is None or not (Fraction(1, 100) <= p_f <= Fraction(1, 1)):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        eff_p_decl_f = p_f
        if d_l975 is not None or k_o2 is not None:
            d_f, k_f = _to_exact_fraction(d_l975), _to_exact_fraction(k_o2)
            if d_f is None or k_f is None:
                return _fail_result("FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION")
            if not (Fraction(1, 100) <= d_f <= Fraction(1, 1)) or not (Fraction(1, 10) <= k_f <= Fraction(1, 1)):
                return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
            if abs(eff_p_decl_f - d_f * k_f) > Fraction(1, 10 ** 6):
                return _fail_result("FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION")
    else:
        if d_l975 is None or k_o2 is None:
            return _fail_result("HOLD_GATE46_MISSING_PERMEABILITY_UNCERTAINTY")
        d_f, k_f = _to_exact_fraction(d_l975), _to_exact_fraction(k_o2)
        if d_f is None or k_f is None:
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        if not (Fraction(1, 100) <= d_f <= Fraction(1, 1)) or not (Fraction(1, 10) <= k_f <= Fraction(1, 1)):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        eff_p_decl_f = d_f * k_f
        if not (Fraction(1, 100) <= eff_p_decl_f <= Fraction(1, 1)):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        if p_l975 is not None:
            p_f = _to_exact_fraction(p_l975)
            if p_f is None or abs(p_f - eff_p_decl_f) > Fraction(1, 10 ** 6):
                return _fail_result("FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION")
    if p_mean is not None:
        pm_f = _to_exact_fraction(p_mean)
        if pm_f is None or pm_f < eff_p_decl_f or pm_f > Fraction(1, 1):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")

    raw_bp = payload.get("bare_pore_aperture_l95_um")
    if raw_bp is None:
        return _fail_result("HOLD_GATE46_MISSING_POLYMER_EVIDENCE")
    if (isinstance(raw_bp, Decimal) and raw_bp.is_finite() and raw_bp > BARE_PORE_APERTURE_MAX_UM_DEC) or (
        is_strict_int(raw_bp) and raw_bp > 100
    ):
        return _fail_result("FAIL_GATE46_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS")
    bare_pore_f = _to_exact_fraction(raw_bp)
    if bare_pore_f is None or bare_pore_f <= Fraction(0, 1):
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
    if bare_pore_f < BARE_PORE_MIN_FRAC:
        return _fail_result("FAIL_GATE46_BARE_PORE_BELOW_17UM_MIN")
    if bare_pore_f > BARE_PORE_MAX_FRAC:
        return _fail_result("FAIL_GATE46_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS")
    if bare_pore_f - Fraction(2, 1) * h_decl_f < Fraction(10, 1):
        return _fail_result("FAIL_GATE46_BILATERAL_PORE_CONSTRICTION")

    ocr_denom = payload.get("measured_ocr_denominator")
    raw_ocr_abs = payload.get("measured_lot_ocr_pmol_min_ieq")
    if not isinstance(ocr_denom, str) or ocr_denom not in ALLOWED_OCR_DENOMINATORS or raw_ocr_abs is None:
        return _fail_result("HOLD_GATE46_MISSING_LOT_OCR_OR_DENOMINATOR")
    ocr_abs_f = _to_exact_fraction(raw_ocr_abs)
    if ocr_abs_f is None or ocr_abs_f <= Fraction(0, 1):
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
    ocr_ref_f = OCR_REF_FRAC_BY_DENOM[ocr_denom]
    ocr_cap_f = OCR_MAX_MULT_FRAC_BY_DENOM[ocr_denom]
    ocr_mult_decl = payload.get("measured_lot_ocr_mult")
    if ocr_mult_decl is not None:
        om_f = _to_exact_fraction(ocr_mult_decl)
        if om_f is None or om_f <= Fraction(0, 1):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        if abs(om_f - (ocr_abs_f / ocr_ref_f)) > Fraction(1, 1000):
            return _fail_result("FAIL_INCONSISTENT_OCR_MULTIPLIER")
    if ocr_abs_f > ocr_ref_f * ocr_cap_f:
        return _fail_result("FAIL_GATE46_LOT_OCR_EXCEEDS_GATE_RESP1_1P097X")

    raw_worst_face = payload.get("measured_coated_worst_face_po2_mmhg")
    if raw_worst_face is None:
        return _fail_result("HOLD_GATE46_MISSING_MEASURED_WORST_FACE_PO2")
    worst_face_f = _to_exact_fraction(raw_worst_face)
    if worst_face_f is None or worst_face_f <= Fraction(0, 1):
        return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
    if worst_face_f < Fraction(15, 1):
        return _fail_result("FAIL_GATE46_WORST_FACE_PO2_BELOW_15MMHG")

    o2_cond = payload.get("oxygen_assay_conditions")
    req_cond = ("exterior_po2_mmhg", "loading_ieq_per_cm2_per_face", "islet_demand_pmol_min_ieq", "temperature_c")
    if not isinstance(o2_cond, Mapping) or set(o2_cond.keys()) != set(req_cond):
        return _fail_result("HOLD_GATE46_MISSING_OXYGEN_ASSAY_CONDITIONS")
    raw_ext = o2_cond["exterior_po2_mmhg"]
    raw_load = o2_cond["loading_ieq_per_cm2_per_face"]
    raw_dem = o2_cond["islet_demand_pmol_min_ieq"]
    raw_temp = o2_cond["temperature_c"]
    if raw_ext is None or raw_load is None or raw_dem is None or raw_temp is None:
        return _fail_result("HOLD_GATE46_MISSING_OXYGEN_ASSAY_CONDITIONS")
    if (isinstance(raw_load, Decimal) and raw_load.is_finite() and raw_load > MAX_LOADING_IEQ_PER_CM2_PER_FACE_DEC) or (
        is_strict_int(raw_load) and raw_load > 5000
    ):
        return _fail_result("FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION")
    ext_f = _to_exact_fraction(raw_ext)
    load_f = _to_exact_fraction(raw_load)
    dem_f = _to_exact_fraction(raw_dem)
    temp_f = _to_exact_fraction(raw_temp)
    if ext_f is None or load_f is None or dem_f is None or temp_f is None:
        return _fail_result("FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION")
    # Domain validation strictly BEFORE cross-field reconciliation, using exact rational bounds!
    if (
        dem_f <= Fraction(0, 1)
        or ext_f < Fraction(79, 2)
        or ext_f > Fraction(81, 2)
        or load_f < Fraction(750, 1)
        or load_f > MAX_LOADING_FRAC
        or temp_f < Fraction(73, 2)
        or temp_f > Fraction(75, 2)
        or worst_face_f >= ext_f
        or dem_f != ocr_abs_f
    ):
        return _fail_result("FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION")

    face_meas = payload.get("face_measurements")
    if not isinstance(face_meas, Mapping) or set(face_meas.keys()) != set(lot_ids):
        return _fail_result("HOLD_GATE46_MISSING_OXYGEN_ASSAY_CONDITIONS")
    coated_face_fracs: list[Fraction] = []
    for lid in lot_ids:
        fm_lot = face_meas.get(lid)
        if not isinstance(fm_lot, Mapping) or set(fm_lot.keys()) != {"face_a", "face_b"}:
            return _fail_result("HOLD_GATE46_MISSING_OXYGEN_ASSAY_CONDITIONS")
        for fk in ("face_a", "face_b"):
            frec = fm_lot.get(fk)
            if not isinstance(frec, Mapping) or set(frec.keys()) != {"bare_worst_face_po2_mmhg", "coated_worst_face_po2_mmhg"}:
                return _fail_result("HOLD_GATE46_MISSING_OXYGEN_ASSAY_CONDITIONS")
            raw_bare = frec["bare_worst_face_po2_mmhg"]
            raw_coat = frec["coated_worst_face_po2_mmhg"]
            if raw_bare is None or raw_coat is None:
                return _fail_result("HOLD_GATE46_MISSING_OXYGEN_ASSAY_CONDITIONS")
            bare_f = _to_exact_fraction(raw_bare)
            coat_f = _to_exact_fraction(raw_coat)
            if bare_f is None or coat_f is None:
                return _fail_result("FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION")
            if bare_f <= Fraction(0, 1) or bare_f >= ext_f or coat_f <= Fraction(0, 1) or coat_f >= ext_f:
                return _fail_result("FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION")
            if coat_f < Fraction(15, 1):
                return _fail_result("FAIL_GATE46_WORST_FACE_PO2_BELOW_15MMHG")
            if coat_f > bare_f + Fraction(1, 2):
                return _fail_result("FAIL_GATE46_OXYGEN_MEASUREMENT_CONTRADICTION")
            coated_face_fracs.append(coat_f)
    # Exact zero-slack equality between derived min(coated) and submitted measured_coated_worst_face_po2_mmhg
    if min(coated_face_fracs) != worst_face_f:
        return _fail_result("FAIL_GATE46_OXYGEN_MEASUREMENT_CONTRADICTION")

    # Parse paired replicates strictly as exact rational Fractions (ZERO ambient Decimal or float64 truncation!)
    reps = payload.get("paired_thickness_permeability_replicates")
    if not isinstance(reps, list) or len(reps) != len(expected_site_triples):
        return _fail_result("HOLD_GATE46_SIMULTANEOUS_UNCERTAINTY_REQUIRED")
    seen_triples: set[tuple[str, str, str]] = set()
    rep_rows: list[tuple[tuple[str, str, str], Fraction, Fraction]] = []
    for rep in reps:
        if not isinstance(rep, Mapping):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        rlid, rfk, rsid = rep.get("lot_id"), rep.get("face"), rep.get("site_id")
        if not isinstance(rlid, str) or not isinstance(rfk, str) or not isinstance(rsid, str):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        triple = (rlid, rfk, rsid)
        if triple not in expected_site_triples or triple in seen_triples:
            return _fail_result("FAIL_GATE46_DUPLICATE_LOT_OR_SITE_ID")
        seen_triples.add(triple)
        rh_f = _to_exact_fraction(rep.get("h_um"))
        if rh_f is None or not (Fraction(1, 20) <= rh_f <= Fraction(500, 1)):
            return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        if perm_mode == "DIRECT_EFFECTIVE_PERMEABILITY":
            if set(rep.keys()) != {"lot_id", "face", "site_id", "h_um", "p_rel"}:
                return _fail_result("FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION")
            rp_f = _to_exact_fraction(rep["p_rel"])
            if rp_f is None:
                return _fail_result("FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION")
            if not (Fraction(1, 100) <= rp_f <= Fraction(1, 1)):
                return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        else:
            if set(rep.keys()) != {"lot_id", "face", "site_id", "h_um", "d_rel", "k_o2"}:
                return _fail_result("FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION")
            rd_f, rk_f = _to_exact_fraction(rep["d_rel"]), _to_exact_fraction(rep["k_o2"])
            if rd_f is None or rk_f is None:
                return _fail_result("FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION")
            if not (Fraction(1, 100) <= rd_f <= Fraction(1, 1)) or not (Fraction(1, 10) <= rk_f <= Fraction(1, 1)):
                return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
            rp_f = rd_f * rk_f
            if not (Fraction(1, 100) <= rp_f <= Fraction(1, 1)):
                return _fail_result("FAIL_GATE46_MALFORMED_O2_INPUTS")
        rep_rows.append((triple, rh_f, rp_f))
    if seen_triples != expected_site_triples:
        return _fail_result("HOLD_GATE46_SIMULTANEOUS_UNCERTAINTY_REQUIRED")

    # Canonical sort by (lot_id, face, site_id) guarantees 100% permutation-invariant bounds!
    rep_rows.sort(key=lambda item: item[0])

    def _eval_subset_exact(
        scope_lbl: str,
        rows_sub: Sequence[tuple[tuple[str, str, str], Fraction, Fraction]],
    ) -> tuple[dict[str, Any] | None, dict[str, Any], Fraction]:
        sub_keys = [r[0] for r in rows_sub]
        sub_hs = [r[1] for r in rows_sub]
        sub_ps = [r[2] for r in rows_sub]
        _, _, sub_h_u975_f = _student_t975_bounds_exact(sub_hs)
        _, sub_p_l975_f, _ = _student_t975_bounds_exact(sub_ps)
        if sub_p_l975_f < Fraction(1, 10 ** 6) or sub_h_u975_f > Fraction(10000, 1):
            return _fail_result("FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", scope=scope_lbl), {}, Fraction(0, 1)
        sub_d_pore_net_f = bare_pore_f - Fraction(2, 1) * sub_h_u975_f
        if sub_d_pore_net_f < Fraction(10, 1):
            return _fail_result("FAIL_GATE46_BILATERAL_PORE_CONSTRICTION", scope=scope_lbl), {}, Fraction(0, 1)
        sub_o2 = compute_planar_brush_o2_decimal(sub_h_u975_f, sub_p_l975_f)
        sub_o2["scope"] = scope_lbl
        sub_o2["d_pore_net_um"] = round(float(sub_d_pore_net_f), 4)
        if not sub_o2["passes_thickness_le_3p50"]:
            return _fail_result("FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED", scope=scope_lbl, diagnostic_planar_o2=sub_o2), sub_o2, sub_h_u975_f / sub_p_l975_f
        if unc_method == "BONFERRONI_SIMULTANEOUS_97P5_EACH":
            active_rank_f = sub_h_u975_f / sub_p_l975_f
            if not (sub_o2["passes_h_weq_le_4p67"] and sub_o2["passes_gate_a0b_le_5p00"] and sub_o2["passes_dp_o2_baseline_le_0p65"]):
                return _fail_result("FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", scope=scope_lbl, diagnostic_planar_o2=sub_o2), sub_o2, active_rank_f
        else:
            sub_boot_h_weq_f = _deterministic_paired_bootstrap_h_weq_u95_exact(sub_hs, sub_ps, site_keys=sub_keys)
            sub_boot_dp_f = sub_boot_h_weq_f * FICK_SLOPE_FRAC
            active_rank_f = sub_boot_h_weq_f
            sub_o2["derived_paired_bootstrap_h_weq_u95_um"] = round(float(sub_boot_h_weq_f), 4)
            sub_o2["paired_bootstrap_dp_o2_mmhg"] = round(float(sub_boot_dp_f), 4)
            if sub_boot_h_weq_f > BRUSH_MAX_H_WEQ_FRAC or sub_boot_h_weq_f > GATE_A0B_MAX_H_WEQ_FRAC or sub_boot_dp_f > BRUSH_MAX_DP_O2_FRAC:
                return _fail_result("FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", scope=scope_lbl, diagnostic_planar_o2=sub_o2), sub_o2, active_rank_f
        return None, sub_o2, active_rank_f

    # 1. Per-lot AND per-face checks FIRST (evaluated article lot first — zero cross-lot/cross-face dilution!)
    ordered_lot_ids = [lot_id] + [lid for lid in sorted(lot_ids) if lid != lot_id]
    per_lot_o2: dict[str, dict[str, Any]] = {}
    per_face_o2: dict[str, dict[str, Any]] = {}
    per_lot_rank_f: dict[str, Fraction] = {}
    per_face_rank_f: dict[str, Fraction] = {}
    for lid in ordered_lot_ids:
        lot_rows = [r for r in rep_rows if r[0][0] == lid]
        lot_err, lot_o2, lot_rank_f = _eval_subset_exact(f"lot:{lid}", lot_rows)
        if lot_err is not None:
            return lot_err
        per_lot_o2[lid] = lot_o2
        per_lot_rank_f[lid] = lot_rank_f
        for fk in ("face_a", "face_b"):
            face_rows = [r for r in lot_rows if r[0][1] == fk]
            face_err, face_o2, face_rank_f = _eval_subset_exact(f"face:{lid}:{fk}", face_rows)
            if face_err is not None:
                return face_err
            fkey = f"{lid}:{fk}"
            per_face_o2[fkey] = face_o2
            per_face_rank_f[fkey] = face_rank_f

    # 2. Pooled cohort check & exact rational reconciliation
    rep_keys = [r[0] for r in rep_rows]
    rep_hs = [r[1] for r in rep_rows]
    rep_ps = [r[2] for r in rep_rows]
    _, _, derived_h_u975_f = _student_t975_bounds_exact(rep_hs)
    _, derived_p_l975_f, _ = _student_t975_bounds_exact(rep_ps)
    if abs(h_decl_f - derived_h_u975_f) > Fraction(1, 1000) or abs(eff_p_decl_f - derived_p_l975_f) > Fraction(1, 1000):
        return _fail_result("FAIL_GATE46_UNCERTAINTY_BOUND_MISMATCH")
    if h_decl_f > BRUSH_MAX_THICKNESS_FRAC or derived_h_u975_f > BRUSH_MAX_THICKNESS_FRAC:
        return _fail_result("FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED")
    if bare_pore_f - Fraction(2, 1) * derived_h_u975_f < Fraction(10, 1):
        return _fail_result("FAIL_GATE46_BILATERAL_PORE_CONSTRICTION", scope="pooled_process")

    o2 = compute_planar_brush_o2_decimal(derived_h_u975_f, derived_p_l975_f)
    if unc_method == "BONFERRONI_SIMULTANEOUS_97P5_EACH":
        if not (o2["passes_thickness_le_3p50"] and o2["passes_h_weq_le_4p67"] and o2["passes_gate_a0b_le_5p00"] and o2["passes_dp_o2_baseline_le_0p65"]):
            return _fail_result("FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", diagnostic_planar_o2=o2)
    else:
        boot_decl_f = _to_exact_fraction(payload.get("paired_bootstrap_h_weq_u95_um"))
        if boot_decl_f is None or boot_decl_f <= Fraction(0, 1):
            return _fail_result("HOLD_GATE46_SIMULTANEOUS_UNCERTAINTY_REQUIRED")
        derived_boot_f = _deterministic_paired_bootstrap_h_weq_u95_exact(rep_hs, rep_ps, site_keys=rep_keys)
        if abs(boot_decl_f - derived_boot_f) > Fraction(5, 100) or boot_decl_f < derived_boot_f - Fraction(2, 100):
            return _fail_result("FAIL_GATE46_UNCERTAINTY_BOUND_MISMATCH")
        eff_boot_f = max(boot_decl_f, derived_boot_f)
        boot_dp_f = eff_boot_f * FICK_SLOPE_FRAC
        o2["derived_paired_bootstrap_h_weq_u95_um"] = round(float(derived_boot_f), 4)
        o2["paired_bootstrap_dp_o2_mmhg"] = round(float(boot_dp_f), 4)
        if eff_boot_f > BRUSH_MAX_H_WEQ_FRAC or eff_boot_f > GATE_A0B_MAX_H_WEQ_FRAC or boot_dp_f > BRUSH_MAX_DP_O2_FRAC:
            return _fail_result("FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", diagnostic_planar_o2=o2)

    worst_lot_id = max(ordered_lot_ids, key=lambda lid: per_lot_rank_f[lid])
    worst_face_key = max(per_face_o2.keys(), key=lambda fkey: per_face_rank_f[fkey])
    o2["article_evaluated_lot_o2"] = per_lot_o2[lot_id]
    o2["worst_lot_o2"] = per_lot_o2[worst_lot_id]
    o2["worst_face_o2"] = per_face_o2[worst_face_key]
    o2["worst_ranking_basis"] = (
        "unrounded_bonferroni_h_weq_fraction"
        if unc_method == "BONFERRONI_SIMULTANEOUS_97P5_EACH"
        else "unrounded_paired_bootstrap_h_weq_u95_fraction"
    )
    return _non_authorizing_precheck_pass(
        "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING",
        precheck_scope="NOMINAL_ASSUMPTION_DEPENDENT_BIOPHYSICS_AND_POLYMER_PRECHECK_ONLY",
        diagnostic_planar_o2=o2,
        derived_ocr_mult=round(float(ocr_abs_f / ocr_ref_f), 6),
    )


# ---------------------------------------------------------------------------
# 5. Track-2 Policy Firewall, Variant-Specific Loci & Governed HLA-C -> KIR Screen
# ---------------------------------------------------------------------------

def _validate_product_hla_context(prod_id: str, hla_c_allele: Any, hla_context: Any) -> dict[str, Any] | None:
    """Enforce governed per-product HLA & 22-allele IPD-IMGT/HLA KIR C1/C2 mapping."""
    if not isinstance(hla_c_allele, str) or not HLA_ALLELE_RE.fullmatch(hla_c_allele):
        return _fail_result("FAIL_GATE46_INVALID_ASCII_IDENTIFIER", field="hla_c_allele")
    if hla_c_allele == "HLA-C*07:02":
        return _fail_result("FAIL_GATE46_BLK06_RETIRED_ALLELE_OR_SWITCH_FORBIDDEN")
    if not isinstance(hla_context, Mapping):
        return _fail_result("HOLD_GATE46_MISSING_OR_INVALID_HLA_CONTEXT")
    if hla_context.get("policy") != PRODUCT_EXPECTED_HLA_POLICY.get(prod_id) or hla_context.get("hla_c_allele") != hla_c_allele:
        return _fail_result("FAIL_GATE46_HLA_CONTEXT_MISMATCH", product_id=prod_id)

    if prod_id in ("ISLET1_OPEN_DOPEN_V1", "D-Open-v2"):
        if set(hla_context.keys()) != {"policy", "hla_c_allele"} or hla_c_allele != "NONE_AUTOLOGOUS":
            return _fail_result("FAIL_GATE46_HLA_CONTEXT_MISMATCH", product_id=prod_id)
    elif prod_id == "ISLET1_OPEN_OHAPLO_V1":
        if (
            set(hla_context.keys()) != {"policy", "hla_c_allele", "kir_c1_c2_group", "hla_b_bw_group"}
            or hla_c_allele == "NONE_AUTOLOGOUS"
            or not ALLO_HLAC_RE.fullmatch(hla_c_allele)
            or hla_c_allele not in GOVERNED_HLAC_ALLELE_KIR_MAP
            or hla_context.get("kir_c1_c2_group") != GOVERNED_HLAC_ALLELE_KIR_MAP[hla_c_allele]
            or hla_context.get("hla_b_bw_group") not in ("Bw4", "Bw6")
        ):
            return _fail_result("FAIL_GATE46_HLA_CONTEXT_MISMATCH", product_id=prod_id)
    elif prod_id in ("ISLET1_OPEN_XOPEN_V1", "X-Open-v2"):
        if (
            set(hla_context.keys()) != {"policy", "hla_c_allele", "kir_c1_c2_group"}
            or hla_c_allele == "NONE_AUTOLOGOUS"
            or hla_c_allele not in ALLOWED_XOPEN_SP1C_ALLELES
            or hla_context.get("kir_c1_c2_group") != GOVERNED_HLAC_ALLELE_KIR_MAP[hla_c_allele]
        ):
            return _fail_result("FAIL_GATE46_HLA_CONTEXT_MISMATCH", product_id=prod_id)
    elif prod_id in DEFERRED_V2_PRODUCTS:
        if set(hla_context) != {"policy", "hla_c_allele"} or hla_c_allele != "UNRESOLVED_DEFERRED":
            return _fail_result("FAIL_GATE46_HLA_CONTEXT_MISMATCH", product_id=prod_id)
    elif prod_id in ("ISLET1_OPEN_ONULL_V1", "O-Null-v2"):
        if set(hla_context.keys()) != {"policy", "hla_c_allele"} or hla_c_allele != "HLA_CLASS_I_II_NULL":
            return _fail_result("FAIL_GATE46_HLA_CONTEXT_MISMATCH", product_id=prod_id)
    else:
        return _fail_result("FAIL_GATE46_TRACK1_COMMERCIAL_COMPONENT_FORBIDDEN")
    return None


def evaluate_track2_policy_and_hla_screen(
    spec_or_json: Mapping[str, Any] | bytes | str,
) -> dict[str, Any]:
    """Deterministic Stage-0 Track-2 policy firewall (BLK-01..07), variant-loci & HLA-C/KIR pre-check.

    Strictly non-authorizing: does NOT simulate live GATE-39/GATE-45/GATE-32 owning evaluators,
    per-family/per-jurisdiction legal FTO clearance, or wet-lab Stage-0 cohort qualification.
    """
    if isinstance(spec_or_json, (bytes, str)):
        try:
            spec: Any = strict_json_loads(spec_or_json, parse_float_decimal=True)
        except (ValueError, UnicodeDecodeError, json.JSONDecodeError, InvalidOperation) as exc:
            return _fail_result("FAIL_GATE46_DUPLICATE_OR_MALFORMED_JSON", detail=str(exc))
    else:
        spec = spec_or_json

    if not isinstance(spec, Mapping) or not _is_valid_finite_json(spec):
        return _fail_result("FAIL_GATE46_MALFORMED_OR_NONFINITE_PAYLOAD")
    unknown = _find_unknown_keys(spec, ALLOWED_POLICY_SCREEN_KEYS)
    if unknown:
        return _fail_result("FAIL_GATE46_UNSUPPORTED_OR_UNKNOWN_FIELD", unknown_fields=unknown)

    # 1. Design-A Firewall
    raw_prod = spec.get("product_id")
    raw_arm = spec.get("target_arm")
    p_norm = raw_prod.strip() if isinstance(raw_prod, str) else ""
    a_norm = raw_arm.strip().upper() if isinstance(raw_arm, str) else ""
    if p_norm in DESIGN_A_ALIASES or p_norm.upper() in DESIGN_A_ALIASES or a_norm in DESIGN_A_ALIASES or spec.get("design_a_exposed") is not False:
        return _fail_result("FAIL_GATE46_DESIGN_A_FIREWALL_VIOLATION")
    if not is_ascii_id(raw_prod) or not is_ascii_id(raw_arm):
        return _fail_result("FAIL_GATE46_INVALID_ASCII_IDENTIFIER")

    # 2. GATE-46-BLK-07: BMS Deucravacitinib / GATE-41 (all stages B-0a..B-4 & OFFGRID_GUARD_029),
    # retired Pirfenidone / GATE-40, AND strict closed canonical Track-2 fallback allowlist
    raw_drugs = spec.get("small_molecule_drugs", [])
    raw_fallbacks = spec.get("contingency_fallback_gates", [])
    if not isinstance(raw_drugs, list) or not isinstance(raw_fallbacks, list) or not all(isinstance(x, str) for x in raw_drugs) or not all(isinstance(x, str) for x in raw_fallbacks):
        return _fail_result("FAIL_GATE46_MALFORMED_OR_NONFINITE_PAYLOAD")
    drug_toks = {x.strip().lower() for x in raw_drugs}
    if (
        spec.get("uses_bms_deucravacitinib") is not False
        or "deucravacitinib" in drug_toks
        or "bms-986165" in drug_toks
        or "sotyktu" in drug_toks
        or any(_FORBIDDEN_TRACK1_BMS_FALLBACK_RE.search(fb) is not None for fb in raw_fallbacks)
    ):
        return _fail_result("FAIL_TRACK2_BMS_DEUCRAVACITINIB_FORBIDDEN")
    if (
        spec.get("uses_pirfenidone_coating") is not False
        or "pirfenidone" in drug_toks
        or len(drug_toks) > 0
        or any(_FORBIDDEN_RETIRED_PIRFENIDONE_FALLBACK_RE.search(fb) is not None for fb in raw_fallbacks)
    ):
        return _fail_result("FAIL_GATE46_RETIRED_DRUG_COATING_FORBIDDEN")
    disallowed_fbs = [fb for fb in raw_fallbacks if fb not in ALLOWED_TRACK2_CONTINGENCY_FALLBACKS]
    if disallowed_fbs:
        return _fail_result(
            "FAIL_GATE46_UNRECOGNIZED_OR_FORBIDDEN_FALLBACK_GATE",
            disallowed_fallbacks=disallowed_fbs,
        )

    # 3. Canonical Track-2 product, arm, bank_origin, route, gate_source, construct -> edited_loci binding
    if raw_prod not in ALLOWED_TRACK2_PRODUCTS:
        return _fail_result("FAIL_GATE46_TRACK1_COMMERCIAL_COMPONENT_FORBIDDEN")
    route = spec.get("route")
    if not isinstance(route, str) or route not in ALLOWED_TRACK2_ROUTES:
        return _fail_result("FAIL_GATE46_INVALID_TRACK2_ROUTE")
    gate_source = spec.get("gate_source")
    if not isinstance(gate_source, str) or gate_source not in ALLOWED_GATE46_SOURCES:
        return _fail_result("FAIL_GATE46_INCOMPATIBLE_GATE_PRODUCT_ROUTE")
    if gate_source not in PRODUCT_ROUTE_ALLOWED_GATE_SOURCES.get((raw_prod, route), frozenset()):
        return _fail_result("FAIL_GATE46_INCOMPATIBLE_GATE_PRODUCT_ROUTE")
    if raw_arm not in PRODUCT_ALLOWED_TARGET_ARMS[raw_prod]:
        return _fail_result("FAIL_GATE46_TRACK1_COMMERCIAL_COMPONENT_FORBIDDEN")

    bank_origin = spec.get("bank_origin")
    if not isinstance(bank_origin, str) or bank_origin not in ALLOWED_BANK_ORIGINS:
        return _fail_result("FAIL_GATE46_BANK_ORIGIN_MISMATCH")
    if bank_origin != PRODUCT_EXPECTED_BANK_ORIGIN[raw_prod]:
        return _fail_result("FAIL_GATE46_BANK_ORIGIN_MISMATCH")

    construct_id = spec.get("construct_id")
    if not isinstance(construct_id, str) or construct_id not in PRODUCT_ALLOWED_CONSTRUCT_IDS[raw_prod]:
        return _fail_result("FAIL_GATE46_CONSTRUCT_VARIANT_LOCI_MISMATCH")
    edited_loci = spec.get("edited_loci")
    if not isinstance(edited_loci, list) or edited_loci != list(CONSTRUCT_CANONICAL_EDITED_LOCI[construct_id]):
        return _fail_result("FAIL_GATE46_CONSTRUCT_VARIANT_LOCI_MISMATCH", construct_id=construct_id)

    # 4. Strict typed boolean policy flags + GATE-46-BLK-01..07
    bool_flags = (
        "cuff_uses_hic_purification",
        "uses_huegfrt_or_igg1_adcc_switch",
        "uses_htmpk_f105y",
        "uses_tmtd_alginate_spheres",
        "ccl22_activated",
        "ccl22_counsel_clearance_verified",
        "uses_sec287c_for_product_exemption",
        "stacks_iip0064_on_coated_or_shield",
        "claims_ohaplo_global_equity_without_dopen_or_kir",
        "dual_switch_qualified",
    )
    for bf in bool_flags:
        if not is_strict_bool(spec.get(bf)):
            return _fail_result("HOLD_GATE46_MALFORMED_POLICY_FLAGS", malformed_flag=bf)

    cuff_construct = spec.get("cuff_scr1_construct")
    cuff_id = spec.get("cuff_id")
    if (isinstance(cuff_construct, str) and cuff_construct in ("sCR1_v2", "CSL040")) or spec["cuff_uses_hic_purification"] is True:
        return _fail_result("FAIL_GATE46_BLK01_CSL040_OR_HIC_FORBIDDEN")
    if not isinstance(cuff_construct, str) or cuff_construct not in ALLOWED_TRACK2_CUFF_CONSTRUCTS:
        return _fail_result("HOLD_GATE46_UNKNOWN_CUFF_CONSTRUCT")
    if not isinstance(cuff_id, str) or cuff_id != CUFF_CONSTRUCT_TO_CUFF_ID[cuff_construct]:
        return _fail_result("FAIL_GATE46_CUFF_OR_ARTICLE_SELECTION_MISMATCH")
    if spec["uses_huegfrt_or_igg1_adcc_switch"]:
        return _fail_result("FAIL_GATE46_BLK02_SERPINB9_ADCC_ANTAGONISM_FORBIDDEN")
    h2_f = _to_exact_fraction(spec.get("ohaplo_claimed_zero_is_h2", Decimal("0.45")))
    if h2_f is None or not (Fraction(0, 1) <= h2_f <= Fraction(1, 1)):
        return _fail_result("FAIL_GATE46_MALFORMED_OR_NONFINITE_PAYLOAD")
    if spec["claims_ohaplo_global_equity_without_dopen_or_kir"] or h2_f > Fraction(55, 100):
        return _fail_result("FAIL_GATE46_BLK03_OHAPLO_OVERCLAIM_FORBIDDEN")
    if spec["uses_sec287c_for_product_exemption"] or spec["stacks_iip0064_on_coated_or_shield"]:
        return _fail_result("FAIL_GATE46_BLK05_SEC287C_OR_IIP0064_STACK_FORBIDDEN")
    if spec["uses_htmpk_f105y"]:
        return _fail_result("FAIL_GATE46_BLK06_RETIRED_ALLELE_OR_SWITCH_FORBIDDEN")
    if spec["uses_tmtd_alginate_spheres"]:
        return _fail_result("FAIL_GATE46_BLK07_GY040_TMTD_SPHERES_FORBIDDEN")
    if spec["ccl22_activated"]:
        if not spec["ccl22_counsel_clearance_verified"]:
            return _fail_result(
                "HOLD_GATE46_CCL22_COUNSEL_CLEARANCE_REQUIRED",
                counsel_clearance_provenance_verified=False,
            )
        # Bare boolean declaration cannot authenticate external Pitt CCL22 counsel clearance offline
        return _fail_result(
            "HOLD_CCL22_ACTIVE_COUNSEL_EVIDENCE_REQUIRED",
            counsel_clearance_provenance_verified=False,
            reason="active_ccl22_declaration_requires_authenticated_post_counsel_gate46_fto_legal_evidence",
        )
    # The Class-0 frontier is separately versioned. Neither it nor a bare
    # boolean can attest the WS7 companion declaration.
    regimen = spec.get("companion_regimen")
    if regimen == FORBIDDEN_SHIELD:
        return _fail_result("FAIL_GATE46_SHIELD_V3_WAVE2_FORBIDDEN")
    if regimen == CLASS0:
        return _fail_result("FAIL_GATE46_CLASS0_MODEL_MISMATCH")
    if regimen != OPEN_WEIGHTS_V13:
        return _fail_result("FAIL_GATE46_MISSING_OR_INVALID_COMPANION_REGIMEN")
    if raw_prod in WS7_V2_IDENTITY:
        if spec.get("inherited_identity") != _inherited_identity(raw_prod):
            return _fail_result("FAIL_GATE46_V2_INHERITED_IDENTITY_MISMATCH")
    elif "inherited_identity" in spec:
        return _fail_result("FAIL_GATE46_V2_INHERITED_IDENTITY_MISMATCH")

    # 5. Governed HLA-C -> KIR C1/C2 check
    hla_err = _validate_product_hla_context(raw_prod, spec.get("hla_c_allele"), spec.get("hla_context"))
    if hla_err is not None:
        return hla_err

    if raw_prod in DEFERRED_V2_PRODUCTS:
        return _fail_result(
            "HOLD_GATE46_DEFERRED_V2_IDENTITY",
            product_id=raw_prod, route=route, additional_credit_pp=0.0,
            unresolved_inheritance=raw_prod == "Arm-Z-Open-EP",
        )

    # 6. Allogeneic Route 4 hard-hold (Stage-0 dual-switch prerequisite; never cleared offline)
    if route in ("R4", "R4-Open") and bank_origin in ("allogeneic_hiPSC", "allogeneic_EnSC"):
        return _fail_result("HOLD_R4_ALLO_AWAITING_PATENT_CLEAN_SMALL_MOLECULE_2ND_SWITCH")

    return _non_authorizing_precheck_pass(
        "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING",
        precheck_scope="POLICY_FIREWALL_CONSTRUCT_VARIANT_AND_HLA_KIR_PRECHECK_ONLY",
        deferred_binding_gates=[
            "LIVE_GATE39_VERIFY_IIP0060",
            "DEFERRED_GATE39_TRACK2_PRODUCT_AND_CUFF_REGISTRATION_AMENDMENT",
            "LIVE_GATE45_GATE32_VERIFY_IIP0068_AND_IIP0050",
            "POST_COUNSEL_GATE46_FTO_LEGAL_PER_FAMILY_PER_JURISDICTION",
            "POST_DATA_STAGE0_LOT_AND_COHORT_QUALIFICATION",
        ],
    )


# ---------------------------------------------------------------------------
# 6. Exact Normalized Full-Match Markdown Table, Docket & Hygiene Auditors
# ---------------------------------------------------------------------------

def _extract_section(md_text: str, start_heading: str, next_heading_prefix: str) -> str:
    idx = md_text.find(start_heading)
    require(idx >= 0, f"Section heading not found: {start_heading!r}")
    tail = md_text[idx + len(start_heading):]
    m = re.search(rf"\n{re.escape(next_heading_prefix)}", tail)
    return tail[:m.start()] if m else tail


def _parse_md_table_rows(section_text: str) -> list[list[str]]:
    rows: list[list[str]] = []
    for line in section_text.splitlines():
        s = line.strip()
        if not s.startswith("|") or not s.endswith("|"):
            continue
        cells = [c.strip() for c in s[1:-1].split("|")]
        if all(re.fullmatch(r":?-{2,}:?", c.replace(" ", "")) for c in cells):
            continue
        rows.append(cells)
    return rows


def _norm_cell(cell_text: str) -> str:
    return " ".join(cell_text.replace("`", "").replace("*", "").split())


def _extract_signed_pct_values(cell_text: str) -> list[str]:
    return re.findall(r"(?<![A-Za-z0-9.])([+-]?\d+\.\d+%)", _norm_cell(cell_text))


def _extract_signed_numbers(cell_text: str) -> list[str]:
    return re.findall(r"(?<![A-Za-z0-9.])([+-]?\d+\.\d+)", _norm_cell(cell_text))


def _parse_mod_lock_pair(cell_text: str, label: str) -> tuple[str, str]:
    parts = cell_text.split("/")
    require(len(parts) == 2, f"Expected 'Mod / Lock' pair in {label}: {cell_text!r}")
    left, right = _extract_signed_pct_values(parts[0]), _extract_signed_pct_values(parts[1])
    require(len(left) == 1 and len(right) == 1, f"Malformed Mod/Lock values in {label}: {cell_text!r}")
    return left[0], right[0]


def parse_and_verify_track2_table(iip_text: str, track2_math: Mapping[str, Any]) -> None:
    sec52 = _extract_section(iip_text, "### 5.2 Track-2 Exact `2^(4n)` Computational Scenarios", "## 6.")
    rows = _parse_md_table_rows(sec52)
    require(len(rows) == 16, f"Expected 1 header + 15 scenario rows in IIP-0069 §5.2 table, got {len(rows)}")
    header = [_norm_cell(c) for c in rows[0]]
    expected_headers = [
        "Track-2 Conditional Scenario (Prospective Low-IP Target; Pending Counsel & Licenses)",
        "phi_inc=0.50 Mod / Lock",
        "phi_inc=0.25 Mod / Lock",
        "phi_inc=0.75 Mod / Lock",
        "phi=0.50 Strassen [Min, Max]",
        "Conditional Modeled Patient-Outcome Blend (phi_inc=0.50)",
    ]
    require(header == expected_headers, f"IIP-0069 §5.2 header mismatch: {header!r}")

    expected_labels: Mapping[str, str] = {
        "T2A-1": "T2A-1: D-Open Only (PD-L1-free)",
        "T2A-2": "T2A-2: D-Open + O-Haplo (PD-L1-free)",
        "T2A-3": "T2A-3: D-Open + Acad Salk PD-L1",
        "T2A-4": "T2A-4: D+Salk + O-Haplo+Salk",
        "T2B-1": "T2B-1: D + O + X-Open (PD-L1-free)",
        "T2B-2": "T2B-2: D + O + X-Open (+Salk PD-L1)",
        "T2C-1": "T2C-1: Post-2033 D + O-Null (PD-L1-free, no-X, FTO-13-free)",
        "T2C-2-noX-noFTO13": "T2C-2-noX-noFTO13: Post-2033 D+Salk + O-Null (O-Null PD-L1-free, R3P, no-X, FTO-13-excl)",
        "T2C-2-noFTO13": "T2C-2-noFTO13: Post-2033 D+Salk + X+Salk + O-Null (O-Null PD-L1-free, R3P, X-eligible, FTO-13-excl)",
        "T2C-2-noX": "T2C-2-noX: Post-2033 D + O-Null (+Salk incl. O-Null, R3P, no-X, pending FTO-13)",
        "T2C-2": "T2C-2: Post-2033 D+X+O-Null (+Salk incl. O-Null, R3P, X-eligible, pending FTO-13)",
        "T2C-3-noX-noFTO13": "T2C-3-noX-noFTO13: Post-2035 D+Salk + O-Null (O-Null PD-L1-free, +R4, no-X, FTO-13-excl)",
        "T2C-3-noFTO13": "T2C-3-noFTO13: Post-2035 D+Salk + X+Salk + O-Null (O-Null PD-L1-free, +R4, X-eligible, FTO-13-excl)",
        "T2C-3-noX": "T2C-3-noX: Post-2035 D + O-Null (+Salk incl. O-Null +R4, no-X, pending FTO-13)",
        "T2C-3": "T2C-3: Post-2035 D+X+O-Null (+Salk incl. O-Null +R4, X-eligible, pending FTO-13)",
    }
    anc = track2_math["ancestry_patient_cure"]
    display = track2_math["display_2dp"]
    gains = anc["T2A-2_gain_by_ancestry_pp"].values()
    gain_text = f"Adds `+{min(gains):.2f}–{max(gains):.2f} pp` in `T2A-2`"
    require(gain_text in iip_text, "T2A-2 regional gain range mismatch")
    fto_d = anc["fto_13_b2m_pdl1_sensitivity"]["paired_deltas_phi_0p50"]
    expected_col5: Mapping[str, str] = {
        "T2A-1": f"{display['T2A-1']['phi_0p50']['modular']} ALL ancestries (ancestry-invariant modeled eligibility; no-X, conditional)",
        "T2A-2": f"UK {anc['T2A-2_by_ancestry_pct']['UK']:.2f}%, JP {anc['T2A-2_by_ancestry_pct']['JP']:.2f}%, US {anc['T2A-2_by_ancestry_pct']['US']:.2f}%, AA {anc['T2A-2_by_ancestry_pct']['AA']:.2f}%",
        "T2A-3": f"{display['T2A-3']['phi_0p50']['modular']} ALL ancestries (+6.44 pp; pending Salk/counsel)",
        "T2A-4": f"UK {anc['T2A-4_by_ancestry_pct']['UK']:.2f}%, JP {anc['T2A-4_by_ancestry_pct']['JP']:.2f}%, US {anc['T2A-4_by_ancestry_pct']['US']:.2f}%, AA {anc['T2A-4_by_ancestry_pct']['AA']:.2f}%",
        "T2B-1": (
            f"D+X {anc['T2B-1_DX_matched_pct']:.2f}% / US overlap "
            f"{anc['T2B-1_US_overlap_sensitivity_fO0p13_fX0p90']['complete_nesting_pct']:.4f}%–"
            f"{anc['T2B-1_US_overlap_sensitivity_fO0p13_fX0p90']['minimum_frechet_overlap_pct']:.4f}% / "
            f"Unmatched {display['T2A-1']['phi_0p50']['modular']}"
        ),
        "T2B-2": (
            f"D+X {anc['T2B-2_DX_matched_pct']:.2f}% / US overlap "
            f"{anc['T2B-2_US_overlap_sensitivity_fO0p13_fX0p90']['complete_nesting_pct']:.4f}%–"
            f"{anc['T2B-2_US_overlap_sensitivity_fO0p13_fX0p90']['minimum_frechet_overlap_pct']:.4f}% / "
            f"Unmatched {display['T2A-3']['phi_0p50']['modular']}"
        ),
        "T2C-1": f"{display['T2C-1']['phi_0p50']['modular']} ALL ancestries (no-X universal; zero FTO-13 B2M+PD-L1 use; pending post-2033 counsel)",
        "T2C-2-noX-noFTO13": f"no-X universal {track2_math['scenarios']['T2C-2-noX-noFTO13']['phi_0p50']['modular_pct']:.4f}% ALL ancestries ({fto_d['T2C-2-noX']['delta_pp']:.4f} pp vs +PD-L1 O-Null; zero FTO-13 B2M+PD-L1 use; pending Salk/counsel)",
        "T2C-2-noFTO13": f"Conditional X-eligible {track2_math['scenarios']['T2C-2-noFTO13']['phi_0p50']['modular_pct']:.4f}% / no-X {track2_math['scenarios']['T2C-2-noX-noFTO13']['phi_0p50']['modular_pct']:.4f}% ({fto_d['T2C-2']['delta_pp']:.4f} pp vs +PD-L1 O-Null; zero FTO-13 B2M+PD-L1 use; pending Salk/Kyoto/counsel)",
        "T2C-2-noX": f"no-X universal {track2_math['scenarios']['T2C-2-noX']['phi_0p50']['modular_pct']:.4f}% ALL ancestries (pending Salk & FTO-13 B2M+PD-L1 counsel/expiry)",
        "T2C-2": f"Conditional X-eligible {track2_math['scenarios']['T2C-2']['phi_0p50']['modular_pct']:.4f}% / no-X {track2_math['scenarios']['T2C-2-noX']['phi_0p50']['modular_pct']:.4f}% (pending Salk/Kyoto & FTO-13 B2M+PD-L1 counsel/expiry)",
        "T2C-3-noX-noFTO13": f"no-X universal {track2_math['scenarios']['T2C-3-noX-noFTO13']['phi_0p50']['modular_pct']:.4f}% ALL ancestries ({fto_d['T2C-3-noX']['delta_pp']:.4f} pp vs +PD-L1 O-Null; zero FTO-13 B2M+PD-L1 use; pending Salk/R4 dual-switch/counsel)",
        "T2C-3-noFTO13": f"Conditional X-eligible {track2_math['scenarios']['T2C-3-noFTO13']['phi_0p50']['modular_pct']:.4f}% / no-X {track2_math['scenarios']['T2C-3-noX-noFTO13']['phi_0p50']['modular_pct']:.4f}% ({fto_d['T2C-3']['delta_pp']:.4f} pp vs +PD-L1 O-Null; zero FTO-13 B2M+PD-L1 use; pending Salk/Kyoto/R4 dual-switch/counsel)",
        "T2C-3-noX": f"no-X universal {track2_math['scenarios']['T2C-3-noX']['phi_0p50']['modular_pct']:.4f}% ALL ancestries (pending Salk/R4 dual-switch & FTO-13 B2M+PD-L1 counsel/expiry)",
        "T2C-3": f"Conditional X-eligible {track2_math['scenarios']['T2C-3']['phi_0p50']['modular_pct']:.4f}% / no-X {track2_math['scenarios']['T2C-3-noX']['phi_0p50']['modular_pct']:.4f}% (pending Salk/Kyoto/R4 dual-switch & FTO-13 B2M+PD-L1 counsel/expiry)",
    }

    seen_codes: list[str] = []
    for cells in rows[1:]:
        require(len(cells) == 6, f"Malformed Track-2 row: {cells}")
        scen_norm = _norm_cell(cells[0])
        m_code = re.match(r"\A(T2[ABC]-\d(?:-noX)?(?:-noFTO13)?):", scen_norm)
        require(m_code is not None, f"Malformed scenario prefix: {scen_norm!r}")
        code = m_code.group(1)
        require(code not in seen_codes, f"Duplicate scenario_id {code}")
        seen_codes.append(code)
        require(scen_norm == expected_labels[code], f"Scenario label mismatch in {code}: {scen_norm!r}")
        sc = display[code]
        for idx_col, phi_key in ((1, "phi_0p50"), (2, "phi_0p25"), (3, "phi_0p75")):
            mod_s, lock_s = _parse_mod_lock_pair(cells[idx_col], f"({code}, {phi_key})")
            require(mod_s == sc[phi_key]["modular"] and lock_s == sc[phi_key]["locked"], f"Cell ({code}, {phi_key}) mismatch")
        exp_st = f"[{sc['phi_0p50']['strassen_min']}, {sc['phi_0p50']['strassen_max']}]"
        require(_norm_cell(cells[4]) == exp_st, f"Cell ({code}, Strassen) mismatch")
        require(_norm_cell(cells[5]) == expected_col5[code], f"Cell ({code}, outcome) mismatch: {_norm_cell(cells[5])!r}")
    require(seen_codes == list(expected_labels.keys()), f"Scenario ordering mismatch: {seen_codes}")


def parse_and_verify_brush_table(gate_text: str, brush_bio: Mapping[str, Any]) -> None:
    sec22 = _extract_section(gate_text, "### 2.2 Exact Fickian O2-Transport Reference Table", "## 3.")
    rows = _parse_md_table_rows(sec22)
    require(len(rows) == 8, f"Expected 1 header + 7 rows in GATE-46 §2.2, got {len(rows)}")
    expected_headers = [
        "Operating Point / Comparator",
        "Hydrated h_U975 (um)",
        "Effective Relative Permeability P_L975 / Pw",
        "Water-Equiv h_weq (um)",
        "Diagnostic Baseline dP_O2 (mmHg)",
        "Above-Cap Stress Only / Whole-Prep dP_O2 (mmHg)",
        "GATE-46 & Gate A-0b Disposition",
    ]
    require([_norm_cell(c) for c in rows[0]] == expected_headers, "GATE-46 §2.2 header mismatch")
    expected_specs: list[tuple[str, str, str]] = [
        ("nominal_3p00um_0p80Pw", "Nominal Linear Brush Target (pCBMA/pSBMA, ~88% H2O)", "DIAGNOSTIC PASS (h <= 3.50, h_weq <= 4.67 <= 5.00, baseline dP <= 0.65; binding measured coated pO2 >= 15.0 mmHg required)"),
        ("max_spec_3p50um_0p80Pw", "Max Thickness @ P_L975 = 0.80 Pw", "DIAGNOSTIC PASS baseline <= 0.65 (binding measured coated whole-stack pO2 >= 15.0 mmHg governs at 1.097x/whole-prep)"),
        ("conservative_cap_3p44um_0p75Pw", "Rounded 2-Dec Display Target Clearing <= 0.65 mmHg @ Conservative 0.75 Pw", "DIAGNOSTIC PASS baseline <= 0.65 (3.44 um is a rounded 2-decimal conservative display target; exact analytical conjunction ceiling enforced at P_L975 = 0.75 Pw is h_U975 <= 3.44419298556... um [Fraction 272415/79094], h_weq <= 4.59225731408... um)"),
        ("conservative_stress_3p50um_0p75Pw", "Boundary Stress (3.50 um @ Conservative 0.75 Pw)", "FAIL baseline dP_O2 > 0.65 mmHg (passes h_weq <= 4.67 only; triggers thinning below exact 3.44419298556... um ceiling [rounded 2-decimal display target <= 3.44 um])"),
        ("rejected_5p00um_0p75Pw", "Rejected Comparator: 5.0 um Film (0.75 Pw)", "FAIL (breaches h <= 3.50, h_weq <= 4.67, Gate A-0b <= 5.00, dP <= 0.65)"),
        ("retired_pirfenidone_10p0um_0p40Pw", "Retired Comparator: 10.0 um Pirfenidone PLGA (0.40 Pw)", "RETIRED (IIP-0072) (6.67x worse O2 barrier than nominal brush)"),
        ("unmitigated_fbr_100p0um_0p30Pw", "Unmitigated FBR: 100.0 um Collagen Capsule (0.30 Pw)", "HYPOXIC COLLAPSE (88.9x worse than nominal brush)"),
    ]
    for row_cells, (key, req_label, req_disp) in zip(rows[1:], expected_specs):
        require(len(row_cells) == 7 and _norm_cell(row_cells[0]) == req_label, f"GATE-46 §2.2 row label mismatch: {key}")
        pt = brush_bio["operating_points"][key]
        require(_extract_signed_numbers(row_cells[1]) == [f"{pt['h_um']:.2f}"], f"GATE-46 §2.2 ({key}, h) mismatch")
        require(_extract_signed_numbers(row_cells[2]) == [f"{pt['effective_relative_permeability_p_over_pw']:.2f}"], f"GATE-46 §2.2 ({key}, P) mismatch")
        require(_extract_signed_numbers(row_cells[3]) == [f"{pt['h_weq_um']:.4f}"], f"GATE-46 §2.2 ({key}, h_weq) mismatch")
        require(_extract_signed_numbers(row_cells[4]) == [f"{pt['dp_o2_mmhg']:.4f}"], f"GATE-46 §2.2 ({key}, dP) mismatch")
        wc = row_cells[5].split("/")
        require(len(wc) == 2 and _extract_signed_numbers(wc[0]) == [f"{pt['dp_o2_above_cap_stress_only_mmhg']:.4f}"] and _extract_signed_numbers(wc[1]) == [f"{pt['dp_o2_whole_prep_mmhg']:.4f}"], f"GATE-46 §2.2 ({key}, worst) mismatch")
        require(_norm_cell(row_cells[6]) == req_disp, f"GATE-46 §2.2 ({key}) disposition mismatch")


EXPECTED_PROVISIONAL_DOCKET_DISPOSITIONS: Mapping[str, str] = {
    "FTO-01": "PROVISIONAL: DESIGN-AROUND PROPOSED (PENDING COUNSEL)",
    "FTO-02": "PROVISIONAL: DESIGN-AROUND PROPOSED (PENDING COUNSEL)",
    "FTO-03": "PROVISIONAL: PHASE-A BOLAR CANDIDATE / POST-EXPIRY TARGET (PENDING COUNSEL)",
    "FTO-04": "PROVISIONAL: ZERO COMPONENT USE DECLARED (PENDING COUNSEL)",
    "FTO-05": "PROVISIONAL: ZERO COMPONENT USE DECLARED (PENDING COUNSEL)",
    "FTO-06": "PROVISIONAL: ZERO COMPONENT USE DECLARED (PENDING COUNSEL)",
    "FTO-07": "PROVISIONAL: PHASE-A BOLAR CANDIDATE / POST-EXPIRY TARGET (PENDING COUNSEL)",
    "FTO-08": "PROVISIONAL: PHASE-A BOLAR CANDIDATE / POST-DEC-2033 TARGET (PENDING COUNSEL)",
    "FTO-09": "PROVISIONAL: DESIGN-AROUND PROPOSED (PENDING COUNSEL)",
    "FTO-10": "PROVISIONAL: ACADEMIC NON-EXCL / POST-2034 TARGET (PENDING COUNSEL)",
    "FTO-11": "PROVISIONAL: PHASE-B POST-EXPIRY TARGET / LatA & ZM447439 DROPPED (PENDING COUNSEL)",
    "FTO-12": "PROVISIONAL: DESIGN-AROUND PROPOSED (PENDING COUNSEL)",
    "FTO-13": "PROVISIONAL: ZERO USE IN 2A/2B & PD-L1-FREE O-Null; CONDITIONAL FTO-13 DEPENDENCY ON +PD-L1 O-Null / PRIOR-ART WATCH (PENDING COUNSEL)",
    "FTO-14": "PROVISIONAL: OPTIONAL ACADEMIC / POST-EXPIRY TARGET (EP 2032/2033 BASE VS US PENDING COUNSEL)",
    "FTO-15": "PROVISIONAL: DESIGN-AROUND PROPOSED (PENDING COUNSEL)",
}


EXPECTED_DOCKET_ROW_BINDINGS: Mapping[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "FTO-01": (("US 11,814,526 B2", "US 11,525,069 B2", "US 12,116,498 B2"), ("University of Iowa Research Foundation", "Guymon", "Hansen", "ZwiCoat", "NOT", "Shaoyi Jiang")),
    "FTO-02": (("US 12,559,867",), ("Cornell University", "Minglin Ma")),
    "FTO-03": (("US 10,272,180 B2",), ("University of Washington", "Shaoyi Jiang")),
    "FTO-04": (("US 10,449,151 B2", "US 10,765,634 B2", "WO2025207562A1", "US 12,178,849 B2", "US 12,397,041"), ("University of Pittsburgh", "Steven Little", "MIT", "University of Virginia Patent Foundation", "CCR8", "CCL22", "Ri.MED", "VIP")),
    "FTO-05": (("US 10,898,443 B2", "US 12,097,307 B2"), ("MIT + Boston Children's Hospital", "TMTD")),
    "FTO-06": (("US 10,000,480", "US 11,021,475", "RE47,929", "US 12,734,169", "US 12,751,948", "US 12,521,390"), ("Bristol Myers Squibb", "Deucravacitinib")),
    "FTO-07": (("US 8,048,999", "US 8,058,065"), ("Kyoto University", "Shinya Yamanaka")),
    "FTO-08": (("US 10,266,850", "US 8,697,359", "US 10,731,181 B2", "EP3138910", "OpenCRISPR-1"), ("CVC", "Broad Institute", "MilliporeSigma", "Profluent Bio")),
    "FTO-09": (("WO2021226151A2", "US 2024/0117383 A1", "WO2021146627A1", "WO2016141480A1", "US 2018/0044686 A1", "US 2022/0325289 A1"), ("Editas / BlueRock", "Sana", "Mount Sinai Hospital", "Sinai Health System", "PanCELLa / Pluristyx", "licensee")),
    "FTO-10": (("US 6,187,757", "US 9,089,520", "US 9,393,292", "US 9,434,935", "US 9,913,882", "RapaCasp9"), ("MD Anderson Cancer Center", "UCL")),
    "FTO-11": (("US 10,253,298 B2", "WO2017222879A1", "EP3472303B1", "US 10,633,635 B2", "US 11,952,591 B2", "WO2022026932A2", "US 12,006,516 B2", "WO2019222487A1"), ("Harvard College", "Janssen Biotech", "Vertex Pharmaceuticals", "Washington Univ. St. Louis", "University of Washington")),
    "FTO-12": (("WO2019/218009", "WO2023/240322", "PCT/AU2023/050538", "US 5,256,770", "WO2020/112018", "WO2021/145807"), ("CSL Behring", "iCoat Medical")),
    "FTO-13": (("WO2018132783A1", "US 11,162,079", "US 12,221,622", "US 12,492,382", "US 12,779,035", "WO2020049535A1", "US 10,724,052 B2", "WO2021044377A1", "US 12,427,170 B2", "US 10,968,426 B2", "US 2024/0010988 A1"), ("Sana/UCSF", "CRISPR Therapeutics AG", "ViaCyte collaboration only")),
    "FTO-14": (("WO2020077204A1", "US 12,637,662 B2", "WO2019/160077", "WO2012145384A1", "EP2699593B2", "US 11,813,318 B2", "WO2013158292A1", "EP2838548B1", "US 12,636,354 B2", "WO2013/142362A1", "US 9,540,626 B2", "WO2013163739A1"), ("Salk Institute", "Kyoto/CiRA", "Univ. of Washington", "Trustees of the University of Pennsylvania", "Ulm", "UHN")),
    "FTO-15": (("US 9,526,880", "US 12,310,830", "WO2018155692"), ("ViaCyte/Vertex", "W.L. Gore & Associates + ViaCyte", "Chugai Pharmaceutical")),
}

# These are published term projections and docket qualifications, not legal conclusions.
DOCKET_TERM_MARKERS = {
    "FTO-01": ("2037-06-24", "2040-04-06"),
    "FTO-07": ("2031-12-06", "approval-specific"),
    "FTO-09": ("15/556,146", "17/825,784", "grant checks"),
    "FTO-10": ("Jun 4, 2034", "2035-02-15"),
    "FTO-11": ("EP3472303B1 2037-06-14", "US 10,633,635 B2 2037-07-11",
               "US 11,952,591 B2 2039-05-31", "Vertex US 12,006,516 B2 2041-07-30",
               "2018-05-16", "2019-05-16", "2039-05-16"),
    "FTO-12": ("UNRESOLVED_PENDING_PRIMARY_REFERENCE_AND_COUNSEL",),
    "FTO-13": ("2039-09-06", "2040-09-04", "2041-03-17", "terminal disclaimer"),
    "FTO-14": ("EP2699593B2 2032-04-18", "EP2838548B1 2033-03-15",
               "US 11,813,318 B2 2035-05-09", "US 12,636,354 B2 2036-08-28",
               "terminal disclaimer", "2039-10-11", "2041-12-13"),
    "FTO-15": ("2034-04-25", "2042-04-24"),
}

_CANONICAL_PATENT_TOKEN_RE = re.compile(
    r"(?<![A-Za-z0-9])("
    r"US\s+\d{1,2},\d{3},\d{3}(?:\s+[AB]\d)?|"
    r"US\s+\d{4}/\d{7}\s+[AB]\d|"
    r"RE\d{2},\d{3}|"
    r"WO\d{4}/\d{6}(?:[AB]\d)?|"
    r"WO\d{10}(?:[AB]\d)?|"
    r"EP\d{7}(?:[AB]\d)?|"
    r"PCT/[A-Z]{2}\d{4}/\d{6}|"
    r"OpenCRISPR-1|"
    r"RapaCasp9"
    r")(?![A-Za-z0-9])"
)
_ANY_PATENT_LIKE_TOKEN_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:"
    r"US\s+\d[\d,/]*\d(?:\s+[AB]\d)?|"
    r"RE\d[\d,]*\d|"
    r"WO\d[\d/A-Za-z]*|"
    r"EP\d[\dA-Za-z]*|"
    r"PCT/[A-Z]{2}\d[\d/]*\d"
    r")(?![A-Za-z0-9])"
)


def _extract_canonical_patent_tokens(cell_text: str) -> tuple[set[str], set[str]]:
    """Extract complete boundary-checked canonical patent tokens and any patent-like strings."""
    canon = {" ".join(tok.split()) for tok in _CANONICAL_PATENT_TOKEN_RE.findall(cell_text)}
    all_like = {" ".join(tok.split()) for tok in _ANY_PATENT_LIKE_TOKEN_RE.findall(cell_text)}
    return canon, all_like


_AFFIRMATIVE_TRACK2_DRUG_RE_1 = re.compile(
    r"\b(?:Track\s*2|R3P-Open|D-Open|O-Haplo|X-Open|O-Null|GATE-46)\b"
    r"[^.\n;]{0,120}(?<!\bnever\s)(?<!\bnot\s)(?<!\bzero\s)(?<!\bno\s)"
    r"\b(?:uses?|uses\s+a|adopts?|includes?|including|with|permits?|allows?|re-?admits?|authorizes?|activates?|retains?|coats?\s+with|elutes?|deploys?)\b"
    r"[^.\n;]{0,80}\b(?:pirfenidone|deucravacitinib|GATE-40|GATE-41)\b",
    re.IGNORECASE,
)
_AFFIRMATIVE_TRACK2_DRUG_RE_2 = re.compile(
    r"\b(?:pirfenidone|deucravacitinib)\b[^.\n;]{0,80}"
    r"(?<!\bnever\s)(?<!\bnot\s)(?<!\bno\s)(?<!\bzero\s)"
    r"\b(?:(?:is|are)\s+(?:used|permitted|allowed|re-?admitted|authorized|active|retained|optional|approved|available|enabled|acceptable)|"
    r"remains?\s+(?:permitted|allowed|authorized|active|retained|optional|available|acceptable)|"
    r"(?:may|can)\s+be\s+(?:used|permitted|allowed|re-?admitted|authorized|retained|activated|applied|deployed)|"
    r"coats?\s+R3P-Open|elutes?\s+from\s+R3P-Open)\b",
    re.IGNORECASE,
)
_AFFIRMATIVE_TRACK2_DRUG_RE_3 = re.compile(
    r"(?:\b(?:pirfenidone|deucravacitinib)\b[^.\n;]{0,50}"
    r"(?<!\bnever\s)(?<!\bnot\s)(?<!\bno\s)(?<!\bzero\s)"
    r"\b(?:permitted|allowed|optional|re-?admitted|authorized|approved|available|acceptable|backup|fallback|option|contingency)\b"
    r"[^.\n;]{0,60}\b(?:on|for|in|under)\s+(?:Track\s*2|R3P-Open|D-Open|O-Haplo|X-Open|O-Null|GATE-46)\b|"
    r"\b(?:Track\s*2|R3P-Open|GATE-46)\b[^.\n;]{0,40}\b(?:fallback|backup|option|contingency|coating|coatings)\s*[:\-–—]\s*"
    r"[^.\n;]{0,40}\b(?:pirfenidone|deucravacitinib)\b)",
    re.IGNORECASE,
)


def _check_normative_drug_exclusions(doc_name: str, txt: str) -> None:
    """Pattern-based heuristic lint catching affirmative and elliptical pirfenidone/deucravacitinib admissions."""
    for raw_line in txt.splitlines():
        norm_line = _norm_cell(raw_line)
        if not re.search(r"pirfenidone|deucravacitinib", norm_line, re.IGNORECASE):
            continue
        for sent in re.split(r"(?<=[.!?;])\s+", norm_line):
            if not re.search(r"pirfenidone|deucravacitinib", sent, re.IGNORECASE):
                continue
            require(
                _AFFIRMATIVE_TRACK2_DRUG_RE_1.search(sent) is None,
                f"Pattern-based drug-exclusion lint caught Track-2 affirmative sentence in {doc_name}: {sent!r}",
            )
            require(
                _AFFIRMATIVE_TRACK2_DRUG_RE_2.search(sent) is None,
                f"Pattern-based drug-exclusion lint caught re-admission sentence in {doc_name}: {sent!r}",
            )
            require(
                _AFFIRMATIVE_TRACK2_DRUG_RE_3.search(sent) is None,
                f"Pattern-based drug-exclusion lint caught elliptical admission sentence in {doc_name}: {sent!r}",
            )


def parse_and_verify_docket_table(gate_text: str) -> None:
    sec3 = _extract_section(gate_text, "### Master `GATE-46-FTO` Provisional Patent Docket Table", "## 4.")
    rows = _parse_md_table_rows(sec3)
    require(len(rows) == 16, f"Expected 1 header + 15 docket rows in GATE-46 §3, got {len(rows)}")
    expected_headers = [
        "Docket #",
        "Patent / Publication Number(s)",
        "Preliminary Assignee & Inventors / Context",
        "Projected Base Expiry / Grant (Verify With Counsel)",
        "Provisional Track-2 Disposition (Pending Counsel)",
        "Proposed Engineering Design-Around & Mandatory Counsel Clearance Gate",
    ]
    require([_norm_cell(c) for c in rows[0]] == expected_headers, "GATE-46 §3 docket header mismatch")
    seen_ids: list[str] = []
    seen_patents: set[str] = set()
    for drow in rows[1:]:
        require(len(drow) == 6, f"Malformed GATE-46 §3 row: {drow}")
        did = _norm_cell(drow[0])
        require(re.fullmatch(r"\AFTO-\d{2}\Z", did) is not None and did not in seen_ids, f"Invalid/dup docket ID: {did!r}")
        seen_ids.append(did)
        pat_norm = _norm_cell(drow[1])
        assignee_norm = _norm_cell(drow[2])
        require(pat_norm not in seen_patents, f"Duplicate patent cell: {pat_norm!r}")
        seen_patents.add(pat_norm)
        req_pats, req_assignees = EXPECTED_DOCKET_ROW_BINDINGS[did]
        canon_tokens, all_pat_like = _extract_canonical_patent_tokens(pat_norm)
        malformed_or_extra = all_pat_like - canon_tokens
        require(
            len(malformed_or_extra) == 0,
            f"Docket row {did} contains malformed/non-canonical patent token(s) {sorted(malformed_or_extra)!r} in col 1: {pat_norm!r}",
        )
        require(
            canon_tokens == set(req_pats),
            f"Docket row {did} canonical patent token set mismatch: got={sorted(canon_tokens)!r} expected={sorted(req_pats)!r}",
        )
        term = _norm_cell(drow[3])
        for marker in DOCKET_TERM_MARKERS.get(did, ()):
            require(marker in term, f"Docket row {did} missing term marker {marker!r}")
        for at in req_assignees:
            require(at in assignee_norm, f"Docket row {did} missing bound assignee token {at!r} in col 2: {assignee_norm!r}")
        require(did in EXPECTED_PROVISIONAL_DOCKET_DISPOSITIONS and _norm_cell(drow[4]) == EXPECTED_PROVISIONAL_DOCKET_DISPOSITIONS[did], f"Docket disposition mismatch in {did}")
    require(seen_ids == list(REQUIRED_15_FTO_DOCKET_IDS), f"GATE-46 §3 docket IDs mismatch: {seen_ids}")


def check_public_export_hygiene(named_texts: Mapping[str, str]) -> None:
    slash = chr(47)
    forbidden = [
        ("private_home_path", re.escape(slash + "Users" + slash)),
        ("private_scratch_path", re.escape(slash + "tmp" + slash)),
        ("internal_tag_1", r"\b" + bytes.fromhex("4173747261").decode("ascii") + r"\b"),
        ("internal_tag_2", r"\b" + bytes.fromhex("4e656f6e").decode("ascii") + r"\b"),
        ("internal_tag_3", r"\b" + bytes.fromhex("536f6c").decode("ascii") + r"\b"),
        ("internal_tag_4", r"\b" + bytes.fromhex("436172626f6e").decode("ascii") + r"\b"),
        ("internal_tag_5", r"\b" + bytes.fromhex("4b6576").decode("ascii") + r"\b"),
    ]
    for doc_name, txt in named_texts.items():
        for pat_name, pat_re in forbidden:
            require(re.search(pat_re, txt, re.IGNORECASE) is None, f"Public-export hygiene leak ({pat_name}) in {doc_name}")


def audit_documents(
    iip_text: str,
    gate_text: str,
    dec_text: str,
    track2_math: Mapping[str, Any],
    brush_bio: Mapping[str, Any],
    *,
    scan_root: Path,
) -> dict[str, Any]:
    required_patent_pairs: list[tuple[str, str, list[str]]] = [
        ("US_11814526_B2", r"US\s*11,814,526\s*B2", ["University of Iowa Research Foundation", "Guymon", "Hansen", "ZwiCoat", "NOT"]),
        ("US_12559867", r"US\s*12,559,867", ["Cornell", "Minglin Ma", "Feb 24, 2026"]),
        ("US_10272180_B2", r"US\s*10,272,180\s*B2", ["University of Washington", "Shaoyi Jiang", "Sep 9, 2035"]),
        ("US_10449151_B2", r"US\s*10,449,151\s*B2", ["University of Pittsburgh", "Little", "CCR8", "CCL22"]),
        ("US_10765634_B2", r"US\s*10,765,634\s*B2", ["CCL22"]),
        ("WO2025207562A1", r"WO2025207562A1", ["CCL22"]),
        ("US_12178849_B2", r"US\s*12,178,849\s*B2", ["Ri.MED", "alginate"]),
        ("US_12397041", r"US\s*12,397,041", ["VIP"]),
        ("US_10898443_B2", r"US\s*10,898,443\s*B2", ["MIT", "Boston Children", "TMTD", "GY-040"]),
        ("US_12097307_B2", r"US\s*12,097,307\s*B2", ["MIT", "Boston Children", "TMTD"]),
        ("BMS_DEUCRAVACITINIB", r"US\s*10,000,480", ["Bristol Myers Squibb", "Deucravacitinib", "GATE-41"]),
        ("CSL040_WO2019_218009", r"WO2019/218009", ["CSL Behring", "CSL040"]),
        ("CSL_HIC_WO2023_240322", r"WO2023/240322", ["non-HIC"]),
        ("CVC_US10266850", r"US\s*10,266,850", ["CVC"]),
        ("BROAD_US8697359", r"US\s*8,697,359", ["Broad", "Oct 15, 2033"]),
        ("SIGMA_US10731181", r"US\s*10,731,181\s*B2", ["MilliporeSigma", "Dec 5, 2033"]),
        ("EDITAS_WO2021226151A2", r"WO2021226151A2", ["Editas", "BlueRock", "3' UTR"]),
        ("MDA_ICASP9_US9913882", r"US\s*9,913,882", ["MD Anderson", "Jun 4, 2034", "2035-02-15"]),
        ("HARVARD_US10253298", r"US\s*10,253,298\s*B2", ["Harvard", "Dec 18, 2035"]),
        ("JANSSEN_WO2017222879A1", r"WO2017222879A1", ["Janssen Biotech", "2037-06-14", "2037-07-11", "2039-05-31", "Vertex Pharmaceuticals", "WO2022026932A2", "2041-07-30"]),
        ("ICOAT_WO2020_112018", r"WO2020/112018", ["iCoat", "UNRESOLVED_PENDING_PRIMARY_REFERENCE_AND_COUNSEL"]),
        ("SALK_WO2020077204A1", r"WO2020077204A1", ["Salk", "PD-L1"]),
        ("KYOTO_WO2019_160077", r"WO2019/160077", ["Kyoto", "CiRA", "HLA-C"]),
        ("VIACYTE_US9526880", r"US\s*9,526,880", ["ViaCyte"]),
        ("GORE_US12310830", r"US\s*12,310,830", ["Gore"]),
        ("CHUGAI_WO2018155692", r"WO2018155692", ["Chugai"]),
        ("SANA_SERPINB9_US20240010988", r"US\s*2024/0010988\s*A1", ["Sana", "SERPINB9", "122(e)"]),
    ]
    for key, pat_re, tokens in required_patent_pairs:
        bounded_pat_re = r"(?<![A-Za-z0-9])" + pat_re + r"(?![A-Za-z0-9])"
        for doc_name, txt in (("IIP_0069", iip_text), ("GATE_46", gate_text)):
            require(re.search(bounded_pat_re, txt) is not None, f"Missing boundary-checked patent pattern {key} in {doc_name}")
            for tok in tokens:
                require(tok in txt, f"Missing token {tok!r} for {key} in {doc_name}")

    for doc_name, txt in (("IIP_0069", iip_text), ("GATE_46", gate_text), ("DEC_151", dec_text)):
        require(re.search(r"11,814,526.{0,180}NOT.{0,20}Shaoyi Jiang", txt, re.DOTALL) is not None, f"{doc_name} missing UIRF non-Jiang clarification")
    # R2-LEGAL-01 & R2-LEGAL-02: Reject withdrawn US 6,911,227 DSPE-PEG attribution & unsupported ViaCyte port-welding avoidance claim
    for doc_name, txt in (("IIP_0069", iip_text), ("GATE_46", gate_text)):
        require("6,911,227" not in txt, f"{doc_name} still cites withdrawn US 6,911,227 DSPE-PEG attribution (R2-LEGAL-01)")
        require(
            re.search(r"avoids?\s+ViaCyte\s+port-?welding", txt, re.IGNORECASE) is None,
            f"{doc_name} still asserts unsupported ViaCyte port-welding claim avoidance (R2-LEGAL-02)",
        )

    proximity_checks = [
        ("UIRF_11814526", r"(?:University of Iowa Research Foundation.{0,220}11,814,526\s*B2|11,814,526\s*B2.{0,220}University of Iowa Research Foundation)"),
        ("CORNELL_12559867", r"(?:Cornell.{0,220}12,559,867.{0,120}Feb 24, 2026|12,559,867.{0,220}Cornell.{0,120}Minglin Ma)"),
        ("UW_10272180", r"(?:University of Washington.{0,180}10,272,180\s*B2.{0,120}Sep 9, 2035|10,272,180\s*B2.{0,180}University of Washington.{0,120}Shaoyi Jiang)"),
        ("PITT_10449151", r"(?:10,449,151\s*B2.{0,220}CCR8|University of Pittsburgh.{0,220}10,449,151\s*B2)"),
        ("PITT_CCL22", r"10,765,634\s*B2.{0,180}WO2025207562A1"),
        ("PITT_RIMED", r"(?:12,178,849\s*B2.{0,140}Ri\.MED|Ri\.MED.{0,140}12,178,849\s*B2)"),
        ("PITT_VIP", r"12,397,041.{0,100}VIP"),
        ("MIT_BCH_TMTD", r"(?:MIT\s*\+\s*Boston Children.{0,140}10,898,443\s*B2.{0,80}12,097,307\s*B2|10,898,443\s*B2.{0,80}12,097,307\s*B2.{0,140}MIT\s*\+\s*Boston Children)"),
    ]
    for pname, pre in proximity_checks:
        for doc_name, txt in (("IIP_0069", iip_text), ("GATE_46", gate_text)):
            require(re.search(pre, txt, re.DOTALL) is not None, f"Proximity check failed ({pname}) in {doc_name}")

    parse_and_verify_docket_table(gate_text)
    parse_and_verify_track2_table(iip_text, track2_math)
    parse_and_verify_brush_table(gate_text, brush_bio)

    sec51 = _extract_section(iip_text, "### 5.1 Booking A Track-1 & Design-A Invariance Ledger", "### 5.2")
    require("73.52% (73.5239% modular / 72.4180% locked / 76.7345% ceiling / 64.4372% 192-state pre-lab EV) — +0.0000 pp delta" in _norm_cell(sec51), "IIP-0069 §5.1 headline mismatch")
    require("54.12% (54.1163%) modular / 50.78% (50.7782%) locked" in _norm_cell(sec51), "IIP-0069 §5.1 Core baseline mismatch")
    require("26.9961% standalone (0.000000 pp leak; zero Track-2 exposure)" in _norm_cell(sec51), "IIP-0069 §5.1 Design A mismatch")
    require("H1_allo = 88.0% strictly locked pre-lab" in _norm_cell(sec51), "IIP-0069 §5.1 Gate 28-A mismatch")

    iip_sec2 = _extract_section(iip_text, "## 2. Hardened Track-2 Arm & Device Specifications", "## 3.")
    gate_sec21 = _extract_section(gate_text, "### 2.1 Polymer Architecture & Zero-Cross-Linker Analytical Panel", "### 2.2")
    forbidden_xl_re = re.compile(r"(?<!non-)cross[- ]?linked\s+zwitterionic\s+hydrogel", re.IGNORECASE)
    require(forbidden_xl_re.search(iip_sec2) is None, "Forbidden cross-linked hydrogel term in IIP-0069 §2")
    require(forbidden_xl_re.search(gate_sec21) is None, "Forbidden cross-linked hydrogel term in GATE-46 §2.1")
    require("non-cross-linked linear zwitterionic polymer brush" in iip_sec2.lower(), "IIP-0069 §2 missing linear brush spec")
    require("strictly exterior surface-grafted" in iip_sec2.lower(), "IIP-0069 §2 missing exterior grafting spec")
    require("0.6635 mmHg" in iip_sec2 and "0.6635 mmHg" in gate_text, "Illustrative K_O2=0.80 sensitivity missing")

    for doc_name, txt in (("IIP_0069", iip_text), ("GATE_46", gate_text), ("DEC_151", dec_text)):
        require(re.search(r"Track\s*2\s+\*\*?NEVER\*\*?\s+uses\s+BMS\s+Deucravacitinib", txt) is not None or re.search(r"Track\s*2\s+NEVER\s+uses\s+BMS\s+Deucravacitinib", txt) is not None, f"{doc_name} missing BMS exclusion")
        require("Track-1 only" in txt or "Track-1-only" in txt, f"{doc_name} missing Track-1-only GATE-41 boundary")
        require("prospective" in txt.lower(), f"{doc_name} missing prospective wording")
        require(re.search(r"true\s+joint\s*(?:>=?\s*)?95%", txt, re.IGNORECASE) is None, f"{doc_name} contains overclaimed 'true joint 95%' statistical framing")
        _check_normative_drug_exclusions(doc_name, txt)
        for tok in ("73.52%", "73.5239%", "54.12%", "50.78%", "26.9961%", "0.000000 pp", "+0.00 pp", "88.0%"):
            require(tok in txt, f"{doc_name} missing invariance token {tok!r}")
        require(re.search(r"Proposed New Graveyard Guardrail.*GY-038", txt, re.IGNORECASE) is None, f"GY-038 collision in {doc_name}")
        require(re.search(r"OFFGRID_GUARD_028_OPEN_TRACK", txt) is None, f"OFFGRID_GUARD_028 collision in {doc_name}")
    require(re.search(r"pirfenidone.*retired.*hard-blocked|retires.*pirfenidone", iip_sec2, re.IGNORECASE | re.DOTALL) is not None, "IIP-0069 §2 missing normative pirfenidone retirement")
    # Cross-IIP Design D H2=0.92 held-fixed primary vs H2=0.93 uncalibrated conditional sensitivity parity
    require("73.0498%" in iip_text and "73.1988%" in iip_text and "74.0524%" in iip_text, "IIP-0069 missing held-fixed H2=0.92 primary Track-1 companion numbers")
    require("uncalibrated conditional" in iip_text and "H2 = 0.93" in iip_text, "IIP-0069 missing explicit H2=0.93 uncalibrated conditional sensitivity label")
    require(re.search(r"operative\s+projections\s+of\s+`?73\.1058%", iip_text, re.IGNORECASE) is None, "IIP-0069 must not label 73.1058%–73.2546% as unqualified operative primary")

    # FTO-13 alignment, GATE-39 deferred registration, and exact analytical conjunction ceiling parity
    require("Zero CD47, CD64t, B2M+PD-L1, NLRC5/RFXANK/TAP1 in Track 2" not in _norm_cell(gate_text), "GATE-46 contains contradicted blanket FTO-13 zero-use statement")
    for doc_name, txt in (("IIP_0069", iip_text), ("DEC_151", dec_text)):
        require("61.8007%" in txt and "59.8083%" in txt and "FTO-13" in txt, f"{doc_name} missing FTO-13-excluded Track-2C figures")
    for doc_name, txt in (("IIP_0069", iip_text), ("GATE_46", gate_text), ("DEC_151", dec_text)):
        require("HOLD_UNDECLARED_PRODUCT_ID" in txt, f"{doc_name} missing deferred GATE-39 HOLD_UNDECLARED_PRODUCT_ID disclosure")
    for cid in CUFF_CONSTRUCT_TO_CUFF_ID.values():
        require(cid in gate_text, f"GATE-46 missing canonical Track-2 cuff ID {cid!r}")
    require("CUFF_V2_OPEN_SCR1FL_NONHIC" not in gate_text, "GATE-46 contains drifted non-canonical cuff ID CUFF_V2_OPEN_SCR1FL_NONHIC")
    for doc_name, txt in (("IIP_0069", iip_text), ("GATE_46", gate_text)):
        require("3.44419298556" in txt and "rounded 2-decimal" in txt, f"{doc_name} missing exact analytical 0.75-Pw ceiling vs rounded 2-decimal display target")
    require("enforces h_U975 <= 3.44 um" not in _norm_cell(gate_text), "GATE-46 must not claim exact 3.44 um cutoff is enforced")

    require(abs(track2_math["scenarios"]["T2A-1"]["phi_0p50"]["locked_pct"] - round(0.78 * 0.92 * 0.68 * 0.80 * 100.0, 4)) < 1e-4, "T2A-1 analytic mismatch")
    require(abs(track2_math["scenarios"]["T2A-3"]["phi_0p50"]["locked_pct"] - round(0.78 * 0.92 * 0.78 * 0.80 * 100.0, 4)) < 1e-4, "T2A-3 analytic mismatch")
    require(abs(track2_math["ancestry_patient_cure"]["salk_pdl1_lift_on_dopen_pp"] - 6.44) < 1e-4, "Salk lift mismatch")
    require(f"{brush_bio['constants']['dp_per_um_weq_mmhg']:.8f}" in gate_text, "GATE-46 missing exact O2 slope")
    require("PMID:32201714" not in gate_text and "tacrolimus" in iip_text and "NEVER cited as drug-free" in iip_text, "PMID:32201714 guard failed")

    check_public_export_hygiene({
        "IIP_0069": iip_text,
        "GATE_46": gate_text,
        "DEC_151": dec_text,
        Path(__file__).name: read_utf8_lf_only(Path(__file__)),
    })
    pycache_hits = list(scan_root.rglob("__pycache__")) + list(scan_root.rglob("*.pyc"))
    require(len(pycache_hits) == 0, f"Bytecode hygiene violation: {pycache_hits}")

    return {
        "documentary_terminology_checks_passed": len(required_patent_pairs),
        "legal_claim_chart_verification_performed": False,
        "terminology_check_scope_note": (
            "Documentary boundary-checked canonical patent token extraction, per-row FTO-01..15 "
            "patent+assignee binding, pattern-based heuristic pirfenidone/deucravacitinib prose lint "
            "(supplementing the structured JSON policy firewall), and table-format parity checks only; "
            "per-family, per-jurisdiction patent FTO clearance requires executed written counsel "
            "claim charts and license grants under GATE-46-FTO-LEGAL (not simulated offline)."
        ),
        "drug_exclusion_prose_check_scope": "pattern_based_heuristic_lint_supplementing_structured_policy_firewall",
        "canonical_patent_token_boundary_extraction_verified": True,
        "per_row_docket_patent_and_assignee_binding_verified": True,
        "normative_pirfenidone_and_bms_contradiction_guard_verified": True,
        "provisional_docket_dispositions_verified": True,
        "exact_unique_15_docket_ids_verified": True,
        "uirf_11814526_not_shaoyi_jiang_verified": True,
        "zero_crosslinked_zwitterionic_hydrogel_in_track2_spec": True,
        "zero_bms_deucravacitinib_in_track2_verified": True,
        "exact_track2_table_fullmatch_verified": True,
        "exact_brush_table_fullmatch_verified": True,
        "booking_a_and_design_a_invariance_text_verified": True,
        "public_export_hygiene_zero_leaks_verified": True,
        "zero_graveyard_id_collision_verified": True,
    }


# ---------------------------------------------------------------------------
# 7. Focused Pure In-Memory Fail-Closed Self-Test Suite (ZERO Disk I/O!)
# ---------------------------------------------------------------------------

def _make_policy_spec(
    *,
    product_id: str = "ISLET1_OPEN_DOPEN_V1",
    target_arm: str = "D-OPEN",
    bank_origin: str = "autologous_hiPSC",
    route: str = "R3P-Open",
    gate_source: str = "GATE-46-FTO",
    construct_id: str | None = None,
    edited_loci: Sequence[str] | None = None,
    cuff_scr1_construct: str = "sCR1-FL",
    hla_c_allele: str | None = None,
    kir_override: str | None = None,
) -> dict[str, Any]:
    cid = construct_id if construct_id is not None else PRODUCT_DEFAULT_CONSTRUCT_ID[product_id]
    loci = list(edited_loci) if edited_loci is not None else list(CONSTRUCT_CANONICAL_EDITED_LOCI[cid])
    if product_id in ("ISLET1_OPEN_DOPEN_V1", "D-Open-v2"):
        al = hla_c_allele if hla_c_allele is not None else "NONE_AUTOLOGOUS"
        hla_ctx: dict[str, Any] = {"policy": "AUTOLOGOUS_SELF_HLA", "hla_c_allele": al}
    elif product_id == "ISLET1_OPEN_OHAPLO_V1":
        al = hla_c_allele if hla_c_allele is not None else "HLA-C*01:02"
        kir = kir_override if kir_override is not None else GOVERNED_HLAC_ALLELE_KIR_MAP.get(al, "C1")
        hla_ctx = {"policy": "FOUR_LOCUS_HLA_HOMOZYGOUS_HAPLOBANK_KIR_COMPATIBLE", "hla_c_allele": al, "kir_c1_c2_group": kir, "hla_b_bw_group": "Bw4"}
    elif product_id in ("ISLET1_OPEN_XOPEN_V1", "X-Open-v2"):
        al = hla_c_allele if hla_c_allele is not None else "HLA-C*01:02"
        kir = kir_override if kir_override is not None else GOVERNED_HLAC_ALLELE_KIR_MAP.get(al, "C1")
        hla_ctx = {"policy": "SP1C_HLA_C_RETAINED_HLA_AB_SEQ_KO", "hla_c_allele": al, "kir_c1_c2_group": kir}
    elif product_id in DEFERRED_V2_PRODUCTS:
        al = hla_c_allele if hla_c_allele is not None else "UNRESOLVED_DEFERRED"
        hla_ctx = {"policy": PRODUCT_EXPECTED_HLA_POLICY[product_id], "hla_c_allele": al}
    else:
        al = hla_c_allele if hla_c_allele is not None else "HLA_CLASS_I_II_NULL"
        hla_ctx = {"policy": "UNIVERSAL_HLA_NULL_B2M_CIITA_KO", "hla_c_allele": al}
    return {
        "gate_source": gate_source,
        "product_id": product_id,
        "target_arm": target_arm,
        "bank_origin": bank_origin,
        "route": route,
        "construct_id": cid,
        "edited_loci": loci,
        "cuff_scr1_construct": cuff_scr1_construct,
        "cuff_id": CUFF_CONSTRUCT_TO_CUFF_ID.get(cuff_scr1_construct, "UNKNOWN_CUFF_ID"),
        "hla_c_allele": al,
        "hla_context": hla_ctx,
        "design_a_exposed": False,
        "uses_bms_deucravacitinib": False,
        "uses_pirfenidone_coating": False,
        "small_molecule_drugs": [],
        "contingency_fallback_gates": [],
        "cuff_uses_hic_purification": False,
        "uses_huegfrt_or_igg1_adcc_switch": False,
        "uses_htmpk_f105y": False,
        "uses_tmtd_alginate_spheres": False,
        "ccl22_activated": False,
        "ccl22_counsel_clearance_verified": False,
        "uses_sec287c_for_product_exemption": False,
        "stacks_iip0064_on_coated_or_shield": False,
        "claims_ohaplo_global_equity_without_dopen_or_kir": False,
        "ohaplo_claimed_zero_is_h2": 0.45,
        "companion_regimen": OPEN_WEIGHTS_V13,
        **({"inherited_identity": _inherited_identity(product_id)} if product_id in WS7_V2_IDENTITY else {}),
        "dual_switch_qualified": False,
    }


def _make_polymer_spec(
    *,
    h_u975: Decimal = Decimal("3.00"),
    p_l975: Decimal = Decimal("0.80"),
    permeability_input_mode: str = "DIRECT_EFFECTIVE_PERMEABILITY",
    uncertainty_method: str = "BONFERRONI_SIMULTANEOUS_97P5_EACH",
    bare_pore: Decimal = Decimal("20.0"),
    d_l975: Decimal | None = None,
    k_o2: Decimal | None = None,
    constant_exact_h: Decimal | None = None,
) -> dict[str, Any]:
    lot_id = "LOT-T2-0001"
    coat_lots = [lot_id, "COAT-LOT-02", "COAT-LOT-03"]
    lot_site_map = {
        lot_id: {"face_a": ["L1A1", "L1A2", "L1A3", "L1A4", "L1A5"], "face_b": ["L1B1", "L1B2", "L1B3", "L1B4", "L1B5"]},
        "COAT-LOT-02": {"face_a": ["L2A1", "L2A2", "L2A3", "L2A4", "L2A5"], "face_b": ["L2B1", "L2B2", "L2B3", "L2B4", "L2B5"]},
        "COAT-LOT-03": {"face_a": ["L3A1", "L3A2", "L3A3", "L3A4", "L3A5"], "face_b": ["L3B1", "L3B2", "L3B3", "L3B4", "L3B5"]},
    }
    eff_target_p = p_l975 if permeability_input_mode == "DIRECT_EFFECTIVE_PERMEABILITY" else (d_l975 or p_l975) * (k_o2 or Decimal("1.0"))
    if constant_exact_h is not None:
        face_hs = [constant_exact_h] * 5
        face_ps = [eff_target_p] * 5
        decl_h = constant_exact_h
    else:
        offsets = (Decimal("-1"), Decimal("-0.5"), Decimal("0"), Decimal("0.5"), Decimal("1"))
        dh = Decimal("0.0002")
        dp = min(Decimal("0.0002"), max(Decimal("0.00001"), (Decimal("1") - eff_target_p) * Decimal("0.25")))
        mean_h = h_u975 - Decimal("0.00020")
        mean_p = min(Decimal("1") - dp, eff_target_p + Decimal("0.00020"))
        face_hs = [mean_h + dh * o for o in offsets]
        face_ps = [min(Decimal("1"), mean_p + dp * o) for o in offsets]
        decl_h = h_u975

    reps: list[dict[str, Any]] = []
    rep_keys: list[tuple[str, str, str]] = []
    rep_hs: list[Decimal] = []
    rep_ps: list[Decimal] = []
    k_eff = k_o2 if k_o2 is not None else Decimal("1.0")
    for lid in coat_lots:
        for fk in ("face_a", "face_b"):
            for idx, sid in enumerate(lot_site_map[lid][fk]):
                hi, pi = face_hs[idx], face_ps[idx]
                rep_keys.append((lid, fk, sid))
                rep_hs.append(hi)
                rep_ps.append(pi)
                if permeability_input_mode == "DIRECT_EFFECTIVE_PERMEABILITY":
                    reps.append({"lot_id": lid, "face": fk, "site_id": sid, "h_um": hi, "p_rel": pi})
                else:
                    reps.append({"lot_id": lid, "face": fk, "site_id": sid, "h_um": hi, "d_rel": pi / k_eff, "k_o2": k_eff})

    ocr_val = Q_IEQ_DEC
    spec: dict[str, Any] = {
        "product_id": "ISLET1_OPEN_DOPEN_V1",
        "lot_id": lot_id,
        "route": "R3P-Open",
        "coating_lot_ids": coat_lots,
        "lot_site_ids": lot_site_map,
        "spatial_sites_per_face_per_lot": 5,
        "polymer_architecture": "NON_CROSSLINKED_LINEAR_ZWITTERIONIC_BRUSH",
        "crosslinker_feed_mol_pct": Decimal("0.0"),
        "nmr_crosslinker_below_llod": True,
        "nmr_llod_mol_pct": Decimal("0.05"),
        "atr_ftir_linear_brush_confirmed": True,
        "atr_ftir_vinyl_and_crosslink_absent": True,
        "cleaved_gel_fraction_u95_pct": Decimal("0.0"),
        "cleaved_linear_recovery_l95_pct": Decimal("99.8"),
        "sec_mals_pdi_u95": Decimal("1.25"),
        "sec_mals_linear_chain_confirmed": True,
        "equilibrium_hydration_pct": Decimal("88.0"),
        "day30_chain_retention_l95_pct": Decimal("97.5"),
        "day30_delamination_observed": False,
        "structural_fiber_zwitterionic_backbone": False,
        "exterior_surface_grafted_on_standard_eptfe": True,
        "xps_edx_interior_zwitterionic_at_pct": Decimal("0.0"),
        "uncertainty_method": uncertainty_method,
        "permeability_input_mode": permeability_input_mode,
        "hydrated_thickness_u975_um": decl_h,
        "paired_thickness_permeability_replicates": reps,
        "bare_pore_aperture_l95_um": bare_pore,
        "measured_lot_ocr_mult": Decimal("1.000"),
        "measured_ocr_denominator": "PURE_ENDOCRINE",
        "measured_lot_ocr_pmol_min_ieq": ocr_val,
        "oxygen_assay_conditions": {
            "exterior_po2_mmhg": Decimal("40.0"),
            "loading_ieq_per_cm2_per_face": Decimal("750.0"),
            "islet_demand_pmol_min_ieq": ocr_val,
            "temperature_c": Decimal("37.0"),
        },
        "face_measurements": {
            lot_id: {"face_a": {"bare_worst_face_po2_mmhg": Decimal("22.1"), "coated_worst_face_po2_mmhg": Decimal("21.5")}, "face_b": {"bare_worst_face_po2_mmhg": Decimal("22.3"), "coated_worst_face_po2_mmhg": Decimal("21.7")}},
            "COAT-LOT-02": {"face_a": {"bare_worst_face_po2_mmhg": Decimal("22.4"), "coated_worst_face_po2_mmhg": Decimal("21.8")}, "face_b": {"bare_worst_face_po2_mmhg": Decimal("22.2"), "coated_worst_face_po2_mmhg": Decimal("21.6")}},
            "COAT-LOT-03": {"face_a": {"bare_worst_face_po2_mmhg": Decimal("22.5"), "coated_worst_face_po2_mmhg": Decimal("21.9")}, "face_b": {"bare_worst_face_po2_mmhg": Decimal("22.3"), "coated_worst_face_po2_mmhg": Decimal("21.7")}},
        },
        "measured_coated_worst_face_po2_mmhg": Decimal("21.5"),
    }
    if uncertainty_method == "JOINT_BOOTSTRAP_95_CONSERVATIVE":
        spec["paired_bootstrap_h_weq_u95_um"] = _deterministic_paired_bootstrap_h_weq_u95_decimal(rep_hs, rep_ps, site_keys=rep_keys)
    if permeability_input_mode == "DIRECT_EFFECTIVE_PERMEABILITY":
        spec["measured_relative_permeability_l975_p_over_pw"] = p_l975
        spec["measured_relative_permeability_mean_p_over_pw"] = min(Decimal("1.0"), p_l975 + Decimal("0.02"))
        if d_l975 is not None:
            spec["measured_relative_diffusivity_l975_d_over_dw"] = d_l975
        if k_o2 is not None:
            spec["oxygen_partition_coeff_k_o2"] = k_o2
    else:
        spec["measured_relative_diffusivity_l975_d_over_dw"] = d_l975 if d_l975 is not None else p_l975
        spec["oxygen_partition_coeff_k_o2"] = k_o2 if k_o2 is not None else Decimal("1.0")
        spec["measured_relative_permeability_mean_p_over_pw"] = min(Decimal("1.0"), eff_target_p + Decimal("0.02"))
    return spec


def _spec_to_json_bytes_lossless(obj: Any) -> bytes:
    """Serialize Decimal/int/str/bool/dict/list to raw JSON bytes preserving full Decimal literal precision."""
    if isinstance(obj, bool):
        return b"true" if obj else b"false"
    if obj is None:
        return b"null"
    if isinstance(obj, Decimal):
        return format(obj, "f").encode("ascii")
    if isinstance(obj, int):
        return str(obj).encode("ascii")
    if isinstance(obj, str):
        return json.dumps(obj, ensure_ascii=True).encode("utf-8")
    if isinstance(obj, list):
        return b"[" + b",".join(_spec_to_json_bytes_lossless(x) for x in obj) + b"]"
    if isinstance(obj, Mapping):
        parts = [json.dumps(k, ensure_ascii=True).encode("utf-8") + b":" + _spec_to_json_bytes_lossless(obj[k]) for k in sorted(obj.keys())]
        return b"{" + b",".join(parts) + b"}"
    raise RuntimeError(f"Unsupported type: {type(obj).__name__}")


def run_fail_closed_self_tests(
    iip_text: str,
    gate_text: str,
    track2_math: Mapping[str, Any],
    brush_bio: Mapping[str, Any],
    phase1_path: Path,
) -> dict[str, Any]:
    results: list[dict[str, Any]] = []

    def check_case(tid: str, desc: str, res: Mapping[str, Any], expect_verdict: str, expect_ok: bool) -> None:
        ok = (
            res.get("verdict") == expect_verdict
            and res.get("structural_check_passed") is expect_ok
            and res.get("passed") is False
            and res.get("archive_verified") is False
            and res.get("qualification_authorized") is False
            and res.get("qualified") is False
            and res.get("cleared") is False
            and res.get("promotion_authorized") is False
            and res.get("release_authorizing") is False
            and res.get("test_mode_non_authorizing") is True
        )
        require(ok, f"Self-test {tid} ({desc}) failed: got {res!r}, expected verdict={expect_verdict!r} ok={expect_ok}")
        results.append({"test_id": tid, "description": desc, "verdict": res["verdict"], "passed_assertion": True})

    def must_raise(fn: Callable[[], Any], exc_type: type[BaseException], label: str) -> None:
        caught = False
        try:
            fn()
        except exc_type:
            caught = True
        require(caught, f"Expected {exc_type.__name__} in {label}")

    # --- A. Track-2 Policy Firewall, Variant-Specific Construct Loci & Governed HLA-C -> KIR (T01–T18) ---
    check_case("T01", "Clean D-Open lead (ACTB::iCasp8) policy+HLA pre-check -> non-authorizing",
               evaluate_track2_policy_and_hla_screen(_make_policy_spec()), "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING", True)

    check_case("T02", "Clean D-Open comparator (TBP::iCasp9) with matching TBP loci -> non-authorizing",
               evaluate_track2_policy_and_hla_screen(_make_policy_spec(construct_id="DOPEN_TBP_ICASP9_CXCL10_SERPINB9_V1")),
               "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING", True)

    check_case("T03", "D-Open comparator construct paired with lead ACTB::iCasp8 loci rejected -> FAIL_GATE46_CONSTRUCT_VARIANT_LOCI_MISMATCH",
               evaluate_track2_policy_and_hla_screen(_make_policy_spec(
                   construct_id="DOPEN_TBP_ICASP9_CXCL10_SERPINB9_V1",
                   edited_loci=["chr7:ACTB_3UTR_EMCV-IRES_iCasp8", "chr4:CXCL10_KI(SERPINB9)"],
               )), "FAIL_GATE46_CONSTRUCT_VARIANT_LOCI_MISMATCH", False)

    for alias in sorted(DESIGN_A_ALIASES):
        sp = _make_policy_spec()
        sp["product_id"] = alias
        res = evaluate_track2_policy_and_hla_screen(sp)
        require(res["verdict"] == "FAIL_GATE46_DESIGN_A_FIREWALL_VIOLATION" and res["passed"] is False, f"Design A alias {alias} bypassed")
    results.append({"test_id": "T04", "description": "Reject all 5 Design A aliases in product_id", "verdict": "FAIL_GATE46_DESIGN_A_FIREWALL_VIOLATION", "passed_assertion": True})

    sp = _make_policy_spec()
    sp["uses_bms_deucravacitinib"] = True
    check_case("T05", "BLK-07: Reject BMS Deucravacitinib on Track 2",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_TRACK2_BMS_DEUCRAVACITINIB_FORBIDDEN", False)

    sp = _make_policy_spec()
    sp["contingency_fallback_gates"] = ["GATE-41"]
    check_case("T06", "BLK-07: Reject GATE-41 Track-1 cold-storage fallback on Track 2",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_TRACK2_BMS_DEUCRAVACITINIB_FORBIDDEN", False)

    sp = _make_policy_spec()
    sp["uses_pirfenidone_coating"] = True
    check_case("T07", "BLK-07: Reject retired pirfenidone coating on Track 2",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_GATE46_RETIRED_DRUG_COATING_FORBIDDEN", False)

    sp = _make_policy_spec()
    sp["cuff_scr1_construct"] = "sCR1_v2"
    check_case("T08", "BLK-01: Reject CSL040 sCR1_v2",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_GATE46_BLK01_CSL040_OR_HIC_FORBIDDEN", False)

    sp = _make_policy_spec()
    sp["cuff_uses_hic_purification"] = True
    check_case("T09", "BLK-01: Reject CSL HIC purification",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_GATE46_BLK01_CSL040_OR_HIC_FORBIDDEN", False)

    sp = _make_policy_spec()
    sp["uses_huegfrt_or_igg1_adcc_switch"] = True
    check_case("T10", "BLK-02: Reject huEGFRt/IgG1-ADCC switch on SERPINB9 cells",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_GATE46_BLK02_SERPINB9_ADCC_ANTAGONISM_FORBIDDEN", False)

    sp = _make_policy_spec()
    sp["uses_tmtd_alginate_spheres"] = True
    check_case("T11", "BLK-07: Reject TMTD-alginate spheres (GY-040)",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_GATE46_BLK07_GY040_TMTD_SPHERES_FORBIDDEN", False)

    sp = _make_policy_spec()
    sp["ccl22_activated"] = True
    check_case("T12", "BLK-07: Hold un-cleared CCL22 activation",
               evaluate_track2_policy_and_hla_screen(sp), "HOLD_GATE46_CCL22_COUNSEL_CLEARANCE_REQUIRED", False)

    sp = _make_policy_spec()
    sp["uses_sec287c_for_product_exemption"] = True
    check_case("T13", "BLK-05: Reject 35 U.S.C. 287(c) product exemption",
               evaluate_track2_policy_and_hla_screen(sp), "FAIL_GATE46_BLK05_SEC287C_OR_IIP0064_STACK_FORBIDDEN", False)

    check_case("T14", "BLK-06: Hard-hold allogeneic O-Haplo on Route 4",
               evaluate_track2_policy_and_hla_screen(_make_policy_spec(
                   product_id="ISLET1_OPEN_OHAPLO_V1", target_arm="O-HAPLO", bank_origin="allogeneic_hiPSC", route="R4", gate_source="GATE-46-OHAPLO"
               )), "HOLD_R4_ALLO_AWAITING_PATENT_CLEAN_SMALL_MOLECULE_2ND_SWITCH", False)

    check_case("T15", "BLK-06: Reject retired SP-3C HLA-C*07:02",
               evaluate_track2_policy_and_hla_screen(_make_policy_spec(
                   product_id="ISLET1_OPEN_OHAPLO_V1", target_arm="O-HAPLO", bank_origin="allogeneic_hiPSC", hla_c_allele="HLA-C*07:02"
               )), "FAIL_GATE46_BLK06_RETIRED_ALLELE_OR_SWITCH_FORBIDDEN", False)

    check_case("T16", "Governed HLA-C -> KIR: reject O-Haplo C1 allele HLA-C*01:02 mislabeled C2",
               evaluate_track2_policy_and_hla_screen(_make_policy_spec(
                   product_id="ISLET1_OPEN_OHAPLO_V1", target_arm="O-HAPLO", bank_origin="allogeneic_hiPSC", hla_c_allele="HLA-C*01:02", kir_override="C2"
               )), "FAIL_GATE46_HLA_CONTEXT_MISMATCH", False)

    check_case("T17", "Governed HLA-C -> KIR: reject unmapped O-Haplo HLA-C*99:01 & NONE_AUTOLOGOUS on allogeneic arms",
               evaluate_track2_policy_and_hla_screen(_make_policy_spec(
                   product_id="ISLET1_OPEN_OHAPLO_V1", target_arm="O-HAPLO", bank_origin="allogeneic_hiPSC", hla_c_allele="HLA-C*99:01"
               )), "FAIL_GATE46_HLA_CONTEXT_MISMATCH", False)

    for prod, arm, al in (
        ("ISLET1_OPEN_OHAPLO_V1", "O-HAPLO", "HLA-C*04:01"),
        ("ISLET1_OPEN_XOPEN_V1", "X-OPEN", "HLA-C*01:02"),
        ("ISLET1_OPEN_ONULL_V1", "O-NULL", "HLA_CLASS_I_II_NULL"),
    ):
        r_ok = evaluate_track2_policy_and_hla_screen(_make_policy_spec(product_id=prod, target_arm=arm, bank_origin="allogeneic_hiPSC", hla_c_allele=al))
        require(r_ok["verdict"] == "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING" and r_ok["structural_check_passed"] is True and r_ok["passed"] is False, f"Clean {arm} failed: {r_ok}")
    results.append({"test_id": "T18", "description": "Clean O-Haplo (C*04:01 C2), X-Open (C*01:02 C1), & O-Null policy+HLA pre-checks pass non-authorizing", "verdict": "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING", "passed_assertion": True})

    # --- B. Exact 50-Digit Decimal Polymer-Brush & O2 Biophysics Pre-Check (T19–T36) ---
    check_case("T19", "Clean linear brush 3.00 um @ 0.80 Pw -> non-authorizing physics pre-check",
               evaluate_polymer_brush_physics_screen(_make_polymer_spec(h_u975=Decimal("3.00"), p_l975=Decimal("0.80"))),
               "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING", True)

    check_case("T20", "Clean linear brush 3.50 um @ 0.80 Pw (exact cap) -> non-authorizing physics pre-check",
               evaluate_polymer_brush_physics_screen(_make_polymer_spec(h_u975=Decimal("3.50"), p_l975=Decimal("0.80"))),
               "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING", True)

    check_case("T21", "Clean linear brush 3.44 um @ 0.75 Pw -> non-authorizing physics pre-check",
               evaluate_polymer_brush_physics_screen(_make_polymer_spec(h_u975=Decimal("3.44"), p_l975=Decimal("0.75"))),
               "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING", True)

    check_case("T22", "Reject 3.50 um @ 0.75 Pw exceeding 0.65 mmHg diagnostic baseline cap",
               evaluate_polymer_brush_physics_screen(_make_polymer_spec(h_u975=Decimal("3.50"), p_l975=Decimal("0.75"))),
               "FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", False)

    check_case("T23", "EXACT DECIMAL: All 30 raw-JSON sites 3.50000000000000001 um (Bonferroni) -> FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED",
               evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(
                   _make_polymer_spec(constant_exact_h=Decimal("3.50000000000000001"), uncertainty_method="BONFERRONI_SIMULTANEOUS_97P5_EACH")
               )), "FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED", False)

    check_case("T24", "EXACT DECIMAL: All 30 raw-JSON sites 3.50000000000000001 um (Bootstrap) -> FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED",
               evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(
                   _make_polymer_spec(constant_exact_h=Decimal("3.50000000000000001"), uncertainty_method="JOINT_BOOTSTRAP_95_CONSERVATIVE")
               )), "FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED", False)

    check_case("T25", "EXACT DECIMAL: bare_pore=17.0 - 2*3.50000000000000001 = 9.99999999999999998 < 10.0 -> FAIL_GATE46_BILATERAL_PORE_CONSTRICTION",
               evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(
                   _make_polymer_spec(constant_exact_h=Decimal("3.50000000000000001"), bare_pore=Decimal("17.0"))
               )), "FAIL_GATE46_BILATERAL_PORE_CONSTRICTION", False)

    # Sub-binary64 exact-Decimal boundary probes across all chemistry & assay thresholds
    sub_f64_probes = [
        ("crosslinker_feed_mol_pct", Decimal("1e-30"), "FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN"),
        ("cleaved_gel_fraction_u95_pct", Decimal("0.500000000000000001"), "FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN"),
        ("nmr_llod_mol_pct", Decimal("0.050000000000000001"), "FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN"),
        ("cleaved_linear_recovery_l95_pct", Decimal("99.4999999999999999"), "FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN"),
        ("sec_mals_pdi_u95", Decimal("1.8000000000000001"), "FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN"),
        ("equilibrium_hydration_pct", Decimal("84.9999999999999999"), "FAIL_GATE46_POLYMER_DURABILITY_OR_HYDRATION_BREACH"),
        ("day30_chain_retention_l95_pct", Decimal("94.9999999999999999"), "FAIL_GATE46_POLYMER_DURABILITY_OR_HYDRATION_BREACH"),
        ("xps_edx_interior_zwitterionic_at_pct", Decimal("0.100000000000000001"), "FAIL_CORNELL_12559867_ZWITTERIONIC_STRUCTURAL_FIBER_FORBIDDEN"),
        ("bare_pore_aperture_l95_um", Decimal("16.999999999999999999"), "FAIL_GATE46_BARE_PORE_BELOW_17UM_MIN"),
    ]
    for fld, bad_val, exp_v in sub_f64_probes:
        ps = _make_polymer_spec()
        ps[fld] = bad_val
        r_p = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps))
        require(r_p["verdict"] == exp_v and r_p["structural_check_passed"] is False, f"T26 sub-float64 failed on {fld}: {r_p}")
    ps_face = _make_polymer_spec()
    ps_face["face_measurements"]["LOT-T2-0001"]["face_a"]["coated_worst_face_po2_mmhg"] = Decimal("14.999999999999999999")
    ps_face["measured_coated_worst_face_po2_mmhg"] = Decimal("15.0")
    require(evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_face))["verdict"] == "FAIL_GATE46_WORST_FACE_PO2_BELOW_15MMHG", "T26 face pO2 failed")
    ps_load = _make_polymer_spec()
    ps_load["oxygen_assay_conditions"]["loading_ieq_per_cm2_per_face"] = Decimal("749.999999999999999")
    require(evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_load))["verdict"] == "FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION", "T26 loading failed")
    results.append({"test_id": "T26", "description": "EXACT DECIMAL: 11/11 sub-binary64 raw-JSON polymer/face/loading breaches rejected with zero slack", "verdict": "CAUGHT_ALL_11_SUB_FLOAT64_PROBES", "passed_assertion": True})

    # Per-lot dilution & single-face breach under both Bonferroni & Bootstrap
    ps_dil = _make_polymer_spec()
    for rep in ps_dil["paired_thickness_permeability_replicates"]:
        rep["h_um"] = Decimal("4.00") if rep["lot_id"] == "LOT-T2-0001" else Decimal("2.60")
    _, _, pool_h = _student_t975_bounds_decimal([r["h_um"] for r in ps_dil["paired_thickness_permeability_replicates"]])
    require(pool_h <= Decimal("3.50"), "Diluted fixture must pass pooled")
    ps_dil["hydrated_thickness_u975_um"] = pool_h
    check_case("T27", "Per-lot anti-dilution: evaluated lot 4.0 um masked by 2.6 um lots (Bonferroni) -> FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED",
               evaluate_polymer_brush_physics_screen(ps_dil), "FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED", False)

    ps_dil_b = _make_polymer_spec(uncertainty_method="JOINT_BOOTSTRAP_95_CONSERVATIVE")
    for rep in ps_dil_b["paired_thickness_permeability_replicates"]:
        rep["h_um"] = Decimal("4.00") if rep["lot_id"] == "LOT-T2-0001" else Decimal("2.60")
    ps_dil_b["hydrated_thickness_u975_um"] = pool_h
    check_case("T28", "Per-lot anti-dilution: evaluated lot 4.0 um masked by 2.6 um lots (Bootstrap) -> FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED",
               evaluate_polymer_brush_physics_screen(ps_dil_b), "FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED", False)

    ps_face1 = _make_polymer_spec()
    for rep in ps_face1["paired_thickness_permeability_replicates"]:
        if rep["lot_id"] == "LOT-T2-0001" and rep["face"] == "face_a":
            rep["h_um"] = Decimal("3.60")
        elif rep["lot_id"] == "LOT-T2-0001" and rep["face"] == "face_b":
            rep["h_um"] = Decimal("2.60")
        else:
            rep["h_um"] = Decimal("2.95")
    _, _, pool_f1 = _student_t975_bounds_decimal([r["h_um"] for r in ps_face1["paired_thickness_permeability_replicates"]])
    ps_face1["hydrated_thickness_u975_um"] = pool_f1
    check_case("T29", "Per-face anti-dilution: single face 3.60 um masked by opposite face 2.60 um -> FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED",
               evaluate_polymer_brush_physics_screen(ps_face1), "FAIL_GATE46_BRUSH_THICKNESS_EXCEEDED", False)

    # Reversed paired replicates yield bit-identical Decimal bootstrap U95 & pass
    ps_boot = _make_polymer_spec(uncertainty_method="JOINT_BOOTSTRAP_95_CONSERVATIVE")
    orig_reps = list(ps_boot["paired_thickness_permeability_replicates"])
    b1 = _deterministic_paired_bootstrap_h_weq_u95_decimal(
        [r["h_um"] for r in orig_reps], [r["p_rel"] for r in orig_reps], site_keys=[(r["lot_id"], r["face"], r["site_id"]) for r in orig_reps]
    )
    rev_reps = list(reversed(orig_reps))
    b2 = _deterministic_paired_bootstrap_h_weq_u95_decimal(
        [r["h_um"] for r in rev_reps], [r["p_rel"] for r in rev_reps], site_keys=[(r["lot_id"], r["face"], r["site_id"]) for r in rev_reps]
    )
    require(b1 == b2, f"Bootstrap permutation dependence: {b1} vs {b2}")
    ps_boot["paired_thickness_permeability_replicates"] = rev_reps
    check_case("T30", "Permutation-invariant 50-digit Decimal bootstrap: reversed site list bit-identical & passes non-authorizing",
               evaluate_polymer_brush_physics_screen(ps_boot), "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING", True)

    # Permeability mode, UIRF architecture, Cornell fiber, hyperoxic pO2, & OCR checks
    check_case("T31", "Explicit DIFFUSIVITY_TIMES_PARTITION (0.80*0.80=0.64 -> 0.6635 > 0.65) -> FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH",
               evaluate_polymer_brush_physics_screen(_make_polymer_spec(permeability_input_mode="DIFFUSIVITY_TIMES_PARTITION", d_l975=Decimal("0.80"), k_o2=Decimal("0.80"))),
               "FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", False)

    check_case("T32", "DIRECT_EFFECTIVE_PERMEABILITY with stray K_O2 (no double-multiply) -> FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION",
               evaluate_polymer_brush_physics_screen(_make_polymer_spec(permeability_input_mode="DIRECT_EFFECTIVE_PERMEABILITY", p_l975=Decimal("0.80"), k_o2=Decimal("0.80"))),
               "FAIL_INCONSISTENT_PERMEABILITY_REPRESENTATION", False)

    ps_xl = _make_polymer_spec()
    ps_xl["polymer_architecture"] = "CROSSLINKED_ZWITTERIONIC_HYDROGEL"
    check_case("T33", "UIRF US 11,814,526 B2: reject cross-linked zwitterionic hydrogel",
               evaluate_polymer_brush_physics_screen(ps_xl), "FAIL_UIRF_11814526_CROSSLINKED_HYDROGEL_FORBIDDEN", False)

    ps_co = _make_polymer_spec()
    ps_co["structural_fiber_zwitterionic_backbone"] = True
    check_case("T34", "Cornell US 12,559,867: reject zwitterionic-backbone structural fiber",
               evaluate_polymer_brush_physics_screen(ps_co), "FAIL_CORNELL_12559867_ZWITTERIONIC_STRUCTURAL_FIBER_FORBIDDEN", False)

    ps_hyp = _make_polymer_spec()
    ps_hyp["measured_coated_worst_face_po2_mmhg"] = Decimal("150.0")
    check_case("T35", "Reject physically impossible coated pO2=150 mmHg against 40 mmHg exterior bed",
               evaluate_polymer_brush_physics_screen(ps_hyp), "FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION", False)

    # T36 also covers the exact ceiling and one point above it per denominator.
    for denom, cap in (("PURE_ENDOCRINE", "3.9547"), ("WHOLE_PREP", "4.5479")):
        for value in (cap, cap + "00000000000001", "4.10"):
            ps_limit = _make_polymer_spec()
            ps_limit["measured_ocr_denominator"] = denom
            ps_limit["measured_lot_ocr_mult"] = None
            ps_limit["measured_lot_ocr_pmol_min_ieq"] = Decimal(value)
            ps_limit["oxygen_assay_conditions"]["islet_demand_pmol_min_ieq"] = Decimal(value)
            expected = ("FAIL_GATE46_LOT_OCR_EXCEEDS_GATE_RESP1_1P097X" if Decimal(value) > Decimal(cap)
                        else "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING")
            result = evaluate_polymer_brush_physics_screen(ps_limit)
            require(result["verdict"] == expected and result["release_authorizing"] is False,
                    f"T36 OCR cap mismatch at {denom} {value}: {result['verdict']}")
    ps_ocr = _make_polymer_spec()
    ps_ocr["measured_lot_ocr_mult"] = Decimal("0.001")
    check_case("T36", "Reject inconsistent OCR multiplier vs measured OCR",
               evaluate_polymer_brush_physics_screen(ps_ocr), "FAIL_INCONSISTENT_OCR_MULTIPLIER", False)

    # --- C. Strict Duplicate-Key JSON Parser, Verified-Domain Student-t, Live Pin Guard & Doc Parsers (T37–T42) ---
    dup_policy_json = b'{"product_id":"ISLET1_OPEN_DOPEN_V1","design_a_exposed":true,"design_a_exposed":false}'
    check_case("T37", "Strict JSON parser rejects conflicting top-level duplicate keys -> FAIL_GATE46_DUPLICATE_OR_MALFORMED_JSON",
               evaluate_track2_policy_and_hla_screen(dup_policy_json), "FAIL_GATE46_DUPLICATE_OR_MALFORMED_JSON", False)

    dup_nested_poly = _spec_to_json_bytes_lossless(_make_polymer_spec()).replace(
        b'"temperature_c":37.0', b'"temperature_c":99.0,"temperature_c":37.0', 1
    )
    check_case("T38", "Strict JSON parser rejects nested duplicate keys in polymer JSON -> FAIL_GATE46_DUPLICATE_OR_MALFORMED_JSON",
               evaluate_polymer_brush_physics_screen(dup_nested_poly), "FAIL_GATE46_DUPLICATE_OR_MALFORMED_JSON", False)

    # Exact Student-t verified domain [1e-6, 0.25]: df=61 vs Normal, df=1 at alpha=1e-6 Cauchy, & extreme tail 1e-13 rejected!
    t61 = _student_t_quantile(61, 0.025)
    require(abs(t61 - 1.999623585) < 1e-7, f"Student-t(61, 0.025) drift: {t61}")
    s62 = [Decimal("3.47") - Decimal("0.1185")] * 31 + [Decimal("3.47") + Decimal("0.1185")] * 31
    _, _, u62_dec = _student_t975_bounds_decimal(s62)
    require(u62_dec > Decimal("3.50"), f"df=61 exact Student-t must exceed 3.50, got {u62_dec}")
    cauchy_1e6 = math.tan(math.pi * (0.5 - 1e-6))
    t1_1e6 = _student_t_quantile(1, 1e-6)
    require(abs(t1_1e6 - cauchy_1e6) / cauchy_1e6 < 1e-9, f"df=1, alpha=1e-6 drift: {t1_1e6} vs {cauchy_1e6}")
    for bad_a in (1e-13, 1e-7, 0.0, -0.1, 0.26, 0.5, 1.0):
        must_raise(lambda a=bad_a: _student_t_quantile(1, a), ValueError, f"bad_alpha_{bad_a}")
    results.append({
        "test_id": "T39",
        "description": "Verified-domain Student-t: df=61 (3.500324>3.50), df=1 alpha=1e-6 Cauchy rel_err<1e-9, & out-of-domain tails (incl. 1e-13) rejected",
        "verdict": "VERIFIED_DOMAIN_STUDENT_T_PASS",
        "passed_assertion": True,
    })

    check_case("T40", "Pinned live owning-gate verifier fails closed on missing openislet_root",
               verify_pinned_live_owning_gate_pins(Path("/nonexistent_openislet_root_probe")),
               "FAIL_GATE46_UNVERIFIED_OWNING_GATE_SHA256", False)

    # Single-rounding regression for the table and regional summary.
    for old, new in (("57.54%", "57.53%"), ("+0.36–1.60 pp", "+0.36–1.59 pp")):
        must_raise(lambda: parse_and_verify_track2_table(iip_text.replace(old, new, 1), track2_math), RuntimeError, "T41_rounding")
    # 8 exact normalized Markdown parser mutation probes
    muts: list[tuple[str, Callable[[], None]]] = [
        ("cell_val", lambda: parse_and_verify_track2_table(iip_text.replace("| **T2A-1: `D-Open` Only (`PD-L1`-free)** | **`43.77%`** / `39.04%` |", "| **T2A-1: `D-Open` Only (`PD-L1`-free)** | **`99.99%`** / `39.04%` |", 1), track2_math)),
        ("hdr_swap", lambda: parse_and_verify_track2_table(iip_text.replace("`phi_inc=0.50` Mod / Lock", "`phi_inc=0.50` Lock / Mod", 1), track2_math)),
        ("uk_jp", lambda: parse_and_verify_track2_table(iip_text.replace("UK `45.36%`, JP `44.88%`", "JP `45.36%`, UK `44.88%`", 1), track2_math)),
        ("neg_pct", lambda: parse_and_verify_track2_table(iip_text.replace("**`43.77%`** / `39.04%`", "**`-43.77%`** / `39.04%`", 1), track2_math)),
        ("contradict_anc", lambda: parse_and_verify_track2_table(iip_text.replace("**`43.77%` ALL ancestries** (ancestry-invariant modeled eligibility; no-`X`, conditional)", "**`43.77%` ALL ancestries** (not universal; X-restricted)", 1), track2_math)),
        ("invert_disp", lambda: parse_and_verify_brush_table(gate_text.replace("**DIAGNOSTIC PASS** (`h <= 3.50`, `h_weq <= 4.67 <= 5.00`, baseline `dP <= 0.65`; binding measured coated `pO2 >= 15.0 mmHg` required)", "**DIAGNOSTIC PASS** (INVERTED FAIL)", 1), brush_bio)),
        ("dup_docket", lambda: parse_and_verify_docket_table(gate_text.replace("| **`FTO-02`** |", "| **`FTO-01`** |", 1))),
        ("swap_docket", lambda: parse_and_verify_docket_table(gate_text.replace(
            "**PROVISIONAL: DESIGN-AROUND PROPOSED (PENDING COUNSEL)**",
            "**PROVISIONAL: ZERO COMPONENT USE DECLARED (PENDING COUNSEL)**", 1))),
    ]
    for mlbl, mfn in muts:
        must_raise(mfn, RuntimeError, f"T41_{mlbl}")
    results.append({"test_id": "T41", "description": "8/8 exact normalized Markdown table & docket mutations caught fail-closed", "verdict": "CAUGHT_ALL_8_TABLE_MUTATIONS", "passed_assertion": True})

    # Raw-byte CRLF rejection & tampered Phase-1 receipt rejection
    lf_b = b'{"status":"ok"}\n'
    must_raise(lambda: verify_receipt_raw_bytes(lf_b.replace(b"\n", b"\r\n"), lf_b), RuntimeError, "T42_crlf")
    p1_obj = strict_json_loads(phase1_path.read_bytes(), parse_float_decimal=False)
    p1_tamp = copy.deepcopy(p1_obj)
    p1_tamp["live_baseline_parity"]["Wave7_6Arm_Central"]["modular_exact"] = 0.0
    must_raise(lambda: validate_shared_phase1_receipt_dict(p1_tamp, require_pinned_sha=False), RuntimeError, "T42_p1_tamper")
    results.append({"test_id": "T42", "description": "Raw-byte CRLF rejection & tampered shared Phase-1 receipt fail-closed", "verdict": "CAUGHT_CRLF_AND_PHASE1_TAMPER", "passed_assertion": True})

    # GRCh38 O-Null cytogenetics (chr15:B2M_KO + chr16:CIITA_KO separated) & physical upper bounds (bare_pore <= 100 um, loading <= 5000 IEQ/cm2/face)
    sp_onull_bad = _make_policy_spec(
        product_id="ISLET1_OPEN_ONULL_V1",
        target_arm="O-NULL",
        bank_origin="allogeneic_hiPSC",
        hla_c_allele="HLA_CLASS_I_II_NULL",
    )
    sp_onull_bad["edited_loci"] = [
        "chr7:ACTB_3UTR_EMCV-IRES_iCasp9",
        "chr15:B2M_KO_CIITA_KO",
        "chr4:CXCL10_KI(SERPINB9)",
    ]
    check_case("T43", "GRCh38 cytogenetics: O-Null requires separate chr15:B2M_KO + chr16:CIITA_KO (reject merged chr15:B2M_KO_CIITA_KO)",
               evaluate_track2_policy_and_hla_screen(sp_onull_bad), "FAIL_GATE46_CONSTRUCT_VARIANT_LOCI_MISMATCH", False)

    r_pore_100 = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(_make_polymer_spec(bare_pore=Decimal("100.0"))))
    require(r_pore_100["verdict"] == "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING" and r_pore_100["structural_check_passed"] is True, f"T44 inclusive 100.0 um failed: {r_pore_100}")
    for bad_pore in (Decimal("100.00000000000000001"), Decimal("10000.0"), Decimal("1e50")):
        r_bp = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(_make_polymer_spec(bare_pore=bad_pore)))
        require(r_bp["verdict"] == "FAIL_GATE46_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS" and r_bp["structural_check_passed"] is False, f"T44 bare_pore={bad_pore} not blocked: {r_bp}")
    ps_load_hi = _make_polymer_spec()
    ps_load_hi["oxygen_assay_conditions"]["loading_ieq_per_cm2_per_face"] = Decimal("1e50")
    r_lh = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_load_hi))
    require(r_lh["verdict"] == "FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION" and r_lh["structural_check_passed"] is False, f"T44 loading=1e50 not blocked: {r_lh}")
    results.append({
        "test_id": "T44",
        "description": "Physical upper bounds: bare_pore_aperture_l95_um > 100.0 um (100.00000000000000001, 10000.0, 1e50) -> FAIL_GATE46_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS (100.0 inclusive passes) & loading=1e50 -> FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION",
        "verdict": "CAUGHT_PHYSICAL_UPPER_BOUND_BREACHES",
        "passed_assertion": True,
    })

    # T45: Closed canonical Track-2 fallback allowlist (rejects B-4, GATE-41 B-4, OFFGRID_GUARD_029, unknown, trailing blank)
    for bms_fb in ("B-4", "GATE-41 B-4", "B-0a", "B-0b", "B-3", "OFFGRID_GUARD_029"):
        sp_fb = _make_policy_spec()
        sp_fb["contingency_fallback_gates"] = [bms_fb]
        r_fb = evaluate_track2_policy_and_hla_screen(sp_fb)
        require(r_fb["verdict"] == "FAIL_TRACK2_BMS_DEUCRAVACITINIB_FORBIDDEN" and r_fb["structural_check_passed"] is False, f"T45 {bms_fb} not blocked: {r_fb}")
    sp_fb_p = _make_policy_spec()
    sp_fb_p["contingency_fallback_gates"] = ["GATE-40_PIRFENIDONE"]
    require(evaluate_track2_policy_and_hla_screen(sp_fb_p)["verdict"] == "FAIL_GATE46_RETIRED_DRUG_COATING_FORBIDDEN", "T45 GATE-40_PIRFENIDONE not blocked")
    for bad_fb in ("UNKNOWN_FALLBACK_X", "TRACK2_LINEAR_BRUSH_REOPTIMIZATION ", "NONE", "GATE-42"):
        sp_fb_u = _make_policy_spec()
        sp_fb_u["contingency_fallback_gates"] = [bad_fb]
        r_fbu = evaluate_track2_policy_and_hla_screen(sp_fb_u)
        require(r_fbu["verdict"] == "FAIL_GATE46_UNRECOGNIZED_OR_FORBIDDEN_FALLBACK_GATE" and r_fbu["structural_check_passed"] is False, f"T45 unknown {bad_fb} not blocked: {r_fbu}")
    sp_fb_ok = _make_policy_spec()
    sp_fb_ok["contingency_fallback_gates"] = ["TRACK2_LINEAR_BRUSH_REOPTIMIZATION"]
    r_fbok = evaluate_track2_policy_and_hla_screen(sp_fb_ok)
    require(r_fbok["verdict"] == "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING" and r_fbok["structural_check_passed"] is True, f"T45 allowed Track-2 fallback failed: {r_fbok}")
    results.append({
        "test_id": "T45",
        "description": "Closed Track-2 fallback allowlist rejects B-4/GATE-41 B-4/OFFGRID_GUARD_029, GATE-40_PIRFENIDONE, & unrecognized/padded IDs while allowing canonical Track-2 drug-free IDs",
        "verdict": "CLOSED_FALLBACK_ALLOWLIST_VERIFIED",
        "passed_assertion": True,
    })

    # T46: Exact rational Fraction equivalence between product-mode (d*k) & direct-mode (p=d*k) at 60-digit precision + bath/temp exact edges + Student-t df<=100_000 domain
    d_exact = Decimal("0.812345678901234567890123456789")
    k_exact = Decimal("0.923456789012345678901234567891")
    p_exact_f = Fraction(d_exact) * Fraction(k_exact)
    p_exact_dec = Decimal(f"0.{p_exact_f.numerator:060d}")
    require(Fraction(p_exact_dec) == p_exact_f, "T46 exact 60-digit decimal setup failed")
    # Exact threshold thickness h_crit where (h / p_exact_f) * FICK_SLOPE_FRAC == 0.65 exactly
    h_crit_f = (BRUSH_MAX_DP_O2_FRAC * p_exact_f) / FICK_SLOPE_FRAC
    with localcontext() as ctx:
        ctx.prec = 45
        ctx.rounding = ROUND_FLOOR
        h_pass_dec = Decimal(h_crit_f.numerator) / Decimal(h_crit_f.denominator)
        ctx.rounding = ROUND_CEILING
        h_fail_dec = Decimal(h_crit_f.numerator) / Decimal(h_crit_f.denominator)
    require(Fraction(h_pass_dec) <= h_crit_f < Fraction(h_fail_dec), "T46 razor bracket setup failed")
    for h_probe, exp_v, exp_ok in (
        (h_pass_dec, "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING", True),
        (h_fail_dec, "FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH", False),
    ):
        for umeth in ("BONFERRONI_SIMULTANEOUS_97P5_EACH", "JOINT_BOOTSTRAP_95_CONSERVATIVE"):
            ps_dir = _make_polymer_spec(constant_exact_h=h_probe, p_l975=p_exact_dec, permeability_input_mode="DIRECT_EFFECTIVE_PERMEABILITY", uncertainty_method=umeth)
            ps_prd = _make_polymer_spec(constant_exact_h=h_probe, permeability_input_mode="DIFFUSIVITY_TIMES_PARTITION", d_l975=d_exact, k_o2=k_exact, uncertainty_method=umeth)
            for rep in ps_prd["paired_thickness_permeability_replicates"]:
                rep["d_rel"] = d_exact
                rep["k_o2"] = k_exact
            if umeth == "JOINT_BOOTSTRAP_95_CONSERVATIVE":
                with localcontext() as ctx:
                    ctx.prec = 60
                    ctx.rounding = ROUND_FLOOR
                    hw_f = Fraction(h_probe) / p_exact_f
                    hw_d = Decimal(hw_f.numerator) / Decimal(hw_f.denominator)
                ps_dir["paired_bootstrap_h_weq_u95_um"] = hw_d
                ps_prd["paired_bootstrap_h_weq_u95_um"] = hw_d
            r_d = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_dir))
            r_p = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_prd))
            require(r_d["verdict"] == exp_v and r_p["verdict"] == exp_v and r_d["structural_check_passed"] is exp_ok and r_p["structural_check_passed"] is exp_ok,
                    f"T46 product vs direct divergence ({umeth}, exp={exp_v}): dir={r_d} prd={r_p}")
    # Exact bath & temperature 30-digit edges
    for cond_k, ok_v, bad_v in (
        ("exterior_po2_mmhg", Decimal("40.5"), Decimal("40.500000000000000000000000000001")),
        ("temperature_c", Decimal("37.5"), Decimal("37.500000000000000000000000000001")),
    ):
        ps_ok_c = _make_polymer_spec()
        ps_ok_c["oxygen_assay_conditions"][cond_k] = ok_v
        require(evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_ok_c))["structural_check_passed"] is True, f"T46 {cond_k}={ok_v} must pass")
        ps_bad_c = _make_polymer_spec()
        ps_bad_c["oxygen_assay_conditions"][cond_k] = bad_v
        require(evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_bad_c))["verdict"] == "FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION", f"T46 {cond_k}={bad_v} must fail")
    # Verified Student-t df upper domain [1, 100_000]
    t_100k = _student_t_quantile(100_000, 0.025)
    require(abs(t_100k - 1.959987707535) < 1e-10, f"T46 df=100000 accuracy drift: {t_100k}")
    for bad_df in (0, -5, 100_001, 10 ** 9, 10 ** 15):
        must_raise(lambda d=bad_df: _student_t_quantile(d, 0.025), ValueError, f"T46_bad_df_{bad_df}")
    results.append({
        "test_id": "T46",
        "description": "Exact rational Fraction equivalence across product-mode (d*k) vs direct-mode (60-digit razor edges, Bonferroni+Bootstrap), 30-digit bath/temp edges, & Student-t verified df in [1, 100_000]",
        "verdict": "EXACT_RATIONAL_EQUIVALENCE_AND_DF_DOMAIN_VERIFIED",
        "passed_assertion": True,
    })

    # T47: Upfront type validation (list/dict product_id -> typed FAIL, zero TypeError), negative demand BEFORE OCR reconciliation, & zero-slack min(coated)==worst_face
    for bad_pid in (["ISLET1_OPEN_DOPEN_V1"], {"id": "ISLET1_OPEN_DOPEN_V1"}, 123):
        ps_t = _make_polymer_spec()
        ps_t["product_id"] = bad_pid
        r_t = evaluate_polymer_brush_physics_screen(ps_t)
        require(r_t["verdict"] == "FAIL_GATE46_POLYMER_ARTICLE_MISMATCH" and r_t["structural_check_passed"] is False, f"T47 bad product_id={bad_pid!r} failed: {r_t}")
    ps_neg = _make_polymer_spec()
    ps_neg["measured_lot_ocr_pmol_min_ieq"] = Decimal("0.00005")
    ps_neg["measured_lot_ocr_mult"] = None
    ps_neg["oxygen_assay_conditions"]["islet_demand_pmol_min_ieq"] = Decimal("-0.00001")
    require(evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_neg))["verdict"] == "FAIL_GATE46_INVALID_OXYGEN_ASSAY_CONDITION", "T47 negative demand not blocked")
    ps_o2_slack = _make_polymer_spec()
    ps_o2_slack["measured_coated_worst_face_po2_mmhg"] = Decimal("21.5005")
    require(evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_o2_slack))["verdict"] == "FAIL_GATE46_OXYGEN_MEASUREMENT_CONTRADICTION", "T47 min-O2 0.0005 slack not blocked")
    results.append({
        "test_id": "T47",
        "description": "Typed fail-closed handling for array/dict product_id (0 TypeError), negative demand rejected before OCR reconciliation, & exact zero-slack min(coated)==worst_face",
        "verdict": "TYPED_DOMAIN_AND_EXACT_MIN_O2_VERIFIED",
        "passed_assertion": True,
    })

    # T48: Per-row docket patent/assignee cell swap detection (Iowa <-> Cornell) & contradictory pirfenidone re-admission sentence detection
    swapped_gate = gate_text.replace("US 11,814,526 B2", "__TMP_SWAP_PAT__").replace(
        "US 12,559,867", "US 11,814,526 B2").replace("__TMP_SWAP_PAT__", "US 12,559,867")
    must_raise(lambda: parse_and_verify_docket_table(swapped_gate), RuntimeError, "T48_iowa_cornell_swap")
    for marker in ("US 2018/0044686 A1", "US 2022/0325289 A1", "2039-05-31",
                   "2041-07-30", "2035-02-15", "terminal disclaimer"):
        changed = gate_text.replace(marker, "MISSING")
        require(changed != gate_text, f"Missing T48 docket fixture {marker}")
        must_raise(lambda: parse_and_verify_docket_table(changed), RuntimeError, f"T48_docket_{marker}")
    for bad_sent in (
        "Track 2 permits pirfenidone elution on R3P-Open as a contingency.",
        "Track 2 arms permit pirfenidone coatings.",
        "R3P-Open uses pirfenidone coating when brush thickness drifts.",
        "Pirfenidone is re-admitted on Track 2.",
        "Pirfenidone-eluting coatings remain permitted on Track 2 as a Stage-0 fallback.",
        "Pirfenidone coatings are permitted on Track 2.",
        "Pirfenidone anti-fibrotic eluting coatings are optional fallback backups for Track 2.",
    ):
        must_raise(lambda s=bad_sent: _check_normative_drug_exclusions("PROBE", iip_text + "\n" + s + "\n"), RuntimeError, "T48_pirf_contradiction")
    results.append({
        "test_id": "T48",
        "description": "Documentary guards catch Iowa<->Cornell per-row docket cell swaps and contradictory pirfenidone re-admission sentences",
        "verdict": "DOCKET_ROW_BINDING_AND_DRUG_CONTRADICTION_VERIFIED",
        "passed_assertion": True,
    })

    # T49: Distinct --verify-live-owners CLI flag exposure & mutual-exclusion parser check
    cli_p = build_arg_parser()
    ns_live = cli_p.parse_args(["--verify-live-owners", "--openislet-root", "/nonexistent_openislet_root_probe"])
    require(ns_live.verify_live_owners is True and ns_live.openislet_root == Path("/nonexistent_openislet_root_probe"), "T49 CLI parse failed")
    results.append({
        "test_id": "T49",
        "description": "Distinct read-only --verify-live-owners --openislet-root CLI interface exposed separately from offline receipt commands",
        "verdict": "DISTINCT_LIVE_OWNER_CLI_VERIFIED",
        "passed_assertion": True,
    })

    # T50: Active CCL22 with bare boolean ccl22_counsel_clearance_verified=True MUST HOLD offline (never structural PASS)
    sp_ccl_decl = _make_policy_spec()
    sp_ccl_decl["ccl22_activated"] = True
    sp_ccl_decl["ccl22_counsel_clearance_verified"] = True
    r_ccl_decl = evaluate_track2_policy_and_hla_screen(sp_ccl_decl)
    require(
        r_ccl_decl["verdict"] == "HOLD_CCL22_ACTIVE_COUNSEL_EVIDENCE_REQUIRED"
        and r_ccl_decl["structural_check_passed"] is False
        and r_ccl_decl.get("counsel_clearance_provenance_verified") is False,
        f"T50 active CCL22 bare boolean declaration not held: {r_ccl_decl}",
    )
    results.append({
        "test_id": "T50",
        "description": "Active CCL22 with bare boolean ccl22_counsel_clearance_verified=True returns HOLD_CCL22_ACTIVE_COUNSEL_EVIDENCE_REQUIRED (counsel_clearance_provenance_verified=False)",
        "verdict": "HOLD_CCL22_ACTIVE_COUNSEL_EVIDENCE_REQUIRED",
        "passed_assertion": True,
    })

    # T51: Canonical patent-ID boundary matching (rejects US 8,048,9990 for US 8,048,999 & US 12,559,8670 for US 12,559,867) & elliptical pirfenidone admissions
    must_raise(lambda: parse_and_verify_docket_table(gate_text.replace("US 8,048,999", "US 8,048,9990")), RuntimeError, "T51_us80489990")
    must_raise(lambda: parse_and_verify_docket_table(gate_text.replace("US 12,559,867", "US 12,559,8670")), RuntimeError, "T51_us125598670")
    for ell_sent in (
        "Pirfenidone optional on Track 2.",
        "Pirfenidone permitted for R3P-Open.",
        "Track 2 fallback: pirfenidone coating.",
        "R3P-Open with pirfenidone elution.",
        "Track 2 contingency: deucravacitinib.",
    ):
        must_raise(lambda s=ell_sent: _check_normative_drug_exclusions("PROBE", iip_text + "\n" + s + "\n"), RuntimeError, "T51_elliptical")
    results.append({
        "test_id": "T51",
        "description": "Canonical patent-ID boundary extraction rejects US 8,048,9990 / US 12,559,8670 near-matches and pattern-based lint catches elliptical pirfenidone/deucravacitinib admissions",
        "verdict": "CANONICAL_PATENT_BOUNDARY_AND_ELLIPTICAL_LINT_VERIFIED",
        "passed_assertion": True,
    })

    # T52: Bootstrap-mode worst_face_o2 & worst_lot_o2 rank by active unrounded paired bootstrap bound (NOT rounded marginal t ratio!)
    face_a_pairs = [
        (Decimal("3.05"), Decimal("0.71")),
        (Decimal("3.12"), Decimal("0.725")),
        (Decimal("3.20"), Decimal("0.745")),
        (Decimal("3.28"), Decimal("0.765")),
        (Decimal("3.35"), Decimal("0.78")),
    ]
    face_b_pairs = [
        (Decimal("3.4183"), Decimal("0.76")),
        (Decimal("3.4183"), Decimal("0.76")),
        (Decimal("3.4183"), Decimal("0.76")),
        (Decimal("3.4184"), Decimal("0.76")),
        (Decimal("3.4184"), Decimal("0.76")),
    ]
    ps_br = _make_polymer_spec(uncertainty_method="JOINT_BOOTSTRAP_95_CONSERVATIVE")
    idx_by_lot_face: dict[tuple[str, str], int] = {}
    for rep in ps_br["paired_thickness_permeability_replicates"]:
        lf = (rep["lot_id"], rep["face"])
        pos = idx_by_lot_face.get(lf, 0)
        idx_by_lot_face[lf] = pos + 1
        if rep["lot_id"] == "LOT-T2-0001":
            h_v, p_v = face_a_pairs[pos] if rep["face"] == "face_a" else face_b_pairs[pos]
        elif rep["lot_id"] == "COAT-LOT-02":
            h_v, p_v = face_a_pairs[pos]
        else:
            h_v, p_v = face_b_pairs[pos]
        rep["h_um"] = h_v
        rep["p_rel"] = p_v
    all_keys = [(r["lot_id"], r["face"], r["site_id"]) for r in ps_br["paired_thickness_permeability_replicates"]]
    all_hs = [Fraction(r["h_um"]) for r in ps_br["paired_thickness_permeability_replicates"]]
    all_ps = [Fraction(r["p_rel"]) for r in ps_br["paired_thickness_permeability_replicates"]]
    _, _, pool_h_u = _student_t975_bounds_exact(all_hs)
    _, pool_p_l, _ = _student_t975_bounds_exact(all_ps)
    pool_boot = _deterministic_paired_bootstrap_h_weq_u95_exact(all_hs, all_ps, site_keys=all_keys)
    with localcontext() as ctx:
        ctx.prec = 30
        ps_br["hydrated_thickness_u975_um"] = Decimal(pool_h_u.numerator) / Decimal(pool_h_u.denominator)
        ps_br["measured_relative_permeability_l975_p_over_pw"] = Decimal(pool_p_l.numerator) / Decimal(pool_p_l.denominator)
        ps_br["measured_relative_permeability_mean_p_over_pw"] = Decimal("0.80")
        ps_br["paired_bootstrap_h_weq_u95_um"] = Decimal(pool_boot.numerator) / Decimal(pool_boot.denominator)
    r_br = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(ps_br))
    require(
        r_br["verdict"] == "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING"
        and r_br["structural_check_passed"] is True
        and r_br["diagnostic_planar_o2"]["worst_ranking_basis"] == "unrounded_paired_bootstrap_h_weq_u95_fraction"
        and r_br["diagnostic_planar_o2"]["worst_face_o2"]["derived_paired_bootstrap_h_weq_u95_um"] == 4.4979
        and r_br["diagnostic_planar_o2"]["worst_lot_o2"]["scope"] == "lot:COAT-LOT-03",
        f"T52 bootstrap active-bound ranking failed: {r_br}",
    )
    results.append({
        "test_id": "T52",
        "description": "Bootstrap-mode worst_face_o2 & worst_lot_o2 rank by active unrounded paired bootstrap bound (selects 4.4979 um over 4.2987 um despite higher marginal t ratio 4.7199 um)",
        "verdict": "ACTIVE_UNROUNDED_WORST_RANKING_VERIFIED",
        "passed_assertion": True,
    })

    # T53: FTO-13 dependency tagging, paired FTO-13-excluded Track-2C arithmetic (-1.3079..-2.4236 pp; 63.4301%->61.8007%), & FTO-13 docket regression guard
    fto13_dep_codes = sorted(k for k, v in track2_math["scenarios"].items() if v["pending_fto_13_b2m_pdl1_dependency"])
    require(fto13_dep_codes == ["T2C-2", "T2C-2-noX", "T2C-3", "T2C-3-noX"], f"T53 FTO-13 dependency set mismatch: {fto13_dep_codes}")
    fto13_sens = track2_math["ancestry_patient_cure"]["fto_13_b2m_pdl1_sensitivity"]
    require(
        fto13_sens["top_x_eligible_with_fto13_pct"] == 63.4301
        and fto13_sens["top_x_eligible_fto13_excluded_pct"] == 61.8007
        and fto13_sens["top_no_x_with_fto13_pct"] == 62.2319
        and fto13_sens["top_no_x_fto13_excluded_pct"] == 59.8083
        and fto13_sens["min_abs_delta_pp"] == 1.3079
        and fto13_sens["max_abs_delta_pp"] == 2.4236
        and fto13_sens["paired_deltas_phi_0p50"]["T2C-2-noX"]["delta_pp"] == -1.9455
        and fto13_sens["paired_deltas_phi_0p50"]["T2C-2"]["delta_pp"] == -1.3079
        and fto13_sens["paired_deltas_phi_0p50"]["T2C-3-noX"]["delta_pp"] == -2.4236
        and fto13_sens["paired_deltas_phi_0p50"]["T2C-3"]["delta_pp"] == -1.6294,
        f"T53 FTO-13 sensitivity mismatch: {fto13_sens}",
    )
    fto13_reverted_gate = gate_text.replace(
        "**PROVISIONAL: ZERO USE IN 2A/2B & `PD-L1`-FREE `O-Null`; CONDITIONAL `FTO-13` DEPENDENCY ON `+PD-L1 O-Null` / PRIOR-ART WATCH (PENDING COUNSEL)**",
        "**PROVISIONAL: ZERO COMPONENT USE / PRIOR-ART WATCH (PENDING COUNSEL)**",
        1,
    )
    require(fto13_reverted_gate != gate_text, "T53 FTO-13 reversion probe setup failed")
    must_raise(lambda: parse_and_verify_docket_table(fto13_reverted_gate), RuntimeError, "T53_fto13_reversion")
    results.append({
        "test_id": "T53",
        "description": "FTO-13 dependency tagging (exact 4 +PD-L1 O-Null rows), paired FTO-13-excluded Track-2C replay (-1.3079..-2.4236 pp; 63.4301%->61.8007%), & FTO-13 docket regression guard",
        "verdict": "FTO13_ALIGNMENT_AND_PAIRED_EXCLUSION_VERIFIED",
        "passed_assertion": True,
    })

    # T54: Exact analytical conjunction ceiling at P_L975 = 0.75 Pw (Fraction 272415/79094 = 3.44419298556... um) vs 3.44 um rounded 2-decimal display target
    for h_ok in (Decimal("3.44"), Decimal("3.443"), Decimal("3.44419298556")):
        r_ok = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(_make_polymer_spec(constant_exact_h=h_ok, p_l975=Decimal("0.75"))))
        require(r_ok["verdict"] == "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING" and r_ok["structural_check_passed"] is True, f"T54 h={h_ok}@0.75 must pass: {r_ok}")
    r_hi = evaluate_polymer_brush_physics_screen(_spec_to_json_bytes_lossless(_make_polymer_spec(constant_exact_h=Decimal("3.44419298557"), p_l975=Decimal("0.75"))))
    require(r_hi["verdict"] == "FAIL_GATE46_O2_TRANSPORT_ENVELOPE_BREACH" and r_hi["structural_check_passed"] is False, f"T54 h=3.44419298557@0.75 must fail: {r_hi}")
    results.append({
        "test_id": "T54",
        "description": "Exact analytical conjunction ceiling at 0.75 Pw (Fraction 272415/79094 = 3.44419298556... um): 3.443 & 3.44419298556 pass, 3.44419298557 fails (3.44 um is rounded 2-decimal display target)",
        "verdict": "EXACT_0P75_ANALYTICAL_CEILING_VERIFIED",
        "passed_assertion": True,
    })

    # T55: R2-LATE-03 Track 2 v2 / Open-M / R2-Open 18-pair topology coverage + strict v1/v2 identity non-interchangeability
    v2_dopen = _make_policy_spec(
        product_id="D-Open-v2",
        target_arm="Open-S",
        route="4A-OpenV3",
        gate_source="GATE-46-FTO",
        bank_origin="autologous_hiPSC",
    )
    r_v2_dopen = evaluate_track2_policy_and_hla_screen(v2_dopen)
    require(
        r_v2_dopen["verdict"] == "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING"
        and r_v2_dopen["release_authorizing"] is False,
        f"T55 D-Open-v2/4A-OpenV3 must pass non-authorizing: {r_v2_dopen}",
    )
    v2_armz = _make_policy_spec(
        product_id="Arm-Z-Open-EP",
        target_arm="Arm-Z-Open-EP",
        route="4A-OpenV3",
        gate_source="GATE-46-FTO",
        bank_origin="allogeneic_EnSC",
    )
    r_v2_armz = evaluate_track2_policy_and_hla_screen(v2_armz)
    require(
        r_v2_armz["verdict"] == "HOLD_GATE46_DEFERRED_V2_IDENTITY"
        and r_v2_armz["release_authorizing"] is False,
        f"T55 Arm-Z-Open-EP/4A-OpenV3 must remain held: {r_v2_armz}",
    )
    v1_openm_r2 = _make_policy_spec(
        product_id="ISLET1_OPEN_OHAPLO_V1",
        target_arm="Open-M",
        route="R2-Open",
        gate_source="GATE-46-OHAPLO",
        bank_origin="allogeneic_hiPSC",
    )
    r_v1_openm = evaluate_track2_policy_and_hla_screen(v1_openm_r2)
    require(
        r_v1_openm["verdict"] == "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING"
        and r_v1_openm["release_authorizing"] is False,
        f"T55 ISLET1_OPEN_OHAPLO_V1/R2-Open must pass non-authorizing: {r_v1_openm}",
    )
    # Cross-version construct swap must fail closed (v1 construct on v2 product, and vice versa)
    bad_swap_1 = dict(v2_dopen, construct_id="DOPEN_ACTB_ICASP8_CXCL10_SERPINB9_V1", edited_loci=list(CONSTRUCT_CANONICAL_EDITED_LOCI["DOPEN_ACTB_ICASP8_CXCL10_SERPINB9_V1"]))
    r_swap1 = evaluate_track2_policy_and_hla_screen(bad_swap_1)
    require(r_swap1["verdict"] == "FAIL_GATE46_CONSTRUCT_VARIANT_LOCI_MISMATCH", f"T55 v1-on-v2 swap must fail: {r_swap1}")
    bad_allo_r4open = dict(v2_armz, route="R4-Open")
    r_allo_r4o = evaluate_track2_policy_and_hla_screen(bad_allo_r4open)
    require(r_allo_r4o["verdict"] == "FAIL_GATE46_INCOMPATIBLE_GATE_PRODUCT_ROUTE", f"T55 allo R4-Open must fail: {r_allo_r4o}")
    results.append({
        "test_id": "T55",
        "description": "R2-LATE-03 18-pair Open-Track topology coverage (D-Open-v2/4A-OpenV3, Arm-Z-Open-EP/4A-OpenV3, ISLET1_OPEN_OHAPLO_V1/R2-Open) with strict v1/v2 construct isolation and allo R4-Open rejection",
        "verdict": "TRACK2_V2_18PAIR_COVERAGE_AND_ISOLATION_VERIFIED",
        "passed_assertion": True,
    })

    # T56: R2-LEGAL-01/02/03 & R2-FTO-02 docket regression checks (reject withdrawn US 6,911,227 & ViaCyte port-welding rationale)
    require("US 6,911,227" not in EXPECTED_DOCKET_ROW_BINDINGS["FTO-12"][0], "T56 FTO-12 must not bind withdrawn US 6,911,227")
    require("US 9,540,626 B2" in EXPECTED_DOCKET_ROW_BINDINGS["FTO-14"][0], "T56 FTO-14 must bind US 9,540,626 B2")
    require("Trustees of the University of Pennsylvania" in EXPECTED_DOCKET_ROW_BINDINGS["FTO-14"][1], "T56 FTO-14 must bind UPenn assignee")
    require("University of Washington" in EXPECTED_DOCKET_ROW_BINDINGS["FTO-11"][1], "T56 FTO-11 must bind University of Washington co-assignee")
    require("2039-05-16" in DOCKET_TERM_MARKERS["FTO-11"], "T56 FTO-11 must enforce 2039-05-16 US base reference date")
    results.append({
        "test_id": "T56",
        "description": "R2-LEGAL-01/02/03 & R2-FTO-02 docket bindings verified (FTO-11 2039-05-16/UW, FTO-12 US 6,911,227 withdrawn, FTO-14 US 9,540,626 B2/UPenn, FTO-15 port-welding rationale rejected)",
        "verdict": "FTO_DOCKET_REMEDIATION_BINDINGS_VERIFIED",
        "passed_assertion": True,
    })

    return {"total_tests": len(results), "passed_tests": len(results), "cases": results}


def ast_audit_self() -> dict[str, Any]:
    src = read_utf8_lf_only(Path(__file__))
    tree = ast.parse(src, filename=Path(__file__).name)
    assert_nodes = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    bare_excepts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None]
    tempfile_imports = [
        n.lineno for n in ast.walk(tree)
        if (isinstance(n, ast.Import) and any(a.name == "tempfile" for a in n.names))
        or (isinstance(n, ast.ImportFrom) and n.module == "tempfile")
    ]
    spec_calls = [
        n.lineno for n in ast.walk(tree)
        if isinstance(n, ast.Attribute) and n.attr == "spec_from_file_location"
    ]
    require(len(assert_nodes) == 0, f"Forbidden ast.Assert at {assert_nodes}")
    require(len(bare_excepts) == 0, f"Forbidden bare except at {bare_excepts}")
    require(len(tempfile_imports) == 0, f"Forbidden tempfile import at {tempfile_imports}")
    require(len(spec_calls) == 0, f"Forbidden spec_from_file_location at {spec_calls}")
    return {
        "ast_assert_count": 0,
        "bare_except_count": 0,
        "tempfile_import_count": 0,
        "spec_from_file_location_count": 0,
        "zero_assert_fail_closed_verified": True,
        "zero_disk_io_check_mode_verified": True,
    }


def _extract_dec_pin_text(dec_md_path: Path, mode: str) -> tuple[str, str]:
    """Return (dec151_text, dec151_plus_amendments_text) for DEC-151 Phase-1 lock & DEC-151/DEC-167 receipt pin."""
    raw = read_utf8_lf_only(dec_md_path)
    if mode == "frozen":
        return raw, raw
    idx = raw.find("## DEC-151")
    require(idx >= 0, f"DEC-151 section not found in {dec_md_path.name}")
    tail = raw[idx:]
    m = re.search(r"\n## DEC-152\b", tail)
    dec151 = tail[:m.start()] if m else tail
    # Also allow dated Round-2 governance amendment (DEC-167+) to pin the amended installed receipt digest
    idx_167 = raw.find("## DEC-167")
    dec_amend = raw[idx_167:] if idx_167 >= 0 else ""
    return dec151, (dec151 + "\n" + dec_amend) if dec_amend else dec151


def _reconcile_open_track_topology_pairs(mode: str, repo_root: Path | None) -> dict[str, Any]:
    """R2-LATE-03: Static reconciliation of GATE-46 supported pairs vs active 18-pair topology."""
    v2_active_pairs = sorted(
        f"{p}|{r}"
        for (p, r) in PRODUCT_ROUTE_ALLOWED_GATE_SOURCES
        if p in ("D-Open-v2", "O-Null-v2", "X-Open-v2", "O-miR-Open", "Arm-Z-Open-EP")
    )
    v1_regional_fallback_pairs = sorted(
        f"{p}|{r}"
        for (p, r) in PRODUCT_ROUTE_ALLOWED_GATE_SOURCES
        if p == "ISLET1_OPEN_OHAPLO_V1" and r in ("R3P-Open", "R2-Open")
    )
    v1_archival_pairs = sorted(
        f"{p}|{r}"
        for (p, r) in PRODUCT_ROUTE_ALLOWED_GATE_SOURCES
        if f"{p}|{r}" not in set(v2_active_pairs) and f"{p}|{r}" not in set(v1_regional_fallback_pairs)
    )
    expected_18_active = sorted(v2_active_pairs + v1_regional_fallback_pairs)
    require(len(expected_18_active) == 18, f"Expected 18 active Open-Track topology pairs, got {len(expected_18_active)}")

    topology_checked = False
    if mode == "installed":
        root = repo_root.resolve() if repo_root is not None else BASE_DIR.parent
        topo_path = root / "data" / "protocols" / "stage0_master_gate_topology_v0.9.1.json"
        if topo_path.is_file():
            topo_data = strict_json_loads(topo_path.read_bytes(), parse_float_decimal=False)
            topo_open_pairs: list[str] = []
            for arm_cfg in topo_data.get("arm_applicability_matrix", {}).values():
                if isinstance(arm_cfg, Mapping) and arm_cfg.get("track") == "open":
                    pid = arm_cfg.get("product_id")
                    for rt in arm_cfg.get("allowed_routes", []):
                        topo_open_pairs.append(f"{pid}|{rt}")
            topo_open_pairs = sorted(set(topo_open_pairs))
            require(
                topo_open_pairs == expected_18_active,
                f"R2-LATE-03 topology drift: topology has {topo_open_pairs!r}, verifier has {expected_18_active!r}",
            )
            topology_checked = True

    return {
        "active_topology_open_track_pair_count": len(expected_18_active),
        "v2_active_supported_pairs": v2_active_pairs,
        "v1_regional_fallback_supported_pairs": v1_regional_fallback_pairs,
        "v1_archival_non_interchangeable_pairs": v1_archival_pairs,
        "topology_file_reconciled_in_installed_mode": topology_checked,
        "v2_gate39_registration_status": "UNRESOLVED_DEFERRED_TO_GOVERNED_GATE39_AMENDMENT",
        "release_authorizing": False,
        "qualification_credit": 0.0,
    }


def _extract_dec151_text(dec_md_path: Path, mode: str) -> str:
    dec151, _ = _extract_dec_pin_text(dec_md_path, mode)
    return dec151


def build_receipt(
    mode: str = "frozen",
    repo_root: Path | None = None,
    phase1_receipt: Path | None = None,
) -> tuple[dict[str, Any], dict[str, Path]]:
    paths = resolve_layout_paths(mode, repo_root, phase1_receipt)
    for k in ("iip_md", "gate_md", "dec_md"):
        require(paths[k].is_file(), f"Missing {paths[k].name}")

    iip_text = read_utf8_lf_only(paths["iip_md"])
    gate_text = read_utf8_lf_only(paths["gate_md"])
    dec_text = _extract_dec151_text(paths["dec_md"], mode)

    phase1_parity = load_and_verify_shared_phase1_receipt(paths["phase1_receipt"])

    a_h1, a_h2, a_h3, a_h4 = BOOKING_A_TRACK1_EXACT["design_a_marginals"]
    design_a_calc_pct = round(a_h1 * a_h2 * a_h3 * a_h4 * 100.0, 4)
    require(abs(design_a_calc_pct - BOOKING_A_TRACK1_EXACT["design_a_standalone_pct"]) < 1e-9, "Design A standalone mismatch")

    ast_res = ast_audit_self()
    track2_math = compute_all_track2_scenarios()
    brush_bio = compute_brush_biophysics_table()
    self_tests = run_fail_closed_self_tests(iip_text, gate_text, track2_math, brush_bio, paths["phase1_receipt"])
    doc_audit = audit_documents(iip_text, gate_text, dec_text, track2_math, brush_bio, scan_root=paths["scan_root"])

    normative_doc_sha256 = {
        paths["iip_md"].name: hashlib.sha256(iip_text.encode("utf-8")).hexdigest(),
        paths["gate_md"].name: hashlib.sha256(gate_text.encode("utf-8")).hexdigest(),
    }

    receipt: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "verifier_version": VERIFIER_VERSION,
        "pre_lab_verifier_scope": {
            "scope_summary": (
                "Stage-0 pre-lab deterministic biophysics, portfolio probability, Track-2 policy firewall, "
                "variant-specific construct-loci, governed 22-allele HLA-C->KIR mapping, documentary "
                "terminology/table consistency, and read-once SHA-256 live owning-gate pin verifier."
            ),
            "local_gate39_or_gate45_proxy_implemented": False,
            "offline_legal_fto_simulator_implemented": False,
            "offline_wetlab_cohort_simulator_implemented": False,
            "sole_binding_gate39_owner": "scripts/verify_iip0060_cuff_stratum_coverage_gate.py",
            "sole_binding_gate45_gate32_owners": [
                "scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py",
                "scripts/verify_iip0050_islet_shield_coverage_and_debris_gate.py",
            ],
            "legal_fto_clearance_deferred_to": "Post-counsel per-family, per-jurisdiction executed claim charts & license grants (GATE-46-FTO-LEGAL)",
            "physical_lot_cohort_qualification_deferred_to": "Post-data Stage-0 wet-lab LIMS/QA qualification",
            "live_owner_verification_interface": {
                "ordinary_receipt_commands_read_live_repo": False,
                "cli_command": "PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_iip0069_open_track_fto.py --verify-live-owners --openislet-root <path>",
                "python_callable": "verify_pinned_live_owning_gate_pins(openislet_root)",
                "reads_per_pinned_file": 1,
                "zero_disk_io": True,
                "release_authorizing": False,
                "verification_scope": "Pinned owner file SHA-256 identity only (does not register Track-2 product IDs or Cuff v2.0 Open arms)",
            },
            "gate39_track2_product_and_cuff_registration_status": {
                "currently_registered_in_pinned_gate39_contract": False,
                "pinned_gate39_side_contract": "data/protocols/iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json",
                "current_pinned_gate39_verdict_for_proposed_track2_products": "HOLD_UNDECLARED_PRODUCT_ID",
                "unregistered_track2_product_ids": sorted(ALLOWED_TRACK2_PRODUCTS),
                "unregistered_track2_cuff_ids": sorted(CUFF_CONSTRUCT_TO_CUFF_ID.values()),
                "deferred_prerequisite": (
                    "Future governed GATE-39 contract amendment registering Track-2 product IDs and "
                    "Cuff v2.0 Open arms prior to Stage-0 cuff assay adjudication; --verify-live-owners "
                    "verifies owner file SHA-256 identity only."
                ),
            },
            "topology_product_route_reconciliation": _reconcile_open_track_topology_pairs(mode, repo_root),
            "diagnostic_statistical_scope": (
                "Nominal, assumption-dependent Stage-0 diagnostic bounds targeting the fixed-tested-lots / "
                "fixed-tested-sites mean estimand under i.i.d. regular/unimodal site assumptions; finite "
                "n=30 sampling does NOT guarantee population-wide 95% coverage against rare localized "
                "low-permeability defect patches."
            ),
            "supported_exact_input_precision": {
                "arithmetic": "exact_rational_Fraction_with_50digit_outward_isqrt_SE",
                "max_significant_decimal_digits": MAX_EXACT_INPUT_SIGNIFICANT_DIGITS,
                "max_abs_decimal_exponent": MAX_EXACT_INPUT_ABS_EXPONENT,
            },
            "student_t_verified_df_domain": [STUDENT_T_DF_MIN, STUDENT_T_DF_MAX],
            "student_t_verified_alpha_domain": [STUDENT_T_ALPHA_MIN, STUDENT_T_ALPHA_MAX],
            "closed_track2_fallback_allowlist": sorted(ALLOWED_TRACK2_CONTINGENCY_FALLBACKS),
            "duplicate_json_key_rejection_enabled": True,
            "exact_decimal_polymer_operands_preserved": True,
        },
        "governance_ids": {
            "iip_id": "IIP-0069",
            "decision_id": "DEC-151",
            "gate_id": "GATE-46",
            "sub_gates": ["GATE-46-FTO", "GATE-46-DOPEN", "GATE-46-OHAPLO", "GATE-46-CUFF-OPEN", "GATE-46-CRISPR-OPEN"],
            "native_block_rules": [f"GATE-46-BLK-{i:02d}" for i in range(1, 8)],
            "graveyard_ids_allocated": [],
        },
        "booking_a_invariance": {
            **BOOKING_A_TRACK1_EXACT,
            "design_a_marginals": list(BOOKING_A_TRACK1_EXACT["design_a_marginals"]),
            "design_a_recomputed_standalone_pct": design_a_calc_pct,
            "design_a_firewall_global_pass": True,
            "track1_delta_verified_zero_pp": True,
            "shared_phase1_receipt_parity": phase1_parity,
        },
        "citation_provenance_tiers": dict(CITATION_PROVENANCE_REGISTRY),
        "linear_zwitterionic_brush_biophysics": brush_bio,
        "track2_exact_2p4n_portfolio": {k: v for k, v in track2_math.items() if k != "display_2dp"},
        "document_and_fto_audit": doc_audit,
        "fail_closed_self_tests": self_tests,
        "ast_hygiene": ast_res,
        "normative_doc_sha256": normative_doc_sha256,
        "pinned_live_owning_gate_files": dict(PINNED_LIVE_OWNING_GATE_FILES),
        "zero_disk_io_check_mode_verified": True,
        "release_authorizing": False,
        "live_ledger_authenticated": False,
    }

    check_all_finite(receipt, "receipt_iip0069")
    receipt["portable_payload_sha256"] = hashlib.sha256(canonical_json_bytes(receipt)).hexdigest()
    rendered_check = json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"
    check_public_export_hygiene({"receipt_iip0069.json": rendered_check})
    return receipt, paths


ARCHIVED_RECEIPT_SHA256 = "9e69f889b96e7eeff37fafa3cf7a66b94a4d6794b5cf757fe6404b69574895ad"
SUCCESSOR_RECEIPT_SHA256 = "5d6e27a61d20ecb94ea28a567c421f23e9ccf1c7c439346ed27c6bed1a4e21d2"
CITATION_REVISION_SHA256 = "a97b846bb30ac2255ace4f45f5c16b5cddf457975441ad2521ca9d7e0465ed44"


def _check_installed_successor(archived: bytes, current: bytes) -> str:
    """Only the citation correction to the IIP-0069 document and its digest may differ.

    The DEC-167 receipt remains an immutable input to WS7 and the specification
    registry. Compare the entire replay against the amended receipt byte for byte.
    """
    require(hashlib.sha256(archived).hexdigest() == ARCHIVED_RECEIPT_SHA256,
            "IIP-0069 archived receipt SHA-256 mismatch")
    expected = strict_json_loads(archived, parse_float_decimal=False)
    old_digest = expected.pop("portable_payload_sha256")
    require(hashlib.sha256(canonical_json_bytes(expected)).hexdigest() == old_digest,
            "IIP-0069 archived payload mismatch")
    expected["normative_doc_sha256"]["IIP_0069_OPEN_TRACK_FTO_CLEAN_CURE_ARCHITECTURE.md"] = CITATION_REVISION_SHA256
    expected["portable_payload_sha256"] = hashlib.sha256(canonical_json_bytes(expected)).hexdigest()
    revised = (json.dumps(expected, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n").encode("utf-8")
    require(hashlib.sha256(revised).hexdigest() == SUCCESSOR_RECEIPT_SHA256,
            "IIP-0069 revised receipt SHA-256 mismatch")
    verify_receipt_raw_bytes(current, revised)
    return old_digest


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Fail-closed zero-disk-I/O Stage-0 verifier for IIP-0069 / GATE-46-FTO (v2.0.0). "
            "Ordinary bare/--check/--generate runs are strictly offline/frozen without reading live repos; "
            "pass --verify-live-owners --openislet-root <path> to distinctly verify the 5 SHA-256-pinned "
            "live GATE-39/GATE-45/GATE-32 owning files read-once with zero disk writes."
        )
    )
    mode_grp = parser.add_mutually_exclusive_group()
    mode_grp.add_argument("--generate", action="store_true", help="Generate deterministic LF-only receipt JSON")
    mode_grp.add_argument("--check", action="store_true", help="Verify receipt JSON raw bytes (100%% read-only, 0 disk I/O, CRLF rejected)")
    mode_grp.add_argument(
        "--verify-live-owners",
        action="store_true",
        help="Read-once lexical-symlink-free SHA-256 verification of the 5 live GATE-39/GATE-45/GATE-32 owning files (0 disk I/O, non-authorizing)",
    )
    default_layout = "installed" if BASE_DIR.name == "scripts" and (BASE_DIR.parent / "manifest.json").is_file() else "frozen"
    parser.add_argument("--mode", choices=("frozen", "installed"), default=default_layout,
                        help="Directory layout mode (installed for a repository, frozen for an isolated snapshot)")
    parser.add_argument("--repo-root", type=Path, default=None, help="Optional repo root for --mode installed")
    parser.add_argument("--openislet-root", type=Path, default=None, help="Path to live OpenIslet checkout for --verify-live-owners")
    parser.add_argument("--phase1-receipt", type=Path, default=None, help="Optional explicit path to shared Phase-1 verified receipt JSON")
    parser.add_argument("--out", type=Path, default=None, help="Optional output path for --generate (mutually exclusive with --check/--verify-live-owners)")
    return parser


def main() -> None:
    parser = build_arg_parser()
    args = parser.parse_args()

    if args.check and args.out is not None:
        raise SystemExit("FAIL-CLOSED CLI ERROR: --check and --out are mutually exclusive.")
    if args.verify_live_owners and args.out is not None:
        raise SystemExit("FAIL-CLOSED CLI ERROR: --verify-live-owners and --out are mutually exclusive.")
    if not args.generate and args.out is not None:
        raise SystemExit("FAIL-CLOSED CLI ERROR: --out requires --generate.")
    if args.openislet_root is not None and not args.verify_live_owners:
        raise SystemExit("FAIL-CLOSED CLI ERROR: --openislet-root requires --verify-live-owners.")

    if args.verify_live_owners:
        target_root = args.openislet_root if args.openislet_root is not None else args.repo_root
        if target_root is None:
            raise SystemExit("FAIL-CLOSED CLI ERROR: --verify-live-owners requires --openislet-root <path> (or --repo-root <path>).")
        res = verify_pinned_live_owning_gate_pins(target_root)
        if res["verdict"] != "PINNED_LIVE_OWNING_GATES_VERIFIED_NON_AUTHORIZING":
            raise SystemExit(
                f"FAIL-CLOSED LIVE OWNER PIN ERROR: {res['verdict']} "
                f"(failed_file={res.get('failed_file')!r}, detail={res.get('detail')!r})"
            )
        print("VERIFIED LIVE OWNING-GATE PINS (read-once, lexical-symlink-free, 0 disk I/O, non-authorizing)")
        print(f"verified_pinned_files            : {len(res['verified_pinned_files'])}/{len(PINNED_LIVE_OWNING_GATE_FILES)}")
        print(f"release_authorizing              : {res['release_authorizing']}")
        print("STATUS: PASS")
        return

    receipt, paths = build_receipt(mode=args.mode, repo_root=args.repo_root, phase1_receipt=args.phase1_receipt)
    rendered_bytes = (json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n").encode("utf-8")

    archive = paths["receipt"]
    if args.mode == "installed" or not args.generate:
        require(archive.is_file(), f"Receipt missing for read-only verification: {archive.name}")
        existing_bytes = archive.read_bytes()
        if args.mode == "installed":
            pinned_digest = _check_installed_successor(existing_bytes, rendered_bytes)
            print(f"Archived IIP-0069 portable digest: {pinned_digest}. Reporting successor digests.")
        else:
            strict_json_loads(existing_bytes, parse_float_decimal=True)
            verify_receipt_raw_bytes(existing_bytes, rendered_bytes)
            pinned_digest = receipt["portable_payload_sha256"]
        dec151_text, dec_pin_text = _extract_dec_pin_text(paths["dec_md"], args.mode)
        require(pinned_digest in dec_pin_text, "DEC-151 / DEC-167 receipt digest missing!")
        require(PINNED_PHASE1_PORTABLE_SHA256 in dec151_text, "DEC-151 entry does not pin shared Phase-1 portable_payload_sha256!")
    if args.generate:
        target = args.out if args.out is not None else archive
        if args.mode == "installed":
            require(not target.exists() or not target.samefile(archive),
                    "Preserve the archived IIP-0069 receipt. Use --out with a separate path.")
        target.write_bytes(rendered_bytes)
        print(f"GENERATED {target.name}")
    else:
        print(f"VERIFIED {archive.name} (raw-byte LF-identical replay, 0 disk writes, mode={args.mode})")

    print(f"portable_payload_sha256          : {receipt['portable_payload_sha256']}")
    print(f"phase1_portable_sha256           : {receipt['booking_a_invariance']['shared_phase1_receipt_parity']['recomputed_portable_payload_sha256']}")
    print(f"documentary_terminology_checks   : {receipt['document_and_fto_audit']['documentary_terminology_checks_passed']}")
    print(f"self_tests_passed                : {receipt['fail_closed_self_tests']['passed_tests']}/{receipt['fail_closed_self_tests']['total_tests']}")
    print(f"ast_assert_count                 : {receipt['ast_hygiene']['ast_assert_count']}")
    print(f"tempfile_import_count            : {receipt['ast_hygiene']['tempfile_import_count']}")
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
