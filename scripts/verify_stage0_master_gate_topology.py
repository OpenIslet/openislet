#!/usr/bin/env python3
"""
Read-Only Shadow-Mode Master Stage-0 Gate Topology Verifier (DEC-150 / v0.9.1).

Pure Python stdlib (zero third-party imports, zero ast.Assert, zero wetlab_contract import).
Operates strictly in read-only shadow mode:
  - release_authorizing = False (ALWAYS)
  - authority_scope     = "SHADOW_DIAGNOSTIC_ONLY" (ALWAYS)
  - live_odds_delta_pp  = 0.0 (ALWAYS)

Verifies:
  1. Static 25-companion + 2-frozen-core (27 total) Stage-0 gate registry integrity on disk,
     PLUS bidirectional disk coverage across every `docs/GATE-*.md` and inline `docs/IIP_*.md`
     `## N. GATE-*` protocol definition (IIP-0079 / DEC-161; expanded by IIP-0081 / DEC-163 / GATE-52).
  2. Strict DAG acyclicity across wraps_or_supersedes and feeds_downstream edges.
  3. 1:1 parity across ALL 12 published arms: 6 Reference Track arms (A/B/X/Y/D/Z) against
     `data/protocols/wave6_canonical_arm_manifest.json` + `data/protocols/blueprint_spec_registry.json`,
     and 6 Open Track arms (Open-S, Open-N, Open-C, Open-M, O-miR-Open, Arm-Z-Open-EP) against
     `data/protocols/blueprint_spec_registry.json` + `data/extracted/ws7_open80_receipt.json`.
  4. Frozen LIMS (scripts/wetlab_contract.py SHA 6bb39555...), Layer-1 Pareto SHA, and exact
     release-wide Idea Graveyard totals from release_wide_registry_invariants.
  5. Provenance anchors for comparator notes (IIP-0046, IIP-0054, IIP-0037, IIP-0047, IIP-0049)
     and the 31 merged + 4 declined community IIP provenance registry.
  6. Shadow-mode release-bundle consistency evaluation with lossless cross-envelope adapters,
     strict scope non-promotion, wrapped-gate non-bypassability (G44->G31, G45->G32, G39->G36),
     Design-A zero-biologic firewall, Wave-6+ GATE-33 prohibition, Track-B ATG firewall, and
     bidirectional Track-1 <-> Track-2 Open-Track firewalls (GATE-46..50, GATE-52).
"""

from __future__ import annotations

import argparse
from collections import deque
import hashlib
import importlib.util
from functools import lru_cache
import json
import math
from pathlib import Path
import re
import sys
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
TOPOLOGY_REL = "data/protocols/stage0_master_gate_topology_v0.9.1.json"
RECEIPT_REL = "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json"
MANIFEST_REL = "data/protocols/wave6_canonical_arm_manifest.json"
SPEC_REGISTRY_REL = "data/protocols/blueprint_spec_registry.json"
WS7_RECEIPT_REL = "data/extracted/ws7_open80_receipt.json"
GRAVEYARD_REL = "data/graveyard/idea_graveyard_v0.5.json"
PARETO_REL = "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json"

HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
GATE_DOC_RE = re.compile(r"^(GATE-\d+[A-Z]?)-.+\.md$")
INLINE_IIP_GATE_RE = re.compile(r"^##\s+\d+\.\s+`?(GATE-\d+[A-Z]?)`?(?:\b|:|\s)", re.MULTILINE)
BROAD_GATE_HEADING_RE = re.compile(r"^#{1,4}\s+[^\n]*\b(GATE-\d+[A-Z]?)\b", re.MULTILINE)

PASSING_DECISIONS = frozenset(
    {
        "PASS",
        "PASS_GATE_0V",
        "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE",
        "PASS_COMPOSITE_CLINICAL_RELEASE",
        "PASS_WHOLEGRAFT_AUTOLOGOUS_PROCESS_QUAL",
        "PASS_COMPOSITE_AUTOLOGOUS_CLINICAL_RELEASE",
        "PASS_GATE5_OQ012_CLONOGENIC_ERADICATION",
        "PASS_GATE5_OQ012",
        "PASS_GATE_28",
        "PASS_GATE_30",
        "PASS_GATE_31",
        "PASS_GATE_31_COUPLED_CAO2_LOT",
        "PASS_GATE_34",
        "PASS_GATE34",
        "PASS_GATE34_CLINICAL_LOT_RELEASE",
        "PASS_GATE_35",
        "PASS_GATE35",
        "PASS_GATE35_CURRENT_ASSAY_VERIFIED",
        "PASS_GATE35_CLINICAL_PROMOTION_AUTHORIZED",
        "PASS_GATE35_CLINICAL_LOT_RELEASE",
        "PASS_GATE_36",
        "PASS_GATE_36_SHIELD",
        "PASS_GATE36SHIELD",
        "PASS_GATE_36_INS",
        "PASS_GATE36INS",
        "PASS_GATE_36_CUFF",
        "PASS_GATE36CUFF",
        "PASS_GATE_36_INVVAX",
        "PASS_GATE36INVVAX",
        "PASS_GATE_36_FOUNDRY_V2",
        "PASS_GATE_37",
        "PASS_GATE_38",
        "PASS_GATE_39",
        "PASS_GATE_40",
        "PASS_GATE_41",
        "PASS_GATE_42",
        "PASS_GATE_43",
        "PASS_GATE_44",
        "PASS_GATE_45",
        "PASS_DEBRIS_RECALL_FULL_CREDIT",
        "PASS_GATE38",
        "PASS_GATE39",
        "PASS_GATE38_JOINT_COVERAGE_AND_DEPENDENCE",
        "PASS_GATE39_CUFF_STRATUM_COVERAGE",
        "CLEARED_NO_COMPLEMENT_OR_HEPATOCYTE_TOXICITY_SIGNAL",
        "PASS_GATE_44_PO2_EXCURSION_CADENCE",
        "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE",
        "PASS_GATE_46_FTO_AND_POLYMER_CLEARANCE",
        "PASS_GATE46_FTO_CLEARED",
        "PASS_GATE_47_4A_OPENV3_AND_FTO_2026",
        "PASS_GATE47_4A_OPENV3",
        "PASS_GATE_48_OSH_AAV6_AND_OPENSWITCH2",
        "PASS_GATE48_BANK_QUALIFIED",
        "PASS_GATE_49_OPENFOKI_HET_AND_ZFP_OFFTARGET",
        "PASS_GATE49_EDITOR_QUALIFIED",
        "PASS_GATE_50_EARNED_PORTFOLIO_AND_FOUNDRY_PROTOCOL",
        "PASS_GATE50_TRACK2_PORTFOLIO",
        "PASS_GATE51_NO_WAIVER_REQUIRED",
        "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER",
        "PASS_GATE_52_ONULL_INNATE_CLEARED",
        "PASS_GATE52_ONULL_INNATE",
        "PASS_CLINICAL_LOT_RELEASE",
    }
)

OFFLINE_PENDING_LIVE_LEDGER_DECISIONS = frozenset(
    {
        "PASS_STAGE0_OFFLINE_VERIFIED_PENDING_LIVE_LEDGER",
    }
)

CANONICAL_SUBGATE_TO_GATE: dict[str, str] = {
    "GATE-36-SHIELD": "GATE-36",
    "GATE-36-INS": "GATE-36",
    "GATE-36-CUFF": "GATE-36",
    "GATE-36-INVVAX": "GATE-36",
    "GATE-36-FOUNDRY-V2": "GATE-36",
    "GATE-0V-KILL": "GATE-0V",
    "GATE-0V-VIRAL": "GATE-0V",
    "GATE-0V-WHOLEGRAFT": "GATE-0V",
    "GATE-46-FTO": "GATE-46",
    "GATE-46-DOPEN": "GATE-46",
    "GATE-46-OHAPLO": "GATE-46",
    "GATE-46-CUFF-OPEN": "GATE-46",
    "GATE-46-CRISPR-OPEN": "GATE-46",
    "GATE-47-4A-OPENV3": "GATE-47",
    "GATE-47-FTO-2026": "GATE-47",
    "GATE-48-OSH-AAV6": "GATE-48",
    "GATE-48-OPENSWITCH2": "GATE-48",
    "GATE-49-OPENFOKI-HET": "GATE-49",
    "GATE-49-ZFP-OFFTARGET": "GATE-49",
    "GATE-50-FOUNDRY-PROTOCOL": "GATE-50",
    "GATE-50-MELD-ATG-CONSENT": "GATE-50",
    "GATE-46-ONULL": "GATE-52",
}

GATE36_SUBGATE_TO_MODULE: dict[str, str] = {
    "GATE-36-SHIELD": "SHIELD",
    "GATE-36-CUFF": "CUFF_V2",
    "GATE-36-INVVAX": "INVVAX",
    "GATE-36-INS": "INS_L82I",
}
MODULE_TO_GATE36_SUBGATE: dict[str, str] = {v: k for k, v in GATE36_SUBGATE_TO_MODULE.items()}
ALLOWED_WAVE7_DRUG_FREE_MODULES = frozenset({"GATE-36-CUFF", "GATE-36-INS"})

DIGEST_TUPLE_KEYS: tuple[str, ...] = (
    "archive_sha256",
    "receipt_sha256",
    "source_observation_sha256",
    "observation_sha256",
    "lot_bundle_sha256",
    "portable_payload_sha256",
)

EXTRA_HEX64_KEYS: tuple[str, ...] = (
    "enrollment_roster_sha256",
    "construct_manifest_sha256",
    "canonical_arm_manifest_sha256",
    "parent_receipt_sha256",
    "canonical_gate32_producer_sha256",
    "canonical_gate36_producer_sha256",
    "canonical_gate39_producer_sha256",
)

OPTIONAL_MODULE_GATED_IDS = frozenset(
    {
        "GATE-32",
        "GATE-36",
        "GATE-39",
        "GATE-40",
        "GATE-41",
        "GATE-42",
        "GATE-45",
    }
)

MANDATORY_TRACKB_GATES = frozenset({"GATE-30", "GATE-32", "GATE-45"})

DEFAULT_GATE_SCOPES: dict[str, str] = {
    "GATE-5": "CLINICAL_LOT_RELEASE",
    "GENOMIC-QC-GY006": "BANK_QUALIFICATION_ONLY",
    "GATE-0V": "CLINICAL_LOT_RELEASE",
    "GATE-28": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-30": "PORTFOLIO_STRATIFICATION_ONLY",
    "GATE-31": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-32": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-33": "LEGACY_V080_COMPARATOR_ONLY",
    "GATE-34": "CLINICAL_LOT_RELEASE",
    "GATE-35": "CLINICAL_LOT_RELEASE",
    "GATE-36": "CLINICAL_LOT_RELEASE",
    "GATE-37": "PORTFOLIO_STRATIFICATION_ONLY",
    "GATE-38": "CLINICAL_LOT_RELEASE",
    "GATE-39": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-40": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-41": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-42": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-43": "RESEARCH_PILOT_AND_GUARDRAIL",
    "GATE-44": "CLINICAL_LOT_RELEASE",
    "GATE-45": "CLINICAL_LOT_RELEASE",
    "GATE-46": "TRACK2_FTO_AND_COMPONENT_QUALIFICATION",
    "GATE-47": "COMPONENT_QUALIFICATION_ONLY",
    "GATE-48": "BANK_QUALIFICATION_ONLY",
    "GATE-49": "BANK_QUALIFICATION_ONLY",
    "GATE-50": "PORTFOLIO_STRATIFICATION_ONLY",
    "GATE-51": "COUPLED_WETLAB_CONTRACT_AND_GATE51_RELEASE",
    "GATE-52": "COMPONENT_QUALIFICATION_ONLY",
}

NON_RELEASE_SCOPES = frozenset(
    {
        "SHADOW_DIAGNOSTIC_ONLY",
        "DIAGNOSTIC_TRACE_ONLY",
        "SYNTHETIC_SELF_TEST",
        "LEGACY_V080_COMPARATOR_ONLY",
        "BANK_QUALIFICATION_ONLY",
        "COMPONENT_QUALIFICATION_ONLY",
        "COMPANION_JOINT_COVERAGE_CHECK",
        "COMPANION_CUFF_STRATUM_COVERAGE",
        "PORTFOLIO_STRATIFICATION_ONLY",
        "RESEARCH_PILOT_AND_GUARDRAIL",
        "TRACK2_FTO_AND_COMPONENT_QUALIFICATION",
    }
)

TRACK2_GATE_IDS = frozenset({"GATE-46", "GATE-47", "GATE-48", "GATE-49", "GATE-50", "GATE-52"})
TRACK2_PASSING_VERDICTS_BY_GATE: dict[str, frozenset[str]] = {
    "GATE-46": frozenset({"PASS_GATE_46_FTO_AND_POLYMER_CLEARANCE", "PASS_GATE46_FTO_CLEARED"}),
    "GATE-47": frozenset({"PASS_GATE_47_4A_OPENV3_AND_FTO_2026", "PASS_GATE47_4A_OPENV3"}),
    "GATE-48": frozenset({"PASS_GATE_48_OSH_AAV6_AND_OPENSWITCH2", "PASS_GATE48_BANK_QUALIFIED"}),
    "GATE-49": frozenset({"PASS_GATE_49_OPENFOKI_HET_AND_ZFP_OFFTARGET", "PASS_GATE49_EDITOR_QUALIFIED"}),
    "GATE-50": frozenset({"PASS_GATE_50_EARNED_PORTFOLIO_AND_FOUNDRY_PROTOCOL", "PASS_GATE50_TRACK2_PORTFOLIO"}),
    "GATE-52": frozenset({"PASS_GATE_52_ONULL_INNATE_CLEARED", "PASS_GATE52_ONULL_INNATE"}),
}
TRACK2_DEFAULT_PASS_VERDICT: dict[str, str] = {
    "GATE-46": "PASS_GATE_46_FTO_AND_POLYMER_CLEARANCE",
    "GATE-47": "PASS_GATE_47_4A_OPENV3_AND_FTO_2026",
    "GATE-48": "PASS_GATE_48_OSH_AAV6_AND_OPENSWITCH2",
    "GATE-49": "PASS_GATE_49_OPENFOKI_HET_AND_ZFP_OFFTARGET",
    "GATE-50": "PASS_GATE_50_EARNED_PORTFOLIO_AND_FOUNDRY_PROTOCOL",
    "GATE-52": "PASS_GATE_52_ONULL_INNATE_CLEARED",
}
GATE52_ELIGIBLE_PRODUCTS = frozenset({"O-Null-v2", "Open-N", "Arm-Z-Open-EP"})
TRACK2_GOVERNED_PRIMARY_EDITOR_ID = "OpenFokI_Het_v1_Provisional_Primary"
TRACK2_GOVERNED_ZFP_CHASSIS_ID = "Modular_6F_C2H2_ZFP_PreSelection"
TRACK2_THYMOGLOBULINE_CANONICAL_REGIMEN_ID = "OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD"
G48_05_REQUIRED_OCCUPIED_SITES = frozenset({"OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"})
GATE47_SLOTS = frozenset({"GATE-47-FTO-2026", "GATE-47-4A-OPENV3"})
GATE46_DOPEN_PRODUCTS = frozenset({"D-Open-v2", "ISLET1_OPEN_DOPEN_V1"})
GATE46_OHAPLO_PRODUCTS = frozenset({"ISLET1_OPEN_OHAPLO_V1"})
GATE46_ALLOWED_CONTINGENCY_FALLBACKS = frozenset(
    {
        "TRACK2_LINEAR_BRUSH_REOPTIMIZATION",
        "TRACK2_PORE_GEOMETRY_REOPTIMIZATION",
        "TRACK2_FACTOR_H_C4BP_CUFF_BACKUP",
    }
)
GATE46_FORBIDDEN_TRUE_FLAGS: tuple[str, ...] = (
    "uses_bms_deucravacitinib",
    "uses_pirfenidone_coating",
    "cuff_uses_hic_purification",
    "uses_huegfrt_or_igg1_adcc_switch",
    "uses_htmpk_f105y",
    "uses_tmtd_alginate_spheres",
    "uses_sec287c_for_product_exemption",
    "stacks_iip0064_on_coated_or_shield",
)
GATE47_DISALLOWED_STATUS_TOKENS: tuple[str, ...] = (
    "HELD",
    "HOLD",
    "FAIL",
    "PENDING",
    "PRECHECK",
    "NON_AUTHORIZING",
    "UNQUALIFIED",
    "BLOCK",
    "REJECT",
    "WITHDRAWN",
    "CANDIDATE",
    "MODELED",
    "IN_SILICO",
    "INSILICO",
    "SYNTHETIC",
    "PRELAB",
    "PROVISIONAL",
    "DRAFT",
)
UNOCCUPIED_SITE_MARKERS_NORM = frozenset(
    {
        "unoccupied",
        "empty",
        "none",
        "null",
        "omitted",
        "absent",
        "vacant",
        "unoccupiedosh2b",
        "osh2unoccupied",
        "osh2bunoccupied",
        "emptyosh2b",
        "noneosh2b",
        "3siteonull",
        "threesiteonull",
    }
)
OSH2_SWITCH2_CO_LEADS = frozenset({"OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"})
CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS: dict[str, dict[str, frozenset[str]]] = {
    "D-Open-v2": {
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_IL1RN"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    },
    "X-Open-v2": {
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    },
    "O-Null-v2": {
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_DivGuard_ONullOnly"}),
    },
    "O-miR-Open": {
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    },
    "Arm-Z-Open-EP": {
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    },
}
EXPLICIT_DIPLOID_SITE_KEY_TO_CANONICAL: dict[str, str] = {
    "OSH-1a": "OSH-1a",
    "OSH-1b": "OSH-1b",
    "OSH-2a": "OSH-2a",
    "OSH-2b": "OSH-2b",
    "osh1_allele_a": "OSH-1a",
    "osh1_allele_b": "OSH-1b",
    "osh2_allele_a": "OSH-2a",
    "osh2_allele_b": "OSH-2b",
}
GATE49_EDITOR_ALIAS_KEYS: tuple[str, ...] = (
    "governed_editor_id",
    "openfoki_variant",
    "foki_variant",
    "editor_id",
)
GATE49_ALLOWED_DELIVERY_MODALITIES = frozenset({"TRANSIENT_IVT_MRNA", "RECOMBINANT_RNP"})
GATE49_FORBIDDEN_CONSTRUCT_TOKENS: tuple[str, ...] = (
    "hetv2",
    "hetv3",
    "coda",
    "spcas9",
    "crispr",
    "cas9",
    "cas12",
    "q531r",
    "s446d",
    "eldkkr",
    "elkk",
    "wo2018039448",
)
GATE50_ZERO_DRUG_REGIMENS = frozenset({"ZERO_DRUG_DEFAULT"})
GATE50_ZERO_DRUG_DECLARED_DRUGS = frozenset({"NONE", "ZERO_DRUG"})
GATE50_ALLOWED_THYMOGLOBULINE_DRUGS_NORM = frozenset(
    {
        "thymoglobuline",
        "thymoglobulinesanofi",
        "sanofithymoglobuline",
        "thymoglobulineratg1day0p5mgkgmeldatgbiosimilarsubstitutionheld",
    }
)
GATE47_DISALLOWED_LEAD_VALUES_NORM = frozenset(
    {"none", "null", "held", "hold", "pending", "unpromoted", "na", "tbd", "fail", "blocked"}
)
GATE48_PRODUCT_ALIASES: dict[str, str] = {
    "Open-S": "D-Open-v2",
    "D-Open": "D-Open-v2",
    "Open-N": "O-Null-v2",
    "O-Null": "O-Null-v2",
    "Open-C": "X-Open-v2",
    "X-Open": "X-Open-v2",
}
DIPLOID_ALLELE_SLOT_UNION: dict[str, frozenset[str]] = {
    site: frozenset().union(*(decl[site] for decl in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS.values()))
    for site in G48_05_REQUIRED_OCCUPIED_SITES
}
EXPLICIT_DIPLOID_SITE_NORM_KEYS = frozenset(
    {"osh1a", "osh1b", "osh2a", "osh2b", "osh1allelea", "osh1alleleb", "osh2allelea", "osh2alleleb"}
)
GY041_BLOCKED_BIOLOGIC_TOKENS: tuple[str, ...] = (
    "shieldv3",
    "isletshield",
    "shieldfab",
    "tier3fab03",
    "ws5ashield",
    "ws5cshield",
    "donteat",
    "t01seq8",
    "v2looppack",
    "v1d31e",
    "v3sirpb1neg",
    "fccap",
    "ws5cfccap",
    "nkcalm",
    "ws5cnkcalm",
    "e197clamp",
    "hy33r",
    "hd106r",
    "pmaip1",
    "noxa",
    "dm1centered",
    "dm1ctcf",
    "cd64t",
    "cd32t",
    "cd16t",
    "scb2mhla",
    "eldkkr",
    "elkk",
    "gyrb",
    "mlkl",
    "gsdmd",
)
PRELAB_NON_AUTHORIZING_BOOL_KEYS: tuple[str, ...] = (
    "cleared",
    "qualified",
    "qualification_authorized",
    "archive_verified",
    "live_ledger_authenticated",
)
TRACK2_OPEN_ARM_FORBIDDEN_TRACK1_GATES = frozenset(
    {
        "GATE-28",
        "GATE-31",
        "GATE-33",
        "GATE-34",
        "GATE-35",
        "GATE-36",
        "GATE-38",
        "GATE-40",
        "GATE-41",
        "GATE-42",
        "GATE-44",
        "GATE-51",
    }
)

CLINICAL_RELEASE_SCOPES = frozenset(
    {
        "CLINICAL_LOT_RELEASE",
        "COUPLED_GATE31_AND_GATE44_RELEASE",
        "COUPLED_WETLAB_CONTRACT_AND_GATE51_RELEASE",
    }
)

ALLOWED_GATE39_SCOPES = frozenset(
    {
        "COMPONENT_QUALIFICATION_ONLY",
        "COMPANION_CUFF_STRATUM_COVERAGE",
    }
)

RELEASE_GATE_ALLOWED_COMPANION_SCOPES: dict[str, frozenset[str]] = {
    "GATE-38": frozenset({"COMPANION_JOINT_COVERAGE_CHECK"}),
}

WAVE7_G32_NA_SENTINEL = "NOT_APPLICABLE_NO_EXOGENOUS_SHIELD_OR_CUFF_DEBRIS_CLAIM"
WAVE7_G39_NA_SENTINEL = "NOT_APPLICABLE_NO_CUFF_MODULE_ACTIVE"

CLINICAL_EVIDENCE_TIERS = frozenset(
    {
        "AUTHENTICATED_ARCHIVED_WETLAB",
        "ARCHIVE_AUTH_VERIFIED",
    }
)

SYNTHETIC_TIERS = frozenset(
    {
        "SYNTHETIC_FIXTURE",
        "SYNTHETIC_SELF_TEST",
        "MODELED_ONLY",
        "IN_SILICO_PRIOR",
        "CELLGEMMA_E4B_IN_SILICO_PRIOR",
    }
)


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def _json_equal(a: Any, b: Any) -> bool:
    """Strict JSON value equality (distinguishes bool True/False from int 1/0)."""
    return _canonical_json(a) == _canonical_json(b)


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_finite_real(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _strict_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key detected: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant rejected: {token!r}")


def _load_json_strict(path: Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_strict_pairs_hook,
        parse_constant=_reject_nonfinite_constant,
    )


def _validate_strict_finite_json(obj: Any, path: str = "root") -> None:
    if obj is None or isinstance(obj, (bool, str)):
        return
    if isinstance(obj, int):
        if abs(obj) > 10 ** 300:
            raise ValueError(f"{path}: integer magnitude exceeds safe finite JSON range")
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"{path}: non-finite float ({obj!r}) rejected")
        return
    if isinstance(obj, list):
        for idx, item in enumerate(obj):
            _validate_strict_finite_json(item, f"{path}[{idx}]")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise ValueError(f"{path}: non-string dict key {k!r}")
            _validate_strict_finite_json(v, f"{path}.{k}")
        return
    raise ValueError(f"{path}: unsupported JSON value type {type(obj).__name__}")


def _is_hex64(val: Any) -> bool:
    if not isinstance(val, str):
        return False
    if val != val.strip():
        return False
    return bool(HEX64_RE.fullmatch(val)) and val != ("0" * 64)


def _clean_str(val: Any) -> str:
    return val.strip() if isinstance(val, str) else ""


def _is_unpadded_nonempty_str(val: Any) -> bool:
    return isinstance(val, str) and bool(val) and val == val.strip()


def _norm_token(val: str) -> str:
    return re.sub(r"[^a-z0-9]", "", val.lower())


def _find_trackb_atg_violations(obj: Any, path: str = "root") -> list[str]:
    found: list[str] = []
    if isinstance(obj, dict):
        if "trackb_atg_triggered" in obj and obj["trackb_atg_triggered"] is not False:
            found.append(f"{path}.trackb_atg_triggered={obj['trackb_atg_triggered']!r}")
        for k, v in obj.items():
            if k != "trackb_atg_triggered":
                found.extend(_find_trackb_atg_violations(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            found.extend(_find_trackb_atg_violations(item, f"{path}[{idx}]"))
    return found


def _check_decision_fields(
    record: dict[str, Any],
    *,
    tag: str,
    keys: tuple[str, ...],
) -> tuple[str, bool, list[str]]:
    """
    Strictly validate all present decision/status/verdict keys plus pass and exit_code.
    Rejects non-string/empty/whitespace-padded decision values, conflicting pass/fail
    statuses, OFFLINE_PENDING_LIVE_LEDGER clinical release attempts, and pass/exit_code contradictions.
    """
    violations: list[str] = []
    present: list[tuple[str, str]] = []
    types_ok = True
    pending_ledger_seen = False

    for dk in keys:
        if dk not in record:
            continue
        raw_v = record[dk]
        if not isinstance(raw_v, str) or not raw_v.strip():
            violations.append(f"{tag}: INVALID_DECISION_FIELD_TYPE ({dk}={raw_v!r})")
            types_ok = False
            continue
        if raw_v != raw_v.strip():
            violations.append(f"{tag}: WHITESPACE_PADDED_DECISION_FIELD ({dk}={raw_v!r})")
            types_ok = False
            continue
        if raw_v in OFFLINE_PENDING_LIVE_LEDGER_DECISIONS:
            violations.append(f"{tag}: OFFLINE_PENDING_LIVE_LEDGER_CANNOT_AUTHORIZE_CLINICAL_RELEASE ({dk}={raw_v!r})")
            pending_ledger_seen = True
        present.append((dk, raw_v))

    decision = present[0][1] if present else ""
    decision_flags = [dv in PASSING_DECISIONS for _, dv in present]
    all_decisions_pass = bool(decision_flags) and all(decision_flags)
    if len(set(decision_flags)) > 1:
        violations.append(f"{tag}: CONTRADICTORY_DECISION_FIELDS ({dict(present)})")

    pass_flag_ok = True
    seen_pass_flags: list[tuple[str, bool]] = []
    for pkey in ("pass", "passed"):
        if pkey not in record:
            continue
        pf = record[pkey]
        if not isinstance(pf, bool):
            violations.append(f"{tag}: {pkey} field must be strict bool")
            pass_flag_ok = False
        else:
            seen_pass_flags.append((pkey, pf))
            if pf is False:
                pass_flag_ok = False
                if any(decision_flags):
                    violations.append(
                        f"{tag}: CONTRADICTORY_DECISION_FIELDS ({pkey}=False with passing decision={decision!r})"
                    )
            elif pf is True and present and not all(decision_flags):
                pass_flag_ok = False
                violations.append(
                    f"{tag}: CONTRADICTORY_DECISION_FIELDS ({pkey}=True with non-passing decision={dict(present)})"
                )
    if len(seen_pass_flags) == 2 and seen_pass_flags[0][1] != seen_pass_flags[1][1]:
        pass_flag_ok = False
        violations.append(f"{tag}: CONTRADICTORY_DECISION_FIELDS ({dict(seen_pass_flags)})")

    exit_code_ok = True
    if "exit_code" in record:
        ec = record["exit_code"]
        if isinstance(ec, bool) or not isinstance(ec, int):
            violations.append(f"{tag}: exit_code must be strict int")
            exit_code_ok = False
        elif ec != 0:
            exit_code_ok = False
            if any(decision_flags):
                violations.append(f"{tag}: CONTRADICTORY_DECISION_FIELDS (exit_code={ec} with passing decision={decision!r})")
        elif ec == 0 and present and not all(decision_flags):
            exit_code_ok = False
            violations.append(f"{tag}: CONTRADICTORY_DECISION_FIELDS (exit_code=0 with non-passing decision={dict(present)})")

    decision_passes = (
        all_decisions_pass
        and types_ok
        and pass_flag_ok
        and exit_code_ok
        and (not pending_ledger_seen)
    )
    return decision, decision_passes, violations


def _validate_stop_lists(
    rec: dict[str, Any],
    *,
    tag: str,
    require_empty: bool = True,
) -> list[str]:
    """Validate optional hard_stops / holds / failures / hold_reasons / fail_reasons lists (reject non-list unconditionally, non-empty when require_empty)."""
    errs: list[str] = []
    for stop_k in ("hard_stops", "holds", "failures", "hold_reasons", "fail_reasons"):
        if stop_k not in rec:
            continue
        sv = rec[stop_k]
        if not isinstance(sv, list):
            errs.append(f"{tag}: INVALID_{stop_k.upper()}_TYPE ({sv!r})")
        elif require_empty and len(sv) > 0:
            errs.append(f"{tag}: CONTAINS_{stop_k.upper()} ({sv!r})")
    return errs


def _validate_reasons_field(
    rec: dict[str, Any],
    *,
    tag: str,
    check_failure_prefixes: bool = True,
) -> list[str]:
    """Validate optional reasons list (reject non-list, non-string entries unconditionally, or FAIL_/HOLD_/BLOCK_/REJECT_ codes when check_failure_prefixes=True; preserve informational PASS strings)."""
    errs: list[str] = []
    if "reasons" not in rec:
        return errs
    rv = rec["reasons"]
    if not isinstance(rv, list):
        errs.append(f"{tag}: INVALID_REASONS_TYPE ({rv!r})")
        return errs
    for item in rv:
        if not isinstance(item, str):
            errs.append(f"{tag}: INVALID_REASONS_ELEMENT_TYPE ({item!r})")
        elif check_failure_prefixes and item.strip().upper().startswith(("FAIL_", "HOLD_", "BLOCK_", "REJECT_")):
            errs.append(f"{tag}: REASONS_CONTAINS_FAILURE_OR_HOLD_CODE ({item!r})")
    return errs


def _validate_gate45_quantitative_fields(rec: dict[str, Any], *, tag: str) -> list[str]:
    """Validate optional GATE-45 quantitative safety & release-authorization fields whenever present."""
    errs: list[str] = []
    if "unrelated_recall_preserved" in rec and rec["unrelated_recall_preserved"] is not True:
        errs.append(f"{tag}_UNRELATED_RECALL_NOT_PRESERVED")
    if "debris_recall_l95_suppressed_frac" in rec:
        dr = rec["debris_recall_l95_suppressed_frac"]
        if not _is_finite_real(dr) or not (0.70 <= float(dr) <= 1.0):
            errs.append(f"{tag}_DEBRIS_RECALL_L95_BELOW_0P70_OR_INVALID ({dr!r})")
    if "f_blockable_share_l95" in rec:
        fb = rec["f_blockable_share_l95"]
        if not _is_finite_real(fb) or not (0.70 <= float(fb) <= 1.0):
            errs.append(f"{tag}_F_BLOCKABLE_SHARE_L95_BELOW_0P70_OR_INVALID ({fb!r})")
    if "residual_class2_recall_u95_frac" in rec:
        rc2 = rec["residual_class2_recall_u95_frac"]
        if not _is_finite_real(rc2) or not (0.0 <= float(rc2) <= 0.30):
            errs.append(f"{tag}_RESIDUAL_CLASS2_RECALL_U95_EXCEEDS_0P30_OR_INVALID ({rc2!r})")
    if "residual_unblocked_class_ii_u95" in rec:
        ruc = rec["residual_unblocked_class_ii_u95"]
        if not _is_finite_real(ruc) or not (0.0 <= float(ruc) <= 0.30):
            errs.append(f"{tag}_RESIDUAL_UNBLOCKED_CLASS_II_U95_EXCEEDS_0P30_OR_INVALID ({ruc!r})")
    if "unrelated_recall_retained_l95" in rec:
        url = rec["unrelated_recall_retained_l95"]
        if not _is_finite_real(url) or not (0.80 <= float(url) <= 1.0):
            errs.append(f"{tag}_UNRELATED_RECALL_RETAINED_L95_BELOW_0P80_OR_INVALID ({url!r})")
    if "part_a_on_target_min_mean_suppression_pct" in rec:
        pms = rec["part_a_on_target_min_mean_suppression_pct"]
        if not _is_finite_real(pms) or not (70.0 <= float(pms) <= 100.0):
            errs.append(f"{tag}_PART_A_MIN_MEAN_SUPPRESSION_PCT_OUT_OF_RANGE ({pms!r})")
    if "gate32_base_verdict" in rec:
        gbv = rec["gate32_base_verdict"]
        if not _is_unpadded_nonempty_str(gbv) or gbv not in PASSING_DECISIONS:
            errs.append(f"{tag}_GATE32_BASE_VERDICT_NOT_PASSING ({gbv!r})")
    if "trackb_retirement_authorized" in rec and rec["trackb_retirement_authorized"] is not True:
        errs.append(f"{tag}_TRACKB_RETIREMENT_NOT_AUTHORIZED ({rec['trackb_retirement_authorized']!r})")
    if "channel_a_credit_cap_f" in rec:
        cap_f = rec["channel_a_credit_cap_f"]
        if not _is_finite_real(cap_f) or not (0.0 < float(cap_f) <= 1.0):
            errs.append(f"{tag}_CHANNEL_A_CREDIT_CAP_F_INVALID_OR_NONPOSITIVE ({cap_f!r})")
    return errs


def _validate_gate39_quantitative_fields(rec: dict[str, Any], *, tag: str) -> list[str]:
    """Validate optional GATE-39 quantitative stratum & residual-SA fields whenever present."""
    errs: list[str] = []
    if "residual_sa_ng_per_cm2" in rec:
        sa = rec["residual_sa_ng_per_cm2"]
        if not _is_finite_real(sa) or not (0.0 <= float(sa) <= 0.10):
            errs.append(f"{tag}_RESIDUAL_SA_EXCEEDS_0P10_OR_INVALID ({sa!r})")
    if "normal_sera_n" in rec:
        nn = rec["normal_sera_n"]
        if not _is_strict_int(nn) or nn < 12:
            errs.append(f"{tag}_NORMAL_SERA_N_LT_12_OR_INVALID ({nn!r})")
    if "normal_sera_fail" in rec:
        nf = rec["normal_sera_fail"]
        if not _is_strict_int(nf) or nf != 0:
            errs.append(f"{tag}_NORMAL_SERA_FAIL_NONZERO_OR_INVALID ({nf!r})")
    hp_n_ok: int | None = None
    if "high_anti_peg_sera_n" in rec:
        hn = rec["high_anti_peg_sera_n"]
        if not _is_strict_int(hn) or hn < 12:
            errs.append(f"{tag}_HIGH_ANTI_PEG_SERA_N_LT_12_OR_INVALID ({hn!r})")
        else:
            hp_n_ok = hn
    if "high_anti_peg_sera_fail" in rec:
        hf = rec["high_anti_peg_sera_fail"]
        if not _is_strict_int(hf) or hf != 0:
            errs.append(f"{tag}_HIGH_ANTI_PEG_SERA_FAIL_NONZERO_OR_INVALID ({hf!r})")
    if "high_anti_peg_donors_ge_1000ng_ml" in rec:
        hh = rec["high_anti_peg_donors_ge_1000ng_ml"]
        if not _is_strict_int(hh) or hh < 3 or (hp_n_ok is not None and hh > hp_n_ok):
            errs.append(f"{tag}_HIGH_ANTI_PEG_UPPER_TAIL_INVALID ({hh!r})")
    return errs


GATE51_ACCEPTED_LEGACY_READY_TIERS = frozenset(
    {
        "READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE",
        "READY_WITH_RETAINED_PRIOR_S9_INVESTIGATION_HISTORY",
    }
)

GATE51_PASSING_VERDICTS = frozenset(
    {
        "PASS_GATE51_NO_WAIVER_REQUIRED",
        "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER",
    }
)

GATE51_DECISION_KEYS: tuple[str, ...] = (
    "decision",
    "status",
    "verdict",
    "single_stratum_status",
    "cuff_humoral_and_safety_status",
    "cuff_humoral_and_hepatocyte_gate_status",
    "cuff_stratum_verdict",
    "debris_recall_verdict",
)


def _validate_gate51_fields(
    rec: dict[str, Any],
    *,
    topology: dict[str, Any],
    lot_id: str,
    tag: str,
) -> list[str]:
    """Strictly validate GATE-51 (IIP-0077 / DEC-159) verdict set, safety flags, frozen-contract pin, CD47 bounds, lot-bound waiver scope, and non-waivable phagocytosis."""
    errs: list[str] = []

    # S2-HIGH-01: Reject generic "PASS", foreign-gate verdicts, and decision/verdict/status shadowing
    seen_dec_items: list[tuple[str, Any]] = [(dk, rec[dk]) for dk in GATE51_DECISION_KEYS if dk in rec]
    canonical_verdict = ""
    if not seen_dec_items:
        errs.append(f"{tag}_MISSING_GATE51_VERDICT")
    else:
        bad_verdicts = [
            (dk, dv)
            for dk, dv in seen_dec_items
            if not isinstance(dv, str) or dv not in GATE51_PASSING_VERDICTS
        ]
        if bad_verdicts:
            errs.append(f"{tag}_INVALID_OR_FOREIGN_PASSING_VERDICT ({dict(bad_verdicts)})")
        str_vals = {dv for _, dv in seen_dec_items if isinstance(dv, str)}
        if len(str_vals) > 1:
            errs.append(f"{tag}_CONFLICTING_DECISION_KEYS ({dict(seen_dec_items)})")
        elif not bad_verdicts:
            canonical_verdict = next(iter(str_vals))

    if rec.get("phagocytosis_nonwaivable") is not True:
        errs.append(f"{tag}_PHAGOCYTOSIS_NONWAIVABLE_NOT_TRUE ({rec.get('phagocytosis_nonwaivable')!r})")
    l_tier = rec.get("legacy_contract_lot_release_readiness_tier")
    if not isinstance(l_tier, str) or l_tier not in GATE51_ACCEPTED_LEGACY_READY_TIERS:
        errs.append(f"{tag}_LEGACY_CONTRACT_TIER_NOT_READY ({l_tier!r})")
    l_holds = rec.get("legacy_contract_hold_components")
    if not isinstance(l_holds, list) or len(l_holds) > 0:
        errs.append(f"{tag}_LEGACY_CONTRACT_HOLD_COMPONENTS_NONEMPTY_OR_INVALID ({l_holds!r})")
    expected_wc_sha = topology["governance_mode"]["wetlab_contract_sha256_pin"]
    obs_wc_sha = rec.get("frozen_wetlab_contract_sha256")
    if not isinstance(obs_wc_sha, str) or obs_wc_sha != expected_wc_sha:
        errs.append(f"{tag}_FROZEN_WETLAB_CONTRACT_SHA256_MISMATCH ({obs_wc_sha!r})")
    dm = rec.get("derived_metrics")
    if not isinstance(dm, dict):
        errs.append(f"{tag}_DERIVED_METRICS_MISSING_OR_INVALID")
        return errs

    # Non-waivable phagocytosis + C3b bounds AND upper95 >= mean consistency (S2-HIGH-02)
    ph_vals: dict[str, float] = {}
    for mk in (
        "obs_phagocytosis_index_pct",
        "obs_phagocytosis_index_upper95_pct",
        "obs_complement_c3b_opsonized_phagocytosis_pct",
        "obs_complement_c3b_opsonized_phagocytosis_upper95_pct",
    ):
        mv = dm.get(mk)
        if not _is_finite_real(mv) or not (0.0 <= float(mv) <= 5.0):
            errs.append(f"{tag}_PHAGOCYTOSIS_METRIC_EXCEEDS_5PCT_OR_INVALID:{mk}={mv!r}")
        else:
            ph_vals[mk] = float(mv)
    if (
        "obs_phagocytosis_index_pct" in ph_vals
        and "obs_phagocytosis_index_upper95_pct" in ph_vals
        and ph_vals["obs_phagocytosis_index_upper95_pct"] + 1e-9 < ph_vals["obs_phagocytosis_index_pct"]
    ):
        errs.append(f"{tag}_INVERTED_PHAGOCYTOSIS_UPPER95_LT_MEAN")
    if (
        "obs_complement_c3b_opsonized_phagocytosis_pct" in ph_vals
        and "obs_complement_c3b_opsonized_phagocytosis_upper95_pct" in ph_vals
        and ph_vals["obs_complement_c3b_opsonized_phagocytosis_upper95_pct"] + 1e-9
        < ph_vals["obs_complement_c3b_opsonized_phagocytosis_pct"]
    ):
        errs.append(f"{tag}_INVERTED_C3B_UPPER95_LT_MEAN")

    # Mandatory resting Hour-0 CD47 bounds & 50k hard floor (S2-HIGH-02)
    cd47_mean_raw = dm.get("obs_cd47_hour0_molecules")
    cd47_l95_raw = dm.get("obs_cd47_hour0_lower95_molecules")
    cd47_l95: float | None = None
    if not _is_finite_real(cd47_mean_raw) or float(cd47_mean_raw) < 0.0:
        errs.append(f"{tag}_CD47_MEAN_MISSING_OR_INVALID ({cd47_mean_raw!r})")
    if not _is_finite_real(cd47_l95_raw) or float(cd47_l95_raw) < 0.0:
        errs.append(f"{tag}_CD47_LOWER95_MISSING_OR_INVALID ({cd47_l95_raw!r})")
    else:
        cd47_l95 = float(cd47_l95_raw)
        if _is_finite_real(cd47_mean_raw) and cd47_l95 > float(cd47_mean_raw) + 1e-6:
            errs.append(f"{tag}_INVERTED_CD47_LOWER95_GT_MEAN")
        if cd47_l95 < 50000.0:
            errs.append(f"{tag}_CD47_BELOW_50K_HARD_FLOOR ({cd47_l95!r})")

    # Verdict-specific CD47 soft-cliff, DX-S, and 4-part GY-018 lot-bound scope checks (S2-HIGH-01 + S2-HIGH-02)
    if canonical_verdict == "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER" or dm.get("waiver_requested") is True:
        if dm.get("cd47_soft_cliff_active") is not True or dm.get("waiver_requested") is not True:
            errs.append(f"{tag}_GOVERNED_WAIVER_FLAGS_INCONSISTENT")
        if dm.get("dxs_verified") is not False:
            errs.append(f"{tag}_GOVERNED_WAIVER_DXS_VERIFIED_NOT_FALSE ({dm.get('dxs_verified')!r})")
        if cd47_l95 is not None and not (50000.0 <= cd47_l95 < 200000.0):
            errs.append(f"{tag}_GOVERNED_WAIVER_CD47_OUTSIDE_SOFT_CLIFF ({cd47_l95!r})")
        if not _is_hex64(dm.get("waiver_record_sha256")):
            errs.append(f"{tag}_GOVERNED_WAIVER_MISSING_VALID_RECORD_SHA256")
        bsk = dm.get("bound_scope_key")
        if not _is_unpadded_nonempty_str(bsk):
            errs.append(f"{tag}_GOVERNED_WAIVER_MISSING_BOUND_SCOPE_KEY")
        else:
            parts = bsk.split("::")
            if len(parts) != 4 or not all(_is_unpadded_nonempty_str(p) for p in parts):
                errs.append(f"{tag}_GOVERNED_WAIVER_SCOPE_KEY_NOT_4PART_GY018 ({bsk!r})")
            elif not lot_id or parts[3] != lot_id:
                errs.append(f"{tag}_GOVERNED_WAIVER_CROSS_LOT_SCOPE_MISMATCH (scope_lot={parts[3]!r}!=lot_id={lot_id!r})")

    if canonical_verdict == "PASS_GATE51_NO_WAIVER_REQUIRED":
        if dm.get("waiver_requested") is not False:
            errs.append(f"{tag}_NO_WAIVER_VERDICT_WITH_WAIVER_REQUESTED ({dm.get('waiver_requested')!r})")
        if dm.get("cd47_soft_cliff_active") is not False:
            errs.append(f"{tag}_NO_WAIVER_VERDICT_WITH_SOFT_CLIFF_ACTIVE ({dm.get('cd47_soft_cliff_active')!r})")
        if cd47_l95 is not None and cd47_l95 < 200000.0:
            errs.append(f"{tag}_NO_WAIVER_VERDICT_WITH_CD47_BELOW_200K ({cd47_l95!r})")

    return errs


def _validate_gate47_hardware_fields(
    rec: dict[str, Any],
    *,
    tag: str,
    required: bool,
) -> list[str]:
    """Validate 4A-OpenV3 active-O2 hardware fields on GATE-47 (required on 4A-OpenV3; checked if present on passive routes)."""
    errs: list[str] = []
    if required or "g47_02_empirical_perifusion_passed" in rec:
        if rec.get("g47_02_empirical_perifusion_passed") is not True:
            errs.append(
                f"{tag}_G47_02_EMPIRICAL_PERIFUSION_NOT_PASSED ({rec.get('g47_02_empirical_perifusion_passed')!r})"
            )
    if required or "g47_05_pressure_envelope_passed" in rec:
        if rec.get("g47_05_pressure_envelope_passed") is not True:
            errs.append(
                f"{tag}_G47_05_PRESSURE_ENVELOPE_NOT_PASSED ({rec.get('g47_05_pressure_envelope_passed')!r})"
            )
    if required or "passes_assembled_stack_full_gate" in rec:
        if rec.get("passes_assembled_stack_full_gate") is not True:
            errs.append(
                f"{tag}_ASSEMBLED_STACK_FULL_GATE_NOT_PASSED ({rec.get('passes_assembled_stack_full_gate')!r})"
            )
    if required or "aggregate_device_status" in rec:
        ads = rec.get("aggregate_device_status")
        if (
            not _is_unpadded_nonempty_str(ads)
            or not ads.startswith("QUALIFIED_")
            or any(tok in ads.upper() for tok in GATE47_DISALLOWED_STATUS_TOKENS)
        ):
            errs.append(f"{tag}_AGGREGATE_DEVICE_STATUS_HELD_OR_INVALID ({ads!r})")
    if required or "promoted_sole_buildable_lead" in rec:
        psl = rec.get("promoted_sole_buildable_lead")
        if (
            not _is_unpadded_nonempty_str(psl)
            or _norm_token(psl) in GATE47_DISALLOWED_LEAD_VALUES_NORM
            or any(tok in psl.upper() for tok in GATE47_DISALLOWED_STATUS_TOKENS)
        ):
            errs.append(f"{tag}_PROMOTED_SOLE_BUILDABLE_LEAD_INVALID ({psl!r})")
    return errs


def _validate_track2_gate_fields(
    gate_id: str,
    rec: dict[str, Any],
    *,
    product_id: str,
    raw_gate_source: str = "",
    tag: str,
) -> list[str]:
    """Strictly validate Track-2 Open-Track gates GATE-46..50 & GATE-52 (IIP-0069, IIP-0073..0076, IIP-0079 / DEC-161, IIP-0081 / DEC-163).

    Rejects generic 'PASS', foreign-gate verdicts, decision-key shadowing, held pre-lab statuses,
    Design-A exposure, cross-arm GATE-46 sub-gate laundering, drug/fallback/BLK/CCL22 firewall breaches,
    missing Kyoto/CiRA licence on Open-C / X-Open-v2, passive vs 4A-OpenV3 GATE-47 violations,
    3-site unoccupied-OSH-2b & non-canonical MHC-I+ DivGuard laundering on GATE-48,
    US-held OpenFokI-Het-v2/v3 / CoDA_OPEN_6F_ZFP / integrating DNA on GATE-49,
    and unearned GY-041/pre-GATE-49 lift or generic ATG substitutions on GATE-50.
    """
    errs: list[str] = []
    allowed_verdicts = TRACK2_PASSING_VERDICTS_BY_GATE[gate_id]
    seen_dec_items: list[tuple[str, Any]] = [(dk, rec[dk]) for dk in GATE51_DECISION_KEYS if dk in rec]
    if not seen_dec_items:
        errs.append(f"{tag}_MISSING_TRACK2_GATE_VERDICT")
    else:
        bad_verdicts = [
            (dk, dv)
            for dk, dv in seen_dec_items
            if not isinstance(dv, str) or dv not in allowed_verdicts
        ]
        if bad_verdicts:
            errs.append(f"{tag}_INVALID_OR_FOREIGN_PASSING_VERDICT ({dict(bad_verdicts)})")
        str_vals = {dv for _, dv in seen_dec_items if isinstance(dv, str)}
        if len(str_vals) > 1:
            errs.append(f"{tag}_CONFLICTING_DECISION_KEYS ({dict(seen_dec_items)})")

    if gate_id == "GATE-46":
        if rec.get("design_a_exposed") is not False:
            errs.append(f"{tag}_DESIGN_A_FIREWALL_VIOLATION ({rec.get('design_a_exposed')!r})")
        if rec.get("fto_counsel_signed_off") is not True:
            errs.append(f"{tag}_FTO_COUNSEL_NOT_SIGNED_OFF ({rec.get('fto_counsel_signed_off')!r})")
        if rec.get("bms_deucravacitinib_absent") is not True:
            errs.append(f"{tag}_BMS_DEUCRAVACITINIB_NOT_EXCLUDED ({rec.get('bms_deucravacitinib_absent')!r})")
        if product_id in ("X-Open-v2", "ISLET1_OPEN_XOPEN_V1") and rec.get("kyoto_cira_licence_executed") is not True:
            errs.append(f"{tag}_KYOTO_CIRA_LICENCE_NOT_EXECUTED ({rec.get('kyoto_cira_licence_executed')!r})")
        if raw_gate_source == "GATE-46-DOPEN" and product_id not in GATE46_DOPEN_PRODUCTS:
            errs.append(f"{tag}_SUBGATE_ARM_MISMATCH (GATE-46-DOPEN forbidden for product_id={product_id!r})")
        if raw_gate_source == "GATE-46-OHAPLO" and product_id not in GATE46_OHAPLO_PRODUCTS:
            errs.append(f"{tag}_SUBGATE_ARM_MISMATCH (GATE-46-OHAPLO forbidden for product_id={product_id!r})")
        if "subgate_id" in rec:
            sg46 = rec["subgate_id"]
            if not _is_unpadded_nonempty_str(sg46) or CANONICAL_SUBGATE_TO_GATE.get(sg46) != "GATE-46":
                errs.append(f"{tag}_SPOOFED_OR_FOREIGN_SUBGATE_ID ({sg46!r})")
        if "small_molecule_drugs" in rec:
            smd = rec["small_molecule_drugs"]
            if not isinstance(smd, list) or len(smd) > 0:
                errs.append(f"{tag}_SMALL_MOLECULE_DRUGS_FORBIDDEN ({smd!r})")
        if "contingency_fallback_gates" in rec:
            cfg = rec["contingency_fallback_gates"]
            if (
                not isinstance(cfg, list)
                or not all(_is_unpadded_nonempty_str(x) and x in GATE46_ALLOWED_CONTINGENCY_FALLBACKS for x in cfg)
                or len(set(cfg)) != len(cfg)
            ):
                errs.append(f"{tag}_DISALLOWED_CONTINGENCY_FALLBACK_GATES ({cfg!r})")
        for blk_k in GATE46_FORBIDDEN_TRUE_FLAGS:
            if blk_k in rec and rec[blk_k] is not False:
                errs.append(f"{tag}_FORBIDDEN_BLOCKLIST_FLAG_{blk_k.upper()} ({rec[blk_k]!r})")
        ccl_vals: list[tuple[str, bool]] = []
        for ck in ("ccl22_active", "ccl22_activated"):
            if ck in rec:
                cv = rec[ck]
                if not isinstance(cv, bool):
                    errs.append(f"{tag}_INVALID_{ck.upper()}_TYPE ({cv!r})")
                else:
                    ccl_vals.append((ck, cv))
        if len(ccl_vals) == 2 and ccl_vals[0][1] != ccl_vals[1][1]:
            errs.append(f"{tag}_CONFLICTING_CCL22_ACTIVE_KEYS ({dict(ccl_vals)})")
        clr_vals: list[tuple[str, bool]] = []
        for clrk in ("ccl22_counsel_clearance_executed", "ccl22_counsel_clearance_verified"):
            if clrk in rec:
                clrv = rec[clrk]
                if not isinstance(clrv, bool):
                    errs.append(f"{tag}_INVALID_{clrk.upper()}_TYPE ({clrv!r})")
                else:
                    clr_vals.append((clrk, clrv))
        if len(clr_vals) == 2 and clr_vals[0][1] != clr_vals[1][1]:
            errs.append(f"{tag}_CONFLICTING_CCL22_CLEARANCE_KEYS ({dict(clr_vals)})")
        if any(v is True for _, v in ccl_vals):
            if not any(v is True for _, v in clr_vals) or any(v is False for _, v in clr_vals):
                errs.append(f"{tag}_CCL22_UNCLEARED_PENDING_COUNSEL")
    elif gate_id == "GATE-47":
        uses_4a_verdict = any(dv == "PASS_GATE47_4A_OPENV3" for _, dv in seen_dec_items)
        if raw_gate_source == "GATE-47-4A-OPENV3":
            errs.extend(_validate_gate47_hardware_fields(rec, tag=tag, required=True))
            if "fto_2026_counsel_signed_off" in rec and rec["fto_2026_counsel_signed_off"] is not True:
                errs.append(f"{tag}_FTO_2026_COUNSEL_NOT_SIGNED_OFF ({rec['fto_2026_counsel_signed_off']!r})")
        else:
            if raw_gate_source == "GATE-47-FTO-2026" and uses_4a_verdict:
                errs.append(f"{tag}_FTO_SUBGATE_CANNOT_USE_4A_OPENV3_VERDICT")
            if rec.get("fto_2026_counsel_signed_off") is not True:
                errs.append(f"{tag}_FTO_2026_COUNSEL_NOT_SIGNED_OFF ({rec.get('fto_2026_counsel_signed_off')!r})")
            errs.extend(_validate_gate47_hardware_fields(rec, tag=tag, required=uses_4a_verdict))
    elif gate_id == "GATE-48":
        if rec.get("bank_qualified") is not True:
            errs.append(f"{tag}_BANK_QUALIFIED_REQUIRED_TRUE ({rec.get('bank_qualified')!r})")
        if rec.get("diploid_4site_occupancy_verified") is not True:
            errs.append(f"{tag}_DIPLOID_4SITE_OCCUPANCY_NOT_VERIFIED ({rec.get('diploid_4site_occupancy_verified')!r})")
        if rec.get("openswitch2_dual_trigger_verified") is not True:
            errs.append(f"{tag}_OPENSWITCH2_DUAL_TRIGGER_NOT_VERIFIED ({rec.get('openswitch2_dual_trigger_verified')!r})")
        if "unoccupied_osh2b_3site_claimed" in rec and rec["unoccupied_osh2b_3site_claimed"] is not False:
            errs.append(f"{tag}_3SITE_UNOCCUPIED_OSH2B_BLOCKED ({rec['unoccupied_osh2b_3site_claimed']!r})")
        for cnt_k in ("occupied_sites_count", "total_targeted_single_copy_insertions"):
            if cnt_k in rec:
                cv = rec[cnt_k]
                if not _is_strict_int(cv) or cv != 4:
                    errs.append(f"{tag}_INVALID_4SITE_COUNT ({cnt_k}={cv!r})")

        normalized_dict_containers: list[tuple[str, dict[str, str]]] = []
        occ_containers: list[tuple[str, Any]] = [
            (ck, rec[ck]) for ck in ("occupied_sites", "diploid_occupancy", "allele_occupancy") if ck in rec
        ]
        top_site_keys = [
            k
            for k in rec
            if k in EXPLICIT_DIPLOID_SITE_KEY_TO_CANONICAL or _norm_token(k) in EXPLICIT_DIPLOID_SITE_NORM_KEYS
        ]
        if top_site_keys:
            occ_containers.append(("top_level_site_keys", {k: rec[k] for k in top_site_keys}))

        resolved_bank_pid = GATE48_PRODUCT_ALIASES.get(product_id, product_id)
        bank_decl = CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS.get(resolved_bank_pid)
        for cname, cval in occ_containers:
            if isinstance(cval, list):
                if (
                    len(cval) != 4
                    or not all(_is_unpadded_nonempty_str(s) for s in cval)
                    or set(cval) != G48_05_REQUIRED_OCCUPIED_SITES
                ):
                    errs.append(f"{tag}_OCCUPIED_SITES_INCOMPLETE_OR_INVALID ({cname}={cval!r})")
            elif isinstance(cval, dict):
                mapped: dict[str, str] = {}
                container_ok = True
                for raw_sk, raw_sv in cval.items():
                    if not _is_unpadded_nonempty_str(raw_sk) or raw_sk not in EXPLICIT_DIPLOID_SITE_KEY_TO_CANONICAL:
                        errs.append(f"{tag}_OCCUPIED_SITES_INCOMPLETE_OR_INVALID ({cname} unknown key {raw_sk!r})")
                        container_ok = False
                        continue
                    canon_site = EXPLICIT_DIPLOID_SITE_KEY_TO_CANONICAL[raw_sk]
                    if canon_site in mapped:
                        errs.append(f"{tag}_OCCUPIED_SITES_DUPLICATE_SITE_KEY ({cname}.{raw_sk!r} -> {canon_site})")
                        container_ok = False
                        continue
                    if not _is_unpadded_nonempty_str(raw_sv):
                        errs.append(f"{tag}_OCCUPIED_SITES_INCOMPLETE_OR_INVALID ({cname}.{raw_sk}={raw_sv!r})")
                        container_ok = False
                        continue
                    norm_v = _norm_token(raw_sv)
                    if norm_v in UNOCCUPIED_SITE_MARKERS_NORM:
                        errs.append(f"{tag}_3SITE_UNOCCUPIED_SITE_MARKER_BLOCKED ({cname}.{canon_site}={raw_sv!r})")
                        container_ok = False
                        continue
                    if bank_decl is not None:
                        allowed_c = bank_decl[canon_site]
                        if raw_sv not in allowed_c:
                            errs.append(
                                f"{tag}_NON_CANONICAL_DIPLOID_SITE_CONSTRUCT ({cname}.{canon_site}={raw_sv!r} not in {sorted(allowed_c)} for {resolved_bank_pid!r})"
                            )
                            container_ok = False
                            continue
                    else:
                        if "divguard" in norm_v or raw_sv not in DIPLOID_ALLELE_SLOT_UNION[canon_site]:
                            errs.append(
                                f"{tag}_NON_CANONICAL_DIPLOID_SITE_CONSTRUCT ({cname}.{canon_site}={raw_sv!r} not allowed for {product_id!r})"
                            )
                            container_ok = False
                            continue
                    mapped[canon_site] = raw_sv
                if set(mapped.keys()) != G48_05_REQUIRED_OCCUPIED_SITES:
                    if container_ok:
                        errs.append(f"{tag}_OCCUPIED_SITES_INCOMPLETE_OR_INVALID ({cname} missing sites)")
                else:
                    normalized_dict_containers.append((cname, mapped))
            else:
                errs.append(f"{tag}_OCCUPIED_SITES_INVALID_TYPE ({cname}:{type(cval).__name__})")

        if len(normalized_dict_containers) > 1:
            base_name, base_map = normalized_dict_containers[0]
            for other_name, other_map in normalized_dict_containers[1:]:
                if other_map != base_map:
                    errs.append(f"{tag}_CONFLICTING_DIPLOID_OCCUPANCY_CONTAINERS ({base_name} != {other_name})")
    elif gate_id == "GATE-49":
        if rec.get("bank_qualified") is not True:
            errs.append(f"{tag}_BANK_QUALIFIED_REQUIRED_TRUE ({rec.get('bank_qualified')!r})")
        ed = rec.get("governed_editor_id")
        if not _is_unpadded_nonempty_str(ed) or ed != TRACK2_GOVERNED_PRIMARY_EDITOR_ID:
            errs.append(f"{tag}_GOVERNED_EDITOR_NOT_OPENFOKI_HET_V1 ({ed!r})")
        for ek in GATE49_EDITOR_ALIAS_KEYS:
            if ek == "governed_editor_id" or ek not in rec:
                continue
            ev = rec[ek]
            if not _is_unpadded_nonempty_str(ev) or ev != TRACK2_GOVERNED_PRIMARY_EDITOR_ID:
                errs.append(f"{tag}_CONFLICTING_OR_FORBIDDEN_EDITOR_ALIAS ({ek}={ev!r})")
        zfp_c = rec.get("zfp_chassis_id")
        if not _is_unpadded_nonempty_str(zfp_c) or zfp_c != TRACK2_GOVERNED_ZFP_CHASSIS_ID:
            errs.append(f"{tag}_ZFP_CHASSIS_NOT_MODULAR_6F_PRESELECTION ({zfp_c!r})")
        if "zfp_array_id" in rec:
            za = rec["zfp_array_id"]
            if not _is_unpadded_nonempty_str(za) or "coda" in _norm_token(za):
                errs.append(f"{tag}_FORBIDDEN_ZFP_ARRAY_ID ({za!r})")
        if "declared_constructs" in rec:
            dc = rec["declared_constructs"]
            if not isinstance(dc, list) or not all(_is_unpadded_nonempty_str(x) for x in dc):
                errs.append(f"{tag}_INVALID_DECLARED_CONSTRUCTS ({dc!r})")
            else:
                for item in dc:
                    nt = _norm_token(item)
                    if any(bad_tok in nt for bad_tok in GATE49_FORBIDDEN_CONSTRUCT_TOKENS):
                        errs.append(f"{tag}_FORBIDDEN_US_HELD_OR_BLOCKED_CONSTRUCT ({item!r})")
        if "delivery_modality" in rec:
            dm = rec["delivery_modality"]
            if not _is_unpadded_nonempty_str(dm) or dm not in GATE49_ALLOWED_DELIVERY_MODALITIES:
                errs.append(f"{tag}_DISALLOWED_DELIVERY_MODALITY ({dm!r})")
        if rec.get("g49_03_stage0_endpoint_qualified") is not True:
            errs.append(f"{tag}_G49_03_STAGE0_ENDPOINT_NOT_QUALIFIED ({rec.get('g49_03_stage0_endpoint_qualified')!r})")
        if rec.get("g49_05_foki_protein_clearance_passed") is not True:
            errs.append(f"{tag}_G49_05_FOKI_PROTEIN_CLEARANCE_NOT_PASSED ({rec.get('g49_05_foki_protein_clearance_passed')!r})")
    elif gate_id == "GATE-50":
        if rec.get("gy041_zero_unearned_credit_enforced") is not True:
            errs.append(f"{tag}_GY041_ZERO_UNEARNED_CREDIT_NOT_ENFORCED ({rec.get('gy041_zero_unearned_credit_enforced')!r})")
        g49_emp = rec.get("gate49_empirical_qualified", False)
        if not isinstance(g49_emp, bool):
            errs.append(f"{tag}_INVALID_GATE49_EMPIRICAL_QUALIFIED_TYPE ({g49_emp!r})")
        lift = rec.get("pre_gate49_editor_lift_pp")
        if not _is_finite_real(lift) or float(lift) < 0.0:
            errs.append(f"{tag}_INVALID_PRE_GATE49_EDITOR_LIFT_PP ({lift!r})")
        elif abs(float(lift)) > 1e-12:
            errs.append(f"{tag}_PRE_GATE49_NONZERO_EDITOR_LIFT_BLOCKED ({lift!r})")
        t_act_raw = rec.get("thymoglobuline_meld_atg_active", False)
        if not isinstance(t_act_raw, bool):
            errs.append(f"{tag}_INVALID_THYMOGLOBULINE_ACTIVE_TYPE ({t_act_raw!r})")
            t_act = False
        else:
            t_act = t_act_raw
        if raw_gate_source == "GATE-50-MELD-ATG-CONSENT" and t_act is not True:
            errs.append(f"{tag}_MELD_ATG_CONSENT_SUBGATE_REQUIRES_ACTIVE_TRUE ({rec.get('thymoglobuline_meld_atg_active')!r})")
        if t_act is True or raw_gate_source == "GATE-50-MELD-ATG-CONSENT":
            reg_id = rec.get("regimen_id")
            if not _is_unpadded_nonempty_str(reg_id) or reg_id != TRACK2_THYMOGLOBULINE_CANONICAL_REGIMEN_ID:
                errs.append(f"{tag}_THYMOGLOBULINE_REGIMEN_ID_INVALID ({reg_id!r})")
            if rec.get("gate30_atg_xreact_passed") is not True:
                errs.append(f"{tag}_GATE30_ATG_XREACT_NOT_PASSED ({rec.get('gate30_atg_xreact_passed')!r})")
            if not _is_hex64(rec.get("gate30_atg_xreact_sha256")):
                errs.append(f"{tag}_MISSING_OR_INVALID_GATE30_ATG_XREACT_SHA256")
            if "declared_drug" in rec:
                dd = rec["declared_drug"]
                if not _is_unpadded_nonempty_str(dd) or _norm_token(dd) not in GATE50_ALLOWED_THYMOGLOBULINE_DRUGS_NORM:
                    errs.append(f"{tag}_DECLARED_DRUG_NOT_THYMOGLOBULINE ({dd!r})")
        else:
            if "regimen_id" in rec and rec["regimen_id"] is not None:
                reg_id = rec["regimen_id"]
                if not _is_unpadded_nonempty_str(reg_id) or reg_id not in GATE50_ZERO_DRUG_REGIMENS:
                    errs.append(f"{tag}_UNDECLARED_OR_GENERIC_REGIMEN_ID_BLOCKED ({reg_id!r})")
            if "declared_drug" in rec and rec["declared_drug"] is not None:
                dd = rec["declared_drug"]
                if not _is_unpadded_nonempty_str(dd) or dd not in GATE50_ZERO_DRUG_DECLARED_DRUGS:
                    errs.append(f"{tag}_UNDECLARED_OR_GENERIC_DRUG_BLOCKED ({dd!r})")
            if "gate30_atg_xreact_passed" in rec and not isinstance(rec["gate30_atg_xreact_passed"], bool):
                errs.append(f"{tag}_INVALID_GATE30_ATG_XREACT_PASSED_TYPE ({rec['gate30_atg_xreact_passed']!r})")
        for bio_k in ("claimed_biologics", "declared_constructs"):
            if bio_k in rec:
                bv = rec[bio_k]
                if not isinstance(bv, list) or not all(_is_unpadded_nonempty_str(x) for x in bv):
                    errs.append(f"{tag}_INVALID_{bio_k.upper()} ({bv!r})")
                else:
                    for item in bv:
                        nt = _norm_token(item)
                        if nt == "dm1" or any(bad_tok in nt for bad_tok in GY041_BLOCKED_BIOLOGIC_TOKENS):
                            errs.append(f"{tag}_GY041_BLOCKED_BIOLOGIC_REJECTED ({bio_k}:{item!r})")
    elif gate_id == "GATE-52":
        if product_id not in GATE52_ELIGIBLE_PRODUCTS:
            errs.append(f"{tag}_INELIGIBLE_PRODUCT_FOR_GATE52 ({product_id!r})")
        if "subgate_id" in rec and rec["subgate_id"] != "GATE-46-ONULL":
            errs.append(f"{tag}_SPOOFED_OR_FOREIGN_SUBGATE_ID ({rec['subgate_id']!r})")
        if rec.get("phagocytosis_nonwaivable") is not True:
            errs.append(f"{tag}_PHAGOCYTOSIS_NONWAIVABLE_NOT_TRUE ({rec.get('phagocytosis_nonwaivable')!r})")
        for wk in ("waiver_requested", "waived"):
            if wk in rec and rec[wk] is not False:
                errs.append(f"{tag}_WAIVER_FORBIDDEN_OR_INVALID_TYPE ({wk}={rec[wk]!r})")
        if rec.get("gy043_auto_revoked") is not False:
            errs.append(f"{tag}_GY043_AUTO_REVOKED_NOT_FALSE ({rec.get('gy043_auto_revoked')!r})")
        if "live_odds_delta_pp" in rec:
            ld = rec["live_odds_delta_pp"]
            if not _is_finite_real(ld) or abs(float(ld)) > 1e-12:
                errs.append(f"{tag}_NONZERO_OR_INVALID_LIVE_ODDS_DELTA ({ld!r})")

        donor_counts: dict[str, int] = {}
        for cnt_k, min_v in (
            ("nk_donors_verified", 6),
            ("nk_cmv_pos_donors", 3),
            ("nk_cmv_neg_donors", 3),
            ("phagocytosis_donors_verified", 3),
        ):
            cv = rec.get(cnt_k)
            if _is_strict_int(cv) and cv >= 0:
                donor_counts[cnt_k] = cv
            if not _is_strict_int(cv) or cv < min_v:
                errs.append(f"{tag}_{cnt_k.upper()}_BELOW_MINIMUM ({cv!r} < {min_v})")
        if (
            "nk_donors_verified" in donor_counts
            and "nk_cmv_pos_donors" in donor_counts
            and "nk_cmv_neg_donors" in donor_counts
        ):
            if donor_counts["nk_cmv_pos_donors"] + donor_counts["nk_cmv_neg_donors"] != donor_counts["nk_donors_verified"]:
                errs.append(
                    f"{tag}_NK_CMV_DONOR_SUM_MISMATCH "
                    f"({donor_counts['nk_cmv_pos_donors']}+{donor_counts['nk_cmv_neg_donors']}!={donor_counts['nk_donors_verified']})"
                )
            elif donor_counts["nk_donors_verified"] > 0:
                if 3 * donor_counts["nk_cmv_pos_donors"] < donor_counts["nk_donors_verified"]:
                    errs.append(
                        f"{tag}_NK_CMV_POS_PROPORTION_BELOW_ONE_THIRD_FLOOR "
                        f"({donor_counts['nk_cmv_pos_donors']}/{donor_counts['nk_donors_verified']} < 1/3)"
                    )
                if 3 * donor_counts["nk_cmv_neg_donors"] < donor_counts["nk_donors_verified"]:
                    errs.append(
                        f"{tag}_NK_CMV_NEG_PROPORTION_BELOW_ONE_THIRD_FLOOR "
                        f"({donor_counts['nk_cmv_neg_donors']}/{donor_counts['nk_donors_verified']} < 1/3)"
                    )

        for pt_k, u95_k, max_pt, max_u95, lbl in (
            ("resting_nk_mean_lysis_pct", "resting_nk_u95_lysis_pct", 15.0, 20.0, "RESTING_NK"),
            ("ifng_primed_nk_mean_lysis_pct", "ifng_primed_nk_u95_lysis_pct", 15.0, 20.0, "IFNG_PRIMED_NK"),
            ("phagocytosis_mean_pct", "phagocytosis_u95_pct", 10.0, 15.0, "PHAGOCYTOSIS"),
        ):
            pv = rec.get(pt_k)
            uv = rec.get(u95_k)
            if not _is_finite_real(pv) or not (0.0 <= float(pv) <= max_pt + 1e-9):
                errs.append(f"{tag}_{lbl}_MEAN_EXCEEDS_LIMIT_OR_INVALID ({pv!r} > {max_pt})")
            if not _is_finite_real(uv) or not (0.0 <= float(uv) <= max_u95 + 1e-9):
                errs.append(f"{tag}_{lbl}_U95_EXCEEDS_LIMIT_OR_INVALID ({uv!r} > {max_u95})")
            if _is_finite_real(pv) and _is_finite_real(uv) and float(uv) + 1e-9 < float(pv):
                errs.append(f"{tag}_{lbl}_INVERTED_U95_LT_MEAN ({uv!r} < {pv!r})")

        # IIP-0094 / DEC-177: Mirror symmetric per-stratum CMV NK-lysis mean <= 15.0% and weighted-mean consistency
        for pos_k, neg_k, pool_k, arm_lbl in (
            ("resting_cmv_pos_nk_mean_lysis_pct", "resting_cmv_neg_nk_mean_lysis_pct", "resting_nk_mean_lysis_pct", "RESTING"),
            ("ifng_primed_cmv_pos_nk_mean_lysis_pct", "ifng_primed_cmv_neg_nk_mean_lysis_pct", "ifng_primed_nk_mean_lysis_pct", "IFNG_PRIMED"),
        ):
            vp = rec.get(pos_k)
            vn = rec.get(neg_k)
            if not _is_finite_real(vp) or not (0.0 <= float(vp) <= 15.0 + 1e-9):
                errs.append(f"{tag}_{arm_lbl}_CMV_POS_MEAN_EXCEEDS_LIMIT_OR_INVALID ({vp!r} > 15.0)")
            if not _is_finite_real(vn) or not (0.0 <= float(vn) <= 15.0 + 1e-9):
                errs.append(f"{tag}_{arm_lbl}_CMV_NEG_MEAN_EXCEEDS_LIMIT_OR_INVALID ({vn!r} > 15.0)")
            vpool = rec.get(pool_k)
            if (
                _is_finite_real(vp)
                and _is_finite_real(vn)
                and _is_finite_real(vpool)
                and "nk_donors_verified" in donor_counts
                and "nk_cmv_pos_donors" in donor_counts
                and "nk_cmv_neg_donors" in donor_counts
                and donor_counts["nk_donors_verified"] > 0
                and donor_counts["nk_cmv_pos_donors"] + donor_counts["nk_cmv_neg_donors"] == donor_counts["nk_donors_verified"]
            ):
                weighted = (
                    donor_counts["nk_cmv_pos_donors"] * float(vp)
                    + donor_counts["nk_cmv_neg_donors"] * float(vn)
                ) / donor_counts["nk_donors_verified"]
                if abs(weighted - float(vpool)) > 0.15 + 1e-9:
                    errs.append(
                        f"{tag}_{arm_lbl}_CMV_WEIGHTED_MEAN_MISMATCH (weighted={weighted:.2f} vs pooled={float(vpool):.2f})"
                    )

        pos_ctrl = rec.get("positive_control_nk_lysis_pct")
        if not _is_finite_real(pos_ctrl) or not (30.0 <= float(pos_ctrl) <= 100.0):
            errs.append(f"{tag}_POSITIVE_CONTROL_NK_LYSIS_BELOW_30PCT_OR_INVALID ({pos_ctrl!r})")
        # IIP-0095 / DEC-178: Mirror per-donor NK competence floor, donor count, scalar consistency, and orthogonal target type
        pos_min = rec.get("positive_control_nk_min_donor_lysis_pct")
        if not _is_finite_real(pos_min) or not (30.0 <= float(pos_min) <= 100.0):
            errs.append(f"{tag}_POSITIVE_CONTROL_MIN_DONOR_BELOW_30PCT_OR_INVALID ({pos_min!r})")
        pos_n = rec.get("positive_control_nk_donors_verified")
        if (
            not _is_strict_int(pos_n)
            or pos_n < 6
            or ("nk_donors_verified" in donor_counts and pos_n != donor_counts["nk_donors_verified"])
        ):
            errs.append(f"{tag}_POSITIVE_CONTROL_DONOR_COUNT_MISMATCH_OR_BELOW_MIN ({pos_n!r})")
        if rec.get("positive_control_nk_all_donors_competent") is not True:
            errs.append(
                f"{tag}_POSITIVE_CONTROL_ALL_DONORS_NOT_COMPETENT ({rec.get('positive_control_nk_all_donors_competent')!r})"
            )
        if _is_finite_real(pos_ctrl) and _is_finite_real(pos_min) and (0.0 <= float(pos_min) <= 100.0):
            if float(pos_ctrl) + 0.15 + 1e-9 < float(pos_min):
                errs.append(
                    f"{tag}_POSITIVE_CONTROL_SCALAR_BELOW_MIN_DONOR (scalar={float(pos_ctrl):.2f} < min={float(pos_min):.2f})"
                )
            if "nk_donors_verified" in donor_counts and donor_counts["nk_donors_verified"] >= 6:
                n_nk = donor_counts["nk_donors_verified"]
                max_achievable_mean = (float(pos_min) + (n_nk - 1) * 100.0) / n_nk
                if float(pos_ctrl) > max_achievable_mean + 0.15 + 1e-9:
                    errs.append(
                        f"{tag}_POSITIVE_CONTROL_SCALAR_EXCEEDS_MAX_FEASIBLE_MEAN (scalar={float(pos_ctrl):.2f} > max={max_achievable_mean:.2f})"
                    )
        pos_tgt = rec.get("positive_control_target_type")
        if not isinstance(pos_tgt, str) or pos_tgt not in ("K562", "CYTOKINE_PRIMED_BARE_CLASS_I_NULL_CONTROL"):
            errs.append(f"{tag}_POSITIVE_CONTROL_TARGET_TYPE_INVALID ({pos_tgt!r})")
        if rec.get("isogenic_wt_comparator_included") is not True:
            errs.append(f"{tag}_ISOGENIC_WT_COMPARATOR_NOT_INCLUDED ({rec.get('isogenic_wt_comparator_included')!r})")
        for hla_k in ("surface_hla_abc_pct", "surface_hla_e_pct"):
            hv = rec.get(hla_k)
            if not _is_finite_real(hv) or not (0.0 <= float(hv) < 2.0):
                errs.append(f"{tag}_RESIDUAL_{hla_k.upper()}_NOT_B2M_NULL ({hv!r})")
        if rec.get("reportable_stratifications_complete") is not True:
            errs.append(f"{tag}_REPORTABLE_STRATIFICATIONS_INCOMPLETE ({rec.get('reportable_stratifications_complete')!r})")
        # IIP-0091 / DEC-174: Plate binding & qualified complement-opsonized phagocytosis graded-HOLD diagnostic
        if rec.get("assay_controls_same_plate_verified") is not True:
            errs.append(f"{tag}_NK_PLATE_BINDING_NOT_VERIFIED ({rec.get('assay_controls_same_plate_verified')!r})")
        if rec.get("phagocytosis_same_plate_verified") is not True:
            errs.append(f"{tag}_PHAGOCYTOSIS_PLATE_BINDING_NOT_VERIFIED ({rec.get('phagocytosis_same_plate_verified')!r})")
        if rec.get("phagocytosis_isogenic_wt_comparator_included") is not True:
            errs.append(f"{tag}_PHAGOCYTOSIS_WT_COMPARATOR_NOT_INCLUDED ({rec.get('phagocytosis_isogenic_wt_comparator_included')!r})")
        if rec.get("complement_diagnostic_complete") is not True:
            errs.append(f"{tag}_COMPLEMENT_DIAGNOSTIC_INCOMPLETE ({rec.get('complement_diagnostic_complete')!r})")
        if rec.get("complement_serum_qualified") is not True:
            errs.append(f"{tag}_COMPLEMENT_SERUM_NOT_QUALIFIED ({rec.get('complement_serum_qualified')!r})")
        if rec.get("complement_diagnostic_graded_hold") is not False:
            errs.append(f"{tag}_COMPLEMENT_DIAGNOSTIC_GRADED_HOLD_ACTIVE ({rec.get('complement_diagnostic_graded_hold')!r})")
        if rec.get("complement_diagnostic_status") not in ("DIAGNOSTIC_CLEAR", "DIAGNOSTIC_WATCH_5_TO_10PCT"):
            errs.append(f"{tag}_COMPLEMENT_DIAGNOSTIC_STATUS_NOT_CLEARED ({rec.get('complement_diagnostic_status')!r})")
        c_mean = rec.get("complement_opsonized_phagocytosis_mean_pct")
        c_u95 = rec.get("complement_opsonized_phagocytosis_u95_pct")
        c_his = rec.get("complement_his_control_mean_pct")
        c_c3b = rec.get("complement_c3b_ic3b_pct_positive")
        if not _is_finite_real(c_mean) or not (0.0 <= float(c_mean) <= 10.0):
            errs.append(f"{tag}_COMPLEMENT_OPSONIZED_MEAN_EXCEEDS_GRADED_HOLD_OR_INVALID ({c_mean!r})")
        if not _is_finite_real(c_u95) or not (0.0 <= float(c_u95) <= 15.0):
            errs.append(f"{tag}_COMPLEMENT_OPSONIZED_U95_EXCEEDS_GRADED_HOLD_OR_INVALID ({c_u95!r})")
        if _is_finite_real(c_mean) and _is_finite_real(c_u95) and float(c_u95) + 1e-9 < float(c_mean):
            errs.append(f"{tag}_COMPLEMENT_OPSONIZED_INVERTED_U95_LT_MEAN ({c_u95!r} < {c_mean!r})")
        if not _is_finite_real(c_his) or not (0.0 <= float(c_his) <= 100.0):
            errs.append(f"{tag}_COMPLEMENT_HIS_CONTROL_MEAN_INVALID ({c_his!r})")
        elif _is_finite_real(c_mean) and float(c_mean) > 5.0 + 1e-9 and (float(c_mean) - float(c_his)) > 5.0 + 1e-9:
            errs.append(f"{tag}_COMPLEMENT_NHS_MINUS_HIS_EXCEEDS_5PP_GRADED_HOLD ({float(c_mean) - float(c_his):.2f} pp)")
        if not _is_finite_real(c_c3b) or not (0.0 <= float(c_c3b) <= 100.0):
            errs.append(f"{tag}_COMPLEMENT_C3B_FLOW_INVALID ({c_c3b!r})")

    return errs


def _validate_gate45_derived_summary(
    rec: dict[str, Any],
    derived_summary: dict[str, Any],
    *,
    tag: str,
    surface_missing: bool,
) -> list[str]:
    """S2-MEDIUM-03: Validate derived_summary parity, non-failing verdict/exit_code, flags, stops, and non-zero digests on GATE-45."""
    errs: list[str] = []
    for dk in (
        "part_a_on_target_unblocked_u95",
        "enrollment_roster_sha256",
        "source_observation_sha256",
        "trackb_atg_triggered",
        "producer_gate_id",
        "f_blockable_share_l95",
        "debris_recall_l95_suppressed_frac",
        "residual_unblocked_class_ii_u95",
        "residual_class2_recall_u95_frac",
        "unrelated_recall_retained_l95",
        "unrelated_recall_preserved",
        "part_a_on_target_min_mean_suppression_pct",
        "gate32_base_verdict",
        "trackb_retirement_authorized",
        "channel_a_credit_cap_f",
    ):
        if dk not in derived_summary:
            continue
        sub_v = derived_summary[dk]
        if dk not in rec:
            if surface_missing and dk in (
                "part_a_on_target_unblocked_u95",
                "enrollment_roster_sha256",
                "source_observation_sha256",
                "trackb_atg_triggered",
                "producer_gate_id",
            ):
                rec[dk] = sub_v
        else:
            top_v = rec[dk]
            if isinstance(top_v, bool) or isinstance(sub_v, bool):
                mismatch = (type(top_v) is not type(sub_v)) or (top_v != sub_v)
            elif isinstance(top_v, (int, float)) and isinstance(sub_v, (int, float)):
                mismatch = not (math.isfinite(float(top_v)) and math.isfinite(float(sub_v)) and abs(float(top_v) - float(sub_v)) <= 1e-9)
            else:
                mismatch = (type(top_v) is not type(sub_v)) or (top_v != sub_v)
            if mismatch:
                errs.append(f"{tag}: CONFLICTING_DERIVED_SUMMARY_{dk.upper()}")

    for dig_k in DIGEST_TUPLE_KEYS + EXTRA_HEX64_KEYS:
        if dig_k in derived_summary and not _is_hex64(derived_summary[dig_k]):
            errs.append(f"{tag}: INVALID_OR_ZERO_HEX64_DIGEST_DERIVED_SUMMARY_{dig_k.upper()} ({derived_summary[dig_k]!r})")

    if "trackb_atg_triggered" in derived_summary and derived_summary["trackb_atg_triggered"] is not False:
        errs.append(f"{tag}: DERIVED_SUMMARY_TRACKB_ATG_FIREWALL_VIOLATION")

    errs.extend(_validate_gate45_quantitative_fields(derived_summary, tag=f"{tag}_DERIVED_SUMMARY"))

    if "part_a_on_target_unblocked_u95" in derived_summary:
        du = derived_summary["part_a_on_target_unblocked_u95"]
        if isinstance(du, bool) or not isinstance(du, (int, float)) or not math.isfinite(float(du)) or not (0.0 <= float(du) <= 0.30):
            errs.append(f"{tag}: DERIVED_SUMMARY_PART_A_U95_OUT_OF_RANGE ({du!r})")

    for sk in ("authority_scope", "component_scope"):
        if sk in derived_summary:
            sv = derived_summary[sk]
            if not _is_unpadded_nonempty_str(sv) or sv not in CLINICAL_RELEASE_SCOPES:
                errs.append(f"{tag}: DERIVED_SUMMARY_NON_CLINICAL_SCOPE ({sk}={sv!r})")
    if "release_authorizing" in derived_summary and derived_summary["release_authorizing"] is not True:
        errs.append(f"{tag}: DERIVED_SUMMARY_RELEASE_AUTHORIZING_NOT_TRUE ({derived_summary['release_authorizing']!r})")
    if "promotion_authorized" in derived_summary and derived_summary["promotion_authorized"] is not True:
        errs.append(f"{tag}: DERIVED_SUMMARY_PROMOTION_NOT_AUTHORIZED ({derived_summary['promotion_authorized']!r})")
    if "bank_qualified" in derived_summary and derived_summary["bank_qualified"] is not True:
        errs.append(f"{tag}: DERIVED_SUMMARY_BANK_NOT_QUALIFIED ({derived_summary['bank_qualified']!r})")
    if "physical_qualification_complete" in derived_summary and derived_summary["physical_qualification_complete"] is not True:
        errs.append(f"{tag}: DERIVED_SUMMARY_PHYSICAL_QUALIFICATION_INCOMPLETE")
    if "modeled_qualification_only" in derived_summary and derived_summary["modeled_qualification_only"] is not False:
        errs.append(f"{tag}: DERIVED_SUMMARY_MODELED_QUALIFICATION_ONLY")
    for stop_k in ("hard_stops", "holds", "failures"):
        if stop_k in derived_summary:
            sv = derived_summary[stop_k]
            if not isinstance(sv, list) or len(sv) > 0:
                errs.append(f"{tag}: DERIVED_SUMMARY_CONTAINS_{stop_k.upper()}_OR_INVALID_TYPE ({sv!r})")
    errs.extend(_validate_reasons_field(derived_summary, tag=f"{tag}_DERIVED_SUMMARY"))

    dec_keys = ("decision", "status", "verdict", "debris_recall_verdict")
    has_any_dec_indicator = any(k in derived_summary for k in dec_keys + ("pass", "exit_code"))
    if has_any_dec_indicator:
        _, ds_passes, ds_dec_errs = _check_decision_fields(
            derived_summary,
            tag=f"{tag}_DERIVED_SUMMARY",
            keys=dec_keys,
        )
        errs.extend(ds_dec_errs)
        has_named_dec = any(k in derived_summary for k in dec_keys)
        if has_named_dec and not ds_passes:
            errs.append(f"{tag}: DERIVED_SUMMARY_VERDICT_NOT_PASSING")
        if "pass" in derived_summary and derived_summary["pass"] is not True:
            errs.append(f"{tag}: DERIVED_SUMMARY_PASS_NOT_TRUE")
        if "exit_code" in derived_summary and (isinstance(derived_summary["exit_code"], bool) or derived_summary["exit_code"] != 0):
            errs.append(f"{tag}: DERIVED_SUMMARY_EXIT_CODE_NONZERO ({derived_summary['exit_code']!r})")

    return errs


def _verify_wave7_receipt_self_hash(rec: dict[str, Any]) -> bool:
    """Verify Wave-7 canonical self-hash (receipt_sha256 == sha256(canonical_json(rec without receipt_sha256)))."""
    raw_sha = rec.get("receipt_sha256")
    if not _is_hex64(raw_sha):
        return False
    body = {k: v for k, v in rec.items() if k != "receipt_sha256"}
    return raw_sha == _sha256_bytes(_canonical_json(body).encode("utf-8"))


def _is_wave7_content_receipt(
    rec: dict[str, Any],
    *,
    downstream_g: str,
    expected_stage: str,
    producer_sha_key: str,
    from_fv2_ev: bool = False,
) -> bool:
    """Identify a canonical Wave-7 GATE-42 content receipt (requires foundry_v2_gate36_evidence provenance & verified receipt_sha256)."""
    return (
        from_fv2_ev
        and downstream_g == "GATE-42"
        and rec.get("stage") == expected_stage
        and _is_hex64(rec.get("receipt_sha256"))
        and _is_hex64(rec.get(producer_sha_key))
        and _is_hex64(rec.get("parent_receipt_sha256"))
        and _is_unpadded_nonempty_str(rec.get("recorded_at_utc"))
        and _verify_wave7_receipt_self_hash(rec)
    )


def adapt_gate30_atg_xreact(result: dict[str, Any]) -> dict[str, Any]:
    """Inspect one unmodified IIP-0042 result without substituting it for GATE-30.

    The digest covers canonical JSON for the complete output. It binds the two
    receipts to the same content but cannot authenticate its source or custody.
    """
    if not isinstance(result, dict) or result.get("gate_id") != "GATE_30_ATG_XREACT":
        raise ValueError("Expected GATE_30_ATG_XREACT producer output")
    _validate_strict_finite_json(result, "gate30_atg_xreact_result")
    count = result.get("lots_evaluated")
    lots = result.get("per_lot_verdicts")
    passed = (
        result.get("verdict") == "PASS"
        and result.get("controls_valid") is True
        and result.get("reasons") == []
        and _is_strict_int(count) and count >= 2
        and isinstance(lots, dict) and len(lots) == count
        and all(
            _is_unpadded_nonempty_str(key) and isinstance(row, dict) and row.get("lot_verdict") == "PASS"
            for key, row in lots.items()
        )
        and result.get("release_authorizing", False) is False
    )
    return {
        "gate_id": "GATE_30_ATG_XREACT",
        "parent_gate_id": "GATE-30",
        "decision_passes": passed,
        "producer_output_sha256": _sha256_bytes(_canonical_json(result).encode("utf-8")),
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
    }


def _gate31_component_passed(record: dict[str, Any]) -> bool:
    """Only a DEC-134 component qualification can support the GATE-44 co-check."""
    return (
        record.get("verdict") == "PASS_GATE_31_COUPLED_CAO2_LOT"
        and record.get("policy_decision_id") == "DEC-134"
        and record.get("authority_decision_id") == "DEC-166"
        and record.get("authority_scope") == "COMPONENT_QUALIFICATION_ONLY"
        and record.get("component_qualification_passed") is True
        and record.get("release_authorizing") is False
        and _is_strict_int(record.get("exit_code"))
        and record["exit_code"] == 0
    )


def _gate0v_registry() -> dict[str, str]:
    """Read the same two governed identity sources as the native composite."""
    products = _load_json_strict(ROOT / "data/protocols/islet1_product_definitions_v0.8.0.json")
    side = _load_json_strict(ROOT / "data/protocols/iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json")
    suite = side["modeb_core_abx_ciita_exon5_suite"]
    ids: dict[str, str] = {}
    for product in products["products"]:
        cid = product["product_variant_id"]
        for name in (cid, *product.get("aliases", [])):
            if ids.setdefault(name, cid) != cid:
                raise ValueError("Ambiguous product alias in registry")
    for group in ("active_wave5_go_scope_donors", "archived_hold_comparator_donors"):
        for entry in suite[group]:
            cid = entry["fasta_record_id"]
            if ids.setdefault(cid, cid) != cid:
                raise ValueError("Ambiguous product identifier in side contract")
    return ids


def _shadow_bank_policy(topology: dict[str, Any], errors: list[str]) -> dict[str, str]:
    """Split slots inherit the parent rule. No missing or downgraded rules."""
    policies = {}
    for gate in topology["gates"]:
        gid = gate["gate_id"]
        expected = "OPTIONAL_MUST_AGREE" if gid in {"GATE-46", "GATE-47"} else "REQUIRED"
        if gate.get("shadow_bank_policy") != expected or gid in policies:
            errors.append(f"INVALID_SHADOW_BANK_POLICY_ON_{gid}")
        policies[gid] = expected
    return policies


def adapt_gate_envelope(raw_receipt: dict[str, Any], topology: dict[str, Any]) -> dict[str, Any]:
    """
    Losslessly normalize any supported OpenIslet gate receipt envelope
    (v2_round5_unified, wave7_receipt_sha256, companion_dict, frozen_wetlab_contract)
    into a unified read-only shadow inspection record WITHOUT promoting authority_scope.
    """
    if not isinstance(raw_receipt, dict):
        raise ValueError("Gate receipt must be a JSON object")
    _validate_strict_finite_json(raw_receipt, "gate_receipt")

    gates_by_id = {g["gate_id"]: g for g in topology["gates"]}

    # HIGH-13 + MEDIUM-01 + MEDIUM-02: Validate all present gate identifier fields strictly
    raw_id_fields: dict[str, str] = {}
    for id_k in ("gate_id", "producer_gate_id", "gate_source"):
        if id_k in raw_receipt:
            rv = raw_receipt[id_k]
            if not isinstance(rv, str) or not rv.strip():
                raise ValueError(f"Invalid {id_k!r} in receipt: {rv!r}")
            if rv != rv.strip():
                raise ValueError(f"Whitespace-padded {id_k!r} rejected in receipt: {rv!r}")
            raw_id_fields[id_k] = rv

    explicit_gid = raw_id_fields.get("gate_id", "")
    producer_gid = raw_id_fields.get("producer_gate_id", "")
    raw_source_gid = raw_id_fields.get("gate_source", "")
    source_gid_norm = CANONICAL_SUBGATE_TO_GATE.get(raw_source_gid, raw_source_gid) if raw_source_gid else ""

    # Canonical sole cross-gate exception: GATE-45 bridge producing gate_source='GATE-32' in v2_round5_unified
    is_canonical_gate45_bridge = (
        producer_gid == "GATE-45"
        and raw_source_gid == "GATE-32"
        and (not explicit_gid or explicit_gid == "GATE-45")
    )
    if is_canonical_gate45_bridge:
        gate_id = "GATE-45"
    else:
        present_norm_ids = [x for x in (explicit_gid, producer_gid, source_gid_norm) if x]
        if not present_norm_ids:
            raise ValueError("Missing gate identifier (gate_id / producer_gate_id / gate_source) in receipt")
        if len(set(present_norm_ids)) > 1:
            raise ValueError(
                f"Conflicting gate identifiers in receipt: gate_id={explicit_gid!r}, "
                f"producer_gate_id={producer_gid!r}, gate_source={raw_source_gid!r}"
            )
        gate_id = present_norm_ids[0]

    if gate_id == "GATE_30_ATG_XREACT":
        raise ValueError("GATE_30_ATG_XREACT is subgate evidence only. Attach gate30_atg_xreact_result to GATE-30.")
    if gate_id not in gates_by_id:
        raise ValueError(f"Unregistered gate_id in receipt: {gate_id!r}")
    gate_meta = gates_by_id[gate_id]

    if "envelope_family" in raw_receipt:
        raw_ef = raw_receipt["envelope_family"]
        if not _is_unpadded_nonempty_str(raw_ef):
            raise ValueError(f"{gate_id}: invalid or whitespace-padded envelope_family {raw_ef!r}")
        envelope_family = raw_ef
    else:
        envelope_family = gate_meta["envelope_family"]
    if envelope_family not in topology["envelope_families"]:
        raise ValueError(f"{gate_id}: unknown envelope_family {envelope_family!r}")
    if envelope_family != gate_meta["envelope_family"]:
        raise ValueError(
            f"{gate_id}: envelope_family mismatch (declared={envelope_family!r} != registered={gate_meta['envelope_family']!r})"
        )

    scope_violations: list[str] = []

    # S3-MEDIUM-01: Unconditionally verify Wave-7 self-hash on any Wave-7 receipt carrying stage (rejects both tampered AND stripped receipt_sha256)
    if envelope_family == "wave7_receipt_sha256" and "stage" in raw_receipt:
        if not _verify_wave7_receipt_self_hash(raw_receipt):
            scope_violations.append(f"{gate_id}: WAVE7_RECEIPT_SHA256_TAMPERED")

    # Lossless cross-envelope field normalization (fail closed on conflicting alias pairs)
    normalized_payload = dict(raw_receipt)

    xreact = None
    if "gate30_atg_xreact_result" in raw_receipt:
        if gate_id != "GATE-30":
            scope_violations.append(f"{gate_id}: ATG_XREACT_RESULT_REQUIRES_GATE-30_PARENT")
        else:
            xreact = adapt_gate30_atg_xreact(raw_receipt["gate30_atg_xreact_result"])
            if not xreact["decision_passes"]:
                scope_violations.append("GATE-30_ATG_XREACT_SUBGATE_NOT_PASSING")
            if raw_receipt.get("gate30_atg_xreact_sha256") != xreact["producer_output_sha256"]:
                scope_violations.append("GATE-30_ATG_XREACT_RESULT_SHA256_MISMATCH")

    # S2-HIGH-01 + S3-MEDIUM-01: Surface & strictly type-check canonical Wave-7 GATE-42["foundry_v2_gate36_evidence"]
    fv2_ev: dict[str, Any] | None = None
    if "foundry_v2_gate36_evidence" in raw_receipt:
        raw_fv2 = raw_receipt["foundry_v2_gate36_evidence"]
        if gate_id != "GATE-42":
            scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_ONLY_ALLOWED_ON_GATE42")
        if not isinstance(raw_fv2, dict):
            scope_violations.append(
                f"{gate_id}: INVALID_FOUNDRY_V2_GATE36_EVIDENCE_TYPE (expected dict, got {type(raw_fv2).__name__})"
            )
        elif len(raw_fv2) == 0:
            scope_violations.append(f"{gate_id}: EMPTY_FOUNDRY_V2_GATE36_EVIDENCE_REJECTED")
        else:
            fv2_ev = raw_fv2
            if fv2_ev.get("stage") != "GATE-36-FOUNDRY-V2":
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_STAGE_INVALID ({fv2_ev.get('stage')!r})")
            if not _is_unpadded_nonempty_str(fv2_ev.get("lot_id")):
                scope_violations.append(
                    f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_MISSING_OR_INVALID_LOT_ID ({fv2_ev.get('lot_id')!r})"
                )
            if not _is_unpadded_nonempty_str(fv2_ev.get("product_id")):
                scope_violations.append(
                    f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_MISSING_OR_INVALID_PRODUCT_ID ({fv2_ev.get('product_id')!r})"
                )
            for fv2_dk in ("receipt_sha256", "canonical_gate36_producer_sha256", "parent_receipt_sha256"):
                if fv2_dk not in fv2_ev or not _is_hex64(fv2_ev[fv2_dk]):
                    scope_violations.append(f"{gate_id}: INVALID_OR_MISSING_FOUNDRY_V2_GATE36_EVIDENCE_DIGEST_{fv2_dk.upper()}")
            if not _verify_wave7_receipt_self_hash(fv2_ev):
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_RECEIPT_SHA256_TAMPERED")
            for fv2_req_vk in ("verdict", "canonical_gate36_verdict"):
                fv2_v = fv2_ev.get(fv2_req_vk)
                if not _is_unpadded_nonempty_str(fv2_v) or fv2_v not in PASSING_DECISIONS:
                    scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_NOT_PASSING ({fv2_req_vk}={fv2_v!r})")
            for fv2_opt_vk in ("decision", "status"):
                if fv2_opt_vk in fv2_ev:
                    fv2_v = fv2_ev[fv2_opt_vk]
                    if not _is_unpadded_nonempty_str(fv2_v) or fv2_v not in PASSING_DECISIONS:
                        scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_NOT_PASSING ({fv2_opt_vk}={fv2_v!r})")
            if "pass" in fv2_ev and fv2_ev["pass"] is not True:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_PASS_NOT_TRUE ({fv2_ev['pass']!r})")
            if "exit_code" in fv2_ev and (isinstance(fv2_ev["exit_code"], bool) or fv2_ev["exit_code"] != 0):
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_EXIT_CODE_NONZERO ({fv2_ev['exit_code']!r})")
            for stop_k in ("hard_stops", "holds", "failures"):
                if stop_k in fv2_ev:
                    sv = fv2_ev[stop_k]
                    if not isinstance(sv, list) or len(sv) > 0:
                        scope_violations.append(
                            f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_CONTAINS_{stop_k.upper()}_OR_INVALID_TYPE ({sv!r})"
                        )
            scope_violations.extend(_validate_reasons_field(fv2_ev, tag=f"{gate_id}_FOUNDRY_V2_GATE36_EVIDENCE"))
            if fv2_ev.get("foundry_v2_module_scope") != "INTRINSIC_CUFF_BIOLOGICS_NO_EXOGENOUS_SHIELD":
                scope_violations.append(
                    f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_INVALID_MODULE_SCOPE ({fv2_ev.get('foundry_v2_module_scope')!r})"
                )
            if fv2_ev.get("exogenous_shield_excluded_from_drug_free_scope") is not True:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_SHIELD_NOT_EXCLUDED")
            if fv2_ev.get("matched_foundry_exposure_verified") is not True:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_EXPOSURE_UNVERIFIED")
            if fv2_ev.get("evidence_scope") != "exact_product":
                scope_violations.append(
                    f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_SCOPE_NOT_EXACT_PRODUCT ({fv2_ev.get('evidence_scope')!r})"
                )
            if "active_drug_free_modules" not in fv2_ev:
                scope_violations.append(f"{gate_id}: MISSING_FOUNDRY_V2_ACTIVE_DRUG_FREE_MODULES")
            mod_shas = fv2_ev.get("module_producer_receipt_sha256s")
            act_m = fv2_ev.get("active_drug_free_modules")
            if (
                not isinstance(mod_shas, dict)
                or len(mod_shas) == 0
                or not all(_is_unpadded_nonempty_str(mk) and _is_hex64(mv) for mk, mv in mod_shas.items())
                or (isinstance(act_m, list) and all(isinstance(x, str) for x in act_m) and set(mod_shas.keys()) != set(act_m))
            ):
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_INVALID_MODULE_PRODUCER_SHA256S")
            for fv2_sk in ("authority_scope", "component_scope"):
                if fv2_sk in fv2_ev:
                    fv2_sc = fv2_ev[fv2_sk]
                    if not _is_unpadded_nonempty_str(fv2_sc) or fv2_sc not in ("COMPONENT_QUALIFICATION_ONLY", "CLINICAL_LOT_RELEASE"):
                        scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_INVALID_SCOPE ({fv2_sk}={fv2_sc!r})")
            if "release_authorizing" in fv2_ev and fv2_ev["release_authorizing"] is not False:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_RELEASE_AUTHORIZING_BLOCKED")
            if "promotion_authorized" in fv2_ev and fv2_ev["promotion_authorized"] is not False:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_PROMOTION_AUTHORIZED_BLOCKED")
            if "bank_qualified" in fv2_ev and fv2_ev["bank_qualified"] is not False:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_BANK_QUALIFIED_BLOCKED")
            if "route_id" in fv2_ev and not _is_unpadded_nonempty_str(fv2_ev["route_id"]):
                scope_violations.append(
                    f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_INVALID_ROUTE_ID ({fv2_ev['route_id']!r})"
                )
            if isinstance(act_m, list) and "GATE-36-CUFF" in act_m:
                if not isinstance(fv2_ev.get("live_gate32_debris_recall_receipt"), dict):
                    scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_MISSING_GATE32_RECEIPT")
                if not isinstance(fv2_ev.get("gate39_cuff_stratum_coverage_receipt"), dict):
                    scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_MISSING_GATE39_RECEIPT")
            if "physical_qualification_complete" in fv2_ev and fv2_ev["physical_qualification_complete"] is not True:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_PHYSICAL_QUALIFICATION_INCOMPLETE")
            if "modeled_qualification_only" in fv2_ev and fv2_ev["modeled_qualification_only"] is not False:
                scope_violations.append(f"{gate_id}: FOUNDRY_V2_GATE36_EVIDENCE_MODELED_QUALIFICATION_ONLY")
            for fv2_k, conflict_code in (
                ("active_drug_free_modules", "CONFLICTING_FOUNDRY_V2_ACTIVE_DRUG_FREE_MODULES"),
                ("live_gate32_debris_recall_receipt", "CONFLICTING_FOUNDRY_V2_GATE32_RECEIPT"),
                ("live_gate32_debris_recall_record", "CONFLICTING_FOUNDRY_V2_GATE32_RECORD"),
                ("gate39_cuff_stratum_coverage_receipt", "CONFLICTING_FOUNDRY_V2_GATE39_RECEIPT"),
                ("gate39_cuff_stratum_coverage_record", "CONFLICTING_FOUNDRY_V2_GATE39_RECORD"),
            ):
                if fv2_k in fv2_ev:
                    if fv2_k not in normalized_payload:
                        normalized_payload[fv2_k] = fv2_ev[fv2_k]
                    elif not _json_equal(normalized_payload[fv2_k], fv2_ev[fv2_k]):
                        scope_violations.append(f"{gate_id}: {conflict_code}")

    if "gate36_live_gate32_debris_recall_record" in raw_receipt:
        if "live_gate32_debris_recall_record" not in normalized_payload:
            normalized_payload["live_gate32_debris_recall_record"] = raw_receipt["gate36_live_gate32_debris_recall_record"]
        elif not _json_equal(normalized_payload["live_gate32_debris_recall_record"], raw_receipt["gate36_live_gate32_debris_recall_record"]):
            scope_violations.append(f"{gate_id}: CONFLICTING_ALIAS_KEYS_GATE32_RECORD")
    if "live_gate32_debris_recall_receipt" in normalized_payload:
        raw_g32_rcpt = normalized_payload["live_gate32_debris_recall_receipt"]
        if raw_g32_rcpt == WAVE7_G32_NA_SENTINEL:
            if "live_gate32_debris_recall_record" in normalized_payload:
                scope_violations.append(f"{gate_id}: CONFLICTING_GATE32_RECORD_AND_NA_SENTINEL")
        else:
            if not isinstance(raw_g32_rcpt, dict):
                scope_violations.append(
                    f"{gate_id}: INVALID_GATE32_RECEIPT_TYPE (expected dict or N/A sentinel, got {type(raw_g32_rcpt).__name__})"
                )
            if "live_gate32_debris_recall_record" not in normalized_payload:
                normalized_payload["live_gate32_debris_recall_record"] = raw_g32_rcpt
            elif not _json_equal(normalized_payload["live_gate32_debris_recall_record"], raw_g32_rcpt):
                scope_violations.append(f"{gate_id}: CONFLICTING_ALIAS_KEYS_GATE32_RECEIPT")
    if "gate39_cuff_stratum_coverage_receipt" in normalized_payload:
        raw_g39_rcpt = normalized_payload["gate39_cuff_stratum_coverage_receipt"]
        if raw_g39_rcpt == WAVE7_G39_NA_SENTINEL:
            if "gate39_cuff_stratum_coverage_record" in normalized_payload:
                scope_violations.append(f"{gate_id}: CONFLICTING_GATE39_RECORD_AND_NA_SENTINEL")
        else:
            if not isinstance(raw_g39_rcpt, dict):
                scope_violations.append(
                    f"{gate_id}: INVALID_GATE39_RECEIPT_TYPE (expected dict or N/A sentinel, got {type(raw_g39_rcpt).__name__})"
                )
            if "gate39_cuff_stratum_coverage_record" not in normalized_payload:
                normalized_payload["gate39_cuff_stratum_coverage_record"] = raw_g39_rcpt
            elif not _json_equal(normalized_payload["gate39_cuff_stratum_coverage_record"], raw_g39_rcpt):
                scope_violations.append(f"{gate_id}: CONFLICTING_ALIAS_KEYS_GATE39_RECEIPT")
    if "five_transgene_joint" in raw_receipt:
        if "joint" not in raw_receipt:
            normalized_payload["joint"] = raw_receipt["five_transgene_joint"]
        elif not _json_equal(raw_receipt["joint"], raw_receipt["five_transgene_joint"]):
            scope_violations.append(f"{gate_id}: CONFLICTING_ALIAS_KEYS_JOINT")

    # S2-HIGH-01: Strictly allowlist/validate active_drug_free_modules tokens & non-list types
    if "active_drug_free_modules" in normalized_payload:
        raw_dfm = normalized_payload["active_drug_free_modules"]
        if not isinstance(raw_dfm, list) or len(raw_dfm) == 0:
            scope_violations.append(
                f"{gate_id}: INVALID_ACTIVE_DRUG_FREE_MODULES_TYPE (expected non-empty list, got {type(raw_dfm).__name__})"
            )
        else:
            seen_dfm: set[str] = set()
            for tok in raw_dfm:
                if not _is_unpadded_nonempty_str(tok):
                    scope_violations.append(f"{gate_id}: INVALID_ACTIVE_DRUG_FREE_MODULE_TOKEN ({tok!r})")
                elif tok not in ALLOWED_WAVE7_DRUG_FREE_MODULES:
                    scope_violations.append(f"{gate_id}: DISALLOWED_ACTIVE_DRUG_FREE_MODULE_TOKEN ({tok!r})")
                elif tok in seen_dfm:
                    scope_violations.append(f"{gate_id}: DUPLICATE_ACTIVE_DRUG_FREE_MODULE_TOKEN ({tok!r})")
                else:
                    seen_dfm.add(tok)

    # HIGH-03: Check ALL cuff status aliases together; never overwrite FAIL with PASS
    cuff_status_keys = (
        "single_stratum_status",
        "cuff_humoral_and_safety_status",
        "cuff_humoral_and_hepatocyte_gate_status",
    )
    present_cuff_aliases = [(ck, raw_receipt[ck]) for ck in cuff_status_keys if ck in raw_receipt]
    cuff_aliases_ok = True
    if present_cuff_aliases:
        cuff_raw_vals = [v for _, v in present_cuff_aliases]
        if any(not _is_unpadded_nonempty_str(v) for v in cuff_raw_vals):
            scope_violations.append(f"{gate_id}: INVALID_CUFF_STATUS_ALIAS_VALUE ({dict(present_cuff_aliases)})")
            cuff_aliases_ok = False
        elif len(set(cuff_raw_vals)) > 1:
            scope_violations.append(f"{gate_id}: CONFLICTING_ALIAS_KEYS_CUFF_STATUS ({dict(present_cuff_aliases)})")
            cuff_aliases_ok = False
        if "single_stratum_status" not in raw_receipt:
            # Prefer any non-passing value on conflict so failing status is never masked
            failing_vals = [v for v in cuff_raw_vals if not (isinstance(v, str) and v in PASSING_DECISIONS)]
            normalized_payload["single_stratum_status"] = failing_vals[0] if failing_vals else cuff_raw_vals[0]

    # MEDIUM-11: Strict dict-type checks on source_assay_identity / assay_identity / derived_summary
    for blk_k in ("source_assay_identity", "assay_identity", "derived_summary"):
        if blk_k in raw_receipt and not isinstance(raw_receipt[blk_k], dict):
            scope_violations.append(f"{gate_id}: INVALID_{blk_k.upper()}_TYPE (expected dict, got {type(raw_receipt[blk_k]).__name__})")
    derived_summary = raw_receipt.get("derived_summary") if isinstance(raw_receipt.get("derived_summary"), dict) else None
    if derived_summary is not None:
        for sub_k in ("source_assay_identity", "assay_identity"):
            if sub_k in derived_summary and not isinstance(derived_summary[sub_k], dict):
                scope_violations.append(
                    f"{gate_id}: INVALID_DERIVED_SUMMARY_{sub_k.upper()}_TYPE (expected dict, got {type(derived_summary[sub_k]).__name__})"
                )

    # Surface & strictly validate derived_summary fields from raw GATE-45 evaluation records (S2-MEDIUM-03)
    if gate_id == "GATE-45" and derived_summary is not None:
        scope_violations.extend(
            _validate_gate45_derived_summary(
                normalized_payload,
                derived_summary,
                tag=gate_id,
                surface_missing=True,
            )
        )

    # HIGH-03 + HIGH-08 + MEDIUM-01 + R2-GATES-02: Check ALL decision/status/verdict/pass/exit_code keys strictly
    all_decision_keys = (
        "decision",
        "status",
        "verdict",
        "composite_verdict",
        "single_stratum_status",
        "cuff_humoral_and_safety_status",
        "cuff_humoral_and_hepatocyte_gate_status",
        "cuff_stratum_verdict",
        "debris_recall_verdict",
    )
    decision, decision_passes, dec_violations = _check_decision_fields(
        normalized_payload,
        tag=gate_id,
        keys=all_decision_keys,
    )
    scope_violations.extend(dec_violations)
    decision_passes = decision_passes and cuff_aliases_ok

    # S3-MEDIUM-03 + S3-MEDIUM-05 + IIP-0079 MEDIUM-01: Reject non-list/non-empty hard_stops/holds/failures/hold_reasons
    # & failure-prefixed reasons whenever ANY decision/status/verdict key is passing (never bypassed by decision='FAIL')
    raw_decision_passes = decision_passes
    any_passing_decision = raw_decision_passes or any(
        isinstance(normalized_payload.get(dk), str) and normalized_payload[dk] in PASSING_DECISIONS
        for dk in all_decision_keys
    )
    top_stop_errs = _validate_stop_lists(
        raw_receipt, tag=gate_id, require_empty=any_passing_decision
    )
    top_reason_errs = _validate_reasons_field(
        raw_receipt, tag=gate_id, check_failure_prefixes=any_passing_decision
    )
    if top_stop_errs or top_reason_errs:
        scope_violations.extend(top_stop_errs)
        scope_violations.extend(top_reason_errs)
        decision_passes = False

    if gate_id == "GATE-45" and any_passing_decision:
        scope_violations.extend(_validate_gate45_quantitative_fields(normalized_payload, tag=gate_id))

    # HIGH-04 + HIGH-08: Strict scope validation & normalization
    declared_scope = gate_meta["authority_scope"]
    declared_is_release_gate = declared_scope in CLINICAL_RELEASE_SCOPES
    present_scopes: list[tuple[str, str]] = []
    for sk in ("component_scope", "authority_scope"):
        if sk not in raw_receipt:
            continue
        sv = raw_receipt[sk]
        if not isinstance(sv, str) or not sv.strip():
            scope_violations.append(f"{gate_id}: INVALID_SCOPE_FIELD_TYPE ({sk}={sv!r})")
            continue
        if sv != sv.strip():
            scope_violations.append(f"{gate_id}: WHITESPACE_PADDED_SCOPE_REJECTED ({sk}={sv!r})")
        if sv.strip() != sv.strip().upper():
            scope_violations.append(f"{gate_id}: NON_CANONICAL_SCOPE_CASING_REJECTED ({sk}={sv!r})")
        present_scopes.append((sk, sv))
    if len(present_scopes) == 2 and present_scopes[0][1].strip().upper() != present_scopes[1][1].strip().upper():
        scope_violations.append(f"{gate_id}: CONFLICTING_SCOPE_FIELDS ({dict(present_scopes)})")

    raw_scope = present_scopes[0][1] if present_scopes else declared_scope
    raw_scope_norm = raw_scope.strip().upper()
    all_known_scopes = CLINICAL_RELEASE_SCOPES | NON_RELEASE_SCOPES
    if raw_scope_norm not in all_known_scopes:
        scope_violations.append(f"{gate_id}: UNRECOGNIZED_OR_REJECTED_SCOPE ({raw_scope!r})")

    # HIGH-07 + MEDIUM-02 + MEDIUM-11: Strict identity parity across ALL present identity containers
    identity_containers: list[tuple[str, dict[str, Any]]] = [("top_level", raw_receipt)]
    if isinstance(raw_receipt.get("source_assay_identity"), dict):
        identity_containers.append(("source_assay_identity", raw_receipt["source_assay_identity"]))
    if isinstance(raw_receipt.get("assay_identity"), dict):
        identity_containers.append(("assay_identity", raw_receipt["assay_identity"]))
    if derived_summary is not None:
        identity_containers.append(("derived_summary", derived_summary))
        if isinstance(derived_summary.get("source_assay_identity"), dict):
            identity_containers.append(("derived_summary.source_assay_identity", derived_summary["source_assay_identity"]))
        if isinstance(derived_summary.get("assay_identity"), dict):
            identity_containers.append(("derived_summary.assay_identity", derived_summary["assay_identity"]))
    if fv2_ev is not None:
        identity_containers.append(("foundry_v2_gate36_evidence", fv2_ev))
    # Preserve each declaration independently so a preferred alias cannot
    # hide a conflicting one. Never infer product equivalence from arm letters.
    if "lot_binding" in raw_receipt:
        if isinstance(raw_receipt["lot_binding"], dict):
            identity_containers.append(("lot_binding", raw_receipt["lot_binding"]))
        else:
            scope_violations.append(f"{gate_id}: INVALID_LOT_BINDING")
    if gate_id == "GATE-0V":
        registry = _gate0v_registry()
        open_ids = {spec["product_id"] for code, spec in topology["arm_applicability_matrix"].items()
                    if code not in {"A", "B", "X", "Y", "D", "Z"}}
    aliases = ("canonical_product_variant_id", "supplied_product_variant_id", "product_variant_id")
    normalized = []
    for name, identity in identity_containers:
        fields = dict(identity)
        if "mcb_id" in fields:
            normalized.append((name + ".mcb_id", {"bank_id": fields["mcb_id"]}))
        if gate_id == "GATE-0V":
            for key in (*aliases, "product_id"):
                if key not in identity:
                    continue
                raw = identity[key]
                canonical = registry.get(raw) if isinstance(raw, str) else None
                # Topology-only identifiers are allowed on bare Open shadow
                # receipts. They are never native product variant aliases.
                if key == "product_id" and "lot_binding" not in raw_receipt and isinstance(raw, str) and raw in open_ids:
                    canonical = raw
                if not canonical or (key == "canonical_product_variant_id" and raw != canonical):
                    scope_violations.append(f"{gate_id}: INVALID_PRODUCT_VARIANT_IN_{name}.{key} ({raw!r})")
                    fields.pop(key, None)
                elif key == "product_id":
                    fields[key] = canonical
                else:
                    normalized.append((name + "." + key, {"product_id": canonical}))
        normalized.append((name, fields))
    identity_containers = normalized

    resolved_identities: dict[str, str] = {}
    for id_field in ("lot_id", "product_id", "bank_id", "evidence_tier"):
        seen_vals: list[tuple[str, str]] = []
        for cname, cdict in identity_containers:
            if id_field not in cdict:
                continue
            raw_v = cdict[id_field]
            if not isinstance(raw_v, str) or not raw_v.strip():
                scope_violations.append(f"{gate_id}: INVALID_{id_field.upper()}_TYPE_IN_{cname.upper()} ({raw_v!r})")
                continue
            if raw_v != raw_v.strip():
                scope_violations.append(f"{gate_id}: WHITESPACE_PADDED_{id_field.upper()}_REJECTED_IN_{cname.upper()} ({raw_v!r})")
            seen_vals.append((cname, raw_v.strip()))
        if len({v for _, v in seen_vals}) > 1:
            scope_violations.append(
                f"{gate_id}: CONFLICTING_{id_field.upper()}_ACROSS_IDENTITY_BLOCKS ({dict(seen_vals)})"
            )
        resolved_identities[id_field] = seen_vals[0][1] if seen_vals else ""

    evidence_tier = resolved_identities["evidence_tier"] or "UNSPECIFIED"
    lot_id = resolved_identities["lot_id"]
    product_id = resolved_identities["product_id"]
    bank_id = resolved_identities["bank_id"]

    # Handoff evidence may contradict the receipt but cannot fill in a
    # missing parent identity. Check only fields belonging to this lot.
    linked = ("live_gate32_debris_recall_record", "gate39_cuff_stratum_coverage_record")
    if gate_id == "GATE-0V":
        linked += ("legacy_result_summary", "gate0v_result_summary")
    for label in linked:
        linked_record = normalized_payload.get(label)
        if not isinstance(linked_record, dict):
            continue
        pending = [(label, linked_record)]
        while pending:
            path, block = pending.pop()
            for key in ("bank_id", "mcb_id"):
                if key in block and (not bank_id or block[key] != bank_id):
                    scope_violations.append(f"{gate_id}: CONFLICTING_BANK_ID_IN_{path}.{key}")
            if gate_id == "GATE-0V":
                for key in (*aliases, "resolved_product_variant_id", "product_id"):
                    if key in block and (not isinstance(block[key], str) or registry.get(block[key]) != product_id):
                        scope_violations.append(f"{gate_id}: CONFLICTING_PRODUCT_ID_IN_{path}.{key}")
            for key in ("source_assay_identity", "assay_identity", "derived_summary", "lot_binding"):
                if isinstance(block.get(key), dict):
                    pending.append((path + "." + key, block[key]))

    if gate_id == "GATE-51" and any_passing_decision:
        scope_violations.extend(
            _validate_gate51_fields(normalized_payload, topology=topology, lot_id=lot_id, tag=gate_id)
        )
    elif gate_id in TRACK2_GATE_IDS and any_passing_decision:
        scope_violations.extend(
            _validate_track2_gate_fields(
                gate_id,
                normalized_payload,
                product_id=product_id,
                raw_gate_source=raw_source_gid,
                tag=gate_id,
            )
        )

    # MEDIUM-02 + MEDIUM-11 + S3-MEDIUM-01: Validate EVERY present digest key strictly BEFORE stripping across top-level AND nested identity/summary blocks
    primary_digest = ""
    for dk in DIGEST_TUPLE_KEYS:
        if dk in normalized_payload:
            raw_d = normalized_payload[dk]
            if not _is_hex64(raw_d):
                scope_violations.append(f"{gate_id}: INVALID_OR_ZERO_HEX64_DIGEST_{dk.upper()} ({raw_d!r})")
            elif not primary_digest:
                primary_digest = raw_d
    for dk in EXTRA_HEX64_KEYS:
        if dk in normalized_payload:
            raw_d = normalized_payload[dk]
            if not _is_hex64(raw_d):
                scope_violations.append(f"{gate_id}: INVALID_OR_ZERO_HEX64_DIGEST_{dk.upper()} ({raw_d!r})")
    for cname, cdict in identity_containers:
        if cname == "top_level":
            continue
        ctag = cname.upper().replace(".", "_")
        for dk in DIGEST_TUPLE_KEYS + EXTRA_HEX64_KEYS:
            if dk in cdict and not _is_hex64(cdict[dk]):
                scope_violations.append(f"{gate_id}: INVALID_OR_ZERO_HEX64_DIGEST_{ctag}_{dk.upper()} ({cdict[dk]!r})")

    is_synthetic = evidence_tier.upper() in SYNTHETIC_TIERS or raw_scope_norm == "SYNTHETIC_SELF_TEST"
    is_diagnostic_only = raw_scope_norm in ("DIAGNOSTIC_TRACE_ONLY", "SHADOW_DIAGNOSTIC_ONLY")
    is_legacy_only = raw_scope_norm == "LEGACY_V080_COMPARATOR_ONLY" or bool(gate_meta.get("legacy_only", False))
    is_research_pilot = raw_scope_norm == "RESEARCH_PILOT_AND_GUARDRAIL"
    is_non_release_scope = (
        raw_scope_norm in NON_RELEASE_SCOPES
        or raw_scope_norm not in CLINICAL_RELEASE_SCOPES
    )

    # HIGH-04: Never allow a non-release gate to self-promote to clinical release scope,
    # nor allow a clinical release gate to downgrade to an incompatible non-release scope,
    # nor allow RESEARCH_PILOT_AND_GUARDRAIL on non-GATE-43 clinical bundle receipts.
    if not declared_is_release_gate and raw_scope_norm in CLINICAL_RELEASE_SCOPES:
        scope_violations.append(
            f"{gate_id}: SCOPE_PROMOTION_BLOCKED (non-release gate declared_scope={declared_scope!r} cannot self-promote to {raw_scope!r})"
        )
    if (
        declared_is_release_gate
        and raw_scope_norm in NON_RELEASE_SCOPES
        and raw_scope_norm not in RELEASE_GATE_ALLOWED_COMPANION_SCOPES.get(gate_id, frozenset())
        and not is_synthetic
        and not is_diagnostic_only
        and not is_legacy_only
    ):
        scope_violations.append(
            f"{gate_id}: RELEASE_GATE_DOWNGRADED_TO_NON_RELEASE_SCOPE (declared_scope={declared_scope!r}, observed={raw_scope!r})"
        )
    if is_research_pilot and gate_id != "GATE-43":
        scope_violations.append(
            f"{gate_id}: RESEARCH_PILOT_SCOPE_REJECTED_ON_NON_RESEARCH_GATE (declared_scope={declared_scope!r}, observed={raw_scope!r})"
        )
    # S2-MEDIUM-01: Restrict non-release gates to their exact declared_scope (plus ALLOWED_GATE39_SCOPES for GATE-39)
    if not declared_is_release_gate and raw_scope_norm not in CLINICAL_RELEASE_SCOPES:
        allowed_non_rel = ALLOWED_GATE39_SCOPES if gate_id == "GATE-39" else frozenset({declared_scope})
        if (
            raw_scope_norm not in allowed_non_rel
            and not is_synthetic
            and not is_diagnostic_only
            and not (is_research_pilot and gate_id != "GATE-43")
        ):
            scope_violations.append(
                f"{gate_id}: NON_RELEASE_GATE_SCOPE_MISMATCH (declared_scope={declared_scope!r}, observed={raw_scope!r})"
            )

    # HIGH-04 + HIGH-12 + S2-HIGH-02: Enforce release_authorizing, promotion_authorized, physical_qualification_complete, modeled_qualification_only
    if gate_id == "GATE-31" and any_passing_decision and not _gate31_component_passed(raw_receipt):
        scope_violations.append("GATE-31: DEC134_COMPONENT_QUALIFICATION_NOT_CONFIRMED")
    if gate_id == "GATE-44" and any_passing_decision and raw_receipt.get("p05_lot_id_provenance") != "EXPLICIT":
        scope_violations.append("GATE-44: P05_LOT_BINDING_NOT_EXPLICIT")
    claimed_release = raw_receipt.get("release_authorizing")
    if "release_authorizing" in raw_receipt and not isinstance(claimed_release, bool):
        scope_violations.append(f"{gate_id}: release_authorizing must be strict bool")
    if claimed_release is True and (
        not declared_is_release_gate
        or is_synthetic
        or is_diagnostic_only
        or is_legacy_only
        or is_non_release_scope
    ):
        scope_violations.append(
            f"{gate_id}: SCOPE_PROMOTION_BLOCKED (cannot claim release_authorizing=True under declared_scope={declared_scope!r}, scope={raw_scope!r}, tier={evidence_tier!r})"
        )
    elif claimed_release is False and declared_is_release_gate and raw_scope_norm in CLINICAL_RELEASE_SCOPES:
        scope_violations.append(
            f"{gate_id}: RELEASE_AUTHORIZING_FALSE_REJECTED_ON_CLINICAL_RELEASE_GATE (declared_scope={declared_scope!r}, scope={raw_scope!r})"
        )

    if "promotion_authorized" in raw_receipt:
        promo_auth = raw_receipt["promotion_authorized"]
        if not isinstance(promo_auth, bool):
            scope_violations.append(f"{gate_id}: promotion_authorized must be strict bool")
        elif promo_auth is True and (
            not declared_is_release_gate
            or is_synthetic
            or is_diagnostic_only
            or is_legacy_only
            or is_non_release_scope
        ):
            scope_violations.append(
                f"{gate_id}: PROMOTION_AUTHORIZED_BLOCKED (cannot claim promotion_authorized=True under declared_scope={declared_scope!r}, scope={raw_scope!r}, tier={evidence_tier!r})"
            )
        elif promo_auth is False and declared_is_release_gate and raw_scope_norm in CLINICAL_RELEASE_SCOPES:
            scope_violations.append(
                f"{gate_id}: PROMOTION_AUTHORIZED_FALSE_REJECTED_ON_CLINICAL_RELEASE_GATE (declared_scope={declared_scope!r}, scope={raw_scope!r})"
            )

    if "bank_qualified" in raw_receipt:
        bq = raw_receipt["bank_qualified"]
        if not isinstance(bq, bool):
            scope_violations.append(f"{gate_id}: bank_qualified must be strict bool")
        elif bq is True and (
            is_synthetic
            or is_diagnostic_only
            or is_legacy_only
            or is_research_pilot
            or raw_scope_norm not in (CLINICAL_RELEASE_SCOPES | {"BANK_QUALIFICATION_ONLY"})
        ):
            scope_violations.append(
                f"{gate_id}: BANK_QUALIFIED_TRUE_BLOCKED (cannot claim bank_qualified=True under scope={raw_scope!r}, tier={evidence_tier!r})"
            )
        elif bq is False and (not is_synthetic) and raw_scope_norm in (CLINICAL_RELEASE_SCOPES | {"BANK_QUALIFICATION_ONLY"}):
            scope_violations.append(
                f"{gate_id}: BANK_QUALIFIED_FALSE_REJECTED_ON_CLINICAL_OR_BANK_SCOPE (scope={raw_scope!r})"
            )

    if "physical_qualification_complete" in raw_receipt:
        pqc = raw_receipt["physical_qualification_complete"]
        if not isinstance(pqc, bool):
            scope_violations.append(f"{gate_id}: physical_qualification_complete must be strict bool")
        elif pqc is False and (evidence_tier.upper() in CLINICAL_EVIDENCE_TIERS or raw_scope_norm in CLINICAL_RELEASE_SCOPES):
            scope_violations.append(
                f"{gate_id}: PHYSICAL_QUALIFICATION_INCOMPLETE_BLOCKED (physical_qualification_complete=False rejected on clinical-tier/scope receipt)"
            )

    if "modeled_qualification_only" in raw_receipt:
        mqo = raw_receipt["modeled_qualification_only"]
        if not isinstance(mqo, bool):
            scope_violations.append(f"{gate_id}: modeled_qualification_only must be strict bool")
        elif mqo is True and (evidence_tier.upper() in CLINICAL_EVIDENCE_TIERS or raw_scope_norm in CLINICAL_RELEASE_SCOPES):
            scope_violations.append(
                f"{gate_id}: MODELED_QUALIFICATION_ONLY_BLOCKED (modeled_qualification_only=True rejected on clinical-tier/scope receipt)"
            )

    for prelab_k in PRELAB_NON_AUTHORIZING_BOOL_KEYS:
        if prelab_k in raw_receipt:
            pv = raw_receipt[prelab_k]
            if not isinstance(pv, bool):
                scope_violations.append(f"{gate_id}: {prelab_k} must be strict bool")
            elif pv is False and any_passing_decision:
                scope_violations.append(
                    f"{gate_id}: PRELAB_NON_AUTHORIZING_FLAG_FALSE ({prelab_k}=False rejected on passing receipt)"
                )

    return {
        "gate_id": gate_id,
        "raw_gate_source": raw_source_gid,
        "envelope_family": envelope_family,
        "decision": decision,
        "decision_passes": decision_passes,
        "declared_gate_scope": declared_scope,
        "observed_scope": raw_scope_norm,
        "evidence_tier": evidence_tier,
        "lot_id": lot_id,
        "product_id": product_id,
        "bank_id": bank_id,
        "primary_digest": primary_digest,
        "primary_digest_valid_hex64": _is_hex64(primary_digest),
        "is_synthetic": is_synthetic,
        "is_diagnostic_only": is_diagnostic_only,
        "is_legacy_only": is_legacy_only,
        "is_research_pilot": is_research_pilot,
        "scope_promotion_blocked": True,
        "scope_violations": scope_violations,
        "raw_payload_keys_preserved": sorted(normalized_payload.keys()),
        "gate30_atg_xreact": xreact,
        "normalized_payload": normalized_payload,
        "shadow_authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "release_authorizing": False,
    }


def _validate_nested_identity_containers(
    rec: dict[str, Any],
    *,
    prefix: str,
    lot_id: str,
    product_id: str,
) -> list[str]:
    """Validate optional nested source_assay_identity / assay_identity / derived_summary blocks on handoff records."""
    errs: list[str] = []
    containers: list[tuple[str, dict[str, Any]]] = []
    for blk_k in ("source_assay_identity", "assay_identity", "derived_summary"):
        if blk_k not in rec:
            continue
        blk_v = rec[blk_k]
        if not isinstance(blk_v, dict):
            errs.append(f"{prefix}_INVALID_{blk_k.upper()}_TYPE")
            continue
        containers.append((blk_k, blk_v))
        if blk_k == "derived_summary":
            for sub_k in ("source_assay_identity", "assay_identity"):
                if sub_k in blk_v:
                    if not isinstance(blk_v[sub_k], dict):
                        errs.append(f"{prefix}_INVALID_DERIVED_SUMMARY_{sub_k.upper()}_TYPE")
                    else:
                        containers.append((f"derived_summary.{sub_k}", blk_v[sub_k]))

    for cname, cdict in containers:
        if "lot_id" in cdict:
            v = cdict["lot_id"]
            if not _is_unpadded_nonempty_str(v) or v != lot_id:
                errs.append(f"{prefix}_NESTED_LOT_MISMATCH_IN_{cname.upper().replace('.', '_')}")
        if "product_id" in cdict:
            v = cdict["product_id"]
            if not _is_unpadded_nonempty_str(v) or v != product_id:
                errs.append(f"{prefix}_NESTED_PRODUCT_MISMATCH_IN_{cname.upper().replace('.', '_')}")
        if "evidence_tier" in cdict:
            et = cdict["evidence_tier"]
            if not _is_unpadded_nonempty_str(et) or et not in CLINICAL_EVIDENCE_TIERS:
                errs.append(f"{prefix}_NESTED_NON_CLINICAL_EVIDENCE_TIER_IN_{cname.upper().replace('.', '_')}")
        for dk in DIGEST_TUPLE_KEYS + EXTRA_HEX64_KEYS:
            if dk in cdict and not _is_hex64(cdict[dk]):
                errs.append(f"{prefix}_INVALID_OR_ZERO_HEX64_DIGEST_IN_{cname.upper().replace('.', '_')}_{dk.upper()}")
    return errs


def _validate_nested_gate45_handoff(
    linked_g45: Any,
    *,
    downstream_g: str,
    lot_id: str,
    product_id: str,
    p45_top: dict[str, Any] | None,
    from_fv2_ev: bool = False,
) -> list[str]:
    """HIGH-06: Strictly validate nested GATE-45 debris-recall handoff on GATE-36 and GATE-42."""
    errs: list[str] = []
    if not isinstance(linked_g45, dict):
        return [f"{downstream_g}_HANDOFF_GATE45_RECORD_NOT_OBJECT"]

    raw_prod_gid = linked_g45.get("producer_gate_id")
    if not _is_unpadded_nonempty_str(raw_prod_gid) or raw_prod_gid != "GATE-45":
        errs.append(f"{downstream_g}_HANDOFF_REJECTED_NON_GATE45_PRODUCER")
    if "gate_id" in linked_g45:
        raw_gid = linked_g45["gate_id"]
        if not _is_unpadded_nonempty_str(raw_gid) or raw_gid != "GATE-45":
            errs.append(f"{downstream_g}_HANDOFF_GATE45_SPOOFED_GATE_ID")
    if "gate_source" in linked_g45:
        raw_gsrc = linked_g45["gate_source"]
        if not _is_unpadded_nonempty_str(raw_gsrc) or raw_gsrc not in ("GATE-32", "GATE-45"):
            errs.append(f"{downstream_g}_HANDOFF_GATE45_SPOOFED_GATE_SOURCE")

    raw_lot = linked_g45.get("lot_id")
    if not _is_unpadded_nonempty_str(raw_lot) or raw_lot != lot_id:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_LOT_MISMATCH")

    raw_pid = linked_g45.get("product_id")
    if not _is_unpadded_nonempty_str(raw_pid) or raw_pid != product_id:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_PRODUCT_MISMATCH")

    errs.extend(
        _validate_nested_identity_containers(
            linked_g45,
            prefix=f"{downstream_g}_HANDOFF_GATE45",
            lot_id=lot_id,
            product_id=product_id,
        )
    )

    _, nested_passes, dec_errs = _check_decision_fields(
        linked_g45,
        tag=f"{downstream_g}_HANDOFF_GATE45",
        keys=("decision", "status", "verdict", "debris_recall_verdict"),
    )
    errs.extend(dec_errs)
    if not nested_passes:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_VERDICT_NOT_PASSING")

    lu = linked_g45.get("part_a_on_target_unblocked_u95")
    if (
        isinstance(lu, bool)
        or not isinstance(lu, (int, float))
        or not math.isfinite(float(lu))
        or not (0.0 <= float(lu) <= 0.30)
    ):
        errs.append(f"{downstream_g}_HANDOFF_GATE45_U95_OUT_OF_RANGE_OR_MISSING")
    elif p45_top is not None:
        top_u95 = p45_top.get("part_a_on_target_unblocked_u95")
        if isinstance(top_u95, (int, float)) and not isinstance(top_u95, bool) and math.isfinite(float(top_u95)):
            if abs(float(lu) - float(top_u95)) > 1e-9:
                errs.append(f"{downstream_g}_HANDOFF_GATE45_U95_PARITY_MISMATCH")

    if linked_g45.get("trackb_atg_triggered") is not False:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_TRACKB_ATG_FIREWALL_VIOLATION")
    errs.extend(_validate_gate45_quantitative_fields(linked_g45, tag=f"{downstream_g}_HANDOFF_GATE45"))

    obs_sha = linked_g45.get("source_observation_sha256")
    if not _is_hex64(obs_sha):
        errs.append(f"{downstream_g}_HANDOFF_GATE45_INVALID_SOURCE_OBSERVATION_SHA256")
    elif p45_top is not None and obs_sha != p45_top.get("source_observation_sha256"):
        errs.append(f"{downstream_g}_HANDOFF_GATE45_OBSERVATION_SHA_MISMATCH")

    ros_sha = linked_g45.get("enrollment_roster_sha256")
    if not _is_hex64(ros_sha):
        errs.append(f"{downstream_g}_HANDOFF_GATE45_INVALID_ENROLLMENT_ROSTER_SHA256")
    elif p45_top is not None and ros_sha != p45_top.get("enrollment_roster_sha256"):
        errs.append(f"{downstream_g}_HANDOFF_GATE45_ROSTER_SHA_MISMATCH")

    for dk in DIGEST_TUPLE_KEYS + EXTRA_HEX64_KEYS:
        if dk in linked_g45 and not _is_hex64(linked_g45[dk]):
            errs.append(f"{downstream_g}_HANDOFF_GATE45_INVALID_DIGEST_{dk.upper()}")

    if isinstance(linked_g45.get("derived_summary"), dict):
        errs.extend(
            _validate_gate45_derived_summary(
                linked_g45,
                linked_g45["derived_summary"],
                tag=f"{downstream_g}_HANDOFF_GATE45",
                surface_missing=False,
            )
        )

    if from_fv2_ev or "stage" in linked_g45:
        if not _verify_wave7_receipt_self_hash(linked_g45):
            errs.append(f"{downstream_g}_HANDOFF_GATE45_WAVE7_RECEIPT_SHA256_TAMPERED")

    is_w7_g45 = _is_wave7_content_receipt(
        linked_g45,
        downstream_g=downstream_g,
        expected_stage="GATE-32-DEBRIS-RECALL",
        producer_sha_key="canonical_gate32_producer_sha256",
        from_fv2_ev=from_fv2_ev,
    )
    w7_exact_product = is_w7_g45 and linked_g45.get("evidence_scope") == "exact_product"
    if (is_w7_g45 and not w7_exact_product) or (
        "evidence_scope" in linked_g45 and linked_g45["evidence_scope"] != "exact_product"
    ):
        errs.append(f"{downstream_g}_HANDOFF_GATE45_INVALID_WAVE7_EVIDENCE_SCOPE")

    g45_scopes: list[str] = []
    any_g45_scope_present = False
    for sk in ("authority_scope", "component_scope"):
        if sk in linked_g45:
            any_g45_scope_present = True
            sc = linked_g45[sk]
            if not _is_unpadded_nonempty_str(sc) or sc not in CLINICAL_RELEASE_SCOPES:
                errs.append(f"{downstream_g}_HANDOFF_GATE45_NON_CLINICAL_SCOPE")
            else:
                g45_scopes.append(sc)
    if len(g45_scopes) == 2 and g45_scopes[0] != g45_scopes[1]:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_CONFLICTING_SCOPES")
    if not any_g45_scope_present and not w7_exact_product:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_MISSING_AUTHORITY_SCOPE")

    if "evidence_tier" in linked_g45:
        et = linked_g45["evidence_tier"]
        if not _is_unpadded_nonempty_str(et) or et not in CLINICAL_EVIDENCE_TIERS:
            errs.append(f"{downstream_g}_HANDOFF_GATE45_NON_CLINICAL_EVIDENCE_TIER")
    elif not w7_exact_product:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_MISSING_CLINICAL_EVIDENCE_TIER")

    if "promotion_authorized" in linked_g45 and linked_g45["promotion_authorized"] is not True:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_PROMOTION_NOT_AUTHORIZED")
    if "release_authorizing" in linked_g45:
        if not isinstance(linked_g45["release_authorizing"], bool):
            errs.append(f"{downstream_g}_HANDOFF_GATE45_INVALID_RELEASE_AUTHORIZING_TYPE")
        elif linked_g45["release_authorizing"] is not True:
            errs.append(f"{downstream_g}_HANDOFF_GATE45_RELEASE_AUTHORIZING_FALSE_REJECTED")
    if "bank_qualified" in linked_g45:
        if not isinstance(linked_g45["bank_qualified"], bool):
            errs.append(f"{downstream_g}_HANDOFF_GATE45_INVALID_BANK_QUALIFIED_TYPE")
        elif linked_g45["bank_qualified"] is not True:
            errs.append(f"{downstream_g}_HANDOFF_GATE45_BANK_NOT_QUALIFIED")
    if "physical_qualification_complete" in linked_g45 and linked_g45["physical_qualification_complete"] is not True:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_PHYSICAL_QUALIFICATION_INCOMPLETE")
    if "modeled_qualification_only" in linked_g45 and linked_g45["modeled_qualification_only"] is not False:
        errs.append(f"{downstream_g}_HANDOFF_GATE45_MODELED_QUALIFICATION_ONLY")
    errs.extend(_validate_stop_lists(linked_g45, tag=f"{downstream_g}_HANDOFF_GATE45", require_empty=True))
    errs.extend(_validate_reasons_field(linked_g45, tag=f"{downstream_g}_HANDOFF_GATE45", check_failure_prefixes=True))

    return errs


def _validate_nested_gate39_handoff(
    cuff_rec: Any,
    *,
    downstream_g: str,
    lot_id: str,
    product_id: str,
    p39_top: dict[str, Any] | None = None,
    from_fv2_ev: bool = False,
) -> list[str]:
    """HIGH-06: Strictly validate nested GATE-39 cuff stratum handoff on GATE-36 and GATE-42."""
    errs: list[str] = []
    if not isinstance(cuff_rec, dict):
        return [f"{downstream_g}_HANDOFF_GATE39_RECORD_NOT_OBJECT"]

    for gid_k in ("gate_id", "producer_gate_id", "gate_source"):
        if gid_k in cuff_rec:
            gv = cuff_rec[gid_k]
            if not _is_unpadded_nonempty_str(gv) or gv not in ("GATE-39", "GATE-39-CUFF-STRATUM"):
                errs.append(f"{downstream_g}_HANDOFF_GATE39_SPOOFED_{gid_k.upper()}")

    raw_lot = cuff_rec.get("lot_id")
    if not _is_unpadded_nonempty_str(raw_lot) or raw_lot != lot_id:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_LOT_MISMATCH")

    raw_pid = cuff_rec.get("product_id")
    if not _is_unpadded_nonempty_str(raw_pid) or raw_pid != product_id:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_PRODUCT_MISMATCH")

    errs.extend(
        _validate_nested_identity_containers(
            cuff_rec,
            prefix=f"{downstream_g}_HANDOFF_GATE39",
            lot_id=lot_id,
            product_id=product_id,
        )
    )

    cuff_aliases = (
        "single_stratum_status",
        "cuff_humoral_and_safety_status",
        "cuff_humoral_and_hepatocyte_gate_status",
    )
    present_ca = [cuff_rec[k] for k in cuff_aliases if k in cuff_rec]
    if len(present_ca) > 1 and len(set(v for v in present_ca if isinstance(v, str))) > 1:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_CONFLICTING_CUFF_STATUS_ALIASES")

    _, nested_passes, dec_errs = _check_decision_fields(
        cuff_rec,
        tag=f"{downstream_g}_HANDOFF_GATE39",
        keys=(
            "decision",
            "status",
            "verdict",
            "cuff_stratum_verdict",
            "single_stratum_status",
            "cuff_humoral_and_safety_status",
            "cuff_humoral_and_hepatocyte_gate_status",
        ),
    )
    errs.extend(dec_errs)
    if not nested_passes:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_VERDICT_NOT_PASSING")

    if cuff_rec.get("cuff_present") is not True:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_CUFF_PRESENT_NOT_TRUE")
    if "streptavidin_free_cuff_verified" in cuff_rec and cuff_rec["streptavidin_free_cuff_verified"] is not True:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_STREPTAVIDIN_FREE_NOT_VERIFIED")
    if "trackb_atg_triggered" in cuff_rec and cuff_rec["trackb_atg_triggered"] is not False:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_TRACKB_ATG_FIREWALL_VIOLATION")
    errs.extend(_validate_gate39_quantitative_fields(cuff_rec, tag=f"{downstream_g}_HANDOFF_GATE39"))

    nested_valid_digests: dict[str, str] = {}
    for dk in DIGEST_TUPLE_KEYS:
        if dk in cuff_rec:
            if not _is_hex64(cuff_rec[dk]):
                errs.append(f"{downstream_g}_HANDOFF_GATE39_INVALID_DIGEST_{dk.upper()}")
            else:
                nested_valid_digests[dk] = cuff_rec[dk]
    for dk in EXTRA_HEX64_KEYS:
        if dk in cuff_rec and not _is_hex64(cuff_rec[dk]):
            errs.append(f"{downstream_g}_HANDOFF_GATE39_INVALID_DIGEST_{dk.upper()}")
    if not nested_valid_digests:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_MISSING_VALID_HEX64_DIGEST")
    elif p39_top is not None:
        top_digests = {dk: p39_top[dk] for dk in DIGEST_TUPLE_KEYS if _is_hex64(p39_top.get(dk))}
        if top_digests:
            shared_mismatch = any(
                nested_valid_digests[dk] != top_digests[dk]
                for dk in nested_valid_digests
                if dk in top_digests
            )
            if shared_mismatch or not (set(nested_valid_digests.values()) & set(top_digests.values())):
                errs.append(f"{downstream_g}_HANDOFF_GATE39_DIGEST_MISMATCH_WITH_TOP_LEVEL")

    if from_fv2_ev or "stage" in cuff_rec:
        if not _verify_wave7_receipt_self_hash(cuff_rec):
            errs.append(f"{downstream_g}_HANDOFF_GATE39_WAVE7_RECEIPT_SHA256_TAMPERED")

    is_w7_g39 = _is_wave7_content_receipt(
        cuff_rec,
        downstream_g=downstream_g,
        expected_stage="GATE-39-CUFF-STRATUM",
        producer_sha_key="canonical_gate39_producer_sha256",
        from_fv2_ev=from_fv2_ev,
    )
    w7_g39_exact_product = is_w7_g39 and cuff_rec.get("evidence_scope") == "exact_product"
    if (is_w7_g39 and not w7_g39_exact_product) or (
        "evidence_scope" in cuff_rec and cuff_rec["evidence_scope"] != "exact_product"
    ):
        errs.append(f"{downstream_g}_HANDOFF_GATE39_INVALID_WAVE7_EVIDENCE_SCOPE")

    if "evidence_tier" in cuff_rec:
        et = cuff_rec["evidence_tier"]
        if not _is_unpadded_nonempty_str(et) or et not in CLINICAL_EVIDENCE_TIERS:
            errs.append(f"{downstream_g}_HANDOFF_GATE39_NON_CLINICAL_EVIDENCE_TIER")
    elif not w7_g39_exact_product:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_MISSING_CLINICAL_EVIDENCE_TIER")

    g39_scopes: list[str] = []
    any_g39_scope_present = False
    for sk in ("authority_scope", "component_scope"):
        if sk in cuff_rec:
            any_g39_scope_present = True
            sv = cuff_rec[sk]
            if not _is_unpadded_nonempty_str(sv) or sv != sv.upper() or sv not in ALLOWED_GATE39_SCOPES:
                errs.append(f"{downstream_g}_HANDOFF_GATE39_SCOPE_PROMOTION_OR_INVALID_SCOPE")
            else:
                g39_scopes.append(sv)
    if len(g39_scopes) == 2 and g39_scopes[0] != g39_scopes[1]:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_CONFLICTING_SCOPES")
    if not any_g39_scope_present and not w7_g39_exact_product:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_MISSING_AUTHORITY_SCOPE")
    if "release_authorizing" in cuff_rec and cuff_rec["release_authorizing"] is not False:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_RELEASE_AUTHORIZING_BLOCKED")
    if "bank_qualified" in cuff_rec:
        if not isinstance(cuff_rec["bank_qualified"], bool):
            errs.append(f"{downstream_g}_HANDOFF_GATE39_INVALID_BANK_QUALIFIED_TYPE")
        elif cuff_rec["bank_qualified"] is not False:
            errs.append(f"{downstream_g}_HANDOFF_GATE39_BANK_QUALIFIED_BLOCKED")
    if "promotion_authorized" in cuff_rec and cuff_rec["promotion_authorized"] is not False:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_PROMOTION_AUTHORIZED_BLOCKED")
    if "physical_qualification_complete" in cuff_rec and cuff_rec["physical_qualification_complete"] is not True:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_PHYSICAL_QUALIFICATION_INCOMPLETE")
    if "modeled_qualification_only" in cuff_rec and cuff_rec["modeled_qualification_only"] is not False:
        errs.append(f"{downstream_g}_HANDOFF_GATE39_MODELED_QUALIFICATION_ONLY")
    errs.extend(_validate_stop_lists(cuff_rec, tag=f"{downstream_g}_HANDOFF_GATE39", require_empty=True))
    errs.extend(_validate_reasons_field(cuff_rec, tag=f"{downstream_g}_HANDOFF_GATE39", check_failure_prefixes=True))

    return errs


def _lookup_canonical_arm_code(raw_clean: str, topology: dict[str, Any]) -> str | None:
    """Resolve exact-case canonical arm code across Reference Track (A..Z) and Open Track (Open-S..Arm-Z-Open-EP + exact aliases)."""
    arm_matrix = topology["arm_applicability_matrix"]
    if raw_clean in arm_matrix:
        return raw_clean
    for canon_key, spec in arm_matrix.items():
        t2_id = spec.get("track2_v2_arm_id")
        if isinstance(t2_id, str) and raw_clean == t2_id:
            return canon_key
        for alias in spec.get("legacy_aliases", []):
            if isinstance(alias, str) and raw_clean == alias:
                return canon_key
    return None


def _lookup_arm_code_case_insensitive(raw_clean: str, topology: dict[str, Any]) -> str | None:
    """Case-insensitive arm lookup used solely to diagnose NON_CANONICAL_ARM_CODE_CASING_REJECTED."""
    upper_in = raw_clean.upper()
    for canon_key, spec in topology["arm_applicability_matrix"].items():
        if canon_key.upper() == upper_in:
            return canon_key
        t2_id = spec.get("track2_v2_arm_id")
        if isinstance(t2_id, str) and t2_id.upper() == upper_in:
            return canon_key
        for alias in spec.get("legacy_aliases", []):
            if isinstance(alias, str) and alias.upper() == upper_in:
                return canon_key
    return None


def _resolve_canonical_route_id(raw_clean: str, arm_spec: dict[str, Any]) -> tuple[str, bool]:
    """Return (resolved_route, is_non_canonical_casing). Rejects silent case-folding of mixed-case routes."""
    if raw_clean in arm_spec["allowed_routes"]:
        return raw_clean, False
    upper_in = raw_clean.upper()
    for allowed_r in arm_spec["allowed_routes"]:
        if allowed_r.upper() == upper_in:
            return allowed_r, True
    return raw_clean, False


def compute_required_gates(
    topology: dict[str, Any],
    *,
    arm_code: str,
    route_id: str,
    optional_modules: list[str] | tuple[str, ...] = (),
    product_id: str | None = None,
    historical_replay: bool = False,
) -> dict[str, Any]:
    """Resolve current modules by default. Archival requests are diagnostic only."""
    if not isinstance(arm_code, str) or not arm_code.strip():
        raise ValueError(f"Unknown canonical arm_code: {arm_code!r}")
    if arm_code != arm_code.strip():
        raise ValueError(f"Whitespace-padded arm_code rejected: {arm_code!r}")
    arm_clean = _lookup_canonical_arm_code(arm_code, topology)
    arm_matrix = topology["arm_applicability_matrix"]
    if arm_clean is None or arm_clean not in arm_matrix:
        ci_match = _lookup_arm_code_case_insensitive(arm_code, topology)
        if ci_match is not None:
            raise ValueError(f"Non-canonical arm_code casing rejected: {arm_code!r} (expected canonical {ci_match!r})")
        raise ValueError(f"Unknown canonical arm_code: {arm_code!r}")
    arm_spec = arm_matrix[arm_clean]

    violations: list[str] = []
    if not isinstance(route_id, str) or not route_id.strip():
        route_clean = ""
        violations.append(f"INVALID_ROUTE_ID: {route_id!r}")
    else:
        if route_id != route_id.strip():
            violations.append(f"WHITESPACE_PADDED_ROUTE_ID_REJECTED: {route_id!r}")
        route_clean, non_canon_rt = _resolve_canonical_route_id(route_id.strip(), arm_spec)
        if non_canon_rt:
            violations.append(
                f"NON_CANONICAL_ROUTE_ID_CASING_REJECTED: {route_id!r} (expected {route_clean!r})"
            )
        elif route_clean not in arm_spec["allowed_routes"]:
            violations.append(
                f"ROUTE_NOT_ALLOWED_FOR_ARM: arm={arm_clean} route={route_clean} allowed={arm_spec['allowed_routes']}"
            )

    if not isinstance(optional_modules, (list, tuple)):
        raise ValueError("optional_modules must be a list or tuple of strings")
    seen_mods: set[str] = set()
    clean_mods: list[str] = []
    forbidden_mods = set(arm_spec.get("forbidden_modules", []))
    opt_map = arm_spec.get("optional_module_gates", {})
    overlay = topology["historical_replay_overlay"]
    retired = overlay["module_gates"] if arm_clean in overlay["allowed_arms"] else {}
    module_scopes: dict[str, dict[str, str]] = {}
    forbidden_gates = set(arm_spec.get("forbidden_gates", []))

    for m in optional_modules:
        if not isinstance(m, str) or not m.strip():
            violations.append(f"INVALID_OPTIONAL_MODULE_TOKEN: {m!r}")
            continue
        if m != m.strip():
            violations.append(f"WHITESPACE_PADDED_OPTIONAL_MODULE_REJECTED: {m!r}")
            continue
        mc = m.upper()
        if mc in seen_mods:
            violations.append(f"DUPLICATE_OPTIONAL_MODULE: {mc}")
            continue
        seen_mods.add(mc)
        if mc in forbidden_mods:
            violations.append(f"FORBIDDEN_MODULE_ON_ARM_{arm_clean}: {mc}")
            continue
        if mc not in opt_map and mc not in retired:
            violations.append(f"UNKNOWN_OR_UNELIGIBLE_OPTIONAL_MODULE_FOR_ARM_{arm_clean}: {mc}")
            continue
        is_retired = mc in retired
        if is_retired and historical_replay is not True:
            violations.append(f"RETIRED_MODULE_HISTORICAL_REPLAY_ONLY: {mc} ({overlay['retired_by']})")
        if mc in topology["wave7_module_scopes"]:
            scope = topology["wave7_module_scopes"][mc]
            routes = topology["wave7_route_tracks"][scope["route_family"]].get(arm_clean, {})
            if route_clean not in routes:
                violations.append(f"MODULE_ROUTE_NOT_ALLOWED: {mc} arm={arm_clean} route={route_clean}")
                continue
            scope_entry: dict[str, Any] = {"policy": scope["policy"], "route_track": routes[route_clean]}
            if mc == "DEUCRAVACITINIB_TYK2":
                # R2-GATES-04: Reconcile DEC-154 current contingency-eligible pairs ((Y, R3P), (B, R2))
                # matching ELIGIBLE_TRACK1_COATED_PAIRS in verify_iip0072 vs historical/sensitivity coating routes
                is_dec154_contingency = (arm_clean, route_clean) in (("Y", "R3P"), ("B", "R2"))
                scope_entry["dec154_current_contingency_eligible"] = is_dec154_contingency
                scope_entry["dec154_eligibility_tier"] = (
                    "DEC154_ACTIVE_CONTINGENCY_PAIR"
                    if is_dec154_contingency
                    else "HISTORICAL_OR_SENSITIVITY_COATING_ROUTE_ONLY"
                )
            module_scopes[mc] = scope_entry
        if is_retired:
            if historical_replay is not True:
                continue
            if mc == "PIRFENIDONE_H4":
                forbidden_gates.discard("GATE-40")
        clean_mods.append(mc)

    req: set[str] = set(arm_spec["required_base_gates"])
    resolved_product_id = arm_spec["product_id"]
    if product_id is not None:
        if not isinstance(product_id, str) or not product_id.strip():
            raise ValueError(f"Invalid product_id: {product_id!r}")
        if product_id != product_id.strip():
            raise ValueError(f"Whitespace-padded product_id rejected: {product_id!r}")
        allowed_pids = {arm_spec["product_id"]}
        if arm_spec.get("v090_hygiene_candidate_id"):
            allowed_pids.add(arm_spec["v090_hygiene_candidate_id"])
        if product_id not in allowed_pids:
            raise ValueError(
                f"Unknown product_id {product_id!r} for arm {arm_clean} (allowed={sorted(allowed_pids)})"
            )
        resolved_product_id = product_id
        if product_id == arm_spec.get("v090_hygiene_candidate_id"):
            req.update(arm_spec.get("v090_candidate_extra_gates", []))
    req.update(arm_spec.get("route_conditional_gates", {}).get(route_clean, []))
    for mc in clean_mods:
        req.update(retired[mc] if mc in retired else opt_map[mc])

    return {
        "arm_code": arm_clean,
        "product_id": resolved_product_id,
        "route_id": route_clean,
        "optional_modules": sorted(clean_mods),
        "required_gates": sorted(req),
        "forbidden_gates": sorted(forbidden_gates),
        "historical_replay": historical_replay is True,
        "wave7_module_scopes": module_scopes,
        "design_a_firewall_active": bool(arm_spec.get("design_a_zero_drug_zero_additional_biologic_firewall", False)),
        "violations": violations,
    }


@lru_cache(maxsize=1)
def _trace_verifier() -> Any:
    path = ROOT / "scripts" / "verify_iip0067_po2_excursion_cadence_gate.py"
    spec = importlib.util.spec_from_file_location("master_gate44_replay", path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Missing Gate 44 replay verifier")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _gate44_trace_matches(diag: Any, lot: Any, arm: Any) -> bool:
    """Require a versioned exact replay. Old rounded digests remain diagnostic only."""
    if not isinstance(diag, dict):
        return False
    payload, metrics = diag.get("trace_replay"), diag.get("trace_metrics")
    if not isinstance(payload, dict) or not isinstance(metrics, dict):
        return False
    if (payload.get("lot_id") != lot or payload.get("p05_lot_id") != lot
            or payload.get("design_family") != arm or metrics.get("trace_digest_version") != "GATE44_TRACE_V2"):
        return False
    try:
        result = _trace_verifier().evaluate_gate44_po2_excursion_cadence(payload, run_gate31_co_check=False)
        return (result["verdict"] == "PASS_GATE_44_DIAGNOSTIC_TRACE_ONLY"
                and _canonical_json(result["diagnostics"]["trace_metrics"]) == _canonical_json(metrics))
    except (ValueError, TypeError, KeyError, OverflowError):
        return False


def evaluate_release_bundle(
    bundle: dict[str, Any], topology: dict[str, Any], *, historical_replay: bool = False,
) -> dict[str, Any]:
    """
    Shadow-mode cross-gate release bundle evaluator.
    Explicit historical replay can never pass, even with complete receipts.
    Always emits release_authorizing=False and authority_scope='SHADOW_DIAGNOSTIC_ONLY'.
    """
    if not isinstance(bundle, dict):
        raise ValueError("Release bundle must be a JSON object")
    _validate_strict_finite_json(bundle, "release_bundle")

    raw_lot = bundle.get("lot_id")
    raw_arm = bundle.get("arm_code")
    raw_pid = bundle.get("product_id")
    raw_route = bundle.get("route_id")

    lot_id = _clean_str(raw_lot)
    raw_arm_clean = _clean_str(raw_arm)
    exact_arm = _lookup_canonical_arm_code(raw_arm_clean, topology) if raw_arm_clean else None
    ci_arm = (
        _lookup_arm_code_case_insensitive(raw_arm_clean, topology)
        if (raw_arm_clean and exact_arm is None)
        else None
    )
    arm_code = exact_arm if exact_arm is not None else (ci_arm if ci_arm is not None else raw_arm_clean)
    product_id = _clean_str(raw_pid)
    raw_route_clean = _clean_str(raw_route)
    non_canon_route = False
    if arm_code in topology["arm_applicability_matrix"] and raw_route_clean:
        route_id, non_canon_route = _resolve_canonical_route_id(
            raw_route_clean, topology["arm_applicability_matrix"][arm_code]
        )
    else:
        route_id = raw_route_clean
    optional_modules = bundle.get("optional_modules", [])
    receipts = bundle.get("gate_receipts")

    hard_violations: list[str] = []
    hold_reasons: list[str] = []
    bank_policy = _shadow_bank_policy(topology, hard_violations)
    banks = [bundle[k] for k in ("bank_id", "mcb_id") if k in bundle]
    bank_id = _clean_str(banks[0]) if banks else ""
    if not bank_id:
        hard_violations.append("MISSING_BUNDLE_BANK_ID")
    if any(not isinstance(b, str) or not b or b.strip() != b for b in banks):
        hard_violations.append("INVALID_BUNDLE_BANK_ID")
    if any(b != bank_id for b in banks):
        hard_violations.append("CONFLICTING_BUNDLE_BANK_ID_ALIASES")
    if historical_replay is True:
        hold_reasons.append("DEC154_HISTORICAL_REPLAY_ONLY")

    if exact_arm is None and ci_arm is not None:
        hard_violations.append(
            f"NON_CANONICAL_ARM_CODE_CASING_REJECTED: {raw_arm!r} (expected canonical {ci_arm!r})"
        )
    if non_canon_route:
        hard_violations.append(
            f"NON_CANONICAL_ROUTE_ID_CASING_REJECTED: {raw_route!r} (expected {route_id!r})"
        )

    if not lot_id:
        hard_violations.append("MISSING_BUNDLE_LOT_ID")
    elif isinstance(raw_lot, str) and raw_lot != raw_lot.strip():
        hard_violations.append(f"WHITESPACE_PADDED_LOT_ID_REJECTED: {raw_lot!r}")
    if isinstance(raw_arm, str) and raw_arm != raw_arm.strip():
        hard_violations.append(f"WHITESPACE_PADDED_ARM_CODE_REJECTED: {raw_arm!r}")
    if isinstance(raw_route, str) and raw_route != raw_route.strip():
        hard_violations.append(f"WHITESPACE_PADDED_ROUTE_ID_REJECTED: {raw_route!r}")
    if isinstance(raw_pid, str) and raw_pid != raw_pid.strip():
        hard_violations.append(f"WHITESPACE_PADDED_PRODUCT_ID_REJECTED: {raw_pid!r}")

    if "optional_modules" in bundle and not isinstance(bundle["optional_modules"], (list, tuple)):
        hard_violations.append(
            f"INVALID_OPTIONAL_MODULES_TYPE: expected list of strings, got {type(bundle['optional_modules']).__name__}"
        )
        optional_modules_safe: list[Any] = []
    else:
        optional_modules_safe = list(optional_modules) if isinstance(optional_modules, (list, tuple)) else []
    if not isinstance(receipts, list) or len(receipts) == 0:
        hard_violations.append("MISSING_OR_EMPTY_GATE_RECEIPTS")
        receipts = []

    arm_matrix = topology["arm_applicability_matrix"]
    if arm_code not in arm_matrix:
        hard_violations.append(f"UNKNOWN_ARM_CODE: {arm_code!r}")
        req_info = {
            "arm_code": arm_code,
            "product_id": product_id,
            "route_id": route_id,
            "optional_modules": [],
            "required_gates": [],
            "forbidden_gates": [],
            "design_a_firewall_active": False,
            "violations": [],
        }
    else:
        arm_spec = arm_matrix[arm_code]
        allowed_pids = {arm_spec["product_id"]}
        if arm_spec.get("v090_hygiene_candidate_id"):
            allowed_pids.add(arm_spec["v090_hygiene_candidate_id"])
        if product_id not in allowed_pids:
            hard_violations.append(
                f"PRODUCT_ARM_MISMATCH: arm={arm_code} product_id={product_id!r} allowed={sorted(allowed_pids)}"
            )
        req_info = compute_required_gates(
            topology,
            arm_code=arm_code,
            route_id=route_id,
            optional_modules=optional_modules_safe,
            product_id=product_id if product_id in allowed_pids else None,
            historical_replay=historical_replay,
        )
        hard_violations.extend(req_info["violations"])
        if "DEUCRAVACITINIB_TYK2" in req_info["optional_modules"]:
            hold_reasons.append("GATE-41_TRACK1_COLD_STORAGE_CONTINGENCY_ONLY")
            g41_scope = req_info["wave7_module_scopes"].get("DEUCRAVACITINIB_TYK2", {})
            if g41_scope.get("dec154_current_contingency_eligible") is False:
                hold_reasons.append("GATE-41_NON_CONTINGENCY_HISTORICAL_OR_SENSITIVITY_ROUTE")

    adapted_by_gate: dict[str, dict[str, Any]] = {}
    gate36_by_slot: dict[str, dict[str, Any]] = {}
    gate47_by_slot: dict[str, dict[str, Any]] = {}
    for idx, raw_rec in enumerate(receipts):
        try:
            adapted = adapt_gate_envelope(raw_rec, topology)
        except ValueError as exc:
            hard_violations.append(f"RECEIPT[{idx}]_INVALID: {exc}")
            continue
        gid = adapted["gate_id"]
        raw_src = adapted["raw_gate_source"]
        if gid == "GATE-36":
            is_specific_subgate = raw_src in GATE36_SUBGATE_TO_MODULE
            slot_key = raw_src if is_specific_subgate else "GATE-36"
            if slot_key in gate36_by_slot:
                hard_violations.append(f"DUPLICATE_GATE_RECEIPT_REJECTED: {slot_key}")
                continue
            if (is_specific_subgate and "GATE-36" in gate36_by_slot) or (
                not is_specific_subgate and len(gate36_by_slot) > 0
            ):
                hard_violations.append("DUPLICATE_GATE_RECEIPT_REJECTED: GATE-36")
                continue
            gate36_by_slot[slot_key] = adapted
            # Keep deterministic representative in adapted_by_gate["GATE-36"] (lexicographically smallest slot_key)
            if "GATE-36" not in adapted_by_gate or slot_key < adapted_by_gate["GATE-36"].get("_slot_key", ""):
                adapted_rep = dict(adapted)
                adapted_rep["_slot_key"] = slot_key
                adapted_by_gate["GATE-36"] = adapted_rep
            if is_specific_subgate:
                req_mod = GATE36_SUBGATE_TO_MODULE[raw_src]
                if req_mod not in req_info["optional_modules"]:
                    hard_violations.append(
                        f"UNDECLARED_GATE36_SUBGATE_REJECTED: {raw_src} requires {req_mod} in optional_modules"
                    )
            elif raw_src == "GATE-36-FOUNDRY-V2":
                excluded_mods = [m for m in ("SHIELD", "INVVAX") if m in req_info["optional_modules"]]
                if excluded_mods:
                    hard_violations.append(
                        f"GATE36_FOUNDRY_V2_CANNOT_SATISFY_EXCLUDED_MODULES: {raw_src} is Wave-7 drug-free subset only and cannot satisfy {excluded_mods}"
                    )
                fv2_dp36 = adapted["normalized_payload"]
                declared_df_mods = [m for m in ("CUFF_V2", "INS_L82I") if m in req_info["optional_modules"]]
                if "active_drug_free_modules" in fv2_dp36 or len(declared_df_mods) >= 2:
                    raw_dfm36 = fv2_dp36.get("active_drug_free_modules")
                    if not isinstance(raw_dfm36, list) or len(raw_dfm36) == 0:
                        hard_violations.append(
                            "GATE36_FOUNDRY_V2_MISSING_ACTIVE_DRUG_FREE_MODULES"
                        )
                    else:
                        dfm36_set = {m.strip().upper() for m in raw_dfm36 if isinstance(m, str)}
                        if "CUFF_V2" in req_info["optional_modules"] and "GATE-36-CUFF" not in dfm36_set:
                            hard_violations.append("GATE36_FOUNDRY_V2_MISSING_DECLARED_CUFF_MODULE")
                        if "INS_L82I" in req_info["optional_modules"] and "GATE-36-INS" not in dfm36_set:
                            hard_violations.append("GATE36_FOUNDRY_V2_MISSING_DECLARED_INS_L82I_MODULE")
                        if "GATE-36-CUFF" in dfm36_set and "CUFF_V2" not in req_info["optional_modules"]:
                            hard_violations.append("UNDECLARED_CUFF_V2_IN_GATE36_FOUNDRY_V2")
                        if "GATE-36-INS" in dfm36_set and "INS_L82I" not in req_info["optional_modules"]:
                            hard_violations.append("UNDECLARED_INS_L82I_IN_GATE36_FOUNDRY_V2")
        elif gid == "GATE-47":
            is_specific_g47_subgate = raw_src in GATE47_SLOTS
            slot_key = raw_src if is_specific_g47_subgate else "GATE-47"
            if slot_key in gate47_by_slot:
                hard_violations.append(f"DUPLICATE_GATE_RECEIPT_REJECTED: {slot_key}")
                continue
            if (is_specific_g47_subgate and "GATE-47" in gate47_by_slot) or (
                not is_specific_g47_subgate and len(gate47_by_slot) > 0
            ):
                hard_violations.append("DUPLICATE_GATE_RECEIPT_REJECTED: GATE-47")
                continue
            gate47_by_slot[slot_key] = adapted
            if "GATE-47" not in adapted_by_gate or slot_key < adapted_by_gate["GATE-47"].get("_slot_key", ""):
                adapted_rep47 = dict(adapted)
                adapted_rep47["_slot_key"] = slot_key
                adapted_by_gate["GATE-47"] = adapted_rep47
        else:
            slot_key = gid
            if gid in adapted_by_gate:
                hard_violations.append(f"DUPLICATE_GATE_RECEIPT_REJECTED: {gid}")
                continue
            adapted_by_gate[gid] = adapted

        hard_violations.extend(adapted["scope_violations"])

        if gid not in bank_policy:
            hard_violations.append(f"MISSING_SHADOW_BANK_POLICY_ON_{slot_key}")
        if not adapted["bank_id"] and bank_policy.get(gid) != "OPTIONAL_MUST_AGREE":
            hard_violations.append(f"MISSING_BANK_ID_ON_{slot_key}")
        elif adapted["bank_id"] and adapted["bank_id"] != bank_id:
            hard_violations.append(
                f"CROSS_BANK_MISMATCH_ON_{slot_key}: bundle_bank={bank_id!r} vs receipt_bank={adapted['bank_id']!r}"
            )

        # Lot and product identity binding across every receipt
        if lot_id and adapted["lot_id"] and adapted["lot_id"] != lot_id:
            hard_violations.append(
                f"CROSS_LOT_MISMATCH_ON_{slot_key}: bundle_lot={lot_id!r} vs receipt_lot={adapted['lot_id']!r}"
            )
        elif not adapted["lot_id"]:
            hard_violations.append(f"MISSING_LOT_ID_ON_{slot_key}")

        if not adapted["product_id"]:
            hard_violations.append(f"MISSING_PRODUCT_ID_ON_{slot_key}")
        elif product_id and adapted["product_id"] != product_id:
            hard_violations.append(
                f"CROSS_PRODUCT_MISMATCH_ON_{slot_key}: bundle_product={product_id!r} vs receipt_product={adapted['product_id']!r}"
            )

        if not adapted["primary_digest_valid_hex64"]:
            hard_violations.append(f"MISSING_OR_INVALID_HEX64_DIGEST_ON_{slot_key}")

        # Forbidden gates (Design-A firewall & Wave-6+ GATE-33 prohibition)
        if gid in req_info["forbidden_gates"]:
            hard_violations.append(f"FORBIDDEN_GATE_FOR_ARM_{arm_code}: {gid}")
        if gid == "GATE-33":
            hard_violations.append("GATE33_LEGACY_V080_COMPARATOR_ONLY_FORBIDDEN_FOR_RELEASE")

        # HIGH-10 + S2-MEDIUM-01 + S3-MEDIUM-02: Reject any undeclared optional-module, route-conditional, or arm-inapplicable gate
        if gid in OPTIONAL_MODULE_GATED_IDS and gid not in req_info["required_gates"]:
            hard_violations.append(
                f"UNDECLARED_OPTIONAL_MODULE_GATE_REJECTED: {gid} requires declaring its optional module in optional_modules"
            )
        elif gid == "GATE-35" and gid not in req_info["required_gates"]:
            hard_violations.append(
                f"UNDECLARED_ROUTE_OR_MODULE_GATE_REJECTED: GATE-35 requires R4 route or EXVIVO_REST optional module (arm={arm_code}, route={route_id})"
            )
        elif gid in ("GATE-31", "GATE-44") and gid not in req_info["required_gates"]:
            hard_violations.append(
                f"UNDECLARED_NON_CAO2_ROUTE_GATE_REJECTED: {gid} is not applicable on non-CaO2 route (arm={arm_code}, route={route_id})"
            )
        elif arm_code in arm_matrix and gid == "GATE-34" and gid not in req_info["required_gates"]:
            hard_violations.append(
                f"UNDECLARED_GATE34_REJECTED: GATE-34 is not applicable for arm={arm_code}, product_id={product_id!r}"
            )
        elif arm_code in arm_matrix and gid not in req_info["required_gates"]:
            hard_violations.append(
                f"UNDECLARED_GATE_FOR_ARM_OR_ROUTE_REJECTED: {gid} is not required or applicable for arm={arm_code}, route={route_id}, product_id={product_id!r}"
            )

        # HIGH-11: Universal Track-B ATG firewall on EVERY gate (mandatory False on GATE-30/32/45; never True anywhere)
        if gid in MANDATORY_TRACKB_GATES:
            tb = adapted["normalized_payload"].get("trackb_atg_triggered")
            if tb is not False:
                hard_violations.append(f"TRACKB_ATG_FIREWALL_VIOLATION_ON_{gid}: trackb_atg_triggered={tb!r}")
        for tb_hit in _find_trackb_atg_violations(adapted["normalized_payload"], slot_key):
            hard_violations.append(f"TRACKB_ATG_FIREWALL_VIOLATION_ON_{gid}: {tb_hit}")

        # Defense in depth: Open-C (X-Open-v2) ALWAYS requires executed Kyoto/CiRA licence on GATE-46,
        # and arm-specific GATE-46 sub-gates cannot cross arm boundaries.
        if gid == "GATE-46":
            if arm_code == "Open-C" and adapted["normalized_payload"].get("kyoto_cira_licence_executed") is not True:
                hard_violations.append("GATE-46_KYOTO_CIRA_LICENCE_NOT_EXECUTED_FOR_OPEN_C")
            if raw_src == "GATE-46-DOPEN" and arm_code != "Open-S":
                hard_violations.append(f"GATE-46_DOPEN_SUBGATE_FORBIDDEN_ON_ARM_{arm_code}")
            if raw_src == "GATE-46-OHAPLO" and arm_code != "Open-M":
                hard_violations.append(f"GATE-46_OHAPLO_SUBGATE_FORBIDDEN_ON_ARM_{arm_code}")

        if not adapted["decision_passes"]:
            hard_violations.append(f"GATE_DID_NOT_PASS: {slot_key} decision={adapted['decision']!r}")

        if adapted["is_synthetic"] or adapted["is_diagnostic_only"] or adapted["is_legacy_only"] or adapted["is_research_pilot"]:
            hold_reasons.append(
                f"NON_CLINICAL_SCOPE_ON_{slot_key}: scope={adapted['observed_scope']!r}, tier={adapted['evidence_tier']!r}"
            )
        elif adapted["evidence_tier"] not in CLINICAL_EVIDENCE_TIERS:
            hold_reasons.append(
                f"NON_CLINICAL_OR_UNSPECIFIED_EVIDENCE_TIER_ON_{slot_key}: tier={adapted['evidence_tier']!r}"
            )

    # Check required gates coverage (interrupted / incomplete bundle detection)
    for req_g in req_info["required_gates"]:
        if req_g not in adapted_by_gate:
            hold_reasons.append(f"MISSING_REQUIRED_GATE: {req_g}")
    # When specific GATE-36-* sub-gate receipts are used on a multi-module bundle, verify every active GATE-36 module has its sub-gate
    if gate36_by_slot and "GATE-36" not in gate36_by_slot:
        for mod_name, sub_id in sorted(MODULE_TO_GATE36_SUBGATE.items()):
            if mod_name in req_info["optional_modules"] and sub_id not in gate36_by_slot:
                hold_reasons.append(f"MISSING_REQUIRED_GATE: {sub_id}")

    # Track-2 route-aware GATE-47 dual-slot & hardware enforcement (CRITICAL-01 + HIGH-03 + Stage-2 HIGH-02)
    if gate47_by_slot and arm_code in arm_matrix:
        if route_id != "4A-OpenV3":
            if "GATE-47-4A-OPENV3" in gate47_by_slot:
                hard_violations.append(
                    f"GATE-47_4A_OPENV3_SUBGATE_FORBIDDEN_ON_PASSIVE_ROUTE: route={route_id!r}"
                )
            for slot_k47, ad47 in sorted(gate47_by_slot.items()):
                dp47_p = ad47["normalized_payload"]
                if any(dp47_p.get(dk) == "PASS_GATE47_4A_OPENV3" for dk in GATE51_DECISION_KEYS):
                    hard_violations.append(
                        f"GATE-47_4A_OPENV3_VERDICT_FORBIDDEN_ON_PASSIVE_ROUTE: slot={slot_k47}, route={route_id!r}"
                    )
        else:
            if "GATE-47" in gate47_by_slot:
                dp47 = gate47_by_slot["GATE-47"]["normalized_payload"]
                if dp47.get("fto_2026_counsel_signed_off") is not True:
                    hard_violations.append(
                        f"GATE-47_FTO_2026_COUNSEL_NOT_SIGNED_OFF ({dp47.get('fto_2026_counsel_signed_off')!r})"
                    )
                hard_violations.extend(_validate_gate47_hardware_fields(dp47, tag="GATE-47", required=True))
            else:
                if "GATE-47-FTO-2026" not in gate47_by_slot:
                    hold_reasons.append("MISSING_REQUIRED_GATE: GATE-47-FTO-2026")
                if "GATE-47-4A-OPENV3" not in gate47_by_slot:
                    hold_reasons.append("MISSING_REQUIRED_GATE: GATE-47-4A-OPENV3")

    # Track-2 GATE-50 <-> GATE-30 (MELD_ATG_THYMOGLOBULINE) & GATE-49 cross-gate coupling (HIGH-02 + Stage-2 MEDIUM-03)
    if arm_code in arm_matrix and arm_matrix[arm_code].get("track") == "open":
        meld_atg_mod_declared = "MELD_ATG_THYMOGLOBULINE" in req_info["optional_modules"]
        if "GATE-50" in adapted_by_gate:
            ad50 = adapted_by_gate["GATE-50"]
            p50 = ad50["normalized_payload"]
            meld_atg_active_g50 = (p50.get("thymoglobuline_meld_atg_active") is True) or (
                ad50["raw_gate_source"] == "GATE-50-MELD-ATG-CONSENT"
            )
            if meld_atg_active_g50:
                if not meld_atg_mod_declared:
                    hard_violations.append(
                        "GATE-50_MELD_ATG_ACTIVE_WITHOUT_OPTIONAL_MODULE_MELD_ATG_THYMOGLOBULINE"
                    )
                if "GATE-30" not in adapted_by_gate:
                    hard_violations.append(
                        "GATE-50_MELD_ATG_ACTIVE_MISSING_MANDATORY_GATE-30_ATG_XREACT"
                    )
                else:
                    xreact = adapted_by_gate["GATE-30"]["gate30_atg_xreact"]
                    if xreact is None:
                        hard_violations.append("GATE-30_MISSING_ATG_XREACT_RESULT")
                    elif p50.get("gate30_atg_xreact_sha256") != xreact["producer_output_sha256"]:
                        hard_violations.append("GATE-50_GATE30_ATG_XREACT_SHA256_MISMATCH")
            elif meld_atg_mod_declared:
                hard_violations.append(
                    "MELD_ATG_THYMOGLOBULINE_MODULE_DECLARED_WITHOUT_GATE-50_ACTIVE_CONSENT"
                )
            if p50.get("gate49_empirical_qualified") is True:
                ad49 = adapted_by_gate.get("GATE-49")
                g49_truly_qualified = (
                    ad49 is not None
                    and ad49["decision_passes"]
                    and not ad49["scope_violations"]
                    and not ad49["is_synthetic"]
                    and not ad49["is_diagnostic_only"]
                    and ad49["evidence_tier"] in CLINICAL_EVIDENCE_TIERS
                )
                if not g49_truly_qualified:
                    hard_violations.append(
                        "GATE-50_CLAIMS_GATE49_EMPIRICAL_QUALIFIED_WITHOUT_PASSING_GATE-49"
                    )

    # Cross-gate wrapped-gate and handoff invariants
    # 1. GATE-44 wraps GATE-31/P05 (HIGH-05, HIGH-08, MEDIUM-06/10, MEDIUM-11, S2-MEDIUM-03)
    if "GATE-31" in adapted_by_gate or "GATE-44" in adapted_by_gate:
        if "GATE-44" not in adapted_by_gate:
            hard_violations.append("WRAPPED_GATE_BYPASS: GATE-31 submitted without mandatory GATE-44 wrapper")
        else:
            p44 = adapted_by_gate["GATE-44"]["normalized_payload"]
            if p44.get("p05_lot_id_provenance") != "EXPLICIT":
                hard_violations.append("GATE44_P05_LOT_BINDING_NOT_EXPLICIT")
            if not _gate44_trace_matches(p44.get("diagnostics"), lot_id, arm_code):
                hard_violations.append("GATE44_TRACE_REPLAY_MISSING_OR_INCONSISTENT")
            exec_ok = (
                p44.get("gate31_co_check_executed") is True
                and p44.get("gate31_co_check_passed") is True
            )
            if "run_gate31_co_check" in p44 and p44.get("run_gate31_co_check") is not True:
                exec_ok = False
            if not exec_ok:
                hard_violations.append(
                    "GATE44_COCHECK_SKIPPED: GATE-31 co-check must strictly declare gate31_co_check_executed=True and gate31_co_check_passed=True"
                )
            if "applicable" in p44 and p44["applicable"] is not True:
                hard_violations.append(f"GATE44_NOT_APPLICABLE_OR_INVALID: applicable={p44['applicable']!r}")
            # S2-MEDIUM-03 + S3-MEDIUM-03 + S3-MEDIUM-05: Cross-check GATE-44["diagnostics"] identity, co-check, and trace_metrics
            if "diagnostics" in p44:
                p44_diag = p44["diagnostics"]
                if not isinstance(p44_diag, dict):
                    hard_violations.append("GATE44_INVALID_DIAGNOSTICS_TYPE")
                else:
                    if "design_family" in p44_diag:
                        ddf = p44_diag["design_family"]
                        if not _is_unpadded_nonempty_str(ddf) or (arm_code and ddf.upper() != arm_code):
                            hard_violations.append(
                                f"GATE44_DIAGNOSTICS_DESIGN_FAMILY_MISMATCH: diag_design_family={ddf!r} != {arm_code!r}"
                            )
                    if "lot_id" in p44_diag:
                        dlot = p44_diag["lot_id"]
                        if not _is_unpadded_nonempty_str(dlot) or (lot_id and dlot != lot_id):
                            hard_violations.append(f"GATE44_DIAGNOSTICS_LOT_ID_MISMATCH: diag_lot_id={dlot!r} != {lot_id!r}")
                    if "product_id" in p44_diag:
                        dpid = p44_diag["product_id"]
                        if not _is_unpadded_nonempty_str(dpid) or (product_id and dpid != product_id):
                            hard_violations.append(
                                f"GATE44_DIAGNOSTICS_PRODUCT_ID_MISMATCH: diag_product_id={dpid!r} != {product_id!r}"
                            )
                    if "gate31_dec134_co_check" in p44_diag:
                        co_blk = p44_diag["gate31_dec134_co_check"]
                        if not isinstance(co_blk, dict):
                            hard_violations.append("GATE44_INVALID_DIAGNOSTICS_COCHECK_TYPE")
                        else:
                            if "lot_id" in co_blk:
                                cl = co_blk["lot_id"]
                                if not _is_unpadded_nonempty_str(cl) or (lot_id and cl != lot_id):
                                    hard_violations.append(
                                        f"GATE44_DIAGNOSTICS_COCHECK_LOT_ID_MISMATCH: co_lot_id={cl!r} != {lot_id!r}"
                                    )
                            if "product_id" in co_blk:
                                cp = co_blk["product_id"]
                                if not _is_unpadded_nonempty_str(cp) or (product_id and cp != product_id):
                                    hard_violations.append(
                                        f"GATE44_DIAGNOSTICS_COCHECK_PRODUCT_ID_MISMATCH: co_product_id={cp!r} != {product_id!r}"
                                    )
                            if "executed" in co_blk and co_blk["executed"] is not True:
                                hard_violations.append("GATE44_DIAGNOSTICS_COCHECK_NOT_EXECUTED")
                            co_ec = co_blk.get("exit_code")
                            if isinstance(co_ec, bool) or not isinstance(co_ec, int) or co_ec != 0:
                                hard_violations.append(f"GATE44_DIAGNOSTICS_COCHECK_EXIT_CODE_FAILED: exit_code={co_ec!r}")
                            if not _gate31_component_passed(co_blk):
                                hard_violations.append("GATE44_DIAGNOSTICS_COCHECK_COMPONENT_NOT_QUALIFIED")
                            co_v = co_blk.get("verdict")
                            if not _is_unpadded_nonempty_str(co_v) or co_v not in PASSING_DECISIONS:
                                hard_violations.append(f"GATE44_DIAGNOSTICS_COCHECK_VERDICT_NOT_PASSING: verdict={co_v!r}")
                            _, co_dec_passes, co_dec_errs = _check_decision_fields(
                                co_blk,
                                tag="GATE44_DIAGNOSTICS_COCHECK",
                                keys=("verdict", "decision", "status"),
                            )
                            hard_violations.extend(co_dec_errs)
                            if not co_dec_passes and not any("GATE44_DIAGNOSTICS_COCHECK_VERDICT_NOT_PASSING" in x for x in hard_violations):
                                hard_violations.append("GATE44_DIAGNOSTICS_COCHECK_VERDICT_NOT_PASSING")
                            for co_sk in ("component_scope", "authority_scope"):
                                if co_sk in co_blk:
                                    co_sc = co_blk[co_sk]
                                    if co_sc != "COMPONENT_QUALIFICATION_ONLY":
                                        hard_violations.append(
                                            f"GATE44_DIAGNOSTICS_COCHECK_INVALID_COMPONENT_SCOPE: {co_sk}={co_sc!r}"
                                        )
                            for co_list_k in ("hard_stops", "holds", "failures"):
                                if co_list_k in co_blk:
                                    co_lv = co_blk[co_list_k]
                                    if not isinstance(co_lv, list) or len(co_lv) > 0:
                                        hard_violations.append("GATE44_DIAGNOSTICS_COCHECK_CONTAINS_HARD_STOPS_OR_HOLDS")
                            hard_violations.extend(
                                _validate_reasons_field(co_blk, tag="GATE44_DIAGNOSTICS_COCHECK", check_failure_prefixes=True)
                            )
                    if "trace_metrics" in p44_diag:
                        tm = p44_diag["trace_metrics"]
                        if not isinstance(tm, dict):
                            hard_violations.append("GATE44_DIAGNOSTICS_TRACE_METRICS_INVALID_TYPE")
                        else:
                            if "valid" in tm and tm["valid"] is not True:
                                hard_violations.append(f"GATE44_DIAGNOSTICS_TRACE_METRICS_NOT_VALID: valid={tm['valid']!r}")
                            mp = tm.get("min_po2_l95_mmhg")
                            if not _is_finite_real(mp) or float(mp) < 10.0:
                                hard_violations.append(
                                    f"GATE44_DIAGNOSTICS_TRACE_METRICS_MIN_PO2_L95_BELOW_10MMHG: {mp!r}"
                                )
                            cub = tm.get("conservative_upper_bound_h")
                            if not _is_finite_real(cub) or not (0.0 <= float(cub) <= 4.0):
                                hard_violations.append(
                                    f"GATE44_DIAGNOSTICS_TRACE_METRICS_CONSERVATIVE_UPPER_BOUND_OUT_OF_RANGE: {cub!r}"
                                )
                            if "max_intersample_gap_h" in tm:
                                mg = tm["max_intersample_gap_h"]
                                if not _is_finite_real(mg) or not (0.0 < float(mg) <= 1.0 + 1e-9):
                                    hard_violations.append(
                                        f"GATE44_DIAGNOSTICS_TRACE_METRICS_GAP_EXCEEDS_1H: {mg!r}"
                                    )
                            if "trace_start_h" in tm:
                                ts = tm["trace_start_h"]
                                if not _is_finite_real(ts) or abs(float(ts)) > 1e-9:
                                    hard_violations.append(
                                        f"GATE44_DIAGNOSTICS_TRACE_METRICS_START_NONZERO: {ts!r}"
                                    )
                            if "trace_end_h" in tm:
                                te = tm["trace_end_h"]
                                if not _is_finite_real(te) or float(te) < 72.0 - 1e-9:
                                    hard_violations.append(
                                        f"GATE44_DIAGNOSTICS_TRACE_METRICS_SPAN_LT_72H: {te!r}"
                                    )
                            if "trace_sha256" in tm and not _is_hex64(tm["trace_sha256"]):
                                hard_violations.append(
                                    f"GATE44_DIAGNOSTICS_TRACE_METRICS_INVALID_SHA256: {tm['trace_sha256']!r}"
                                )
            if adapted_by_gate["GATE-44"]["observed_scope"] == "DIAGNOSTIC_TRACE_ONLY" or adapted_by_gate["GATE-44"]["is_diagnostic_only"]:
                hard_violations.append("GATE44_DIAGNOSTIC_TRACE_ONLY_CANNOT_AUTHORIZE_LOT")
            for bind_k in ("p05_lot_id", "gate31_lot_id"):
                raw_bv = p44.get(bind_k)
                if not isinstance(raw_bv, str) or not raw_bv.strip():
                    hard_violations.append(f"GATE44_MISSING_OR_INVALID_{bind_k.upper()}: {raw_bv!r}")
                elif raw_bv != raw_bv.strip():
                    hard_violations.append(f"GATE44_WHITESPACE_PADDED_{bind_k.upper()}_REJECTED: {raw_bv!r}")
                elif lot_id and raw_bv != lot_id:
                    hard_violations.append(f"GATE44_LOT_BINDING_MISMATCH: {bind_k}={raw_bv!r} != {lot_id!r}")

    # 2. GATE-45 wraps GATE-32 and feeds GATE-36 / GATE-42 (HIGH-06, HIGH-10, HIGH-13, S2-HIGH-01, S2-HIGH-05)
    def _g42_declares_mod(dp_obj: dict[str, Any], tokens: tuple[str, ...]) -> bool:
        mods_list = dp_obj.get("active_drug_free_modules")
        return isinstance(mods_list, list) and any(isinstance(m, str) and m.strip().upper() in tokens for m in mods_list)

    g42_ad = adapted_by_gate.get("GATE-42")
    g42_dp = g42_ad["normalized_payload"] if g42_ad is not None else None
    g42_shield_mod = g42_dp is not None and _g42_declares_mod(g42_dp, ("GATE-36-SHIELD", "SHIELD", "ISLET-SHIELD"))
    g42_cuff_mod = g42_dp is not None and _g42_declares_mod(g42_dp, ("GATE-36-CUFF", "CUFF_V2", "CUFF", "GATE-36-CUFF-V2"))
    g42_ins_mod = g42_dp is not None and _g42_declares_mod(g42_dp, ("GATE-36-INS", "INS_L82I"))
    if g42_ins_mod and "INS_L82I" not in req_info["optional_modules"]:
        hard_violations.append("UNDECLARED_INS_L82I_HANDOFF_ON_GATE-42")

    # S2-HIGH-01: Reject WAVE7_G32_NA_SENTINEL / WAVE7_G39_NA_SENTINEL whenever SHIELD or CUFF_V2 is active
    downstream_slots: list[tuple[str, dict[str, Any]]] = sorted(gate36_by_slot.items())
    if g42_ad is not None:
        downstream_slots.append(("GATE-42", g42_ad))
    for slot_tag, ad_obj in downstream_slots:
        dp_chk = ad_obj["normalized_payload"]
        if dp_chk.get("live_gate32_debris_recall_receipt") == WAVE7_G32_NA_SENTINEL:
            if (
                "SHIELD" in req_info["optional_modules"]
                or "CUFF_V2" in req_info["optional_modules"]
                or "GATE-45" in adapted_by_gate
                or "GATE-32" in adapted_by_gate
                or "GATE-39" in adapted_by_gate
                or g42_shield_mod
                or g42_cuff_mod
                or slot_tag.startswith("GATE-36")
            ):
                hard_violations.append(f"{slot_tag}_WAVE7_G32_NA_SENTINEL_REJECTED_WHEN_SHIELD_OR_CUFF_ACTIVE")
        if dp_chk.get("gate39_cuff_stratum_coverage_receipt") == WAVE7_G39_NA_SENTINEL:
            if (
                "CUFF_V2" in req_info["optional_modules"]
                or "GATE-39" in adapted_by_gate
                or g42_cuff_mod
                or slot_tag.startswith("GATE-36")
            ):
                hard_violations.append(f"{slot_tag}_WAVE7_G39_NA_SENTINEL_REJECTED_WHEN_CUFF_ACTIVE")

    # S2-HIGH-05: On CUFF_V2 + GY032_CHANNEL_C (without exogenous SHIELD), GATE-42 carrying a valid
    # GATE-45 debris-recall handoff alongside GATE-39 is explicitly permitted per verify_wave7:11687-11744.
    g42_cuff_debris_permitted = (
        g42_dp is not None
        and "CUFF_V2" in req_info["optional_modules"]
        and "live_gate32_debris_recall_record" in g42_dp
        and not g42_shield_mod
    )
    g36_g45_present = any(
        "live_gate32_debris_recall_record" in ad_obj["normalized_payload"]
        or ad_obj["raw_gate_source"] == "GATE-36-SHIELD"
        for ad_obj in gate36_by_slot.values()
    )
    g42_non_cuff_g45_present = g42_dp is not None and (
        g42_shield_mod or ("live_gate32_debris_recall_record" in g42_dp and not g42_cuff_debris_permitted)
    )
    shield_handoff_triggered = (
        "GATE-32" in adapted_by_gate
        or "GATE-45" in adapted_by_gate
        or "SHIELD" in req_info["optional_modules"]
        or g36_g45_present
        or g42_non_cuff_g45_present
    )
    p45: dict[str, Any] | None = None
    if shield_handoff_triggered:
        if "GATE-45" not in adapted_by_gate:
            hard_violations.append("WRAPPED_GATE_BYPASS: SHIELD/GATE-32 submitted without mandatory GATE-45 stratified wrapper")
        else:
            p45 = adapted_by_gate["GATE-45"]["normalized_payload"]
            # HIGH-13: Require explicit producer_gate_id == 'GATE-45' with NO fallback default
            raw_p45_prod = p45.get("producer_gate_id")
            if not _is_unpadded_nonempty_str(raw_p45_prod) or raw_p45_prod != "GATE-45":
                hard_violations.append("GATE45_PRODUCER_ID_MISMATCH")
            u95 = p45.get("part_a_on_target_unblocked_u95")
            if (
                isinstance(u95, bool)
                or not isinstance(u95, (int, float))
                or not math.isfinite(float(u95))
                or not (0.0 <= float(u95) <= 0.30)
            ):
                hard_violations.append(f"GATE45_PART_A_U95_OUT_OF_RANGE_0_TO_0P30_OR_MISSING: {u95!r}")
            if not _is_hex64(p45.get("enrollment_roster_sha256")):
                hard_violations.append("GATE45_MISSING_VALID_ENROLLMENT_ROSTER_SHA256")
            if not _is_hex64(p45.get("source_observation_sha256")):
                hard_violations.append("GATE45_MISSING_VALID_SOURCE_OBSERVATION_SHA256")
            hard_violations.extend(_validate_gate45_quantitative_fields(p45, tag="GATE-45"))

    # HIGH-06 + HIGH-10 + S2-MEDIUM-01: Validate nested GATE-45 handoff strictly across ALL GATE-36* receipts
    if gate36_by_slot:
        g36_found_g45 = False
        for slot_key, ad36 in sorted(gate36_by_slot.items()):
            dp36 = ad36["normalized_payload"]
            raw_src36 = ad36["raw_gate_source"]
            has_g45_36 = "live_gate32_debris_recall_record" in dp36
            if (has_g45_36 or raw_src36 == "GATE-36-SHIELD") and "SHIELD" not in req_info["optional_modules"]:
                hard_violations.append("UNDECLARED_SHIELD_HANDOFF_ON_GATE-36")
            if has_g45_36:
                g36_found_g45 = True
                hard_violations.extend(
                    _validate_nested_gate45_handoff(
                        dp36["live_gate32_debris_recall_record"],
                        downstream_g="GATE-36",
                        lot_id=lot_id,
                        product_id=product_id,
                        p45_top=p45,
                    )
                )
        g36_must_have_g45 = (
            "SHIELD" in req_info["optional_modules"]
            or "GATE-45" in adapted_by_gate
            or "GATE-32" in adapted_by_gate
            or "GATE-36-SHIELD" in gate36_by_slot
        )
        if g36_must_have_g45:
            if "GATE-36-SHIELD" in gate36_by_slot:
                if "live_gate32_debris_recall_record" not in gate36_by_slot["GATE-36-SHIELD"]["normalized_payload"]:
                    hard_violations.append("GATE-36_MISSING_MANDATORY_GATE45_HANDOFF_RECORD")
            elif not g36_found_g45:
                hard_violations.append("GATE-36_MISSING_MANDATORY_GATE45_HANDOFF_RECORD")

    # HIGH-06 + HIGH-10 + S2-HIGH-05: Validate nested GATE-45 handoff strictly on GATE-42
    if g42_dp is not None:
        has_linked_g45 = "live_gate32_debris_recall_record" in g42_dp
        g42_has_fv2_dict = isinstance(g42_dp.get("foundry_v2_gate36_evidence"), dict)
        if g42_has_fv2_dict:
            fv2_rt = g42_dp["foundry_v2_gate36_evidence"].get("route_id")
            if fv2_rt is not None and (not _is_unpadded_nonempty_str(fv2_rt) or (route_id and fv2_rt != route_id)):
                hard_violations.append(f"GATE-42_FOUNDRY_V2_ROUTE_ID_MISMATCH: fv2_route={fv2_rt!r} != {route_id!r}")
        if g42_has_fv2_dict or "active_drug_free_modules" in g42_dp:
            if "CUFF_V2" in req_info["optional_modules"] and not g42_cuff_mod:
                hard_violations.append("GATE-42_FOUNDRY_V2_MISSING_DECLARED_CUFF_MODULE")
            if "INS_L82I" in req_info["optional_modules"] and not g42_ins_mod:
                hard_violations.append("GATE-42_FOUNDRY_V2_MISSING_DECLARED_INS_L82I_MODULE")
        g42_w7_cuff_requires_g45 = (
            g42_cuff_mod
            or (("foundry_v2_gate36_evidence" in g42_dp or "active_drug_free_modules" in g42_dp) and "CUFF_V2" in req_info["optional_modules"])
        )
        must_have_g45 = (
            "SHIELD" in req_info["optional_modules"]
            or "GATE-45" in adapted_by_gate
            or "GATE-32" in adapted_by_gate
            or g42_shield_mod
            or g42_w7_cuff_requires_g45
        )
        if (g42_shield_mod or (has_linked_g45 and not g42_cuff_debris_permitted)) and "SHIELD" not in req_info["optional_modules"]:
            hard_violations.append("UNDECLARED_SHIELD_HANDOFF_ON_GATE-42")
        if has_linked_g45:
            fv2_g42_obj = g42_dp["foundry_v2_gate36_evidence"] if g42_has_fv2_dict else None
            g45_from_fv2 = (
                fv2_g42_obj is not None
                and any(
                    isinstance(fv2_g42_obj.get(fk), dict)
                    and _json_equal(g42_dp["live_gate32_debris_recall_record"], fv2_g42_obj[fk])
                    for fk in ("live_gate32_debris_recall_receipt", "live_gate32_debris_recall_record")
                )
            )
            hard_violations.extend(
                _validate_nested_gate45_handoff(
                    g42_dp["live_gate32_debris_recall_record"],
                    downstream_g="GATE-42",
                    lot_id=lot_id,
                    product_id=product_id,
                    p45_top=p45,
                    from_fv2_ev=g45_from_fv2,
                )
            )
        elif must_have_g45:
            hard_violations.append("GATE-42_MISSING_MANDATORY_GATE45_HANDOFF_RECORD")

    # 3. GATE-39 feeds GATE-36 / GATE-42 when CUFF_V2 active or nested handoff present (HIGH-06, HIGH-10, S2-MEDIUM-01)
    g36_g39_present = any(
        "gate39_cuff_stratum_coverage_record" in ad_obj["normalized_payload"]
        or ad_obj["raw_gate_source"] == "GATE-36-CUFF"
        for ad_obj in gate36_by_slot.values()
    )
    g42_g39_present = g42_dp is not None and (
        "gate39_cuff_stratum_coverage_record" in g42_dp or g42_cuff_mod
    )
    cuff_handoff_triggered = (
        "CUFF_V2" in req_info["optional_modules"]
        or "GATE-39" in adapted_by_gate
        or g36_g39_present
        or g42_g39_present
    )
    p39: dict[str, Any] | None = None
    if cuff_handoff_triggered:
        if "GATE-39" not in adapted_by_gate:
            hard_violations.append("CUFF_V2_MISSING_MANDATORY_GATE39_ANTI_PEG_STRATA")
        else:
            p39 = adapted_by_gate["GATE-39"]["normalized_payload"]
            if p39.get("cuff_present") is not True:
                hard_violations.append("GATE39_CUFF_PRESENT_NOT_TRUE_ON_CUFF_V2_BUNDLE")
            if "streptavidin_free_cuff_verified" in p39 and p39["streptavidin_free_cuff_verified"] is not True:
                hard_violations.append("GATE39_STREPTAVIDIN_FREE_CUFF_NOT_VERIFIED")
            hard_violations.extend(_validate_gate39_quantitative_fields(p39, tag="GATE-39"))

    if gate36_by_slot:
        g36_found_g39 = False
        for slot_key, ad36 in sorted(gate36_by_slot.items()):
            dp36 = ad36["normalized_payload"]
            raw_src36 = ad36["raw_gate_source"]
            has_g39_36 = "gate39_cuff_stratum_coverage_record" in dp36
            if (has_g39_36 or raw_src36 == "GATE-36-CUFF") and "CUFF_V2" not in req_info["optional_modules"]:
                hard_violations.append("UNDECLARED_CUFF_V2_HANDOFF_ON_GATE-36")
            if has_g39_36:
                g36_found_g39 = True
                hard_violations.extend(
                    _validate_nested_gate39_handoff(
                        dp36["gate39_cuff_stratum_coverage_record"],
                        downstream_g="GATE-36",
                        lot_id=lot_id,
                        product_id=product_id,
                        p39_top=p39,
                    )
                )
        g36_must_have_g39 = (
            "CUFF_V2" in req_info["optional_modules"]
            or "GATE-39" in adapted_by_gate
            or "GATE-36-CUFF" in gate36_by_slot
        )
        if g36_must_have_g39:
            if "GATE-36-CUFF" in gate36_by_slot:
                if "gate39_cuff_stratum_coverage_record" not in gate36_by_slot["GATE-36-CUFF"]["normalized_payload"]:
                    hard_violations.append("GATE-36_MISSING_MANDATORY_GATE39_HANDOFF_RECORD")
            elif not g36_found_g39:
                hard_violations.append("GATE-36_MISSING_MANDATORY_GATE39_HANDOFF_RECORD")

    if g42_dp is not None:
        has_cuff_rec = "gate39_cuff_stratum_coverage_record" in g42_dp
        must_have_g39 = (
            "CUFF_V2" in req_info["optional_modules"]
            or "GATE-39" in adapted_by_gate
            or g42_cuff_mod
        )
        if (has_cuff_rec or g42_cuff_mod) and "CUFF_V2" not in req_info["optional_modules"]:
            hard_violations.append("UNDECLARED_CUFF_V2_HANDOFF_ON_GATE-42")
        if has_cuff_rec:
            fv2_g42_cuff = g42_dp["foundry_v2_gate36_evidence"] if isinstance(g42_dp.get("foundry_v2_gate36_evidence"), dict) else None
            g39_from_fv2 = (
                fv2_g42_cuff is not None
                and any(
                    isinstance(fv2_g42_cuff.get(fk), dict)
                    and _json_equal(g42_dp["gate39_cuff_stratum_coverage_record"], fv2_g42_cuff[fk])
                    for fk in ("gate39_cuff_stratum_coverage_receipt", "gate39_cuff_stratum_coverage_record")
                )
            )
            hard_violations.extend(
                _validate_nested_gate39_handoff(
                    g42_dp["gate39_cuff_stratum_coverage_record"],
                    downstream_g="GATE-42",
                    lot_id=lot_id,
                    product_id=product_id,
                    p39_top=p39,
                    from_fv2_ev=g39_from_fv2,
                )
            )
        elif must_have_g39:
            hard_violations.append("GATE-42_MISSING_MANDATORY_GATE39_HANDOFF_RECORD")

    # Sort all lists for strict order-invariance across reordered receipts
    hard_violations = sorted(set(hard_violations))
    hold_reasons = sorted(set(hold_reasons))

    disposition_source: dict[str, dict[str, Any]] = {
        gid: ad for gid, ad in adapted_by_gate.items() if gid not in ("GATE-36", "GATE-47")
    }
    for slot_key, ad36 in gate36_by_slot.items():
        disposition_source[slot_key] = ad36
    for slot_key, ad47 in gate47_by_slot.items():
        disposition_source[slot_key] = ad47

    per_gate_dispositions = {
        dk: {
            "envelope_family": disposition_source[dk]["envelope_family"],
            "decision": disposition_source[dk]["decision"],
            "decision_passes": disposition_source[dk]["decision_passes"],
            "declared_gate_scope": disposition_source[dk]["declared_gate_scope"],
            "observed_scope": disposition_source[dk]["observed_scope"],
            "evidence_tier": disposition_source[dk]["evidence_tier"],
            "primary_digest": disposition_source[dk]["primary_digest"],
            "bank_id": disposition_source[dk]["bank_id"],
        }
        for dk in sorted(disposition_source)
    }

    if "GATE-30" in adapted_by_gate and adapted_by_gate["GATE-30"]["gate30_atg_xreact"] is not None:
        per_gate_dispositions["GATE-30"]["gate30_atg_xreact"] = adapted_by_gate["GATE-30"]["gate30_atg_xreact"]

    if hard_violations:
        shadow_status = "SHADOW_FAIL_TOPOLOGY_OR_FIREWALL_VIOLATION"
        consistent = False
    elif hold_reasons:
        shadow_status = "SHADOW_HOLD_INCOMPLETE_OR_NONCLINICAL_SCOPE"
        consistent = False
    else:
        shadow_status = "SHADOW_PASS_BUNDLE_CONSISTENT"
        consistent = True

    core_result = {
        "mode": "READ_ONLY_SHADOW_MODE",
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "lot_id": lot_id,
        "bank_id": bank_id,
        "arm_code": arm_code,
        "product_id": product_id,
        "route_id": route_id,
        "optional_modules": req_info["optional_modules"],
        "historical_replay": historical_replay is True,
        "wave7_module_scopes": req_info.get("wave7_module_scopes", {}),
        "required_gates": req_info["required_gates"],
        "submitted_gates": sorted(adapted_by_gate.keys()),
        "shadow_bundle_consistent": consistent,
        "shadow_status": shadow_status,
        "hard_violations": hard_violations,
        "hold_reasons": hold_reasons,
        "per_gate_dispositions": per_gate_dispositions,
    }
    core_result["bundle_evaluation_sha256"] = _sha256_bytes(_canonical_json(core_result).encode("utf-8"))
    return core_result


def _check_dag_acyclicity(gates: list[dict[str, Any]]) -> dict[str, Any]:
    gate_ids = [g["gate_id"] for g in gates]
    gate_set = set(gate_ids)
    if len(gate_ids) != len(gate_set):
        raise ValueError("Duplicate gate_id entries in topology")

    adj: dict[str, set[str]] = {gid: set() for gid in gate_ids}
    indeg: dict[str, int] = {gid: 0 for gid in gate_ids}
    edge_records: list[dict[str, str]] = []

    for g in gates:
        gid = g["gate_id"]
        for target in g.get("feeds_downstream", []):
            if target not in gate_set:
                raise ValueError(f"Unknown feeds_downstream target {target!r} from {gid}")
            if target not in adj[gid]:
                adj[gid].add(target)
                indeg[target] += 1
            edge_records.append({"from": gid, "to": target, "edge_type": "feeds_downstream"})
        for legacy in g.get("wraps_or_supersedes", []):
            if legacy not in gate_set:
                raise ValueError(f"Unknown wraps_or_supersedes target {legacy!r} from {gid}")
            # Orientation for combined DAG: legacy/prerequisite -> wrapper/superseder
            if gid not in adj[legacy]:
                adj[legacy].add(gid)
                indeg[gid] += 1
            edge_records.append({"from": legacy, "to": gid, "edge_type": "wrapped_or_superseded_by"})

    q: deque[str] = deque(sorted(gid for gid, d in indeg.items() if d == 0))
    order: list[str] = []
    while q:
        cur = q.popleft()
        order.append(cur)
        for nxt in sorted(adj[cur]):
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                q.append(nxt)

    acyclic = len(order) == len(gate_ids)
    return {
        "acyclic": acyclic,
        "node_count": len(gate_ids),
        "edge_count": len(edge_records),
        "topological_order": order if acyclic else [],
        "cycle_nodes": sorted(gid for gid in gate_ids if gid not in set(order)),
    }


def _mk_xreact_fixture() -> dict[str, Any]:
    """Synthetic wiring fixture only. Integration tests consume the full producer output."""
    return {
        "gate_id": "GATE_30_ATG_XREACT", "verdict": "PASS", "controls_valid": True,
        "lots_evaluated": 2, "reasons": [],
        "per_lot_verdicts": {lot: {"lot_verdict": "PASS"} for lot in ("LOT-A", "LOT-B")},
    }


def _mk_gate_receipt(
    gate_id: str,
    lot_id: str,
    product_id: str,
    *,
    decision: str = "PASS",
    scope: str | None = None,
    tier: str = "AUTHENTICATED_ARCHIVED_WETLAB",
    route_id: str | None = None,
    gate_source: str | None = None,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    eff_scope = scope if scope is not None else DEFAULT_GATE_SCOPES.get(gate_id, "CLINICAL_LOT_RELEASE")
    seed = _sha256_bytes(
        f"{gate_id}:{gate_source or ''}:{lot_id}:{product_id}:{route_id or ''}:{decision}:{eff_scope}:{tier}".encode(
            "utf-8"
        )
    )
    rec: dict[str, Any] = {
        "gate_id": gate_id,
        "lot_id": lot_id,
        "product_id": product_id,
        "bank_id": f"BANK-{product_id[:12]}",
        "decision": decision,
        "authority_scope": eff_scope,
        "evidence_tier": tier,
        "archive_sha256": seed,
    }
    if gate_source is not None:
        rec["gate_source"] = gate_source
    if gate_id == "GATE-31":
        if decision == "PASS":
            rec["decision"] = "PASS_GATE_31_COUPLED_CAO2_LOT"
        rec.update(
            verdict=rec["decision"], exit_code=0, policy_decision_id="DEC-134",
            authority_decision_id="DEC-166", component_qualification_passed=True,
            release_authorizing=False,
        )
    elif gate_id == "GATE-44":
        rec["gate31_co_check_executed"] = True
        rec["gate31_co_check_passed"] = True
        rec["run_gate31_co_check"] = True
        rec["p05_lot_id"] = lot_id
        rec["p05_lot_id_provenance"] = "EXPLICIT"
        # This is a synthetic topology fixture, never a physical qualification.
        verifier = _trace_verifier()
        trace_control = verifier.build_reference_passing_gate44_lot()
        trace_control.update(lot_id=lot_id, p05_lot_id=lot_id, design_family="X" if "DESIGN_X" in product_id else "A")
        trace_control["po2_trace"]["lot_id"] = lot_id
        control = verifier.evaluate_gate44_po2_excursion_cadence(trace_control, run_gate31_co_check=False)
        rec["diagnostics"] = {k: control["diagnostics"][k] for k in ("trace_replay", "trace_metrics")}
        rec["gate31_lot_id"] = lot_id
    elif gate_id in MANDATORY_TRACKB_GATES:
        rec["trackb_atg_triggered"] = False
        if gate_id == "GATE-45":
            rec["producer_gate_id"] = "GATE-45"
            rec["part_a_on_target_unblocked_u95"] = 0.2178
            rec["enrollment_roster_sha256"] = _sha256_bytes(f"roster:{lot_id}".encode("utf-8"))
            rec["source_observation_sha256"] = _sha256_bytes(f"obs45:{lot_id}".encode("utf-8"))
    elif gate_id == "GATE-39":
        rec["cuff_present"] = True
        rec["streptavidin_free_cuff_verified"] = True
    elif gate_id == "GATE-46":
        if decision == "PASS":
            rec["decision"] = TRACK2_DEFAULT_PASS_VERDICT["GATE-46"]
        rec["verdict"] = rec["decision"]
        rec["design_a_exposed"] = False
        rec["fto_counsel_signed_off"] = True
        rec["bms_deucravacitinib_absent"] = True
        if product_id in ("X-Open-v2", "ISLET1_OPEN_XOPEN_V1"):
            rec["kyoto_cira_licence_executed"] = True
    elif gate_id == "GATE-47":
        if decision == "PASS":
            rec["decision"] = TRACK2_DEFAULT_PASS_VERDICT["GATE-47"]
        rec["verdict"] = rec["decision"]
        if gate_source == "GATE-47-4A-OPENV3":
            rec["g47_02_empirical_perifusion_passed"] = True
            rec["g47_05_pressure_envelope_passed"] = True
            rec["passes_assembled_stack_full_gate"] = True
            rec["aggregate_device_status"] = "QUALIFIED_POST_G47_02_AND_G47_05"
            rec["promoted_sole_buildable_lead"] = "4A-OpenV3-Lead"
        elif gate_source == "GATE-47-FTO-2026" or (route_id is not None and route_id != "4A-OpenV3"):
            rec["fto_2026_counsel_signed_off"] = True
        else:
            rec["fto_2026_counsel_signed_off"] = True
            rec["g47_02_empirical_perifusion_passed"] = True
            rec["g47_05_pressure_envelope_passed"] = True
            rec["passes_assembled_stack_full_gate"] = True
            rec["aggregate_device_status"] = "QUALIFIED_POST_G47_02_AND_G47_05"
            rec["promoted_sole_buildable_lead"] = "4A-OpenV3-Lead"
    elif gate_id == "GATE-48":
        if decision == "PASS":
            rec["decision"] = TRACK2_DEFAULT_PASS_VERDICT["GATE-48"]
        rec["verdict"] = rec["decision"]
        rec["bank_qualified"] = True
        rec["diploid_4site_occupancy_verified"] = True
        rec["openswitch2_dual_trigger_verified"] = True
        rec["unoccupied_osh2b_3site_claimed"] = False
    elif gate_id == "GATE-49":
        if decision == "PASS":
            rec["decision"] = TRACK2_DEFAULT_PASS_VERDICT["GATE-49"]
        rec["verdict"] = rec["decision"]
        rec["bank_qualified"] = True
        rec["governed_editor_id"] = TRACK2_GOVERNED_PRIMARY_EDITOR_ID
        rec["zfp_chassis_id"] = TRACK2_GOVERNED_ZFP_CHASSIS_ID
        rec["g49_03_stage0_endpoint_qualified"] = True
        rec["g49_05_foki_protein_clearance_passed"] = True
    elif gate_id == "GATE-50":
        if decision == "PASS":
            rec["decision"] = TRACK2_DEFAULT_PASS_VERDICT["GATE-50"]
        rec["verdict"] = rec["decision"]
        rec["gy041_zero_unearned_credit_enforced"] = True
        rec["pre_gate49_editor_lift_pp"] = 0.0
        rec["gate49_empirical_qualified"] = False
        if gate_source == "GATE-50-MELD-ATG-CONSENT":
            rec["thymoglobuline_meld_atg_active"] = True
            rec["regimen_id"] = TRACK2_THYMOGLOBULINE_CANONICAL_REGIMEN_ID
            rec["gate30_atg_xreact_passed"] = True
            rec["gate30_atg_xreact_sha256"] = adapt_gate30_atg_xreact(_mk_xreact_fixture())["producer_output_sha256"]
        else:
            rec["thymoglobuline_meld_atg_active"] = False
    elif gate_id == "GATE-51":
        if decision == "PASS":
            rec["decision"] = "PASS_GATE51_NO_WAIVER_REQUIRED"
        rec["verdict"] = rec["decision"]
        rec["pass"] = True
        rec["passed"] = True
        rec["phagocytosis_nonwaivable"] = True
        rec["legacy_contract_lot_release_readiness_tier"] = "READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE"
        rec["legacy_contract_hold_components"] = []
        rec["frozen_wetlab_contract_sha256"] = "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2"
        rec["hold_reasons"] = []
        rec["derived_metrics"] = {
            "obs_phagocytosis_index_pct": 3.5,
            "obs_phagocytosis_index_upper95_pct": 4.322427,
            "obs_complement_c3b_opsonized_phagocytosis_pct": 3.2,
            "obs_complement_c3b_opsonized_phagocytosis_upper95_pct": 3.857942,
            "obs_cd47_hour0_molecules": 220000.0,
            "obs_cd47_hour0_lower95_molecules": 218355.146,
            "dxs_verified": False,
            "cd47_soft_cliff_active": False,
            "waiver_requested": False,
        }
    elif gate_id == "GATE-52":
        if decision == "PASS":
            rec["decision"] = TRACK2_DEFAULT_PASS_VERDICT["GATE-52"]
        rec["verdict"] = rec["decision"]
        rec["passed"] = True
        rec["gy043_auto_revoked"] = False
        rec["phagocytosis_nonwaivable"] = True
        rec["nk_donors_verified"] = 6
        rec["nk_cmv_pos_donors"] = 3
        rec["nk_cmv_neg_donors"] = 3
        rec["resting_nk_mean_lysis_pct"] = 7.5
        rec["resting_nk_u95_lysis_pct"] = 11.2
        rec["resting_cmv_pos_nk_mean_lysis_pct"] = 8.266667
        rec["resting_cmv_neg_nk_mean_lysis_pct"] = 6.733333
        rec["resting_cmv_pos_nk_u95_lysis_pct"] = 9.618858
        rec["resting_cmv_neg_nk_u95_lysis_pct"] = 7.24837
        rec["ifng_primed_nk_mean_lysis_pct"] = 10.6
        rec["ifng_primed_nk_u95_lysis_pct"] = 14.9
        rec["ifng_primed_cmv_pos_nk_mean_lysis_pct"] = 11.433333
        rec["ifng_primed_cmv_neg_nk_mean_lysis_pct"] = 9.7
        rec["ifng_primed_cmv_pos_nk_u95_lysis_pct"] = 12.530219
        rec["ifng_primed_cmv_neg_nk_u95_lysis_pct"] = 10.472556
        rec["phagocytosis_donors_verified"] = 3
        rec["phagocytosis_mean_pct"] = 4.2
        rec["phagocytosis_u95_pct"] = 7.8
        rec["phagocytosis_same_plate_verified"] = True
        rec["phagocytosis_isogenic_wt_comparator_included"] = True
        rec["complement_diagnostic_complete"] = True
        rec["complement_serum_qualified"] = True
        rec["complement_diagnostic_status"] = "DIAGNOSTIC_CLEAR"
        rec["complement_diagnostic_graded_hold"] = False
        rec["complement_opsonized_phagocytosis_mean_pct"] = 4.5
        rec["complement_opsonized_phagocytosis_u95_pct"] = 8.1
        rec["complement_his_control_mean_pct"] = 4.1
        rec["complement_nhs_minus_his_delta_pp"] = 0.4
        rec["complement_c3b_ic3b_pct_positive"] = 3.2
        rec["complement_c3b_ic3b_mfi"] = 145.0
        rec["diagnostic_warnings"] = []
        rec["positive_control_nk_lysis_pct"] = 54.0
        rec["positive_control_nk_min_donor_lysis_pct"] = 51.0
        rec["positive_control_nk_donors_verified"] = 6
        rec["positive_control_nk_all_donors_competent"] = True
        rec["positive_control_target_type"] = "K562"
        rec["isogenic_wt_comparator_included"] = True
        rec["assay_controls_same_plate_verified"] = True
        rec["surface_hla_abc_pct"] = 0.4
        rec["surface_hla_e_pct"] = 0.3
        rec["reportable_stratifications_complete"] = True
        rec["fail_reasons"] = []
        rec["hold_reasons"] = []
    if extra:
        rec.update(extra)
    return rec


def run_internal_self_tests(topology: dict[str, Any]) -> dict[str, Any]:
    results: list[dict[str, Any]] = []

    def _rec(name: str, ok: bool, detail: str = "") -> None:
        results.append({"test": name, "passed": bool(ok), "detail": detail})

    # 1-6: Clean positive clinical-tier shadow bundles for ALL 6 canonical arms (A, B, X, Y, D, Z)
    arm_cases = [
        ("A", "ISLET1_DESIGN_A_V080_REF", "R1", []),
        ("B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"]),
        ("X", "ISLET1_DESIGN_X_V090", "R1", ["SHIELD", "CUFF_V2", "GY032_CHANNEL_C"]),
        ("Y", "ISLET1_DESIGN_Y_V3", "R4", ["SHIELD", "CUFF_V2"]),
        ("D", "ISLET1_DESIGN_D1B_LEAN_K2", "R4", ["SHIELD"]),
        ("Z", "ISLET1_ARM_Z_ENSC_V090", "R4", ["SHIELD", "CUFF_V2"]),
    ]
    for arm, pid, rt, mods in arm_cases:
        lot = f"LOT-SHADOW-{arm}-001"
        req = compute_required_gates(topology, arm_code=arm, route_id=rt, optional_modules=mods)["required_gates"]
        g_recs = [_mk_gate_receipt(g, lot, pid) for g in req]
        # Wire explicit GATE-45 -> GATE-36/42 & GATE-39 -> GATE-36/42 handoff records when SHIELD/CUFF_V2 active
        g45_map = {r["gate_id"]: r for r in g_recs}
        for dg in ("GATE-36", "GATE-42"):
            if dg in g45_map and "GATE-45" in g45_map:
                g45_map[dg]["live_gate32_debris_recall_record"] = {
                    "producer_gate_id": "GATE-45",
                    "lot_id": lot,
                    "product_id": pid,
                    "decision": "PASS_DEBRIS_RECALL_FULL_CREDIT",
                    "part_a_on_target_unblocked_u95": g45_map["GATE-45"]["part_a_on_target_unblocked_u95"],
                    "trackb_atg_triggered": False,
                    "enrollment_roster_sha256": g45_map["GATE-45"]["enrollment_roster_sha256"],
                    "source_observation_sha256": g45_map["GATE-45"]["source_observation_sha256"],
                    "authority_scope": "CLINICAL_LOT_RELEASE",
                    "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
                }
            if dg in g45_map and "GATE-39" in g45_map:
                g45_map[dg]["gate39_cuff_stratum_coverage_record"] = {
                    "lot_id": lot,
                    "product_id": pid,
                    "verdict": "PASS_GATE39_CUFF_STRATUM_COVERAGE",
                    "cuff_present": True,
                    "streptavidin_free_cuff_verified": True,
                    "observation_sha256": g45_map["GATE-39"]["archive_sha256"],
                    "authority_scope": "COMPONENT_QUALIFICATION_ONLY",
                    "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
                }
        ev = evaluate_release_bundle(
            {"lot_id": lot, "arm_code": arm, "product_id": pid, "route_id": rt, "optional_modules": mods, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": g_recs},
            topology,
        )
        ok = (
            ev["shadow_bundle_consistent"] is True
            and ev["shadow_status"] == "SHADOW_PASS_BUNDLE_CONSISTENT"
            and ev["release_authorizing"] is False
            and ev["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
            and ev["live_odds_delta_pp"] == 0.0
        )
        _rec(f"01_arm_{arm}_clean_bundle", ok, ev["shadow_status"])

        # Order-invariance test on reversed receipts
        ev_rev = evaluate_release_bundle(
            {"lot_id": lot, "arm_code": arm, "product_id": pid, "route_id": rt, "optional_modules": list(reversed(mods)), "bank_id": f"BANK-{pid[:12]}", "gate_receipts": list(reversed(g_recs))},
            topology,
        )
        _rec(f"02_arm_{arm}_reordered_invariant", ev_rev["bundle_evaluation_sha256"] == ev["bundle_evaluation_sha256"])

    # 7. Design-A firewall blocks SHIELD / CUFF_V2 / SA_FASL / whitespace product_id
    ev_a_cuff = evaluate_release_bundle(
        {
            "lot_id": "LOT-A-BAD",
            "arm_code": "A",
            "product_id": "ISLET1_DESIGN_A_V080_REF ",
            "route_id": "R1",
            "optional_modules": ["CUFF_V2"],
            "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": [_mk_gate_receipt("GATE-39", "LOT-A-BAD", "ISLET1_DESIGN_A_V080_REF")],
        },
        topology,
    )
    _rec(
        "03_design_a_firewall_blocks_cuff_and_whitespace",
        (not ev_a_cuff["shadow_bundle_consistent"])
        and any("FORBIDDEN_MODULE_ON_ARM_A" in v for v in ev_a_cuff["hard_violations"])
        and any("WHITESPACE_PADDED_PRODUCT_ID" in v for v in ev_a_cuff["hard_violations"]),
    )

    # 8. Duplicate gate receipt rejected (no silent overwrite)
    req_a = compute_required_gates(topology, arm_code="A", route_id="R1")["required_gates"]
    dup_recs = [_mk_gate_receipt(g, "LOT-DUP", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
    dup_recs.append(_mk_gate_receipt("GATE-38", "LOT-DUP", "ISLET1_DESIGN_A_V080_REF"))
    ev_dup = evaluate_release_bundle(
        {"lot_id": "LOT-DUP", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": dup_recs},
        topology,
    )
    _rec("04_duplicate_gate_receipt_rejected", any("DUPLICATE_GATE_RECEIPT_REJECTED" in v for v in ev_dup["hard_violations"]))

    # 9. Cross-lot receipt laundering rejected
    cross_recs = [_mk_gate_receipt(g, "LOT-GOOD", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
    cross_recs[0]["lot_id"] = "LOT-SPOOFED"
    ev_cross = evaluate_release_bundle(
        {"lot_id": "LOT-GOOD", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": cross_recs},
        topology,
    )
    _rec("05_cross_lot_laundering_rejected", any("CROSS_LOT_MISMATCH" in v for v in ev_cross["hard_violations"]))

    # 10. Interrupted bundle (missing required gate) yields SHADOW_HOLD
    part_recs = [_mk_gate_receipt(g, "LOT-PART", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-38"]
    ev_part = evaluate_release_bundle(
        {"lot_id": "LOT-PART", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": part_recs},
        topology,
    )
    _rec(
        "06_interrupted_bundle_holds",
        ev_part["shadow_status"] == "SHADOW_HOLD_INCOMPLETE_OR_NONCLINICAL_SCOPE"
        and "MISSING_REQUIRED_GATE: GATE-38" in ev_part["hold_reasons"],
    )

    # 11. GATE-44 skipping GATE-31 co-check or DIAGNOSTIC_TRACE_ONLY rejected
    diag_recs = [_mk_gate_receipt(g, "LOT-DIAG", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
    for r in diag_recs:
        if r["gate_id"] == "GATE-44":
            r["run_gate31_co_check"] = False
            r["component_scope"] = "DIAGNOSTIC_TRACE_ONLY"
    ev_diag = evaluate_release_bundle(
        {"lot_id": "LOT-DIAG", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": diag_recs},
        topology,
    )
    _rec(
        "07_gate44_diagnostic_or_skipped_cocheck_rejected",
        any("GATE44_COCHECK_SKIPPED" in v for v in ev_diag["hard_violations"])
        and any("GATE44_DIAGNOSTIC_TRACE_ONLY" in v for v in ev_diag["hard_violations"]),
    )

    # 12. GATE-33 forbidden on Wave-6+ arm Y
    req_y = compute_required_gates(topology, arm_code="Y", route_id="R3P")["required_gates"]
    y_g33 = [_mk_gate_receipt(g, "LOT-Y-G33", "ISLET1_DESIGN_Y_V3") for g in req_y]
    y_g33.append(_mk_gate_receipt("GATE-33", "LOT-Y-G33", "ISLET1_DESIGN_Y_V3", scope="LEGACY_V080_COMPARATOR_ONLY"))
    ev_g33 = evaluate_release_bundle(
        {"lot_id": "LOT-Y-G33", "arm_code": "Y", "product_id": "ISLET1_DESIGN_Y_V3", "route_id": "R3P", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": y_g33},
        topology,
    )
    _rec(
        "08_gate33_forbidden_on_wave6_plus",
        any("FORBIDDEN_GATE_FOR_ARM_Y: GATE-33" in v for v in ev_g33["hard_violations"])
        and any("GATE33_LEGACY_V080_COMPARATOR_ONLY" in v for v in ev_g33["hard_violations"]),
    )

    # 13. Synthetic fixture scope laundering blocked (cannot claim release_authorizing=True)
    syn_recs = [_mk_gate_receipt(g, "LOT-SYN", "ISLET1_DESIGN_A_V080_REF", tier="SYNTHETIC_FIXTURE", extra={"release_authorizing": True}) for g in req_a]
    ev_syn = evaluate_release_bundle(
        {"lot_id": "LOT-SYN", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": syn_recs},
        topology,
    )
    _rec("09_synthetic_scope_promotion_blocked", any("SCOPE_PROMOTION_BLOCKED" in v for v in ev_syn["hard_violations"]))

    # 14. Track-B ATG firewall on GATE-45
    req_b = compute_required_gates(topology, arm_code="B", route_id="R2", optional_modules=["SHIELD"])["required_gates"]
    tb_recs = [_mk_gate_receipt(g, "LOT-TB", "ISLET1_DESIGN_B_V090") for g in req_b]
    for r in tb_recs:
        if r["gate_id"] == "GATE-45":
            r["trackb_atg_triggered"] = True
    ev_tb = evaluate_release_bundle(
        {"lot_id": "LOT-TB", "arm_code": "B", "product_id": "ISLET1_DESIGN_B_V090", "route_id": "R2", "optional_modules": ["SHIELD"], "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": tb_recs},
        topology,
    )
    _rec("10_trackb_atg_firewall_enforced", any("TRACKB_ATG_FIREWALL_VIOLATION_ON_GATE-45" in v for v in ev_tb["hard_violations"]))

    # 15. Legacy GATE-32 submitted without GATE-45 blocked
    no45_recs = [_mk_gate_receipt(g, "LOT-NO45", "ISLET1_DESIGN_B_V090") for g in req_b if g != "GATE-45"]
    ev_no45 = evaluate_release_bundle(
        {"lot_id": "LOT-NO45", "arm_code": "B", "product_id": "ISLET1_DESIGN_B_V090", "route_id": "R2", "optional_modules": ["SHIELD"], "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": no45_recs},
        topology,
    )
    _rec("11_legacy_gate32_without_gate45_blocked", any("WRAPPED_GATE_BYPASS" in v for v in ev_no45["hard_violations"]))

    # 16. Lossless cross-envelope key aliasing (gate36_live_gate32_debris_recall_record / five_transgene_joint / cuff_humoral_and_safety_status)
    ad36 = adapt_gate_envelope(
        _mk_gate_receipt("GATE-36", "LOT-AL", "ISLET1_DESIGN_B_V090", extra={"gate36_live_gate32_debris_recall_record": {"producer_gate_id": "GATE-45"}}),
        topology,
    )
    ad38 = adapt_gate_envelope(
        _mk_gate_receipt("GATE-38", "LOT-AL", "ISLET1_DESIGN_B_V090", extra={"five_transgene_joint": {"l95": 0.92}}),
        topology,
    )
    ad39 = adapt_gate_envelope(
        _mk_gate_receipt("GATE-39", "LOT-AL", "ISLET1_DESIGN_B_V090", extra={"cuff_humoral_and_safety_status": "PASS_GATE39"}),
        topology,
    )
    _rec(
        "12_lossless_cross_envelope_adapters",
        "live_gate32_debris_recall_record" in ad36["normalized_payload"]
        and "joint" in ad38["normalized_payload"]
        and ad39["normalized_payload"].get("single_stratum_status") == "PASS_GATE39"
        and ad36["release_authorizing"] is False,
    )

    # 13. Non-list optional_modules ("CUFF_V2" string) on Design A is rejected, never silently coerced to []
    ev_str_mods = evaluate_release_bundle(
        {
            "lot_id": "LOT-A-STRMOD",
            "arm_code": "A",
            "product_id": "ISLET1_DESIGN_A_V080_REF",
            "route_id": "R1",
            "optional_modules": "CUFF_V2",
            "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": [_mk_gate_receipt(g, "LOT-A-STRMOD", "ISLET1_DESIGN_A_V080_REF") for g in req_a],
        },
        topology,
    )
    _rec(
        "13_non_list_optional_modules_rejected",
        (not ev_str_mods["shadow_bundle_consistent"])
        and any("INVALID_OPTIONAL_MODULES_TYPE" in v for v in ev_str_mods["hard_violations"]),
    )

    # 14. Evil bundle: omitted product_id, omitted evidence_tier, zero-SHA, contradictory decision/verdict/pass, scope promotion
    evil_recs = [_mk_gate_receipt(g, "LOT-EVIL", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
    evil_recs[0].pop("evidence_tier", None)
    evil_recs[0].pop("product_id", None)
    evil_recs[0]["archive_sha256"] = "0" * 64
    evil_recs[0]["authority_scope"] = "BANK_QUALIFICATION_ONLY"
    evil_recs[0]["release_authorizing"] = True
    evil_recs[0]["verdict"] = "FAIL_HARD_STOP"
    evil_recs[0]["pass"] = False
    ev_evil = evaluate_release_bundle(
        {"lot_id": "LOT-EVIL", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": evil_recs},
        topology,
    )
    _rec(
        "14_evil_contradictory_zero_sha_scope_promotion_rejected",
        (not ev_evil["shadow_bundle_consistent"])
        and any("MISSING_PRODUCT_ID" in v for v in ev_evil["hard_violations"])
        and any("MISSING_OR_INVALID_HEX64_DIGEST" in v for v in ev_evil["hard_violations"])
        and any("SCOPE_PROMOTION_BLOCKED" in v for v in ev_evil["hard_violations"])
        and any("CONTRADICTORY_DECISION_FIELDS" in v for v in ev_evil["hard_violations"])
        and any("NON_CLINICAL_OR_UNSPECIFIED_EVIDENCE_TIER" in h for h in ev_evil["hold_reasons"]),
    )

    # 15. Negative GATE-45 U95 and omitted GATE-36 SHIELD/CUFF handoffs rejected
    req_b_sc = compute_required_gates(topology, arm_code="B", route_id="R2", optional_modules=["SHIELD", "CUFF_V2"])["required_gates"]
    b_bad_recs = [_mk_gate_receipt(g, "LOT-B-BADHO", "ISLET1_DESIGN_B_V090") for g in req_b_sc]
    for r in b_bad_recs:
        if r["gate_id"] == "GATE-45":
            r["part_a_on_target_unblocked_u95"] = -0.05
    ev_b_bad = evaluate_release_bundle(
        {"lot_id": "LOT-B-BADHO", "arm_code": "B", "product_id": "ISLET1_DESIGN_B_V090", "route_id": "R2", "optional_modules": ["SHIELD", "CUFF_V2"], "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": b_bad_recs},
        topology,
    )
    _rec(
        "15_negative_u95_and_missing_gate36_handoffs_rejected",
        (not ev_b_bad["shadow_bundle_consistent"])
        and any("GATE45_PART_A_U95_OUT_OF_RANGE" in v for v in ev_b_bad["hard_violations"])
        and any("GATE-36_MISSING_MANDATORY_GATE45_HANDOFF_RECORD" in v for v in ev_b_bad["hard_violations"])
        and any("GATE-36_MISSING_MANDATORY_GATE39_HANDOFF_RECORD" in v for v in ev_b_bad["hard_violations"]),
    )

    # 16. Arm A v0.9.0 hygiene candidate requires GATE-34; Arm B R1 requires NO CaO2 (GATE-31/GATE-44)
    req_a_v090 = compute_required_gates(
        topology, arm_code="A", route_id="R1", product_id="ISLET1_DESIGN_A_V090_TBP_CANDIDATE"
    )["required_gates"]
    req_b_r1 = compute_required_gates(topology, arm_code="B", route_id="R1")["required_gates"]
    _rec(
        "16_arm_a_v090_requires_gate34_and_arm_b_r1_no_cao2",
        ("GATE-34" in req_a_v090)
        and ("GATE-34" not in req_a)
        and ("GATE-31" not in req_b_r1)
        and ("GATE-44" not in req_b_r1),
    )

    # 17. Real GATE-44 verify_iip0067 schema (gate31_co_check_executed/passed without run_gate31_co_check) passes
    g44_real_recs = [_mk_gate_receipt(g, "LOT-G44-REAL", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-44"]
    g44_real_recs.append(
        {
            "gate_id": "GATE-44",
            "lot_id": "LOT-G44-REAL",
            "bank_id": "BANK-ISLET1_DESIG",
            "product_id": "ISLET1_DESIGN_A_V080_REF",
            "verdict": "PASS_GATE_44_PO2_EXCURSION_CADENCE",
            "component_scope": "COUPLED_GATE31_AND_GATE44_RELEASE",
            "release_authorizing": True,
            "gate31_co_check_executed": True,
            "gate31_co_check_passed": True,
            "p05_lot_id": "LOT-G44-REAL",
            "p05_lot_id_provenance": "EXPLICIT",
            "diagnostics": _mk_gate_receipt("GATE-44", "LOT-G44-REAL", "ISLET1_DESIGN_A_V080_REF")["diagnostics"],
            "gate31_lot_id": "LOT-G44-REAL",
            "exit_code": 0,
            "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
            "observation_sha256": _sha256_bytes(b"real-g44-lot"),
        }
    )
    ev_g44_real = evaluate_release_bundle(
        {"lot_id": "LOT-G44-REAL", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": g44_real_recs},
        topology,
    )
    _rec(
        "17_real_gate44_v67_schema_accepted",
        ev_g44_real["shadow_bundle_consistent"] is True and ev_g44_real["release_authorizing"] is False,
        ev_g44_real["shadow_status"],
    )

    # 18. Real GATE-51 verify_iip0077 schema (PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER) passes shadow bundle
    g51_real_recs = [_mk_gate_receipt(g, "LOT-G51-REAL", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    g51_real_recs.append(
        {
            "gate_id": "GATE-51",
            "decision_id": "DEC-159",
            "iip_id": "IIP-0077",
            "lot_id": "LOT-G51-REAL",
            "bank_id": "BANK-ISLET1_DESIG",
            "product_id": "ISLET1_DESIGN_A_V080_REF",
            "observation_sha256": _sha256_bytes(b"real-g51-lot"),
            "verdict": "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER",
            "pass": True,
            "passed": True,
            "release_authorizing": True,
            "authority_scope": "COUPLED_WETLAB_CONTRACT_AND_GATE51_RELEASE",
            "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
            "frozen_wetlab_contract_sha256": topology["governance_mode"]["wetlab_contract_sha256_pin"],
            "legacy_contract_lot_release_readiness_tier": "READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE",
            "legacy_contract_hold_components": [],
            "phagocytosis_nonwaivable": True,
            "derived_metrics": {
                "obs_phagocytosis_index_pct": 3.5,
                "obs_phagocytosis_index_upper95_pct": 4.322427,
                "obs_complement_c3b_opsonized_phagocytosis_pct": 3.2,
                "obs_complement_c3b_opsonized_phagocytosis_upper95_pct": 3.857942,
                "obs_cd47_hour0_molecules": 185000.0,
                "obs_cd47_hour0_lower95_molecules": 183355.146,
                "dxs_verified": False,
                "cd47_soft_cliff_active": True,
                "waiver_requested": True,
                "bound_scope_key": "ISLET1_A4_ARM1B::MCB-01::BATCH-01::LOT-G51-REAL",
                "waiver_record_sha256": _sha256_bytes(b"real-g51-waiver"),
            },
            "hold_reasons": [],
            "exit_code": 0,
        }
    )
    ev_g51_real = evaluate_release_bundle(
        {"lot_id": "LOT-G51-REAL", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": g51_real_recs},
        topology,
    )
    _rec(
        "18_real_gate51_v77_schema_accepted",
        ev_g51_real["shadow_bundle_consistent"] is True and ev_g51_real["release_authorizing"] is False,
        ev_g51_real["shadow_status"],
    )

    # 19. Tampered GATE-51 receipt (decision=PASS with passed=False, hold_reasons non-empty, phago_nonwaivable=False, bad SHA, phago > 5%) REJECTED
    g51_bad_recs = [_mk_gate_receipt(g, "LOT-G51-BAD", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    g51_bad_recs.append(
        {
            "gate_id": "GATE-51",
            "lot_id": "LOT-G51-BAD",
            "product_id": "ISLET1_DESIGN_A_V080_REF",
            "decision": "PASS",
            "passed": False,
            "authority_scope": "COUPLED_WETLAB_CONTRACT_AND_GATE51_RELEASE",
            "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
            "observation_sha256": _sha256_bytes(b"bad-g51-lot"),
            "phagocytosis_nonwaivable": False,
            "legacy_contract_lot_release_readiness_tier": "HOLD_FAILED_OR_INCOMPLETE_GATE",
            "legacy_contract_hold_components": ["locus1_construct"],
            "frozen_wetlab_contract_sha256": "0" * 64,
            "hold_reasons": ["HOLD_DEC159_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT:mean=10.0,u95=10.08"],
            "derived_metrics": {
                "obs_phagocytosis_index_pct": 10.0,
                "obs_phagocytosis_index_upper95_pct": 10.08,
                "obs_complement_c3b_opsonized_phagocytosis_pct": 3.2,
                "obs_complement_c3b_opsonized_phagocytosis_upper95_pct": 3.85,
            },
        }
    )
    ev_g51_bad = evaluate_release_bundle(
        {"lot_id": "LOT-G51-BAD", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": g51_bad_recs},
        topology,
    )
    _rec(
        "19_tampered_gate51_receipt_rejected",
        (not ev_g51_bad["shadow_bundle_consistent"])
        and any("CONTRADICTORY_DECISION_FIELDS" in v for v in ev_g51_bad["hard_violations"])
        and any("CONTAINS_HOLD_REASONS" in v for v in ev_g51_bad["hard_violations"])
        and any("GATE-51_INVALID_OR_FOREIGN_PASSING_VERDICT" in v for v in ev_g51_bad["hard_violations"])
        and any("GATE-51_PHAGOCYTOSIS_NONWAIVABLE_NOT_TRUE" in v for v in ev_g51_bad["hard_violations"])
        and any("GATE-51_LEGACY_CONTRACT_TIER_NOT_READY" in v for v in ev_g51_bad["hard_violations"])
        and any("GATE-51_FROZEN_WETLAB_CONTRACT_SHA256_MISMATCH" in v for v in ev_g51_bad["hard_violations"])
        and any("GATE-51_PHAGOCYTOSIS_METRIC_EXCEEDS_5PCT_OR_INVALID" in v for v in ev_g51_bad["hard_violations"]),
        ev_g51_bad["shadow_status"],
    )

    # 20. Stage-2 GATE-51 exploits: decision=PASS shadowing, foreign PASS_GATE_38, unwaived soft-cliff/sub-50k CD47, cross-lot scope, inverted CI
    g51_s2a = [_mk_gate_receipt(g, "LOT-S2A", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    g51_s2a.append(
        _mk_gate_receipt(
            "GATE-51",
            "LOT-S2A",
            "ISLET1_DESIGN_A_V080_REF",
            extra={
                "decision": "PASS",
                "verdict": "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER",
            },
        )
    )
    ev_s2a = evaluate_release_bundle(
        {"lot_id": "LOT-S2A", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": g51_s2a},
        topology,
    )

    g51_s2b = [_mk_gate_receipt(g, "LOT-S2B", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    g51_s2b.append(
        _mk_gate_receipt(
            "GATE-51",
            "LOT-S2B",
            "ISLET1_DESIGN_A_V080_REF",
            extra={
                "decision": "PASS_GATE_38",
                "verdict": "PASS_GATE_38",
            },
        )
    )
    ev_s2b = evaluate_release_bundle(
        {"lot_id": "LOT-S2B", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": g51_s2b},
        topology,
    )

    g51_s2c = [_mk_gate_receipt(g, "LOT-S2C", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    g51_s2c.append(
        _mk_gate_receipt(
            "GATE-51",
            "LOT-S2C",
            "ISLET1_DESIGN_A_V080_REF",
            extra={
                "derived_metrics": {
                    "obs_phagocytosis_index_pct": 3.5,
                    "obs_phagocytosis_index_upper95_pct": 4.3,
                    "obs_complement_c3b_opsonized_phagocytosis_pct": 3.2,
                    "obs_complement_c3b_opsonized_phagocytosis_upper95_pct": 3.8,
                    "obs_cd47_hour0_molecules": 12000.0,
                    "obs_cd47_hour0_lower95_molecules": 10000.0,
                    "dxs_verified": False,
                    "cd47_soft_cliff_active": True,
                    "waiver_requested": False,
                },
            },
        )
    )
    ev_s2c = evaluate_release_bundle(
        {"lot_id": "LOT-S2C", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": g51_s2c},
        topology,
    )

    g51_s2d = [_mk_gate_receipt(g, "LOT-S2D", "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    g51_s2d.append(
        _mk_gate_receipt(
            "GATE-51",
            "LOT-S2D",
            "ISLET1_DESIGN_A_V080_REF",
            extra={
                "decision": "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER",
                "verdict": "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER",
                "derived_metrics": {
                    "obs_phagocytosis_index_pct": 4.8,
                    "obs_phagocytosis_index_upper95_pct": 3.0,
                    "obs_complement_c3b_opsonized_phagocytosis_pct": 3.2,
                    "obs_complement_c3b_opsonized_phagocytosis_upper95_pct": 3.8,
                    "obs_cd47_hour0_molecules": 185000.0,
                    "obs_cd47_hour0_lower95_molecules": 183355.0,
                    "dxs_verified": True,
                    "cd47_soft_cliff_active": True,
                    "waiver_requested": True,
                    "bound_scope_key": "ISLET1_A4_ARM1B::MCB-01::BATCH-01::LOT-STOLEN-999",
                    "waiver_record_sha256": _sha256_bytes(b"stolen-scope"),
                },
            },
        )
    )
    ev_s2d = evaluate_release_bundle(
        {"lot_id": "LOT-S2D", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": g51_s2d},
        topology,
    )
    _rec(
        "20_gate51_s2_shadowing_foreign_verdict_softcliff_scope_and_inverted_ci_rejected",
        (not ev_s2a["shadow_bundle_consistent"])
        and any("GATE-51_INVALID_OR_FOREIGN_PASSING_VERDICT" in v for v in ev_s2a["hard_violations"])
        and any("GATE-51_CONFLICTING_DECISION_KEYS" in v for v in ev_s2a["hard_violations"])
        and (not ev_s2b["shadow_bundle_consistent"])
        and any("GATE-51_INVALID_OR_FOREIGN_PASSING_VERDICT" in v for v in ev_s2b["hard_violations"])
        and (not ev_s2c["shadow_bundle_consistent"])
        and any("GATE-51_CD47_BELOW_50K_HARD_FLOOR" in v for v in ev_s2c["hard_violations"])
        and any("GATE-51_NO_WAIVER_VERDICT_WITH_SOFT_CLIFF_ACTIVE" in v for v in ev_s2c["hard_violations"])
        and any("GATE-51_NO_WAIVER_VERDICT_WITH_CD47_BELOW_200K" in v for v in ev_s2c["hard_violations"])
        and (not ev_s2d["shadow_bundle_consistent"])
        and any("GATE-51_INVERTED_PHAGOCYTOSIS_UPPER95_LT_MEAN" in v for v in ev_s2d["hard_violations"])
        and any("GATE-51_GOVERNED_WAIVER_DXS_VERIFIED_NOT_FALSE" in v for v in ev_s2d["hard_violations"])
        and any("GATE-51_GOVERNED_WAIVER_CROSS_LOT_SCOPE_MISMATCH" in v for v in ev_s2d["hard_violations"]),
        f"s2a={ev_s2a['shadow_status']}|s2b={ev_s2b['shadow_status']}|s2c={ev_s2c['shadow_status']}|s2d={ev_s2d['shadow_status']}",
    )

    # 21-26: Clean positive shadow bundles + order invariance for ALL 6 Open Track arms (IIP-0079 / DEC-161)
    open_arm_cases = [
        ("Open-S", "D-Open-v2", "R4-Open"),
        ("Open-N", "O-Null-v2", "R2-Open"),
        ("Open-C", "X-Open-v2", "R3P-Open"),
        ("Open-M", "ISLET1_OPEN_OHAPLO_V1", "R3P-Open"),
        ("O-miR-Open", "O-miR-Open", "4A-OpenV3"),
        ("Arm-Z-Open-EP", "Arm-Z-Open-EP", "4A-OpenV3"),
    ]
    for o_arm, o_pid, o_rt in open_arm_cases:
        o_lot = f"LOT-SHADOW-{o_arm}-001"
        o_req = compute_required_gates(topology, arm_code=o_arm, route_id=o_rt)["required_gates"]
        o_recs = [_mk_gate_receipt(g, o_lot, o_pid, route_id=o_rt) for g in o_req]
        ev_o = evaluate_release_bundle(
            {"lot_id": o_lot, "arm_code": o_arm, "product_id": o_pid, "route_id": o_rt, "bank_id": f"BANK-{o_pid[:12]}", "gate_receipts": o_recs},
            topology,
        )
        ev_o_rev = evaluate_release_bundle(
            {"lot_id": o_lot, "arm_code": o_arm, "product_id": o_pid, "route_id": o_rt, "bank_id": f"BANK-{o_pid[:12]}", "gate_receipts": list(reversed(o_recs))},
            topology,
        )
        _rec(
            f"21_open_arm_{o_arm}_clean_and_order_invariant",
            ev_o["shadow_bundle_consistent"] is True
            and ev_o["release_authorizing"] is False
            and ev_o["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
            and ev_o_rev["bundle_evaluation_sha256"] == ev_o["bundle_evaluation_sha256"],
            ev_o["shadow_status"],
        )

    # 21b. Dual-slot GATE-47 (GATE-47-FTO-2026 + GATE-47-4A-OPENV3) + MELD_ATG_THYMOGLOBULINE/GATE-30 order-invariant pass
    dual_lot = "LOT-SHADOW-OPEN-DUAL47-ATG"
    req_dual = compute_required_gates(
        topology, arm_code="Open-S", route_id="4A-OpenV3", optional_modules=["MELD_ATG_THYMOGLOBULINE"]
    )["required_gates"]
    dual_recs = [_mk_gate_receipt(g, dual_lot, "D-Open-v2", route_id="4A-OpenV3") for g in req_dual if g != "GATE-47"]
    dual_recs.append(_mk_gate_receipt("GATE-47", dual_lot, "D-Open-v2", gate_source="GATE-47-FTO-2026"))
    dual_recs.append(_mk_gate_receipt("GATE-47", dual_lot, "D-Open-v2", gate_source="GATE-47-4A-OPENV3"))
    xreact_result = _mk_xreact_fixture()
    xreact_digest = adapt_gate30_atg_xreact(xreact_result)["producer_output_sha256"]
    for r in dual_recs:
        if r["gate_id"] == "GATE-30":
            r["gate30_atg_xreact_result"] = xreact_result
            r["gate30_atg_xreact_sha256"] = xreact_digest
        if r["gate_id"] == "GATE-50":
            r["gate30_atg_xreact_sha256"] = xreact_digest
            r["thymoglobuline_meld_atg_active"] = True
            r["regimen_id"] = TRACK2_THYMOGLOBULINE_CANONICAL_REGIMEN_ID
            r["gate30_atg_xreact_passed"] = True
    ev_dual = evaluate_release_bundle(
        {
            "lot_id": dual_lot,
            "arm_code": "Open-S",
            "product_id": "D-Open-v2",
            "route_id": "4A-OpenV3",
            "optional_modules": ["MELD_ATG_THYMOGLOBULINE"],
            "bank_id": "BANK-D-Open-v2", "gate_receipts": dual_recs,
        },
        topology,
    )
    ev_dual_rev = evaluate_release_bundle(
        {
            "lot_id": dual_lot,
            "arm_code": "Open-S",
            "product_id": "D-Open-v2",
            "route_id": "4A-OpenV3",
            "optional_modules": ["MELD_ATG_THYMOGLOBULINE"],
            "bank_id": "BANK-D-Open-v2", "gate_receipts": list(reversed(dual_recs)),
        },
        topology,
    )
    _rec(
        "21b_open_arm_dual_slot_gate47_and_meld_atg_gate30_order_invariant",
        ev_dual["shadow_bundle_consistent"] is True
        and "GATE-47-FTO-2026" in ev_dual["per_gate_dispositions"]
        and "GATE-47-4A-OPENV3" in ev_dual["per_gate_dispositions"]
        and "GATE-30" in ev_dual["per_gate_dispositions"]
        and ev_dual_rev["bundle_evaluation_sha256"] == ev_dual["bundle_evaluation_sha256"],
        ev_dual["shadow_status"],
    )

    # 22. Track-2 firewalls: pre-G48-08 allo R4-Open rejected, Open-C Kyoto/CiRA licence required,
    #     GATE-49 Het-v2 rejected, GATE-46..50 scope promotion blocked, Track-1 <-> Track-2 isolation enforced.
    req_allo_r4 = compute_required_gates(topology, arm_code="Open-N", route_id="R4-Open")
    req_c_open = compute_required_gates(topology, arm_code="Open-C", route_id="R3P-Open")["required_gates"]
    c_nolic_recs = [_mk_gate_receipt(g, "LOT-C-NOLIC", "X-Open-v2") for g in req_c_open]
    for r in c_nolic_recs:
        if r["gate_id"] == "GATE-46":
            r["kyoto_cira_licence_executed"] = False
    ev_c_nolic = evaluate_release_bundle(
        {"lot_id": "LOT-C-NOLIC", "arm_code": "Open-C", "product_id": "X-Open-v2", "route_id": "R3P-Open", "bank_id": "BANK-X-Open-v2", "gate_receipts": c_nolic_recs},
        topology,
    )
    req_s_open = compute_required_gates(topology, arm_code="Open-S", route_id="R4-Open")["required_gates"]
    s_bad_recs = [_mk_gate_receipt(g, "LOT-S-BAD", "D-Open-v2") for g in req_s_open]
    for r in s_bad_recs:
        if r["gate_id"] == "GATE-49":
            r["governed_editor_id"] = "OpenFokI-Het-v2"
            r["authority_scope"] = "CLINICAL_LOT_RELEASE"
            r["release_authorizing"] = True
        elif r["gate_id"] == "GATE-50":
            r["pre_gate49_editor_lift_pp"] = 1.5
    s_bad_recs.append(_mk_gate_receipt("GATE-41", "LOT-S-BAD", "D-Open-v2"))
    ev_s_bad = evaluate_release_bundle(
        {"lot_id": "LOT-S-BAD", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_bad_recs},
        topology,
    )
    a_t2_recs = [_mk_gate_receipt(g, "LOT-A-T2", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
    a_t2_recs.append(_mk_gate_receipt("GATE-46", "LOT-A-T2", "ISLET1_DESIGN_A_V080_REF"))
    ev_a_t2 = evaluate_release_bundle(
        {"lot_id": "LOT-A-T2", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": a_t2_recs},
        topology,
    )
    _rec(
        "22_track2_firewalls_r4_hold_kyoto_hetv2_scope_and_track_isolation",
        any("ROUTE_NOT_ALLOWED_FOR_ARM" in v for v in req_allo_r4["violations"])
        and (not ev_c_nolic["shadow_bundle_consistent"])
        and any("KYOTO_CIRA_LICENCE" in v for v in ev_c_nolic["hard_violations"])
        and (not ev_s_bad["shadow_bundle_consistent"])
        and any("GATE-49_GOVERNED_EDITOR_NOT_OPENFOKI_HET_V1" in v for v in ev_s_bad["hard_violations"])
        and any("SCOPE_PROMOTION_BLOCKED" in v for v in ev_s_bad["hard_violations"])
        and any("GATE-50_PRE_GATE49_NONZERO_EDITOR_LIFT_BLOCKED" in v for v in ev_s_bad["hard_violations"])
        and any("FORBIDDEN_GATE_FOR_ARM_Open-S: GATE-41" in v for v in ev_s_bad["hard_violations"])
        and (not ev_a_t2["shadow_bundle_consistent"])
        and any("FORBIDDEN_GATE_FOR_ARM_A: GATE-46" in v for v in ev_a_t2["hard_violations"]),
    )

    # 23. GATE-52 (IIP-0081 / DEC-163 / GATE-46-ONULL): required on Open-N & Arm-Z-Open-EP,
    #     rejects tampered NK/phagocytosis/HLA/stratification receipts, and forbidden on Open-S & Reference Track.
    req_n_g52 = compute_required_gates(topology, arm_code="Open-N", route_id="R2-Open")["required_gates"]
    n_missing_g52_recs = [_mk_gate_receipt(g, "LOT-N-NO52", "O-Null-v2", route_id="R2-Open") for g in req_n_g52 if g != "GATE-52"]
    ev_n_no52 = evaluate_release_bundle(
        {"lot_id": "LOT-N-NO52", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": n_missing_g52_recs},
        topology,
    )
    n_sub_g52_recs = [_mk_gate_receipt(g, "LOT-N-SUB52", "O-Null-v2", route_id="R2-Open") for g in req_n_g52 if g != "GATE-52"]
    g52_sub_rec = _mk_gate_receipt("GATE-52", "LOT-N-SUB52", "O-Null-v2", gate_source="GATE-46-ONULL")
    g52_sub_rec.pop("gate_id")
    n_sub_g52_recs.append(g52_sub_rec)
    ev_n_sub52 = evaluate_release_bundle(
        {"lot_id": "LOT-N-SUB52", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": n_sub_g52_recs},
        topology,
    )
    n_bad_g52_recs = [_mk_gate_receipt(g, "LOT-N-BAD52", "O-Null-v2", route_id="R2-Open") for g in req_n_g52]
    for r in n_bad_g52_recs:
        if r["gate_id"] == "GATE-52":
            r["phagocytosis_nonwaivable"] = False
            r["nk_donors_verified"] = 4
            r["ifng_primed_nk_mean_lysis_pct"] = 22.0
            r["surface_hla_abc_pct"] = 4.5
            r["reportable_stratifications_complete"] = False
            r["fail_reasons"] = ["FAIL_INJECTED"]
            r["nk_cmv_pos_donors"] = 2
            r["nk_cmv_neg_donors"] = 2
            r["waiver_requested"] = "true"
            r["subgate_id"] = "GATE-46-DOPEN"
            r["live_odds_delta_pp"] = 5.0
            r["phagocytosis_same_plate_verified"] = False
            r["complement_serum_qualified"] = False
            r["complement_diagnostic_graded_hold"] = True
            r["complement_opsonized_phagocytosis_mean_pct"] = 18.0
            r["ifng_primed_cmv_pos_nk_mean_lysis_pct"] = 22.0
            r["resting_cmv_neg_nk_mean_lysis_pct"] = 17.5
            r.pop("gy043_auto_revoked", None)
    ev_n_bad52 = evaluate_release_bundle(
        {"lot_id": "LOT-N-BAD52", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": n_bad_g52_recs},
        topology,
    )
    n_cmv_bad52_recs = [_mk_gate_receipt(g, "LOT-N-CMV52", "O-Null-v2", route_id="R2-Open") for g in req_n_g52]
    for r in n_cmv_bad52_recs:
        if r["gate_id"] == "GATE-52":
            r["nk_donors_verified"] = 6
            r["nk_cmv_pos_donors"] = 2
            r["nk_cmv_neg_donors"] = 2
    ev_n_cmv52 = evaluate_release_bundle(
        {"lot_id": "LOT-N-CMV52", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": n_cmv_bad52_recs},
        topology,
    )
    n_cmv_prop52_recs = [_mk_gate_receipt(g, "LOT-N-PROP52", "O-Null-v2", route_id="R2-Open") for g in req_n_g52]
    for r in n_cmv_prop52_recs:
        if r["gate_id"] == "GATE-52":
            r["nk_donors_verified"] = 10
            r["nk_cmv_pos_donors"] = 3
            r["nk_cmv_neg_donors"] = 7
            r["ifng_primed_cmv_pos_nk_mean_lysis_pct"] = 14.0
            r["ifng_primed_cmv_neg_nk_mean_lysis_pct"] = 14.0
            r["ifng_primed_nk_mean_lysis_pct"] = 5.0
    ev_n_prop52 = evaluate_release_bundle(
        {"lot_id": "LOT-N-PROP52", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": n_cmv_prop52_recs},
        topology,
    )
    n_pos_bad52_recs = [_mk_gate_receipt(g, "LOT-N-POS52", "O-Null-v2", route_id="R2-Open") for g in req_n_g52]
    for r in n_pos_bad52_recs:
        if r["gate_id"] == "GATE-52":
            r["positive_control_nk_min_donor_lysis_pct"] = 15.0
            r["positive_control_nk_donors_verified"] = 5
            r["positive_control_nk_all_donors_competent"] = False
            r["positive_control_nk_lysis_pct"] = 95.0
            r["positive_control_target_type"] = "O-Null-v2"
    ev_n_pos52 = evaluate_release_bundle(
        {"lot_id": "LOT-N-POS52", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": n_pos_bad52_recs},
        topology,
    )
    n_pos_lowscalar52_recs = [_mk_gate_receipt(g, "LOT-N-POSLOW52", "O-Null-v2", route_id="R2-Open") for g in req_n_g52]
    for r in n_pos_lowscalar52_recs:
        if r["gate_id"] == "GATE-52":
            r["positive_control_nk_min_donor_lysis_pct"] = 55.0
            r["positive_control_nk_lysis_pct"] = 40.0
    ev_n_poslow52 = evaluate_release_bundle(
        {"lot_id": "LOT-N-POSLOW52", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": n_pos_lowscalar52_recs},
        topology,
    )
    s_forb_g52_recs = [_mk_gate_receipt(g, "LOT-S-FORB52", "D-Open-v2", route_id="R4-Open") for g in req_s_open]
    s_forb_g52_recs.append(_mk_gate_receipt("GATE-52", "LOT-S-FORB52", "D-Open-v2"))
    ev_s_forb52 = evaluate_release_bundle(
        {"lot_id": "LOT-S-FORB52", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_forb_g52_recs},
        topology,
    )
    _rec(
        "23_gate52_onull_innate_required_subgate_tamper_and_arm_firewall",
        ("GATE-52" in req_n_g52)
        and (not ev_n_no52["shadow_bundle_consistent"])
        and ("MISSING_REQUIRED_GATE: GATE-52" in ev_n_no52["hold_reasons"])
        and ev_n_sub52["shadow_bundle_consistent"]
        and (not ev_n_bad52["shadow_bundle_consistent"])
        and any("GATE-52_PHAGOCYTOSIS_NONWAIVABLE_NOT_TRUE" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_NK_DONORS_VERIFIED_BELOW_MINIMUM" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_IFNG_PRIMED_NK_MEAN_EXCEEDS_LIMIT_OR_INVALID" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_IFNG_PRIMED_CMV_POS_MEAN_EXCEEDS_LIMIT_OR_INVALID" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_RESTING_CMV_NEG_MEAN_EXCEEDS_LIMIT_OR_INVALID" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_RESIDUAL_SURFACE_HLA_ABC_PCT_NOT_B2M_NULL" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_REPORTABLE_STRATIFICATIONS_INCOMPLETE" in v for v in ev_n_bad52["hard_violations"])
        and any("CONTAINS_FAIL_REASONS" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_WAIVER_FORBIDDEN_OR_INVALID_TYPE" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_SPOOFED_OR_FOREIGN_SUBGATE_ID" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_NONZERO_OR_INVALID_LIVE_ODDS_DELTA" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_GY043_AUTO_REVOKED_NOT_FALSE" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_PHAGOCYTOSIS_PLATE_BINDING_NOT_VERIFIED" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_COMPLEMENT_SERUM_NOT_QUALIFIED" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_COMPLEMENT_DIAGNOSTIC_GRADED_HOLD_ACTIVE" in v for v in ev_n_bad52["hard_violations"])
        and any("GATE-52_COMPLEMENT_OPSONIZED_MEAN_EXCEEDS_GRADED_HOLD_OR_INVALID" in v for v in ev_n_bad52["hard_violations"])
        and (not ev_n_cmv52["shadow_bundle_consistent"])
        and any("GATE-52_NK_CMV_DONOR_SUM_MISMATCH" in v for v in ev_n_cmv52["hard_violations"])
        and any("GATE-52_NK_CMV_POS_DONORS_BELOW_MINIMUM" in v for v in ev_n_cmv52["hard_violations"])
        and (not ev_n_prop52["shadow_bundle_consistent"])
        and any("GATE-52_NK_CMV_POS_PROPORTION_BELOW_ONE_THIRD_FLOOR" in v for v in ev_n_prop52["hard_violations"])
        and any("GATE-52_IFNG_PRIMED_CMV_WEIGHTED_MEAN_MISMATCH" in v for v in ev_n_prop52["hard_violations"])
        and (not ev_n_pos52["shadow_bundle_consistent"])
        and any("GATE-52_POSITIVE_CONTROL_MIN_DONOR_BELOW_30PCT_OR_INVALID" in v for v in ev_n_pos52["hard_violations"])
        and any("GATE-52_POSITIVE_CONTROL_DONOR_COUNT_MISMATCH_OR_BELOW_MIN" in v for v in ev_n_pos52["hard_violations"])
        and any("GATE-52_POSITIVE_CONTROL_ALL_DONORS_NOT_COMPETENT" in v for v in ev_n_pos52["hard_violations"])
        and any("GATE-52_POSITIVE_CONTROL_SCALAR_EXCEEDS_MAX_FEASIBLE_MEAN" in v for v in ev_n_pos52["hard_violations"])
        and any("GATE-52_POSITIVE_CONTROL_TARGET_TYPE_INVALID" in v for v in ev_n_pos52["hard_violations"])
        and (not ev_n_poslow52["shadow_bundle_consistent"])
        and any("GATE-52_POSITIVE_CONTROL_SCALAR_BELOW_MIN_DONOR" in v for v in ev_n_poslow52["hard_violations"])
        and (not ev_s_forb52["shadow_bundle_consistent"])
        and any("FORBIDDEN_GATE_FOR_ARM_Open-S: GATE-52" in v for v in ev_s_forb52["hard_violations"]),
    )

    passed = sum(1 for r in results if r["passed"])
    return {
        "total": len(results),
        "passed": passed,
        "all_passed": passed == len(results),
        "results": results,
    }


def verify_topology_integrity(repo_root: Path = ROOT) -> dict[str, Any]:
    topo_path = repo_root / TOPOLOGY_REL
    topology = _load_json_strict(topo_path)
    _validate_strict_finite_json(topology, "topology")

    errors: list[str] = []
    _shadow_bank_policy(topology, errors)
    gov = topology["governance_mode"]
    inv = topology["release_wide_registry_invariants"]

    # 1. Shadow-mode governance pins
    if gov.get("mode") != "READ_ONLY_SHADOW_MODE" or gov.get("release_authorizing") is not False or gov.get("authority_scope") != "SHADOW_DIAGNOSTIC_ONLY":
        errors.append("Topology governance_mode must remain READ_ONLY_SHADOW_MODE / release_authorizing=False / SHADOW_DIAGNOSTIC_ONLY")
    if gov.get("live_odds_delta_pp") != 0.0:
        errors.append("live_odds_delta_pp must be 0.0")

    # 2. Frozen LIMS & Layer-1 Pareto SHA pins
    wc_path = repo_root / gov["wetlab_contract_path"]
    wc_sha = _sha256_file(wc_path) if wc_path.is_file() else ""
    if wc_sha != gov["wetlab_contract_sha256_pin"]:
        errors.append(f"wetlab_contract.py SHA mismatch: actual={wc_sha} expected={gov['wetlab_contract_sha256_pin']}")

    pareto_path = repo_root / PARETO_REL
    pareto_sha = _sha256_file(pareto_path) if pareto_path.is_file() else ""
    if pareto_sha != gov["pareto_json_sha256_pin"]:
        errors.append(f"Pareto JSON SHA mismatch: actual={pareto_sha} expected={gov['pareto_json_sha256_pin']}")

    # 3. Gate counts, disk existence, and bidirectional disk/inline-IIP coverage (IIP-0079 / DEC-161)
    gates = topology["gates"]
    companion_gates = [g for g in gates if g["gate_class"] == "STAGE0_COMPANION"]
    frozen_gates = [g for g in gates if g["gate_class"] == "FROZEN_CORE"]
    if len(companion_gates) != inv["stage0_companion_gate_count"]:
        errors.append(f"Companion gate count mismatch: {len(companion_gates)} != {inv['stage0_companion_gate_count']}")
    if len(frozen_gates) != inv["frozen_core_gate_count"]:
        errors.append(f"Frozen core gate count mismatch: {len(frozen_gates)} != {inv['frozen_core_gate_count']}")
    if len(gates) != inv["total_registered_gates"]:
        errors.append(f"Total registered gates count mismatch: {len(gates)} != {inv['total_registered_gates']}")

    for g in gates:
        for field in ("doc_path", "verifier_script", "wave_verifier_script", "side_contract_path"):
            rel = g.get(field)
            if rel is not None and not (repo_root / rel).is_file():
                errors.append(f"{g['gate_id']}: missing {field} on disk: {rel}")

    gate_cov_errors: list[str] = []
    docs_dir = repo_root / "docs"
    all_registered_gate_ids = {g["gate_id"] for g in gates}
    discovered_companion: dict[str, str] = {}
    if not docs_dir.is_dir():
        gate_cov_errors.append("Missing docs/ directory for bidirectional gate coverage check")
    else:
        for p in sorted(docs_dir.iterdir()):
            if not p.is_file() or p.suffix.lower() != ".md":
                continue
            pname_up = p.name.upper()
            if pname_up.startswith(("GATE-", "GATE_")):
                m = GATE_DOC_RE.match(p.name)
                if m is None:
                    gate_cov_errors.append(f"Unparseable or non-canonical docs/GATE*.md filename: {p.name}")
                    continue
                gid = m.group(1)
                rel = f"docs/{p.name}"
                if gid in discovered_companion:
                    gate_cov_errors.append(
                        f"Duplicate standalone docs/GATE-*.md for {gid}: {discovered_companion[gid]} vs {rel}"
                    )
                else:
                    discovered_companion[gid] = rel
            if pname_up.startswith(("IIP_", "IIP-")):
                txt = p.read_text(encoding="utf-8")
                for m in INLINE_IIP_GATE_RE.finditer(txt):
                    gid = m.group(1)
                    rel = f"docs/{p.name}"
                    if gid in discovered_companion and discovered_companion[gid] != rel:
                        gate_cov_errors.append(f"Conflicting gate doc paths for {gid}: {discovered_companion[gid]} vs {rel}")
                    else:
                        discovered_companion[gid] = rel
            if pname_up.startswith(("IIP", "DEC")) or p.name == "STAGE-0-EXECUTION-PLAYBOOK.md":
                txt = p.read_text(encoding="utf-8")
                for m in BROAD_GATE_HEADING_RE.finditer(txt):
                    hgid = m.group(1)
                    if hgid not in all_registered_gate_ids:
                        gate_cov_errors.append(
                            f"Heading in docs/{p.name} declares unregistered Stage-0 gate {hgid!r}"
                        )

    companion_by_id = {g["gate_id"]: g for g in companion_gates}
    missing_disk_gates = sorted(set(discovered_companion.keys()) - set(companion_by_id.keys()))
    extra_topo_gates = sorted(set(companion_by_id.keys()) - set(discovered_companion.keys()))
    if missing_disk_gates:
        gate_cov_errors.append(f"Declared companion gates on disk missing from topology: {missing_disk_gates}")
    if extra_topo_gates:
        gate_cov_errors.append(f"Registered STAGE0_COMPANION gates with no doc/inline protocol on disk: {extra_topo_gates}")
    for gid, expected_doc in sorted(discovered_companion.items()):
        if gid in companion_by_id and companion_by_id[gid]["doc_path"] != expected_doc:
            gate_cov_errors.append(
                f"{gid}: topology doc_path {companion_by_id[gid]['doc_path']!r} != discovered {expected_doc!r}"
            )
    errors.extend(gate_cov_errors)

    # 4. Acyclic DAG check
    dag = _check_dag_acyclicity(gates)
    if not dag["acyclic"]:
        errors.append(f"Gate topology DAG contains cycle: {dag['cycle_nodes']}")

    # 5. Bidirectional 12-arm parity against wave6_canonical_arm_manifest.json, blueprint_spec_registry.json, & ws7_open80_receipt.json
    arm_cov_errors: list[str] = []
    arm_manifest = _load_json_strict(repo_root / MANIFEST_REL)
    spec_reg = _load_json_strict(repo_root / SPEC_REGISTRY_REL)
    ws7_rcpt = _load_json_strict(repo_root / WS7_RECEIPT_REL)
    arm_matrix = topology["arm_applicability_matrix"]

    ref_track_blk = spec_reg["design_catalog"]["reference_track"]
    open_track_blk = spec_reg["design_catalog"]["open_track"]
    ref_list_keys = {k for k, v in ref_track_blk.items() if isinstance(v, list)}
    open_list_keys = {k for k, v in open_track_blk.items() if isinstance(v, list)}
    if ref_list_keys != {"core_3", "staged_3"}:
        arm_cov_errors.append(
            f"Unexpected list-valued arm catalog keys in blueprint_spec_registry reference_track: {sorted(ref_list_keys)}"
        )
    if open_list_keys != {"core_public_families", "track2_v2_staged_followons"}:
        arm_cov_errors.append(
            f"Unexpected list-valued arm catalog keys in blueprint_spec_registry open_track: {sorted(open_list_keys)}"
        )
    ref_entries = ref_track_blk["core_3"] + ref_track_blk["staged_3"]
    open_entries = open_track_blk["core_public_families"] + open_track_blk["track2_v2_staged_followons"]
    expected_ref_ids = {e["canonical_id"] for e in ref_entries}
    expected_open_ids = {e["canonical_id"] for e in open_entries}
    expected_all_ids = expected_ref_ids | expected_open_ids

    if set(arm_manifest["arms"].keys()) != expected_ref_ids:
        arm_cov_errors.append(
            f"wave6_canonical_arm_manifest arms {sorted(arm_manifest['arms'].keys())} != spec registry reference arms {sorted(expected_ref_ids)}"
        )
    if set(inv["canonical_arms"]) != expected_ref_ids or set(inv.get("reference_track_canonical_arms", [])) != expected_ref_ids:
        arm_cov_errors.append("Topology canonical_arms / reference_track_canonical_arms out of sync with Reference Track")
    if set(inv.get("open_track_canonical_arms", [])) != expected_open_ids:
        arm_cov_errors.append(
            f"Topology open_track_canonical_arms {inv.get('open_track_canonical_arms')} != {sorted(expected_open_ids)}"
        )
    if set(arm_matrix.keys()) != expected_all_ids or len(arm_matrix) != inv.get("all_published_arms_count"):
        arm_cov_errors.append(
            f"Topology arm_applicability_matrix keys {sorted(arm_matrix.keys())} != expected 12 blueprint arms {sorted(expected_all_ids)}"
        )

    for entry in ref_entries:
        arm_code = entry["canonical_id"]
        if arm_code not in arm_matrix or arm_code not in arm_manifest["arms"]:
            continue
        m_arm = arm_manifest["arms"][arm_code]
        t_arm = arm_matrix[arm_code]
        if t_arm.get("track") != "reference":
            arm_cov_errors.append(f"Reference arm {arm_code}: track must be 'reference'")
        if t_arm["product_id"] != m_arm["product_id"] or t_arm["product_id"] != entry["product_id"]:
            arm_cov_errors.append(f"Arm {arm_code} product_id mismatch: {t_arm['product_id']} != {m_arm['product_id']}")
        if t_arm["allowed_routes"] != m_arm["allowed_routes"] or t_arm["allowed_routes"] != entry["allowed_routes"]:
            arm_cov_errors.append(f"Arm {arm_code} allowed_routes mismatch: {t_arm['allowed_routes']} != {m_arm['allowed_routes']}")
        if t_arm.get("home_route") != m_arm.get("home_route") or t_arm.get("home_route") != entry.get("home_route"):
            arm_cov_errors.append(f"Arm {arm_code} home_route mismatch: {t_arm.get('home_route')} != {entry.get('home_route')}")
        missing_t2_forb = sorted(TRACK2_GATE_IDS - set(t_arm.get("forbidden_gates", [])))
        if missing_t2_forb:
            arm_cov_errors.append(f"Reference arm {arm_code} must forbid Track-2 gates: missing {missing_t2_forb}")
        if arm_code == "A":
            for flag in ("r4_eligible", "shield_eligible", "invvax_eligible", "cuff_v2_eligible", "exvivo_rest_eligible", "ins_l82i_eligible"):
                if m_arm.get(flag) is not False:
                    arm_cov_errors.append(f"Design A manifest flag {flag} must be False")

    ws7_5arm = ws7_rcpt["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"][
        "E3_Staged_5Arm_FollowOn_ZD"
    ]["arm_marginals"]
    expected_ws7_t2_ids = {e["track2_v2_arm_id"] for e in open_entries if e.get("track2_v2_arm_id") is not None}
    if set(ws7_5arm.keys()) != expected_ws7_t2_ids:
        arm_cov_errors.append(
            f"WS7 5-arm keys {sorted(ws7_5arm.keys())} != blueprint_spec_registry track2_v2_arm_ids {sorted(expected_ws7_t2_ids)}"
        )
    for entry in open_entries:
        arm_code = entry["canonical_id"]
        if arm_code not in arm_matrix:
            continue
        t_arm = arm_matrix[arm_code]
        if t_arm.get("track") != "open":
            arm_cov_errors.append(f"Open arm {arm_code}: track must be 'open'")
        if t_arm.get("tier") != entry.get("tier"):
            arm_cov_errors.append(f"Open arm {arm_code} tier mismatch: {t_arm.get('tier')} != {entry.get('tier')}")
        if t_arm["allowed_routes"] != entry["allowed_routes"]:
            arm_cov_errors.append(f"Open arm {arm_code} allowed_routes mismatch: {t_arm['allowed_routes']} != {entry['allowed_routes']}")
        if t_arm.get("home_route") != entry.get("home_route"):
            arm_cov_errors.append(f"Open arm {arm_code} home_route mismatch: {t_arm.get('home_route')} != {entry.get('home_route')}")
        t2_id = entry.get("track2_v2_arm_id")
        if t2_id is not None:
            if t_arm["product_id"] != t2_id:
                arm_cov_errors.append(f"Open arm {arm_code} product_id {t_arm['product_id']!r} != {t2_id!r}")
            if t2_id not in ws7_5arm:
                arm_cov_errors.append(f"Open arm {arm_code} track2_v2_arm_id {t2_id!r} missing from WS7 receipt")
            else:
                if t_arm["allowed_routes"] != list(ws7_5arm[t2_id]["routes"]):
                    arm_cov_errors.append(f"Open arm {arm_code} routes mismatch vs WS7 receipt")
                if t_arm.get("home_route") != str(ws7_5arm[t2_id]["home"]):
                    arm_cov_errors.append(f"Open arm {arm_code} home_route mismatch vs WS7 receipt")
        else:
            if arm_code == "Open-M":
                if t_arm["product_id"] != "ISLET1_OPEN_OHAPLO_V1":
                    arm_cov_errors.append(f"Open-M product_id must be 'ISLET1_OPEN_OHAPLO_V1', got {t_arm['product_id']!r}")
                missing_v2_forb = sorted({"GATE-47", "GATE-48", "GATE-49", "GATE-50"} - set(t_arm.get("forbidden_gates", [])))
                if missing_v2_forb:
                    arm_cov_errors.append(f"Open-M regional fallback must forbid Track 2 v2 gates {missing_v2_forb}")
        missing_t1_forb = sorted(TRACK2_OPEN_ARM_FORBIDDEN_TRACK1_GATES - set(t_arm.get("forbidden_gates", [])))
        if missing_t1_forb:
            arm_cov_errors.append(f"Open arm {arm_code} must forbid Track-1 commercial-IP gates: missing {missing_t1_forb}")
    errors.extend(arm_cov_errors)

    # 6. Exact release-wide Idea Graveyard totals
    gy = _load_json_strict(repo_root / GRAVEYARD_REL)
    n_grid = len(gy["graveyard_entries"])
    n_off = len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"])
    if n_grid != inv["graveyard_grid_entries_exact"]:
        errors.append(f"Graveyard grid entries mismatch: {n_grid} != {inv['graveyard_grid_entries_exact']}")
    if n_off != inv["graveyard_off_grid_guardrails_exact"]:
        errors.append(f"Graveyard off-grid guardrails mismatch: {n_off} != {inv['graveyard_off_grid_guardrails_exact']}")

    # 7. Provenance-linked comparator notes (IIP-0046, IIP-0054, etc.) & community IIP registry
    for note in topology["provenance_linked_comparator_notes"]:
        anc = repo_root / note["anchor_artifact"]
        if not anc.is_file():
            errors.append(f"Comparator note {note['iip_id']}: missing anchor {note['anchor_artifact']}")
        elif note.get("anchor_key"):
            anc_obj = _load_json_strict(anc)
            if note["anchor_key"] not in anc_obj:
                errors.append(f"Comparator note {note['iip_id']}: missing anchor_key {note['anchor_key']!r}")
        if note.get("test_suite") and not (repo_root / note["test_suite"]).is_file():
            errors.append(f"Comparator note {note['iip_id']}: missing test_suite {note['test_suite']}")

    reg = topology["community_iip_provenance_registry"]
    if len(reg["merged_iips"]) != reg["merged_count"] or len(set(reg["merged_iips"])) != reg["merged_count"]:
        errors.append("Community IIP merged registry count/uniqueness mismatch")
    declined_ids = [d["iip_id"] for d in reg["declined_iips"]]
    if len(declined_ids) != reg["declined_count"] or len(set(declined_ids)) != reg["declined_count"]:
        errors.append("Community IIP declined registry count/uniqueness mismatch")
    if set(declined_ids) & set(reg["merged_iips"]):
        errors.append("Community IIP merged and declined registries overlap")
    if set(declined_ids) != {"IIP-0013", "IIP-0014", "IIP-0052", "IIP-0053"}:
        errors.append(f"Community IIP declined_iips mismatch: {sorted(declined_ids)}")
    if topology["arm_applicability_matrix"]["B"]["route_conditional_gates"].get("R1") != []:
        errors.append("Arm B R1 route_conditional_gates must be [] (no CaO2)")

    # MEDIUM-01 + HIGH-14 + MEDIUM-06: Verify JSON <-> Python scope sync, GATE-38 provenance, Design-A firewall
    snr = topology.get("scope_non_promotion_rules", {})
    if set(snr.get("allowed_clinical_release_scopes", [])) != set(CLINICAL_RELEASE_SCOPES):
        errors.append("JSON allowed_clinical_release_scopes out of sync with Python CLINICAL_RELEASE_SCOPES")
    if set(snr.get("non_release_authorizing_scopes", [])) != set(NON_RELEASE_SCOPES):
        errors.append("JSON non_release_authorizing_scopes out of sync with Python NON_RELEASE_SCOPES")
    g38_meta = next((g for g in gates if g["gate_id"] == "GATE-38"), None)
    if g38_meta is None or g38_meta.get("wraps_or_supersedes") != []:
        errors.append("GATE-38 wraps_or_supersedes must be [] (Gate 0A ISR, NOT GATE-5 OQ-012)")
    arm_a_meta = topology["arm_applicability_matrix"]["A"]
    if "GY032_CHANNEL_C" not in arm_a_meta.get("forbidden_modules", []):
        errors.append("Arm A forbidden_modules must include GY032_CHANNEL_C")
    for fg in ("GATE-37", "GATE-42", "GATE-43"):
        if fg not in arm_a_meta.get("forbidden_gates", []):
            errors.append(f"Arm A forbidden_gates must include {fg}")
    for g in gates:
        if DEFAULT_GATE_SCOPES.get(g["gate_id"]) != g["authority_scope"]:
            errors.append(f"DEFAULT_GATE_SCOPES mismatch for {g['gate_id']}: {DEFAULT_GATE_SCOPES.get(g['gate_id'])!r} != {g['authority_scope']!r}")

    # HIGH-06: Bidirectional sub_gates <-> CANONICAL_SUBGATE_TO_GATE sync, blueprint_spec_registry freshness,
    # Track-2 JSON/Python invariants, arm_applicability_matrix integrity, and alias collision-freedom.
    json_subgate_map: dict[str, str] = {}
    for g in gates:
        gid = g["gate_id"]
        for sg in g.get("sub_gates", []):
            if sg in json_subgate_map:
                errors.append(f"Duplicate sub_gate {sg!r} declared across {json_subgate_map[sg]} and {gid}")
            else:
                json_subgate_map[sg] = gid
    if json_subgate_map != CANONICAL_SUBGATE_TO_GATE:
        errors.append(
            f"JSON sub_gates map out of sync with CANONICAL_SUBGATE_TO_GATE: "
            f"extra_json={sorted(set(json_subgate_map) - set(CANONICAL_SUBGATE_TO_GATE))}, "
            f"missing_json={sorted(set(CANONICAL_SUBGATE_TO_GATE) - set(json_subgate_map))}"
        )

    reg_counts = spec_reg.get("counts", {})
    if reg_counts.get("stage0_shadow_topology_gates_count") != len(gates):
        errors.append(
            f"blueprint_spec_registry stage0_shadow_topology_gates_count={reg_counts.get('stage0_shadow_topology_gates_count')!r} != {len(gates)}"
        )
    if reg_counts.get("stage0_shadow_topology_arms_count") != len(arm_matrix):
        errors.append(
            f"blueprint_spec_registry stage0_shadow_topology_arms_count={reg_counts.get('stage0_shadow_topology_arms_count')!r} != {len(arm_matrix)}"
        )
    if reg_counts.get("track2_governance_gates_added") != len(TRACK2_GATE_IDS):
        errors.append(
            f"blueprint_spec_registry track2_governance_gates_added={reg_counts.get('track2_governance_gates_added')!r} != {len(TRACK2_GATE_IDS)}"
        )
    actual_topo_sha = _sha256_file(topo_path)
    reg_topo_sha = spec_reg.get("source_sha256", {}).get(TOPOLOGY_REL)
    if reg_topo_sha != actual_topo_sha:
        errors.append(
            f"blueprint_spec_registry source_sha256[{TOPOLOGY_REL!r}] stale: {reg_topo_sha!r} != {actual_topo_sha!r}"
        )

    json_t2_inv = set(inv.get("track2_governance_gates", []))
    json_t2_gates = {g["gate_id"] for g in gates if g.get("track_scope") == "open_track"}
    if not (
        json_t2_inv
        == TRACK2_GATE_IDS
        == json_t2_gates
        == set(TRACK2_PASSING_VERDICTS_BY_GATE.keys())
        == set(TRACK2_DEFAULT_PASS_VERDICT.keys())
    ):
        errors.append("Track-2 governance gate sets out of sync across topology JSON and Python constants")
    for t2g in sorted(TRACK2_GATE_IDS):
        verdicts = TRACK2_PASSING_VERDICTS_BY_GATE[t2g]
        if not verdicts.issubset(PASSING_DECISIONS):
            errors.append(f"{t2g}: TRACK2_PASSING_VERDICTS_BY_GATE contains verdict missing from PASSING_DECISIONS")
        if TRACK2_DEFAULT_PASS_VERDICT[t2g] not in verdicts:
            errors.append(f"{t2g}: TRACK2_DEFAULT_PASS_VERDICT not in TRACK2_PASSING_VERDICTS_BY_GATE")
        if DEFAULT_GATE_SCOPES.get(t2g) not in NON_RELEASE_SCOPES:
            errors.append(f"{t2g}: authority_scope must remain strictly in NON_RELEASE_SCOPES")

    for arm_k, a_spec in sorted(arm_matrix.items()):
        req_b = set(a_spec.get("required_base_gates", []))
        forb_b = set(a_spec.get("forbidden_gates", []))
        if arm_k in ("Open-N", "Arm-Z-Open-EP"):
            if "GATE-52" not in req_b:
                errors.append(f"Cloak-free arm {arm_k} must require GATE-52 in required_base_gates")
        else:
            if "GATE-52" not in forb_b or "GATE-52" in req_b:
                errors.append(f"Non-cloak-free arm {arm_k} must forbid GATE-52 and not require it")

    # DEC-154 removes these options from current planning, including on Track 1.
    overlay = topology["historical_replay_overlay"]
    if (
        overlay.get("retired_by") != "DEC-154"
        or overlay.get("release_authorizing") is not False
        or set(overlay.get("allowed_arms", [])) != expected_ref_ids - {"A"}
        or overlay.get("module_gates") != {"INS_L82I": ["GATE-36"], "PIRFENIDONE_H4": ["GATE-40"]}
    ):
        errors.append("Historical replay overlay disagrees with DEC-154")
    legacy_ids = {g["gate_id"] for g in gates if g.get("legacy_only") is True}
    g40 = next((g for g in gates if g["gate_id"] == "GATE-40"), {})
    if (
        legacy_ids != {"GATE-33", "GATE-40"} or legacy_ids != set(inv["legacy_only_gates"])
        or g40.get("retired_by") != "DEC-154" or g40.get("forbidden_on_wave6_plus") is not True
    ):
        errors.append("Legacy gate registry must preserve DEC-136 and DEC-154 retirements")

    seen_arm_tokens_ci: dict[str, str] = {}
    for arm_k, a_spec in sorted(arm_matrix.items()):
        req_base = set(a_spec.get("required_base_gates", []))
        forb_set = set(a_spec.get("forbidden_gates", []))
        extra_v090 = set(a_spec.get("v090_candidate_extra_gates", []))
        allowed_rts = a_spec.get("allowed_routes", [])
        rcg = a_spec.get("route_conditional_gates", {})
        rcsg = a_spec.get("route_conditional_subgates", {})
        omg = a_spec.get("optional_module_gates", {})
        forb_mods = set(a_spec.get("forbidden_modules", []))
        if set(omg) & set(overlay["module_gates"]) or "GATE-40" not in forb_set:
            errors.append(f"Arm {arm_k} must exclude DEC-154 retirements from current plans")

        referenced_gates = set(req_base) | set(forb_set) | set(extra_v090)
        for gl in rcg.values():
            referenced_gates.update(gl)
        for gl in omg.values():
            referenced_gates.update(gl)
        unknown_refs = sorted(referenced_gates - all_registered_gate_ids)
        if unknown_refs:
            errors.append(f"Arm {arm_k} references unregistered gates: {unknown_refs}")
        if req_base & forb_set:
            errors.append(f"Arm {arm_k} overlaps required_base_gates and forbidden_gates: {sorted(req_base & forb_set)}")
        if extra_v090 & forb_set:
            errors.append(f"Arm {arm_k} overlaps v090_candidate_extra_gates and forbidden_gates: {sorted(extra_v090 & forb_set)}")
        if set(rcg.keys()) != set(allowed_rts):
            errors.append(f"Arm {arm_k} route_conditional_gates keys {sorted(rcg.keys())} != allowed_routes {sorted(allowed_rts)}")
        if a_spec.get("home_route") not in allowed_rts:
            errors.append(f"Arm {arm_k} home_route {a_spec.get('home_route')!r} not in allowed_routes {allowed_rts}")
        for rt_k, rt_gl in rcg.items():
            rt_set = set(rt_gl)
            if rt_set & forb_set:
                errors.append(f"Arm {arm_k} route {rt_k} conditional gates overlap forbidden_gates: {sorted(rt_set & forb_set)}")
            if rt_set & req_base:
                errors.append(f"Arm {arm_k} route {rt_k} conditional gates redundantly duplicate required_base_gates: {sorted(rt_set & req_base)}")
        for rt_k, sg_list in rcsg.items():
            if rt_k not in allowed_rts:
                errors.append(f"Arm {arm_k} route_conditional_subgates route {rt_k!r} not in allowed_routes")
            for sg in sg_list:
                if sg not in CANONICAL_SUBGATE_TO_GATE:
                    errors.append(f"Arm {arm_k} route_conditional_subgates references unknown sub-gate {sg!r}")
                else:
                    parent_g = CANONICAL_SUBGATE_TO_GATE[sg]
                    if parent_g in forb_set:
                        errors.append(
                            f"Arm {arm_k} route_conditional_subgates {sg!r} parent {parent_g!r} is in forbidden_gates"
                        )
                    if parent_g not in (req_base | set(rcg.get(rt_k, []))):
                        errors.append(
                            f"Arm {arm_k} route_conditional_subgates {sg!r} parent {parent_g!r} not in required_base_gates or route_conditional_gates[{rt_k!r}]"
                        )
        for mod_k, mod_gl in omg.items():
            if mod_k in forb_mods:
                errors.append(f"Arm {arm_k} optional module {mod_k!r} also in forbidden_modules")
            if set(mod_gl) & forb_set:
                errors.append(f"Arm {arm_k} optional module {mod_k!r} gates overlap forbidden_gates: {sorted(set(mod_gl) & forb_set)}")

        arm_tokens = [arm_k]
        if isinstance(a_spec.get("track2_v2_arm_id"), str) and a_spec["track2_v2_arm_id"]:
            arm_tokens.append(a_spec["track2_v2_arm_id"])
        arm_tokens.extend(a for a in a_spec.get("legacy_aliases", []) if isinstance(a, str) and a)
        for tok in arm_tokens:
            tok_ci = tok.upper()
            if tok_ci in seen_arm_tokens_ci and seen_arm_tokens_ci[tok_ci] != arm_k:
                errors.append(
                    f"Case-insensitive arm alias collision for {tok!r}: {seen_arm_tokens_ci[tok_ci]} vs {arm_k}"
                )
            else:
                seen_arm_tokens_ci[tok_ci] = arm_k

    # 8. Internal shadow-bundle self-tests
    self_tests = run_internal_self_tests(topology)
    if not self_tests["all_passed"]:
        failed_names = [r["test"] for r in self_tests["results"] if not r["passed"]]
        errors.append(f"Internal self-tests failed: {failed_names}")

    return {
        "schema_version": "stage0_master_gate_topology_verification_v0.9.1",
        "decision_id": "DEC-150",
        "latest_amendment_decision_id": str(topology.get("latest_amendment_decision_id", "DEC-163")),
        "mode": "READ_ONLY_SHADOW_MODE",
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "topology_path": TOPOLOGY_REL,
        "topology_sha256": _sha256_file(topo_path),
        "wetlab_contract_sha256": wc_sha,
        "pareto_json_sha256": pareto_sha,
        "stage0_companion_gates_verified": len(companion_gates),
        "frozen_core_gates_verified": len(frozen_gates),
        "reference_arms_verified": len(expected_ref_ids),
        "open_track_arms_verified": len(expected_open_ids),
        "total_arms_verified": len(arm_matrix),
        "bidirectional_gate_coverage_verified": len(gate_cov_errors) == 0,
        "bidirectional_arm_coverage_verified": len(arm_cov_errors) == 0,
        "graveyard_totals_verified": {"grid": n_grid, "off_grid": n_off, "total": n_grid + n_off},
        "dag_verification": dag,
        "self_tests_passed": self_tests["passed"],
        "self_tests_total": self_tests["total"],
        "self_tests_all_passed": self_tests["all_passed"],
        "errors": errors,
        "all_checks_passed": len(errors) == 0,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Read-Only Shadow-Mode Master Stage-0 Gate Topology Verifier (DEC-150)."
    )
    parser.add_argument("--repo-root", type=Path, default=ROOT, help="Repository root path")
    parser.add_argument("--check", action="store_true", help="Verify topology integrity and byte-exact receipt parity")
    parser.add_argument("--write-receipt", action="store_true", help="Write deterministic verification receipt JSON")
    parser.add_argument("--evaluate-release-bundle", type=Path, default=None, help="Evaluate a release bundle JSON in shadow mode")
    args = parser.parse_args(argv)

    repo_root = args.repo_root.resolve()
    if args.evaluate_release_bundle is not None:
        topology = _load_json_strict(repo_root / TOPOLOGY_REL)
        bundle = _load_json_strict(args.evaluate_release_bundle)
        out = evaluate_release_bundle(bundle, topology)
        print(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False))
        return 0 if out["shadow_bundle_consistent"] else 2

    receipt = verify_topology_integrity(repo_root)
    serialized = json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    receipt_path = repo_root / RECEIPT_REL

    if not receipt["all_checks_passed"]:
        print(json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False), file=sys.stderr)
        return 1

    if args.write_receipt:
        receipt_path.parent.mkdir(parents=True, exist_ok=True)
        receipt_path.write_text(serialized, encoding="utf-8")
        print(
            f"Wrote {RECEIPT_REL} | gates={receipt['stage0_companion_gates_verified']}+{receipt['frozen_core_gates_verified']} "
            f"| self_tests={receipt['self_tests_passed']}/{receipt['self_tests_total']} "
            f"| mode={receipt['mode']} | release_authorizing={receipt['release_authorizing']}"
        )
        return 0

    if args.check:
        if not receipt_path.is_file():
            print(f"FAIL: missing verification receipt {RECEIPT_REL}", file=sys.stderr)
            return 1
        existing = receipt_path.read_text(encoding="utf-8")
        if existing != serialized:
            print(f"FAIL: receipt drift detected in {RECEIPT_REL}", file=sys.stderr)
            return 1
        print(
            f"PASS: Master Stage-0 Gate Topology verified byte-exact "
            f"| gates={receipt['stage0_companion_gates_verified']}+{receipt['frozen_core_gates_verified']} "
            f"| self_tests={receipt['self_tests_passed']}/{receipt['self_tests_total']} "
            f"| mode={receipt['mode']} | release_authorizing={receipt['release_authorizing']}"
        )
        return 0

    print(serialized, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
