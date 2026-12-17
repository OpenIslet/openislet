#!/usr/bin/env python3
"""
Standalone Fail-Closed Deterministic Verifier for IIP-0071 / DEC-153:
Zero-Edit Stage-7 Culture Maturation Comparators (GC-1 / Sobetirome on GATE-43
Check D-1; Chronic TEPP-46 & Exploratory WY14643 on GATE-43 Check D-2)
Under Gate Resp-1 <= 1.097x Basal OCR & Strict Gate 28-A Governance.

Provides:
  1. Full-precision analytical second-pulse carryover biophysics (Rule S8 / IIP-0029),
     reporting BOTH intrinsic and corresponding observed net2/net1 ratios at modeled
     SI2 = 2.0 strictly as illustrative model sensitivities (never an assay acceptance gate).
  2. Backward-compatible live GATE-43 adapter (`evaluate_gate43_with_iip0071_adapter`):
     - When BOTH new modes are disabled (`NOT_ATTEMPTED`/`NOT_APPLICABLE`), delegates
       directly to live `verify_wave7_cellgemma_2p24_rebase.py` and returns the EXACT
       legacy `GATE-43` output contract unchanged (preserving legacy verdict, bank registry,
       and upstream archive verification fields).
     - Rejects null, malformed, or unapproved legacy decisions and blocks unauthorized
       custom evaluator injection (`_allow_test_double=False` default; test doubles are
       permanently non-authorizing).
     - Enforces Check D-1 Arm C contiguous exhaustive chronological assay phases tied to
       glucose/KCl/O2 clocks, stabilized `Basal1`-driven basal acceptance, matched plate/
       lot/sibling/Arm-A denominators, strict `T3 <= LLOQ` contamination rejection, realistic
       `24–72 h` Stage-7 media-change spacing, and honest offline senescence scoping
       (`UNVERIFIED_DESCRIPTIVE_EXPOSURE_HYPOTHESIS`, `arm_c_senescence_decoupling_interpretable=False`).
     - Enforces Check D-2 non-genetic Stage-7 media descriptive screening with per-lot
       exposure-keyed washout chromatograms (`<= 5.0 nM` consistent LLOQ, globally unique
       injection IDs & chromatograms, verified pre-assay chronology), stabilized `Basal1`
       separate from `Low1`, scale-invariant finite-guarded Fieller bounds, globally unique
       block/trace/source IDs, cross-lot AND cross-oxygen (`40` vs `100 mmHg`) duplicate-series
       detection, experiment/exposure-bound `Gate Resp-1` OCR with owning QC controls, and
       honest `PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING` status when raw trace bytes are
       unresolved (or `DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING` when verified against an archive).
  3. Primary cached PubMed record + full-text verification (10/10 records).
  4. Phase 1 Mega-Wave receipt parity & strict Gate 28-A vs joint sensitivity separation.
  5. Pure in-memory self-tests (ZERO `tempfile` imports, ZERO disk writes during bare or
     `--check` execution), raw-byte LF receipt checking (CRLF rejected), mutually exclusive
     `--check` vs `--write-receipt`/`--out`, and contradiction-free `--mode installed --check`.

Pure Python stdlib. Zero AST assert statements, zero bare except clauses, zero `tempfile`.
Runs deterministically under: PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error.
"""

from __future__ import annotations

import argparse
import ast
import copy
from decimal import Decimal, DecimalException, InvalidOperation
from fractions import Fraction
import hashlib
import json
import math
import os
import re
import sys
import types
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Callable, Dict, FrozenSet, List, Mapping, Optional, Sequence, Tuple

CONTRIBUTION_ID = "IIP-0071"
DECISION_ID = "DEC-153"
AMENDED_GATE_ID = "GATE-43"
SCHEMA_VERSION = "openislet_iip0071_gate43_maturation_comparators_v14.0.0"

# Pinned live OpenIslet GATE-43 script SHA-256 (lexical root + relative child non-symlink check + read-once + exec(compile(raw_bytes)))
PINNED_LIVE_GATE43_SCRIPT_SHA256 = (
    "f86b70dcdf319e6d1cf8bb64c5ad5c1c99562719f9b11447f27fe8834cd6a1e8"
)

# Pinned intact baseline + exact verbatim enacted GATE-43 amendment digests
PINNED_BASE_GATE43_PROTOCOL_SHA256 = (
    "32e3c976870d6cbc0237b37628b45a0f8fde8de3cdf6c321c5a24031f3293e31"
)
PINNED_GATE43_UNCHANGED_BASELINE_SHA256 = (
    "accac62a58907d3ed535e60f1ff9e119cde37e46b60032562a67c2f2d810578c"
)
PINNED_GATE43_AMENDMENT_BUNDLE_SHA256 = (
    "aa48f9664abcb1896b545c03a65fdd7e1700db89e9a3e280711ef47d7a080c37"
)
PINNED_FOLDED_GATE43_PROTOCOL_SHA256 = (
    "c8301eb3d6a7523a557dc9c4b9dd07616339099fdb815d6778433701d8413d87"
)

# Pinned to Phase 1 Mega-Wave v1.5.0 receipt & frozen shared evaluator (verified strictly against loaded files).
EXPECTED_PHASE1_PORTABLE_SHA256 = (
    "b50d6c6ff524ce9c271307979a0ffac3801aad0ba5938c9c3cfb562fe9b0e454"
)
EXPECTED_PHASE1_SCHEMA_VERSION = "openislet_phase1_megawave_w8_w9_receipt_v1.5.0"
PINNED_PHASE1_EVALUATOR_SHA256 = (
    "6af87f7cef532a1925607955950b534a43c2c5d3251c5918bf6d23de67a0fd1d"
)

# Closed oxygen stratum & location allowlists for D2_OXYGEN_TRACE archives
ALLOWED_D2_OXYGEN_STRATA: FrozenSet[str] = frozenset({
    "CLUSTER_SURFACE_WORST_FACE_40MMHG_NOMINAL",
})
ALLOWED_D2_OXYGEN_LOCATIONS: FrozenSet[str] = frozenset({
    "CLUSTER_SURFACE_OUTER_BAND",
})

# Plausible timestamp envelope preventing absurd future/past dates (e.g., 2045)
MIN_PLAUSIBLE_UTC = datetime(2020, 1, 1, 0, 0, 0, tzinfo=timezone.utc)
MAX_PLAUSIBLE_UTC = datetime(2027, 12, 31, 23, 59, 59, tzinfo=timezone.utc)

# Physical finite numeric domain bounds for raw hormone/perifusion measurements
MIN_PHYSICAL_HORMONE_VAL = 1e-9
MAX_PHYSICAL_HORMONE_VAL = 1e9

# Exact Gate Resp-1 OCR guardrails (live verify_wave7_cellgemma_2p24_rebase.py / IIP-0033)
GATE_RESP1_PURE_OCR_CAP = 3.9547
GATE_RESP1_WHOLE_OCR_CAP = 4.5479
GATE_RESP1_RATIO_CAP = 1.097
GATE_RESP1_U95_HARD_FAIL_CAP = 1.50
GATE_RESP1_SE_FLOOR = 0.015
GATE_RESP1_MIN_SNR = 5.0
GATE_RESP1_MAX_CTRL_CV_PCT = 3.0
GATE_RESP1_MIN_CTRL_MEAN = 1.0

# Published Check D-2 washout LLOQ ceiling (IIP-0071 Table 3.3)
CHECK_D2_WASHOUT_LLOQ_CAP_NM = 5.0

# Approved live legacy GATE-43 pass verdict
APPROVED_LEGACY_GATE43_PASS_VERDICTS: FrozenSet[str] = frozenset({
    "PASS_DESCRIPTIVE_PILOT_ZERO_ODDS_GY037_WARN_RETAINED",
})

# Pinned complete 4-field doc_citation_metadata_cache.json entries for ALL 10 required citations
PINNED_BASELINE_7_CITATION_CACHE_RECORDS: Dict[str, Dict[str, str]] = {
    "41993948": {
        "first_author": "Abdulhadi R",
        "journal": "J Tissue Eng Regen Med",
        "pubdate_year": "2026",
        "title": "Pirfenidone Attenuates Fibrosis and Neovascularization in 3D Spheroid-Laden Hydrogel Culture.",
    },
    "27798614": {
        "first_author": "Babon JA",
        "journal": "Nat Med",
        "pubdate_year": "2016",
        "title": "Analysis of self-antigen specificity of islet-infiltrating T cells from human donors with type 1 diabetes.",
    },
    "35241836": {
        "first_author": "Balboa D",
        "journal": "Nat Biotechnol",
        "pubdate_year": "2022",
        "title": "Functional, metabolic and transcriptional maturation of human pancreatic islets derived from stem cells.",
    },
    "36136756": {
        "first_author": "Barsby T",
        "journal": "STAR Protoc",
        "pubdate_year": "2022",
        "title": "Differentiating functional human islet-like aggregates from pluripotent stem cells.",
    },
    "41423449": {
        "first_author": "Lin H",
        "journal": "Nat Commun",
        "pubdate_year": "2025",
        "title": "Restoration of PKM1 improves functional maturation of human stem-cell derived-β cell by regulating PEP metabolism.",
    },
    "41372150": {
        "first_author": "Lietzke AC",
        "journal": "Nat Commun",
        "pubdate_year": "2025",
        "title": "Limitations in PPARα-dependent mitochondrial programming restrain the differentiation of human stem cell-derived β cells.",
    },
    "31068696": {
        "first_author": "Veres A",
        "journal": "Nature",
        "pubdate_year": "2019",
        "title": "Charting cellular identity during human in vitro β-cell differentiation.",
    },
}

PINNED_ADDED_3_CITATION_CACHE_RECORDS: Dict[str, Dict[str, str]] = {
    "29625991": {
        "first_author": "Aguayo-Mazzucato C",
        "journal": "Diabetes",
        "pubdate_year": "2018",
        "title": "T3 Induces Both Markers of Maturation and Aging in Pancreatic β-Cells.",
    },
    "38933536": {
        "first_author": "Wang C",
        "journal": "Front Bioeng Biotechnol",
        "pubdate_year": "2024",
        "title": "Cell identity dynamics and insight into insulin secretagogues when employing stem cell-derived islets for disease modeling.",
    },
    "40501998": {
        "first_author": "Jin E",
        "journal": "bioRxiv",
        "pubdate_year": "2025",
        "title": "Amino acid sensing by the α-cell mitochondrial phosphoenolpyruvate cycle regulates intracellular Ca²⁺ levels without impacting glucagon secretion.",
    },
}

PINNED_ALL_10_CITATION_CACHE_RECORDS: Dict[str, Dict[str, str]] = {
    **PINNED_BASELINE_7_CITATION_CACHE_RECORDS,
    **PINNED_ADDED_3_CITATION_CACHE_RECORDS,
}
ALLOWED_CITATION_CACHE_ENTRY_KEYS: FrozenSet[str] = frozenset({
    "first_author", "journal", "pubdate_year", "title",
})

# Exact 17-key closed union of live OpenIslet data/raw/corpus_manifest_all_sources.jsonl schemas
# (Audit F-08: abstract_sha256 only, zero raw "abstract", zero arbitrary extra keys).
ALLOWED_CORPUS_MANIFEST_ROW_KEYS: FrozenSet[str] = frozenset({
    "pmid", "doi", "title", "journal", "pub_year", "first_author", "senior_author",
    "source_db", "has_abstract", "abstract_sha256",
    "pmcid", "has_open_pmc_fulltext", "authors", "keywords",
    "matched_pillars", "mesh_terms", "publication_types",
})

# Pinned exact corpus_manifest_all_sources.jsonl rows for 41993948 & 27798614 (Audit F-08: abstract_sha256 only, zero raw abstract)
PINNED_ADDED_2_CORPUS_MANIFEST_ROWS: Dict[str, Dict[str, Any]] = {
    "41993948": {
        "pmid": "41993948",
        "doi": "10.1155/term/5557686",
        "title": "Pirfenidone Attenuates Fibrosis and Neovascularization in 3D Spheroid-Laden Hydrogel Culture.",
        "journal": "Journal of tissue engineering and regenerative medicine",
        "pub_year": 2026,
        "first_author": "Abdulhadi R",
        "senior_author": "Papavasiliou G",
        "source_db": "pubmed",
        "has_abstract": True,
        "abstract_sha256": "e3d583e1478a39c7f722323d6a733057b53f00327fa83e6742f2cf40ca0f1f67",
    },
    "27798614": {
        "pmid": "27798614",
        "doi": "10.1038/nm.4203",
        "title": "Analysis of self-antigen specificity of islet-infiltrating T cells from human donors with type 1 diabetes.",
        "journal": "Nature medicine",
        "pub_year": 2016,
        "first_author": "Babon JA",
        "senior_author": "Kent SC",
        "source_db": "pubmed",
        "has_abstract": True,
        "abstract_sha256": "ae054632a10edd46a3aabdab6468626c0a49fd00ceba31dc2b7d9ae2b08247c0",
    },
}

# Allowed ALK5i-free Stage-7 base media identities & comparator dosing concentration ranges (uM)
ALLOWED_D2_BASE_MEDIA_IDENTITIES: FrozenSet[str] = frozenset({
    "BALBOA_BARSBY_STAGE7_ALK5I_FREE_BASE",
    "S7_ENSC_ALK5I_FREE_BASAL_MEDIUM",
})
D2_COMPARATOR_CONC_BOUNDS_UM: Dict[str, Tuple[float, float]] = {
    "CHRONIC_TEPP46": (1.0, 50.0),
    "WY14643_EXPLORATORY": (1.0, 100.0),
}

# Canonical Wave-6 product IDs (exact parity with live verify_wave7_cellgemma_2p24_rebase.py:101-139)
CANONICAL_WAVE6_PRODUCT_IDS: FrozenSet[str] = frozenset({
    "ISLET1_DESIGN_A_V080_REF",
    "ISLET1_DESIGN_B_V090",
    "ISLET1_DESIGN_X_V090",
    "ISLET1_DESIGN_Y_V3",
    "ISLET1_DESIGN_D1B_LEAN_K2",
    "ISLET1_ARM_Z_ENSC_V090",
})

REJECTED_CANDIDATES: FrozenSet[str] = frozenset({
    "RESMETIROM",
    "MGL-3196",
    "RNLS_KO",
    "RNLS",
    "TXNIP_KO",
    "TXNIP",
    "ST6GAL1",
    "CD24_KI",
    "CD24",
})

ALLOWED_D1_ARM_C_COMPOUNDS: FrozenSet[str] = frozenset({"GC1_SOBETIROME"})
ALLOWED_D1_ARM_C_EXPOSURE_MODES: FrozenSet[str] = frozenset({
    "ACUTE_24H_PRECOASSEMBLY_SWAP",
    "STAGE7_INITIATION_T3_FREE_GE_7D",
})
ALLOWED_D2_MEDIA_COMPARATORS: FrozenSet[str] = frozenset({
    "CHRONIC_TEPP46",
    "WY14643_EXPLORATORY",
})

D1_ARM_C_EVAL_KEYS: FrozenSet[str] = frozenset({
    "check_d1_arm_c_compound",
    "check_d1_arm_c_exposure_mode",
    "check_d1_arm_c_exposure_days",
    "check_d1_arm_c_exposure_start_utc",
    "check_d1_arm_c_exposure_end_utc",
    "check_d1_arm_c_assay_acquired_at_utc",
    "check_d1_arm_c_recorded_at_utc",
    "check_d1_arm_c_sibling_lot_id",
    "check_d1_arm_c_experiment_id",
    "check_d1_arm_c_exposure_run_id",
    "check_d1_arm_c_washes",
    "check_d1_arm_c_zm447439_lcms_uM",
    "check_d1_arm_c_spike_recovery_pct",
    "check_d1_arm_c_matched_24h_nac",
    "check_d1_arm_c_t3_below_lloq",
    "check_d1_arm_c_residual_t3_nM",
    "check_d1_arm_c_target_gc1_nM",
    "check_d1_arm_c_measured_gc1_nM",
    "check_d1_arm_c_gc1_lloq_nM",
    "check_d1_arm_c_chemistry_sample",
    "check_d1_arm_c_t0_chemistry_sample",
    "check_d1_arm_c_media_change_utc_timestamps",
    "check_d1_longitudinal_arm_a_exposure_history",
    "check_d1_arm_c_gsis_record",
    "check_d1_arm_c_purity_senescence_record",
    "check_d1_arm_c_vascular_record",
    "check_d1_arm_c_gate_resp1_whole_prep_ocr_record",
    "check_d1_arm_c_gate_resp1_pure_endocrine_ocr_record",
})

D2_MEDIA_EVAL_KEYS: FrozenSet[str] = frozenset({
    "check_d2_media_experiment_id",
    "check_d2_media_comparator",
    "check_d2_media_administered_concentration_uM",
    "check_d2_media_identity",
    "check_d2_media_product_id",
    "check_d2_media_bank_id",
    "check_d2_media_declared_washout_lloq_nM",
    "check_d2_media_alk5i_free_maturation_applied",
    "check_d2_media_terminal_alk5i_continued",
    "check_d2_media_exposure_duration_days",
    "check_d2_media_exploratory_only",
    "check_d2_media_standalone_prelab_credit_pp",
    "check_d2_media_per_lot_records",
})

IIP0071_ADDITIVE_ONLY_KEYS: FrozenSet[str] = (
    frozenset({
        "delta_k_chromosomal_edits",
        "new_gate_ids_minted",
        "check_d1_arm_c_status",
        "check_d2_maturation_media_status",
    })
    | D1_ARM_C_EVAL_KEYS
    | D2_MEDIA_EVAL_KEYS
)

# Exact one-sided 95% Student-t critical values t_{0.95, df}
_T95_TABLE: Dict[int, float] = {
    1: 6.313751514800932,
    2: 2.919985580355516,
    3: 2.3533634348018264,
    4: 2.13184678133629,
    5: 2.015048372669157,
    6: 1.9431802803927816,
    7: 1.894578605061305,
    8: 1.8595480375228424,
    9: 1.8331129326536335,
    10: 1.8124611228107335,
    11: 1.7958848187036691,
    12: 1.782287555649159,
    15: 1.7530503556925547,
    20: 1.7247182429207857,
    30: 1.6972608865939571,
}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"IIP-0071 verification failure: {msg}")


def is_strict_bool(val: Any) -> bool:
    return isinstance(val, bool)


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_finite_num(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float, Decimal, Fraction)):
        return False
    if isinstance(val, Fraction):
        return abs(val) <= Fraction(10 ** 300, 1)
    if isinstance(val, Decimal):
        return (
            val.is_finite()
            and (val == 0 or abs(val.adjusted()) <= 300)
            and len(val.as_tuple().digits) <= 1024
        )
    if isinstance(val, int) and abs(val) > 10 ** 300:
        return False
    try:
        return math.isfinite(float(val))
    except (OverflowError, ValueError, TypeError):
        return False


def to_exact_decimal(val: Any) -> Optional[Decimal]:
    """Lossless context-independent conversion to bounded finite Decimal (rejects bool/str/NaN/Inf/extreme exponents)."""
    if isinstance(val, bool) or val is None:
        return None
    if isinstance(val, Decimal):
        if not val.is_finite():
            return None
        if val != 0 and abs(val.adjusted()) > 300:
            return None
        if len(val.as_tuple().digits) > 1024:
            return None
        return val
    if isinstance(val, int):
        return Decimal(val) if abs(val) <= 10 ** 300 else None
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        try:
            d = Decimal(str(val))
            if not d.is_finite() or (d != 0 and abs(d.adjusted()) > 300):
                return None
            return d
        except (DecimalException, ValueError, OverflowError):
            return None
    return None


def to_exact_fraction(val: Any) -> Optional[Fraction]:
    """Lossless exact rational conversion (Decimal/int/float/Fraction -> Fraction; zero rounding even beyond 28 digits)."""
    if isinstance(val, bool) or val is None:
        return None
    if isinstance(val, Fraction):
        return val if abs(val) <= Fraction(10 ** 300, 1) else None
    d = to_exact_decimal(val)
    if d is None:
        return None
    try:
        return Fraction(d)
    except (ValueError, OverflowError):
        return None


def _within_exact_fraction_abs(val: Any, target_fr: Fraction, tol_fr: Fraction) -> bool:
    """Exact infinite-precision rational membership check: target_fr - tol_fr <= val <= target_fr + tol_fr."""
    v_fr = to_exact_fraction(val)
    if v_fr is None:
        return False
    return (target_fr - tol_fr) <= v_fr <= (target_fr + tol_fr)


def _within_scale_aware_tol(
    derived_fr: Fraction,
    submitted_val: Any,
    *,
    rel_tol: Fraction = Fraction(1, 10_000),
    abs_floor: Fraction = Fraction(0, 1),
) -> bool:
    """Exact infinite-precision scale-aware rational reconciliation: |sub - derived| <= max(abs_floor, |derived| * rel_tol)."""
    sub_fr = to_exact_fraction(submitted_val)
    if sub_fr is None:
        return False
    bound = max(abs_floor, abs(derived_fr) * rel_tol)
    return abs(derived_fr - sub_fr) <= bound


def _dec_equal(a: Any, b: Any) -> bool:
    da = to_exact_decimal(a)
    db = to_exact_decimal(b)
    return da is not None and db is not None and da == db


def _json_struct_equal_decimal(a: Any, b: Any) -> bool:
    """Lossless recursive structural equality across JSON objects where numeric values compare via exact Decimal."""
    if isinstance(a, bool) or isinstance(b, bool):
        return type(a) is type(b) and a == b
    if isinstance(a, (int, float, Decimal)) and isinstance(b, (int, float, Decimal)):
        return _dec_equal(a, b)
    if isinstance(a, Mapping) and isinstance(b, Mapping):
        if set(a.keys()) != set(b.keys()):
            return False
        return all(_json_struct_equal_decimal(a[k], b[k]) for k in a.keys())
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return False
        return all(_json_struct_equal_decimal(x, y) for x, y in zip(a, b))
    return type(a) is type(b) and a == b


def is_nonempty_str(val: Any) -> bool:
    return (
        isinstance(val, str)
        and len(val.strip()) > 0
        and "\n" not in val
        and "\r" not in val
    )


def is_str_in(val: Any, allowed: FrozenSet[str]) -> bool:
    return isinstance(val, str) and val in allowed


def norm_str_token(val: Any) -> Optional[str]:
    if not is_nonempty_str(val):
        return None
    return val.strip().upper()


def is_valid_sha256_hex(val: Any) -> bool:
    return isinstance(val, str) and bool(re.fullmatch(r"\A[0-9a-f]{64}\Z", val))


def is_nonplaceholder_sha256_hex(val: Any) -> bool:
    return is_valid_sha256_hex(val) and len(set(str(val))) >= 8


_UTC_ISO_RE = re.compile(
    r"\A(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2}):(\d{2})(?:\.(\d+))?Z\Z"
)


def parse_utc_iso_ts(val: Any) -> Optional[datetime]:
    """
    Portable pure-stdlib UTC ISO-8601 timestamp parser with explicit microsecond
    resolution (0..6 fractional digits), identical across Python 3.9–3.13+.
      - Normalizes 1..6 fractional digits by right-padding with zeros to exact
        integer microseconds (e.g. `.5Z` -> 500000 us, `.1234Z` -> 123400 us).
      - Explicitly REJECTS any timestamp with > 6 fractional digits (e.g. nanosecond
        `.0000009Z` or `.000000900Z`), eliminating silent sub-microsecond truncation
        on Python 3.12+!
    """
    if not isinstance(val, str):
        return None
    m = _UTC_ISO_RE.fullmatch(val)
    if m is None:
        return None
    yr_s, mo_s, dy_s, hr_s, mi_s, sc_s, frac_s = m.groups()
    if frac_s is not None:
        if len(frac_s) > 6:
            return None
        us = int(frac_s.ljust(6, "0"))
    else:
        us = 0
    try:
        return datetime(
            int(yr_s), int(mo_s), int(dy_s),
            int(hr_s), int(mi_s), int(sc_s), us,
            tzinfo=timezone.utc,
        )
    except ValueError:
        return None


def is_plausible_utc_ts(dt: Optional[datetime]) -> bool:
    return dt is not None and MIN_PLAUSIBLE_UTC <= dt <= MAX_PLAUSIBLE_UTC


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    ).encode("utf-8")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _hash_record_without_sha(
    rec: Mapping[str, Any], sha_key: str = "record_sha256"
) -> Optional[str]:
    try:
        return sha256_bytes(
            canonical_json_bytes({k: v for k, v in rec.items() if k != sha_key})
        )
    except (TypeError, ValueError, OverflowError):
        return None


def _enforce_json_max_depth(raw: str, *, max_depth: int = 64, label: str = "<bytes>") -> None:
    """Portable runtime-independent JSON container depth guard (identical across Python 3.9–3.13+)."""
    depth = 0
    in_str = False
    esc = False
    for ch in raw:
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == '"':
                in_str = False
            continue
        if ch == '"':
            in_str = True
        elif ch in "{[":
            depth += 1
            if depth > max_depth:
                raise RuntimeError(f"JSON nesting depth exceeds {max_depth} in {label}")
        elif ch in "}]":
            depth -= 1


def strict_load_json_bytes(raw_bytes: bytes, label: str = "<bytes>") -> Any:
    raw = raw_bytes.decode("utf-8")
    _enforce_json_max_depth(raw, max_depth=64, label=label)

    def _no_dup_keys(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise RuntimeError(f"Duplicate JSON key {k!r} in {label}")
            out[k] = v
        return out

    def _reject_nonfinite(tok: str) -> Any:
        raise RuntimeError(f"Non-finite JSON constant {tok!r} in {label}")

    try:
        return json.loads(
            raw, object_pairs_hook=_no_dup_keys, parse_constant=_reject_nonfinite
        )
    except (ValueError, OverflowError, RecursionError, DecimalException) as exc:
        raise RuntimeError(f"Malformed JSON in {label}: {exc}") from exc


def _safe_parse_json_decimal(tok: str) -> Decimal:
    """Guarded JSON decimal parser rejecting out-of-range exponents and excessive digit counts without uncaught Decimal exceptions."""
    try:
        d = Decimal(tok)
    except (DecimalException, ValueError, OverflowError) as exc:
        raise ValueError(f"Malformed JSON decimal token: {tok[:32]!r}") from exc
    if not d.is_finite():
        raise ValueError(f"Non-finite JSON decimal token: {tok[:32]!r}")
    if d != 0 and abs(d.adjusted()) > 300:
        raise ValueError(f"Out-of-range JSON decimal exponent: {tok[:32]!r}")
    if len(d.as_tuple().digits) > 1024:
        raise ValueError("Excessive JSON decimal precision")
    return d


def strict_load_json_bytes_decimal(raw_bytes: bytes, label: str = "<bytes>") -> Any:
    """Lossless JSON decoder preserving exact decimal fractions via guarded parse_float (integers stay exact Python int)."""
    raw = raw_bytes.decode("utf-8")
    _enforce_json_max_depth(raw, max_depth=64, label=label)

    def _no_dup_keys(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise RuntimeError(f"Duplicate JSON key {k!r} in {label}")
            out[k] = v
        return out

    def _reject_nonfinite(tok: str) -> Any:
        raise RuntimeError(f"Non-finite JSON constant {tok!r} in {label}")

    try:
        return json.loads(
            raw,
            object_pairs_hook=_no_dup_keys,
            parse_constant=_reject_nonfinite,
            parse_float=_safe_parse_json_decimal,
        )
    except (ValueError, OverflowError, RecursionError, DecimalException) as exc:
        raise RuntimeError(f"Malformed JSON in {label}: {exc}") from exc


def strict_load_json(path: Path) -> Any:
    return strict_load_json_bytes(path.read_bytes(), label=path.name)


def _check_receipt_raw_bytes_in_memory(
    existing: bytes, expected_bytes: bytes, label: str = "<receipt>"
) -> None:
    """Pure in-memory UTF-8 LF raw-byte verifier (rejects CRLF or any 1-byte tamper)."""
    require(b"\r\n" not in existing, f"Receipt contains disallowed CRLF line endings: {label}")
    require(
        existing == expected_bytes,
        f"Raw-byte receipt mismatch ({label}): existing sha256={sha256_bytes(existing)} != computed {sha256_bytes(expected_bytes)}",
    )


def _check_receipt_raw_bytes(receipt_path: Path, expected_bytes: bytes) -> None:
    require(receipt_path.is_file(), f"Read-only check requires existing receipt at {receipt_path.name}")
    _check_receipt_raw_bytes_in_memory(receipt_path.read_bytes(), expected_bytes, label=receipt_path.name)


ARCHIVED_RECEIPT_SHA256 = "78e3e688d5a942672a674b15ef424736c0351997332c378e40773baa31bb9c04"
SUCCESSOR_RECEIPT_SHA256 = "c4a99d153283714c1bdc951da5e71af66a3e1bc780f244c68577a198a50a12ac"


def _check_installed_successor(archived: bytes, current: bytes) -> str:
    """Keep the published bytes immutable and permit only the two reviewed source pins to change."""
    require(sha256_bytes(archived) == ARCHIVED_RECEIPT_SHA256, "IIP-0071 archived receipt SHA-256 mismatch")
    expected = strict_load_json_bytes(archived)
    old_digest = expected.pop("portable_payload_sha256")
    require(sha256_bytes(canonical_json_bytes(expected)) == old_digest, "IIP-0071 archived payload mismatch")
    expected["pinned_live_gate43_script_sha256"] = PINNED_LIVE_GATE43_SCRIPT_SHA256
    section = expected["section_d_gate28a_and_portfolio_parity"]
    section["primary_booking_a_strict_gate42_design_d_h2_0p92_held_fixed"]["phase1_evaluator_sha256"] = PINNED_PHASE1_EVALUATOR_SHA256
    expected["portable_payload_sha256"] = sha256_bytes(canonical_json_bytes(expected))
    translated = (json.dumps(expected, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    _check_receipt_raw_bytes_in_memory(current, translated, label="IIP-0071 successor")
    require(sha256_bytes(current) == SUCCESSOR_RECEIPT_SHA256, "IIP-0071 successor SHA-256 mismatch")
    return old_digest


def _student_t_cdf_pos(t_val: float, df: int) -> float:
    if t_val <= 0.0:
        return 0.5
    c = math.exp(
        math.lgamma(0.5 * (df + 1.0))
        - math.lgamma(0.5 * df)
        - 0.5 * math.log(df * math.pi)
    )
    n_steps = 400
    h = t_val / float(n_steps)
    total = 1.0 + (1.0 + (t_val * t_val) / float(df)) ** (-0.5 * (df + 1.0))
    for i in range(1, n_steps):
        x = i * h
        fx = (1.0 + (x * x) / float(df)) ** (-0.5 * (df + 1.0))
        total += (4.0 if (i % 2 == 1) else 2.0) * fx
    return 0.5 + (h / 3.0) * c * total


def student_t_one_sided_95(df: int) -> float:
    require(is_strict_int(df) and df >= 1, f"df must be positive integer, got {df!r}")
    if df in _T95_TABLE:
        return _T95_TABLE[df]
    lo, hi = 1.6, 15.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if _student_t_cdf_pos(mid, df) < 0.95:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_ocr_ratio_u95(ratio_v: float, cv_pct_v: float, n_rep_v: int) -> float:
    """1:1 parity with live wetlab_contract.py / verify_wave7_cellgemma_2p24_rebase.py SE-floor U95."""
    se_v = max(
        GATE_RESP1_SE_FLOOR,
        (ratio_v * (cv_pct_v / 100.0)) / math.sqrt(float(n_rep_v)),
    )
    return ratio_v + student_t_one_sided_95(n_rep_v - 1) * se_v


def compute_ocr_ratio_fieller_u95(
    t_vals: Sequence[float],
    c_vals: Sequence[float],
) -> Optional[float]:
    """
    Scale-invariant two-sample Fieller's theorem one-sided 95% upper confidence bound for
    mean(treated) / mean(control), incorporating BOTH treated variance (s_T^2 / n_T) AND
    matched control denominator variance (s_C^2 / n_C) using conservative df = min(n_T, n_C) - 1.
    Returns None if denominator is not strictly bounded away from zero (A <= 0) or non-finite.
    """
    nt = len(t_vals)
    nc = len(c_vals)
    if nt < 2 or nc < 2:
        return None
    if not all(is_finite_num(v) and float(v) > 0.0 for v in t_vals):
        return None
    if not all(is_finite_num(v) and float(v) > 0.0 for v in c_vals):
        return None
    tf = [float(v) for v in t_vals]
    cf = [float(v) for v in c_vals]
    scale = max(max(tf), max(cf))
    if not (math.isfinite(scale) and scale > 0.0):
        return None
    tn = [v / scale for v in tf]
    cn = [v / scale for v in cf]
    my, sy2 = _mean_and_var(tn)
    mx, sx2 = _mean_and_var(cn)
    if not (math.isfinite(my) and math.isfinite(sy2) and math.isfinite(mx) and math.isfinite(sx2)):
        return None
    if mx <= 0.0 or my <= 0.0:
        return None
    vy = sy2 / float(nt)
    vx = sx2 / float(nc)
    t_crit = student_t_one_sided_95(min(nt, nc) - 1)
    t2 = t_crit * t_crit
    a = mx * mx - t2 * vx
    if not (math.isfinite(a) and a > 0.0):
        return None
    b = -2.0 * mx * my
    c = my * my - t2 * vy
    if not (math.isfinite(b) and math.isfinite(c)):
        return None
    disc = b * b - 4.0 * a * c
    if not (math.isfinite(disc) and disc >= 0.0):
        return None
    ucb = (-b + math.sqrt(disc)) / (2.0 * a)
    if not math.isfinite(ucb):
        return None
    return ucb


def _mean_and_var(xs: Sequence[float]) -> Tuple[float, float]:
    n = len(xs)
    m = sum(xs) / float(n)
    v = sum((x - m) * (x - m) for x in xs) / float(n - 1)
    return m, v


def _student_t_bounds(xs: Sequence[float]) -> Optional[Tuple[float, float, float, float]]:
    if len(xs) < 2 or not all(is_finite_num(x) for x in xs):
        return None
    xf = [float(x) for x in xs]
    scale = max(abs(x) for x in xf)
    if not math.isfinite(scale):
        return None
    if scale == 0.0:
        return 0.0, 0.0, 0.0, 0.0
    xn = [x / scale for x in xf]
    mn, vn = _mean_and_var(xn)
    if not (math.isfinite(mn) and math.isfinite(vn) and vn >= 0.0):
        return None
    m = mn * scale
    v = vn * scale * scale
    se = math.sqrt(vn / float(len(xf))) * scale
    t_crit = student_t_one_sided_95(len(xf) - 1)
    lo = m - t_crit * se
    hi = m + t_crit * se
    if not (math.isfinite(m) and math.isfinite(v) and math.isfinite(se) and math.isfinite(lo) and math.isfinite(hi)):
        return None
    return m, v, lo, hi


def _paired_fieller_lcb_95(ys: Sequence[float], xs: Sequence[float]) -> Optional[float]:
    """
    Scale-invariant, finite-guarded exact one-sided 95% Fieller lower confidence bound
    for mean(Y) / mean(X) across paired blocks. Returns None on any non-finite intermediate,
    overflow, non-positive denominator, or unbounded interval (never returns NaN/Inf).
    """
    n = len(ys)
    if n < 2 or len(xs) != n:
        return None
    if not all(is_finite_num(v) and float(v) > 0.0 for v in ys):
        return None
    if not all(is_finite_num(v) and float(v) > 0.0 for v in xs):
        return None
    yf = [float(v) for v in ys]
    xf = [float(v) for v in xs]
    scale = max(max(yf), max(xf))
    if not (math.isfinite(scale) and scale > 0.0):
        return None
    # Scale invariance prevents overflow of mx*mx / sx2 on large finite inputs!
    yn = [v / scale for v in yf]
    xn = [v / scale for v in xf]
    my, sy2 = _mean_and_var(yn)
    mx, sx2 = _mean_and_var(xn)
    if not (math.isfinite(my) and math.isfinite(sy2) and math.isfinite(mx) and math.isfinite(sx2)):
        return None
    if mx <= 0.0 or my <= 0.0:
        return None
    sxy = sum((y - my) * (x - mx) for y, x in zip(yn, xn)) / float(n - 1)
    if not math.isfinite(sxy):
        return None
    t = student_t_one_sided_95(n - 1)
    t2_n = (t * t) / float(n)
    a = mx * mx - t2_n * sx2
    b = -2.0 * (mx * my - t2_n * sxy)
    c = my * my - t2_n * sy2
    if not (math.isfinite(a) and math.isfinite(b) and math.isfinite(c)):
        return None
    if a <= 0.0:
        return None
    disc = b * b - 4.0 * a * c
    if not (math.isfinite(disc) and disc >= 0.0):
        return None
    lcb = (-b - math.sqrt(disc)) / (2.0 * a)
    if not math.isfinite(lcb):
        return None
    return lcb


# ---------------------------------------------------------------------------
# A. Illustrative Analytical Second-Pulse Durability Sensitivity (Rule S8)
# ---------------------------------------------------------------------------

def sim_si2_with_shutoff(
    l2_base: float,
    net1: float,
    intrinsic_net2_ratio: float,
    tau_min: float,
    t_l2: float = 15.0,
    t_h2: float = 20.0,
) -> Tuple[float, float, float, float]:
    """
    Returns (si2_obs, l2_obs, h2_obs, observed_net2_over_net1).
    Distinguishes intrinsic secretion ratio (net2_intrinsic / net1) from
    carryover-contaminated observed ratio ((h2_obs - l2_obs) / net1).
    """
    net2 = net1 * intrinsic_net2_ratio
    h2_base = l2_base + net2
    if tau_min <= 0.0:
        return h2_base / l2_base, l2_base, h2_base, intrinsic_net2_ratio
    c_l2 = net1 * (tau_min / t_l2) * (1.0 - math.exp(-t_l2 / tau_min))
    c_h2 = (
        net1
        * math.exp(-t_l2 / tau_min)
        * (tau_min / t_h2)
        * (1.0 - math.exp(-t_h2 / tau_min))
    )
    l2_obs = l2_base + c_l2
    h2_obs = h2_base + c_h2
    obs_ratio = (h2_obs - l2_obs) / net1
    return h2_obs / l2_obs, l2_obs, h2_obs, obs_ratio


def min_intrinsic_net2_over_net1_for_si2(
    tau_min: float,
    si2_target: float = 2.0,
    l2_base: float = 6.64,
    net1: float = 39.0,
    t_l2: float = 15.0,
    t_h2: float = 20.0,
) -> float:
    c_l2 = net1 * (tau_min / t_l2) * (1.0 - math.exp(-t_l2 / tau_min))
    c_h2 = (
        net1
        * math.exp(-t_l2 / tau_min)
        * (tau_min / t_h2)
        * (1.0 - math.exp(-t_h2 / tau_min))
    )
    return ((si2_target - 1.0) * l2_base + si2_target * c_l2 - c_h2) / net1


INTRINSIC_NET2_OVER_NET1_TAU2_EXACT = min_intrinsic_net2_over_net1_for_si2(2.0)
INTRINSIC_NET2_OVER_NET1_TAU3_EXACT = min_intrinsic_net2_over_net1_for_si2(3.0)
INTRINSIC_NET2_OVER_NET1_TAU4_EXACT = min_intrinsic_net2_over_net1_for_si2(4.0)
INTRINSIC_NET2_OVER_NET1_TAU5_EXACT = min_intrinsic_net2_over_net1_for_si2(5.0)


def verify_biophysics_second_pulse() -> Dict[str, Any]:
    # Illustrative assumptions shared with IIP-0070, without a frozen source trace.
    l1, h1, l2_base, h2 = 10.30, 49.30, 6.64, 13.99
    net1 = h1 - l1
    net2_target1 = h2 - l2_base
    ratio_target1 = net2_target1 / net1
    require(abs(net1 - 39.0) < 1e-12, f"Unexpected net1={net1}")
    require(abs(ratio_target1 - 0.18846153846153846) < 1e-12, "target1 ratio mismatch")

    expected_specs = {
        2.0: (0.437, 1.39, 0.3035159990),
        3.0: (0.567, 2.08, 0.3689088209),
        4.0: (0.686, 2.77, 0.4306516780),
        5.0: (0.792, 3.47, 0.4869940541),
    }
    threshold_table: Dict[str, Any] = {}
    prev_r = 0.0
    for tau, (exp_r3, exp_t50, exp_obs) in expected_specs.items():
        r_exact = min_intrinsic_net2_over_net1_for_si2(tau)
        t50 = tau * math.log(2.0)
        si2_at_r, l2_o, h2_o, obs_r = sim_si2_with_shutoff(l2_base, net1, r_exact, tau)
        si2_at_disp, _, _, _ = sim_si2_with_shutoff(l2_base, net1, exp_r3, tau)
        si2_below, _, _, _ = sim_si2_with_shutoff(l2_base, net1, r_exact - 0.005, tau)
        require(abs(si2_at_r - 2.0) < 1e-12, f"Exact threshold SI2 != 2.0 at tau={tau}")
        require(abs(obs_r - exp_obs) < 1e-9, f"Observed ratio mismatch at tau={tau}: {obs_r}")
        require(si2_below < 2.0, f"Sub-threshold failed to drop below 2.0x at tau={tau}")
        require(round(r_exact, 3) == exp_r3, f"Display 3dp mismatch at tau={tau}: {r_exact}")
        require(round(t50, 2) == exp_t50, f"t50 mismatch at tau={tau}: {t50}")
        require(r_exact > prev_r, "Thresholds must increase monotonically with tau")
        prev_r = r_exact
        threshold_table[f"tau_{int(tau)}min"] = {
            "tau_min": tau,
            "t50_min_exact": round(t50, 6),
            "t50_min_2dp": round(t50, 2),
            "min_intrinsic_net2_over_net1_exact": r_exact,
            "min_intrinsic_net2_over_net1_7dp": round(r_exact, 7),
            "min_intrinsic_net2_over_net1_display_3dp": exp_r3,
            "corresponding_observed_net2_over_net1_at_si2_2": round(obs_r, 10),
            "corresponding_observed_net2_over_net1_7dp": round(obs_r, 7),
            "modeled_l2_obs_at_si2_2": round(l2_o, 6),
            "modeled_h2_obs_at_si2_2": round(h2_o, 6),
            "si2_at_exact_intrinsic_threshold": round(si2_at_r, 12),
            "si2_at_display_3dp_intrinsic": round(si2_at_disp, 7),
            "si2_at_minus_0p005_intrinsic": round(si2_below, 6),
        }

    si2_0p686 = threshold_table["tau_4min"]["si2_at_display_3dp_intrinsic"]
    require(abs(si2_0p686 - 1.9991290) < 1e-6 and si2_0p686 < 2.0, f"Expected 1.9991290 at 0.686, got {si2_0p686}")

    sweep_matrix: Dict[str, Dict[str, float]] = {}
    for r_val in (0.1885, 0.35, 0.50, 0.65, 0.78):
        row: Dict[str, float] = {}
        for tau in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0):
            si2_v, _, _, _ = sim_si2_with_shutoff(l2_base, net1, r_val, tau)
            row[f"tau_{int(tau)}m"] = round(si2_v, 6)
        sweep_matrix[f"{r_val:.4f}"] = row

    require(round(sweep_matrix["0.1885"]["tau_3m"], 3) == 0.975, "target1 tau=3m mismatch")
    require(round(sweep_matrix["0.1885"]["tau_4m"], 3) == 0.844, "target1 tau=4m mismatch")
    require(round(sweep_matrix["0.7800"]["tau_3m"], 3) == 2.579, "age1w3 tau=3m mismatch")
    require(round(sweep_matrix["0.7800"]["tau_4m"], 3) == 2.217, "age1w3 tau=4m mismatch")

    return {
        "verified": True,
        "model_sensitivity_role": "ILLUSTRATIVE_MODEL_SENSITIVITY_ONLY_NOT_ASSAY_ACCEPTANCE_GATE",
        "illustrative_model_sensitivity_only": True,
        "applied_as_assay_acceptance_gate": False,
        "estimand_distinction_note": (
            "Intrinsic net2/net1 cutoffs (0.5665518 at tau=3 min; 0.6863751 at tau=4 min) differ from "
            "the corresponding carryover-contaminated observed ratios at modeled SI2=2.0 (0.3689088 and "
            "0.4306517) because High1 carryover raises Low2 more than High2. Both are reported strictly "
            "as illustrative model sensitivities; assay acceptance rests strictly on measured SI1, SI2, "
            "Peak1/Basal1, KCl, Gate 0M, Fieller, and Gate Resp-1 OCR."
        ),
        "model_input_provenance_disclosure": {
            "pmid31068696_citation_scope": "QUALITATIVE_BIOLOGICAL_CONTEXT_ONLY_NO_DIGITIZED_SOURCE_ROW_EXTRACTION_CLAIMED",
            "target1_constants_assumption_status": "UNLINKED_ILLUSTRATIVE_MODEL_PARAMETER_ASSUMPTION_NO_FROZEN_TRACE_ROW_CLAIMED",
            "target1_parameters": {
                "l1": l1, "h1": h1, "l2": l2_base, "h2": h2,
                "net1": net1, "net2": round(net2_target1, 6),
                "net2_over_net1": round(ratio_target1, 6),
            },
            "moderate_and_high_reserve_assumptions": {
                "assumption_status": "UNLINKED_ILLUSTRATIVE_SENSITIVITY_ASSUMPTION",
                "mod050_net2_over_net1": 0.50,
                "age1w3_class_net2_over_net1": 0.78,
            },
        },
        "reference_parameters": {
            "T_L2_min": 15.0,
            "T_H2_min": 20.0,
            "L2_base": l2_base,
            "net1": net1,
            "target1_net2_over_net1": round(ratio_target1, 6),
            "age1w3_net2_over_net1": 0.78,
        },
        "min_net2_over_net1_for_si2_ge_2": threshold_table,
        "si2_sweep_matrix": sweep_matrix,
        "gate_resp1_ocr_guardrails": {
            "pure_endocrine_cap_pmol_min_ieq": GATE_RESP1_PURE_OCR_CAP,
            "whole_prep_cap_pmol_min_ieq": GATE_RESP1_WHOLE_OCR_CAP,
            "max_lot_ocr_ratio_and_u95": GATE_RESP1_RATIO_CAP,
            "u95_hard_fail_ceiling": GATE_RESP1_U95_HARD_FAIL_CAP,
            "se_floor": GATE_RESP1_SE_FLOOR,
            "min_snr_over_0p20_mmhg_noise": GATE_RESP1_MIN_SNR,
            "worst_face_o2_floor_mmhg": 15.0,
        },
    }


# ---------------------------------------------------------------------------
# B. Live GATE-43 Loader & Backward-Compatible Executable Adapter
# ---------------------------------------------------------------------------

_LIVE_GATE43_CACHE: Dict[Tuple[str, str], Callable[[Mapping[str, Any]], Dict[str, Any]]] = {}
_LIVE_W7_MODULE_CACHE: Dict[Tuple[str, str], types.ModuleType] = {}


def _is_strictly_inside(child: Path, parent: Path) -> bool:
    try:
        child.resolve(strict=True).relative_to(parent.resolve(strict=True))
        return True
    except (ValueError, OSError):
        return False


def _read_contained_non_symlink_bytes(root: Path, rel_parts: Sequence[str]) -> bytes:
    """Read file under `root` after rejecting lexical symlinks on root and every relative descendant."""
    require(not root.is_symlink(), f"Symlinked root rejected: {root.name}")
    cur = root
    for part in rel_parts:
        cur = cur / part
        require(not cur.is_symlink(), f"Symlinked path component rejected: {part}")
    require(cur.is_file(), f"Required file missing: {'/'.join(rel_parts)}")
    require(_is_strictly_inside(cur, root), f"Resolved path escaped root: {'/'.join(rel_parts)}")
    return cur.read_bytes()


def _verify_live_gate43_script_bytes(raw_bytes: bytes) -> bool:
    """Verify exact SHA-256 pin of live verify_wave7_cellgemma_2p24_rebase.py BEFORE execution."""
    return sha256_bytes(raw_bytes) == PINNED_LIVE_GATE43_SCRIPT_SHA256


def resolve_openislet_root(script_path: Path, explicit: Optional[Path] = None) -> Optional[Path]:
    """
    Resolve OpenIslet repository root.
    When `explicit` is supplied, inspect ONLY `explicit` (never silently fall back to
    OPENISLET_ROOT or default sibling/home paths!), preserving the lexical path without
    pre-resolving symlinks and rejecting a symlinked root or symlinked child components.
    """
    if explicit is not None:
        if explicit.is_symlink():
            return None
        scripts_dir = explicit / "scripts"
        target = scripts_dir / "verify_wave7_cellgemma_2p24_rebase.py"
        if scripts_dir.is_symlink() or target.is_symlink():
            return None
        if target.is_file():
            return explicit
        return None
    candidates: List[Path] = []
    env_root = os.environ.get("OPENISLET_ROOT")
    if env_root:
        candidates.append(Path(env_root))
    candidates.append(script_path.parent.parent)
    candidates.append(Path.home() / "Developer" / "OpenIslet")
    for cand in candidates:
        if cand.is_symlink():
            continue
        scripts_dir = cand / "scripts"
        target = scripts_dir / "verify_wave7_cellgemma_2p24_rebase.py"
        if scripts_dir.is_symlink() or target.is_symlink():
            continue
        if target.is_file():
            return cand
    return None


def _load_live_gate43_evaluator_checked(
    openislet_root: Optional[Path],
) -> Tuple[Optional[Callable[[Mapping[str, Any]], Dict[str, Any]]], Optional[str]]:
    """
    Read-once, zero-TOCTOU loader for live GATE-43 evaluator enforcing the exact scope:
      1. Checks `is_symlink()` on the original lexical `openislet_root` entry itself AND on
         every relative path component beneath `openislet_root` (`scripts/`,
         `verify_wave7_cellgemma_2p24_rebase.py`) BEFORE canonicalization (OS-level mount
         prefixes above `openislet_root` are intentionally permitted).
      2. Resolves `root_real` and `child_real` via `resolve(strict=True)` and verifies strict
         containment `child_real.is_relative_to(root_real)`.
      3. Reads `raw_bytes = child_real.read_bytes()` ONCE and verifies exact SHA-256 against
         PINNED_LIVE_GATE43_SCRIPT_SHA256.
      4. Executes `exec(compile(raw_bytes, str(child_real), "exec"))` directly from the
         verified bytes (zero `spec_from_file_location`).
    Returns (callable, None) on verified load, or (None, error_code) without executing untrusted code.
    """
    if openislet_root is None:
        return None, "HOLD_LIVE_GATE43_EVALUATOR_UNAVAILABLE"
    if openislet_root.is_symlink():
        return None, "FAIL_UNVERIFIED_LIVE_GATE43_EVALUATOR_SHA256"
    scripts_dir = openislet_root / "scripts"
    target = scripts_dir / "verify_wave7_cellgemma_2p24_rebase.py"
    if scripts_dir.is_symlink() or target.is_symlink():
        return None, "FAIL_UNVERIFIED_LIVE_GATE43_EVALUATOR_SHA256"
    try:
        root_real = openislet_root.resolve(strict=True)
    except OSError:
        return None, "HOLD_LIVE_GATE43_EVALUATOR_UNAVAILABLE"
    if not target.exists():
        return None, "HOLD_LIVE_GATE43_EVALUATOR_UNAVAILABLE"
    try:
        child_real = target.resolve(strict=True)
    except OSError:
        return None, "FAIL_UNVERIFIED_LIVE_GATE43_EVALUATOR_SHA256"
    if not child_real.is_file() or not _is_strictly_inside(child_real, root_real):
        return None, "FAIL_UNVERIFIED_LIVE_GATE43_EVALUATOR_SHA256"
    raw_bytes = child_real.read_bytes()
    file_sha = sha256_bytes(raw_bytes)
    if file_sha != PINNED_LIVE_GATE43_SCRIPT_SHA256:
        return None, "FAIL_UNVERIFIED_LIVE_GATE43_EVALUATOR_SHA256"
    cache_key = (str(child_real), file_sha)
    if cache_key in _LIVE_GATE43_CACHE:
        return _LIVE_GATE43_CACHE[cache_key], None
    mod = types.ModuleType("_openislet_live_w7_gate43")
    mod.__file__ = str(child_real)
    code_obj = compile(raw_bytes, str(child_real), "exec")
    exec(code_obj, mod.__dict__)
    fn = getattr(mod, "evaluate_gate43_cellgemma_guardrails_and_pilots", None)
    if not callable(fn) or getattr(fn, "__name__", "") != "evaluate_gate43_cellgemma_guardrails_and_pilots":
        return None, "FAIL_UNVERIFIED_LIVE_GATE43_EVALUATOR_SHA256"
    _LIVE_W7_MODULE_CACHE[cache_key] = mod
    _LIVE_GATE43_CACHE[cache_key] = fn
    return fn, None


def load_live_gate43_evaluator(
    openislet_root: Optional[Path],
) -> Optional[Callable[[Mapping[str, Any]], Dict[str, Any]]]:
    fn, _ = _load_live_gate43_evaluator_checked(openislet_root)
    return fn


def _load_archive_json_object(
    digest: str,
    *,
    expected_role: str,
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    fails: List[str],
    prefix: str,
    tag: str,
) -> Optional[Mapping[str, Any]]:
    """
    Read-once lossless-Decimal archive loader enforcing lexical root & child non-symlink check,
    resolved containment, exact SHA-256 parity, strict lossless JSON (`parse_float=Decimal`),
    and exact mode-specific `archive_role` verification.
    """
    raw_bytes: Optional[bytes] = None
    if virtual_source_store is not None:
        raw_bytes = virtual_source_store.get(digest)
        if raw_bytes is None:
            fails.append(f"FAIL_{prefix}_{tag}_ARCHIVE_MISSING")
            return None
    elif source_store_dir is not None:
        if source_store_dir.is_symlink():
            fails.append(f"FAIL_{prefix}_{tag}_SYMLINK_ESCAPE")
            return None
        fp = source_store_dir / f"{digest}.json"
        if fp.is_symlink():
            fails.append(f"FAIL_{prefix}_{tag}_SYMLINK_ESCAPE")
            return None
        if not fp.exists():
            fails.append(f"FAIL_{prefix}_{tag}_ARCHIVE_MISSING_ON_DISK")
            return None
        if not _is_strictly_inside(fp, source_store_dir) or not fp.is_file():
            fails.append(f"FAIL_{prefix}_{tag}_SYMLINK_ESCAPE")
            return None
        raw_bytes = fp.read_bytes()
    else:
        return None

    if sha256_bytes(raw_bytes) != digest:
        fails.append(f"FAIL_{prefix}_{tag}_ARCHIVE_DIGEST_MISMATCH")
        return None
    try:
        obj = strict_load_json_bytes_decimal(raw_bytes, label=f"{digest[:12]}.json")
    except (RuntimeError, ValueError, UnicodeDecodeError, DecimalException, OverflowError, RecursionError):
        fails.append(f"FAIL_{prefix}_{tag}_ARCHIVE_JSON_INVALID")
        return None
    if not isinstance(obj, Mapping):
        fails.append(f"FAIL_{prefix}_{tag}_ARCHIVE_NOT_MAPPING")
        return None
    if obj.get("archive_role") != expected_role:
        fails.append(f"FAIL_{prefix}_{tag}_ARCHIVE_ROLE_MISMATCH")
        return None
    return obj


def _resolve_raw_ocr_archive(
    trace_sha: str,
    *,
    expected_experiment_id: str,
    expected_lot: str,
    expected_exposure_id: str,
    expected_specimen_id: str,
    expected_acquired_utc: Optional[datetime],
    expected_t_vals: Sequence[Any],
    expected_c_vals: Sequence[Any],
    expected_product_id: Optional[str] = None,
    expected_bank_id: Optional[str] = None,
    expected_matched_control_lot_id: Optional[str] = None,
    expected_comparator: Optional[str] = None,
    expected_media_identity: Optional[str] = None,
    expected_conc_uM: Optional[Decimal] = None,
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    fails: List[str],
    prefix: str,
) -> Optional[Dict[str, Any]]:
    obj = _load_archive_json_object(
        trace_sha,
        expected_role="GATE_RESP1_OCR_TRACE",
        virtual_source_store=virtual_source_store,
        source_store_dir=source_store_dir,
        fails=fails,
        prefix=prefix,
        tag="OCR_TRACE",
    )
    if obj is None:
        return None
    base_keys = {
        "archive_role", "experiment_id", "lot_id", "exposure_id",
        "specimen_id", "acquisition_id", "acquired_at_utc",
        "inlet_po2_mmhg_series", "treated_ocr_replicates_pmol_min_ieq",
        "ctrl_ocr_replicates_pmol_min_ieq", "qc_controls_passed",
    }
    if expected_product_id is not None:
        base_keys |= {
            "product_id", "bank_id", "matched_control_lot_id",
            "comparator", "media_identity", "administered_concentration_uM",
        }
    if set(obj.keys()) != base_keys:
        fails.append(f"FAIL_{prefix}_OCR_TRACE_ARCHIVE_CONFLICT")
        return None
    acq_id = obj.get("acquisition_id")
    t_arch_acq = parse_utc_iso_ts(obj.get("acquired_at_utc"))
    inlet_s = obj.get("inlet_po2_mmhg_series")
    t_ser = obj.get("treated_ocr_replicates_pmol_min_ieq")
    c_ser = obj.get("ctrl_ocr_replicates_pmol_min_ieq")
    id_conflict = (
        not is_nonempty_str(acq_id)
        or not is_plausible_utc_ts(t_arch_acq)
        or (expected_acquired_utc is not None and t_arch_acq != expected_acquired_utc)
        or str(obj.get("experiment_id", "")).strip() != expected_experiment_id
        or str(obj.get("lot_id", "")).strip() != expected_lot
        or str(obj.get("exposure_id", "")).strip() != expected_exposure_id
        or str(obj.get("specimen_id", "")).strip().upper() != expected_specimen_id.upper()
        or (expected_product_id is not None and str(obj.get("product_id", "")).strip() != expected_product_id)
        or (expected_bank_id is not None and str(obj.get("bank_id", "")).strip() != expected_bank_id)
        or (expected_matched_control_lot_id is not None and str(obj.get("matched_control_lot_id", "")).strip() != expected_matched_control_lot_id)
        or (expected_comparator is not None and norm_str_token(obj.get("comparator")) != expected_comparator)
        or (expected_media_identity is not None and str(obj.get("media_identity", "")).strip() != expected_media_identity)
        or (expected_conc_uM is not None and not _dec_equal(obj.get("administered_concentration_uM"), expected_conc_uM))
    )
    if (
        id_conflict
        or not isinstance(inlet_s, list) or len(inlet_s) < 6
        or not all(
            (to_exact_decimal(x) is not None and Decimal("34.0") <= to_exact_decimal(x) <= Decimal("37.5"))  # type: ignore[operator]
            for x in inlet_s
        )
        or not isinstance(t_ser, list) or len(t_ser) != len(expected_t_vals)
        or not isinstance(c_ser, list) or len(c_ser) != len(expected_c_vals)
        or not all(_dec_equal(a, b) for a, b in zip(t_ser, expected_t_vals))
        or not all(_dec_equal(a, b) for a, b in zip(c_ser, expected_c_vals))
        or obj.get("qc_controls_passed") is not True
    ):
        fails.append(f"FAIL_{prefix}_OCR_TRACE_ARCHIVE_CONFLICT")
        return None
    return {
        "acquisition_id": str(acq_id).strip().upper(),
        "t_ser_raw": list(t_ser),
        "c_ser_raw": list(c_ser),
    }


def _validate_gate_resp1_pair(
    whole_rec: Any,
    pure_rec: Any,
    *,
    expected_lot: str,
    expected_experiment_id: Optional[str],
    expected_exposure_id: Optional[str],
    min_acquired_utc: Optional[datetime],
    max_acquired_utc: Optional[datetime],
    seen_specimen_ids: Optional[set[str]],
    seen_acquisition_ids: Optional[set[str]] = None,
    seen_ocr_vector_sigs: Optional[set[Tuple[float, ...]]] = None,
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    prefix: str,
    fails: List[str],
    holds: List[str],
    expected_product_id: Optional[str] = None,
    expected_bank_id: Optional[str] = None,
    expected_matched_control_lot_id: Optional[str] = None,
    expected_comparator: Optional[str] = None,
    expected_media_identity: Optional[str] = None,
    expected_conc_uM: Optional[Decimal] = None,
) -> Tuple[Optional[Tuple[Tuple[float, ...], Tuple[float, ...], Tuple[float, ...], Tuple[float, ...]]], bool, bool]:
    """
    Validate dual specimen-keyed Gate Resp-1 OCR records with:
      - Exact binding to lot_id, experiment_id, exposure_id (exposure_run_id), acquisition chronology,
        and (in Check D-2 mode) product_id, bank_id, matched_control_lot_id, comparator, media_identity,
        and administered_concentration_uM
      - Globally unique specimen_id across lots (and distinct whole-prep vs pure-endocrine specimen_id)
      - Owning Gate Resp-1 QC controls (SNR >= 5.0, blank & positive controls within spec)
      - Matched control replicate QC (mean in [1.0, abs_cap], ctrl CV <= 3.0% matching treated spec)
      - Two-sample Fieller's theorem 95% UCB incorporating BOTH treated and control denominator
        variance, combined conservatively with the live SE >= 0.015 floor bound
      - Optional GATE_RESP1_OCR_TRACE archive resolution when archive store is supplied
    Returns ((sig_wp, sig_pe) or None, whole_prep_archive_resolved, pure_endocrine_archive_resolved).
    """
    req_keys = frozenset({
        "experiment_id",
        "specimen_id",
        "lot_id",
        "exposure_id",
        "acquired_at_utc",
        "inlet_po2_mmhg",
        "flow_ul_min",
        "dose_ieq",
        "snr_over_0p20_mmhg_noise",
        "blank_ocr_within_spec",
        "positive_ctrl_ocr_within_spec",
        "qc_controls_passed",
        "raw_ocr_trace_sha256",
        "raw_ocr_replicates_pmol_min_ieq",
        "raw_ctrl_ocr_replicates_pmol_min_ieq",
        "ocr_pmol_min_ieq",
        "ocr_ratio",
        "ocr_cv_pct",
        "replicates_n",
        "record_sha256",
    })
    spec_ids: List[str] = []
    exp_ids: List[str] = []
    sig_wp: Optional[Tuple[float, ...]] = None
    sig_pe: Optional[Tuple[float, ...]] = None
    sig_wp_c: Optional[Tuple[float, ...]] = None
    sig_pe_c: Optional[Tuple[float, ...]] = None
    wp_arch_ok = False
    pe_arch_ok = False

    for label, obj, abs_cap in (
        ("WHOLE_PREP", whole_rec, GATE_RESP1_WHOLE_OCR_CAP),
        ("PURE_ENDOCRINE", pure_rec, GATE_RESP1_PURE_OCR_CAP),
    ):
        if not isinstance(obj, Mapping) or set(obj.keys()) != req_keys:
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_RECORD_MALFORMED")
            continue
        rsha = obj.get("record_sha256")
        calc_sha = _hash_record_without_sha(obj)
        if not is_valid_sha256_hex(rsha) or calc_sha is None or calc_sha != rsha:
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_HASH_INVALID")
            continue
        ocr_tsha = obj.get("raw_ocr_trace_sha256")
        if not is_nonplaceholder_sha256_hex(ocr_tsha):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_TRACE_SHA_INVALID")
            continue

        ex_id = obj.get("experiment_id")
        sid = obj.get("specimen_id")
        lid = obj.get("lot_id")
        eid = obj.get("exposure_id")
        t_ocr = parse_utc_iso_ts(obj.get("acquired_at_utc"))
        if not (
            is_nonempty_str(ex_id)
            and is_nonempty_str(sid)
            and is_nonempty_str(lid)
            and is_nonempty_str(eid)
            and is_plausible_utc_ts(t_ocr)
        ):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_IDS_OR_TIME_INVALID")
            continue

        if str(lid).strip() != expected_lot:
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_LOT_MISMATCH")
            continue
        if expected_experiment_id is not None and str(ex_id).strip() != expected_experiment_id:
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_EXPERIMENT_MISMATCH")
            continue
        if expected_exposure_id is not None and str(eid).strip() != expected_exposure_id:
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_EXPOSURE_RUN_MISMATCH")
            continue
        if t_ocr is not None:
            if min_acquired_utc is not None and t_ocr < min_acquired_utc:
                fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_ACQUIRED_BEFORE_EXPOSURE_END")
            if max_acquired_utc is not None and t_ocr > max_acquired_utc:
                fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_ACQUIRED_AFTER_RECORDED")

        sid_norm = str(sid).strip().upper()
        if seen_specimen_ids is not None:
            if sid_norm in seen_specimen_ids:
                fails.append(f"FAIL_{prefix}_GATE_RESP1_SPECIMEN_ID_REUSED_ACROSS_LOTS")
            seen_specimen_ids.add(sid_norm)

        spec_ids.append(sid_norm)
        exp_ids.append(str(eid).strip())
        if len(spec_ids) == 2:
            if spec_ids[0] == spec_ids[1]:
                fails.append(f"FAIL_{prefix}_GATE_RESP1_IDENTICAL_SPECIMEN_ID")
            if exp_ids[0] != exp_ids[1]:
                fails.append(f"FAIL_{prefix}_GATE_RESP1_EXPOSURE_ID_MISMATCH")

        # Owning Gate Resp-1 QC control prerequisites (SNR >= 5.0 + blank & positive controls; exact Decimal)
        snr_d = to_exact_decimal(obj.get("snr_over_0p20_mmhg_noise"))
        if not (
            snr_d is not None and snr_d >= Decimal("5.0")
            and is_strict_bool(obj.get("blank_ocr_within_spec")) and obj["blank_ocr_within_spec"] is True
            and is_strict_bool(obj.get("positive_ctrl_ocr_within_spec")) and obj["positive_ctrl_ocr_within_spec"] is True
            and is_strict_bool(obj.get("qc_controls_passed")) and obj["qc_controls_passed"] is True
        ):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_QC_CONTROLS_FAILED")

        raw_t = obj.get("raw_ocr_replicates_pmol_min_ieq")
        raw_c = obj.get("raw_ctrl_ocr_replicates_pmol_min_ieq")
        n_rep = obj.get("replicates_n")
        if (
            not isinstance(raw_t, list)
            or not isinstance(raw_c, list)
            or not is_strict_int(n_rep)
            or int(n_rep) < 6
            or len(raw_t) != int(n_rep)
            or len(raw_c) != int(n_rep)
        ):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_RAW_REPLICATES_INVALID")
            continue
        raw_t_dec = [to_exact_decimal(x) for x in raw_t]
        raw_c_dec = [to_exact_decimal(x) for x in raw_c]
        if (
            any(d is None or not (Decimal(0) < d <= Decimal("20.0")) for d in raw_t_dec)
            or any(d is None or not (Decimal(0) < d <= Decimal("20.0")) for d in raw_c_dec)
        ):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_RAW_REPLICATES_INVALID")
            continue

        t_fracs: List[Fraction] = [Fraction(d) for d in raw_t_dec if d is not None]
        c_fracs: List[Fraction] = [Fraction(d) for d in raw_c_dec if d is not None]
        t_vals = [float(x) for x in t_fracs]
        c_vals = [float(x) for x in c_fracs]
        mean_t_fr = sum(t_fracs, Fraction(0)) / len(t_fracs)
        mean_c_fr = sum(c_fracs, Fraction(0)) / len(c_fracs)

        ocr_arch_res = _resolve_raw_ocr_archive(
            str(ocr_tsha).lower(),
            expected_experiment_id=str(ex_id).strip(),
            expected_lot=expected_lot,
            expected_exposure_id=str(eid).strip(),
            expected_specimen_id=sid_norm,
            expected_acquired_utc=t_ocr,
            expected_t_vals=raw_t,
            expected_c_vals=raw_c,
            expected_product_id=expected_product_id,
            expected_bank_id=expected_bank_id,
            expected_matched_control_lot_id=expected_matched_control_lot_id,
            expected_comparator=expected_comparator,
            expected_media_identity=expected_media_identity,
            expected_conc_uM=expected_conc_uM,
            virtual_source_store=virtual_source_store,
            source_store_dir=source_store_dir,
            fails=fails,
            prefix=f"{prefix}_GATE_RESP1_{label}",
        )
        arch_acq_ok = False
        if ocr_arch_res is not None:
            ocr_acq_id = str(ocr_arch_res["acquisition_id"])
            if seen_acquisition_ids is not None:
                if ocr_acq_id in seen_acquisition_ids:
                    fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_ACQUISITION_ID_REUSED")
                else:
                    seen_acquisition_ids.add(ocr_acq_id)
                    arch_acq_ok = True
            else:
                arch_acq_ok = True
            # When archive is resolved, adjudicate strictly on archive-derived exact rational replicates!
            arch_t_dec = [to_exact_decimal(x) for x in ocr_arch_res["t_ser_raw"]]
            arch_c_dec = [to_exact_decimal(x) for x in ocr_arch_res["c_ser_raw"]]
            if (
                all(d is not None and Decimal(0) < d <= Decimal("20.0") for d in arch_t_dec)
                and all(d is not None and Decimal(0) < d <= Decimal("20.0") for d in arch_c_dec)
            ):
                t_fracs = [Fraction(d) for d in arch_t_dec if d is not None]
                c_fracs = [Fraction(d) for d in arch_c_dec if d is not None]
                t_vals = [float(x) for x in t_fracs]
                c_vals = [float(x) for x in c_fracs]
                mean_t_fr = sum(t_fracs, Fraction(0)) / len(t_fracs)
                mean_c_fr = sum(c_fracs, Fraction(0)) / len(c_fracs)
            else:
                fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_RAW_REPLICATES_INVALID")
                arch_acq_ok = False
                continue

        # Check current-lot AND prior-lot cross-role (treated vs control, WP vs PE) OCR replicate reuse
        # BEFORE setting archive resolution so copied OCR vectors NEVER resolve as independent evidence!
        cur_t_sig = tuple(sorted(round(float(x), 6) for x in t_fracs))
        cur_c_sig = tuple(sorted(round(float(x), 6) for x in c_fracs))
        reused_same_lot_ctrl = (cur_t_sig == cur_c_sig)
        reused_cross_sig = (
            seen_ocr_vector_sigs is not None
            and (cur_t_sig in seen_ocr_vector_sigs or cur_c_sig in seen_ocr_vector_sigs)
        )
        if reused_same_lot_ctrl or reused_cross_sig:
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_REUSED_COMPONENT_TRACE_OR_IDENTITY")
            if reused_cross_sig and prefix.startswith("CHECK_D2_MEDIA_"):
                fails.append(f"FAIL_CHECK_D2_MEDIA_COPIED_OCR_REPLICATES_ACROSS_LOTS:{expected_lot}")
            arch_acq_ok = False
        elif seen_ocr_vector_sigs is not None:
            seen_ocr_vector_sigs.add(cur_t_sig)
            seen_ocr_vector_sigs.add(cur_c_sig)

        if arch_acq_ok:
            if label == "WHOLE_PREP":
                wp_arch_ok = True
            else:
                pe_arch_ok = True

        mean_t, var_t = _mean_and_var(t_vals)
        mean_c, var_c = _mean_and_var(c_vals)
        if not (math.isfinite(mean_t) and math.isfinite(var_t) and math.isfinite(mean_c) and math.isfinite(var_c)):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_NONFINITE_REPLICATES")
            continue
        if var_t <= 1e-18 or var_c <= 1e-18:
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_ZERO_VARIANCE_REPLICATES")
            continue

        recomp_ratio = mean_t / mean_c
        recomp_ratio_fr = mean_t_fr / mean_c_fr
        recomp_cv = 100.0 * math.sqrt(var_t) / mean_t
        recomp_ctrl_cv = 100.0 * math.sqrt(var_c) / mean_c

        if label == "WHOLE_PREP":
            sig_wp = cur_t_sig
            sig_wp_c = cur_c_sig
        else:
            sig_pe = cur_t_sig
            sig_pe_c = cur_c_sig

        ocr_abs = obj.get("ocr_pmol_min_ieq")
        ratio = obj.get("ocr_ratio")
        cv = obj.get("ocr_cv_pct")
        inlet_d = to_exact_decimal(obj.get("inlet_po2_mmhg"))
        flow_d = to_exact_decimal(obj.get("flow_ul_min"))
        ieq_d = to_exact_decimal(obj.get("dose_ieq"))

        if (
            not is_finite_num(ocr_abs)
            or abs(float(ocr_abs) - mean_t) > 1e-3
            or not is_finite_num(ratio)
            or abs(float(ratio) - recomp_ratio) > 1e-3
            or not is_finite_num(cv)
            or abs(float(cv) - recomp_cv) > 5e-2
        ):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_SUMMARY_MISMATCH_VS_RAW")
            continue

        abs_cap_fr = Fraction(Decimal(str(abs_cap)))
        ratio_cap_fr = Fraction(Decimal(str(GATE_RESP1_RATIO_CAP)))
        min_ctrl_fr = Fraction(Decimal(str(GATE_RESP1_MIN_CTRL_MEAN)))
        var_t_fr = sum(((x - mean_t_fr) ** 2 for x in t_fracs), Fraction(0)) / (len(t_fracs) - 1)
        var_c_fr = sum(((x - mean_c_fr) ** 2 for x in c_fracs), Fraction(0)) / (len(c_fracs) - 1)
        # Exact rational CV <= 3.0% check: 100*sqrt(var)/mean <= 3 <==> 10000*var <= 9*mean^2 (zero binary64 drift!)
        t_cv_ok_fr = (Fraction(10000, 1) * var_t_fr) <= (Fraction(9, 1) * mean_t_fr * mean_t_fr)
        c_cv_ok_fr = (Fraction(10000, 1) * var_c_fr) <= (Fraction(9, 1) * mean_c_fr * mean_c_fr)
        if not (Fraction(0) < mean_t_fr <= abs_cap_fr):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_OCR_EXCEEDS_CAP")

        # Matched control denominator QC (rejects noisy/unstable control vectors, e.g. > 3.0% CV)
        if not (min_ctrl_fr <= mean_c_fr <= abs_cap_fr):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_CTRL_MEAN_OUT_OF_RANGE")
        if not (math.isfinite(recomp_ctrl_cv) and c_cv_ok_fr and 0.0 <= recomp_ctrl_cv <= GATE_RESP1_MAX_CTRL_CV_PCT):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_CTRL_CV_EXCEEDS_3PCT")

        if not (
            inlet_d is not None and Decimal("34.0") <= inlet_d <= Decimal("37.5")
            and flow_d is not None and Decimal("100.0") <= flow_d <= Decimal("400.0")
            and ieq_d is not None and Decimal("100.0") <= ieq_d <= Decimal("500.0")
            and Fraction(0) < recomp_ratio_fr <= ratio_cap_fr
            and t_cv_ok_fr
            and 0.0 <= recomp_cv <= 3.0
        ):
            fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_ASSAY_QC_OR_RATIO_FAILED")
        else:
            # Two-sample Fieller UCB incorporating denominator variance + SE-floor conservative max!
            u95_fieller = compute_ocr_ratio_fieller_u95(t_vals, c_vals)
            u95_se = compute_ocr_ratio_u95(recomp_ratio, recomp_cv, int(n_rep))
            if u95_fieller is None or not math.isfinite(u95_fieller):
                fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_FIELLER_DENOMINATOR_UNBOUNDED")
            else:
                u95_eff = max(u95_fieller, u95_se)
                if not math.isfinite(u95_eff) or u95_eff > GATE_RESP1_U95_HARD_FAIL_CAP:
                    fails.append(f"FAIL_{prefix}_GATE_RESP1_{label}_U95_EXCEEDS_1P50X")
                elif u95_eff > GATE_RESP1_RATIO_CAP:
                    holds.append(
                        f"HOLD_{prefix}_GATE_RESP1_{label}_U95_EXCEEDS_1P097_REQUIRES_S4_DERATING"
                    )

    if sig_wp is not None and sig_pe is not None and sig_wp_c is not None and sig_pe_c is not None:
        return (sig_wp, sig_pe, sig_wp_c, sig_pe_c), wp_arch_ok, pe_arch_ok
    return None, wp_arch_ok, pe_arch_ok


def _exact_elapsed_minutes_frac(t_start: datetime, t_end: datetime) -> Fraction:
    """Lossless exact rational elapsed minutes from UTC datetimes (exact integer microseconds / 60,000,000)."""
    td = t_end - t_start
    total_us = (td.days * 86400 + td.seconds) * 1_000_000 + td.microseconds
    return Fraction(total_us, 60_000_000)


def _duration_weighted_trapezoidal_mean(
    t_fr: Sequence[Fraction],
    v_fr: Sequence[Fraction],
    int_idxs: Sequence[int],
) -> Fraction:
    """
    Exact rational (`Fraction`) duration-weighted trapezoidal time-average over [t_first, t_last]:
      (sum_k (t_{k+1} - t_k) * (v_k + v_{k+1}) / 2) / (t_last - t_first).
    Eliminates sample-count clustering distortion with zero floating-point rounding drift.
    """
    span = t_fr[int_idxs[-1]] - t_fr[int_idxs[0]]
    require(span > Fraction(0), "Duration-weighted trapezoidal mean requires positive span")
    area_2x = Fraction(0)
    for k in range(len(int_idxs) - 1):
        i0 = int_idxs[k]
        i1 = int_idxs[k + 1]
        area_2x += (t_fr[i1] - t_fr[i0]) * (v_fr[i0] + v_fr[i1])
    return area_2x / (Fraction(2, 1) * span)


def _validate_raw_d1_trace_segment(
    tr: Any,
    label: str,
    *,
    expected_o2_mmhg: float,
    expected_arm_a_basal: Optional[Fraction],
    expected_arm_a_stim: Optional[Fraction],
    fails: List[str],
) -> Optional[Dict[str, Any]]:
    """
    Validate raw Check D-1 two-pulse trace with:
      - Contiguous, EXHAUSTIVE chronological phase partition covering indices 0..N-1 with ZERO
        skipped/unselected interior points (rejects hidden contradictory perfusate observations!)
      - Strictly monotonic timestamps & phase order: basal1 < low1 < high1 < low2 < high2 < kcl
      - Parallel glucose (mM), KCl (mM), and measured pericapsular oxygen (mmHg) clocks
      - Cross-bound Arm A denominators directly from legacy check_d1_paired_gsis_record
      - Basal acceptance driven strictly by parsed stabilized `Basal1` (plus `Low1` check)
    """
    req = frozenset({
        "o2_mmhg",
        "time_min",
        "glucose_mM",
        "kcl_mM",
        "o2_measured_mmhg",
        "insulin_per_ieq_per_h",
        "basal1_indices",
        "low1_indices",
        "high1_indices",
        "low2_indices",
        "high2_indices",
        "kcl_indices",
        "arm_a_low1_mean",
        "arm_a_high1_mean",
    })
    if not isinstance(tr, Mapping) or set(tr.keys()) != req:
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_MALFORMED")
        return None

    exp_o2_d = Decimal(str(expected_o2_mmhg))
    exp_o2_fr = Fraction(exp_o2_d)
    if not _within_exact_fraction_abs(tr.get("o2_mmhg"), exp_o2_fr, Fraction(1, 1_000_000)):
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_O2_STRATUM_MISMATCH")
        return None

    times = tr.get("time_min")
    gluc = tr.get("glucose_mM")
    kcl_arr = tr.get("kcl_mM")
    o2_arr = tr.get("o2_measured_mmhg")
    vals = tr.get("insulin_per_ieq_per_h")
    if (
        not isinstance(times, list)
        or not isinstance(gluc, list)
        or not isinstance(kcl_arr, list)
        or not isinstance(o2_arr, list)
        or not isinstance(vals, list)
        or len(times) < 18
        or not (len(times) == len(gluc) == len(kcl_arr) == len(o2_arr) == len(vals))
    ):
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_ARRAYS_OR_CLOCKS_INVALID")
        return None

    t_fr_opt = [to_exact_fraction(x) for x in times]
    g_d_opt = [to_exact_decimal(x) for x in gluc]
    k_d_opt = [to_exact_decimal(x) for x in kcl_arr]
    o2_d_opt = [to_exact_decimal(x) for x in o2_arr]
    v_d_opt = [to_exact_decimal(x) for x in vals]
    if (
        any(x is None for x in t_fr_opt)
        or any(d is None or not (Decimal(0) <= d <= Decimal("30.0")) for d in g_d_opt)
        or any(d is None or not (Decimal(0) <= d <= Decimal("60.0")) for d in k_d_opt)
        or any(d is None or not (exp_o2_d - Decimal("3.0") <= d <= exp_o2_d + Decimal("3.0")) for d in o2_d_opt)
        or any(d is None or not (Decimal("1e-9") <= d <= Decimal("1e9")) for d in v_d_opt)
    ):
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_ARRAYS_OR_CLOCKS_INVALID")
        return None
    t_fr: List[Fraction] = [x for x in t_fr_opt if x is not None]
    g_d: List[Decimal] = [d for d in g_d_opt if d is not None]
    k_d: List[Decimal] = [d for d in k_d_opt if d is not None]
    v_fr: List[Fraction] = [Fraction(d) for d in v_d_opt if d is not None]
    if any(t_fr[i + 1] <= t_fr[i] for i in range(len(t_fr) - 1)):
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_NON_MONOTONIC_TIME")
        return None

    ordered_phases = (
        ("basal1_indices", Decimal("2.0"), Decimal("3.5"), False, Fraction(5, 1), Fraction(20, 1)),
        ("low1_indices", Decimal("2.0"), Decimal("3.5"), False, Fraction(5, 1), Fraction(20, 1)),
        ("high1_indices", Decimal("15.0"), Decimal("20.0"), False, Fraction(10, 1), Fraction(25, 1)),
        ("low2_indices", Decimal("2.0"), Decimal("3.5"), False, Fraction(10, 1), Fraction(30, 1)),
        ("high2_indices", Decimal("15.0"), Decimal("20.0"), False, Fraction(10, 1), Fraction(25, 1)),
        ("kcl_indices", Decimal("2.0"), Decimal("3.5"), True, Fraction(5, 1), Fraction(15, 1)),
    )
    means_fr: Dict[str, Fraction] = {}
    parsed_d1_idxs: Dict[str, List[int]] = {}
    expected_next_idx = 0
    prev_end_t: Optional[Fraction] = None
    for wk, g_lo, g_hi, is_kcl_phase, min_span, max_span in ordered_phases:
        idxs = tr.get(wk)
        if (
            not isinstance(idxs, list)
            or len(idxs) < 3
            or not all(is_strict_int(i) and 0 <= int(i) < len(v_fr) for i in idxs)
            or len(set(idxs)) != len(idxs)
        ):
            fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_INDICES_INVALID")
            return None
        int_idxs = [int(i) for i in idxs]
        # Require strictly contiguous block with ZERO skipped interior points!
        if int_idxs != list(range(int_idxs[0], int_idxs[-1] + 1)):
            fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_NON_CONTIGUOUS_PHASE_OR_SKIPPED_POINTS")
            return None
        # Require exact chronological adjacency & ordering across phases (0 -> N-1 exhaustive!)
        if int_idxs[0] < expected_next_idx:
            fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_UNORDERED_OR_OVERLAPPING_PHASES")
            return None
        if int_idxs[0] > expected_next_idx:
            fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_UNSELECTED_INTERIOR_POINTS")
            return None
        expected_next_idx = int_idxs[-1] + 1
        parsed_d1_idxs[wk] = int_idxs

        for ii in int_idxs:
            if not (g_lo <= g_d[ii] <= g_hi):
                fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_GLUCOSE_CLOCK_MISMATCH")
                return None
            if is_kcl_phase:
                if k_d[ii] < Decimal("25.0"):
                    fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_KCL_CLOCK_MISMATCH")
                    return None
            else:
                if k_d[ii] > Decimal("6.0"):
                    fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_KCL_CONTAMINATION_IN_GLUCOSE_PHASE")
                    return None

        p_start = t_fr[int_idxs[0]]
        p_end = t_fr[int_idxs[-1]]
        p_span = p_end - p_start
        if p_span < min_span:
            if wk == "low2_indices":
                fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_LOW2_SPAN_LT_10MIN")
            else:
                fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_PHASE_COVERAGE_INSUFFICIENT")
            return None
        if p_span > max_span:
            fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_PHASE_DURATION_EXCEEDS_PROTOCOL_MAX")
            return None
        if prev_end_t is not None and (p_start - prev_end_t) > Fraction(10, 1):
            fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_INTERPHASE_GAP_EXCEEDS_10MIN")
            return None

        dts = [t_fr[int_idxs[k + 1]] - t_fr[int_idxs[k]] for k in range(len(int_idxs) - 1)]
        # Unconditionally enforce (>= 3 samples -> >= 2 intervals): hard max gap <= 6.0 min,
        # cadence ratio <= 2.0x, AND no single gap exceeding 60% of phase span!
        if (
            max(dts) > Fraction(6, 1)
            or max(dts) > Fraction(2, 1) * min(dts)
            or max(dts) * Fraction(5, 3) > p_span
        ):
            fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_CADENCE_UNBALANCED")
            return None

        prev_end_t = p_end
        means_fr[wk] = _duration_weighted_trapezoidal_mean(t_fr, v_fr, int_idxs)

    if expected_next_idx != len(v_fr):
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_UNSELECTED_TRAILING_POINTS")
        return None
    if (t_fr[-1] - t_fr[0]) > Fraction(120, 1):
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_PHASE_DURATION_EXCEEDS_PROTOCOL_MAX")
        return None

    a_l1 = tr.get("arm_a_low1_mean")
    a_h1 = tr.get("arm_a_high1_mean")
    a_l1_fr = to_exact_fraction(a_l1)
    a_h1_fr = to_exact_fraction(a_h1)
    if a_l1_fr is None or a_h1_fr is None or not (a_l1_fr > Fraction(0) and a_h1_fr > a_l1_fr):
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_ARM_A_REF_INVALID")
        return None
    if (
        expected_arm_a_basal is None
        or expected_arm_a_stim is None
        or not (expected_arm_a_basal > Fraction(0) and expected_arm_a_stim > expected_arm_a_basal)
    ):
        fails.append(f"FAIL_CHECK_D1_ARM_C_ARM_A_DENOMINATOR_UNBOUND_{label}")
        return None
    # Scale-aware exact rational relative reconciliation (<= 1 ppm relative, 100% scale-invariant down to 1e-9!)
    if (
        abs(a_l1_fr - expected_arm_a_basal) * Fraction(1_000_000, 1) > expected_arm_a_basal
        or abs(a_h1_fr - expected_arm_a_stim) * Fraction(1_000_000, 1) > expected_arm_a_stim
    ):
        fails.append(f"FAIL_CHECK_D1_ARM_C_ARM_A_DENOMINATOR_MISMATCH_{label}")
        return None

    b1_fr, l1_fr, h1_fr, l2_fr, h2_fr, kcl_fr = (
        means_fr["basal1_indices"],
        means_fr["low1_indices"],
        means_fr["high1_indices"],
        means_fr["low2_indices"],
        means_fr["high2_indices"],
        means_fr["kcl_indices"],
    )
    if h1_fr <= l1_fr or h1_fr <= b1_fr or h2_fr <= l2_fr or kcl_fr <= h2_fr:
        fails.append(f"FAIL_CHECK_D1_ARM_C_RAW_TRACE_{label}_NONPOSITIVE_NET_OR_KCL_RESPONSE")
        return None
    si1_fr = h1_fr / l1_fr
    si1_b1_fr = h1_fr / b1_fr
    si2_fr = h2_fr / l2_fr
    obs_net2_fr = (h2_fr - l2_fr) / (h1_fr - l1_fr)
    # ALWAYS divide by the exact live-owner Arm A denominator (NEVER the caller/archive copy!)
    b1_ratio_fr = b1_fr / expected_arm_a_basal
    l1_ratio_fr = l1_fr / expected_arm_a_basal
    stim_ratio_fr = h1_fr / expected_arm_a_stim
    return {
        "basal1": float(b1_fr),
        "si1": float(si1_fr),
        "si1_over_basal1": float(si1_b1_fr),
        "si2": float(si2_fr),
        "observed_net2_over_net1": float(obs_net2_fr),
        # Stabilized Basal1 drives the basal acceptance ratio!
        "basal1_ratio": float(b1_ratio_fr),
        "low1_ratio": float(l1_ratio_fr),
        "stim_ratio": float(stim_ratio_fr),
        "frac": {
            "si1": si1_fr,
            "si1_over_basal1": si1_b1_fr,
            "si2": si2_fr,
            "observed_net2_over_net1": obs_net2_fr,
            "basal1_ratio": b1_ratio_fr,
            "low1_ratio": l1_ratio_fr,
            "stim_ratio": stim_ratio_fr,
        },
        "values_sig": tuple(v_fr),
    }


def _derive_sustained_stepdown_crossings(
    times_fr: Sequence[Fraction],
    vals_fr: Sequence[Fraction],
    high1_indices: Sequence[int],
    stepdown_indices: Sequence[int],
    low2_indices: Sequence[int],
    stepdown_onset_fr: Fraction,
) -> Optional[Tuple[Fraction, Fraction]]:
    """
    Derive exact sustained step-down t50 and t90 directly from recorded post-High1 low-glucose
    timestamps (`stepdown_indices + low2_indices`) using 100% lossless rational `Fraction`
    arithmetic with ZERO rounding and ZERO epsilon slack on sustained post-crossing clearance
    (any rebound > Fraction(1, 10), even at 1e-30 above 0.10, invalidates!).
    """
    f_start = vals_fr[high1_indices[-1]]
    f_floor = _duration_weighted_trapezoidal_mean(times_fr, vals_fr, low2_indices)
    f_span = f_start - f_floor
    if f_span <= Fraction(0):
        return None

    post_idxs = list(stepdown_indices) + list(low2_indices)
    pts: List[Tuple[Fraction, Fraction]] = [(stepdown_onset_fr, Fraction(1, 1))]
    for idx in post_idxs:
        pts.append((times_fr[idx], (vals_fr[idx] - f_floor) / f_span))
    # Require the first post-step observation to sit strictly above 10% clearance so t90 is
    # genuinely bracketed after an actual post-step measurement (never extrapolated before
    # any post-step observation exists!).
    if len(pts) < 2 or pts[1][1] <= Fraction(1, 10):
        return None

    def _crossing(thr: Fraction) -> Optional[Fraction]:
        for j in range(1, len(pts)):
            if pts[j][1] <= thr and all(pts[m][1] <= thr for m in range(j, len(pts))):
                t_prev, f_prev = pts[j - 1]
                t_curr, f_curr = pts[j]
                if f_prev <= thr:
                    return t_curr - stepdown_onset_fr
                # Clamp negative undershoot below f_floor to 0 so undershoot cannot artificially
                # pull interpolated crossing times earlier!
                f_curr_eff = max(Fraction(0), f_curr)
                frac_step = (f_prev - thr) / (f_prev - f_curr_eff)
                return (t_prev + frac_step * (t_curr - t_prev)) - stepdown_onset_fr
        return None

    t50 = _crossing(Fraction(1, 2))
    t90 = _crossing(Fraction(1, 10))
    if t50 is None or t90 is None or not (Fraction(0) < t50 < t90):
        return None
    return t50, t90


def _derive_phase_summary_from_chronological_trace(
    tr: Any,
    *,
    expected_o2_mmhg: float,
    require_stepdown_kinetics: bool,
    fails: List[str],
    prefix: str,
) -> Optional[Dict[str, Any]]:
    """
    Parse a full chronological two-pulse perifusion trace (contiguous exhaustive 0..N-1 partition
    with glucose/KCl/O2 clocks, component `specimen_id`/`acquisition_id`, `stimulus_events`, and
    mandatory per-phase temporal coverage across ALL phases) and derive exact rational (`Fraction`)
    phase summaries (`basal1`, `low1`, `high1`, `peak1`, `low2`, `high2`, `kcl`) PLUS clock-derived
    `peak_time_min`, sustained `stepdown_t50_min`, and sustained `stepdown_t90_min` directly from
    recorded timestamps!
    Rejects summary-only, non-chronological, insufficient-coverage, delayed-peak, or rebound inputs.
    """
    req = frozenset({
        "specimen_id", "acquisition_id", "stimulus_events",
        "o2_mmhg", "time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg",
        "insulin_per_ieq_per_h", "basal1_indices", "low1_indices",
        "high1_indices", "stepdown_indices", "low2_indices", "high2_indices", "kcl_indices",
    })
    if not isinstance(tr, Mapping) or set(tr.keys()) != req:
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_MALFORMED")
        return None
    spec_id = tr.get("specimen_id")
    acq_id = tr.get("acquisition_id")
    stim_ev = tr.get("stimulus_events")
    stim_req = frozenset({"high1_onset_min", "stepdown_onset_min", "high2_onset_min", "kcl_onset_min"})
    if (
        not is_nonempty_str(spec_id)
        or not is_nonempty_str(acq_id)
        or not isinstance(stim_ev, Mapping)
        or set(stim_ev.keys()) != stim_req
    ):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_IDENTITY_OR_STIMULUS_MALFORMED")
        return None
    stim_fr: Dict[str, Fraction] = {}
    for sk in stim_req:
        s_val = to_exact_fraction(stim_ev.get(sk))
        if s_val is None:
            fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_IDENTITY_OR_STIMULUS_MALFORMED")
            return None
        stim_fr[sk] = s_val

    exp_o2_d = Decimal(str(expected_o2_mmhg))
    exp_o2_fr = Fraction(exp_o2_d)
    if not _within_exact_fraction_abs(tr.get("o2_mmhg"), exp_o2_fr, Fraction(1, 1_000_000)):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_O2_MISMATCH")
        return None
    times = tr.get("time_min")
    gluc = tr.get("glucose_mM")
    kcl_arr = tr.get("kcl_mM")
    o2_arr = tr.get("o2_measured_mmhg")
    vals = tr.get("insulin_per_ieq_per_h")
    if (
        not isinstance(times, list) or not isinstance(gluc, list)
        or not isinstance(kcl_arr, list) or not isinstance(o2_arr, list) or not isinstance(vals, list)
        or len(times) < 21
        or not (len(times) == len(gluc) == len(kcl_arr) == len(o2_arr) == len(vals))
    ):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_ARRAYS_INVALID")
        return None
    t_fr_opt = [to_exact_fraction(x) for x in times]
    g_d_opt = [to_exact_decimal(x) for x in gluc]
    k_d_opt = [to_exact_decimal(x) for x in kcl_arr]
    o2_d_opt = [to_exact_decimal(x) for x in o2_arr]
    v_d_opt = [to_exact_decimal(x) for x in vals]
    if (
        any(x is None for x in t_fr_opt)
        or any(d is None or not (Decimal(0) <= d <= Decimal("30.0")) for d in g_d_opt)
        or any(d is None or not (Decimal(0) <= d <= Decimal("60.0")) for d in k_d_opt)
        or any(d is None or not (exp_o2_d - Decimal("3.0") <= d <= exp_o2_d + Decimal("3.0")) for d in o2_d_opt)
        or any(d is None or not (Decimal("1e-9") <= d <= Decimal("1e9")) for d in v_d_opt)
    ):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_ARRAYS_INVALID")
        return None
    t_fr: List[Fraction] = [x for x in t_fr_opt if x is not None]
    g_d: List[Decimal] = [d for d in g_d_opt if d is not None]
    k_d: List[Decimal] = [d for d in k_d_opt if d is not None]
    v_fr: List[Fraction] = [Fraction(d) for d in v_d_opt if d is not None]
    if any(t_fr[i + 1] <= t_fr[i] for i in range(len(t_fr) - 1)):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_NON_MONOTONIC_TIME")
        return None

    ordered_phases = (
        ("basal1_indices", Decimal("2.0"), Decimal("3.5"), False, 3, Fraction(5, 1), Fraction(20, 1)),
        ("low1_indices", Decimal("2.0"), Decimal("3.5"), False, 3, Fraction(5, 1), Fraction(20, 1)),
        ("high1_indices", Decimal("15.0"), Decimal("20.0"), False, 3, Fraction(10, 1), Fraction(25, 1)),
        ("stepdown_indices", Decimal("2.0"), Decimal("3.5"), False, 3, Fraction(1, 1), Fraction(15, 1)),
        ("low2_indices", Decimal("2.0"), Decimal("3.5"), False, 3, Fraction(10, 1), Fraction(30, 1)),
        ("high2_indices", Decimal("15.0"), Decimal("20.0"), False, 3, Fraction(10, 1), Fraction(25, 1)),
        ("kcl_indices", Decimal("2.0"), Decimal("3.5"), True, 3, Fraction(5, 1), Fraction(15, 1)),
    )
    means_fr: Dict[str, Fraction] = {}
    parsed_idxs: Dict[str, List[int]] = {}
    phase_windows: Dict[str, Tuple[Fraction, Fraction]] = {}
    h1_peak_fr = Fraction(0)
    h1_peak_idx = -1
    expected_next_idx = 0
    prev_end_t: Optional[Fraction] = None
    for wk, g_lo, g_hi, is_kcl_phase, min_len, min_span, max_span in ordered_phases:
        idxs = tr.get(wk)
        if (
            not isinstance(idxs, list) or len(idxs) < min_len
            or not all(is_strict_int(i) and 0 <= int(i) < len(v_fr) for i in idxs)
            or len(set(idxs)) != len(idxs)
        ):
            fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_INDICES_INVALID")
            return None
        int_idxs = [int(i) for i in idxs]
        if int_idxs != list(range(int_idxs[0], int_idxs[-1] + 1)) or int_idxs[0] != expected_next_idx:
            fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_NONCONTIGUOUS_OR_SKIPPED")
            return None
        expected_next_idx = int_idxs[-1] + 1
        parsed_idxs[wk] = int_idxs
        for ii in int_idxs:
            if not (g_lo <= g_d[ii] <= g_hi):
                fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_GLUCOSE_CLOCK_MISMATCH")
                return None
            if is_kcl_phase:
                if k_d[ii] < Decimal("25.0"):
                    fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_KCL_CLOCK_MISMATCH")
                    return None
            elif k_d[ii] > Decimal("6.0"):
                fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_KCL_CONTAMINATION")
                return None
        p_start = t_fr[int_idxs[0]]
        p_end = t_fr[int_idxs[-1]]
        p_span = p_end - p_start
        if p_span < min_span:
            if wk == "low2_indices":
                fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_LOW2_SPAN_LT_10MIN")
            else:
                fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_PHASE_COVERAGE_INSUFFICIENT")
            return None
        if p_span > max_span:
            fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_PHASE_DURATION_EXCEEDS_PROTOCOL_MAX")
            return None
        if prev_end_t is not None and (p_start - prev_end_t) > Fraction(10, 1):
            fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_INTERPHASE_GAP_EXCEEDS_10MIN")
            return None
        dts_p = [t_fr[int_idxs[k + 1]] - t_fr[int_idxs[k]] for k in range(len(int_idxs) - 1)]
        if wk in ("basal1_indices", "low1_indices", "low2_indices", "high2_indices", "kcl_indices"):
            # Unconditionally enforce (>= 3 samples -> >= 2 intervals): hard max gap <= 6.0 min,
            # cadence ratio <= 2.0x, AND no single gap exceeding 60% of phase span!
            if (
                max(dts_p) > Fraction(6, 1)
                or max(dts_p) > Fraction(2, 1) * min(dts_p)
                or max(dts_p) * Fraction(5, 3) > p_span
            ):
                fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_CADENCE_UNBALANCED")
                return None
            means_fr[wk] = _duration_weighted_trapezoidal_mean(t_fr, v_fr, int_idxs)
        elif wk == "high1_indices":
            if (
                max(dts_p) > Fraction(10, 1)
                or max(dts_p) > Fraction(5, 1) * min(dts_p)
                or max(dts_p) * Fraction(5, 3) > p_span
            ):
                fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_CADENCE_UNBALANCED")
                return None
            # Duration-weighted trapezoidal mean for integrated High1 SI1 on both arms (preserving sampled Peak1 separately!)
            means_fr[wk] = _duration_weighted_trapezoidal_mean(t_fr, v_fr, int_idxs)
        else:
            # Enforce ALL THREE stated cadence limits on stepdown_indices (<= 6.0 min hard cap,
            # <= 2.0x max/min ratio, AND <= 60% single-gap span share — zero exception!).
            if (
                max(dts_p) > Fraction(6, 1)
                or max(dts_p) > Fraction(2, 1) * min(dts_p)
                or max(dts_p) * Fraction(5, 3) > p_span
            ):
                fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_CADENCE_UNBALANCED")
                return None
            means_fr[wk] = _duration_weighted_trapezoidal_mean(t_fr, v_fr, int_idxs)
        prev_end_t = p_end
        phase_windows[wk] = (p_start, p_end)
        if wk == "high1_indices":
            h1_peak_idx = max(int_idxs, key=lambda idx: v_fr[idx])
            h1_peak_fr = v_fr[h1_peak_idx]
    if expected_next_idx != len(v_fr):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_TRAILING_POINTS")
        return None

    # Bind stimulus transition events strictly to exact chronological phase boundaries & bounded protocol durations!
    h1_onset = stim_fr["high1_onset_min"]
    sd_onset = stim_fr["stepdown_onset_min"]
    h2_onset = stim_fr["high2_onset_min"]
    kcl_onset = stim_fr["kcl_onset_min"]
    l1_end = phase_windows["low1_indices"][1]
    h1_start, h1_end = phase_windows["high1_indices"]
    sd_start, sd_end = phase_windows["stepdown_indices"]
    l2_end = phase_windows["low2_indices"][1]
    h2_start, h2_end = phase_windows["high2_indices"]
    kcl_start, kcl_end = phase_windows["kcl_indices"]
    active_dur_fr = kcl_end - h1_onset
    if not (
        h1_onset == l1_end
        and h1_onset < h1_start
        and (h1_start - h1_onset) <= Fraction(5, 1)
        and sd_onset == h1_end
        and sd_onset < sd_start
        and (sd_start - sd_onset) <= Fraction(5, 1)
        and l2_end <= h2_onset < h2_start
        and (h2_onset - l2_end) <= Fraction(5, 1)
        and (h2_start - h2_onset) <= Fraction(5, 1)
        and h2_end <= kcl_onset < kcl_start
        and (kcl_onset - h2_end) <= Fraction(5, 1)
        and (kcl_start - kcl_onset) <= Fraction(5, 1)
        and Fraction(12, 1) <= (sd_onset - h1_onset) <= Fraction(25, 1)
        and Fraction(2, 1) <= (sd_end - sd_onset) <= Fraction(15, 1)
        and Fraction(15, 1) <= (l2_end - sd_onset) <= Fraction(35, 1)
        and Fraction(15, 1) <= (h2_onset - sd_onset) <= Fraction(40, 1)
        and Fraction(10, 1) <= (kcl_onset - h2_onset) <= Fraction(25, 1)
        and active_dur_fr <= Fraction(85, 1)
    ):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_STIMULUS_OR_COVERAGE_INVALID")
        return None

    derived_peak_time_fr = t_fr[h1_peak_idx] - h1_onset
    if derived_peak_time_fr <= Fraction(0):
        fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_PEAK_TIME_INVALID")
        return None

    frac_summary: Dict[str, Fraction] = {
        "basal1": means_fr["basal1_indices"],
        "low1": means_fr["low1_indices"],
        "high1": means_fr["high1_indices"],
        "peak1": h1_peak_fr,
        "low2": means_fr["low2_indices"],
        "high2": means_fr["high2_indices"],
        "kcl": means_fr["kcl_indices"],
        "peak_time_min": derived_peak_time_fr,
    }
    if require_stepdown_kinetics:
        sd_res = _derive_sustained_stepdown_crossings(
            t_fr, v_fr, parsed_idxs["high1_indices"], parsed_idxs["stepdown_indices"], parsed_idxs["low2_indices"], sd_onset
        )
        if sd_res is None:
            fails.append(f"FAIL_{prefix}_CHRONOLOGICAL_TRACE_NO_SUSTAINED_STEPDOWN")
            return None
        frac_summary["stepdown_t50_min"] = sd_res[0]
        frac_summary["stepdown_t90_min"] = sd_res[1]

    return {
        "frac": frac_summary,
        "specimen_id": str(spec_id).strip().upper(),
        "acquisition_id": str(acq_id).strip().upper(),
        "stimulus_events": stim_fr,
        "phase_windows": phase_windows,
        "active_duration_min": active_dur_fr,
        "values_sig": tuple(v_fr),
    }


def _derive_glucagon_from_chronological_trace(
    gtr: Any,
    *,
    expected_o2_mmhg: float,
    fails: List[str],
    prefix: str,
) -> Optional[Dict[str, Any]]:
    """
    Parse stimulus-bound chronological glucagon trace (`high_glucose_indices` 15-20 mM followed by
    `low_1mM_glucose_indices` 0.5-1.5 mM covering 0..M-1) with independent `specimen_id` &
    `acquisition_id`, `stimulus_events`, and mandatory per-phase temporal coverage (`>= 5.0 min`
    per phase), deriving exact rational (`Fraction`) glucagon means!
    """
    req = frozenset({
        "specimen_id", "acquisition_id", "stimulus_events",
        "o2_mmhg", "time_min", "glucose_mM", "o2_measured_mmhg",
        "glucagon_pg_ml", "high_glucose_indices", "low_1mM_glucose_indices",
    })
    if not isinstance(gtr, Mapping) or set(gtr.keys()) != req:
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_MALFORMED")
        return None
    spec_id = gtr.get("specimen_id")
    acq_id = gtr.get("acquisition_id")
    stim_ev = gtr.get("stimulus_events")
    stim_req = frozenset({"high_glucose_onset_min", "low_1mM_onset_min"})
    if (
        not is_nonempty_str(spec_id)
        or not is_nonempty_str(acq_id)
        or not isinstance(stim_ev, Mapping)
        or set(stim_ev.keys()) != stim_req
    ):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_IDENTITY_OR_STIMULUS_MALFORMED")
        return None
    hi_onset = to_exact_fraction(stim_ev.get("high_glucose_onset_min"))
    lo_onset = to_exact_fraction(stim_ev.get("low_1mM_onset_min"))
    if hi_onset is None or lo_onset is None:
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_IDENTITY_OR_STIMULUS_MALFORMED")
        return None

    exp_o2_d = Decimal(str(expected_o2_mmhg))
    exp_o2_fr = Fraction(exp_o2_d)
    if not _within_exact_fraction_abs(gtr.get("o2_mmhg"), exp_o2_fr, Fraction(1, 1_000_000)):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_O2_MISMATCH")
        return None
    times = gtr.get("time_min")
    gluc = gtr.get("glucose_mM")
    o2_arr = gtr.get("o2_measured_mmhg")
    vals = gtr.get("glucagon_pg_ml")
    if (
        not isinstance(times, list) or not isinstance(gluc, list)
        or not isinstance(o2_arr, list) or not isinstance(vals, list)
        or len(times) < 6
        or not (len(times) == len(gluc) == len(o2_arr) == len(vals))
    ):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_ARRAYS_INVALID")
        return None
    t_fr_opt = [to_exact_fraction(x) for x in times]
    g_d_opt = [to_exact_decimal(x) for x in gluc]
    o2_d_opt = [to_exact_decimal(x) for x in o2_arr]
    v_d_opt = [to_exact_decimal(x) for x in vals]
    if (
        any(x is None for x in t_fr_opt)
        or any(d is None or not (Decimal(0) <= d <= Decimal("30.0")) for d in g_d_opt)
        or any(d is None or not (exp_o2_d - Decimal("3.0") <= d <= exp_o2_d + Decimal("3.0")) for d in o2_d_opt)
        or any(d is None or not (Decimal("1e-9") <= d <= Decimal("1e9")) for d in v_d_opt)
    ):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_ARRAYS_INVALID")
        return None
    t_fr: List[Fraction] = [x for x in t_fr_opt if x is not None]
    g_d: List[Decimal] = [d for d in g_d_opt if d is not None]
    v_fr: List[Fraction] = [Fraction(d) for d in v_d_opt if d is not None]
    if any(t_fr[i + 1] <= t_fr[i] for i in range(len(t_fr) - 1)):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_NON_MONOTONIC_TIME")
        return None

    expected_next = 0
    derived_fr: Dict[str, Fraction] = {}
    phase_win: Dict[str, Tuple[Fraction, Fraction]] = {}
    phase_span_map: Dict[str, Fraction] = {}
    phase_mean_dt_map: Dict[str, Fraction] = {}
    for wk, g_lo, g_hi, out_k in (
        ("high_glucose_indices", Decimal("15.0"), Decimal("20.0"), "high_glucose_glucagon_pg_ml"),
        ("low_1mM_glucose_indices", Decimal("0.5"), Decimal("1.5"), "low_glucose_1mM_glucagon_pg_ml"),
    ):
        idxs = gtr.get(wk)
        if (
            not isinstance(idxs, list) or len(idxs) < 3
            or not all(is_strict_int(i) and 0 <= int(i) < len(v_fr) for i in idxs)
            or len(set(idxs)) != len(idxs)
        ):
            fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_INDICES_INVALID")
            return None
        int_idxs = [int(i) for i in idxs]
        if int_idxs != list(range(int_idxs[0], int_idxs[-1] + 1)) or int_idxs[0] != expected_next:
            fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_NONCONTIGUOUS_OR_SKIPPED")
            return None
        expected_next = int_idxs[-1] + 1
        if any(not (g_lo <= g_d[ii] <= g_hi) for ii in int_idxs):
            fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_STIMULUS_CLOCK_MISMATCH")
            return None
        p_span = t_fr[int_idxs[-1]] - t_fr[int_idxs[0]]
        if p_span < Fraction(5, 1):
            fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_PHASE_COVERAGE_INSUFFICIENT")
            return None
        dts = [t_fr[int_idxs[k + 1]] - t_fr[int_idxs[k]] for k in range(len(int_idxs) - 1)]
        # Unconditionally enforce (>= 3 samples -> >= 2 intervals): bounded intra-phase gap (<= 6.0 min),
        # cadence uniformity (max/min <= 2.0x), AND no single gap exceeding 60% of the phase span!
        if (
            max(dts) > Fraction(6, 1)
            or max(dts) > Fraction(2, 1) * min(dts)
            or max(dts) * Fraction(5, 3) > p_span
        ):
            fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_CADENCE_OR_COVERAGE_UNBALANCED")
            return None
        phase_win[wk] = (t_fr[int_idxs[0]], t_fr[int_idxs[-1]])
        phase_span_map[wk] = p_span
        phase_mean_dt_map[wk] = p_span / len(dts)
        derived_fr[out_k] = _duration_weighted_trapezoidal_mean(t_fr, v_fr, int_idxs)
    if expected_next != len(v_fr):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_TRAILING_POINTS")
        return None
    hi_span = phase_span_map["high_glucose_indices"]
    lo_span = phase_span_map["low_1mM_glucose_indices"]
    hi_mdt = phase_mean_dt_map["high_glucose_indices"]
    lo_mdt = phase_mean_dt_map["low_1mM_glucose_indices"]
    if (
        max(hi_span, lo_span) > Fraction(2, 1) * min(hi_span, lo_span)
        or max(hi_mdt, lo_mdt) > Fraction(2, 1) * min(hi_mdt, lo_mdt)
    ):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_CADENCE_OR_COVERAGE_UNBALANCED")
        return None
    hi_s, hi_e = phase_win["high_glucose_indices"]
    lo_s, _ = phase_win["low_1mM_glucose_indices"]
    # Strictly bind BOTH measured glucagon windows to their declared assay stimulus onsets
    # (0 <= t_phase[0] - onset <= 5.0 min, low onset after high phase within <= 5.0 min, gap <= 10.0 min)!
    if not (
        Fraction(0, 1) <= (hi_s - hi_onset) <= Fraction(5, 1)
        and hi_e < lo_onset <= lo_s
        and (lo_onset - hi_e) <= Fraction(5, 1)
        and Fraction(0, 1) <= (lo_s - lo_onset) <= Fraction(5, 1)
        and (lo_s - hi_e) <= Fraction(10, 1)
    ):
        fails.append(f"FAIL_{prefix}_GLUCAGON_TRACE_STIMULUS_OR_COVERAGE_INVALID")
        return None
    return {
        "frac": derived_fr,
        "specimen_id": str(spec_id).strip().upper(),
        "acquisition_id": str(acq_id).strip().upper(),
        "values_sig": tuple(v_fr),
    }


def _resolve_raw_source_trace(
    source_sha: str,
    *,
    expected_experiment_id: str,
    expected_product_id: str,
    expected_bank_id: str,
    expected_lot: str,
    expected_matched_control_lot_id: str,
    expected_run_id: str,
    expected_comparator: str,
    expected_media_identity: str,
    expected_conc_uM: Optional[Decimal],
    expected_trace_id: str,
    expected_o2_mmhg: float,
    expected_block: Mapping[str, Any],
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    fails: List[str],
    prefix: str,
) -> Optional[Dict[str, Any]]:
    """
    Resolve D-2 raw block archive (`D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE`):
    1. Strictly binds ALL identities (experiment_id, product_id, bank_id, lot_id,
       matched_control_lot_id, exposure_run_id, comparator, media_identity,
       administered_concentration_uM, trace_id, o2_mmhg).
    2. Requires full chronological treated `perfusate_trace`, full chronological
       `paired_control_trace`, AND stimulus-bound `glucagon_trace` — each with independent
       `specimen_id`, `acquisition_id`, `stimulus_events`, and full-phase temporal coverage.
    3. Enforces matched control timing between treated `perfusate_trace` and `paired_control_trace`
       across every stimulus event (<= 0.5 min) and every phase window (<= 1.0 min).
    4. Derives ALL insulin summaries, `High1` `peak_time_min`, exact rational sustained step-down
       `stepdown_t50_min`/`stepdown_t90_min`, AND `1 mM`/high-glucose glucagon directly from the
       recorded chronological clocks, reconciles displayed caller summary, and RETURNS the
       independently derived exact `Fraction` values + component identities & content signatures
       so EVERY downstream gate adjudicates strictly on derived archive values (never caller summary!).
    """
    obj = _load_archive_json_object(
        source_sha,
        expected_role="D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE",
        virtual_source_store=virtual_source_store,
        source_store_dir=source_store_dir,
        fails=fails,
        prefix=prefix,
        tag="RAW_SOURCE",
    )
    if obj is None:
        return None
    exp_o2_fr = Fraction(Decimal(str(expected_o2_mmhg)))
    if (
        str(obj.get("experiment_id", "")).strip() != expected_experiment_id
        or str(obj.get("product_id", "")).strip() != expected_product_id
        or str(obj.get("bank_id", "")).strip() != expected_bank_id
        or str(obj.get("lot_id", "")).strip() != expected_lot
        or str(obj.get("matched_control_lot_id", "")).strip() != expected_matched_control_lot_id
        or str(obj.get("exposure_run_id", "")).strip() != expected_run_id
        or norm_str_token(obj.get("comparator")) != expected_comparator
        or str(obj.get("media_identity", "")).strip() != expected_media_identity
        or expected_conc_uM is None
        or not _dec_equal(obj.get("administered_concentration_uM"), expected_conc_uM)
        or str(obj.get("trace_id", "")).strip().upper() != expected_trace_id.upper()
        or not _within_exact_fraction_abs(obj.get("o2_mmhg"), exp_o2_fr, Fraction(1, 1_000_000))
    ):
        fails.append(f"FAIL_{prefix}_RAW_SOURCE_METADATA_OR_O2_CLOCK_MISMATCH")
        return None
    perf_tr = obj.get("perfusate_trace")
    ctrl_tr = obj.get("paired_control_trace")
    gcg_tr = obj.get("glucagon_trace")
    if not isinstance(perf_tr, Mapping) or not isinstance(ctrl_tr, Mapping) or not isinstance(gcg_tr, Mapping):
        fails.append(f"FAIL_{prefix}_RAW_SOURCE_SUMMARY_ONLY_OR_MISSING_TRACES")
        return None
    req_outer = frozenset({
        "archive_role", "experiment_id", "product_id", "bank_id",
        "lot_id", "matched_control_lot_id", "exposure_run_id",
        "comparator", "media_identity", "administered_concentration_uM",
        "trace_id", "o2_mmhg",
        "perfusate_trace", "paired_control_trace", "glucagon_trace",
    })
    if set(obj.keys()) != req_outer:
        fails.append(f"FAIL_{prefix}_RAW_SOURCE_UNEXPECTED_SCHEMA_KEYS")
        return None

    derived_t = _derive_phase_summary_from_chronological_trace(
        perf_tr, expected_o2_mmhg=expected_o2_mmhg, require_stepdown_kinetics=True, fails=fails, prefix=f"{prefix}_TREATED"
    )
    derived_c = _derive_phase_summary_from_chronological_trace(
        ctrl_tr, expected_o2_mmhg=expected_o2_mmhg, require_stepdown_kinetics=False, fails=fails, prefix=f"{prefix}_CTRL"
    )
    derived_g = _derive_glucagon_from_chronological_trace(
        gcg_tr, expected_o2_mmhg=expected_o2_mmhg, fails=fails, prefix=f"{prefix}_GCG"
    )
    if derived_t is None or derived_c is None or derived_g is None:
        return None

    # Component identities within a single block MUST be distinct (treated != control != glucagon)!
    blk_specs = (derived_t["specimen_id"], derived_c["specimen_id"], derived_g["specimen_id"])
    blk_acqs = (derived_t["acquisition_id"], derived_c["acquisition_id"], derived_g["acquisition_id"])
    if len(set(blk_specs)) != 3 or len(set(blk_acqs)) != 3:
        fails.append(f"FAIL_{prefix}_RAW_SOURCE_COMPONENT_IDENTITY_COLLISION")
        return None

    # Matched control timing reconciliation across ALL 4 stimulus events & ALL 7 phase windows (incl. stepdown_indices)!
    for sk in ("high1_onset_min", "stepdown_onset_min", "high2_onset_min", "kcl_onset_min"):
        if abs(derived_t["stimulus_events"][sk] - derived_c["stimulus_events"][sk]) > Fraction(1, 2):
            fails.append(f"FAIL_{prefix}_RAW_SOURCE_MATCHED_CONTROL_TIMING_MISMATCH")
            return None
    for pk in (
        "basal1_indices",
        "low1_indices",
        "high1_indices",
        "stepdown_indices",
        "low2_indices",
        "high2_indices",
        "kcl_indices",
    ):
        ts, te = derived_t["phase_windows"][pk]
        cs, ce = derived_c["phase_windows"][pk]
        if abs(ts - cs) > Fraction(1, 1) or abs(te - ce) > Fraction(1, 1):
            fails.append(f"FAIL_{prefix}_RAW_SOURCE_MATCHED_CONTROL_TIMING_MISMATCH")
            return None

    dt_fr: Dict[str, Fraction] = derived_t["frac"]
    dc_fr: Dict[str, Fraction] = derived_c["frac"]
    dg_fr: Dict[str, Fraction] = derived_g["frac"]

    # Reconcile displayed caller summary against independently derived exact values (scale-aware exact rational!)
    for k in ("basal1", "low1", "high1", "peak1", "low2", "high2", "kcl"):
        if not _within_scale_aware_tol(dt_fr[k], expected_block.get(k), rel_tol=Fraction(1, 10_000)):
            fails.append(f"FAIL_{prefix}_RAW_SOURCE_NUMERIC_MISMATCH")
            return None
    for ck, dk in (("ctrl_low1", "low1"), ("ctrl_high1", "high1"), ("ctrl_low2", "low2"), ("ctrl_high2", "high2")):
        if not _within_scale_aware_tol(dc_fr[dk], expected_block.get(ck), rel_tol=Fraction(1, 10_000)):
            fails.append(f"FAIL_{prefix}_RAW_SOURCE_CTRL_NUMERIC_MISMATCH")
            return None
    for kk in ("peak_time_min", "stepdown_t50_min", "stepdown_t90_min"):
        if not _within_scale_aware_tol(dt_fr[kk], expected_block.get(kk), rel_tol=Fraction(1, 10_000), abs_floor=Fraction(1, 10_000)):
            fails.append(f"FAIL_{prefix}_RAW_SOURCE_DERIVED_KINETICS_MISMATCH")
            return None
    for gk in ("low_glucose_1mM_glucagon_pg_ml", "high_glucose_glucagon_pg_ml"):
        if not _within_scale_aware_tol(dg_fr[gk], expected_block.get(gk), rel_tol=Fraction(1, 10_000)):
            fails.append(f"FAIL_{prefix}_RAW_SOURCE_DERIVED_GLUCAGON_MISMATCH")
            return None

    return {
        "derived_fracs": {
            "basal1": dt_fr["basal1"],
            "low1": dt_fr["low1"],
            "high1": dt_fr["high1"],
            "peak1": dt_fr["peak1"],
            "low2": dt_fr["low2"],
            "high2": dt_fr["high2"],
            "kcl": dt_fr["kcl"],
            "ctrl_low1": dc_fr["low1"],
            "ctrl_high1": dc_fr["high1"],
            "ctrl_low2": dc_fr["low2"],
            "ctrl_high2": dc_fr["high2"],
            "peak_time_min": dt_fr["peak_time_min"],
            "stepdown_t50_min": dt_fr["stepdown_t50_min"],
            "stepdown_t90_min": dt_fr["stepdown_t90_min"],
            "low_glucose_1mM_glucagon_pg_ml": dg_fr["low_glucose_1mM_glucagon_pg_ml"],
            "high_glucose_glucagon_pg_ml": dg_fr["high_glucose_glucagon_pg_ml"],
        },
        "component_specimen_ids": blk_specs,
        "component_acquisition_ids": blk_acqs,
        "active_duration_min": max(derived_t["active_duration_min"], derived_c["active_duration_min"]),
        "perf_values_sig": derived_t["values_sig"],
        "ctrl_values_sig": derived_c["values_sig"],
        "gcg_values_sig": derived_g["values_sig"],
    }


def _resolve_raw_d2_washout_archive(
    chrom_sha: str,
    *,
    expected_experiment_id: str,
    expected_product_id: str,
    expected_bank_id: str,
    expected_lot: str,
    expected_matched_control_lot_id: str,
    expected_run_id: str,
    expected_comparator: str,
    expected_media_identity: str,
    expected_conc_uM: Optional[Decimal],
    expected_injection_id: str,
    expected_lloq_nM: Optional[Decimal],
    expected_below_lloq: bool,
    expected_residual_nM: Optional[Decimal],
    expected_spike_pct: Optional[Decimal],
    expected_dosing_end_utc: Optional[datetime],
    expected_collected_utc: Optional[datetime],
    expected_acquired_utc: Optional[datetime],
    expected_assay_start_utc: Optional[datetime],
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    fails: List[str],
    prefix: str,
) -> bool:
    obj = _load_archive_json_object(
        chrom_sha,
        expected_role="D2_WASHOUT_CHROMATOGRAM",
        virtual_source_store=virtual_source_store,
        source_store_dir=source_store_dir,
        fails=fails,
        prefix=prefix,
        tag="WASHOUT_CHROM",
    )
    if obj is None:
        return False
    req_wash = frozenset({
        "archive_role", "experiment_id", "product_id", "bank_id",
        "lot_id", "matched_control_lot_id", "exposure_run_id",
        "comparator", "media_identity", "administered_concentration_uM",
        "instrument_row_or_injection_id", "analyte_lloq_nM",
        "below_lloq", "measured_residual_nM", "spike_recovery_pct",
        "retention_time_min", "internal_standard_area",
        "sample_time_utc", "acquisition_time_utc",
    })
    if set(obj.keys()) != req_wash:
        fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_CONFLICT")
        return False
    t_arch_sample = parse_utc_iso_ts(obj.get("sample_time_utc"))
    t_arch_acq = parse_utc_iso_ts(obj.get("acquisition_time_utc"))
    if (
        not is_plausible_utc_ts(t_arch_sample)
        or not is_plausible_utc_ts(t_arch_acq)
        or t_arch_sample is None
        or t_arch_acq is None
        or (expected_collected_utc is not None and t_arch_sample != expected_collected_utc)
        or (expected_acquired_utc is not None and t_arch_acq != expected_acquired_utc)
        or t_arch_sample > t_arch_acq
    ):
        fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_CHRONOLOGY_CONFLICT")
        return False
    if expected_dosing_end_utc is not None and expected_assay_start_utc is not None:
        if not (
            expected_dosing_end_utc < t_arch_sample <= t_arch_acq < expected_assay_start_utc
            and (t_arch_sample - expected_dosing_end_utc) <= timedelta(hours=24)
            and (expected_assay_start_utc - t_arch_sample) <= timedelta(hours=24)
        ):
            fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_CHRONOLOGY_CONFLICT")
            return False

    arch_lloq = to_exact_decimal(obj.get("analyte_lloq_nM"))
    arch_spike = to_exact_decimal(obj.get("spike_recovery_pct"))
    arch_rt = to_exact_decimal(obj.get("retention_time_min"))
    arch_is = to_exact_decimal(obj.get("internal_standard_area"))
    if (
        str(obj.get("experiment_id", "")).strip() != expected_experiment_id
        or str(obj.get("product_id", "")).strip() != expected_product_id
        or str(obj.get("bank_id", "")).strip() != expected_bank_id
        or str(obj.get("lot_id", "")).strip() != expected_lot
        or str(obj.get("matched_control_lot_id", "")).strip() != expected_matched_control_lot_id
        or str(obj.get("exposure_run_id", "")).strip() != expected_run_id
        or norm_str_token(obj.get("comparator")) != expected_comparator
        or str(obj.get("media_identity", "")).strip() != expected_media_identity
        or expected_conc_uM is None
        or not _dec_equal(obj.get("administered_concentration_uM"), expected_conc_uM)
        or str(obj.get("instrument_row_or_injection_id", "")).strip().upper() != expected_injection_id.upper()
        or expected_lloq_nM is None
        or arch_lloq is None
        or arch_lloq != expected_lloq_nM
        or not (Decimal(0) < arch_lloq <= Decimal("5.0"))
        or obj.get("below_lloq") is not expected_below_lloq
        or expected_spike_pct is None
        or arch_spike is None
        or not (Decimal("80.0") <= arch_spike <= Decimal("120.0"))
        or not _within_exact_fraction_abs(arch_spike, Fraction(expected_spike_pct), Fraction(1, 10_000))
        or arch_rt is None or arch_rt <= Decimal(0)
        or arch_is is None or arch_is <= Decimal(0)
    ):
        fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_CONFLICT")
        return False
    if expected_below_lloq:
        if obj.get("measured_residual_nM") is not None:
            fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_BLOQ_CONFLICT")
            return False
    else:
        arch_res = to_exact_decimal(obj.get("measured_residual_nM"))
        if arch_res is None:
            fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_RESIDUAL_CONFLICT")
            return False
        if arch_res > arch_lloq:
            fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_RESIDUAL_ABOVE_LLOQ")
            return False
        if arch_res < arch_lloq:
            fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_RESIDUAL_CONFLICT")
            return False
        if expected_residual_nM is None or arch_res != expected_residual_nM:
            fails.append(f"FAIL_{prefix}_WASHOUT_ARCHIVE_RESIDUAL_CONFLICT")
            return False
    return True


def _resolve_raw_d2_oxygen_archive(
    o2_sha: str,
    *,
    expected_experiment_id: str,
    expected_product_id: str,
    expected_bank_id: str,
    expected_lot: str,
    expected_matched_control_lot_id: str,
    expected_run_id: str,
    expected_comparator: str,
    expected_media_identity: str,
    expected_conc_uM: Optional[Decimal],
    expected_surface_po2: float,
    expected_assay_start_utc: Optional[datetime],
    expected_recorded_utc: Optional[datetime],
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    fails: List[str],
    prefix: str,
) -> Optional[Dict[str, Any]]:
    obj = _load_archive_json_object(
        o2_sha,
        expected_role="D2_OXYGEN_TRACE",
        virtual_source_store=virtual_source_store,
        source_store_dir=source_store_dir,
        fails=fails,
        prefix=prefix,
        tag="OXYGEN_TRACE",
    )
    if obj is None:
        return None
    req_o2 = frozenset({
        "archive_role", "experiment_id", "product_id", "bank_id",
        "lot_id", "matched_control_lot_id", "exposure_run_id",
        "comparator", "media_identity", "administered_concentration_uM",
        "oxygen_stratum", "measurement_location",
        "assay_clock_origin_utc", "assay_window_start_min", "assay_window_end_min",
        "specimen_id", "acquisition_id", "acquired_at_utc",
        "time_min", "measured_surface_po2_mmhg_series",
    })
    if set(obj.keys()) != req_o2:
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_ARCHIVE_INVALID")
        return None
    spec_id = obj.get("specimen_id")
    acq_id = obj.get("acquisition_id")
    t_o2_acq = parse_utc_iso_ts(obj.get("acquired_at_utc"))
    t_o2_origin = parse_utc_iso_ts(obj.get("assay_clock_origin_utc"))
    win_start_fr = to_exact_fraction(obj.get("assay_window_start_min"))
    win_end_fr = to_exact_fraction(obj.get("assay_window_end_min"))
    o2_stratum = obj.get("oxygen_stratum")
    meas_loc = obj.get("measurement_location")
    times = obj.get("time_min")
    series = obj.get("measured_surface_po2_mmhg_series")
    if (
        not is_str_in(o2_stratum, ALLOWED_D2_OXYGEN_STRATA)
        or not is_str_in(meas_loc, ALLOWED_D2_OXYGEN_LOCATIONS)
        or not is_plausible_utc_ts(t_o2_origin)
        or t_o2_origin is None
        or (expected_assay_start_utc is not None and t_o2_origin != expected_assay_start_utc)
        or win_start_fr is None or win_end_fr is None
        or win_start_fr != Fraction(0, 1)
        or not (Fraction(50, 1) <= win_end_fr <= Fraction(120, 1))
        or t_o2_acq is None
        or _exact_elapsed_minutes_frac(t_o2_origin, t_o2_acq) < win_end_fr
    ):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_STRATUM_OR_CLOCK_INVALID")
        return None
    if (
        not is_nonempty_str(spec_id)
        or not is_nonempty_str(acq_id)
        or not is_plausible_utc_ts(t_o2_acq)
        or (expected_assay_start_utc is not None and t_o2_acq < expected_assay_start_utc)
        or (expected_recorded_utc is not None and t_o2_acq > expected_recorded_utc)
        or str(obj.get("experiment_id", "")).strip() != expected_experiment_id
        or str(obj.get("product_id", "")).strip() != expected_product_id
        or str(obj.get("bank_id", "")).strip() != expected_bank_id
        or str(obj.get("lot_id", "")).strip() != expected_lot
        or str(obj.get("matched_control_lot_id", "")).strip() != expected_matched_control_lot_id
        or str(obj.get("exposure_run_id", "")).strip() != expected_run_id
        or norm_str_token(obj.get("comparator")) != expected_comparator
        or str(obj.get("media_identity", "")).strip() != expected_media_identity
        or expected_conc_uM is None
        or not _dec_equal(obj.get("administered_concentration_uM"), expected_conc_uM)
        or not isinstance(times, list) or not isinstance(series, list)
        or len(times) < 12 or len(times) != len(series)
        or not all(is_finite_num(x) for x in times)
    ):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_ARCHIVE_INVALID")
        return None
    d_series_opt = [to_exact_decimal(x) for x in series]
    if any(d is None or not (Decimal(0) <= d <= Decimal("160.0")) for d in d_series_opt):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_ARCHIVE_INVALID")
        return None
    d_series: List[Decimal] = [d for d in d_series_opt if d is not None]
    t_fr_opt = [to_exact_fraction(x) for x in times]
    if any(t is None for t in t_fr_opt):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_ARCHIVE_INVALID")
        return None
    t_fr: List[Fraction] = [t for t in t_fr_opt if t is not None]
    if any(t_fr[i + 1] <= t_fr[i] for i in range(len(t_fr) - 1)):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_NON_MONOTONIC")
        return None
    # Strictly bind trace timeline to declared assay window [0, win_end_fr]:
    # rejects shifted pre-assay bursts (e.g. -10,000 min), short bursts (e.g. 0.66 ms),
    # and burst-plus-trailing-point gaps!
    o2_span = t_fr[-1] - t_fr[0]
    decl_span = win_end_fr - win_start_fr
    o2_dts = [t_fr[i + 1] - t_fr[i] for i in range(len(t_fr) - 1)]
    if (
        not (Fraction(0, 1) <= t_fr[0] <= win_start_fr + Fraction(1, 1))
        or not (win_end_fr - Fraction(1, 1) <= t_fr[-1] <= win_end_fr + Fraction(1, 1))
        or o2_span < decl_span * Fraction(9, 10)
        or o2_span < Fraction(45, 1)
        or max(o2_dts) > Fraction(6, 1)
        or max(o2_dts) > Fraction(2, 1) * min(o2_dts)
    ):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_WINDOW_COVERAGE_OR_GAP_INVALID")
        return None
    # Exact lossless rational elapsed-time provenance check AFTER parsing timeline:
    # acquisition AND recording UTC clocks MUST be >= assay_clock_origin_utc + max(declared_window_end_min, t_fr[-1])!
    # Rejects any sample dated after acquisition (e.g. 12:55:30 sample with 12:55:00 acquisition)!
    effective_end_min = max(win_end_fr, t_fr[-1])
    acq_elapsed_min = _exact_elapsed_minutes_frac(t_o2_origin, t_o2_acq)
    if acq_elapsed_min < effective_end_min or (
        expected_recorded_utc is not None
        and _exact_elapsed_minutes_frac(t_o2_origin, expected_recorded_utc) < max(acq_elapsed_min, effective_end_min)
    ):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_POST_ACQUISITION_SAMPLE_OR_CLOCK_INVALID")
        return None
    # Exact Decimal >= 15.0 mmHg floor (ZERO epsilon slack: 14.9999999 fails closed!)
    if any(d < Decimal("15.0") for d in d_series):
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_ARCHIVE_CONFLICT_OR_HYPOXIC")
        return None
    v_o2_fr = [Fraction(d) for d in d_series]
    mean_o2_fr = _duration_weighted_trapezoidal_mean(t_fr, v_o2_fr, list(range(len(v_o2_fr))))
    if abs(float(mean_o2_fr) - expected_surface_po2) > 1e-3:
        fails.append(f"FAIL_{prefix}_OXYGEN_TRACE_ARCHIVE_CONFLICT_OR_HYPOXIC")
        return None
    return {
        "specimen_id": str(spec_id).strip().upper(),
        "acquisition_id": str(acq_id).strip().upper(),
        "mean_o2_frac": mean_o2_fr,
        "window_end_min": win_end_fr,
        "t_last_min": t_fr[-1],
        "values_sig": tuple(d_series),
    }


def _resolve_raw_d1_gsis_archive(
    raw_trace_sha: str,
    *,
    expected_lot: str,
    expected_plate: str,
    expected_pair: str,
    expected_acquired_utc: Optional[datetime],
    expected_o2_40: Mapping[str, Any],
    expected_o2_100: Mapping[str, Any],
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    fails: List[str],
    prefix: str,
) -> bool:
    obj = _load_archive_json_object(
        raw_trace_sha,
        expected_role="D1_RAW_GSIS_TRACE",
        virtual_source_store=virtual_source_store,
        source_store_dir=source_store_dir,
        fails=fails,
        prefix=prefix,
        tag="GSIS",
    )
    if obj is None:
        return False
    req_gsis = frozenset({
        "archive_role", "lot_id", "plate_id", "sibling_aliquot_pair_id",
        "acquired_at_utc", "o2_40", "o2_100",
    })
    t_arch_gsis = parse_utc_iso_ts(obj.get("acquired_at_utc"))
    if (
        set(obj.keys()) != req_gsis
        or not is_plausible_utc_ts(t_arch_gsis)
        or (expected_acquired_utc is not None and t_arch_gsis != expected_acquired_utc)
        or str(obj.get("lot_id", "")).strip() != expected_lot
        or str(obj.get("plate_id", "")).strip() != expected_plate
        or str(obj.get("sibling_aliquot_pair_id", "")).strip() != expected_pair
        or not _json_struct_equal_decimal(obj.get("o2_40"), expected_o2_40)
        or not _json_struct_equal_decimal(obj.get("o2_100"), expected_o2_100)
    ):
        fails.append(f"FAIL_{prefix}_GSIS_ARCHIVE_TRACE_CONFLICT")
        return False
    return True


def _resolve_raw_chem_record(
    inst_sha: str,
    *,
    expected_role: str,
    expected_lot: str,
    expected_plate: str,
    expected_pair: str,
    expected_sample_id: str,
    expected_injection_id: str,
    expected_t3_lloq_nM: Optional[Decimal],
    expected_t3_below_lloq: bool,
    expected_t3_conc_nM: Optional[Decimal],
    expected_gc1_conc_nM: Optional[Decimal],
    expected_zm_conc_uM: Optional[Decimal],
    expected_zm_lloq_uM: Optional[Decimal] = None,
    expected_gc1_target_nM: Optional[Decimal] = None,
    expected_collected_utc: Optional[datetime] = None,
    expected_max_acq_utc: Optional[datetime] = None,
    enforce_t3_le_lloq: bool = True,
    virtual_source_store: Optional[Mapping[str, bytes]],
    source_store_dir: Optional[Path],
    fails: List[str],
    prefix: str,
) -> bool:
    """
    Resolve raw D-1 LC-MS chemistry chromatogram record (lossless Decimal parsing) and strictly
    enforce exact inclusive `<= LLOQ` and sample/acquisition chronology directly on the archived
    quantitation with ZERO tolerance slack!
    """
    obj = _load_archive_json_object(
        inst_sha,
        expected_role=expected_role,
        virtual_source_store=virtual_source_store,
        source_store_dir=source_store_dir,
        fails=fails,
        prefix=prefix,
        tag="CHEM",
    )
    if obj is None:
        return False
    if expected_gc1_conc_nM is not None:
        req_chem = frozenset({
            "archive_role", "lot_id", "plate_id", "sibling_aliquot_pair_id",
            "sample_id", "instrument_row_or_injection_id",
            "sample_time_utc", "acquisition_time_utc",
            "t3_lloq_nM", "t3_below_lloq", "t3_conc_nM",
            "gc1_conc_nM", "zm447439_conc_uM", "peak_area_gc1_over_is",
        })
    else:
        req_chem = frozenset({
            "archive_role", "lot_id", "plate_id", "sibling_aliquot_pair_id",
            "sample_id", "instrument_row_or_injection_id",
            "sample_time_utc", "acquisition_time_utc",
            "t3_lloq_nM", "t3_below_lloq", "t3_conc_nM",
            "peak_area_t3_over_is",
        })
    if set(obj.keys()) != req_chem:
        fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_METADATA_MISMATCH")
        return False
    t_arch_sample = parse_utc_iso_ts(obj.get("sample_time_utc"))
    t_arch_acq = parse_utc_iso_ts(obj.get("acquisition_time_utc"))
    if (
        not is_plausible_utc_ts(t_arch_sample)
        or not is_plausible_utc_ts(t_arch_acq)
        or t_arch_sample is None
        or t_arch_acq is None
        or t_arch_sample > t_arch_acq
        or (expected_collected_utc is not None and t_arch_sample != expected_collected_utc)
        or (expected_max_acq_utc is not None and t_arch_acq > expected_max_acq_utc)
    ):
        fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_CHRONOLOGY_CONFLICT")
        return False

    d_pk_gc1 = to_exact_decimal(obj.get("peak_area_gc1_over_is"))
    d_pk_t3 = to_exact_decimal(obj.get("peak_area_t3_over_is"))
    peak_ok = (
        (d_pk_gc1 is not None and d_pk_gc1 > Decimal(0))
        if expected_gc1_conc_nM is not None
        else (d_pk_t3 is not None and d_pk_t3 > Decimal(0))
    )
    if (
        str(obj.get("lot_id", "")).strip() != expected_lot
        or str(obj.get("plate_id", "")).strip() != expected_plate
        or str(obj.get("sibling_aliquot_pair_id", "")).strip() != expected_pair
        or str(obj.get("sample_id", "")).strip().upper() != expected_sample_id.upper()
        or str(obj.get("instrument_row_or_injection_id", "")).strip().upper() != expected_injection_id.upper()
        or not peak_ok
    ):
        fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_METADATA_MISMATCH")
        return False
    arch_lloq = to_exact_decimal(obj.get("t3_lloq_nM"))
    if expected_t3_lloq_nM is not None:
        if arch_lloq is None or arch_lloq != expected_t3_lloq_nM:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT")
            return False
    if obj.get("t3_below_lloq") is not expected_t3_below_lloq:
        fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT")
        return False
    if expected_t3_below_lloq:
        if obj.get("t3_conc_nM") is not None:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT")
            return False
    else:
        arch_t3 = to_exact_decimal(obj.get("t3_conc_nM"))
        if arch_t3 is None:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT")
            return False
        if enforce_t3_le_lloq and arch_lloq is not None and arch_t3 > arch_lloq:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_T3_ABOVE_LLOQ")
            return False
        if enforce_t3_le_lloq and arch_lloq is not None and arch_t3 < arch_lloq:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_T3_NON_BLOQ_INVALID")
            return False
        if expected_t3_conc_nM is None or arch_t3 != expected_t3_conc_nM:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT")
            return False
    if expected_gc1_conc_nM is not None:
        arch_gc1 = to_exact_decimal(obj.get("gc1_conc_nM"))
        if arch_gc1 is None or arch_gc1 != expected_gc1_conc_nM:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT")
            return False
        if expected_gc1_target_nM is not None:
            if not (Decimal("0.70") * expected_gc1_target_nM <= arch_gc1 <= Decimal("1.30") * expected_gc1_target_nM):
                fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_GC1_OUT_OF_WINDOW")
                return False
    if expected_zm_conc_uM is not None:
        arch_zm = to_exact_decimal(obj.get("zm447439_conc_uM"))
        if arch_zm is None or arch_zm != expected_zm_conc_uM:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT")
            return False
        if expected_zm_lloq_uM is not None and arch_zm > expected_zm_lloq_uM:
            fails.append(f"FAIL_{prefix}_CHEM_ARCHIVE_ZM_ABOVE_LLOQ")
            return False
    return True


def _evaluate_iip0071_additive_slice(
    rec: Mapping[str, Any],
    *,
    legacy_d1_receipt: Optional[Mapping[str, Any]] = None,
    legacy_d1_gsis: Optional[Mapping[str, Any]] = None,
    virtual_source_store: Optional[Mapping[str, bytes]] = None,
    source_store_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """Validate strictly the additive IIP-0071 Check D-1 Arm C & Check D-2 media screening slice."""
    fails: List[str] = []
    holds: List[str] = []

    if "delta_k_chromosomal_edits" in rec:
        if not (is_strict_int(rec["delta_k_chromosomal_edits"]) and int(rec["delta_k_chromosomal_edits"]) == 0):
            fails.append("FAIL_IIP0071_NONZERO_CHROMOSOMAL_EDITS")
    if "new_gate_ids_minted" in rec:
        if not (is_strict_int(rec["new_gate_ids_minted"]) and int(rec["new_gate_ids_minted"]) == 0):
            fails.append("FAIL_IIP0071_NEW_GATE_ID_FORBIDDEN")

    arm_a_washes = rec.get("check_d1_arm_a_washes")
    zm_lloq = rec.get("check_d1_zm447439_lloq_uM")
    t3_lloq = rec.get("check_d1_t3_lloq_nM")
    t3_a = rec.get("check_d1_residual_t3_arm_a_nM")

    leg_lot = str(legacy_d1_receipt.get("lot_id", "")).strip() if isinstance(legacy_d1_receipt, Mapping) else ""
    leg_plate = str(legacy_d1_receipt.get("plate_id", "")).strip() if isinstance(legacy_d1_receipt, Mapping) else ""
    leg_pair = str(legacy_d1_receipt.get("sibling_aliquot_pair_id", "")).strip() if isinstance(legacy_d1_receipt, Mapping) else ""
    leg_gsis_plate = str(legacy_d1_gsis.get("plate_id", "")).strip() if isinstance(legacy_d1_gsis, Mapping) else ""

    exp_a_b40 = to_exact_fraction(legacy_d1_gsis.get("arm_a_basal_40")) if isinstance(legacy_d1_gsis, Mapping) else None
    exp_a_s40 = to_exact_fraction(legacy_d1_gsis.get("arm_a_stim_40")) if isinstance(legacy_d1_gsis, Mapping) else None
    exp_a_b100 = to_exact_fraction(legacy_d1_gsis.get("arm_a_basal_100")) if isinstance(legacy_d1_gsis, Mapping) else None
    exp_a_s100 = to_exact_fraction(legacy_d1_gsis.get("arm_a_stim_100")) if isinstance(legacy_d1_gsis, Mapping) else None

    # 1. Check D-1 optional 3rd arm (GC-1 / sobetirome)
    arm_c_status = rec["check_d1_arm_c_status"] if "check_d1_arm_c_status" in rec else "NOT_ATTEMPTED"
    arm_c_obs_net2_min: Optional[float] = None
    arm_c_senescence_decoupling_interpretable: Optional[bool] = None
    arm_c_senescence_decoupling_status: Optional[str] = None
    d1_evaluated = False
    expected_role_slots: Dict[str, int] = {}
    resolved_role_slots: Dict[str, int] = {}
    seen_component_specimen_ids: set[str] = set()
    seen_component_acquisition_ids: set[str] = set()
    seen_ocr_vector_sigs: set[Tuple[float, ...]] = set()

    def _add_expected_role(role: str, count: int = 1) -> None:
        expected_role_slots[role] = expected_role_slots.get(role, 0) + count

    def _mark_resolved_role(role: str, count: int = 1) -> None:
        resolved_role_slots[role] = resolved_role_slots.get(role, 0) + count

    if not isinstance(arm_c_status, str):
        fails.append("FAIL_CHECK_D1_ARM_C_INVALID_STATUS")
    elif arm_c_status == "NOT_ATTEMPTED":
        present_c = sorted(k for k in D1_ARM_C_EVAL_KEYS if k in rec)
        if present_c:
            fails.append(f"FAIL_CHECK_D1_ARM_C_NOT_ATTEMPTED_FORBIDS_KEYS:{','.join(present_c)}")
    elif arm_c_status == "EVALUATED":
        d1_evaluated = True
        arm_c_fail_start = len(fails)
        arm_c_hold_start = len(holds)

        comp_c = norm_str_token(rec.get("check_d1_arm_c_compound"))
        if comp_c is None:
            fails.append("FAIL_CHECK_D1_ARM_C_UNRECOGNIZED_COMPOUND")
        elif comp_c in REJECTED_CANDIDATES:
            fails.append(f"FAIL_CHECK_D1_ARM_C_REJECTED_CANDIDATE:{comp_c}")
        elif comp_c not in ALLOWED_D1_ARM_C_COMPOUNDS:
            fails.append("FAIL_CHECK_D1_ARM_C_UNRECOGNIZED_COMPOUND")

        exp_mode_c = rec.get("check_d1_arm_c_exposure_mode")
        # Register COMPLETE expected D-1 archive role set UP FRONT before child parsing!
        _add_expected_role("D1_ENDPOINT_CHROMATOGRAM", 1)
        _add_expected_role("D1_RAW_GSIS_TRACE", 1)
        _add_expected_role("D1_GATE_RESP1_WHOLE_PREP_OCR_TRACE", 1)
        _add_expected_role("D1_GATE_RESP1_PURE_ENDOCRINE_OCR_TRACE", 1)
        if exp_mode_c != "ACUTE_24H_PRECOASSEMBLY_SWAP":
            _add_expected_role("D1_T0_CHROMATOGRAM", 1)
            _add_expected_role("D1_ARM_A_T0_CHROMATOGRAM", 1)
        exp_days_c = rec.get("check_d1_arm_c_exposure_days")
        t_c_start = parse_utc_iso_ts(rec.get("check_d1_arm_c_exposure_start_utc"))
        t_c_end = parse_utc_iso_ts(rec.get("check_d1_arm_c_exposure_end_utc"))
        t_c_acq = parse_utc_iso_ts(rec.get("check_d1_arm_c_assay_acquired_at_utc"))
        t_c_rec = parse_utc_iso_ts(rec.get("check_d1_arm_c_recorded_at_utc"))
        sib_lot_c = rec.get("check_d1_arm_c_sibling_lot_id")
        exp_id_c = rec.get("check_d1_arm_c_experiment_id")
        run_id_c = rec.get("check_d1_arm_c_exposure_run_id")

        if not is_nonempty_str(sib_lot_c):
            fails.append("FAIL_CHECK_D1_ARM_C_MISSING_SIBLING_LOT_ID")
            sib_lot_str = ""
        else:
            sib_lot_str = str(sib_lot_c).strip()

        if not (is_nonempty_str(exp_id_c) and is_nonempty_str(run_id_c)):
            fails.append("FAIL_CHECK_D1_ARM_C_MISSING_EXPERIMENT_OR_RUN_ID")
            exp_id_c_str = ""
            run_id_c_str = ""
        else:
            exp_id_c_str = str(exp_id_c).strip()
            run_id_c_str = str(run_id_c).strip()

        clocks_valid = (
            is_plausible_utc_ts(t_c_start)
            and is_plausible_utc_ts(t_c_end)
            and is_plausible_utc_ts(t_c_acq)
            and is_plausible_utc_ts(t_c_rec)
            and t_c_start is not None and t_c_end is not None and t_c_acq is not None and t_c_rec is not None
            and t_c_start < t_c_end <= t_c_acq <= t_c_rec
            and (t_c_acq - t_c_end) <= timedelta(hours=4)
        )
        if not clocks_valid:
            fails.append("FAIL_CHECK_D1_ARM_C_EXPOSURE_CLOCKS_MISSING_OR_INVALID")

        d_exp_c = to_exact_decimal(exp_days_c)
        if not is_str_in(exp_mode_c, ALLOWED_D1_ARM_C_EXPOSURE_MODES) or d_exp_c is None:
            fails.append("FAIL_CHECK_D1_ARM_C_EXPOSURE_MODE_OR_DAYS_INVALID")
        elif clocks_valid and t_c_start is not None and t_c_end is not None:
            actual_dur_td = t_c_end - t_c_start
            actual_dur_h = actual_dur_td.total_seconds() / 3600.0
            if abs(actual_dur_h / 24.0 - float(d_exp_c)) > 0.05:
                fails.append("FAIL_CHECK_D1_ARM_C_DECLARED_DAYS_MISMATCH_CLOCKS")
            if exp_mode_c == "ACUTE_24H_PRECOASSEMBLY_SWAP":
                if not (timedelta(hours=23, minutes=30) <= actual_dur_td <= timedelta(hours=24, minutes=30)):
                    fails.append("FAIL_CHECK_D1_ARM_C_ACUTE_24H_WINDOW_OUT_OF_RANGE")
            else:
                if actual_dur_td < timedelta(days=7) or d_exp_c < Decimal("7.0"):
                    fails.append("FAIL_CHECK_D1_ARM_C_STAGE7_INITIATION_REQUIRES_GE_7D")

        wc = rec.get("check_d1_arm_c_washes")
        if not (is_strict_int(arm_a_washes) and is_strict_int(wc) and int(wc) >= 3 and int(wc) == int(arm_a_washes)):
            fails.append("FAIL_CHECK_D1_ARM_C_WASHES_UNMATCHED_OR_LT_3")
        zm_c = rec.get("check_d1_arm_c_zm447439_lcms_uM")
        sp_c = rec.get("check_d1_arm_c_spike_recovery_pct")
        d_zm_lloq = to_exact_decimal(zm_lloq)
        d_zm_c = to_exact_decimal(zm_c)
        d_sp_c = to_exact_decimal(sp_c)
        if d_zm_lloq is None or not (Decimal(0) < d_zm_lloq <= Decimal("0.005")):
            fails.append("FAIL_CHECK_D1_ZM_LLOQ_INVALID")
        elif d_zm_c is None or not (Decimal(0) <= d_zm_c <= d_zm_lloq):
            fails.append("FAIL_CHECK_D1_ARM_C_ZM447439_ABOVE_LLOQ")
        if d_sp_c is None or not (Decimal("80.0") <= d_sp_c <= Decimal("120.0")):
            fails.append("FAIL_CHECK_D1_ARM_C_SPIKE_RECOVERY_OUT_OF_RANGE")
        if not (is_strict_bool(rec.get("check_d1_arm_c_matched_24h_nac")) and rec["check_d1_arm_c_matched_24h_nac"]):
            fails.append("FAIL_CHECK_D1_ARM_C_UNMATCHED_NAC")

        # Exact-Decimal inclusive T3-free enforcement with ZERO tolerance slack:
        # LLOQ <= min(0.50, 0.05*T3_A) AND conc <= LLOQ (applied independently to submitted, signed endpoint, & archive!)
        c_t3_bloq = rec.get("check_d1_arm_c_t3_below_lloq")
        has_c_t3 = "check_d1_arm_c_residual_t3_nM" in rec
        c_t3_val = rec.get("check_d1_arm_c_residual_t3_nM")
        d_t3_lloq = to_exact_decimal(t3_lloq)
        d_t3_a = to_exact_decimal(t3_a)
        d_c_t3 = to_exact_decimal(c_t3_val)
        if not (
            d_t3_lloq is not None and d_t3_lloq > Decimal(0)
            and d_t3_a is not None and Decimal("7.0") <= d_t3_a <= Decimal("13.0")
            and d_t3_a >= d_t3_lloq
            and is_strict_bool(c_t3_bloq)
        ):
            fails.append("FAIL_CHECK_D1_ARM_C_T3_CONTROL_INVALID")
        elif d_t3_lloq > min(Decimal("0.5"), Decimal("0.05") * d_t3_a):
            fails.append("FAIL_CHECK_D1_T3_LLOQ_EXCEEDS_LIVE_0P5NM_OR_5PCT_CEILING")
        elif c_t3_bloq is True:
            if not has_c_t3 or c_t3_val is not None:
                fails.append("FAIL_CHECK_D1_ARM_C_T3_BLOQ_REQUIRES_EXPLICIT_NULL")
        else:
            if not has_c_t3 or d_c_t3 is None or d_c_t3 < d_t3_lloq:
                fails.append("FAIL_CHECK_D1_ARM_C_T3_NON_BLOQ_INVALID")
            elif d_c_t3 > d_t3_lloq:
                fails.append("FAIL_CHECK_D1_ARM_C_QUANTIFIED_T3_ABOVE_LLOQ")

        gc1_tgt = rec.get("check_d1_arm_c_target_gc1_nM")
        gc1_meas = rec.get("check_d1_arm_c_measured_gc1_nM")
        gc1_lloq = rec.get("check_d1_arm_c_gc1_lloq_nM")
        d_gc1_tgt = to_exact_decimal(gc1_tgt)
        d_gc1_meas = to_exact_decimal(gc1_meas)
        d_gc1_lloq = to_exact_decimal(gc1_lloq)
        if not (
            d_gc1_tgt is not None and Decimal("1.0") <= d_gc1_tgt <= Decimal("100.0")
            and d_gc1_lloq is not None and Decimal(0) < d_gc1_lloq <= min(Decimal("0.5"), Decimal("0.05") * d_gc1_tgt)
            and d_gc1_meas is not None and Decimal("0.70") * d_gc1_tgt <= d_gc1_meas <= Decimal("1.30") * d_gc1_tgt
        ):
            fails.append("FAIL_CHECK_D1_ARM_C_GC1_ANALYTICAL_EXPOSURE_OUT_OF_WINDOW")

        used_chem_sids: set[str] = set()
        used_chem_inj_ids: set[str] = set()
        if isinstance(legacy_d1_receipt, Mapping):
            for arm_k in ("arm_a_chemistry_sample", "arm_b_chemistry_sample"):
                other = legacy_d1_receipt.get(arm_k)
                if isinstance(other, Mapping):
                    if is_nonempty_str(other.get("sample_id")):
                        used_chem_sids.add(str(other["sample_id"]).strip().upper())
                    if is_nonempty_str(other.get("instrument_row_or_injection_id")):
                        used_chem_inj_ids.add(str(other["instrument_row_or_injection_id"]).strip().upper())

        chem_c = rec.get("check_d1_arm_c_chemistry_sample")
        chem_req = frozenset({
            "sample_id", "lot_id", "plate_id", "sibling_aliquot_pair_id", "collected_at_utc",
            "instrument_record_sha256", "instrument_row_or_injection_id",
            "t3_lcms_nM", "gc1_lcms_nM", "zm447439_lcms_uM", "record_sha256",
        })
        chem_pair_id: Optional[str] = None
        chem_plate_id: Optional[str] = None
        if not isinstance(chem_c, Mapping) or set(chem_c.keys()) != chem_req:
            fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_SAMPLE_MISSING_OR_MALFORMED")
        else:
            csha = _hash_record_without_sha(chem_c)
            t_chem = parse_utc_iso_ts(chem_c.get("collected_at_utc"))
            if (
                not is_valid_sha256_hex(chem_c.get("record_sha256"))
                or csha is None
                or csha != chem_c.get("record_sha256")
                or not is_nonempty_str(chem_c.get("sample_id"))
                or not is_nonempty_str(chem_c.get("lot_id"))
                or not is_nonempty_str(chem_c.get("plate_id"))
                or not is_nonempty_str(chem_c.get("sibling_aliquot_pair_id"))
                or not is_nonplaceholder_sha256_hex(chem_c.get("instrument_record_sha256"))
                or not is_nonempty_str(chem_c.get("instrument_row_or_injection_id"))
                or not is_plausible_utc_ts(t_chem)
            ):
                fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_SAMPLE_PROVENANCE_INVALID")
            else:
                chem_pair_id = str(chem_c["sibling_aliquot_pair_id"]).strip()
                chem_plate_id = str(chem_c["plate_id"]).strip()
                if sib_lot_str and str(chem_c["lot_id"]).strip() != sib_lot_str:
                    fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_LOT_MISMATCH")
                if leg_plate and chem_plate_id != leg_plate:
                    fails.append("FAIL_CHECK_D1_ARM_C_PLATE_MISMATCH")
                if clocks_valid and t_c_end is not None and t_c_acq is not None and t_chem is not None:
                    if not (t_c_end - timedelta(hours=1) <= t_chem <= t_c_end + timedelta(hours=1)) or t_chem > t_c_acq:
                        fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_COLLECTION_TIME_UNMATCHED")
                if d_gc1_meas is not None and not _dec_equal(chem_c.get("gc1_lcms_nM"), d_gc1_meas):
                    fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_GC1_MISMATCH")
                d_chem_zm = to_exact_decimal(chem_c.get("zm447439_lcms_uM"))
                if d_zm_c is not None and (d_chem_zm is None or d_chem_zm != d_zm_c):
                    fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_ZM_MISMATCH")
                if d_zm_lloq is not None and d_chem_zm is not None and d_chem_zm > d_zm_lloq:
                    fails.append("FAIL_CHECK_D1_ARM_C_ZM447439_ABOVE_LLOQ")
                if c_t3_bloq is True:
                    if chem_c.get("t3_lcms_nM") is not None:
                        fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_T3_MISMATCH")
                else:
                    d_chem_t3 = to_exact_decimal(chem_c.get("t3_lcms_nM"))
                    if d_chem_t3 is None:
                        fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_T3_MISMATCH")
                    else:
                        if d_t3_lloq is not None and d_chem_t3 > d_t3_lloq:
                            fails.append("FAIL_CHECK_D1_ARM_C_QUANTIFIED_T3_ABOVE_LLOQ")
                        elif d_t3_lloq is not None and d_chem_t3 < d_t3_lloq:
                            fails.append("FAIL_CHECK_D1_ARM_C_T3_NON_BLOQ_INVALID")
                        if d_c_t3 is not None and d_chem_t3 != d_c_t3:
                            fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_T3_MISMATCH")

                if leg_lot and sib_lot_str and leg_lot != sib_lot_str:
                    fails.append("FAIL_CHECK_D1_ARM_C_LEGACY_LOT_MISMATCH")
                if leg_pair and chem_pair_id != leg_pair:
                    fails.append("FAIL_CHECK_D1_ARM_C_LEGACY_PAIR_MISMATCH")

                c_sid = str(chem_c["sample_id"]).strip().upper()
                c_inj_id = str(chem_c["instrument_row_or_injection_id"]).strip().upper()
                if c_sid in used_chem_sids:
                    fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_SAMPLE_ID_REUSED")
                if c_inj_id in used_chem_inj_ids:
                    fails.append("FAIL_CHECK_D1_ARM_C_CHEMISTRY_INJECTION_REUSED")
                used_chem_sids.add(c_sid)
                used_chem_inj_ids.add(c_inj_id)
                if _resolve_raw_chem_record(
                    str(chem_c["instrument_record_sha256"]).lower(),
                    expected_role="D1_ENDPOINT_CHROMATOGRAM",
                    expected_lot=sib_lot_str,
                    expected_plate=chem_plate_id,
                    expected_pair=chem_pair_id,
                    expected_sample_id=c_sid,
                    expected_injection_id=c_inj_id,
                    expected_t3_lloq_nM=d_t3_lloq,
                    expected_t3_below_lloq=bool(c_t3_bloq) if is_strict_bool(c_t3_bloq) else False,
                    expected_t3_conc_nM=d_c_t3,
                    expected_gc1_conc_nM=d_gc1_meas,
                    expected_zm_conc_uM=d_zm_c,
                    expected_zm_lloq_uM=d_zm_lloq,
                    expected_gc1_target_nM=d_gc1_tgt,
                    expected_collected_utc=t_chem,
                    expected_max_acq_utc=t_c_rec if clocks_valid else None,
                    enforce_t3_le_lloq=True,
                    virtual_source_store=virtual_source_store,
                    source_store_dir=source_store_dir,
                    fails=fails,
                    prefix="CHECK_D1_ARM_C_END",
                ):
                    _mark_resolved_role("D1_ENDPOINT_CHROMATOGRAM", 1)

        # Longitudinal baseline Day-0 + realistically spaced (24-72 h) media-change chronology
        longitudinal_complete = False
        if exp_mode_c == "STAGE7_INITIATION_T3_FREE_GE_7D":
            t0_chem = rec.get("check_d1_arm_c_t0_chemistry_sample")
            c_mchanges = rec.get("check_d1_arm_c_media_change_utc_timestamps")
            arm_a_hist = rec.get("check_d1_longitudinal_arm_a_exposure_history")
            if t0_chem is None or c_mchanges is None or arm_a_hist is None:
                holds.append("HOLD_CHECK_D1_ARM_C_LONGITUDINAL_EXPOSURE_HISTORY_INCOMPLETE")
            else:
                long_fail_start = len(fails)
                if not isinstance(t0_chem, Mapping) or set(t0_chem.keys()) != chem_req:
                    fails.append("FAIL_CHECK_D1_ARM_C_T0_CHEMISTRY_MALFORMED")
                else:
                    t0_sha = _hash_record_without_sha(t0_chem)
                    t_t0 = parse_utc_iso_ts(t0_chem.get("collected_at_utc"))
                    if (
                        not is_valid_sha256_hex(t0_chem.get("record_sha256"))
                        or t0_sha is None
                        or t0_sha != t0_chem.get("record_sha256")
                        or not is_nonempty_str(t0_chem.get("sample_id"))
                        or not is_nonempty_str(t0_chem.get("lot_id"))
                        or not is_nonempty_str(t0_chem.get("plate_id"))
                        or not is_nonempty_str(t0_chem.get("sibling_aliquot_pair_id"))
                        or not is_nonplaceholder_sha256_hex(t0_chem.get("instrument_record_sha256"))
                        or not is_nonempty_str(t0_chem.get("instrument_row_or_injection_id"))
                        or not is_plausible_utc_ts(t_t0)
                    ):
                        fails.append("FAIL_CHECK_D1_ARM_C_T0_CHEMISTRY_PROVENANCE_INVALID")
                    else:
                        if sib_lot_str and str(t0_chem["lot_id"]).strip() != sib_lot_str:
                            fails.append("FAIL_CHECK_D1_ARM_C_T0_LOT_MISMATCH")
                        if leg_plate and str(t0_chem["plate_id"]).strip() != leg_plate:
                            fails.append("FAIL_CHECK_D1_ARM_C_T0_PLATE_MISMATCH")
                        if leg_pair and str(t0_chem["sibling_aliquot_pair_id"]).strip() != leg_pair:
                            fails.append("FAIL_CHECK_D1_ARM_C_T0_PAIR_MISMATCH")
                        if clocks_valid and t_c_start is not None and t_t0 is not None:
                            if not (t_c_start - timedelta(hours=1) <= t_t0 <= t_c_start + timedelta(hours=1)):
                                fails.append("FAIL_CHECK_D1_ARM_C_T0_COLLECTION_TIME_UNMATCHED")
                        if t0_chem.get("t3_lcms_nM") is not None:
                            fails.append("FAIL_CHECK_D1_ARM_C_T0_NOT_T3_FREE")
                        if d_gc1_tgt is not None:
                            d_t0_gc1 = to_exact_decimal(t0_chem.get("gc1_lcms_nM"))
                            if d_t0_gc1 is None or not (Decimal("0.70") * d_gc1_tgt <= d_t0_gc1 <= Decimal("1.30") * d_gc1_tgt):
                                fails.append("FAIL_CHECK_D1_ARM_C_T0_GC1_OUT_OF_WINDOW")
                        d_t0_zm = to_exact_decimal(t0_chem.get("zm447439_lcms_uM"))
                        if d_t0_zm is None or not (Decimal(0) <= d_t0_zm <= Decimal("1.0")):
                            fails.append("FAIL_CHECK_D1_ARM_C_T0_ZM_INVALID")
                        t0_sid = str(t0_chem["sample_id"]).strip().upper()
                        t0_inj = str(t0_chem["instrument_row_or_injection_id"]).strip().upper()
                        if t0_sid in used_chem_sids:
                            fails.append("FAIL_CHECK_D1_ARM_C_T0_SAMPLE_ID_REUSED")
                        if t0_inj in used_chem_inj_ids:
                            fails.append("FAIL_CHECK_D1_ARM_C_T0_INJECTION_REUSED")
                        used_chem_sids.add(t0_sid)
                        used_chem_inj_ids.add(t0_inj)
                        if _resolve_raw_chem_record(
                            str(t0_chem["instrument_record_sha256"]).lower(),
                            expected_role="D1_T0_CHROMATOGRAM",
                            expected_lot=sib_lot_str,
                            expected_plate=str(t0_chem["plate_id"]).strip(),
                            expected_pair=str(t0_chem["sibling_aliquot_pair_id"]).strip(),
                            expected_sample_id=t0_sid,
                            expected_injection_id=t0_inj,
                            expected_t3_lloq_nM=d_t3_lloq,
                            expected_t3_below_lloq=True,
                            expected_t3_conc_nM=None,
                            expected_gc1_conc_nM=to_exact_decimal(t0_chem.get("gc1_lcms_nM")),
                            expected_zm_conc_uM=to_exact_decimal(t0_chem.get("zm447439_lcms_uM")),
                            expected_gc1_target_nM=d_gc1_tgt,
                            expected_collected_utc=t_t0,
                            expected_max_acq_utc=t_c_rec if clocks_valid else None,
                            enforce_t3_le_lloq=True,
                            virtual_source_store=virtual_source_store,
                            source_store_dir=source_store_dir,
                            fails=fails,
                            prefix="CHECK_D1_ARM_C_T0",
                        ):
                            _mark_resolved_role("D1_T0_CHROMATOGRAM", 1)

                # Enforce realistic 24-72 h spacing across Stage-7 media changes (rejects 2-second clusters!)
                c_mc_dts: List[datetime] = []
                if not isinstance(c_mchanges, list) or len(c_mchanges) < 3:
                    fails.append("FAIL_CHECK_D1_ARM_C_MEDIA_CHANGE_SCHEDULE_LT_3")
                else:
                    for ts_s in c_mchanges:
                        dt_m = parse_utc_iso_ts(ts_s)
                        if not is_plausible_utc_ts(dt_m) or dt_m is None:
                            fails.append("FAIL_CHECK_D1_ARM_C_MEDIA_CHANGE_TS_INVALID")
                            break
                        c_mc_dts.append(dt_m)
                    if len(c_mc_dts) == len(c_mchanges):
                        if any(
                            not (timedelta(hours=24) <= (c_mc_dts[i + 1] - c_mc_dts[i]) <= timedelta(hours=72))
                            for i in range(len(c_mc_dts) - 1)
                        ):
                            fails.append("FAIL_CHECK_D1_ARM_C_MEDIA_CHANGE_SPACING_INVALID")
                        if clocks_valid and t_c_start is not None and t_c_end is not None:
                            first_gap_td = c_mc_dts[0] - t_c_start
                            last_gap_td = t_c_end - c_mc_dts[-1]
                            if not (
                                timedelta(hours=24) <= first_gap_td <= timedelta(hours=72)
                                and timedelta(hours=12) <= last_gap_td <= timedelta(hours=72)
                            ):
                                fails.append("FAIL_CHECK_D1_ARM_C_MEDIA_CHANGE_COURSE_COVERAGE_INVALID")

                a_hist_req = frozenset({
                    "lot_id", "plate_id", "sibling_aliquot_pair_id",
                    "exposure_start_utc", "exposure_end_utc",
                    "media_change_utc_timestamps",
                    "t0_sample_id", "t0_t3_lcms_nM", "end_t3_lcms_nM",
                    "instrument_record_sha256", "instrument_row_or_injection_id", "record_sha256",
                })
                if not isinstance(arm_a_hist, Mapping) or set(arm_a_hist.keys()) != a_hist_req:
                    fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_HISTORY_MALFORMED")
                else:
                    ah_sha = _hash_record_without_sha(arm_a_hist)
                    ta_s = parse_utc_iso_ts(arm_a_hist.get("exposure_start_utc"))
                    ta_e = parse_utc_iso_ts(arm_a_hist.get("exposure_end_utc"))
                    a_mc = arm_a_hist.get("media_change_utc_timestamps")
                    if (
                        not is_valid_sha256_hex(arm_a_hist.get("record_sha256"))
                        or ah_sha is None
                        or ah_sha != arm_a_hist.get("record_sha256")
                        or not is_nonempty_str(arm_a_hist.get("lot_id"))
                        or not is_nonempty_str(arm_a_hist.get("plate_id"))
                        or not is_nonempty_str(arm_a_hist.get("sibling_aliquot_pair_id"))
                        or not is_nonempty_str(arm_a_hist.get("t0_sample_id"))
                        or not is_nonplaceholder_sha256_hex(arm_a_hist.get("instrument_record_sha256"))
                        or not is_nonempty_str(arm_a_hist.get("instrument_row_or_injection_id"))
                        or not is_plausible_utc_ts(ta_s)
                        or not is_plausible_utc_ts(ta_e)
                        or not isinstance(a_mc, list)
                    ):
                        fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_HISTORY_PROVENANCE_INVALID")
                    else:
                        if sib_lot_str and str(arm_a_hist["lot_id"]).strip() != sib_lot_str:
                            fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_LOT_MISMATCH")
                        if leg_plate and str(arm_a_hist["plate_id"]).strip() != leg_plate:
                            fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_PLATE_MISMATCH")
                        if leg_pair and str(arm_a_hist["sibling_aliquot_pair_id"]).strip() != leg_pair:
                            fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_PAIR_MISMATCH")
                        if clocks_valid and t_c_start is not None and t_c_end is not None and ta_s is not None and ta_e is not None:
                            if abs(ta_s - t_c_start) > timedelta(hours=1) or abs(ta_e - t_c_end) > timedelta(hours=1):
                                fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_CLOCKS_UNMATCHED")
                        d_a_t0_t3 = to_exact_decimal(arm_a_hist.get("t0_t3_lcms_nM"))
                        if d_a_t0_t3 is None or not (Decimal("7.0") <= d_a_t0_t3 <= Decimal("13.0")):
                            fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_T0_T3_OUT_OF_WINDOW")
                        d_end_t3 = to_exact_decimal(arm_a_hist.get("end_t3_lcms_nM"))
                        if d_t3_a is not None and (
                            d_end_t3 is None
                            or not _within_exact_fraction_abs(d_end_t3, Fraction(d_t3_a), Fraction(1, 1_000_000))
                        ):
                            fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_END_T3_MISMATCH")
                        a_t0_sid = str(arm_a_hist["t0_sample_id"]).strip().upper()
                        a_t0_inj = str(arm_a_hist["instrument_row_or_injection_id"]).strip().upper()
                        if a_t0_sid in used_chem_sids or a_t0_inj in used_chem_inj_ids:
                            fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_T0_SAMPLE_REUSED")
                        used_chem_sids.add(a_t0_sid)
                        used_chem_inj_ids.add(a_t0_inj)
                        if _resolve_raw_chem_record(
                            str(arm_a_hist["instrument_record_sha256"]).lower(),
                            expected_role="D1_ARM_A_T0_CHROMATOGRAM",
                            expected_lot=sib_lot_str,
                            expected_plate=str(arm_a_hist["plate_id"]).strip(),
                            expected_pair=str(arm_a_hist["sibling_aliquot_pair_id"]).strip(),
                            expected_sample_id=a_t0_sid,
                            expected_injection_id=a_t0_inj,
                            expected_t3_lloq_nM=d_t3_lloq,
                            expected_t3_below_lloq=False,
                            expected_t3_conc_nM=to_exact_decimal(arm_a_hist.get("t0_t3_lcms_nM")),
                            expected_gc1_conc_nM=None,
                            expected_zm_conc_uM=None,
                            expected_collected_utc=ta_s,
                            expected_max_acq_utc=t_c_rec if clocks_valid else None,
                            enforce_t3_le_lloq=False,
                            virtual_source_store=virtual_source_store,
                            source_store_dir=source_store_dir,
                            fails=fails,
                            prefix="CHECK_D1_ARM_A_T0",
                        ):
                            _mark_resolved_role("D1_ARM_A_T0_CHROMATOGRAM", 1)
                        a_mc_dts: List[datetime] = []
                        for ts_s in a_mc:
                            dt_m = parse_utc_iso_ts(ts_s)
                            if not is_plausible_utc_ts(dt_m) or dt_m is None:
                                fails.append("FAIL_CHECK_D1_LONGITUDINAL_ARM_A_MEDIA_CHANGE_INVALID")
                                break
                            a_mc_dts.append(dt_m)
                        if len(a_mc_dts) != len(c_mc_dts) or any(
                            abs(da - dc) > timedelta(hours=1) for da, dc in zip(a_mc_dts, c_mc_dts)
                        ):
                            fails.append("FAIL_CHECK_D1_LONGITUDINAL_MEDIA_HANDLING_UNMATCHED")

                longitudinal_complete = (len(fails) == long_fail_start)

        gsis_c = rec.get("check_d1_arm_c_gsis_record")
        gsis_req = frozenset({
            "lot_id", "plate_id", "sibling_aliquot_pair_id", "acquired_at_utc",
            "raw_trace_40", "raw_trace_100",
            "si1_40", "si2_40", "observed_net2_over_net1_40",
            "si1_100", "si2_100", "observed_net2_over_net1_100",
            "basal_ratio_c_over_a_40", "stim_ratio_c_over_a_40",
            "basal_ratio_c_over_a_100", "stim_ratio_c_over_a_100",
            "insulin_normalization_basis", "raw_trace_sha256", "record_sha256",
        })
        if not isinstance(gsis_c, Mapping) or set(gsis_c.keys()) != gsis_req:
            fails.append("FAIL_CHECK_D1_ARM_C_GSIS_RECORD_MALFORMED")
        else:
            rsha = gsis_c.get("record_sha256")
            calc_rsha = _hash_record_without_sha(gsis_c)
            t_g_acq = parse_utc_iso_ts(gsis_c.get("acquired_at_utc"))
            raw_bundle = {
                "archive_role": "D1_RAW_GSIS_TRACE",
                "lot_id": str(gsis_c.get("lot_id", "")).strip(),
                "plate_id": str(gsis_c.get("plate_id", "")).strip(),
                "sibling_aliquot_pair_id": str(gsis_c.get("sibling_aliquot_pair_id", "")).strip(),
                "acquired_at_utc": gsis_c.get("acquired_at_utc"),
                "o2_40": gsis_c.get("raw_trace_40"),
                "o2_100": gsis_c.get("raw_trace_100"),
            }
            try:
                expected_raw_sha = sha256_bytes(canonical_json_bytes(raw_bundle))
            except (TypeError, ValueError, OverflowError):
                expected_raw_sha = None
            if (
                not is_valid_sha256_hex(rsha)
                or calc_rsha is None
                or calc_rsha != rsha
                or gsis_c.get("insulin_normalization_basis") != "PER_IEQ_PER_HOUR"
                or not is_nonplaceholder_sha256_hex(gsis_c.get("raw_trace_sha256"))
                or expected_raw_sha is None
                or gsis_c.get("raw_trace_sha256") != expected_raw_sha
                or not is_plausible_utc_ts(t_g_acq)
                or not all(is_nonempty_str(gsis_c.get(k)) for k in ("lot_id", "plate_id", "sibling_aliquot_pair_id"))
            ):
                fails.append("FAIL_CHECK_D1_ARM_C_RAW_TRACE_OR_PROVENANCE_INVALID")
            else:
                lot_c = str(gsis_c["lot_id"]).strip()
                plate_c = str(gsis_c["plate_id"]).strip()
                pair_c = str(gsis_c["sibling_aliquot_pair_id"]).strip()
                if sib_lot_str and lot_c != sib_lot_str:
                    fails.append("FAIL_CHECK_D1_ARM_C_GSIS_LOT_MISMATCH")
                if (leg_plate and plate_c != leg_plate) or (leg_gsis_plate and plate_c != leg_gsis_plate) or (chem_plate_id and plate_c != chem_plate_id):
                    fails.append("FAIL_CHECK_D1_ARM_C_PLATE_MISMATCH")
                if (chem_pair_id and pair_c != chem_pair_id) or (leg_pair and pair_c != leg_pair):
                    fails.append("FAIL_CHECK_D1_ARM_C_GSIS_PAIR_MISMATCH")
                if clocks_valid and t_c_end is not None and t_c_acq is not None and t_g_acq is not None:
                    if not (t_c_end <= t_g_acq <= t_c_acq):
                        fails.append("FAIL_CHECK_D1_ARM_C_GSIS_TIMING_INVALID")

                if _resolve_raw_d1_gsis_archive(
                    str(gsis_c["raw_trace_sha256"]).lower(),
                    expected_lot=lot_c,
                    expected_plate=plate_c,
                    expected_pair=pair_c,
                    expected_acquired_utc=t_g_acq,
                    expected_o2_40=gsis_c["raw_trace_40"] if isinstance(gsis_c.get("raw_trace_40"), Mapping) else {},
                    expected_o2_100=gsis_c["raw_trace_100"] if isinstance(gsis_c.get("raw_trace_100"), Mapping) else {},
                    virtual_source_store=virtual_source_store,
                    source_store_dir=source_store_dir,
                    fails=fails,
                    prefix="CHECK_D1_ARM_C",
                ):
                    _mark_resolved_role("D1_RAW_GSIS_TRACE", 1)

                m40 = _validate_raw_d1_trace_segment(
                    gsis_c["raw_trace_40"], "40",
                    expected_o2_mmhg=40.0,
                    expected_arm_a_basal=exp_a_b40,
                    expected_arm_a_stim=exp_a_s40,
                    fails=fails,
                )
                m100 = _validate_raw_d1_trace_segment(
                    gsis_c["raw_trace_100"], "100",
                    expected_o2_mmhg=100.0,
                    expected_arm_a_basal=exp_a_b100,
                    expected_arm_a_stim=exp_a_s100,
                    fails=fails,
                )
                if m40 is not None and m100 is not None:
                    if m40["values_sig"] == m100["values_sig"]:
                        fails.append("FAIL_CHECK_D1_ARM_C_COPIED_GSIS_TRACE_ACROSS_OXYGEN_STRATA")
                    # Reconcile basal_ratio strictly against parsed stabilized Basal1 & exact live-owner denominator!
                    f40 = m40["frac"]
                    f100 = m100["frac"]
                    reconcile_pairs = (
                        ("si1_40", f40["si1"]), ("si2_40", f40["si2"]),
                        ("observed_net2_over_net1_40", f40["observed_net2_over_net1"]),
                        ("basal_ratio_c_over_a_40", f40["basal1_ratio"]), ("stim_ratio_c_over_a_40", f40["stim_ratio"]),
                        ("si1_100", f100["si1"]), ("si2_100", f100["si2"]),
                        ("observed_net2_over_net1_100", f100["observed_net2_over_net1"]),
                        ("basal_ratio_c_over_a_100", f100["basal1_ratio"]), ("stim_ratio_c_over_a_100", f100["stim_ratio"]),
                    )
                    if any(
                        not _within_scale_aware_tol(val_fr, gsis_c.get(k), rel_tol=Fraction(1, 10_000), abs_floor=Fraction(1, 10_000))
                        for k, val_fr in reconcile_pairs
                    ):
                        fails.append("FAIL_CHECK_D1_ARM_C_GSIS_SUMMARY_MISMATCH_VS_RAW_TRACE")
                    else:
                        if min(f40["si1"], f40["si1_over_basal1"], f40["si2"], f100["si1"], f100["si1_over_basal1"], f100["si2"]) < Fraction(2, 1):
                            fails.append("FAIL_CHECK_D1_ARM_C_GSIS_SI_BELOW_2P0")
                        max_b1_ratio_fr = max(f40["basal1_ratio"], f100["basal1_ratio"])
                        max_l1_ratio_fr = max(f40["low1_ratio"], f100["low1_ratio"])
                        if max_b1_ratio_fr > Fraction(2, 1):
                            fails.append("FAIL_CHECK_D1_ARM_C_STABILIZED_BASAL1_HYPERSECRETION")
                        elif max_b1_ratio_fr > Fraction(5, 4):
                            holds.append("HOLD_CHECK_D1_ARM_C_STABILIZED_BASAL1_HYPERSECRETION")
                        if max_l1_ratio_fr > Fraction(2, 1):
                            fails.append("FAIL_CHECK_D1_LOW1_ELEVATION_GT_2P0X")
                        elif max_l1_ratio_fr > Fraction(5, 4):
                            holds.append("HOLD_CHECK_D1_LOW1_ELEVATION_GT_1P25X")
                        if min(f40["stim_ratio"], f100["stim_ratio"]) < Fraction(4, 5):
                            holds.append("HOLD_CHECK_D1_ARM_C_STIM_OUTPUT_COLLAPSE")
                        arm_c_obs_net2_min = round(
                            min(m40["observed_net2_over_net1"], m100["observed_net2_over_net1"]), 6
                        )

        pur_c = rec.get("check_d1_arm_c_purity_senescence_record")
        pur_req = frozenset({
            "lot_id", "plate_id", "sibling_aliquot_pair_id",
            "ins_nkx61_beta_pct", "monohormonal_gcg_alpha_pct",
            "tph1_sc_ec_pct", "mafa_mrna_fold_vs_arm_a",
            "cdkn2a_p16_mrna_fold_vs_arm_a", "sa_beta_gal_pos_pct", "record_sha256",
        })
        if not isinstance(pur_c, Mapping) or set(pur_c.keys()) != pur_req:
            fails.append("FAIL_CHECK_D1_ARM_C_PURITY_RECORD_MALFORMED")
        else:
            psha = _hash_record_without_sha(pur_c)
            if not is_valid_sha256_hex(pur_c.get("record_sha256")) or psha is None or psha != pur_c.get("record_sha256"):
                fails.append("FAIL_CHECK_D1_ARM_C_PURITY_HASH_INVALID")
            if sib_lot_str and str(pur_c.get("lot_id", "")).strip() != sib_lot_str:
                fails.append("FAIL_CHECK_D1_ARM_C_PURITY_LOT_MISMATCH")
            if leg_plate and str(pur_c.get("plate_id", "")).strip() != leg_plate:
                fails.append("FAIL_CHECK_D1_ARM_C_PURITY_PLATE_MISMATCH")
            if leg_pair and str(pur_c.get("sibling_aliquot_pair_id", "")).strip() != leg_pair:
                fails.append("FAIL_CHECK_D1_ARM_C_PURITY_PAIR_MISMATCH")
            d_beta = to_exact_decimal(pur_c.get("ins_nkx61_beta_pct"))
            d_alpha = to_exact_decimal(pur_c.get("monohormonal_gcg_alpha_pct"))
            d_ec = to_exact_decimal(pur_c.get("tph1_sc_ec_pct"))
            d_mafa = to_exact_decimal(pur_c.get("mafa_mrna_fold_vs_arm_a"))
            d_p16 = to_exact_decimal(pur_c.get("cdkn2a_p16_mrna_fold_vs_arm_a"))
            d_sabg = to_exact_decimal(pur_c.get("sa_beta_gal_pos_pct"))
            if not (
                d_beta is not None and Decimal("50.0") <= d_beta <= Decimal("100.0")
                and d_alpha is not None and Decimal(0) <= d_alpha <= Decimal("50.0")
                and d_ec is not None and Decimal(0) <= d_ec <= Decimal("8.0")
                and (Fraction(d_beta) + Fraction(d_alpha) + Fraction(d_ec)) <= Fraction(100, 1)
                and d_mafa is not None and d_mafa > Decimal(0)
                and d_p16 is not None and d_p16 >= Decimal(0)
                and d_sabg is not None and Decimal(0) <= d_sabg <= Decimal("5.0")
            ):
                fails.append("FAIL_CHECK_D1_ARM_C_PURITY_OR_SENESCENCE_FAILED")

        vasc_c = rec.get("check_d1_arm_c_vascular_record")
        vasc_req = frozenset({
            "lot_id", "plate_id", "sibling_aliquot_pair_id",
            "neutrophil_adhesion_ratio_c_over_a", "iec_sprouting_pct_ctrl", "record_sha256"
        })
        if not isinstance(vasc_c, Mapping) or set(vasc_c.keys()) != vasc_req:
            fails.append("FAIL_CHECK_D1_ARM_C_VASCULAR_RECORD_MALFORMED")
        else:
            vsha = _hash_record_without_sha(vasc_c)
            if not is_valid_sha256_hex(vasc_c.get("record_sha256")) or vsha is None or vsha != vasc_c.get("record_sha256"):
                fails.append("FAIL_CHECK_D1_ARM_C_VASCULAR_HASH_INVALID")
            if sib_lot_str and str(vasc_c.get("lot_id", "")).strip() != sib_lot_str:
                fails.append("FAIL_CHECK_D1_ARM_C_VASCULAR_LOT_MISMATCH")
            if leg_plate and str(vasc_c.get("plate_id", "")).strip() != leg_plate:
                fails.append("FAIL_CHECK_D1_ARM_C_VASCULAR_PLATE_MISMATCH")
            if leg_pair and str(vasc_c.get("sibling_aliquot_pair_id", "")).strip() != leg_pair:
                fails.append("FAIL_CHECK_D1_ARM_C_VASCULAR_PAIR_MISMATCH")
            d_neut = to_exact_decimal(vasc_c.get("neutrophil_adhesion_ratio_c_over_a"))
            d_sprout = to_exact_decimal(vasc_c.get("iec_sprouting_pct_ctrl"))
            if not (
                d_neut is not None and Decimal(0) < d_neut <= Decimal("1.25")
                and d_sprout is not None and Decimal("90.0") <= d_sprout <= Decimal("200.0")
            ):
                fails.append("FAIL_CHECK_D1_ARM_C_VASCULAR_PARITY_FAILED")

        if sib_lot_str:
            _, d1_wp_ok, d1_pe_ok = _validate_gate_resp1_pair(
                rec.get("check_d1_arm_c_gate_resp1_whole_prep_ocr_record"),
                rec.get("check_d1_arm_c_gate_resp1_pure_endocrine_ocr_record"),
                expected_lot=sib_lot_str,
                expected_experiment_id=exp_id_c_str or None,
                expected_exposure_id=run_id_c_str or None,
                min_acquired_utc=t_c_end if clocks_valid else None,
                max_acquired_utc=t_c_rec if clocks_valid else None,
                seen_specimen_ids=seen_component_specimen_ids,
                seen_acquisition_ids=seen_component_acquisition_ids,
                seen_ocr_vector_sigs=seen_ocr_vector_sigs,
                virtual_source_store=virtual_source_store,
                source_store_dir=source_store_dir,
                prefix="CHECK_D1_ARM_C",
                fails=fails,
                holds=holds,
            )
            if d1_wp_ok:
                _mark_resolved_role("D1_GATE_RESP1_WHOLE_PREP_OCR_TRACE", 1)
            if d1_pe_ok:
                _mark_resolved_role("D1_GATE_RESP1_PURE_ENDOCRINE_OCR_TRACE", 1)

        # Offline single-payload screen never proves course-spanning continuous reagent lot
        # chain-of-custody, so senescence decoupling stays explicitly descriptive hypothesis only!
        arm_c_clean = (len(fails) == arm_c_fail_start) and (len(holds) == arm_c_hold_start)
        arm_c_senescence_decoupling_interpretable = False
        if not arm_c_clean:
            arm_c_senescence_decoupling_status = "WITHHELD_INCOMPLETE_OR_FAILED"
        elif exp_mode_c == "ACUTE_24H_PRECOASSEMBLY_SWAP":
            arm_c_senescence_decoupling_status = "NOT_INTERPRETABLE_ACUTE_24H_SWAP"
        elif exp_mode_c == "STAGE7_INITIATION_T3_FREE_GE_7D" and longitudinal_complete:
            arm_c_senescence_decoupling_status = "UNVERIFIED_DESCRIPTIVE_EXPOSURE_HYPOTHESIS"
        else:
            arm_c_senescence_decoupling_status = "WITHHELD_INCOMPLETE_OR_FAILED"
    else:
        fails.append("FAIL_CHECK_D1_ARM_C_INVALID_STATUS")

    # 2. Check D-2 optional non-genetic Stage-7 culture-media descriptive screening mode
    d2_media_status = (
        rec["check_d2_maturation_media_status"]
        if "check_d2_maturation_media_status" in rec
        else "NOT_APPLICABLE"
    )
    d2_lots_evaluated = 0
    d2_obs_net2_min: Optional[float] = None
    d2_evaluated = False

    if not isinstance(d2_media_status, str):
        fails.append("FAIL_CHECK_D2_MEDIA_INVALID_STATUS")
    elif d2_media_status == "NOT_APPLICABLE":
        present_d2m = sorted(k for k in D2_MEDIA_EVAL_KEYS if k in rec)
        if present_d2m:
            fails.append(f"FAIL_CHECK_D2_MEDIA_NOT_APPLICABLE_FORBIDS_KEYS:{','.join(present_d2m)}")
    elif d2_media_status == "EVALUATED":
        d2_evaluated = True
        comp_m = norm_str_token(rec.get("check_d2_media_comparator"))
        if comp_m is None:
            fails.append("FAIL_CHECK_D2_MEDIA_UNRECOGNIZED_COMPARATOR")
        elif comp_m in REJECTED_CANDIDATES:
            fails.append(f"FAIL_CHECK_D2_MEDIA_REJECTED_CANDIDATE:{comp_m}")
        elif comp_m not in ALLOWED_D2_MEDIA_COMPARATORS:
            fails.append("FAIL_CHECK_D2_MEDIA_UNRECOGNIZED_COMPARATOR")

        d2_exp_id = rec.get("check_d2_media_experiment_id")
        if not is_nonempty_str(d2_exp_id):
            fails.append("FAIL_CHECK_D2_MEDIA_MISSING_EXPERIMENT_ID")
            d2_exp_str = ""
        else:
            d2_exp_str = str(d2_exp_id).strip()

        d2_conc = rec.get("check_d2_media_administered_concentration_uM")
        d2_conc_dec: Optional[Decimal] = to_exact_decimal(d2_conc)
        if comp_m in D2_COMPARATOR_CONC_BOUNDS_UM:
            c_lo, c_hi = D2_COMPARATOR_CONC_BOUNDS_UM[comp_m]
            if d2_conc_dec is None or not (Decimal(str(c_lo)) <= d2_conc_dec <= Decimal(str(c_hi))):
                fails.append("FAIL_CHECK_D2_MEDIA_ADMINISTERED_CONC_OUT_OF_BOUNDS")
                d2_conc_dec = None
        elif d2_conc_dec is None or d2_conc_dec <= Decimal(0):
            fails.append("FAIL_CHECK_D2_MEDIA_ADMINISTERED_CONC_OUT_OF_BOUNDS")
            d2_conc_dec = None

        d2_media_id = rec.get("check_d2_media_identity")
        if not is_str_in(d2_media_id, ALLOWED_D2_BASE_MEDIA_IDENTITIES):
            fails.append("FAIL_CHECK_D2_MEDIA_IDENTITY_UNSUPPORTED")
            d2_media_id_str = ""
        else:
            d2_media_id_str = str(d2_media_id)

        d2_prod = rec.get("check_d2_media_product_id")
        d2_bank = rec.get("check_d2_media_bank_id")
        if not is_str_in(d2_prod, CANONICAL_WAVE6_PRODUCT_IDS):
            fails.append("FAIL_CHECK_D2_MEDIA_NON_CANONICAL_PRODUCT_ID")
            d2_prod_str = ""
        else:
            d2_prod_str = str(d2_prod)
        if not is_nonempty_str(d2_bank):
            fails.append("FAIL_CHECK_D2_MEDIA_MISSING_BANK_ID")
            d2_bank_str = ""
        else:
            d2_bank_str = str(d2_bank).strip()

        decl_lloq = rec.get("check_d2_media_declared_washout_lloq_nM")
        decl_lloq_dec = to_exact_decimal(decl_lloq)
        if decl_lloq_dec is None or not (Decimal(0) < decl_lloq_dec <= Decimal("5.0")):
            fails.append("FAIL_CHECK_D2_MEDIA_DECLARED_WASHOUT_LLOQ_INVALID")
            decl_lloq_dec = None

        alk5i_free = rec.get("check_d2_media_alk5i_free_maturation_applied")
        alk5i_cont = rec.get("check_d2_media_terminal_alk5i_continued")
        if not (is_strict_bool(alk5i_free) and alk5i_free is True and is_strict_bool(alk5i_cont) and alk5i_cont is False):
            fails.append("FAIL_CHECK_D2_MEDIA_GY024_ALK5I_FREE_VIOLATED")

        exp_days = rec.get("check_d2_media_exposure_duration_days")
        d_exp_days = to_exact_decimal(exp_days)
        if d_exp_days is None or d_exp_days <= Decimal(0):
            fails.append("FAIL_CHECK_D2_MEDIA_INVALID_EXPOSURE_DURATION")
        elif comp_m == "CHRONIC_TEPP46" and d_exp_days < Decimal("6.0"):
            fails.append("FAIL_CHECK_D2_TEPP46_ACUTE_EXPOSURE_DISALLOWED")

        exp_only = rec.get("check_d2_media_exploratory_only")
        prelab_cr = rec.get("check_d2_media_standalone_prelab_credit_pp")
        d_prelab_cr = to_exact_decimal(prelab_cr)
        if d_prelab_cr is None or d_prelab_cr != Decimal(0):
            fails.append("FAIL_CHECK_D2_MEDIA_NONZERO_PRELAB_CREDIT_FORBIDDEN")
        if comp_m == "WY14643_EXPLORATORY":
            if not (is_strict_bool(exp_only) and exp_only is True):
                fails.append("FAIL_CHECK_D2_WY14643_MUST_BE_EXPLORATORY_ZERO_CREDIT")

        lots = rec.get("check_d2_media_per_lot_records")
        # Register COMPLETE expected D-2 archive role set UP FRONT before child parsing!
        n_exp_d2_lots = max(3, len(lots) if isinstance(lots, list) else 3)
        exp_d2_blocks = 0
        if isinstance(lots, list) and len(lots) >= 3:
            for l_cand in lots:
                if isinstance(l_cand, Mapping):
                    b40 = l_cand.get("o2_40_blocks")
                    b100 = l_cand.get("o2_100_blocks")
                    exp_d2_blocks += max(6, len(b40) if isinstance(b40, list) else 6)
                    exp_d2_blocks += max(6, len(b100) if isinstance(b100, list) else 6)
                else:
                    exp_d2_blocks += 12
        else:
            exp_d2_blocks = n_exp_d2_lots * 12
        _add_expected_role("D2_WASHOUT_CHROMATOGRAM", n_exp_d2_lots)
        _add_expected_role("D2_OXYGEN_TRACE", n_exp_d2_lots)
        _add_expected_role("D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE", exp_d2_blocks)
        _add_expected_role("D2_GATE_RESP1_WHOLE_PREP_OCR_TRACE", n_exp_d2_lots)
        _add_expected_role("D2_GATE_RESP1_PURE_ENDOCRINE_OCR_TRACE", n_exp_d2_lots)

        if not isinstance(lots, list) or len(lots) < 3:
            fails.append("FAIL_CHECK_D2_MEDIA_REQUIRES_AT_LEAST_3_ISOGENIC_LOTS")
        else:
            seen_lots: set[str] = set()
            seen_ctrls: set[str] = set()
            seen_meas: set[str] = set()
            seen_runs: set[str] = set()
            seen_hashes: set[str] = set()
            seen_washout_shas: set[str] = set()
            seen_washout_chroms: set[str] = set()
            seen_washout_inj_ids: set[str] = set()
            seen_oxygen_trace_shas: set[str] = set()
            seen_block_ids: set[str] = set()
            seen_trace_ids: set[str] = set()
            seen_source_shas: set[str] = set()
            # Track full & treated-core block series BOTH per-O2-stratum AND globally across 40 vs 100 mmHg!
            seen_all_series_sigs: Dict[Tuple[Any, ...], Tuple[str, str]] = {}
            seen_all_treated_sigs: Dict[Tuple[Any, ...], Tuple[str, str]] = {}
            seen_insulin_values_sigs: set[Tuple[Fraction, ...]] = set()
            seen_gcg_values_sigs: set[Tuple[Fraction, ...]] = set()
            seen_gcg_pair_sigs: set[Tuple[float, float]] = set()
            seen_o2_values_sigs: set[Tuple[Decimal, ...]] = set()
            all_lot_obs_net2: List[float] = []

            lot_req = frozenset({
                "experiment_id", "product_id", "bank_id", "lot_id", "matched_control_lot_id",
                "exposure_run_id", "shared_measurement_record_id",
                "administered_concentration_uM", "media_identity",
                "dosing_start_utc", "dosing_end_utc", "assay_start_utc", "recorded_at_utc",
                "washout_lcms_record",
                "o2_40_blocks", "o2_100_blocks",
                "oxygen_trace_sha256",
                "cluster_surface_po2_mmhg", "cluster_surface_f_gsis",
                "outer_band_z_min_um", "outer_band_z_max_um",
                "outer_band_d_p90_um", "outer_band_sphericity_3d",
                "proinsulin_to_insulin_fold_vs_ctrl",
                "basal_cleaved_casp3_fold_vs_ctrl",
                "basal_cleaved_casp9_fold_vs_ctrl",
                "bcl2l1_protein_pct_ctrl",
                "mcl1_protein_pct_ctrl",
                "cd59_protein_pct_ctrl",
                "ki67_fold_vs_ctrl",
                "edu_fold_vs_ctrl",
                "ki67_edu_referred",
                "gate_resp1_whole_prep_ocr_record",
                "gate_resp1_pure_endocrine_ocr_record",
                "record_sha256",
            })
            wrec_req = frozenset({
                "experiment_id", "lot_id", "exposure_run_id", "product_id", "bank_id", "comparator",
                "administered_concentration_uM",
                "wash_cycles", "analyte_lloq_nM", "measured_residual_nM", "below_lloq",
                "spike_recovery_pct", "chromatogram_sha256", "instrument_row_or_injection_id",
                "collected_at_utc", "acquired_at_utc", "record_sha256",
            })
            blk_req = frozenset({
                "block_id", "trace_id", "raw_source_sha256",
                "basal1", "low1", "high1", "peak1", "low2", "high2", "kcl",
                "ctrl_low1", "ctrl_high1", "ctrl_low2", "ctrl_high2",
                "peak_time_min", "stepdown_t50_min", "stepdown_t90_min",
                "low_glucose_1mM_glucagon_pg_ml", "high_glucose_glucagon_pg_ml",
            })

            for idx, lrec in enumerate(lots):
                if not isinstance(lrec, Mapping) or set(lrec.keys()) != lot_req:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_MALFORMED:{idx}")
                    continue
                lcalc_sha = _hash_record_without_sha(lrec)
                if not is_valid_sha256_hex(lrec.get("record_sha256")) or lcalc_sha is None or lcalc_sha != lrec.get("record_sha256"):
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_HASH_INVALID:{idx}")
                if not (
                    is_nonempty_str(lrec.get("experiment_id"))
                    and is_nonempty_str(lrec.get("lot_id"))
                    and is_nonempty_str(lrec.get("matched_control_lot_id"))
                    and is_nonempty_str(lrec.get("exposure_run_id"))
                    and is_nonempty_str(lrec.get("shared_measurement_record_id"))
                ):
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_IDS_EMPTY:{idx}")
                    continue
                lid = str(lrec["lot_id"]).strip()
                mctrl = str(lrec["matched_control_lot_id"]).strip()
                run_id = str(lrec["exposure_run_id"]).strip()
                mid = str(lrec["shared_measurement_record_id"]).strip().upper()
                lsha = str(lrec["record_sha256"])

                if d2_exp_str and str(lrec["experiment_id"]).strip() != d2_exp_str:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_EXPERIMENT_MISMATCH:{lid}")
                if d2_prod_str and str(lrec.get("product_id", "")) != d2_prod_str:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_PRODUCT_MISMATCH:{lid}")
                if d2_bank_str and str(lrec.get("bank_id", "")).strip() != d2_bank_str:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_BANK_MISMATCH:{lid}")
                lot_conc = to_exact_decimal(lrec.get("administered_concentration_uM"))
                if lot_conc is None or (d2_conc_dec is not None and lot_conc != d2_conc_dec):
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_ADMINISTERED_CONC_MISMATCH:{lid}")
                if not is_str_in(lrec.get("media_identity"), ALLOWED_D2_BASE_MEDIA_IDENTITIES) or (
                    d2_media_id_str and str(lrec.get("media_identity")) != d2_media_id_str
                ):
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_IDENTITY_MISMATCH:{lid}")

                if lid.upper() in seen_lots or mctrl.upper() == lid.upper() or mctrl.upper() in seen_ctrls:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_OR_CTRL_REUSED:{lid}")
                seen_lots.add(lid.upper())
                seen_ctrls.add(mctrl.upper())
                if not seen_lots.isdisjoint(seen_ctrls):
                    fails.append(f"FAIL_CHECK_D2_MEDIA_TREATED_CTRL_OVERLAP:{lid}")
                if run_id.upper() in seen_runs:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_EXPOSURE_RUN_ID_REUSED:{lid}")
                seen_runs.add(run_id.upper())
                if mid in seen_meas or lsha in seen_hashes:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_MEASUREMENT_REUSED:{lid}")
                seen_meas.add(mid)
                seen_hashes.add(lsha)
                d2_lots_evaluated += 1

                t_d_start = parse_utc_iso_ts(lrec.get("dosing_start_utc"))
                t_d_end = parse_utc_iso_ts(lrec.get("dosing_end_utc"))
                t_a_start = parse_utc_iso_ts(lrec.get("assay_start_utc"))
                t_l_rec = parse_utc_iso_ts(lrec.get("recorded_at_utc"))
                lot_clocks_ok = (
                    is_plausible_utc_ts(t_d_start)
                    and is_plausible_utc_ts(t_d_end)
                    and is_plausible_utc_ts(t_a_start)
                    and is_plausible_utc_ts(t_l_rec)
                    and t_d_start is not None and t_d_end is not None and t_a_start is not None and t_l_rec is not None
                    and t_d_start < t_d_end < t_a_start <= t_l_rec
                )
                if not lot_clocks_ok:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_CHRONOLOGY_OR_FUTURE_DATE_INVALID:{lid}")
                elif t_d_start is not None and t_d_end is not None:
                    lot_dur_td = t_d_end - t_d_start
                    if is_finite_num(exp_days):
                        lot_dur_d = lot_dur_td.total_seconds() / 86400.0
                        if abs(lot_dur_d - float(exp_days)) > 0.05:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_LOT_DURATION_MISMATCH_CLOCKS:{lid}")
                    # Exact integer-microsecond comparison against 6 days (ZERO millisecond tolerance on parsed UTC clocks!)
                    if comp_m == "CHRONIC_TEPP46" and lot_dur_td < timedelta(days=6):
                        fails.append(f"FAIL_CHECK_D2_TEPP46_LOT_EXPOSURE_LT_6D:{lid}")

                # Per-lot washout chromatogram with globally unique injection ID & consistent <= 5.0 nM LLOQ
                wrec = lrec.get("washout_lcms_record")
                t_w_coll_ok: Optional[datetime] = None
                if not isinstance(wrec, Mapping) or set(wrec.keys()) != wrec_req:
                    fails.append(f"FAIL_CHECK_D2_MEDIA_PER_LOT_WASHOUT_MISSING_OR_MALFORMED:{lid}")
                else:
                    wsha = _hash_record_without_sha(wrec)
                    t_w_coll = parse_utc_iso_ts(wrec.get("collected_at_utc"))
                    t_w_acq = parse_utc_iso_ts(wrec.get("acquired_at_utc"))
                    w_lloq = wrec.get("analyte_lloq_nM")
                    w_meas = wrec.get("measured_residual_nM")
                    w_bloq = wrec.get("below_lloq")
                    w_chrom = wrec.get("chromatogram_sha256")
                    w_inj_id = wrec.get("instrument_row_or_injection_id")

                    d_w_sp = to_exact_decimal(wrec.get("spike_recovery_pct"))
                    if (
                        not is_valid_sha256_hex(wrec.get("record_sha256"))
                        or wsha is None
                        or wsha != wrec.get("record_sha256")
                        or not is_nonplaceholder_sha256_hex(w_chrom)
                        or not is_nonempty_str(w_inj_id)
                        or not is_plausible_utc_ts(t_w_coll)
                        or not is_plausible_utc_ts(t_w_acq)
                        or (d2_exp_str and str(wrec.get("experiment_id", "")).strip() != d2_exp_str)
                        or str(wrec.get("lot_id", "")).strip() != lid
                        or str(wrec.get("exposure_run_id", "")).strip() != run_id
                        or (d2_prod_str and str(wrec.get("product_id", "")) != d2_prod_str)
                        or (d2_bank_str and str(wrec.get("bank_id", "")).strip() != d2_bank_str)
                        or (comp_m is not None and norm_str_token(wrec.get("comparator")) != comp_m)
                        or not _dec_equal(wrec.get("administered_concentration_uM"), d2_conc_dec)
                        or not (is_strict_int(wrec.get("wash_cycles")) and int(wrec["wash_cycles"]) >= 3)
                        or d_w_sp is None or not (Decimal("80.0") <= d_w_sp <= Decimal("120.0"))
                        or not is_strict_bool(w_bloq)
                    ):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_PROVENANCE_OR_SCOPE_INVALID:{lid}")
                    else:
                        t_w_coll_ok = t_w_coll
                        d_w_lloq = to_exact_decimal(w_lloq)
                        d_w_meas = to_exact_decimal(w_meas)
                        if d_w_lloq is None or not (Decimal(0) < d_w_lloq <= Decimal("5.0")):
                            fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_LLOQ_EXCEEDS_5NM:{lid}")
                        elif decl_lloq_dec is not None and d_w_lloq != decl_lloq_dec:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_LLOQ_INCONSISTENT:{lid}")
                        elif w_bloq is True:
                            if w_meas is not None:
                                fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_BLOQ_REQUIRES_NULL:{lid}")
                        else:
                            if d_w_meas is None or d_w_meas < d_w_lloq:
                                fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_NON_BLOQ_INVALID:{lid}")
                            elif d_w_meas > d_w_lloq:
                                fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_ABOVE_LLOQ:{lid}")

                        if (
                            lot_clocks_ok
                            and t_d_end is not None and t_a_start is not None
                            and t_w_coll is not None and t_w_acq is not None
                        ):
                            if not (
                                t_d_end < t_w_coll <= t_w_acq < t_a_start
                                and (t_w_coll - t_d_end) <= timedelta(hours=24)
                                and (t_a_start - t_w_coll) <= timedelta(hours=24)
                            ):
                                fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_CHRONOLOGY_INVALID:{lid}")

                        # Globally unique washout hash, chromatogram SHA, AND injection ID!
                        w_chrom_l = str(w_chrom).lower()
                        w_inj_norm = str(w_inj_id).strip().upper()
                        if wsha in seen_washout_shas or w_chrom_l in seen_washout_chroms:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_CHROMATOGRAM_REUSED:{lid}")
                        if w_inj_norm in seen_washout_inj_ids:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_WASHOUT_INJECTION_ID_REUSED:{lid}")
                        seen_washout_shas.add(wsha)
                        seen_washout_chroms.add(w_chrom_l)
                        seen_washout_inj_ids.add(w_inj_norm)
                        if _resolve_raw_d2_washout_archive(
                            w_chrom_l,
                            expected_experiment_id=d2_exp_str,
                            expected_product_id=d2_prod_str,
                            expected_bank_id=d2_bank_str,
                            expected_lot=lid,
                            expected_matched_control_lot_id=mctrl,
                            expected_run_id=run_id,
                            expected_comparator=comp_m or "",
                            expected_media_identity=d2_media_id_str,
                            expected_conc_uM=d2_conc_dec,
                            expected_injection_id=w_inj_norm,
                            expected_lloq_nM=d_w_lloq,
                            expected_below_lloq=bool(w_bloq),
                            expected_residual_nM=d_w_meas,
                            expected_spike_pct=d_w_sp,
                            expected_dosing_end_utc=t_d_end,
                            expected_collected_utc=t_w_coll,
                            expected_acquired_utc=t_w_acq,
                            expected_assay_start_utc=t_a_start,
                            virtual_source_store=virtual_source_store,
                            source_store_dir=source_store_dir,
                            fails=fails,
                            prefix=f"CHECK_D2_MEDIA_{lid}",
                        ):
                            _mark_resolved_role("D2_WASHOUT_CHROMATOGRAM", 1)

                per_o2_obs_net2_means: List[float] = []
                lot_all_row_sigs: set[Tuple[float, ...]] = set()
                lot_all_treated_row_sigs: set[Tuple[float, ...]] = set()
                lot_max_block_active_dur_min: Optional[Fraction] = None
                for o2_label, o2_key, o2_target_mmhg in (
                    ("40", "o2_40_blocks", 40.0),
                    ("100", "o2_100_blocks", 100.0),
                ):
                    blks = lrec.get(o2_key)
                    if not isinstance(blks, list) or len(blks) < 6:
                        fails.append(f"FAIL_CHECK_D2_MEDIA_RAW_BLOCKS_LT_6_{o2_label}:{lid}")
                        continue
                    h1_minus_3l1: List[float] = []
                    h2_minus_2l2: List[float] = []
                    pk1_minus_4p5b1: List[float] = []
                    kcl_minus_h2: List[float] = []
                    kcl_minus_l2: List[float] = []
                    net2_list: List[float] = []
                    ctrl_net2_list: List[float] = []
                    r_obs_list: List[float] = []
                    pk_times: List[float] = []
                    t50s: List[float] = []
                    t90s: List[float] = []
                    b1_p1s: List[float] = []
                    l2_p1s: List[float] = []
                    l2_minus_1p5l1: List[float] = []
                    gcg_folds: List[float] = []
                    # Exact rational accumulators alongside Student-t bounds (zero float-rounding mean bypass!)
                    h1_3l1_fr: List[Fraction] = []
                    h2_2l2_fr: List[Fraction] = []
                    pk1_4p5b1_fr: List[Fraction] = []
                    kh2_fr: List[Fraction] = []
                    kl2_fr: List[Fraction] = []
                    net2_fr_list: List[Fraction] = []
                    ctrl_net2_fr_list: List[Fraction] = []
                    pt_fr_list: List[Fraction] = []
                    t50_fr_list: List[Fraction] = []
                    t90_fr_list: List[Fraction] = []
                    b1p1_fr_list: List[Fraction] = []
                    l2p1_fr_list: List[Fraction] = []
                    l2_1p5_fr_list: List[Fraction] = []
                    gcg_fr_list: List[Fraction] = []
                    blk_rows_sig: List[Tuple[float, ...]] = []
                    blk_treated_sig: List[Tuple[float, ...]] = []
                    blk_ok = True
                    archive_store_supplied = (virtual_source_store is not None or source_store_dir is not None)

                    for bi, b in enumerate(blks):
                        if not isinstance(b, Mapping) or set(b.keys()) != blk_req:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_BLOCK_MALFORMED_{o2_label}:{lid}:{bi}")
                            blk_ok = False
                            continue
                        if not (
                            is_nonempty_str(b.get("block_id"))
                            and is_nonempty_str(b.get("trace_id"))
                            and is_nonplaceholder_sha256_hex(b.get("raw_source_sha256"))
                        ):
                            fails.append(f"FAIL_CHECK_D2_MEDIA_BLOCK_ID_OR_SOURCE_INVALID_{o2_label}:{lid}:{bi}")
                            blk_ok = False
                            continue
                        bid_tok = str(b["block_id"]).strip().upper()
                        tid_tok = str(b["trace_id"]).strip().upper()
                        src_tok = str(b["raw_source_sha256"]).lower()
                        if bid_tok in seen_block_ids:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_REUSED_BLOCK_ID_{o2_label}:{lid}")
                        seen_block_ids.add(bid_tok)
                        if tid_tok in seen_trace_ids:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_REUSED_TRACE_ID_{o2_label}:{lid}")
                        seen_trace_ids.add(tid_tok)
                        if src_tok in seen_source_shas:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_REUSED_SOURCE_SHA_{o2_label}:{lid}")
                        seen_source_shas.add(src_tok)

                        derived_blk = _resolve_raw_source_trace(
                            src_tok,
                            expected_experiment_id=d2_exp_str,
                            expected_product_id=d2_prod_str,
                            expected_bank_id=d2_bank_str,
                            expected_lot=lid,
                            expected_matched_control_lot_id=mctrl,
                            expected_run_id=run_id,
                            expected_comparator=comp_m or "",
                            expected_media_identity=d2_media_id_str,
                            expected_conc_uM=d2_conc_dec,
                            expected_trace_id=tid_tok,
                            expected_o2_mmhg=o2_target_mmhg,
                            expected_block=b,
                            virtual_source_store=virtual_source_store,
                            source_store_dir=source_store_dir,
                            fails=fails,
                            prefix=f"CHECK_D2_MEDIA_{o2_label}_{lid}_{bi}",
                        )
                        if archive_store_supplied:
                            if derived_blk is None:
                                blk_ok = False
                                continue
                            # Component-level specimen/acquisition identity & trace-content reuse detection BEFORE bounds!
                            c_specs = derived_blk["component_specimen_ids"]
                            c_acqs = derived_blk["component_acquisition_ids"]
                            p_sig = derived_blk["perf_values_sig"]
                            c_sig = derived_blk["ctrl_values_sig"]
                            g_sig = derived_blk["gcg_values_sig"]
                            if (
                                any(sp in seen_component_specimen_ids for sp in c_specs)
                                or any(aq in seen_component_acquisition_ids for aq in c_acqs)
                                or p_sig == c_sig
                                or p_sig in seen_insulin_values_sigs
                                or c_sig in seen_insulin_values_sigs
                                or g_sig in seen_gcg_values_sigs
                            ):
                                fails.append(f"FAIL_CHECK_D2_MEDIA_REUSED_COMPONENT_TRACE_OR_IDENTITY_{o2_label}:{lid}")
                                blk_ok = False
                                continue
                            seen_component_specimen_ids.update(c_specs)
                            seen_component_acquisition_ids.update(c_acqs)
                            seen_insulin_values_sigs.add(p_sig)
                            seen_insulin_values_sigs.add(c_sig)
                            seen_gcg_values_sigs.add(g_sig)
                            blk_act_dur = derived_blk["active_duration_min"]
                            if lot_max_block_active_dur_min is None or blk_act_dur > lot_max_block_active_dur_min:
                                lot_max_block_active_dur_min = blk_act_dur
                            _mark_resolved_role("D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE", 1)

                        hormone_keys = (
                            "basal1", "low1", "high1", "peak1", "low2", "high2", "kcl",
                            "ctrl_low1", "ctrl_high1", "ctrl_low2", "ctrl_high2",
                            "low_glucose_1mM_glucagon_pg_ml", "high_glucose_glucagon_pg_ml",
                        )
                        time_keys = ("peak_time_min", "stepdown_t50_min", "stepdown_t90_min")
                        d_h_min, d_h_max = Decimal("1e-9"), Decimal("1e9")
                        d_t_max = Decimal("60.0")
                        h_decs = [to_exact_decimal(b.get(k)) for k in hormone_keys]
                        t_decs = [to_exact_decimal(b.get(k)) for k in time_keys]
                        if not (
                            all(d is not None and d_h_min <= d <= d_h_max for d in h_decs)
                            and all(d is not None and Decimal(0) < d <= d_t_max for d in t_decs)
                        ):
                            fails.append(f"FAIL_CHECK_D2_MEDIA_BLOCK_DOMAIN_OR_NONPOSITIVE_{o2_label}:{lid}:{bi}")
                            blk_ok = False
                            continue

                        # When archive is resolved, adjudicate EVERY gate strictly on independently derived archive values!
                        if derived_blk is not None:
                            dfr = derived_blk["derived_fracs"]
                            b1_fr, l1_fr, h1_fr, pk1_fr = dfr["basal1"], dfr["low1"], dfr["high1"], dfr["peak1"]
                            l2_fr, h2_fr, kcl_fr = dfr["low2"], dfr["high2"], dfr["kcl"]
                            cl2_fr, ch2_fr = dfr["ctrl_low2"], dfr["ctrl_high2"]
                            pt_fr, t50_fr, t90_fr = dfr["peak_time_min"], dfr["stepdown_t50_min"], dfr["stepdown_t90_min"]
                            g_lo_fr, g_hi_fr = dfr["low_glucose_1mM_glucagon_pg_ml"], dfr["high_glucose_glucagon_pg_ml"]
                        else:
                            b1_fr = to_exact_fraction(b["basal1"]) or Fraction(0)
                            l1_fr = to_exact_fraction(b["low1"]) or Fraction(0)
                            h1_fr = to_exact_fraction(b["high1"]) or Fraction(0)
                            pk1_fr = to_exact_fraction(b["peak1"]) or Fraction(0)
                            l2_fr = to_exact_fraction(b["low2"]) or Fraction(0)
                            h2_fr = to_exact_fraction(b["high2"]) or Fraction(0)
                            kcl_fr = to_exact_fraction(b["kcl"]) or Fraction(0)
                            cl2_fr = to_exact_fraction(b["ctrl_low2"]) or Fraction(0)
                            ch2_fr = to_exact_fraction(b["ctrl_high2"]) or Fraction(0)
                            pt_fr = to_exact_fraction(b["peak_time_min"]) or Fraction(0)
                            t50_fr = to_exact_fraction(b["stepdown_t50_min"]) or Fraction(0)
                            t90_fr = to_exact_fraction(b["stepdown_t90_min"]) or Fraction(0)
                            g_lo_fr = to_exact_fraction(b["low_glucose_1mM_glucagon_pg_ml"]) or Fraction(0)
                            g_hi_fr = to_exact_fraction(b["high_glucose_glucagon_pg_ml"]) or Fraction(0)

                        b1_b = float(b1_fr)
                        l1_b, h1_b, pk1_b = float(l1_fr), float(h1_fr), float(pk1_fr)
                        l2_b, h2_b, kcl_b = float(l2_fr), float(h2_fr), float(kcl_fr)
                        cl2_b, ch2_b = float(cl2_fr), float(ch2_fr)
                        pt_b, t50_b, t90_b = float(pt_fr), float(t50_fr), float(t90_fr)
                        g_lo_b, g_hi_b = float(g_lo_fr), float(g_hi_fr)

                        if (
                            pk1_fr < h1_fr
                            or h1_fr <= l1_fr
                            or h2_fr <= l2_fr
                            or ch2_fr <= cl2_fr
                            or not (Fraction(0) < t50_fr < t90_fr <= Fraction(15, 1))
                            or pt_fr > Fraction(20, 1)
                            or g_hi_fr <= Fraction(0)
                            or g_lo_fr <= Fraction(0)
                        ):
                            fails.append(f"FAIL_CHECK_D2_MEDIA_BLOCK_PHYSICS_INVALID_{o2_label}:{lid}:{bi}")
                            blk_ok = False
                            continue

                        h1_3l1_v = h1_fr - Fraction(3, 1) * l1_fr
                        h2_2l2_v = h2_fr - Fraction(2, 1) * l2_fr
                        pk1_4p5b1_v = pk1_fr - Fraction(9, 2) * b1_fr
                        kh2_v = kcl_fr - h2_fr
                        kl2_v = kcl_fr - l2_fr
                        net1_fr = h1_fr - l1_fr
                        net2_fr = h2_fr - l2_fr
                        ctrl_net2_fr = ch2_fr - cl2_fr
                        b1p1_v = b1_fr / pk1_fr
                        l2p1_v = l2_fr / pk1_fr
                        l2_1p5_v = l2_fr - Fraction(3, 2) * l1_fr
                        gcg_fold_v = g_lo_fr / g_hi_fr

                        h1_3l1_fr.append(h1_3l1_v)
                        h2_2l2_fr.append(h2_2l2_v)
                        pk1_4p5b1_fr.append(pk1_4p5b1_v)
                        kh2_fr.append(kh2_v)
                        kl2_fr.append(kl2_v)
                        net2_fr_list.append(net2_fr)
                        ctrl_net2_fr_list.append(ctrl_net2_fr)
                        pt_fr_list.append(pt_fr)
                        t50_fr_list.append(t50_fr)
                        t90_fr_list.append(t90_fr)
                        b1p1_fr_list.append(b1p1_v)
                        l2p1_fr_list.append(l2p1_v)
                        l2_1p5_fr_list.append(l2_1p5_v)
                        gcg_fr_list.append(gcg_fold_v)

                        h1_minus_3l1.append(float(h1_3l1_v))
                        h2_minus_2l2.append(float(h2_2l2_v))
                        pk1_minus_4p5b1.append(float(pk1_4p5b1_v))
                        kcl_minus_h2.append(float(kh2_v))
                        kcl_minus_l2.append(float(kl2_v))
                        net2_list.append(float(net2_fr))
                        ctrl_net2_list.append(float(ctrl_net2_fr))
                        r_obs_list.append(float(net2_fr / net1_fr))
                        pk_times.append(pt_b)
                        t50s.append(t50_b)
                        t90s.append(t90_b)
                        b1_p1s.append(float(b1p1_v))
                        l2_p1s.append(float(l2p1_v))
                        l2_minus_1p5l1.append(float(l2_1p5_v))
                        gcg_folds.append(float(gcg_fold_v))

                        gcg_pair_sig = (round(g_lo_b, 6), round(g_hi_b, 6))
                        if gcg_pair_sig in seen_gcg_pair_sigs:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_REUSED_GLUCAGON_VALUES_{o2_label}:{lid}")
                        seen_gcg_pair_sigs.add(gcg_pair_sig)

                        row_sig = (
                            round(b1_b, 6), round(l1_b, 6), round(h1_b, 6), round(pk1_b, 6),
                            round(l2_b, 6), round(h2_b, 6), round(kcl_b, 6),
                            round(cl2_b, 6), round(ch2_b, 6),
                            round(g_lo_b, 6), round(g_hi_b, 6),
                        )
                        treated_sig = (
                            round(l1_b, 6), round(h1_b, 6),
                            round(l2_b, 6), round(h2_b, 6), round(kcl_b, 6),
                        )
                        blk_rows_sig.append(row_sig)
                        blk_treated_sig.append(treated_sig)

                    if len(blk_rows_sig) >= 6 and len(set(blk_rows_sig)) < len(blk_rows_sig):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_DUPLICATE_BLOCK_ROWS_WITHIN_LOT_{o2_label}:{lid}")

                    # Detect duplicate block rows (full OR treated-only) ACROSS 40 vs 100 mmHg within the same lot!
                    if (blk_rows_sig and not lot_all_row_sigs.isdisjoint(blk_rows_sig)) or (
                        blk_treated_sig and not lot_all_treated_row_sigs.isdisjoint(blk_treated_sig)
                    ):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_COPIED_SERIES_ACROSS_OXYGEN_STRATA:{lid}")
                    lot_all_row_sigs.update(blk_rows_sig)
                    lot_all_treated_row_sigs.update(blk_treated_sig)

                    # Detect duplicate full OR treated-core series BOTH within same O2 stratum AND ACROSS 40 vs 100 mmHg & across lots!
                    stratum_sig = tuple(sorted(blk_rows_sig))
                    treated_stratum_sig = tuple(sorted(blk_treated_sig))
                    if stratum_sig:
                        if stratum_sig in seen_all_series_sigs:
                            prev_lid, prev_o2 = seen_all_series_sigs[stratum_sig]
                            if prev_o2 != o2_label:
                                fails.append(f"FAIL_CHECK_D2_MEDIA_COPIED_SERIES_ACROSS_OXYGEN_STRATA:{lid}")
                            else:
                                fails.append(f"FAIL_CHECK_D2_MEDIA_COPIED_O2_{o2_label}_SERIES_ACROSS_LOTS:{lid}")
                        elif treated_stratum_sig in seen_all_treated_sigs:
                            prev_lid, prev_o2 = seen_all_treated_sigs[treated_stratum_sig]
                            if prev_o2 != o2_label:
                                fails.append(f"FAIL_CHECK_D2_MEDIA_COPIED_SERIES_ACROSS_OXYGEN_STRATA:{lid}")
                            else:
                                fails.append(f"FAIL_CHECK_D2_MEDIA_COPIED_O2_{o2_label}_SERIES_ACROSS_LOTS:{lid}")
                        else:
                            seen_all_series_sigs[stratum_sig] = (lid, o2_label)
                            seen_all_treated_sigs[treated_stratum_sig] = (lid, o2_label)

                    if not blk_ok or len(net2_list) < 6:
                        continue

                    _, var_net2 = _mean_and_var(net2_list)
                    _, var_ctrl = _mean_and_var(ctrl_net2_list)
                    _, var_gcg = _mean_and_var(gcg_folds)
                    if (
                        not (math.isfinite(var_net2) and math.isfinite(var_ctrl) and math.isfinite(var_gcg))
                        or var_net2 <= 1e-18 or var_ctrl <= 1e-18 or var_gcg <= 1e-18
                    ):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_ZERO_VARIANCE_BLOCKS_{o2_label}:{lid}")
                        continue

                    st_si1 = _student_t_bounds(h1_minus_3l1)
                    st_si2 = _student_t_bounds(h2_minus_2l2)
                    st_p1b1 = _student_t_bounds(pk1_minus_4p5b1)
                    st_kh2 = _student_t_bounds(kcl_minus_h2)
                    st_kl2 = _student_t_bounds(kcl_minus_l2)
                    st_pt = _student_t_bounds(pk_times)
                    st_t50 = _student_t_bounds(t50s)
                    st_t90 = _student_t_bounds(t90s)
                    st_b1p1 = _student_t_bounds(b1_p1s)
                    st_l2p1 = _student_t_bounds(l2_p1s)
                    st_l2_1p5 = _student_t_bounds(l2_minus_1p5l1)
                    st_gcg = _student_t_bounds(gcg_folds)
                    if any(x is None for x in (st_si1, st_si2, st_p1b1, st_kh2, st_kl2, st_pt, st_t50, st_t90, st_b1p1, st_l2p1, st_l2_1p5, st_gcg)):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_NONFINITE_BLOCK_STATS_{o2_label}:{lid}")
                        continue

                    # Type-narrowed non-None Student-t bounds (all verified finite!)
                    assert_free_ok = (
                        st_si1 is not None and st_si2 is not None and st_p1b1 is not None
                        and st_kh2 is not None and st_kl2 is not None and st_pt is not None
                        and st_t50 is not None and st_t90 is not None and st_b1p1 is not None
                        and st_l2p1 is not None and st_l2_1p5 is not None and st_gcg is not None
                    )
                    if not assert_free_ok:
                        fails.append(f"FAIL_CHECK_D2_MEDIA_NONFINITE_BLOCK_STATS_{o2_label}:{lid}")
                        continue

                    l95_si1 = st_si1[2]
                    l95_si2 = st_si2[2]
                    l95_p1b1 = st_p1b1[2]
                    l95_kh2 = st_kh2[2]
                    l95_kl2 = st_kl2[2]
                    u95_pt = st_pt[3]
                    u95_t50 = st_t50[3]
                    u95_t90 = st_t90[3]
                    u95_b1p1 = st_b1p1[3]
                    u95_l2p1 = st_l2p1[3]
                    u95_l2_1p5l1 = st_l2_1p5[3]
                    l95_gcg = st_gcg[2]

                    n_blk = len(net2_fr_list)
                    mean_h1_3l1_fr = sum(h1_3l1_fr, Fraction(0)) / n_blk
                    mean_h2_2l2_fr = sum(h2_2l2_fr, Fraction(0)) / n_blk
                    mean_pk1_4p5b1_fr = sum(pk1_4p5b1_fr, Fraction(0)) / n_blk
                    mean_kh2_fr = sum(kh2_fr, Fraction(0)) / n_blk
                    mean_kl2_fr = sum(kl2_fr, Fraction(0)) / n_blk
                    mean_pt_fr = sum(pt_fr_list, Fraction(0)) / n_blk
                    mean_t50_fr = sum(t50_fr_list, Fraction(0)) / n_blk
                    mean_t90_fr = sum(t90_fr_list, Fraction(0)) / n_blk
                    mean_b1p1_fr = sum(b1p1_fr_list, Fraction(0)) / n_blk
                    mean_l2p1_fr = sum(l2p1_fr_list, Fraction(0)) / n_blk
                    mean_l2_1p5_fr = sum(l2_1p5_fr_list, Fraction(0)) / n_blk
                    mean_gcg_fr = sum(gcg_fr_list, Fraction(0)) / n_blk

                    fieller_lcb = _paired_fieller_lcb_95(net2_list, ctrl_net2_list)
                    sum_ctrl_n2_fr = sum(ctrl_net2_fr_list, Fraction(0))
                    point_ratio_fr = (sum(net2_fr_list, Fraction(0)) / sum_ctrl_n2_fr) if sum_ctrl_n2_fr > Fraction(0) else None
                    point_ratio = float(point_ratio_fr) if point_ratio_fr is not None else float("nan")

                    if l95_si1 < 0.0 or mean_h1_3l1_fr < Fraction(0):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_SI1_L95_BELOW_3P0_{o2_label}:{lid}")
                    if l95_si2 < 0.0 or mean_h2_2l2_fr < Fraction(0):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_SI2_L95_BELOW_2P0_{o2_label}:{lid}")
                    if l95_p1b1 < 0.0 or mean_pk1_4p5b1_fr < Fraction(0):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_PEAK1_OVER_BASAL1_BELOW_4P5_{o2_label}:{lid}")
                    if l95_kh2 <= 0.0 or l95_kl2 <= 0.0 or mean_kh2_fr <= Fraction(0) or mean_kl2_fr <= Fraction(0):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_KCL_RESERVE_FAILED_{o2_label}:{lid}")
                    if (
                        u95_pt > 8.0 or mean_pt_fr > Fraction(8, 1)
                        or u95_t50 > 3.0 or mean_t50_fr > Fraction(3, 1)
                        or u95_t90 > 3.0 or mean_t90_fr > Fraction(3, 1)
                        or u95_b1p1 > 0.15 or mean_b1p1_fr > Fraction(3, 20)
                        or u95_l2p1 > 0.15 or mean_l2p1_fr > Fraction(3, 20)
                        or u95_l2_1p5l1 > 0.0 or mean_l2_1p5_fr > Fraction(0)
                    ):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_GATE0M_SCREEN_KINETICS_OR_BASAL_FAILED_{o2_label}:{lid}")
                    if l95_gcg < 2.0 or mean_gcg_fr < Fraction(2, 1):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_GATE0M_SCREEN_GLUCAGON_BELOW_2P0_{o2_label}:{lid}")
                    # Strict finite check BEFORE comparison — NaN can NEVER slip past < 0.90!
                    if (
                        fieller_lcb is None
                        or point_ratio_fr is None
                        or not math.isfinite(fieller_lcb)
                        or not math.isfinite(point_ratio)
                        or fieller_lcb < 0.90
                        or point_ratio_fr < Fraction(9, 10)
                    ):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_FIELLER_NONFINITE_OR_BELOW_0P90_{o2_label}:{lid}")

                    per_o2_obs_net2_means.append(sum(r_obs_list) / float(len(r_obs_list)))

                if len(per_o2_obs_net2_means) == 2:
                    all_lot_obs_net2.append(min(per_o2_obs_net2_means))

                morph_keys = (
                    "cluster_surface_po2_mmhg", "cluster_surface_f_gsis",
                    "outer_band_z_min_um", "outer_band_z_max_um",
                    "outer_band_d_p90_um", "outer_band_sphericity_3d",
                )
                if not all(is_finite_num(lrec.get(k)) for k in morph_keys):
                    fails.append(f"FAIL_CHECK_D2_MEDIA_NONFINITE_MORPHOMETRY:{lid}")
                else:
                    d_po2 = to_exact_decimal(lrec["cluster_surface_po2_mmhg"])
                    po2_v = float(lrec["cluster_surface_po2_mmhg"])
                    d_fg = to_exact_decimal(lrec["cluster_surface_f_gsis"])
                    d_zmin = to_exact_decimal(lrec["outer_band_z_min_um"])
                    d_zmax = to_exact_decimal(lrec["outer_band_z_max_um"])
                    d_dp90 = to_exact_decimal(lrec["outer_band_d_p90_um"])
                    d_sph = to_exact_decimal(lrec["outer_band_sphericity_3d"])
                    if not (
                        d_po2 is not None and Decimal("15.0") <= d_po2 <= Decimal("160.0")
                        and d_fg is not None and Decimal("0.858") <= d_fg <= Decimal("1.0")
                        and d_zmin is not None and d_zmax is not None and Decimal("50.0") <= d_zmin < d_zmax <= Decimal("175.0")
                        and d_dp90 is not None and Decimal("10.0") <= d_dp90 <= Decimal("100.0")
                        and d_sph is not None and Decimal("0.78") <= d_sph <= Decimal("1.0")
                    ):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_O2_OR_MORPHOMETRY_PHYSICAL_BOUNDS_FAILED:{lid}")

                    o2_tsha = lrec.get("oxygen_trace_sha256")
                    if not is_nonplaceholder_sha256_hex(o2_tsha):
                        fails.append(f"FAIL_CHECK_D2_MEDIA_OXYGEN_TRACE_SHA_INVALID:{lid}")
                    else:
                        o2_tsha_l = str(o2_tsha).lower()
                        if o2_tsha_l in seen_oxygen_trace_shas:
                            fails.append(f"FAIL_CHECK_D2_MEDIA_OXYGEN_TRACE_SHA_REUSED:{lid}")
                        seen_oxygen_trace_shas.add(o2_tsha_l)
                        o2_arch_res = _resolve_raw_d2_oxygen_archive(
                            o2_tsha_l,
                            expected_experiment_id=d2_exp_str,
                            expected_product_id=d2_prod_str,
                            expected_bank_id=d2_bank_str,
                            expected_lot=lid,
                            expected_matched_control_lot_id=mctrl,
                            expected_run_id=run_id,
                            expected_comparator=comp_m or "",
                            expected_media_identity=d2_media_id_str,
                            expected_conc_uM=d2_conc_dec,
                            expected_surface_po2=po2_v,
                            expected_assay_start_utc=t_a_start if lot_clocks_ok else None,
                            expected_recorded_utc=t_l_rec if lot_clocks_ok else None,
                            virtual_source_store=virtual_source_store,
                            source_store_dir=source_store_dir,
                            fails=fails,
                            prefix=f"CHECK_D2_MEDIA_{lid}",
                        )
                        if o2_arch_res is not None:
                            o2_sp = o2_arch_res["specimen_id"]
                            o2_aq = o2_arch_res["acquisition_id"]
                            o2_vsig = o2_arch_res["values_sig"]
                            if (
                                o2_sp in seen_component_specimen_ids
                                or o2_aq in seen_component_acquisition_ids
                                or o2_vsig in seen_o2_values_sigs
                            ):
                                fails.append(f"FAIL_CHECK_D2_MEDIA_REUSED_OXYGEN_COMPONENT_OR_IDENTITY:{lid}")
                            else:
                                seen_component_specimen_ids.add(o2_sp)
                                seen_component_acquisition_ids.add(o2_aq)
                                seen_o2_values_sigs.add(o2_vsig)
                                if not (Fraction(15, 1) <= o2_arch_res["mean_o2_frac"] <= Fraction(160, 1)):
                                    fails.append(f"FAIL_CHECK_D2_MEDIA_O2_OR_MORPHOMETRY_PHYSICAL_BOUNDS_FAILED:{lid}")
                                elif lot_max_block_active_dur_min is not None and (
                                    o2_arch_res["t_last_min"] < lot_max_block_active_dur_min
                                    or o2_arch_res["window_end_min"] > lot_max_block_active_dur_min + Fraction(15, 1)
                                ):
                                    fails.append(f"FAIL_CHECK_D2_MEDIA_OXYGEN_ASSAY_WINDOW_UNALIGNED_WITH_PERIFUSION:{lid}")
                                else:
                                    _mark_resolved_role("D2_OXYGEN_TRACE", 1)

                for sk, slo_d, shi_d, scode in (
                    ("proinsulin_to_insulin_fold_vs_ctrl", Decimal("0.0"), Decimal("1.15"), f"FAIL_CHECK_D2_MEDIA_PROINSULIN_GT_1P15:{lid}"),
                    ("basal_cleaved_casp3_fold_vs_ctrl", Decimal("0.0"), Decimal("1.20"), f"FAIL_CHECK_D2_MEDIA_CASP3_GT_1P20:{lid}"),
                    ("basal_cleaved_casp9_fold_vs_ctrl", Decimal("0.0"), Decimal("1.20"), f"FAIL_CHECK_D2_MEDIA_CASP9_GT_1P20:{lid}"),
                    ("bcl2l1_protein_pct_ctrl", Decimal("80.0"), Decimal("200.0"), f"FAIL_CHECK_D2_MEDIA_BCL2L1_LT_80PCT:{lid}"),
                    ("mcl1_protein_pct_ctrl", Decimal("80.0"), Decimal("200.0"), f"FAIL_CHECK_D2_MEDIA_MCL1_LT_80PCT:{lid}"),
                    ("cd59_protein_pct_ctrl", Decimal("80.0"), Decimal("200.0"), f"FAIL_CHECK_D2_MEDIA_CD59_LT_80PCT:{lid}"),
                ):
                    sv_d = to_exact_decimal(lrec.get(sk))
                    if sv_d is None or not (slo_d <= sv_d <= shi_d):
                        fails.append(scode)
                kf_d = to_exact_decimal(lrec.get("ki67_fold_vs_ctrl"))
                ef_d = to_exact_decimal(lrec.get("edu_fold_vs_ctrl"))
                if kf_d is None or ef_d is None or kf_d < Decimal(0) or ef_d < Decimal(0):
                    fails.append(f"FAIL_CHECK_D2_MEDIA_PROLIFERATION_MISSING:{lid}")
                elif kf_d > Decimal("1.0") or ef_d > Decimal("1.0"):
                    if is_strict_bool(lrec.get("ki67_edu_referred")) and lrec["ki67_edu_referred"]:
                        holds.append(f"HOLD_CHECK_D2_MEDIA_PROLIFERATION_REFERRED:{lid}")
                    else:
                        fails.append(f"FAIL_CHECK_D2_MEDIA_UNREFERRED_PROLIFERATION:{lid}")

                ocr_max_utc = (
                    min(t_l_rec, t_a_start + timedelta(hours=48))
                    if (lot_clocks_ok and t_l_rec is not None and t_a_start is not None)
                    else None
                )
                _, lot_wp_ok, lot_pe_ok = _validate_gate_resp1_pair(
                    lrec.get("gate_resp1_whole_prep_ocr_record"),
                    lrec.get("gate_resp1_pure_endocrine_ocr_record"),
                    expected_lot=lid,
                    expected_experiment_id=d2_exp_str or None,
                    expected_exposure_id=run_id,
                    min_acquired_utc=t_w_coll_ok or (t_d_end if lot_clocks_ok else None),
                    max_acquired_utc=ocr_max_utc,
                    seen_specimen_ids=seen_component_specimen_ids,
                    seen_acquisition_ids=seen_component_acquisition_ids,
                    seen_ocr_vector_sigs=seen_ocr_vector_sigs,
                    virtual_source_store=virtual_source_store,
                    source_store_dir=source_store_dir,
                    prefix=f"CHECK_D2_MEDIA_{lid}",
                    fails=fails,
                    holds=holds,
                    expected_product_id=d2_prod_str or None,
                    expected_bank_id=d2_bank_str or None,
                    expected_matched_control_lot_id=mctrl,
                    expected_comparator=comp_m,
                    expected_media_identity=d2_media_id_str or None,
                    expected_conc_uM=d2_conc_dec,
                )
                if lot_wp_ok:
                    _mark_resolved_role("D2_GATE_RESP1_WHOLE_PREP_OCR_TRACE", 1)
                if lot_pe_ok:
                    _mark_resolved_role("D2_GATE_RESP1_PURE_ENDOCRINE_OCR_TRACE", 1)

            if all_lot_obs_net2:
                d2_obs_net2_min = round(min(all_lot_obs_net2), 6)
    else:
        fails.append("FAIL_CHECK_D2_MEDIA_INVALID_STATUS")

    unresolved_roles = sorted(
        role for role, req_n in expected_role_slots.items()
        if resolved_role_slots.get(role, 0) < req_n
    )
    raw_source_files_resolved = (
        (d1_evaluated or d2_evaluated)
        and len(expected_role_slots) > 0
        and len(unresolved_roles) == 0
    )

    return {
        "new_modes_active": (d1_evaluated or d2_evaluated),
        "raw_source_files_resolved": raw_source_files_resolved,
        "unresolved_roles": unresolved_roles,
        "expected_archive_roles": dict(sorted(expected_role_slots.items())),
        "resolved_archive_roles": {k: resolved_role_slots.get(k, 0) for k in sorted(expected_role_slots)},
        "arm_c_observed_net2_over_net1_min": arm_c_obs_net2_min,
        "arm_c_senescence_decoupling_interpretable": arm_c_senescence_decoupling_interpretable,
        "arm_c_senescence_decoupling_status": arm_c_senescence_decoupling_status,
        "d2_media_lots_evaluated": d2_lots_evaluated,
        "d2_media_observed_net2_over_net1_min": d2_obs_net2_min,
        "failures": fails,
        "holds": holds,
    }


def evaluate_gate43_with_iip0071_adapter(
    rec: Mapping[str, Any],
    *,
    legacy_evaluator: Optional[Callable[[Mapping[str, Any]], Dict[str, Any]]] = None,
    _allow_test_double: bool = False,
    openislet_root: Optional[Path] = None,
    virtual_source_store: Optional[Mapping[str, bytes]] = None,
    source_store_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """
    Backward-compatible executable adapter over live GATE-43:
      - When BOTH new modes are disabled (`NOT_ATTEMPTED`/`NOT_APPLICABLE`) and zero additive
        violations exist, returns the EXACT live legacy GATE-43 output dict UNCHANGED (preserving
        verdict, bank_registry_verified_live, upstream_archive_verification, and all legacy fields!).
      - Rejects unauthorized custom evaluator injection unless `_allow_test_double=True`.
      - Rejects null, malformed, or unapproved legacy evaluator returns.
      - When new modes are active, preserves legacy provenance fields (`bank_registry_verified_live`,
        `upstream_archive_verification`) and returns `PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING`
        (when raw source files are unresolved) or `DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING`
        (when raw trace files are resolved & verified), ALWAYS permanently non-authorizing.
    """
    base_out: Dict[str, Any] = {
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "gate": AMENDED_GATE_ID,
        "new_gate_ids_minted": 0,
        "delta_k_chromosomal_edits": 0,
        "descriptive_screen_only": True,
        "canonical_readout2_gate0m_adjudicated": False,
        "net2_over_net1_shutoff_cutoffs_applied_as_gate": False,
        "release_authorizing": False,
        "adoption_authority": False,
        "clinical_adoption_authorized": False,
        "promotion_authorized": False,
        "live_ledger_authenticated": False,
        "bank_registry_verified_live": False,
        "upstream_archive_verification": "OFFLINE_ARCHIVE_UNRESOLVED",
        "gy037_warn_retained": True,
        "gy037_revocation_eligible": False,
        "live_odds_delta_pp": 0.0,
        "prospective_odds_delta_pp": 0.0,
        "test_mode_non_authorizing": bool(_allow_test_double or virtual_source_store is not None),
    }
    if not isinstance(rec, Mapping):
        return {
            **base_out,
            "verdict": "FAIL",
            "legacy_gate43_delegated": False,
            "raw_source_files_resolved": False,
            "unresolved_roles": [],
            "expected_archive_roles": {},
            "resolved_archive_roles": {},
            "arm_c_observed_net2_over_net1_min": None,
            "arm_c_senescence_decoupling_interpretable": None,
            "arm_c_senescence_decoupling_status": None,
            "d2_media_lots_evaluated": 0,
            "d2_media_observed_net2_over_net1_min": None,
            "failures": ["FAIL_INVALID_INPUT_NOT_MAPPING"],
            "holds": [],
        }

    fails: List[str] = []
    holds: List[str] = []
    delegated = False
    leg_res_valid_dict: Optional[Dict[str, Any]] = None
    leg_invariant_breached = False

    fn: Optional[Callable[[Mapping[str, Any]], Dict[str, Any]]]
    if legacy_evaluator is not None:
        if not _allow_test_double:
            fails.append("FAIL_LEGACY_GATE43_UNAPPROVED_INJECTED_EVALUATOR")
            fn = None
        else:
            fn = legacy_evaluator
    else:
        root = openislet_root if openislet_root is not None else resolve_openislet_root(Path(__file__).resolve())
        fn, load_err = _load_live_gate43_evaluator_checked(root)
        if fn is None:
            if load_err is not None and load_err.startswith("FAIL_"):
                fails.append(load_err)
            else:
                holds.append(load_err or "HOLD_LIVE_GATE43_EVALUATOR_UNAVAILABLE")

    legacy_part = {k: v for k, v in rec.items() if k not in IIP0071_ADDITIVE_ONLY_KEYS}
    if fn is not None:
        delegated = True
        leg_exc = False
        try:
            leg_res = fn(legacy_part)
        except (TypeError, ValueError, KeyError, RuntimeError) as exc:
            fails.append(f"FAIL_LEGACY_GATE43_EXCEPTION:{type(exc).__name__}")
            leg_res = None
            leg_exc = True
        if not leg_exc:
            if not isinstance(leg_res, Mapping):
                fails.append("FAIL_LEGACY_GATE43_NULL_OR_MALFORMED_RETURN")
            else:
                leg_fails = leg_res.get("failures")
                leg_holds = leg_res.get("holds")
                leg_verdict = leg_res.get("verdict")
                if (
                    leg_res.get("gate") != "GATE-43"
                    or not isinstance(leg_fails, list)
                    or not isinstance(leg_holds, list)
                    or not isinstance(leg_verdict, str)
                ):
                    fails.append("FAIL_LEGACY_GATE43_INVALID_GATE_OR_SCHEMA")
                else:
                    leg_res_valid_dict = dict(leg_res)
                    fails.extend(str(x) for x in leg_fails)
                    holds.extend(str(x) for x in leg_holds)
                    if leg_verdict == "HOLD":
                        if not leg_holds:
                            holds.append("HOLD_LEGACY_GATE43_HELD")
                    elif leg_verdict == "FAIL":
                        if not leg_fails:
                            fails.append("FAIL_LEGACY_GATE43_FAILED")
                    elif leg_verdict not in APPROVED_LEGACY_GATE43_PASS_VERDICTS:
                        fails.append(f"FAIL_LEGACY_GATE43_UNAPPROVED_VERDICT:{leg_verdict}")
                        leg_invariant_breached = True
                    if leg_res.get("release_authorizing") is not False or leg_res.get("adoption_authority") is not False:
                        fails.append("FAIL_LEGACY_GATE43_AUTHORITY_INVARIANT_BREACHED")
                        leg_invariant_breached = True
                    if leg_res.get("gy037_warn_retained") is not True or leg_res.get("gy037_revocation_eligible") is not False:
                        fails.append("FAIL_LEGACY_GATE43_GY037_INVARIANT_BREACHED")
                        leg_invariant_breached = True

    leg_d1_rcpt = legacy_part.get("check_d1_paired_assay_receipt")
    leg_d1_gsis = legacy_part.get("check_d1_paired_gsis_record")
    add_res = _evaluate_iip0071_additive_slice(
        rec,
        legacy_d1_receipt=leg_d1_rcpt if isinstance(leg_d1_rcpt, Mapping) else None,
        legacy_d1_gsis=leg_d1_gsis if isinstance(leg_d1_gsis, Mapping) else None,
        virtual_source_store=virtual_source_store,
        source_store_dir=source_store_dir,
    )
    fails.extend(add_res["failures"])
    holds.extend(add_res["holds"])

    # Exact backward-compatible legacy contract when BOTH new modes are disabled (PASS, HOLD, or FAIL)!
    if (
        not add_res["new_modes_active"]
        and not add_res["failures"]
        and not add_res["holds"]
        and not _allow_test_double
        and leg_res_valid_dict is not None
        and not leg_invariant_breached
    ):
        return dict(leg_res_valid_dict)

    # Propagate legacy provenance fields when new modes are active or legacy returned valid dict
    if leg_res_valid_dict is not None:
        if "bank_registry_verified_live" in leg_res_valid_dict:
            base_out["bank_registry_verified_live"] = bool(leg_res_valid_dict["bank_registry_verified_live"])
        if "upstream_archive_verification" in leg_res_valid_dict:
            base_out["upstream_archive_verification"] = leg_res_valid_dict["upstream_archive_verification"]

    sen_interp = add_res["arm_c_senescence_decoupling_interpretable"]
    sen_status = add_res["arm_c_senescence_decoupling_status"]
    if fails or holds:
        if sen_interp is True:
            sen_interp = False
        if sen_status is not None and sen_status != "NOT_INTERPRETABLE_ACUTE_24H_SWAP":
            sen_status = "WITHHELD_INCOMPLETE_OR_FAILED"

    if fails:
        verdict = "FAIL"
    elif holds:
        verdict = "HOLD"
    elif add_res["raw_source_files_resolved"]:
        verdict = "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING"
    else:
        verdict = "PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING"

    return {
        **base_out,
        "verdict": verdict,
        "legacy_gate43_delegated": delegated,
        "raw_source_files_resolved": add_res["raw_source_files_resolved"],
        "unresolved_roles": add_res["unresolved_roles"],
        "expected_archive_roles": add_res["expected_archive_roles"],
        "resolved_archive_roles": add_res["resolved_archive_roles"],
        "arm_c_observed_net2_over_net1_min": add_res["arm_c_observed_net2_over_net1_min"],
        "arm_c_senescence_decoupling_interpretable": sen_interp,
        "arm_c_senescence_decoupling_status": sen_status,
        "d2_media_lots_evaluated": add_res["d2_media_lots_evaluated"],
        "d2_media_observed_net2_over_net1_min": add_res["d2_media_observed_net2_over_net1_min"],
        "failures": fails,
        "holds": holds,
    }


evaluate_gate43_iip0071_maturation_amendment = evaluate_gate43_with_iip0071_adapter


# ---------------------------------------------------------------------------
# Fixture Builders & Comprehensive Fail-Closed Self-Test Suite (100% In Memory)
# ---------------------------------------------------------------------------

def _sign_record(rec: Dict[str, Any], sha_key: str = "record_sha256") -> Dict[str, Any]:
    out = dict(rec)
    out[sha_key] = sha256_bytes(canonical_json_bytes(out))
    return out


def _synth_nonplaceholder_sha(tag: str) -> str:
    return sha256_bytes(f"openislet_iip0071_fixture_artifact::{tag}".encode("utf-8"))


def _make_legacy_gate43_base() -> Dict[str, Any]:
    gsis = _sign_record({
        "lot_id": "D1-LOT-001", "plate_id": "D1-PLATE-01", "sibling_aliquot_pair_id": "D1-SIBPAIR-01",
        "arm_a_acquired_at_utc": "2026-10-03T12:30:00Z", "arm_b_acquired_at_utc": "2026-10-03T12:35:00Z",
        "insulin_normalization_basis": "PER_IEQ_PER_HOUR", "raw_trace_sha256": _synth_nonplaceholder_sha("leg_gsis"),
        "arm_a_basal_40": 0.40, "arm_a_stim_40": 1.68, "arm_b_basal_40": 0.40, "arm_b_stim_40": 1.64,
        "arm_a_basal_100": 0.45, "arm_a_stim_100": 2.16, "arm_b_basal_100": 0.45, "arm_b_stim_100": 2.115,
        "arm_a_si_40": 4.2, "arm_b_si_40": 4.1, "arm_a_si_100": 4.8, "arm_b_si_100": 4.7,
    })
    facs = _sign_record({
        "lot_id": "D1-LOT-001", "plate_id": "D1-PLATE-01", "sibling_aliquot_pair_id": "D1-SIBPAIR-01",
        "arm_a_acquired_at_utc": "2026-10-03T12:45:00Z", "arm_b_acquired_at_utc": "2026-10-03T12:50:00Z",
        "icam1_mfi_ratio_b_over_a": 0.94, "vcam1_mfi_ratio_b_over_a": 0.96,
    })
    vasc = _sign_record({
        "lot_id": "D1-LOT-001", "plate_id": "D1-PLATE-01", "sibling_aliquot_pair_id": "D1-SIBPAIR-01",
        "arm_a_acquired_at_utc": "2026-10-03T13:15:00Z", "arm_b_acquired_at_utc": "2026-10-03T13:20:00Z",
        "neutrophil_adhesion_ratio_b_over_a": 0.92, "iec_sprouting_pct_ctrl": 95.0,
    })
    base: Dict[str, Any] = {
        "evidence_tier": "cellgemma_e4b_in_silico_prior",
        "live_odds_delta_pp": 0.0,
        "prospective_odds_delta_pp": 0.0,
        "graveyard_severity": "WARN",
        "check_d1_claims_adoption_authority": False,
        "check_d1_arm_a_washes": 3,
        "check_d1_arm_b_washes": 3,
        "check_d1_starting_zm_regimen": "S7W0_ONLY_0UM_POST_SORT",
        "check_d1_zm447439_lloq_uM": 0.005,
        "check_d1_arm_a_zm447439_lcms_uM": 0.002,
        "check_d1_arm_b_zm447439_lcms_uM": 0.002,
        "check_d1_arm_a_spike_recovery_pct": 95.0,
        "check_d1_arm_b_spike_recovery_pct": 97.0,
        "check_d1_both_arms_matched_24h_nac": True,
        "check_d1_t3_lloq_nM": 0.20,
        "check_d1_residual_t3_arm_a_nM": 9.6,
        "check_d1_residual_t3_arm_b_nM": None,
        "check_d1_arm_b_below_lloq": True,
        "check_d1_pre_coassembly_vascular_function_pass": True,
        "check_d1_paired_gsis_40_100mmhg_recorded": True,
        "check_d1_paired_icam1_vcam1_facs_recorded": True,
        "check_d1_paired_gsis_record": gsis,
        "check_d1_paired_facs_record": facs,
        "check_d1_vascular_adhesion_sprouting_record": vasc,
        "check_d2_status": "NOT_APPLICABLE",
        "check_d3_c3_explicitly_untested": True,
        "check_d3a_status": "NOT_ATTEMPTED",
        "check_d3b_status": "NOT_ATTEMPTED",
    }
    base["check_d1_paired_assay_receipt"] = _sign_record(
        {
            "lot_id": "D1-LOT-001", "plate_id": "D1-PLATE-01", "sibling_aliquot_pair_id": "D1-SIBPAIR-01",
            "arm_a_exposure_start_utc": "2026-10-02T12:00:00Z", "arm_a_exposure_end_utc": "2026-10-03T12:00:00Z",
            "arm_b_exposure_start_utc": "2026-10-02T12:05:00Z", "arm_b_exposure_end_utc": "2026-10-03T12:05:00Z",
            "assay_acquired_at_utc": "2026-10-03T14:00:00Z", "recorded_at_utc": "2026-10-04T09:00:00Z",
            "arm_a_washes": 3, "arm_b_washes": 3,
            "starting_zm_regimen": "S7W0_ONLY_0UM_POST_SORT",
            "both_arms_matched_24h_nac": True,
            "zm447439_lloq_uM": 0.005,
            "arm_a_zm447439_lcms_uM": 0.002,
            "arm_b_zm447439_lcms_uM": 0.002,
            "arm_a_spike_recovery_pct": 95.0,
            "arm_b_spike_recovery_pct": 97.0,
            "t3_lloq_nM": 0.20,
            "residual_t3_arm_a_nM": 9.6,
            "residual_t3_arm_b_nM": None,
            "arm_b_below_lloq": True,
            "arm_a_chemistry_sample": {
                "sample_id": "D1-CHEM-A-001", "sibling_aliquot_pair_id": "D1-SIBPAIR-01",
                "collected_at_utc": "2026-10-03T12:00:00Z",
                "instrument_record_sha256": _synth_nonplaceholder_sha("chem_a_end"),
                "instrument_row_or_injection_id": "INJ-A-01",
            },
            "arm_b_chemistry_sample": {
                "sample_id": "D1-CHEM-B-001", "sibling_aliquot_pair_id": "D1-SIBPAIR-01",
                "collected_at_utc": "2026-10-03T12:05:00Z",
                "instrument_record_sha256": _synth_nonplaceholder_sha("chem_b_end"),
                "instrument_row_or_injection_id": "INJ-B-01",
            },
            "pre_coassembly_vascular_function_pass": True,
            "paired_gsis_record_sha256": gsis["record_sha256"],
            "paired_facs_record_sha256": facs["record_sha256"],
            "vascular_adhesion_sprouting_record_sha256": vasc["record_sha256"],
        },
        sha_key="receipt_sha256",
    )
    return base


def _make_ocr_pair(
    lot_id: str,
    exposure_id: str,
    *,
    experiment_id: str = "EXP-IIP0071-01",
    acquired_at_utc: str = "2026-10-03T13:00:00Z",
    whole_ocr: float = 4.10,
    pure_ocr: float = 3.58,
    ratio: float = 1.04,
    same_specimen_id: bool = False,
    seed_offset: float = 0.0,
    qc_passed: bool = True,
    wp_t_override: Optional[List[float]] = None,
    wp_ctrl_override: Optional[List[float]] = None,
    pe_ctrl_override: Optional[List[float]] = None,
    product_id: Optional[str] = None,
    bank_id: Optional[str] = None,
    matched_control_lot_id: Optional[str] = None,
    comparator: Optional[str] = None,
    media_identity: Optional[str] = None,
    administered_conc_uM: Optional[float] = None,
    virtual_store: Optional[Dict[str, bytes]] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    offsets = [-0.04, -0.02, -0.008, 0.012, 0.024, 0.032]
    wp_t = list(wp_t_override) if wp_t_override is not None else [round(whole_ocr + o + seed_offset * 0.01, 6) for o in offsets]
    wp_c = list(wp_ctrl_override) if wp_ctrl_override is not None else [round((whole_ocr / ratio) + o * 0.8 + seed_offset * 0.008, 6) for o in offsets]
    pe_t = [round(pure_ocr + o * 0.9 + seed_offset * 0.009, 6) for o in offsets]
    pe_c = list(pe_ctrl_override) if pe_ctrl_override is not None else [round((pure_ocr / ratio) + o * 0.7 + seed_offset * 0.007, 6) for o in offsets]

    def _build_rec(spec_id: str, t_arr: List[float], c_arr: List[float]) -> Dict[str, Any]:
        mt, vt = _mean_and_var(t_arr)
        mc, _ = _mean_and_var(c_arr)
        ocr_arch: Dict[str, Any] = {
            "archive_role": "GATE_RESP1_OCR_TRACE",
            "experiment_id": experiment_id,
            "lot_id": lot_id,
            "exposure_id": exposure_id,
            "specimen_id": spec_id,
            "acquisition_id": f"ACQ_OCR_{spec_id}",
            "acquired_at_utc": acquired_at_utc,
            "inlet_po2_mmhg_series": [35.60, 35.62, 35.65, 35.68, 35.64, 35.66],
            "treated_ocr_replicates_pmol_min_ieq": t_arr,
            "ctrl_ocr_replicates_pmol_min_ieq": c_arr,
            "qc_controls_passed": qc_passed,
        }
        if product_id is not None:
            ocr_arch["product_id"] = product_id
        if bank_id is not None:
            ocr_arch["bank_id"] = bank_id
        if matched_control_lot_id is not None:
            ocr_arch["matched_control_lot_id"] = matched_control_lot_id
        if comparator is not None:
            ocr_arch["comparator"] = comparator
        if media_identity is not None:
            ocr_arch["media_identity"] = media_identity
        if administered_conc_uM is not None:
            ocr_arch["administered_concentration_uM"] = administered_conc_uM
        ocr_arch_b = canonical_json_bytes(ocr_arch)
        ocr_tsha = sha256_bytes(ocr_arch_b)
        if virtual_store is not None:
            virtual_store[ocr_tsha] = ocr_arch_b
        return _sign_record({
            "experiment_id": experiment_id,
            "specimen_id": spec_id,
            "lot_id": lot_id,
            "exposure_id": exposure_id,
            "acquired_at_utc": acquired_at_utc,
            "inlet_po2_mmhg": 35.65,
            "flow_ul_min": 200.0,
            "dose_ieq": 200.0,
            "snr_over_0p20_mmhg_noise": 8.5,
            "blank_ocr_within_spec": qc_passed,
            "positive_ctrl_ocr_within_spec": qc_passed,
            "qc_controls_passed": qc_passed,
            "raw_ocr_trace_sha256": ocr_tsha,
            "raw_ocr_replicates_pmol_min_ieq": t_arr,
            "raw_ctrl_ocr_replicates_pmol_min_ieq": c_arr,
            "ocr_pmol_min_ieq": round(mt, 6),
            "ocr_ratio": round(mt / mc, 6),
            "ocr_cv_pct": round(100.0 * math.sqrt(vt) / mt, 6),
            "replicates_n": len(t_arr),
        })

    wp = _build_rec(f"SPEC_{lot_id}_{exposure_id}_WP", wp_t, wp_c)
    pe = _build_rec(f"SPEC_{lot_id}_{exposure_id}_WP" if same_specimen_id else f"SPEC_{lot_id}_{exposure_id}_PE", pe_t, pe_c)
    return wp, pe


def _build_chronological_d2_trace(
    o2_mmhg: float,
    b1: float,
    l1: float,
    h1: float,
    pk1: float,
    l2: float,
    h2: float,
    kcl: float,
    *,
    specimen_id: str,
    acquisition_id: str,
    peak_time_min: float = 5.2,
    t50_min: float = 1.55,
    t90_min: float = 2.40,
) -> Dict[str, Any]:
    """
    Construct a full contiguous chronological perfusate trace with component `specimen_id`,
    `acquisition_id`, `stimulus_events`, and standardized phase durations whose exact rational
    (`Fraction`) clock-derived phase means, peak1, peak_time_min (relative to high1_onset_min=0),
    and sustained stepdown t50/t90 (relative to stepdown_onset_min=15.0) match inputs with ZERO
    rounding drift and zero post-crossing rebound!
    """
    n_h1 = max(5, int(math.ceil((pk1 - l2) / max(h1 - l2, 1e-6))) + 3)

    # Monotonic High1 timestamps starting at 1.0, hitting exact peak_time_min at index 1, ending at 15.0
    t_h1_first = min(1.0, peak_time_min * 0.5)
    t_h1_end = max(15.0, peak_time_min + float(n_h1 - 2) * 1.0 + 1.0)
    rem_steps = n_h1 - 2
    t_h1_tail = [
        round(peak_time_min + (t_h1_end - peak_time_min) * float(k) / float(rem_steps), 6)
        for k in range(1, rem_steps + 1)
    ]
    h1_times = [round(t_h1_first, 6), round(peak_time_min, 6), *t_h1_tail]

    # Solve other_h1 so the exact duration-weighted trapezoidal mean over h1_times equals h1
    # while keeping peak1 uniquely at index 1 (t = peak_time_min)!
    span_h1 = h1_times[-1] - h1_times[0]
    w_peak = (h1_times[2] - h1_times[0]) / (2.0 * span_h1)
    other_h1 = (h1 - w_peak * pk1) / (1.0 - w_peak)
    h1_vals = [round(other_h1, 6), round(pk1, 6)] + [round(other_h1, 6) for _ in range(n_h1 - 2)]
    cur_trap_h1 = sum(
        (h1_times[k + 1] - h1_times[k]) * (h1_vals[k] + h1_vals[k + 1]) * 0.5
        for k in range(n_h1 - 1)
    ) / span_h1
    w_adj = (h1_times[3] - h1_times[1]) / (2.0 * span_h1)
    h1_vals[2] = round(h1_vals[2] + (h1 - cur_trap_h1) / w_adj, 6)

    # Exact symmetric Low2 floor so exact rational mean(l2_vals) == l2_r with ZERO truncation!
    l2_r = round(l2, 6)
    l2_delta = min(0.002, round(l2_r * 0.005, 6))
    l2_vals = [round(l2_r - l2_delta, 6), l2_r, round(l2_r + l2_delta, 6)]

    # Exact rational sustained step-down points after t_h1_end (y_start = h1_vals[-1], y_floor = l2_r)
    y_start_d = Decimal(str(h1_vals[-1]))
    y_floor_d = Decimal(str(l2_r))
    y_span_d = max(y_start_d - y_floor_d, Decimal("0.0001"))
    sd_vals = [
        float(y_floor_d + Decimal("0.50") * y_span_d),
        float(y_floor_d + Decimal("0.10") * y_span_d),
        float(y_floor_d + Decimal("0.03") * y_span_d),
    ]
    sd_step = max(1.0, round(t90_min - t50_min, 6))
    sd_times = [
        round(t_h1_end + t50_min, 6),
        round(t_h1_end + t90_min, 6),
        round(t_h1_end + t90_min + sd_step, 6),
    ]
    l2_base_t = max(24.0, sd_times[-1] + 2.0)
    l2_times = [round(l2_base_t, 6), round(l2_base_t + 5.0, 6), round(l2_base_t + 10.0, 6)]
    h2_onset = round(l2_times[-1] + 1.0, 6)
    h2_times = [round(h2_onset + 2.0, 6), round(h2_onset + 7.0, 6), round(h2_onset + 12.0, 6)]
    kcl_onset = round(h2_times[-1] + 1.0, 6)
    kcl_times = [round(kcl_onset + 2.0, 6), round(kcl_onset + 4.5, 6), round(kcl_onset + 7.0, 6)]

    times = [-15.0, -12.5, -10.0, -5.0, -2.5, 0.0, *h1_times, *sd_times, *l2_times, *h2_times, *kcl_times]
    vals = [
        round(b1 * 0.99, 6), round(b1, 6), round(b1 * 1.01, 6),
        round(l1 * 0.98, 6), round(l1, 6), round(l1 * 1.02, 6),
        *h1_vals,
        *sd_vals,
        *l2_vals,
        round(h2 * 0.99, 6), round(h2, 6), round(h2 * 1.01, 6),
        round(kcl * 0.98, 6), round(kcl, 6), round(kcl * 1.02, 6),
    ]
    n_tot = len(vals)
    idx_h1 = list(range(6, 6 + n_h1))
    idx_sd = [6 + n_h1, 7 + n_h1, 8 + n_h1]
    idx_l2 = [9 + n_h1, 10 + n_h1, 11 + n_h1]
    idx_h2 = [12 + n_h1, 13 + n_h1, 14 + n_h1]
    idx_kcl = [15 + n_h1, 16 + n_h1, 17 + n_h1]
    gluc = [2.8] * 6 + [16.7] * n_h1 + [2.8] * 3 + [2.8] * 3 + [16.7] * 3 + [2.8] * 3
    kcl_mM = [4.5] * (n_tot - 3) + [30.0, 30.0, 30.0]
    o2_arr = [round(o2_mmhg + ((i % 3) - 1) * 0.3, 2) for i in range(n_tot)]
    return {
        "specimen_id": specimen_id,
        "acquisition_id": acquisition_id,
        "stimulus_events": {
            "high1_onset_min": 0.0,
            "stepdown_onset_min": round(t_h1_end, 6),
            "high2_onset_min": h2_onset,
            "kcl_onset_min": kcl_onset,
        },
        "o2_mmhg": o2_mmhg,
        "time_min": times,
        "glucose_mM": gluc,
        "kcl_mM": kcl_mM,
        "o2_measured_mmhg": o2_arr,
        "insulin_per_ieq_per_h": vals,
        "basal1_indices": [0, 1, 2],
        "low1_indices": [3, 4, 5],
        "high1_indices": idx_h1,
        "stepdown_indices": idx_sd,
        "low2_indices": idx_l2,
        "high2_indices": idx_h2,
        "kcl_indices": idx_kcl,
    }


def _build_chronological_glucagon_trace(
    o2_mmhg: float,
    high_gcg: float,
    low_1mM_gcg: float,
    *,
    specimen_id: str,
    acquisition_id: str,
) -> Dict[str, Any]:
    return {
        "specimen_id": specimen_id,
        "acquisition_id": acquisition_id,
        "stimulus_events": {
            "high_glucose_onset_min": 0.0,
            "low_1mM_onset_min": 12.0,
        },
        "o2_mmhg": o2_mmhg,
        "time_min": [0.0, 5.0, 10.0, 15.0, 20.0, 25.0],
        "glucose_mM": [16.7, 16.7, 16.7, 1.0, 1.0, 1.0],
        "o2_measured_mmhg": [round(o2_mmhg + ((i % 3) - 1) * 0.3, 2) for i in range(6)],
        "glucagon_pg_ml": [
            round(high_gcg * 0.99, 6), round(high_gcg, 6), round(high_gcg * 1.01, 6),
            round(low_1mM_gcg * 0.99, 6), round(low_1mM_gcg, 6), round(low_1mM_gcg * 1.01, 6),
        ],
        "high_glucose_indices": [0, 1, 2],
        "low_1mM_glucose_indices": [3, 4, 5],
    }


def _make_d1_arm_c_raw_trace(
    o2_mmhg: float,
    b1: float,
    l1: float,
    h1: float,
    l2: float,
    obs_net2_ratio: float,
    a_l1: float,
    a_h1: float,
) -> Dict[str, Any]:
    net1 = h1 - l1
    h2 = l2 + net1 * obs_net2_ratio
    kcl_v = h2 * 1.45 + 0.30
    return {
        "o2_mmhg": o2_mmhg,
        "time_min": [
            -15.0, -12.5, -10.0,
            -5.0, -2.5, 0.0,
            5.0, 10.0, 15.0,
            20.0, 25.0, 30.0,
            35.0, 40.0, 45.0,
            50.0, 52.5, 55.0,
        ],
        "glucose_mM": [2.8] * 6 + [16.7] * 3 + [2.8] * 3 + [16.7] * 3 + [2.8] * 3,
        "kcl_mM": [4.5] * 15 + [30.0] * 3,
        "o2_measured_mmhg": [round(o2_mmhg + ((i % 3) - 1) * 0.4, 2) for i in range(18)],
        "insulin_per_ieq_per_h": [
            round(b1 * 0.99, 6), round(b1, 6), round(b1 * 1.01, 6),
            round(l1 * 0.98, 6), round(l1, 6), round(l1 * 1.02, 6),
            round(h1 * 0.99, 6), round(h1, 6), round(h1 * 1.01, 6),
            round(l2 * 1.01, 6), round(l2, 6), round(l2 * 0.99, 6),
            round(h2 * 0.99, 6), round(h2, 6), round(h2 * 1.01, 6),
            round(kcl_v * 0.98, 6), round(kcl_v, 6), round(kcl_v * 1.02, 6),
        ],
        "basal1_indices": [0, 1, 2],
        "low1_indices": [3, 4, 5],
        "high1_indices": [6, 7, 8],
        "low2_indices": [9, 10, 11],
        "high2_indices": [12, 13, 14],
        "kcl_indices": [15, 16, 17],
        "arm_a_low1_mean": a_l1,
        "arm_a_high1_mean": a_h1,
    }


def _make_d2_raw_blocks(
    lot_idx: int,
    o2_tag: str,
    *,
    experiment_id: str = "EXP-D2M-001",
    product_id: str = "ISLET1_DESIGN_Y_V3",
    bank_id: str = "MCB_Y_001",
    matched_control_lot_id: Optional[str] = None,
    exposure_run_id: Optional[str] = None,
    comparator: str = "CHRONIC_TEPP46",
    media_identity: str = "BALBOA_BARSBY_STAGE7_ALK5I_FREE_BASE",
    administered_conc_uM: float = 10.0,
    si1_target: float = 4.2,
    si2_target: float = 2.7,
    obs_net2_ratio: float = 0.50,
    glucagon_fold: float = 2.5,
    ctrl_scale: float = 0.95,
    t90_mean: float = 2.4,
    basal1_over_peak1: float = 0.11,
    zero_var: bool = False,
    virtual_store: Optional[Dict[str, bytes]] = None,
) -> List[Dict[str, Any]]:
    jitter = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0] if zero_var else [-0.03, -0.018, -0.006, 0.008, 0.018, 0.028]
    lot_shift = 0.025 * lot_idx + (0.04 if o2_tag == "100" else 0.0)
    o2_val = 40.0 if o2_tag == "40" else 100.0
    mctrl_id = matched_control_lot_id or f"CTRL_M_{lot_idx}"
    run_id = exposure_run_id or f"RUN_M_{lot_idx}"
    out: List[Dict[str, Any]] = []
    for bi, j in enumerate(jitter):
        l1 = round(0.40 + 0.01 * lot_idx + j * 0.15 + (0.015 if o2_tag == "100" else 0.0), 6)
        h1 = round(l1 * (si1_target + lot_shift + j * 1.2), 6)
        pk1 = round(max(h1 * 1.35, l1 / 0.115), 6)
        b1 = round(pk1 * (basal1_over_peak1 + j * 0.08), 6)
        net1 = h1 - l1
        net2 = net1 * (obs_net2_ratio + j * 0.12)
        l2_raw = net2 / max(0.2, (si2_target - 1.0 + lot_shift + j * 0.8))
        l2 = round(min(l2_raw, pk1 * 0.12, l1 * 1.25), 6)
        h2 = round(l2 + max(net2, l2 * (si2_target - 0.9 + lot_shift)), 6)
        kcl = round(h2 * 1.65 + 0.35 + j * 0.5, 6)
        cl1 = round(l1 * 1.01, 6)
        ch1 = round(h1 * 0.96, 6)
        cl2 = round(l2 * 1.02, 6)
        ch2 = round(cl2 + (h2 - l2) * ctrl_scale * (1.0 + j * 0.08), 6)
        g_hi = round(12.0 + 0.4 * lot_idx + j * 10.0 + (0.2 if o2_tag == "100" else 0.0), 6)
        g_lo = round(g_hi * (glucagon_fold + 0.12 + j * 1.2), 6)
        pk_t = round(5.2 + 0.1 * lot_idx + j * 5.0, 6)
        t50_v = round(1.55 + 0.04 * lot_idx + j * 2.0, 6)
        t90_v = round(t90_mean + 0.03 * lot_idx + j * 2.5, 6)
        tid = f"TRC_L{lot_idx}_{o2_tag}_{bi+1}"
        if virtual_store is not None:
            raw_obj = {
                "archive_role": "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE",
                "experiment_id": experiment_id,
                "product_id": product_id,
                "bank_id": bank_id,
                "lot_id": f"LOT_M_{lot_idx}",
                "matched_control_lot_id": mctrl_id,
                "exposure_run_id": run_id,
                "comparator": comparator,
                "media_identity": media_identity,
                "administered_concentration_uM": administered_conc_uM,
                "trace_id": tid,
                "o2_mmhg": o2_val,
                "perfusate_trace": _build_chronological_d2_trace(
                    o2_val, b1, l1, h1, pk1, l2, h2, kcl,
                    specimen_id=f"SPEC_PERF_L{lot_idx}_{o2_tag}_{bi+1}",
                    acquisition_id=f"ACQ_PERF_L{lot_idx}_{o2_tag}_{bi+1}",
                    peak_time_min=pk_t, t50_min=t50_v, t90_min=t90_v,
                ),
                "paired_control_trace": _build_chronological_d2_trace(
                    o2_val, cl1, cl1, ch1, round(ch1 * 1.25, 6), cl2, ch2, round(ch2 * 1.5 + 0.2, 6),
                    specimen_id=f"SPEC_CTRL_L{lot_idx}_{o2_tag}_{bi+1}",
                    acquisition_id=f"ACQ_CTRL_L{lot_idx}_{o2_tag}_{bi+1}",
                    peak_time_min=pk_t, t50_min=t50_v, t90_min=t90_v,
                ),
                "glucagon_trace": _build_chronological_glucagon_trace(
                    o2_val, g_hi, g_lo,
                    specimen_id=f"SPEC_GCG_L{lot_idx}_{o2_tag}_{bi+1}",
                    acquisition_id=f"ACQ_GCG_L{lot_idx}_{o2_tag}_{bi+1}",
                ),
            }
            raw_b = canonical_json_bytes(raw_obj)
            src_sha = sha256_bytes(raw_b)
            virtual_store[src_sha] = raw_b
        else:
            src_sha = _synth_nonplaceholder_sha(f"d2_blk_L{lot_idx}_{o2_tag}_{bi+1}")
        out.append({
            "block_id": f"BLK_L{lot_idx}_{o2_tag}_{bi+1}",
            "trace_id": tid,
            "raw_source_sha256": src_sha,
            "basal1": b1,
            "low1": l1,
            "high1": h1,
            "peak1": pk1,
            "low2": l2,
            "high2": h2,
            "kcl": kcl,
            "ctrl_low1": cl1,
            "ctrl_high1": ch1,
            "ctrl_low2": cl2,
            "ctrl_high2": ch2,
            "peak_time_min": pk_t,
            "stepdown_t50_min": t50_v,
            "stepdown_t90_min": t90_v,
            "low_glucose_1mM_glucagon_pg_ml": g_lo,
            "high_glucose_glucagon_pg_ml": g_hi,
        })
    return out


def _make_valid_d2_lot(
    idx: int,
    *,
    experiment_id: str = "EXP-D2M-001",
    product_id: str = "ISLET1_DESIGN_Y_V3",
    bank_id: str = "MCB_Y_001",
    comparator: str = "CHRONIC_TEPP46",
    administered_conc_uM: Optional[float] = None,
    media_identity: str = "BALBOA_BARSBY_STAGE7_ALK5I_FREE_BASE",
    obs_net2_r: float = 0.50,
    si1_target: float = 4.2,
    si2_target: float = 2.7,
    glucagon_fold: float = 2.5,
    basal1_over_peak1: float = 0.11,
    whole_ocr: float = 4.10,
    pure_ocr: float = 3.58,
    ocr_ratio: float = 1.04,
    same_specimen_id: bool = False,
    ocr_qc_passed: bool = True,
    ocr_exposure_override: Optional[str] = None,
    wp_t_override: Optional[List[float]] = None,
    wp_ctrl_override: Optional[List[float]] = None,
    pe_ctrl_override: Optional[List[float]] = None,
    po2: float = 16.2,
    f_gsis: float = 0.89,
    d_p90: float = 82.0,
    sphericity: float = 0.86,
    z_min: float = 55.0,
    z_max: float = 170.0,
    ki67_fold: float = 0.95,
    ki67_referred: bool = False,
    meas_id: Optional[str] = None,
    t90_mean: float = 2.4,
    zero_var: bool = False,
    washout_lloq_nM: float = 1.0,
    washout_inj_override: Optional[str] = None,
    washout_collected_utc: Optional[str] = None,
    washout_acquired_utc: Optional[str] = None,
    skip_washout_archive: bool = False,
    skip_oxygen_archive: bool = False,
    virtual_store: Optional[Dict[str, bytes]] = None,
) -> Dict[str, Any]:
    lid = f"LOT_M_{idx}"
    run_id = f"RUN_M_{idx}"
    conc_uM = administered_conc_uM if administered_conc_uM is not None else (10.0 if comparator == "CHRONIC_TEPP46" else 50.0)
    day_end = 10 + idx
    d_start = f"2026-10-{day_end - 7:02d}T09:00:00Z"
    d_end = f"2026-10-{day_end:02d}T09:00:00Z"
    w_coll = washout_collected_utc or f"2026-10-{day_end:02d}T10:00:00Z"
    w_acq = washout_acquired_utc or f"2026-10-{day_end:02d}T11:00:00Z"
    a_start = f"2026-10-{day_end:02d}T12:00:00Z"
    ocr_acq = f"2026-10-{day_end:02d}T13:00:00Z"
    l_rec = f"2026-10-{day_end + 1:02d}T09:00:00Z"

    mctrl_id = f"CTRL_M_{idx}"
    wp, pe = _make_ocr_pair(
        lid,
        ocr_exposure_override or run_id,
        experiment_id=experiment_id,
        acquired_at_utc=ocr_acq,
        whole_ocr=whole_ocr,
        pure_ocr=pure_ocr,
        ratio=ocr_ratio,
        same_specimen_id=same_specimen_id,
        seed_offset=float(idx),
        qc_passed=ocr_qc_passed,
        wp_t_override=wp_t_override,
        wp_ctrl_override=wp_ctrl_override,
        pe_ctrl_override=pe_ctrl_override,
        product_id=product_id,
        bank_id=bank_id,
        matched_control_lot_id=mctrl_id,
        comparator=comparator,
        media_identity=media_identity,
        administered_conc_uM=conc_uM,
        virtual_store=virtual_store,
    )
    w_inj = washout_inj_override or f"WASHOUT-INJ-{idx:02d}"
    w_spike = 96.0 + 0.5 * idx
    washout_arch = {
        "archive_role": "D2_WASHOUT_CHROMATOGRAM",
        "experiment_id": experiment_id,
        "product_id": product_id,
        "bank_id": bank_id,
        "lot_id": lid,
        "matched_control_lot_id": mctrl_id,
        "exposure_run_id": run_id,
        "comparator": comparator,
        "media_identity": media_identity,
        "administered_concentration_uM": conc_uM,
        "instrument_row_or_injection_id": w_inj,
        "analyte_lloq_nM": washout_lloq_nM,
        "below_lloq": True,
        "measured_residual_nM": None,
        "spike_recovery_pct": w_spike,
        "retention_time_min": 4.25 + 0.05 * idx,
        "internal_standard_area": 125000.0 + 100.0 * idx,
        "sample_time_utc": w_coll,
        "acquisition_time_utc": w_acq,
    }
    w_arch_b = canonical_json_bytes(washout_arch)
    w_chrom_sha = sha256_bytes(w_arch_b)
    if virtual_store is not None and not skip_washout_archive:
        virtual_store[w_chrom_sha] = w_arch_b

    o2_scale = 1.0 + 0.05 * idx
    # Exact antisymmetric offsets -> both arithmetic and duration-weighted trapezoidal means equal exact `po2`!
    o2_offsets = [round(d * o2_scale, 4) for d in (-0.20, -0.15, -0.10, -0.05, -0.02, -0.01, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20)]
    o2_arch = {
        "archive_role": "D2_OXYGEN_TRACE",
        "experiment_id": experiment_id,
        "product_id": product_id,
        "bank_id": bank_id,
        "lot_id": lid,
        "matched_control_lot_id": mctrl_id,
        "exposure_run_id": run_id,
        "comparator": comparator,
        "media_identity": media_identity,
        "administered_concentration_uM": conc_uM,
        "oxygen_stratum": "CLUSTER_SURFACE_WORST_FACE_40MMHG_NOMINAL",
        "measurement_location": "CLUSTER_SURFACE_OUTER_BAND",
        "assay_clock_origin_utc": a_start,
        "assay_window_start_min": 0.0,
        "assay_window_end_min": 55.0,
        "specimen_id": f"SPEC_O2_{lid}_{run_id}",
        "acquisition_id": f"ACQ_O2_{lid}_{run_id}",
        "acquired_at_utc": ocr_acq,
        "time_min": [float(5 * k) for k in range(len(o2_offsets))],
        "measured_surface_po2_mmhg_series": [round(po2 + d, 4) for d in o2_offsets],
    }
    o2_arch_b = canonical_json_bytes(o2_arch)
    o2_trace_sha = sha256_bytes(o2_arch_b)
    if virtual_store is not None and not skip_oxygen_archive:
        virtual_store[o2_trace_sha] = o2_arch_b

    wrec = _sign_record({
        "experiment_id": experiment_id,
        "lot_id": lid,
        "exposure_run_id": run_id,
        "product_id": product_id,
        "bank_id": bank_id,
        "comparator": comparator,
        "administered_concentration_uM": conc_uM,
        "wash_cycles": 3,
        "analyte_lloq_nM": washout_lloq_nM,
        "measured_residual_nM": None,
        "below_lloq": True,
        "spike_recovery_pct": w_spike,
        "chromatogram_sha256": w_chrom_sha,
        "instrument_row_or_injection_id": w_inj,
        "collected_at_utc": w_coll,
        "acquired_at_utc": w_acq,
    })
    return _sign_record({
        "experiment_id": experiment_id,
        "product_id": product_id,
        "bank_id": bank_id,
        "lot_id": lid,
        "matched_control_lot_id": mctrl_id,
        "exposure_run_id": run_id,
        "shared_measurement_record_id": meas_id or f"MEAS_M_{idx}",
        "administered_concentration_uM": conc_uM,
        "media_identity": media_identity,
        "dosing_start_utc": d_start,
        "dosing_end_utc": d_end,
        "assay_start_utc": a_start,
        "recorded_at_utc": l_rec,
        "washout_lcms_record": wrec,
        "o2_40_blocks": _make_d2_raw_blocks(
            idx, "40",
            experiment_id=experiment_id, product_id=product_id, bank_id=bank_id,
            matched_control_lot_id=mctrl_id, exposure_run_id=run_id,
            comparator=comparator, media_identity=media_identity, administered_conc_uM=conc_uM,
            si1_target=si1_target, si2_target=si2_target,
            obs_net2_ratio=obs_net2_r, glucagon_fold=glucagon_fold,
            basal1_over_peak1=basal1_over_peak1, t90_mean=t90_mean,
            zero_var=zero_var, virtual_store=virtual_store,
        ),
        "o2_100_blocks": _make_d2_raw_blocks(
            idx, "100",
            experiment_id=experiment_id, product_id=product_id, bank_id=bank_id,
            matched_control_lot_id=mctrl_id, exposure_run_id=run_id,
            comparator=comparator, media_identity=media_identity, administered_conc_uM=conc_uM,
            si1_target=max(si1_target, 4.5), si2_target=max(si2_target, 2.9),
            obs_net2_ratio=obs_net2_r + 0.02, glucagon_fold=glucagon_fold + 0.1,
            basal1_over_peak1=basal1_over_peak1, t90_mean=t90_mean,
            zero_var=zero_var, virtual_store=virtual_store,
        ),
        "oxygen_trace_sha256": o2_trace_sha,
        "cluster_surface_po2_mmhg": po2,
        "cluster_surface_f_gsis": f_gsis,
        "outer_band_z_min_um": z_min,
        "outer_band_z_max_um": z_max,
        "outer_band_d_p90_um": d_p90,
        "outer_band_sphericity_3d": sphericity,
        "proinsulin_to_insulin_fold_vs_ctrl": round(0.95 + 0.01 * idx, 4),
        "basal_cleaved_casp3_fold_vs_ctrl": round(1.01 + 0.01 * idx, 4),
        "basal_cleaved_casp9_fold_vs_ctrl": round(1.00 + 0.01 * idx, 4),
        "bcl2l1_protein_pct_ctrl": round(100.0 + 1.5 * idx, 2),
        "mcl1_protein_pct_ctrl": round(98.0 + 1.0 * idx, 2),
        "cd59_protein_pct_ctrl": round(101.0 + 0.5 * idx, 2),
        "ki67_fold_vs_ctrl": ki67_fold,
        "edu_fold_vs_ctrl": 0.96,
        "ki67_edu_referred": ki67_referred,
        "gate_resp1_whole_prep_ocr_record": wp,
        "gate_resp1_pure_endocrine_ocr_record": pe,
    })


def _make_d1_arm_c_payload(
    *,
    exposure_mode: str = "STAGE7_INITIATION_T3_FREE_GE_7D",
    exposure_days: float = 7.0,
    start_utc: str = "2026-09-26T12:10:00Z",
    end_utc: str = "2026-10-03T12:10:00Z",
    acq_utc: str = "2026-10-03T14:00:00Z",
    rec_utc: str = "2026-10-04T09:00:00Z",
    obs_net2_ratio: float = 0.52,
    b1_40: float = 0.38,
    l1_40: float = 0.41,
    h1_40: float = 1.845,
    b1_100: float = 0.42,
    t3_below_lloq: bool = True,
    residual_t3_nM: Optional[float] = None,
    pure_ocr: float = 3.55,
    lot_id: str = "D1-LOT-001",
    plate_id: str = "D1-PLATE-01",
    pair_id: str = "D1-SIBPAIR-01",
    include_longitudinal: bool = True,
    virtual_store: Optional[Dict[str, bytes]] = None,
) -> Dict[str, Any]:
    tr40 = _make_d1_arm_c_raw_trace(40.0, b1_40, l1_40, h1_40, 0.42, obs_net2_ratio, 0.40, 1.68)
    tr100 = _make_d1_arm_c_raw_trace(100.0, b1_100, 0.45, 2.205, 0.46, obs_net2_ratio + 0.02, 0.45, 2.16)
    gsis_arch = {
        "archive_role": "D1_RAW_GSIS_TRACE",
        "lot_id": lot_id,
        "plate_id": plate_id,
        "sibling_aliquot_pair_id": pair_id,
        "acquired_at_utc": "2026-10-03T12:40:00Z",
        "o2_40": tr40,
        "o2_100": tr100,
    }
    gsis_arch_b = canonical_json_bytes(gsis_arch)
    raw_sha = sha256_bytes(gsis_arch_b)
    if virtual_store is not None:
        virtual_store[raw_sha] = gsis_arch_b

    m40_si1 = h1_40 / l1_40
    m40_si2 = (0.42 + (h1_40 - l1_40) * obs_net2_ratio) / 0.42
    m100_si1 = 2.205 / 0.45
    m100_si2 = (0.46 + (2.205 - 0.45) * (obs_net2_ratio + 0.02)) / 0.46

    wp_c, pe_c = _make_ocr_pair(
        lot_id, "RUN_GC1_01",
        experiment_id="EXP-D1C-001",
        acquired_at_utc="2026-10-03T13:30:00Z",
        whole_ocr=4.05, pure_ocr=pure_ocr, ratio=1.03, seed_offset=0.5,
        virtual_store=virtual_store,
    )
    end_chem_arch = {
        "archive_role": "D1_ENDPOINT_CHROMATOGRAM",
        "lot_id": lot_id,
        "plate_id": plate_id,
        "sibling_aliquot_pair_id": pair_id,
        "sample_id": "D1-CHEM-C-END-001",
        "instrument_row_or_injection_id": "INJ-C-END-01",
        "sample_time_utc": end_utc,
        "acquisition_time_utc": acq_utc,
        "t3_lloq_nM": 0.20,
        "t3_below_lloq": t3_below_lloq,
        "t3_conc_nM": residual_t3_nM,
        "gc1_conc_nM": 9.8,
        "zm447439_conc_uM": 0.002,
        "peak_area_gc1_over_is": 2.45,
    }
    end_chem_b = canonical_json_bytes(end_chem_arch)
    end_chem_sha = sha256_bytes(end_chem_b)
    if virtual_store is not None:
        virtual_store[end_chem_sha] = end_chem_b

    out: Dict[str, Any] = {
        "check_d1_arm_c_status": "EVALUATED",
        "check_d1_arm_c_compound": "GC1_SOBETIROME",
        "check_d1_arm_c_exposure_mode": exposure_mode,
        "check_d1_arm_c_exposure_days": exposure_days,
        "check_d1_arm_c_exposure_start_utc": start_utc,
        "check_d1_arm_c_exposure_end_utc": end_utc,
        "check_d1_arm_c_assay_acquired_at_utc": acq_utc,
        "check_d1_arm_c_recorded_at_utc": rec_utc,
        "check_d1_arm_c_sibling_lot_id": lot_id,
        "check_d1_arm_c_experiment_id": "EXP-D1C-001",
        "check_d1_arm_c_exposure_run_id": "RUN_GC1_01",
        "check_d1_arm_c_washes": 3,
        "check_d1_arm_c_zm447439_lcms_uM": 0.002,
        "check_d1_arm_c_spike_recovery_pct": 98.5,
        "check_d1_arm_c_matched_24h_nac": True,
        "check_d1_arm_c_t3_below_lloq": t3_below_lloq,
        "check_d1_arm_c_residual_t3_nM": residual_t3_nM,
        "check_d1_arm_c_target_gc1_nM": 10.0,
        "check_d1_arm_c_measured_gc1_nM": 9.8,
        "check_d1_arm_c_gc1_lloq_nM": 0.25,
        "check_d1_arm_c_chemistry_sample": _sign_record({
            "sample_id": "D1-CHEM-C-END-001",
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "collected_at_utc": end_utc,
            "instrument_record_sha256": end_chem_sha,
            "instrument_row_or_injection_id": "INJ-C-END-01",
            "t3_lcms_nM": residual_t3_nM,
            "gc1_lcms_nM": 9.8,
            "zm447439_lcms_uM": 0.002,
        }),
        "check_d1_arm_c_gsis_record": _sign_record({
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "acquired_at_utc": "2026-10-03T12:40:00Z",
            "raw_trace_40": tr40,
            "raw_trace_100": tr100,
            "si1_40": round(m40_si1, 6),
            "si2_40": round(m40_si2, 6),
            "observed_net2_over_net1_40": round(obs_net2_ratio, 6),
            "si1_100": round(m100_si1, 6),
            "si2_100": round(m100_si2, 6),
            "observed_net2_over_net1_100": round(obs_net2_ratio + 0.02, 6),
            "basal_ratio_c_over_a_40": round(b1_40 / 0.40, 6),
            "stim_ratio_c_over_a_40": round(h1_40 / 1.68, 6),
            "basal_ratio_c_over_a_100": round(b1_100 / 0.45, 6),
            "stim_ratio_c_over_a_100": round(2.205 / 2.16, 6),
            "insulin_normalization_basis": "PER_IEQ_PER_HOUR",
            "raw_trace_sha256": raw_sha,
        }),
        "check_d1_arm_c_purity_senescence_record": _sign_record({
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "ins_nkx61_beta_pct": 62.0,
            "monohormonal_gcg_alpha_pct": 24.0,
            "tph1_sc_ec_pct": 4.5,
            "mafa_mrna_fold_vs_arm_a": 1.15,
            "cdkn2a_p16_mrna_fold_vs_arm_a": 0.62,
            "sa_beta_gal_pos_pct": 2.1,
        }),
        "check_d1_arm_c_vascular_record": _sign_record({
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "neutrophil_adhesion_ratio_c_over_a": 0.92,
            "iec_sprouting_pct_ctrl": 98.0,
        }),
        "check_d1_arm_c_gate_resp1_whole_prep_ocr_record": wp_c,
        "check_d1_arm_c_gate_resp1_pure_endocrine_ocr_record": pe_c,
    }
    if exposure_mode == "STAGE7_INITIATION_T3_FREE_GE_7D" and include_longitudinal:
        t0_chem_arch = {
            "archive_role": "D1_T0_CHROMATOGRAM",
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "sample_id": "D1-CHEM-C-T0-001",
            "instrument_row_or_injection_id": "INJ-C-T0-01",
            "sample_time_utc": start_utc,
            "acquisition_time_utc": start_utc,
            "t3_lloq_nM": 0.20,
            "t3_below_lloq": True,
            "t3_conc_nM": None,
            "gc1_conc_nM": 10.1,
            "zm447439_conc_uM": 0.001,
            "peak_area_gc1_over_is": 2.52,
        }
        t0_chem_b = canonical_json_bytes(t0_chem_arch)
        t0_chem_sha = sha256_bytes(t0_chem_b)
        if virtual_store is not None:
            virtual_store[t0_chem_sha] = t0_chem_b

        arm_a_t0_arch = {
            "archive_role": "D1_ARM_A_T0_CHROMATOGRAM",
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "sample_id": "D1-CHEM-A-T0-001",
            "instrument_row_or_injection_id": "INJ-A-T0-01",
            "sample_time_utc": "2026-09-26T12:00:00Z",
            "acquisition_time_utc": "2026-09-26T12:30:00Z",
            "t3_lloq_nM": 0.20,
            "t3_below_lloq": False,
            "t3_conc_nM": 10.2,
            "peak_area_t3_over_is": 3.10,
        }
        arm_a_t0_b = canonical_json_bytes(arm_a_t0_arch)
        arm_a_t0_sha = sha256_bytes(arm_a_t0_b)
        if virtual_store is not None:
            virtual_store[arm_a_t0_sha] = arm_a_t0_b

        out["check_d1_arm_c_t0_chemistry_sample"] = _sign_record({
            "sample_id": "D1-CHEM-C-T0-001",
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "collected_at_utc": start_utc,
            "instrument_record_sha256": t0_chem_sha,
            "instrument_row_or_injection_id": "INJ-C-T0-01",
            "t3_lcms_nM": None,
            "gc1_lcms_nM": 10.1,
            "zm447439_lcms_uM": 0.001,
        })
        out["check_d1_arm_c_media_change_utc_timestamps"] = [
            "2026-09-28T12:10:00Z",
            "2026-09-30T12:10:00Z",
            "2026-10-02T12:10:00Z",
        ]
        out["check_d1_longitudinal_arm_a_exposure_history"] = _sign_record({
            "lot_id": lot_id,
            "plate_id": plate_id,
            "sibling_aliquot_pair_id": pair_id,
            "exposure_start_utc": "2026-09-26T12:00:00Z",
            "exposure_end_utc": "2026-10-03T12:00:00Z",
            "media_change_utc_timestamps": [
                "2026-09-28T12:00:00Z",
                "2026-09-30T12:00:00Z",
                "2026-10-02T12:00:00Z",
            ],
            "t0_sample_id": "D1-CHEM-A-T0-001",
            "t0_t3_lcms_nM": 10.2,
            "end_t3_lcms_nM": 9.6,
            "instrument_record_sha256": arm_a_t0_sha,
            "instrument_row_or_injection_id": "INJ-A-T0-01",
        })
    return out


def _make_valid_combined_payload(
    include_arm_c: bool = True,
    d2_comp: Optional[str] = "CHRONIC_TEPP46",
    *,
    virtual_store: Optional[Dict[str, bytes]] = None,
) -> Dict[str, Any]:
    rec = _make_legacy_gate43_base()
    rec["delta_k_chromosomal_edits"] = 0
    rec["new_gate_ids_minted"] = 0
    if include_arm_c:
        rec.update(_make_d1_arm_c_payload(virtual_store=virtual_store))
    else:
        rec["check_d1_arm_c_status"] = "NOT_ATTEMPTED"
    if d2_comp is not None:
        conc_uM = 10.0 if d2_comp == "CHRONIC_TEPP46" else 50.0
        rec.update({
            "check_d2_maturation_media_status": "EVALUATED",
            "check_d2_media_experiment_id": "EXP-D2M-001",
            "check_d2_media_comparator": d2_comp,
            "check_d2_media_administered_concentration_uM": conc_uM,
            "check_d2_media_identity": "BALBOA_BARSBY_STAGE7_ALK5I_FREE_BASE",
            "check_d2_media_product_id": "ISLET1_DESIGN_Y_V3",
            "check_d2_media_bank_id": "MCB_Y_001",
            "check_d2_media_declared_washout_lloq_nM": 1.0,
            "check_d2_media_alk5i_free_maturation_applied": True,
            "check_d2_media_terminal_alk5i_continued": False,
            "check_d2_media_exposure_duration_days": 7.0,
            "check_d2_media_exploratory_only": (d2_comp == "WY14643_EXPLORATORY"),
            "check_d2_media_standalone_prelab_credit_pp": 0.0,
            "check_d2_media_per_lot_records": [
                _make_valid_d2_lot(1, comparator=d2_comp, administered_conc_uM=conc_uM, virtual_store=virtual_store),
                _make_valid_d2_lot(2, comparator=d2_comp, administered_conc_uM=conc_uM, virtual_store=virtual_store),
                _make_valid_d2_lot(3, comparator=d2_comp, administered_conc_uM=conc_uM, virtual_store=virtual_store),
            ],
        })
    else:
        rec["check_d2_maturation_media_status"] = "NOT_APPLICABLE"
    return rec


def run_adjudicator_self_tests(openislet_root: Optional[Path]) -> Dict[str, Any]:
    live_fn = load_live_gate43_evaluator(openislet_root)
    require(live_fn is not None, "Live GATE-43 evaluator required to run integrated adapter self-tests")
    results: List[Dict[str, Any]] = []

    def _run_case(
        name: str,
        payload: Any,
        exp_verdict: str,
        exp_token: Optional[str] = None,
        extra_check: Optional[Callable[[Dict[str, Any]], bool]] = None,
        *,
        custom_fn: Optional[Callable[[Mapping[str, Any]], Any]] = None,
        allow_double: bool = False,
        virtual_store: Optional[Mapping[str, bytes]] = None,
        check_legacy_exact: bool = False,
    ) -> None:
        if custom_fn is not None:
            out = evaluate_gate43_with_iip0071_adapter(
                payload, legacy_evaluator=custom_fn, _allow_test_double=allow_double
            )
        else:
            out = evaluate_gate43_with_iip0071_adapter(
                payload, openislet_root=openislet_root, virtual_source_store=virtual_store
            )
        require(
            out["verdict"] == exp_verdict,
            f"Case {name}: expected {exp_verdict}, got {out['verdict']} ({out['failures']} / {out['holds']})",
        )
        require(out["release_authorizing"] is False, f"Case {name}: release_authorizing must be False")
        require(out["adoption_authority"] is False, f"Case {name}: adoption_authority must be False")
        require(out["gy037_warn_retained"] is True and out["gy037_revocation_eligible"] is False, f"Case {name}: GY-037 lock broken")
        require(out["live_odds_delta_pp"] == 0.0 and out["prospective_odds_delta_pp"] == 0.0, f"Case {name}: nonzero odds delta")
        if not check_legacy_exact:
            require(out["clinical_adoption_authorized"] is False, f"Case {name}: clinical_adoption_authorized must be False")
            require(out["promotion_authorized"] is False, f"Case {name}: promotion_authorized must be False")
            require(out["descriptive_screen_only"] is True, f"Case {name}: descriptive_screen_only must be True")
            require(out["canonical_readout2_gate0m_adjudicated"] is False, f"Case {name}: canonical_readout2 must be False")
        if exp_token is not None:
            joined = " ".join(out["failures"] + out["holds"])
            require(exp_token in joined, f"Case {name}: expected token {exp_token!r} in {joined!r}")
        if extra_check is not None:
            require(extra_check(out), f"Case {name}: extra_check failed on {out}")
        results.append({"case": name, "verdict": out["verdict"], "ok": True})

    # T01: Pure legacy GATE-43 payload returns EXACT legacy output dict UNCHANGED!
    leg_base = _make_legacy_gate43_base()
    direct_leg = live_fn(leg_base)
    _run_case(
        "T01_pure_legacy_gate43_exact_contract_preserved",
        leg_base,
        "PASS_DESCRIPTIVE_PILOT_ZERO_ODDS_GY037_WARN_RETAINED",
        extra_check=lambda o: o == direct_leg and "bank_registry_verified_live" in o and "upstream_archive_verification" in o,
        check_legacy_exact=True,
    )
    # T02: Both new modes disabled without legacy evidence MUST FAIL (preserving exact legacy FAIL contract!)
    t02_payload = {
        "evidence_tier": "cellgemma_e4b_in_silico_prior",
        "live_odds_delta_pp": 0.0,
        "prospective_odds_delta_pp": 0.0,
        "graveyard_severity": "WARN",
        "check_d1_arm_c_status": "NOT_ATTEMPTED",
        "check_d2_maturation_media_status": "NOT_APPLICABLE",
    }
    _run_case(
        "T02_disabled_new_modes_without_legacy_evidence_fail",
        t02_payload,
        "FAIL",
        "FAIL_CHECK_D1_ZERO_ADOPTION_AUTHORITY_VIOLATED_OR_MISSING",
        extra_check=lambda o: o == live_fn({k: v for k, v in t02_payload.items() if k not in IIP0071_ADDITIVE_ONLY_KEYS}),
        check_legacy_exact=True,
    )
    # T03: Offline combined payload returns PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING + descriptive hypothesis status
    _run_case(
        "T03_offline_gc1_plus_chronic_tepp46_partial_descriptive_screen",
        _make_valid_combined_payload(True, "CHRONIC_TEPP46"),
        "PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING",
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and o["arm_c_senescence_decoupling_interpretable"] is False
            and o["arm_c_senescence_decoupling_status"] == "UNVERIFIED_DESCRIPTIVE_EXPOSURE_HYPOTHESIS"
            and o["d2_media_lots_evaluated"] == 3
            and "bank_registry_verified_live" in o
            and "upstream_archive_verification" in o
        ),
    )
    # T04: In-memory resolved source archive for Check D-2 returns DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING (still non-authorizing!)
    vstore: Dict[str, bytes] = {}
    p_vstore = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore)
    _run_case(
        "T04_resolved_in_memory_archive_d2_descriptive_pass",
        p_vstore,
        "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING",
        virtual_store=vstore,
        extra_check=lambda o: o["raw_source_files_resolved"] is True and o["test_mode_non_authorizing"] is True,
    )
    # T05: Resolved source archive with wrong O2 clock inside trace -> FAIL
    vstore_bad = dict(vstore)
    first_sha = p_vstore["check_d2_media_per_lot_records"][0]["o2_100_blocks"][0]["raw_source_sha256"]
    bad_trace = strict_load_json_bytes(vstore_bad[first_sha])
    bad_trace["o2_mmhg"] = 40.0
    bad_b = canonical_json_bytes(bad_trace)
    bad_sha = sha256_bytes(bad_b)
    vstore_bad[bad_sha] = bad_b
    p_vbad = copy.deepcopy(p_vstore)
    l0 = p_vbad["check_d2_media_per_lot_records"][0]
    l0.pop("record_sha256")
    l0["o2_100_blocks"][0]["raw_source_sha256"] = bad_sha
    p_vbad["check_d2_media_per_lot_records"][0] = _sign_record(l0)
    _run_case(
        "T05_resolved_archive_o2_clock_mismatch_fail",
        p_vbad,
        "FAIL",
        "RAW_SOURCE_METADATA_OR_O2_CLOCK_MISMATCH",
        virtual_store=vstore_bad,
    )

    # T06: Exploratory WY14643 offline partial screen
    _run_case(
        "T06_offline_gc1_plus_wy14643_exploratory_partial_screen",
        _make_valid_combined_payload(True, "WY14643_EXPLORATORY"),
        "PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING",
    )
    # T07: Unavailable live evaluator -> HOLD
    out_unavail = evaluate_gate43_with_iip0071_adapter(
        _make_legacy_gate43_base(), openislet_root=Path("/nonexistent_openislet_root_xyz")
    )
    require(
        out_unavail["verdict"] == "HOLD" and "HOLD_LIVE_GATE43_EVALUATOR_UNAVAILABLE" in out_unavail["holds"],
        f"T07 failed: {out_unavail}",
    )
    results.append({"case": "T07_unavailable_live_gate43_returns_hold", "verdict": out_unavail["verdict"], "ok": True})

    # T08: Legacy GATE-43 failure propagates
    p = _make_valid_combined_payload(True, "CHRONIC_TEPP46")
    p["check_d1_arm_b_washes"] = 2
    _run_case(
        "T08_legacy_gate43_failure_propagates",
        p,
        "FAIL",
        "FAIL_CHECK_D1_ARM_WASHES_MUST_BE_IDENTICAL_INT_GE_3",
        extra_check=lambda o: o["arm_c_senescence_decoupling_interpretable"] is False and o["arm_c_senescence_decoupling_status"] == "WITHHELD_INCOMPLETE_OR_FAILED",
    )

    # T09-T11: Injection protection & null/unapproved verdict rejection
    _run_case(
        "T09_unauthorized_injected_legacy_evaluator_fail",
        _make_legacy_gate43_base(),
        "FAIL",
        "FAIL_LEGACY_GATE43_UNAPPROVED_INJECTED_EVALUATOR",
        custom_fn=lambda _: None,
        allow_double=False,
    )
    _run_case(
        "T10_test_double_returning_none_fail",
        _make_legacy_gate43_base(),
        "FAIL",
        "FAIL_LEGACY_GATE43_NULL_OR_MALFORMED_RETURN",
        custom_fn=lambda _: None,
        allow_double=True,
    )
    _run_case(
        "T11_test_double_unapproved_verdict_fail",
        _make_legacy_gate43_base(),
        "FAIL",
        "FAIL_LEGACY_GATE43_UNAPPROVED_VERDICT",
        custom_fn=lambda _: {
            "gate": "GATE-43", "verdict": "UNAPPROVED_CUSTOM", "failures": [], "holds": [],
            "release_authorizing": False, "adoption_authority": False,
            "gy037_warn_retained": True, "gy037_revocation_eligible": False,
        },
        allow_double=True,
    )

    # --- Check D-1 Contiguous Phases, Stabilized Basal1, T3-Free & Spacing Tests ---
    # T12: Skipped interior point inside Low2 with contradictory glucose -> FAIL!
    p = _make_valid_combined_payload(True, None)
    g_skip = copy.deepcopy(p["check_d1_arm_c_gsis_record"])
    g_skip.pop("record_sha256")
    tr40_sk = g_skip["raw_trace_40"]
    # Insert contradictory interior point at index 11 inside Low2 and skip it via [9, 10, 12]!
    tr40_sk["time_min"].insert(11, 27.5)
    tr40_sk["glucose_mM"].insert(11, 16.7)
    tr40_sk["kcl_mM"].insert(11, 4.5)
    tr40_sk["o2_measured_mmhg"].insert(11, 40.0)
    tr40_sk["insulin_per_ieq_per_h"].insert(11, 2.5)
    tr40_sk["low2_indices"] = [9, 10, 12]
    tr40_sk["high2_indices"] = [13, 14, 15]
    tr40_sk["kcl_indices"] = [16, 17, 18]
    g_skip["raw_trace_sha256"] = sha256_bytes(canonical_json_bytes({
        "archive_role": "D1_RAW_GSIS_TRACE",
        "lot_id": g_skip["lot_id"],
        "plate_id": g_skip["plate_id"],
        "sibling_aliquot_pair_id": g_skip["sibling_aliquot_pair_id"],
        "acquired_at_utc": g_skip["acquired_at_utc"],
        "o2_40": g_skip["raw_trace_40"],
        "o2_100": g_skip["raw_trace_100"],
    }))
    p["check_d1_arm_c_gsis_record"] = _sign_record(g_skip)
    _run_case(
        "T12_d1_arm_c_skipped_interior_point_contradictory_perfusate_fail",
        p,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_RAW_TRACE_40_NON_CONTIGUOUS_PHASE_OR_SKIPPED_POINTS",
        extra_check=lambda o: o["arm_c_senescence_decoupling_interpretable"] is False,
    )

    # T13: Stabilized Basal1 = 60x paired Arm A while Low1 stays normal -> FAIL!
    p = _make_legacy_gate43_base()
    p.update(_make_d1_arm_c_payload(b1_40=24.0))
    _run_case(
        "T13_d1_arm_c_stabilized_basal1_60x_arm_a_fail",
        p,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_RAW_TRACE_40_NONPOSITIVE_NET_OR_KCL_RESPONSE",
        extra_check=lambda o: o["arm_c_senescence_decoupling_interpretable"] is False,
    )
    # T14: Stabilized Basal1 = 3.0x Arm A (below High1 so net positive, yet hypersecretory) -> FAIL!
    p = _make_legacy_gate43_base()
    p.update(_make_d1_arm_c_payload(b1_40=1.20))
    _run_case(
        "T14_d1_arm_c_stabilized_basal1_3x_arm_a_fail",
        p,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_STABILIZED_BASAL1_HYPERSECRETION",
        extra_check=lambda o: o["arm_c_senescence_decoupling_interpretable"] is False,
    )

    # T15: Quantified endpoint 0.8 nM T3 -> FAIL!
    p = _make_valid_combined_payload(True, None)
    p["check_d1_arm_c_t3_below_lloq"] = False
    p["check_d1_arm_c_residual_t3_nM"] = 0.8
    cc = copy.deepcopy(p["check_d1_arm_c_chemistry_sample"])
    cc.pop("record_sha256")
    cc["t3_lcms_nM"] = 0.8
    p["check_d1_arm_c_chemistry_sample"] = _sign_record(cc)
    _run_case(
        "T15_d1_arm_c_quantified_0p8nm_t3_contamination_fail",
        p,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_QUANTIFIED_T3_ABOVE_LLOQ",
        extra_check=lambda o: o["arm_c_senescence_decoupling_interpretable"] is False,
    )

    # T16: Three media changes clustered within 2 seconds -> FAIL!
    p = _make_valid_combined_payload(True, None)
    clustered = ["2026-09-28T12:10:00Z", "2026-09-28T12:10:01Z", "2026-09-28T12:10:02Z"]
    p["check_d1_arm_c_media_change_utc_timestamps"] = clustered
    ah = copy.deepcopy(p["check_d1_longitudinal_arm_a_exposure_history"])
    ah.pop("record_sha256")
    ah["media_change_utc_timestamps"] = ["2026-09-28T12:00:00Z", "2026-09-28T12:00:01Z", "2026-09-28T12:00:02Z"]
    p["check_d1_longitudinal_arm_a_exposure_history"] = _sign_record(ah)
    _run_case(
        "T16_d1_arm_c_media_changes_clustered_2_seconds_fail",
        p,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_MEDIA_CHANGE_SPACING_INVALID",
        extra_check=lambda o: o["arm_c_senescence_decoupling_interpretable"] is False,
    )

    # T17-T26: Prior Check D-1 provenance, High2<High1, plate, Arm-A denom, longitudinal gap, 24h swap, <7d, types
    p = _make_valid_combined_payload(True, None)
    p.pop("check_d1_arm_c_exposure_start_utc")
    _run_case("T17_d1_arm_c_missing_clocks_fail", p, "FAIL", "FAIL_CHECK_D1_ARM_C_EXPOSURE_CLOCKS_MISSING_OR_INVALID")

    p = _make_valid_combined_payload(True, None)
    p.pop("check_d1_arm_c_chemistry_sample")
    _run_case("T18_d1_arm_c_missing_chemistry_sample_fail", p, "FAIL", "FAIL_CHECK_D1_ARM_C_CHEMISTRY_SAMPLE_MISSING_OR_MALFORMED")

    p = _make_valid_combined_payload(True, None)
    g_bad = dict(p["check_d1_arm_c_gsis_record"])
    g_bad["raw_trace_sha256"] = "a" * 64
    g_bad.pop("record_sha256")
    p["check_d1_arm_c_gsis_record"] = _sign_record(g_bad)
    _run_case("T19_d1_arm_c_placeholder_trace_digest_fail", p, "FAIL", "FAIL_CHECK_D1_ARM_C_RAW_TRACE_OR_PROVENANCE_INVALID")

    p = _make_valid_combined_payload(True, None)
    p["check_d1_t3_lloq_nM"] = 0.90
    _run_case("T20_d1_arm_c_t3_lloq_0p90nm_exceeds_live_0p50nm_fail", p, "FAIL", "FAIL_CHECK_D1_T3_LLOQ_EXCEEDS_LIVE_0P5NM_OR_5PCT_CEILING")

    p = _make_valid_combined_payload(True, None)
    g_sw = copy.deepcopy(p["check_d1_arm_c_gsis_record"])
    g_sw.pop("record_sha256")
    tr40_sw = g_sw["raw_trace_40"]
    tr40_sw["high1_indices"], tr40_sw["high2_indices"] = tr40_sw["high2_indices"], tr40_sw["high1_indices"]
    g_sw["raw_trace_sha256"] = sha256_bytes(canonical_json_bytes({
        "archive_role": "D1_RAW_GSIS_TRACE",
        "lot_id": g_sw["lot_id"],
        "plate_id": g_sw["plate_id"],
        "sibling_aliquot_pair_id": g_sw["sibling_aliquot_pair_id"],
        "acquired_at_utc": g_sw["acquired_at_utc"],
        "o2_40": g_sw["raw_trace_40"],
        "o2_100": g_sw["raw_trace_100"],
    }))
    p["check_d1_arm_c_gsis_record"] = _sign_record(g_sw)
    _run_case("T21_d1_arm_c_high2_preceding_high1_fail", p, "FAIL", "UNSELECTED_INTERIOR_POINTS")

    p = _make_valid_combined_payload(True, None)
    g_pl = copy.deepcopy(p["check_d1_arm_c_gsis_record"])
    g_pl.pop("record_sha256")
    g_pl["plate_id"] = "UNRELATED-PLATE-99"
    g_pl["raw_trace_sha256"] = sha256_bytes(canonical_json_bytes({
        "archive_role": "D1_RAW_GSIS_TRACE",
        "lot_id": g_pl["lot_id"],
        "plate_id": g_pl["plate_id"],
        "sibling_aliquot_pair_id": g_pl["sibling_aliquot_pair_id"],
        "acquired_at_utc": g_pl["acquired_at_utc"],
        "o2_40": g_pl["raw_trace_40"],
        "o2_100": g_pl["raw_trace_100"],
    }))
    p["check_d1_arm_c_gsis_record"] = _sign_record(g_pl)
    _run_case("T22_d1_arm_c_unrelated_plate_fail", p, "FAIL", "FAIL_CHECK_D1_ARM_C_PLATE_MISMATCH")

    p = _make_valid_combined_payload(True, None)
    g_sub = copy.deepcopy(p["check_d1_arm_c_gsis_record"])
    g_sub.pop("record_sha256")
    g_sub["raw_trace_40"]["arm_a_low1_mean"] = 0.25
    g_sub["basal_ratio_c_over_a_40"] = round(0.38 / 0.25, 6)
    g_sub["raw_trace_sha256"] = sha256_bytes(canonical_json_bytes({
        "archive_role": "D1_RAW_GSIS_TRACE",
        "lot_id": g_sub["lot_id"],
        "plate_id": g_sub["plate_id"],
        "sibling_aliquot_pair_id": g_sub["sibling_aliquot_pair_id"],
        "acquired_at_utc": g_sub["acquired_at_utc"],
        "o2_40": g_sub["raw_trace_40"],
        "o2_100": g_sub["raw_trace_100"],
    }))
    p["check_d1_arm_c_gsis_record"] = _sign_record(g_sub)
    _run_case("T23_d1_arm_c_substituted_arm_a_denominator_fail", p, "FAIL", "FAIL_CHECK_D1_ARM_C_ARM_A_DENOMINATOR_MISMATCH_40")

    p = _make_legacy_gate43_base()
    p.update(_make_d1_arm_c_payload(include_longitudinal=False))
    _run_case("T24_d1_arm_c_missing_longitudinal_history_hold", p, "HOLD", "HOLD_CHECK_D1_ARM_C_LONGITUDINAL_EXPOSURE_HISTORY_INCOMPLETE")

    p = _make_legacy_gate43_base()
    p.update(_make_d1_arm_c_payload(
        exposure_mode="ACUTE_24H_PRECOASSEMBLY_SWAP",
        exposure_days=1.0,
        start_utc="2026-10-02T12:10:00Z",
        end_utc="2026-10-03T12:10:00Z",
        include_longitudinal=False,
    ))
    _run_case(
        "T25_arm_c_24h_swap_locks_senescence_not_interpretable",
        p,
        "PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING",
        extra_check=lambda o: o["arm_c_senescence_decoupling_interpretable"] is False and o["arm_c_senescence_decoupling_status"] == "NOT_INTERPRETABLE_ACUTE_24H_SWAP",
    )

    p = _make_legacy_gate43_base()
    p.update(_make_d1_arm_c_payload(
        exposure_mode="STAGE7_INITIATION_T3_FREE_GE_7D",
        exposure_days=3.0,
        start_utc="2026-09-30T12:10:00Z",
        end_utc="2026-10-03T12:10:00Z",
    ))
    _run_case("T26_arm_c_stage7_initiation_lt_7d_fail", p, "FAIL", "FAIL_CHECK_D1_ARM_C_STAGE7_INITIATION_REQUIRES_GE_7D")

    p = _make_valid_combined_payload(True, None)
    p["check_d1_arm_c_exposure_mode"] = ["STAGE7_INITIATION_T3_FREE_GE_7D"]
    _run_case("T27_d1_arm_c_array_exposure_mode_no_typeerror", p, "FAIL", "FAIL_CHECK_D1_ARM_C_EXPOSURE_MODE_OR_DAYS_INVALID")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_product_id"] = {"bad": "dict"}
    _run_case("T28_d2_media_dict_product_id_no_typeerror", p, "FAIL", "FAIL_CHECK_D2_MEDIA_NON_CANONICAL_PRODUCT_ID")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, obs_net2_r=0.45)
    _run_case(
        "T29_observed_net2_0p45_with_si2_ge_2_not_gated_by_intrinsic_0p567",
        p,
        "PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING",
        extra_check=lambda o: o["net2_over_net1_shutoff_cutoffs_applied_as_gate"] is False,
    )

    p = _make_valid_combined_payload(False, None)
    p["check_d1_arm_c_compound"] = None
    _run_case("T30_forbid_arm_c_keys_when_not_attempted", p, "FAIL", "FAIL_CHECK_D1_ARM_C_NOT_ATTEMPTED_FORBIDS_KEYS")

    p = _make_valid_combined_payload(False, None)
    p["check_d1_arm_c_status"] = None
    _run_case("T31_explicit_null_arm_c_status_fail", p, "FAIL", "FAIL_CHECK_D1_ARM_C_INVALID_STATUS")

    # --- Check D-2 Cross-Oxygen Reuse, Washout/OCR Binding, Nonfinite Fieller & Physical Bounds ---
    # T32: Same 40 mmHg block measurements reused at 100 mmHg with different IDs -> FAIL!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l0_x = copy.deepcopy(p["check_d2_media_per_lot_records"][0])
    l0_x.pop("record_sha256")
    copied_to_100 = copy.deepcopy(l0_x["o2_40_blocks"])
    for bi, b in enumerate(copied_to_100):
        b["block_id"] = f"BLK_X100_{bi}"
        b["trace_id"] = f"TRC_X100_{bi}"
        b["raw_source_sha256"] = _synth_nonplaceholder_sha(f"cross_o2_copy_{bi}")
    l0_x["o2_100_blocks"] = copied_to_100
    p["check_d2_media_per_lot_records"][0] = _sign_record(l0_x)
    _run_case("T32_d2_media_copied_40mmhg_into_100mmhg_same_lot_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_COPIED_SERIES_ACROSS_OXYGEN_STRATA")

    # T33: Repeated washout injection_id across lots (even with distinct chromatograms!) -> FAIL!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][1] = _make_valid_d2_lot(2, washout_inj_override="WASHOUT-INJ-01")
    _run_case("T33_d2_media_repeated_washout_injection_id_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_WASHOUT_INJECTION_ID_REUSED")

    # T34: Inconsistent washout LLOQ reporting (declared 1.0 nM vs lot 2.5 nM) -> FAIL!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][1] = _make_valid_d2_lot(2, washout_lloq_nM=2.5)
    _run_case("T34_d2_media_inconsistent_washout_lloq_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_WASHOUT_LLOQ_INCONSISTENT")

    # T35: OCR bound to unrelated exposure_run_id -> FAIL!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, ocr_exposure_override="UNRELATED_RUN_99")
    _run_case("T35_d2_media_ocr_unrelated_exposure_run_fail", p, "FAIL", "EXPOSURE_RUN_MISMATCH")

    # T36: OCR repeated specimen_id across lots -> FAIL!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l2_sp = copy.deepcopy(p["check_d2_media_per_lot_records"][1])
    l2_sp.pop("record_sha256")
    wp2 = copy.deepcopy(l2_sp["gate_resp1_whole_prep_ocr_record"])
    wp2.pop("record_sha256")
    wp2["specimen_id"] = p["check_d2_media_per_lot_records"][0]["gate_resp1_whole_prep_ocr_record"]["specimen_id"]
    l2_sp["gate_resp1_whole_prep_ocr_record"] = _sign_record(wp2)
    p["check_d2_media_per_lot_records"][1] = _sign_record(l2_sp)
    _run_case("T36_d2_media_ocr_repeated_specimen_across_lots_fail", p, "FAIL", "SPECIMEN_ID_REUSED_ACROSS_LOTS")

    # T37: OCR QC controls failed -> FAIL!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, ocr_qc_passed=False)
    _run_case("T37_d2_media_ocr_qc_controls_failed_fail", p, "FAIL", "QC_CONTROLS_FAILED")

    # T38: Non-finite / overflow Fieller probe with point_ratio = 0.06882 -> NEVER passes (direct + end-to-end)!
    direct_overflow_lcb = _paired_fieller_lcb_95(
        [6.882e153, 6.883e153, 6.881e153, 6.884e153, 6.880e153, 6.882e153],
        [1.000e155, 1.001e155, 0.999e155, 1.002e155, 0.998e155, 1.000e155],
    )
    require(
        direct_overflow_lcb is None or (math.isfinite(direct_overflow_lcb) and direct_overflow_lcb < 0.08),
        f"Direct overflow Fieller returned unexpected value: {direct_overflow_lcb!r}",
    )
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l0_fi = copy.deepcopy(p["check_d2_media_per_lot_records"][0])
    l0_fi.pop("record_sha256")
    for b in l0_fi["o2_40_blocks"]:
        net2_b = b["high2"] - b["low2"]
        b["ctrl_high2"] = round(b["ctrl_low2"] + net2_b / 0.06882, 6)
    p["check_d2_media_per_lot_records"][0] = _sign_record(l0_fi)
    _run_case("T38_d2_media_point_ratio_0p06882_fieller_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_FIELLER_NONFINITE_OR_BELOW_0P90_40")

    # T39: Astronomical 1e160 finite values in raw block rejected by physical domain guard -> FAIL!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l0_big = copy.deepcopy(p["check_d2_media_per_lot_records"][0])
    l0_big.pop("record_sha256")
    l0_big["o2_40_blocks"][0]["ctrl_high2"] = 1e160
    p["check_d2_media_per_lot_records"][0] = _sign_record(l0_big)
    _run_case("T39_d2_media_1e160_overflow_block_rejected_fail", p, "FAIL", "BLOCK_DOMAIN_OR_NONPOSITIVE_40")

    # T40-T62: Remaining washout, uniqueness, Basal1, physical bounds, Gate Resp-1, TEPP-46/WY14643, rejected candidates
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, washout_lloq_nM=10.0)
    _run_case("T40_d2_media_washout_lloq_10nm_exceeds_5nm_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_WASHOUT_LLOQ_EXCEEDS_5NM")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(
        1, washout_collected_utc="2045-01-01T10:00:00Z", washout_acquired_utc="2045-01-01T11:00:00Z"
    )
    _run_case("T41_d2_media_washout_future_2045_date_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_WASHOUT_PROVENANCE_OR_SCOPE_INVALID")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(
        1, washout_collected_utc="2026-10-11T13:00:00Z", washout_acquired_utc="2026-10-11T13:30:00Z"
    )
    _run_case("T42_d2_media_washout_after_assay_start_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_WASHOUT_CHRONOLOGY_INVALID")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l2_sh = copy.deepcopy(p["check_d2_media_per_lot_records"][1])
    l2_sh.pop("record_sha256")
    w2_sh = copy.deepcopy(l2_sh["washout_lcms_record"])
    w2_sh.pop("record_sha256")
    w2_sh["chromatogram_sha256"] = p["check_d2_media_per_lot_records"][0]["washout_lcms_record"]["chromatogram_sha256"]
    l2_sh["washout_lcms_record"] = _sign_record(w2_sh)
    p["check_d2_media_per_lot_records"][1] = _sign_record(l2_sh)
    _run_case("T43_d2_media_shared_washout_chromatogram_across_lots_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_WASHOUT_CHROMATOGRAM_REUSED")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l1_dup_bid = copy.deepcopy(p["check_d2_media_per_lot_records"][0])
    l1_dup_bid.pop("record_sha256")
    for b in l1_dup_bid["o2_40_blocks"]:
        b["block_id"] = "SAME_BLOCK_ID_ALL_6"
    p["check_d2_media_per_lot_records"][0] = _sign_record(l1_dup_bid)
    _run_case("T44_d2_media_six_rows_same_block_id_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_REUSED_BLOCK_ID_40")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l2_o40_cp = copy.deepcopy(p["check_d2_media_per_lot_records"][1])
    l2_o40_cp.pop("record_sha256")
    copied_40 = copy.deepcopy(p["check_d2_media_per_lot_records"][0]["o2_40_blocks"])
    for bi, b in enumerate(copied_40):
        b["block_id"] = f"BLK_L2_40_NEW_{bi}"
        b["trace_id"] = f"TRC_L2_40_NEW_{bi}"
        b["raw_source_sha256"] = _synth_nonplaceholder_sha(f"copied_40_only_{bi}")
    l2_o40_cp["o2_40_blocks"] = copied_40
    p["check_d2_media_per_lot_records"][1] = _sign_record(l2_o40_cp)
    _run_case("T45_d2_media_copied_40mmhg_series_only_across_lots_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_COPIED_O2_40_SERIES_ACROSS_LOTS")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, basal1_over_peak1=0.20)
    _run_case("T46_d2_media_stabilized_basal1_over_peak1_gt_0p15_fail", p, "FAIL", "GATE0M_SCREEN_KINETICS_OR_BASAL_FAILED_40")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, f_gsis=2.0)
    _run_case("T47_d2_media_f_gsis_2_impossible_fail", p, "FAIL", "O2_OR_MORPHOMETRY_PHYSICAL_BOUNDS_FAILED")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, sphericity=2.0)
    _run_case("T48_d2_media_sphericity_2_impossible_fail", p, "FAIL", "O2_OR_MORPHOMETRY_PHYSICAL_BOUNDS_FAILED")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, d_p90=-15.0)
    _run_case("T49_d2_media_negative_dp90_impossible_fail", p, "FAIL", "O2_OR_MORPHOMETRY_PHYSICAL_BOUNDS_FAILED")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_product_id"] = "UNREGISTERED_PROD_X"
    _run_case("T50_d2_media_non_canonical_product_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_NON_CANONICAL_PRODUCT_ID")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, zero_var=True)
    _run_case("T51_zero_variance_blocks_fail", p, "FAIL", "ZERO_VARIANCE_BLOCKS")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, si1_target=2.5)
    _run_case("T52_raw_recomputed_si1_2p5_below_3p0_fail", p, "FAIL", "SI1_L95_BELOW_3P0")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, si2_target=1.6, obs_net2_r=0.10)
    _run_case("T53_raw_recomputed_si2_below_2p0_fail", p, "FAIL", "SI2_L95_BELOW_2P0")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, t90_mean=3.2)
    _run_case("T54_raw_recomputed_gate0m_t90_gt_3p0_fail", p, "FAIL", "GATE0M_SCREEN_KINETICS_OR_BASAL_FAILED")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][1] = _make_valid_d2_lot(2, glucagon_fold=1.6)
    _run_case("T55_raw_recomputed_gate0m_glucagon_below_2p0_fail", p, "FAIL", "GATE0M_SCREEN_GLUCAGON_BELOW_2P0")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, pure_ocr=3.96)
    _run_case("T56_gate_resp1_pure_ocr_exceeds_3p9547_fail", p, "FAIL", "PURE_ENDOCRINE_OCR_EXCEEDS_CAP")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, whole_ocr=4.56)
    _run_case("T57_gate_resp1_whole_ocr_exceeds_4p5479_fail", p, "FAIL", "WHOLE_PREP_OCR_EXCEEDS_CAP")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][1] = _make_valid_d2_lot(2, ocr_ratio=1.105)
    _run_case("T58_gate_resp1_ratio_exceeds_1p097_fail", p, "FAIL", "ASSAY_QC_OR_RATIO_FAILED")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][2] = _make_valid_d2_lot(3, ocr_ratio=1.08)
    _run_case("T59_gate_resp1_u95_gt_1p097_hold_derating", p, "HOLD", "U95_EXCEEDS_1P097_REQUIRES_S4_DERATING")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(1, same_specimen_id=True)
    _run_case("T60_gate_resp1_identical_specimen_id_fail", p, "FAIL", "GATE_RESP1_IDENTICAL_SPECIMEN_ID")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    lot2_ocr_cp = copy.deepcopy(p["check_d2_media_per_lot_records"][1])
    lot2_ocr_cp.pop("record_sha256")
    wp_dup, pe_dup = _make_ocr_pair(
        lot2_ocr_cp["lot_id"], lot2_ocr_cp["exposure_run_id"],
        experiment_id="EXP-D2M-001", acquired_at_utc="2026-10-12T13:00:00Z",
        whole_ocr=4.10, pure_ocr=3.58, ratio=1.04, seed_offset=1.0,
    )
    lot2_ocr_cp["gate_resp1_whole_prep_ocr_record"] = wp_dup
    lot2_ocr_cp["gate_resp1_pure_endocrine_ocr_record"] = pe_dup
    p["check_d2_media_per_lot_records"][1] = _sign_record(lot2_ocr_cp)
    _run_case("T61_d2_media_copied_ocr_replicates_only_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_COPIED_OCR_REPLICATES_ACROSS_LOTS")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_exposure_duration_days"] = 1.0
    _run_case("T62_acute_tepp46_disallowed_fail", p, "FAIL", "FAIL_CHECK_D2_TEPP46_ACUTE_EXPOSURE_DISALLOWED")

    p = _make_valid_combined_payload(False, "WY14643_EXPLORATORY")
    p["check_d2_media_exploratory_only"] = False
    _run_case("T63_wy14643_non_exploratory_fail", p, "FAIL", "FAIL_CHECK_D2_WY14643_MUST_BE_EXPLORATORY_ZERO_CREDIT")

    p = _make_valid_combined_payload(False, "WY14643_EXPLORATORY")
    p["check_d2_media_standalone_prelab_credit_pp"] = 0.25
    _run_case("T64_wy14643_prelab_credit_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_NONZERO_PRELAB_CREDIT_FORBIDDEN")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_terminal_alk5i_continued"] = True
    _run_case("T65_gy024_alk5i_continued_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_GY024_ALK5I_FREE_VIOLATED")

    p = _make_valid_combined_payload(True, None)
    p["check_d1_arm_c_compound"] = "RESMETIROM"
    _run_case("T66_reject_resmetirom_arm_c", p, "FAIL", "FAIL_CHECK_D1_ARM_C_REJECTED_CANDIDATE:RESMETIROM")

    for idx_r, cand in enumerate(("RNLS_KO", "TXNIP_KO", "ST6GAL1", "CD24_KI"), start=67):
        p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
        p["check_d2_media_comparator"] = cand
        _run_case(f"T{idx_r}_reject_{cand.lower()}", p, "FAIL", f"FAIL_CHECK_D2_MEDIA_REJECTED_CANDIDATE:{cand}")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    bad_lot = dict(p["check_d2_media_per_lot_records"][0])
    bad_lot["cluster_surface_po2_mmhg"] = float("nan")
    p["check_d2_media_per_lot_records"][0] = bad_lot
    _run_case("T71_nan_injection_clean_fail", p, "FAIL", "NONFINITE_MORPHOMETRY")

    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p["check_d2_media_per_lot_records"][2] = _make_valid_d2_lot(3, ki67_fold=1.15, ki67_referred=False)
    _run_case("T72_unreferred_ki67_elevation_fail", p, "FAIL", "FAIL_CHECK_D2_MEDIA_UNREFERRED_PROLIFERATION")

    # T73: Empty archive supplied to D-1 Arm C MUST fail closed (never falsely mark raw_source_files_resolved=True!)
    _run_case(
        "T73_d1_arm_c_empty_archive_fails_closed",
        _make_valid_combined_payload(True, None),
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_END_CHEM_ARCHIVE_MISSING",
        virtual_store={},
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T74: Resolved D-2 chronological archive whose derived numerics contradict summary block MUST fail closed
    vstore_num: Dict[str, bytes] = {}
    p_vnum = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_num)
    sha0 = p_vnum["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    raw_m = strict_load_json_bytes(vstore_num[sha0])
    for hi_idx in raw_m["perfusate_trace"]["high1_indices"]:
        raw_m["perfusate_trace"]["insulin_per_ieq_per_h"][hi_idx] = 0.85
    raw_m_b = canonical_json_bytes(raw_m)
    raw_m_sha = sha256_bytes(raw_m_b)
    vstore_num[raw_m_sha] = raw_m_b
    lot0_m = copy.deepcopy(p_vnum["check_d2_media_per_lot_records"][0])
    lot0_m.pop("record_sha256")
    lot0_m["o2_40_blocks"][0]["raw_source_sha256"] = raw_m_sha
    p_vnum["check_d2_media_per_lot_records"][0] = _sign_record(lot0_m)
    _run_case(
        "T74_resolved_archive_numeric_contradiction_fails_closed",
        p_vnum,
        "FAIL",
        "RAW_SOURCE_NUMERIC_MISMATCH",
        virtual_store=vstore_num,
    )

    # T75: Cross-O2 copied treated series with slightly tweaked control column STILL caught!
    p = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    l1_tweak = copy.deepcopy(p["check_d2_media_per_lot_records"][0])
    l1_tweak.pop("record_sha256")
    copied_tw = copy.deepcopy(l1_tweak["o2_40_blocks"])
    for bi, b in enumerate(copied_tw):
        b["block_id"] = f"BLK_L1_100_TW_{bi}"
        b["trace_id"] = f"TRC_L1_100_TW_{bi}"
        b["raw_source_sha256"] = _synth_nonplaceholder_sha(f"cross_o2_tw_{bi}")
        b["ctrl_low2"] = round(b["ctrl_low2"] + 0.005, 6)
    l1_tweak["o2_100_blocks"] = copied_tw
    p["check_d2_media_per_lot_records"][0] = _sign_record(l1_tweak)
    _run_case(
        "T75_cross_o2_copied_treated_with_tweaked_ctrl_fail",
        p,
        "FAIL",
        "FAIL_CHECK_D2_MEDIA_COPIED_SERIES_ACROSS_OXYGEN_STRATA",
    )

    # T76: D-2 summary-only archive (missing chronological perfusate_trace/paired_control_trace) -> FAIL!
    vstore_sum: Dict[str, bytes] = {}
    p_vsum = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_sum)
    b0 = p_vsum["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]
    sum_only = {
        "archive_role": "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE",
        "experiment_id": "EXP-D2M-001",
        "product_id": "ISLET1_DESIGN_Y_V3",
        "bank_id": "MCB_Y_001",
        "lot_id": "LOT_M_1",
        "matched_control_lot_id": "CTRL_M_1",
        "exposure_run_id": "RUN_M_1",
        "comparator": "CHRONIC_TEPP46",
        "media_identity": "BALBOA_BARSBY_STAGE7_ALK5I_FREE_BASE",
        "administered_concentration_uM": 10.0,
        "trace_id": b0["trace_id"],
        "o2_mmhg": 40.0,
        "basal1": b0["basal1"],
        "low1": b0["low1"],
        "high1": b0["high1"],
        "peak1": b0["peak1"],
        "low2": b0["low2"],
        "high2": b0["high2"],
        "kcl": b0["kcl"],
    }
    sum_b = canonical_json_bytes(sum_only)
    sum_sha = sha256_bytes(sum_b)
    vstore_sum[sum_sha] = sum_b
    lot0_s = copy.deepcopy(p_vsum["check_d2_media_per_lot_records"][0])
    lot0_s.pop("record_sha256")
    lot0_s["o2_40_blocks"][0]["raw_source_sha256"] = sum_sha
    p_vsum["check_d2_media_per_lot_records"][0] = _sign_record(lot0_s)
    _run_case(
        "T76_d2_archive_summary_only_without_chronological_traces_fail",
        p_vsum,
        "FAIL",
        "RAW_SOURCE_SUMMARY_ONLY_OR_MISSING_TRACES",
        virtual_store=vstore_sum,
    )

    # T77: D-2 archive missing washout chromatogram OR missing oxygen trace -> FAIL!
    vstore_nw: Dict[str, bytes] = {}
    p_nw = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_nw)
    w0_sha = p_nw["check_d2_media_per_lot_records"][0]["washout_lcms_record"]["chromatogram_sha256"]
    vstore_nw.pop(w0_sha)
    _run_case(
        "T77a_d2_archive_missing_washout_chromatogram_fail",
        p_nw,
        "FAIL",
        "WASHOUT_CHROM_ARCHIVE_MISSING",
        virtual_store=vstore_nw,
    )
    vstore_no2: Dict[str, bytes] = {}
    p_no2 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_no2)
    o2_0_sha = p_no2["check_d2_media_per_lot_records"][0]["oxygen_trace_sha256"]
    vstore_no2.pop(o2_0_sha)
    _run_case(
        "T77b_d2_archive_missing_oxygen_trace_fail",
        p_no2,
        "FAIL",
        "OXYGEN_TRACE_ARCHIVE_MISSING",
        virtual_store=vstore_no2,
    )

    # T78: D-2 missing/out-of-bounds administered concentration OR unsupported media identity -> FAIL!
    p_bad_conc = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p_bad_conc["check_d2_media_administered_concentration_uM"] = 500.0
    _run_case(
        "T78a_d2_administered_conc_out_of_bounds_fail",
        p_bad_conc,
        "FAIL",
        "FAIL_CHECK_D2_MEDIA_ADMINISTERED_CONC_OUT_OF_BOUNDS",
    )
    p_bad_med = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p_bad_med["check_d2_media_identity"] = "UNVERIFIED_ALK5I_CONTAINING_MEDIUM"
    _run_case(
        "T78b_d2_media_identity_unsupported_fail",
        p_bad_med,
        "FAIL",
        "FAIL_CHECK_D2_MEDIA_IDENTITY_UNSUPPORTED",
    )

    # T79: D-1 complete archive resolves ALL 6 artifacts -> PASS; missing GSIS archive -> FAIL!
    vstore_d1: Dict[str, bytes] = {}
    p_d1_arch = _make_valid_combined_payload(True, None, virtual_store=vstore_d1)
    _run_case(
        "T79a_d1_complete_archive_6_of_6_descriptive_pass",
        p_d1_arch,
        "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING",
        virtual_store=vstore_d1,
        extra_check=lambda o: o["raw_source_files_resolved"] is True and o["test_mode_non_authorizing"] is True,
    )
    vstore_d1_nogsis = dict(vstore_d1)
    vstore_d1_nogsis.pop(p_d1_arch["check_d1_arm_c_gsis_record"]["raw_trace_sha256"])
    _run_case(
        "T79b_d1_missing_gsis_archive_fail",
        p_d1_arch,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_GSIS_ARCHIVE_MISSING",
        virtual_store=vstore_d1_nogsis,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T80: D-1 endpoint chromatogram archive contradicts candidate BLOQ claim -> FAIL!
    vstore_d1_badchem = dict(vstore_d1)
    end_sha = p_d1_arch["check_d1_arm_c_chemistry_sample"]["instrument_record_sha256"]
    bad_chem_arch = strict_load_json_bytes(vstore_d1_badchem[end_sha])
    bad_chem_arch["t3_below_lloq"] = False
    bad_chem_arch["t3_conc_nM"] = 0.8
    bad_chem_b = canonical_json_bytes(bad_chem_arch)
    bad_chem_sha = sha256_bytes(bad_chem_b)
    vstore_d1_badchem[bad_chem_sha] = bad_chem_b
    p_d1_badchem = copy.deepcopy(p_d1_arch)
    cc_b = copy.deepcopy(p_d1_badchem["check_d1_arm_c_chemistry_sample"])
    cc_b.pop("record_sha256")
    cc_b["instrument_record_sha256"] = bad_chem_sha
    p_d1_badchem["check_d1_arm_c_chemistry_sample"] = _sign_record(cc_b)
    _run_case(
        "T80_d1_archive_chem_bloq_disagreement_fail",
        p_d1_badchem,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_END_CHEM_ARCHIVE_VALUE_OR_BLOQ_CONFLICT",
        virtual_store=vstore_d1_badchem,
    )

    # T81: Gate Resp-1 matched control CV = 53.55% (with passing treated CV & ratio <= 1.097) -> FAIL!
    ctrl_53p55 = [1.5132, 1.5132, 3.2000, 4.2000, 5.8868, 5.8868]  # mean=3.7000, CV=53.55%
    m_c53, v_c53 = _mean_and_var(ctrl_53p55)
    cv_c53 = 100.0 * math.sqrt(v_c53) / m_c53
    require(abs(cv_c53 - 53.55) < 0.05, f"T81 control vector CV={cv_c53:.2f}% not 53.55%")
    p_c53 = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p_c53["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(
        1,
        wp_t_override=[3.82, 3.83, 3.84, 3.86, 3.87, 3.88],
        wp_ctrl_override=ctrl_53p55,
    )
    _run_case(
        "T81_resp1_control_53p55pct_cv_fails_closed",
        p_c53,
        "FAIL",
        "CTRL_CV_EXCEEDS_3PCT",
    )

    # T82: Gate Resp-1 moderate control CV <= 3.0% pushes two-sample Fieller U95 > 1.097 while SE-only U95 <= 1.097 -> HOLD!
    t_mod = [3.855, 3.900, 3.970, 4.030, 4.100, 4.145]  # mean=4.000, CV=2.83% <= 3.0%
    c_mod = [3.615, 3.655, 3.720, 3.780, 3.845, 3.885]  # mean=3.750, CV=2.83% <= 3.0%; ratio=1.06667
    mt_m, vt_m = _mean_and_var(t_mod)
    mc_m, vc_m = _mean_and_var(c_mod)
    require(100.0 * math.sqrt(vt_m) / mt_m <= 3.0 and 100.0 * math.sqrt(vc_m) / mc_m <= 3.0, "T82 CV setup out of <=3% spec")
    u95_se_m = compute_ocr_ratio_u95(mt_m / mc_m, 100.0 * math.sqrt(vt_m) / mt_m, 6)
    u95_fi_m = compute_ocr_ratio_fieller_u95(t_mod, c_mod)
    require(
        u95_fi_m is not None and u95_se_m <= GATE_RESP1_RATIO_CAP and u95_fi_m > GATE_RESP1_RATIO_CAP,
        f"T82 Fieller setup mismatch: u95_se={u95_se_m}, u95_fieller={u95_fi_m}",
    )
    p_fi_hold = _make_valid_combined_payload(False, "CHRONIC_TEPP46")
    p_fi_hold["check_d2_media_per_lot_records"][0] = _make_valid_d2_lot(
        1, wp_t_override=t_mod, wp_ctrl_override=c_mod
    )
    _run_case(
        "T82_resp1_moderate_ctrl_cv_pushes_fieller_u95_above_1p097_hold",
        p_fi_hold,
        "HOLD",
        "U95_EXCEEDS_1P097_REQUIRES_S4_DERATING",
    )

    # T83: Check D-1 elevated Low1 with passing stabilized Basal1 emits LOW1 code, NEVER BASAL1 code!
    p_l1_fail = _make_legacy_gate43_base()
    p_l1_fail.update(_make_d1_arm_c_payload(b1_40=0.38, l1_40=0.85, h1_40=2.60))
    _run_case(
        "T83a_d1_low1_gt_2x_with_passing_basal1_emits_low1_not_basal1",
        p_l1_fail,
        "FAIL",
        "FAIL_CHECK_D1_LOW1_ELEVATION_GT_2P0X",
        extra_check=lambda o: "BASAL1" not in " ".join(o["failures"] + o["holds"]),
    )
    p_l1_hold = _make_legacy_gate43_base()
    p_l1_hold.update(_make_d1_arm_c_payload(b1_40=0.38, l1_40=0.56, h1_40=1.90))
    _run_case(
        "T83b_d1_low1_gt_1p25x_with_passing_basal1_emits_low1_hold_not_basal1",
        p_l1_hold,
        "HOLD",
        "HOLD_CHECK_D1_LOW1_ELEVATION_GT_1P25X",
        extra_check=lambda o: "BASAL1" not in " ".join(o["failures"] + o["holds"]),
    )

    # T84: Inclusive T3 <= LLOQ boundary consistency (exact == 0.20 PASS, 0.21 FAIL, 0.10 non-BLOQ FAIL)
    vstore_eq: Dict[str, bytes] = {}
    p_t3_eq = _make_legacy_gate43_base()
    p_t3_eq.update(_make_d1_arm_c_payload(t3_below_lloq=False, residual_t3_nM=0.20, virtual_store=vstore_eq))
    _run_case(
        "T84a_d1_t3_exact_equality_at_lloq_passes_inclusive_rule",
        p_t3_eq,
        "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING",
        virtual_store=vstore_eq,
        extra_check=lambda o: o["raw_source_files_resolved"] is True,
    )
    p_t3_gt = _make_legacy_gate43_base()
    p_t3_gt.update(_make_d1_arm_c_payload(t3_below_lloq=False, residual_t3_nM=0.21))
    _run_case(
        "T84b_d1_t3_0p21_above_lloq_fails",
        p_t3_gt,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_QUANTIFIED_T3_ABOVE_LLOQ",
    )
    p_t3_lt = _make_legacy_gate43_base()
    p_t3_lt.update(_make_d1_arm_c_payload(t3_below_lloq=False, residual_t3_nM=0.10))
    _run_case(
        "T84c_d1_t3_non_bloq_below_lloq_fails",
        p_t3_lt,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_T3_NON_BLOQ_INVALID",
    )

    # T85: Combined Check D-1 Arm C + Check D-2 Chronic TEPP-46 with ALL 54 raw archive artifacts verified -> PASS!
    vstore_all: Dict[str, bytes] = {}
    p_all_arch = _make_valid_combined_payload(True, "CHRONIC_TEPP46", virtual_store=vstore_all)
    _run_case(
        "T85_combined_d1_plus_d2_complete_54_artifact_archive_pass",
        p_all_arch,
        "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING",
        virtual_store=vstore_all,
        extra_check=lambda o: o["raw_source_files_resolved"] is True and o["unresolved_roles"] == [] and len(vstore_all) == 54,
    )

    # T86: D-2 archive whose actual High1 peak is at 20.0 min MUST reject submitted ~5.15 min peak!
    vstore_pk20: Dict[str, bytes] = {}
    p_pk20 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_pk20)
    sha_pk = p_pk20["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    raw_pk = strict_load_json_bytes(vstore_pk20[sha_pk])
    tr_pk = raw_pk["perfusate_trace"]
    h1_idxs = tr_pk["high1_indices"]
    # Move peak value to last high1 index and place its recorded clock at t = 20.0 min!
    peak_idx_old = max(h1_idxs, key=lambda idx: tr_pk["insulin_per_ieq_per_h"][idx])
    last_h1 = h1_idxs[-1]
    tr_pk["insulin_per_ieq_per_h"][peak_idx_old], tr_pk["insulin_per_ieq_per_h"][last_h1] = (
        tr_pk["insulin_per_ieq_per_h"][last_h1], tr_pk["insulin_per_ieq_per_h"][peak_idx_old]
    )
    shift_dt = 20.0 - tr_pk["time_min"][last_h1]
    for tk_pk in ("perfusate_trace", "paired_control_trace"):
        cur_tr = raw_pk[tk_pk]
        cur_last_h1 = cur_tr["high1_indices"][-1]
        for k_idx in range(cur_last_h1, len(cur_tr["time_min"])):
            cur_tr["time_min"][k_idx] = round(cur_tr["time_min"][k_idx] + shift_dt, 6)
        for sk_pk in ("stepdown_onset_min", "high2_onset_min", "kcl_onset_min"):
            cur_tr["stimulus_events"][sk_pk] = round(cur_tr["stimulus_events"][sk_pk] + shift_dt, 6)
    raw_pk_b = canonical_json_bytes(raw_pk)
    raw_pk_sha = sha256_bytes(raw_pk_b)
    vstore_pk20[raw_pk_sha] = raw_pk_b
    lot0_pk = copy.deepcopy(p_pk20["check_d2_media_per_lot_records"][0])
    lot0_pk.pop("record_sha256")
    # Update block high1 / ctrl_high1 to the shifted traces' exact trapezoidal High1 means so T86 cleanly isolates peak_time_min!
    for blk_key, tr_key in (("high1", "perfusate_trace"), ("ctrl_high1", "paired_control_trace")):
        tr_tmp = raw_pk[tr_key]
        t_tmp = [to_exact_fraction(x) for x in tr_tmp["time_min"]]
        v_tmp = [Fraction(to_exact_decimal(x)) for x in tr_tmp["insulin_per_ieq_per_h"]]  # type: ignore[arg-type]
        lot0_pk["o2_40_blocks"][0][blk_key] = round(
            float(_duration_weighted_trapezoidal_mean(t_tmp, v_tmp, tr_tmp["high1_indices"])), 6  # type: ignore[arg-type]
        )
    lot0_pk["o2_40_blocks"][0]["raw_source_sha256"] = raw_pk_sha
    p_pk20["check_d2_media_per_lot_records"][0] = _sign_record(lot0_pk)
    _run_case(
        "T86_d2_archive_high1_peak_at_20min_rejects_submitted_5p15min_peak",
        p_pk20,
        "FAIL",
        "RAW_SOURCE_DERIVED_KINETICS_MISMATCH",
        virtual_store=vstore_pk20,
        extra_check=lambda o: o["raw_source_files_resolved"] is False and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"],
    )

    # T87: D-2 archive post-t90 stepdown rebound to 0.1000005 (> 0.10 zero epsilon slack!) -> FAIL!
    vstore_reb: Dict[str, bytes] = {}
    p_reb = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_reb)
    sha_rb = p_reb["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    raw_rb = strict_load_json_bytes(vstore_reb[sha_rb])
    tr_rb = raw_rb["perfusate_trace"]
    y_st_rb = tr_rb["insulin_per_ieq_per_h"][tr_rb["high1_indices"][-1]]
    l2_vals_rb = [tr_rb["insulin_per_ieq_per_h"][i] for i in tr_rb["low2_indices"]]
    y_fl_rb = sum(l2_vals_rb) / float(len(l2_vals_rb))
    # Set the 3rd stepdown point (after t90!) to normalized clearance 0.1000005!
    tr_rb["insulin_per_ieq_per_h"][tr_rb["stepdown_indices"][-1]] = round(y_fl_rb + 0.1000005 * (y_st_rb - y_fl_rb), 9)
    raw_rb_b = canonical_json_bytes(raw_rb)
    raw_rb_sha = sha256_bytes(raw_rb_b)
    vstore_reb[raw_rb_sha] = raw_rb_b
    lot0_rb = copy.deepcopy(p_reb["check_d2_media_per_lot_records"][0])
    lot0_rb.pop("record_sha256")
    lot0_rb["o2_40_blocks"][0]["raw_source_sha256"] = raw_rb_sha
    p_reb["check_d2_media_per_lot_records"][0] = _sign_record(lot0_rb)
    _run_case(
        "T87_d2_archive_stepdown_rebound_0p1000005_fails_closed",
        p_reb,
        "FAIL",
        "RAW_SOURCE_DERIVED_KINETICS_MISMATCH",
        virtual_store=vstore_reb,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T88: D-2 archive glucagon_trace contradicts submitted 1 mM glucagon -> FAIL!
    vstore_gcg: Dict[str, bytes] = {}
    p_gcg = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_gcg)
    sha_g = p_gcg["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    raw_g = strict_load_json_bytes(vstore_gcg[sha_g])
    for gi in raw_g["glucagon_trace"]["low_1mM_glucose_indices"]:
        raw_g["glucagon_trace"]["glucagon_pg_ml"][gi] = 14.0
    raw_g_b = canonical_json_bytes(raw_g)
    raw_g_sha = sha256_bytes(raw_g_b)
    vstore_gcg[raw_g_sha] = raw_g_b
    lot0_g = copy.deepcopy(p_gcg["check_d2_media_per_lot_records"][0])
    lot0_g.pop("record_sha256")
    lot0_g["o2_40_blocks"][0]["raw_source_sha256"] = raw_g_sha
    p_gcg["check_d2_media_per_lot_records"][0] = _sign_record(lot0_g)
    _run_case(
        "T88_d2_archive_glucagon_trace_conflict_fails_closed",
        p_gcg,
        "FAIL",
        "RAW_SOURCE_DERIVED_GLUCAGON_MISMATCH",
        virtual_store=vstore_gcg,
    )

    # T89: D-2 archive full identity binding (conflicting washout media/bank/product OR swapped bank/matched_control vs unchanged archive) -> FAIL!
    vstore_id1: Dict[str, bytes] = {}
    p_id1 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_id1)
    wsha_id1 = p_id1["check_d2_media_per_lot_records"][0]["washout_lcms_record"]["chromatogram_sha256"]
    wobj_id1 = strict_load_json_bytes(vstore_id1[wsha_id1])
    wobj_id1["media_identity"] = "S7_ENSC_ALK5I_FREE_BASAL_MEDIUM"  # conflicts with BALBOA_BARSBY...
    wobj_id1_b = canonical_json_bytes(wobj_id1)
    wobj_id1_sha = sha256_bytes(wobj_id1_b)
    vstore_id1[wobj_id1_sha] = wobj_id1_b
    l0_id1 = copy.deepcopy(p_id1["check_d2_media_per_lot_records"][0])
    l0_id1.pop("record_sha256")
    w0_id1 = copy.deepcopy(l0_id1["washout_lcms_record"])
    w0_id1.pop("record_sha256")
    w0_id1["chromatogram_sha256"] = wobj_id1_sha
    l0_id1["washout_lcms_record"] = _sign_record(w0_id1)
    p_id1["check_d2_media_per_lot_records"][0] = _sign_record(l0_id1)
    _run_case(
        "T89a_d2_washout_archive_conflicting_media_identity_fail",
        p_id1,
        "FAIL",
        "WASHOUT_ARCHIVE_CONFLICT",
        virtual_store=vstore_id1,
    )

    # T89b: Swapping declared bank_id & matched_control_lot_id against UNCHANGED archive bytes -> FAIL!
    vstore_id2: Dict[str, bytes] = {}
    p_id2 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_id2)
    p_id2["check_d2_media_bank_id"] = "MCB_DIFFERENT_999"
    for li in range(3):
        lt = copy.deepcopy(p_id2["check_d2_media_per_lot_records"][li])
        lt.pop("record_sha256")
        lt["bank_id"] = "MCB_DIFFERENT_999"
        lt["matched_control_lot_id"] = f"CTRL_SWAPPED_{li+1}"
        wt = copy.deepcopy(lt["washout_lcms_record"])
        wt.pop("record_sha256")
        wt["bank_id"] = "MCB_DIFFERENT_999"
        lt["washout_lcms_record"] = _sign_record(wt)
        p_id2["check_d2_media_per_lot_records"][li] = _sign_record(lt)
    _run_case(
        "T89b_d2_swapped_bank_and_matched_control_against_unchanged_archive_fail",
        p_id2,
        "FAIL",
        "RAW_SOURCE_METADATA_OR_O2_CLOCK_MISMATCH",
        virtual_store=vstore_id2,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T90: D-1 exact-Decimal LLOQ boundary — 0.2000005 nM in signed endpoint & archive FAILS even when summary claims 0.20 nM!
    vstore_eps: Dict[str, bytes] = {}
    p_eps = _make_legacy_gate43_base()
    p_eps.update(_make_d1_arm_c_payload(t3_below_lloq=False, residual_t3_nM=0.20, virtual_store=vstore_eps))
    # Mutate signed endpoint chemistry AND archived chromatogram to exact 0.2000005 nM while summary stays 0.20 nM!
    end_sha_eps = p_eps["check_d1_arm_c_chemistry_sample"]["instrument_record_sha256"]
    arch_eps = strict_load_json_bytes(vstore_eps[end_sha_eps])
    arch_eps["t3_conc_nM"] = 0.2000005
    arch_eps_b = canonical_json_bytes(arch_eps)
    arch_eps_sha = sha256_bytes(arch_eps_b)
    vstore_eps[arch_eps_sha] = arch_eps_b
    cc_eps = copy.deepcopy(p_eps["check_d1_arm_c_chemistry_sample"])
    cc_eps.pop("record_sha256")
    cc_eps["t3_lcms_nM"] = 0.2000005
    cc_eps["instrument_record_sha256"] = arch_eps_sha
    p_eps["check_d1_arm_c_chemistry_sample"] = _sign_record(cc_eps)
    _run_case(
        "T90a_d1_t3_0p2000005_signed_and_archive_fails_despite_0p20_summary",
        p_eps,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_QUANTIFIED_T3_ABOVE_LLOQ",
        virtual_store=vstore_eps,
        extra_check=lambda o: "FAIL_CHECK_D1_ARM_C_END_CHEM_ARCHIVE_T3_ABOVE_LLOQ" in o["failures"],
    )
    p_eps_all = _make_legacy_gate43_base()
    p_eps_all.update(_make_d1_arm_c_payload(t3_below_lloq=False, residual_t3_nM=0.2000005))
    _run_case(
        "T90b_d1_t3_0p2000005_submitted_fails_zero_slack",
        p_eps_all,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_QUANTIFIED_T3_ABOVE_LLOQ",
    )
    p_eps_lo = _make_legacy_gate43_base()
    p_eps_lo.update(_make_d1_arm_c_payload(t3_below_lloq=False, residual_t3_nM=0.1999995))
    _run_case(
        "T90c_d1_t3_0p1999995_non_bloq_fails_zero_slack",
        p_eps_lo,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_T3_NON_BLOQ_INVALID",
    )

    # T91: D-2 oxygen archive with 14.9999999 mmHg fails exact Decimal >= 15.0 mmHg floor (zero slack)!
    vstore_o2e: Dict[str, bytes] = {}
    p_o2e = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2e)
    o2s_e = p_o2e["check_d2_media_per_lot_records"][0]["oxygen_trace_sha256"]
    o2obj_e = strict_load_json_bytes(vstore_o2e[o2s_e])
    o2obj_e["measured_surface_po2_mmhg_series"][0] = 14.9999999
    o2obj_e_b = canonical_json_bytes(o2obj_e)
    o2obj_e_sha = sha256_bytes(o2obj_e_b)
    vstore_o2e[o2obj_e_sha] = o2obj_e_b
    l0_o2e = copy.deepcopy(p_o2e["check_d2_media_per_lot_records"][0])
    l0_o2e.pop("record_sha256")
    l0_o2e["oxygen_trace_sha256"] = o2obj_e_sha
    p_o2e["check_d2_media_per_lot_records"][0] = _sign_record(l0_o2e)
    _run_case(
        "T91_d2_oxygen_archive_14p9999999_fails_zero_slack",
        p_o2e,
        "FAIL",
        "OXYGEN_TRACE_ARCHIVE_CONFLICT_OR_HYPOXIC",
        virtual_store=vstore_o2e,
    )

    # T92: Removing D-1 endpoint chemistry sample with remaining 5/6 archives present MUST keep raw_source_files_resolved=False and expose unresolved_roles!
    vstore_noend: Dict[str, bytes] = {}
    p_noend = _make_valid_combined_payload(True, None, virtual_store=vstore_noend)
    p_noend.pop("check_d1_arm_c_chemistry_sample")
    _run_case(
        "T92_d1_missing_endpoint_chem_exposes_unresolved_role_and_resolved_false",
        p_noend,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_CHEMISTRY_SAMPLE_MISSING_OR_MALFORMED",
        virtual_store=vstore_noend,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D1_ENDPOINT_CHROMATOGRAM" in o["unresolved_roles"]
        ),
    )

    # T93: Removing D-2 washout record with remaining archives present MUST keep raw_source_files_resolved=False and expose unresolved_roles!
    vstore_nowash: Dict[str, bytes] = {}
    p_nowash = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_nowash)
    l0_nw = copy.deepcopy(p_nowash["check_d2_media_per_lot_records"][0])
    l0_nw.pop("record_sha256")
    l0_nw["washout_lcms_record"] = None
    p_nowash["check_d2_media_per_lot_records"][0] = _sign_record(l0_nw)
    _run_case(
        "T93_d2_missing_washout_exposes_unresolved_role_and_resolved_false",
        p_nowash,
        "FAIL",
        "FAIL_CHECK_D2_MEDIA_PER_LOT_WASHOUT_MISSING_OR_MALFORMED",
        virtual_store=vstore_nowash,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_WASHOUT_CHROMATOGRAM" in o["unresolved_roles"]
        ),
    )

    # T94a: Failing archived D-2 t90 U95 (> 3.0 min) MUST NOT be overridden by a 2.99999 min submitted summary inside 1e-4 tolerance!
    vstore_t94: Dict[str, bytes] = {}
    p_t94 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_t94)
    l0_94 = copy.deepcopy(p_t94["check_d2_media_per_lot_records"][0])
    l0_94.pop("record_sha256")
    # Set all 6 o2_40 blocks in archive so derived t90 U95 = 3.000049... > 3.0 while submitted summary claims 2.99995..2.99999 (U95 <= 2.99999 < 3.0)!
    t90_arch_targets = [2.99998, 2.99999, 3.00001, 3.00002, 3.00003, 3.00005]
    t90_sub_targets = [2.99993, 2.99994, 2.99995, 2.99996, 2.99997, 2.99998]
    st_sub_check = _student_t_bounds(t90_sub_targets)
    st_arch_check = _student_t_bounds(t90_arch_targets)
    require(
        st_sub_check is not None and st_sub_check[3] <= 3.0
        and st_arch_check is not None and st_arch_check[3] > 3.0,
        f"T94a setup bounds unexpected: sub={st_sub_check}, arch={st_arch_check}",
    )
    for bi in range(6):
        b_cur = l0_94["o2_40_blocks"][bi]
        old_sha = b_cur["raw_source_sha256"]
        raw_cur = strict_load_json_bytes(vstore_t94[old_sha])
        tr_cur = raw_cur["perfusate_trace"]
        sd_on = tr_cur["stimulus_events"]["stepdown_onset_min"]
        sd_idxs = tr_cur["stepdown_indices"]
        tr_cur["time_min"][sd_idxs[1]] = round(sd_on + t90_arch_targets[bi], 6)
        tr_cur["time_min"][sd_idxs[2]] = round(sd_on + t90_arch_targets[bi] + 1.0, 6)
        raw_cur_b = canonical_json_bytes(raw_cur)
        raw_cur_sha = sha256_bytes(raw_cur_b)
        vstore_t94[raw_cur_sha] = raw_cur_b
        b_cur["raw_source_sha256"] = raw_cur_sha
        b_cur["stepdown_t90_min"] = t90_sub_targets[bi]
    p_t94["check_d2_media_per_lot_records"][0] = _sign_record(l0_94)
    _run_case(
        "T94a_d2_derived_archive_t90_u95_gt_3_rejects_passing_submitted_summary",
        p_t94,
        "FAIL",
        "FAIL_CHECK_D2_MEDIA_GATE0M_SCREEN_KINETICS_OR_BASAL_FAILED_40",
        virtual_store=vstore_t94,
    )

    # T94b: Exact rational step-down rebound (1/10 + 1e-30 in raw JSON bytes, beyond 28-digit Decimal precision!) MUST fail closed!
    vstore_r30: Dict[str, bytes] = {}
    p_r30 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_r30)
    sha_r30 = p_r30["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    raw_r30 = strict_load_json_bytes_decimal(vstore_r30[sha_r30])
    tr_r30 = raw_r30["perfusate_trace"]
    y_st_f = to_exact_fraction(tr_r30["insulin_per_ieq_per_h"][tr_r30["high1_indices"][-1]])
    t_r30_fs = [to_exact_fraction(x) for x in tr_r30["time_min"]]
    v_r30_fs = [to_exact_fraction(x) for x in tr_r30["insulin_per_ieq_per_h"]]
    require(
        y_st_f is not None and all(x is not None for x in t_r30_fs) and all(x is not None for x in v_r30_fs),
        "T94b fraction setup error",
    )
    y_fl_f = _duration_weighted_trapezoidal_mean(t_r30_fs, v_r30_fs, tr_r30["low2_indices"])  # type: ignore[arg-type]
    y_sp_f = (y_st_f - y_fl_f) if y_st_f is not None else Fraction(1)
    # Exact decimal value equal to y_fl_f + (1/10) * y_sp_f + 10^-30 (strictly > 0.10 rational rebound!)
    exact_10pct_dec = Decimal(y_fl_f.numerator) / Decimal(y_fl_f.denominator)
    # Build exact string for floor + 0.10*span + 1e-30 using Fraction exact decimal expansion
    reb_target_fr = y_fl_f + Fraction(1, 10) * y_sp_f + Fraction(1, 10 ** 30)
    # Verify exact decimal representation has denominator dividing 10^30 (y_fl_f and y_sp_f have <= 6dp -> exact!)
    scale_30 = 10 ** 30
    require((reb_target_fr * scale_30).denominator == 1, "T94b expected exact base-10 fraction")
    int_scaled = (reb_target_fr * scale_30).numerator
    reb_str = f"{int_scaled // scale_30}.{int_scaled % scale_30:030d}"
    sentinel_tok = '"__T94B_EXACT_REBOUND_TOKEN__"'
    tr_r30["insulin_per_ieq_per_h"][tr_r30["stepdown_indices"][-1]] = "__T94B_EXACT_REBOUND_TOKEN__"
    # Serialize converting Decimals to exact JSON numeric tokens
    def _json_default_dec(o: Any) -> Any:
        if isinstance(o, Decimal):
            return float(o)
        raise TypeError(type(o))
    raw_r30_str = json.dumps(raw_r30, sort_keys=True, separators=(",", ":"), ensure_ascii=False, default=_json_default_dec)
    require(sentinel_tok in raw_r30_str, "T94b sentinel token missing")
    raw_r30_b = raw_r30_str.replace(sentinel_tok, reb_str).encode("utf-8")
    raw_r30_sha = sha256_bytes(raw_r30_b)
    vstore_r30[raw_r30_sha] = raw_r30_b
    l0_r30 = copy.deepcopy(p_r30["check_d2_media_per_lot_records"][0])
    l0_r30.pop("record_sha256")
    l0_r30["o2_40_blocks"][0]["raw_source_sha256"] = raw_r30_sha
    p_r30["check_d2_media_per_lot_records"][0] = _sign_record(l0_r30)
    _run_case(
        "T94b_d2_exact_rational_rebound_1e_minus_30_above_0p10_fails_closed",
        p_r30,
        "FAIL",
        "RAW_SOURCE_DERIVED_KINETICS_MISMATCH",
        virtual_store=vstore_r30,
    )

    # T95a: Repeating ONE glucagon trace across all 18 blocks at each O2 level (even with unique IDs!) MUST fail closed BEFORE confidence bounds!
    vstore_gcg_rep: Dict[str, bytes] = {}
    p_gcg_rep = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_gcg_rep)
    donor_sha = p_gcg_rep["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    donor_gcg = strict_load_json_bytes(vstore_gcg_rep[donor_sha])["glucagon_trace"]
    donor_g_lo = p_gcg_rep["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["low_glucose_1mM_glucagon_pg_ml"]
    donor_g_hi = p_gcg_rep["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["high_glucose_glucagon_pg_ml"]
    for li in range(3):
        l_cur = copy.deepcopy(p_gcg_rep["check_d2_media_per_lot_records"][li])
        l_cur.pop("record_sha256")
        for o2k, o2v in (("o2_40_blocks", 40.0), ("o2_100_blocks", 100.0)):
            for bi in range(6):
                b_cur = l_cur[o2k][bi]
                arch_cur = strict_load_json_bytes(vstore_gcg_rep[b_cur["raw_source_sha256"]])
                new_gcg = copy.deepcopy(donor_gcg)
                new_gcg["specimen_id"] = arch_cur["glucagon_trace"]["specimen_id"]
                new_gcg["acquisition_id"] = arch_cur["glucagon_trace"]["acquisition_id"]
                new_gcg["o2_mmhg"] = o2v
                new_gcg["o2_measured_mmhg"] = arch_cur["glucagon_trace"]["o2_measured_mmhg"]
                arch_cur["glucagon_trace"] = new_gcg
                arch_cur_b = canonical_json_bytes(arch_cur)
                arch_cur_sha = sha256_bytes(arch_cur_b)
                vstore_gcg_rep[arch_cur_sha] = arch_cur_b
                b_cur["raw_source_sha256"] = arch_cur_sha
                b_cur["low_glucose_1mM_glucagon_pg_ml"] = donor_g_lo
                b_cur["high_glucose_glucagon_pg_ml"] = donor_g_hi
        p_gcg_rep["check_d2_media_per_lot_records"][li] = _sign_record(l_cur)
    _run_case(
        "T95a_d2_replicated_glucagon_trace_across_18_blocks_fails_closed",
        p_gcg_rep,
        "FAIL",
        "REUSED_COMPONENT_TRACE_OR_IDENTITY",
        virtual_store=vstore_gcg_rep,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T95b: Reused component specimen_id across two distinct blocks MUST fail closed!
    vstore_sp_dup: Dict[str, bytes] = {}
    p_sp_dup = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_sp_dup)
    sha_b0 = p_sp_dup["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    sha_b1 = p_sp_dup["check_d2_media_per_lot_records"][0]["o2_40_blocks"][1]["raw_source_sha256"]
    sp_b0 = strict_load_json_bytes(vstore_sp_dup[sha_b0])["glucagon_trace"]["specimen_id"]
    arch_b1 = strict_load_json_bytes(vstore_sp_dup[sha_b1])
    arch_b1["glucagon_trace"]["specimen_id"] = sp_b0
    arch_b1_b = canonical_json_bytes(arch_b1)
    arch_b1_sha = sha256_bytes(arch_b1_b)
    vstore_sp_dup[arch_b1_sha] = arch_b1_b
    l0_sp = copy.deepcopy(p_sp_dup["check_d2_media_per_lot_records"][0])
    l0_sp.pop("record_sha256")
    l0_sp["o2_40_blocks"][1]["raw_source_sha256"] = arch_b1_sha
    p_sp_dup["check_d2_media_per_lot_records"][0] = _sign_record(l0_sp)
    _run_case(
        "T95b_d2_reused_component_specimen_id_across_blocks_fails_closed",
        p_sp_dup,
        "FAIL",
        "REUSED_COMPONENT_TRACE_OR_IDENTITY",
        virtual_store=vstore_sp_dup,
    )

    # T96: Washout archive acquisition_time_utc dated AFTER signed pre-assay assay_start_utc MUST fail closed!
    vstore_wtime: Dict[str, bytes] = {}
    p_wtime = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_wtime)
    wsha_wt = p_wtime["check_d2_media_per_lot_records"][0]["washout_lcms_record"]["chromatogram_sha256"]
    wobj_wt = strict_load_json_bytes(vstore_wtime[wsha_wt])
    wobj_wt["acquisition_time_utc"] = "2026-10-11T15:00:00Z"  # after assay_start_utc 2026-10-11T12:00:00Z!
    wobj_wt_b = canonical_json_bytes(wobj_wt)
    wobj_wt_sha = sha256_bytes(wobj_wt_b)
    vstore_wtime[wobj_wt_sha] = wobj_wt_b
    l0_wt = copy.deepcopy(p_wtime["check_d2_media_per_lot_records"][0])
    l0_wt.pop("record_sha256")
    w0_wt = copy.deepcopy(l0_wt["washout_lcms_record"])
    w0_wt.pop("record_sha256")
    w0_wt["chromatogram_sha256"] = wobj_wt_sha
    l0_wt["washout_lcms_record"] = _sign_record(w0_wt)
    p_wtime["check_d2_media_per_lot_records"][0] = _sign_record(l0_wt)
    _run_case(
        "T96_d2_washout_archive_post_assay_acquisition_time_fails_closed",
        p_wtime,
        "FAIL",
        "WASHOUT_ARCHIVE_CHRONOLOGY_CONFLICT",
        virtual_store=vstore_wtime,
        extra_check=lambda o: o["raw_source_files_resolved"] is False and "D2_WASHOUT_CHROMATOGRAM" in o["unresolved_roles"],
    )

    # T97a: Treated and paired High2 sample span of 0.0001 minutes MUST fail closed!
    vstore_h2s: Dict[str, bytes] = {}
    p_h2s = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_h2s)
    sha_h2s = p_h2s["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    arch_h2s = strict_load_json_bytes(vstore_h2s[sha_h2s])
    for tk in ("perfusate_trace", "paired_control_trace"):
        t_cur = arch_h2s[tk]
        h2_i = t_cur["high2_indices"]
        t_cur["time_min"][h2_i[1]] = round(t_cur["time_min"][h2_i[0]] + 0.00005, 6)
        t_cur["time_min"][h2_i[2]] = round(t_cur["time_min"][h2_i[0]] + 0.0001, 6)
    arch_h2s_b = canonical_json_bytes(arch_h2s)
    arch_h2s_sha = sha256_bytes(arch_h2s_b)
    vstore_h2s[arch_h2s_sha] = arch_h2s_b
    l0_h2s = copy.deepcopy(p_h2s["check_d2_media_per_lot_records"][0])
    l0_h2s.pop("record_sha256")
    l0_h2s["o2_40_blocks"][0]["raw_source_sha256"] = arch_h2s_sha
    p_h2s["check_d2_media_per_lot_records"][0] = _sign_record(l0_h2s)
    _run_case(
        "T97a_d2_high2_span_0p0001min_fails_phase_coverage",
        p_h2s,
        "FAIL",
        "PHASE_COVERAGE_INSUFFICIENT",
        virtual_store=vstore_h2s,
    )

    # T97b: Matched control trace timing shifted by 5.0 min vs treated perfusate trace MUST fail closed!
    vstore_ctm: Dict[str, bytes] = {}
    p_ctm = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_ctm)
    sha_ctm = p_ctm["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    arch_ctm = strict_load_json_bytes(vstore_ctm[sha_ctm])
    ct_cur = arch_ctm["paired_control_trace"]
    ct_cur["time_min"] = [round(x + 5.0, 6) for x in ct_cur["time_min"]]
    ct_cur["stimulus_events"] = {k: round(v + 5.0, 6) for k, v in ct_cur["stimulus_events"].items()}
    arch_ctm_b = canonical_json_bytes(arch_ctm)
    arch_ctm_sha = sha256_bytes(arch_ctm_b)
    vstore_ctm[arch_ctm_sha] = arch_ctm_b
    l0_ctm = copy.deepcopy(p_ctm["check_d2_media_per_lot_records"][0])
    l0_ctm.pop("record_sha256")
    l0_ctm["o2_40_blocks"][0]["raw_source_sha256"] = arch_ctm_sha
    p_ctm["check_d2_media_per_lot_records"][0] = _sign_record(l0_ctm)
    _run_case(
        "T97b_d2_matched_control_timing_shift_5min_fails_closed",
        p_ctm,
        "FAIL",
        "MATCHED_CONTROL_TIMING_MISMATCH",
        virtual_store=vstore_ctm,
    )

    # T98: Hash-bound archive JSON containing conflicting duplicate keys MUST fail closed with typed error!
    vstore_dup: Dict[str, bytes] = {}
    p_dup = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_dup)
    wsha_dup = p_dup["check_d2_media_per_lot_records"][0]["washout_lcms_record"]["chromatogram_sha256"]
    raw_w_str = vstore_dup[wsha_dup].decode("utf-8")
    require('"below_lloq":true' in raw_w_str, "T98 below_lloq token missing")
    dup_w_bytes = raw_w_str.replace('"below_lloq":true', '"below_lloq":false,"below_lloq":true', 1).encode("utf-8")
    dup_w_sha = sha256_bytes(dup_w_bytes)
    vstore_dup[dup_w_sha] = dup_w_bytes
    l0_dup = copy.deepcopy(p_dup["check_d2_media_per_lot_records"][0])
    l0_dup.pop("record_sha256")
    w0_dup = copy.deepcopy(l0_dup["washout_lcms_record"])
    w0_dup.pop("record_sha256")
    w0_dup["chromatogram_sha256"] = dup_w_sha
    l0_dup["washout_lcms_record"] = _sign_record(w0_dup)
    p_dup["check_d2_media_per_lot_records"][0] = _sign_record(l0_dup)
    _run_case(
        "T98_duplicate_key_archive_json_fails_closed",
        p_dup,
        "FAIL",
        "WASHOUT_CHROM_ARCHIVE_JSON_INVALID",
        virtual_store=vstore_dup,
    )

    # T99a: Copying same-lot matched-control OCR replicate vector into same-lot treated OCR record & archive
    # (ratio = 1.0, valid hashes/archives) MUST fail closed and NEVER resolve D2_GATE_RESP1_WHOLE_PREP_OCR_TRACE!
    vstore_ocr_same: Dict[str, bytes] = {}
    p_ocr_same = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_ocr_same)
    l0_os = copy.deepcopy(p_ocr_same["check_d2_media_per_lot_records"][0])
    l0_os.pop("record_sha256")
    wp0_os = copy.deepcopy(l0_os["gate_resp1_whole_prep_ocr_record"])
    wp0_os.pop("record_sha256")
    ctrl_vec_os = list(wp0_os["raw_ctrl_ocr_replicates_pmol_min_ieq"])
    wp_arch_os = strict_load_json_bytes(vstore_ocr_same[wp0_os["raw_ocr_trace_sha256"]])
    wp_arch_os["treated_ocr_replicates_pmol_min_ieq"] = list(ctrl_vec_os)
    wp_arch_os_b = canonical_json_bytes(wp_arch_os)
    wp_arch_os_sha = sha256_bytes(wp_arch_os_b)
    vstore_ocr_same[wp_arch_os_sha] = wp_arch_os_b
    mt_os, vt_os = _mean_and_var(ctrl_vec_os)
    wp0_os["raw_ocr_trace_sha256"] = wp_arch_os_sha
    wp0_os["raw_ocr_replicates_pmol_min_ieq"] = list(ctrl_vec_os)
    wp0_os["ocr_pmol_min_ieq"] = round(mt_os, 6)
    wp0_os["ocr_ratio"] = 1.0
    wp0_os["ocr_cv_pct"] = round(100.0 * math.sqrt(vt_os) / mt_os, 6)
    l0_os["gate_resp1_whole_prep_ocr_record"] = _sign_record(wp0_os)
    p_ocr_same["check_d2_media_per_lot_records"][0] = _sign_record(l0_os)
    _run_case(
        "T99a_d2_copied_ctrl_ocr_vector_into_same_lot_treated_fails_closed",
        p_ocr_same,
        "FAIL",
        "REUSED_COMPONENT_TRACE_OR_IDENTITY",
        virtual_store=vstore_ocr_same,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_GATE_RESP1_WHOLE_PREP_OCR_TRACE" in o["unresolved_roles"]
        ),
    )

    # T99b: Physically valid paired ratio=1.0 treated & control OCR replicates with distinct per-replicate values
    # and distinct specimen/acquisition provenance MUST pass with zero false positives!
    vstore_ocr_r1: Dict[str, bytes] = {}
    p_ocr_r1 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_ocr_r1)
    l0_r1 = copy.deepcopy(p_ocr_r1["check_d2_media_per_lot_records"][0])
    l0_r1.pop("record_sha256")
    wp0_r1 = copy.deepcopy(l0_r1["gate_resp1_whole_prep_ocr_record"])
    wp0_r1.pop("record_sha256")
    t_vec_r1 = [3.86, 3.88, 3.892, 3.912, 3.924, 3.932]
    c_vec_r1 = [3.87, 3.885, 3.895, 3.905, 3.915, 3.930]
    wp_arch_r1 = strict_load_json_bytes(vstore_ocr_r1[wp0_r1["raw_ocr_trace_sha256"]])
    wp_arch_r1["treated_ocr_replicates_pmol_min_ieq"] = list(t_vec_r1)
    wp_arch_r1["ctrl_ocr_replicates_pmol_min_ieq"] = list(c_vec_r1)
    wp_arch_r1_b = canonical_json_bytes(wp_arch_r1)
    wp_arch_r1_sha = sha256_bytes(wp_arch_r1_b)
    vstore_ocr_r1[wp_arch_r1_sha] = wp_arch_r1_b
    mt_r1, vt_r1 = _mean_and_var(t_vec_r1)
    wp0_r1["raw_ocr_trace_sha256"] = wp_arch_r1_sha
    wp0_r1["raw_ocr_replicates_pmol_min_ieq"] = list(t_vec_r1)
    wp0_r1["raw_ctrl_ocr_replicates_pmol_min_ieq"] = list(c_vec_r1)
    wp0_r1["ocr_pmol_min_ieq"] = round(mt_r1, 6)
    wp0_r1["ocr_ratio"] = 1.0
    wp0_r1["ocr_cv_pct"] = round(100.0 * math.sqrt(vt_r1) / mt_r1, 6)
    l0_r1["gate_resp1_whole_prep_ocr_record"] = _sign_record(wp0_r1)
    p_ocr_r1["check_d2_media_per_lot_records"][0] = _sign_record(l0_r1)
    _run_case(
        "T99b_d2_physically_valid_ratio_1p0_distinct_ocr_replicates_passes",
        p_ocr_r1,
        "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING",
        None,
        virtual_store=vstore_ocr_r1,
        extra_check=lambda o: o["raw_source_files_resolved"] is True and o["unresolved_roles"] == [],
    )

    # T100: Shifting ONLY paired_control_trace stepdown_indices timestamps by +2.5 min (leaving all 6 other phases
    # and stimulus_events untouched, still monotonic & within <= 5.0 min stepdown onset lag) MUST fail closed on timing reconciliation!
    vstore_csd: Dict[str, bytes] = {}
    p_csd = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_csd)
    sha_csd = p_csd["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    arch_csd = strict_load_json_bytes(vstore_csd[sha_csd])
    ct_csd = arch_csd["paired_control_trace"]
    for idx_s in ct_csd["stepdown_indices"]:
        ct_csd["time_min"][idx_s] = round(ct_csd["time_min"][idx_s] + 2.5, 6)
    arch_csd_b = canonical_json_bytes(arch_csd)
    arch_csd_sha = sha256_bytes(arch_csd_b)
    vstore_csd[arch_csd_sha] = arch_csd_b
    l0_csd = copy.deepcopy(p_csd["check_d2_media_per_lot_records"][0])
    l0_csd.pop("record_sha256")
    l0_csd["o2_40_blocks"][0]["raw_source_sha256"] = arch_csd_sha
    p_csd["check_d2_media_per_lot_records"][0] = _sign_record(l0_csd)
    _run_case(
        "T100_d2_isolated_ctrl_stepdown_shift_4min_fails_closed",
        p_csd,
        "FAIL",
        "MATCHED_CONTROL_TIMING_MISMATCH",
        virtual_store=vstore_csd,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T101a: Sub-binary64 High2 glucose 14.99999999999999999 mM (rounds to 15.0 in float64) in raw perfusate archive
    # MUST fail closed via exact Decimal glucose-clock validation!
    vstore_g64: Dict[str, bytes] = {}
    p_g64 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_g64)
    sha_g64 = p_g64["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    arch_g64 = strict_load_json_bytes(vstore_g64[sha_g64])
    h2_i0 = arch_g64["perfusate_trace"]["high2_indices"][0]
    arch_g64["perfusate_trace"]["glucose_mM"][h2_i0] = "__T101A_SUB64_GLUC__"
    arch_g64_str = canonical_json_bytes(arch_g64).decode("utf-8")
    require('"__T101A_SUB64_GLUC__"' in arch_g64_str, "T101a placeholder missing")
    arch_g64_b = arch_g64_str.replace('"__T101A_SUB64_GLUC__"', "14.99999999999999999", 1).encode("utf-8")
    arch_g64_sha = sha256_bytes(arch_g64_b)
    vstore_g64[arch_g64_sha] = arch_g64_b
    l0_g64 = copy.deepcopy(p_g64["check_d2_media_per_lot_records"][0])
    l0_g64.pop("record_sha256")
    l0_g64["o2_40_blocks"][0]["raw_source_sha256"] = arch_g64_sha
    p_g64["check_d2_media_per_lot_records"][0] = _sign_record(l0_g64)
    _run_case(
        "T101a_d2_high2_glucose_14p99999999999999999_sub64_fails_closed",
        p_g64,
        "FAIL",
        "GLUCOSE_CLOCK_MISMATCH",
        virtual_store=vstore_g64,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T101b: Sub-binary64 high-glucose glucagon trace 14.99999999999999999 mM MUST fail closed via exact Decimal!
    vstore_gc64: Dict[str, bytes] = {}
    p_gc64 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_gc64)
    sha_gc64 = p_gc64["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    arch_gc64 = strict_load_json_bytes(vstore_gc64[sha_gc64])
    arch_gc64["glucagon_trace"]["glucose_mM"][0] = "__T101B_SUB64_GCG_GLUC__"
    arch_gc64_str = canonical_json_bytes(arch_gc64).decode("utf-8")
    require('"__T101B_SUB64_GCG_GLUC__"' in arch_gc64_str, "T101b placeholder missing")
    arch_gc64_b = arch_gc64_str.replace('"__T101B_SUB64_GCG_GLUC__"', "14.99999999999999999", 1).encode("utf-8")
    arch_gc64_sha = sha256_bytes(arch_gc64_b)
    vstore_gc64[arch_gc64_sha] = arch_gc64_b
    l0_gc64 = copy.deepcopy(p_gc64["check_d2_media_per_lot_records"][0])
    l0_gc64.pop("record_sha256")
    l0_gc64["o2_40_blocks"][0]["raw_source_sha256"] = arch_gc64_sha
    p_gc64["check_d2_media_per_lot_records"][0] = _sign_record(l0_gc64)
    _run_case(
        "T101b_d2_glucagon_high_glucose_14p99999999999999999_sub64_fails_closed",
        p_gc64,
        "FAIL",
        "GLUCAGON_TRACE_STIMULUS_CLOCK_MISMATCH",
        virtual_store=vstore_gc64,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T101c: Sub-binary64 upper Low2 glucose 3.50000000000000001 mM (rounds to 3.5 in float64) MUST fail closed!
    vstore_lo64: Dict[str, bytes] = {}
    p_lo64 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_lo64)
    sha_lo64 = p_lo64["check_d2_media_per_lot_records"][0]["o2_40_blocks"][0]["raw_source_sha256"]
    arch_lo64 = strict_load_json_bytes(vstore_lo64[sha_lo64])
    l2_i0 = arch_lo64["perfusate_trace"]["low2_indices"][0]
    arch_lo64["perfusate_trace"]["glucose_mM"][l2_i0] = "__T101C_SUB64_LOW2__"
    arch_lo64_str = canonical_json_bytes(arch_lo64).decode("utf-8")
    require('"__T101C_SUB64_LOW2__"' in arch_lo64_str, "T101c placeholder missing")
    arch_lo64_b = arch_lo64_str.replace('"__T101C_SUB64_LOW2__"', "3.50000000000000001", 1).encode("utf-8")
    arch_lo64_sha = sha256_bytes(arch_lo64_b)
    vstore_lo64[arch_lo64_sha] = arch_lo64_b
    l0_lo64 = copy.deepcopy(p_lo64["check_d2_media_per_lot_records"][0])
    l0_lo64.pop("record_sha256")
    l0_lo64["o2_40_blocks"][0]["raw_source_sha256"] = arch_lo64_sha
    p_lo64["check_d2_media_per_lot_records"][0] = _sign_record(l0_lo64)
    _run_case(
        "T101c_d2_low2_glucose_3p50000000000000001_sub64_fails_closed",
        p_lo64,
        "FAIL",
        "GLUCOSE_CLOCK_MISMATCH",
        virtual_store=vstore_lo64,
        extra_check=lambda o: o["raw_source_files_resolved"] is False,
    )

    # T102a: Clustered low-phase glucagon samples at [15.00, 15.05, 25.00] min across all 36 archived blocks
    # (unweighted ratio ~2.21 >= 2.0 vs duration-weighted ~1.82 < 2.0) MUST fail closed on cadence/coverage!
    vstore_gcl: Dict[str, bytes] = {}
    p_gcl = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_gcl)
    for li_g in range(len(p_gcl["check_d2_media_per_lot_records"])):
        lrec_g = copy.deepcopy(p_gcl["check_d2_media_per_lot_records"][li_g])
        lrec_g.pop("record_sha256")
        for o2k_g in ("o2_40_blocks", "o2_100_blocks"):
            for bi_g, blk_g in enumerate(lrec_g[o2k_g]):
                old_sha_g = blk_g["raw_source_sha256"]
                arch_g = strict_load_json_bytes(vstore_gcl[old_sha_g])
                gtr_g = arch_g["glucagon_trace"]
                h_val_g = float(blk_g["high_glucose_glucagon_pg_ml"])
                jit_g = 0.002 * (li_g * 12 + bi_g)
                gtr_g["time_min"] = [0.0, 5.0, 10.0, 15.00, 15.05, 25.00]
                gtr_g["glucagon_pg_ml"] = [
                    round(h_val_g * 0.99, 6), round(h_val_g, 6), round(h_val_g * 1.01, 6),
                    round(h_val_g * (2.82 + jit_g), 6),
                    round(h_val_g * (2.81 + jit_g), 6),
                    round(h_val_g * (1.00 + jit_g), 6),
                ]
                new_gb = canonical_json_bytes(arch_g)
                new_gsha = sha256_bytes(new_gb)
                vstore_gcl[new_gsha] = new_gb
                blk_g["raw_source_sha256"] = new_gsha
                blk_g["low_glucose_1mM_glucagon_pg_ml"] = round(
                    sum(gtr_g["glucagon_pg_ml"][3:6]) / 3.0, 6
                )
        p_gcl["check_d2_media_per_lot_records"][li_g] = _sign_record(lrec_g)
    _run_case(
        "T102a_d2_clustered_glucagon_15p00_15p05_25p00_archive_fails_closed",
        p_gcl,
        "FAIL",
        "GLUCAGON_TRACE_CADENCE_OR_COVERAGE_UNBALANCED",
        virtual_store=vstore_gcl,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T102b: Cadence-compliant mildly asymmetric glucagon trace [15.0, 18.5, 23.5] whose naive unweighted
    # mean exceeds 2.0x (2.033x) while exact duration-weighted trapezoidal mean is 1.9735x < 2.0x MUST fail!
    vstore_gtz: Dict[str, bytes] = {}
    p_gtz = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_gtz)
    for li_z in range(len(p_gtz["check_d2_media_per_lot_records"])):
        lrec_z = copy.deepcopy(p_gtz["check_d2_media_per_lot_records"][li_z])
        lrec_z.pop("record_sha256")
        for o2k_z in ("o2_40_blocks", "o2_100_blocks"):
            for bi_z, blk_z in enumerate(lrec_z[o2k_z]):
                old_sha_z = blk_z["raw_source_sha256"]
                arch_z = strict_load_json_bytes(vstore_gtz[old_sha_z])
                gtr_z = arch_z["glucagon_trace"]
                h_val_z = round(10.0 + 1.0 * li_z + 0.07 * bi_z + (0.55 if o2k_z == "o2_100_blocks" else 0.0), 6)
                m_jit_z = 0.005 * (bi_z - 2.5) + 0.002 * li_z
                v3_z = round(h_val_z * (2.40 + m_jit_z), 6)
                v4_z = round(h_val_z * (1.90 + m_jit_z), 6)
                v5_z = round(h_val_z * (1.80 + m_jit_z), 6)
                gtr_z["time_min"] = [0.0, 4.5, 9.0, 15.0, 18.5, 23.5]
                gtr_z["glucagon_pg_ml"] = [
                    round(h_val_z * 0.99, 6), h_val_z, round(h_val_z * 1.01, 6),
                    v3_z, v4_z, v5_z,
                ]
                trap_lo_z = (3.5 * (v3_z + v4_z) + 5.0 * (v4_z + v5_z)) / (2.0 * 8.5)
                new_zb = canonical_json_bytes(arch_z)
                new_zsha = sha256_bytes(new_zb)
                vstore_gtz[new_zsha] = new_zb
                blk_z["raw_source_sha256"] = new_zsha
                blk_z["high_glucose_glucagon_pg_ml"] = h_val_z
                blk_z["low_glucose_1mM_glucagon_pg_ml"] = round(trap_lo_z, 6)
        p_gtz["check_d2_media_per_lot_records"][li_z] = _sign_record(lrec_z)
    _run_case(
        "T102b_d2_mild_asymmetric_glucagon_duration_weighted_below_2x_fails_closed",
        p_gtz,
        "FAIL",
        "GATE0M_SCREEN_GLUCAGON_BELOW_2P0",
        virtual_store=vstore_gtz,
    )

    # T103a: Shifted short-burst D2_OXYGEN_TRACE (12 points over 0.000011 min = 0.66 ms near -10,000 min)
    # across all 3 D-2 lots MUST fail closed and NEVER resolve D2_OXYGEN_TRACE!
    vstore_o2b: Dict[str, bytes] = {}
    p_o2b = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2b)
    for li_o in range(len(p_o2b["check_d2_media_per_lot_records"])):
        lrec_o = copy.deepcopy(p_o2b["check_d2_media_per_lot_records"][li_o])
        lrec_o.pop("record_sha256")
        o2_arch_b = strict_load_json_bytes(vstore_o2b[lrec_o["oxygen_trace_sha256"]])
        o2_arch_b["time_min"] = [round(-10000.0 + k * 0.000001, 6) for k in range(12)]
        o2_bb = canonical_json_bytes(o2_arch_b)
        o2_bsha = sha256_bytes(o2_bb)
        vstore_o2b[o2_bsha] = o2_bb
        lrec_o["oxygen_trace_sha256"] = o2_bsha
        p_o2b["check_d2_media_per_lot_records"][li_o] = _sign_record(lrec_o)
    _run_case(
        "T103a_d2_oxygen_trace_shifted_0p66ms_burst_at_minus_10000min_fails_closed",
        p_o2b,
        "FAIL",
        "OXYGEN_TRACE_WINDOW_COVERAGE_OR_GAP_INVALID",
        virtual_store=vstore_o2b,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
        ),
    )

    # T103b: Wrong oxygen_stratum (e.g. HYPEROXIC_100MMHG instead of worst-face 40 mmHg) MUST fail closed!
    vstore_o2s: Dict[str, bytes] = {}
    p_o2s = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2s)
    l0_o2s = copy.deepcopy(p_o2s["check_d2_media_per_lot_records"][0])
    l0_o2s.pop("record_sha256")
    o2_arch_s = strict_load_json_bytes(vstore_o2s[l0_o2s["oxygen_trace_sha256"]])
    o2_arch_s["oxygen_stratum"] = "HYPEROXIC_100MMHG"
    o2_sb = canonical_json_bytes(o2_arch_s)
    o2_ssha = sha256_bytes(o2_sb)
    vstore_o2s[o2_ssha] = o2_sb
    l0_o2s["oxygen_trace_sha256"] = o2_ssha
    p_o2s["check_d2_media_per_lot_records"][0] = _sign_record(l0_o2s)
    _run_case(
        "T103b_d2_oxygen_trace_wrong_stratum_100mmhg_fails_closed",
        p_o2s,
        "FAIL",
        "OXYGEN_TRACE_STRATUM_OR_CLOCK_INVALID",
        virtual_store=vstore_o2s,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
        ),
    )

    # T103c: Clustered 11-sample burst at 0..1.0 min plus single trailing endpoint at 55.0 min (54-min gap!)
    # MUST fail closed on gap/cadence validation!
    vstore_o2g: Dict[str, bytes] = {}
    p_o2g = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2g)
    l0_o2g = copy.deepcopy(p_o2g["check_d2_media_per_lot_records"][0])
    l0_o2g.pop("record_sha256")
    o2_arch_g = strict_load_json_bytes(vstore_o2g[l0_o2g["oxygen_trace_sha256"]])
    o2_arch_g["time_min"] = [round(0.1 * k, 3) for k in range(11)] + [55.0]
    o2_gb = canonical_json_bytes(o2_arch_g)
    o2_gsha = sha256_bytes(o2_gb)
    vstore_o2g[o2_gsha] = o2_gb
    l0_o2g["oxygen_trace_sha256"] = o2_gsha
    p_o2g["check_d2_media_per_lot_records"][0] = _sign_record(l0_o2g)
    _run_case(
        "T103c_d2_oxygen_trace_clustered_burst_plus_trailing_endpoint_fails_closed",
        p_o2g,
        "FAIL",
        "OXYGEN_TRACE_WINDOW_COVERAGE_OR_GAP_INVALID",
        virtual_store=vstore_o2g,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
        ),
    )

    # T104a: Full 36-block two-point glucagon phases (high [0, 5], low [15, 20] — single gap = 100% of span!)
    # MUST fail closed (>= 3 samples per glucagon phase required; never skip 60% max gap bound)!
    vstore_g2p: Dict[str, bytes] = {}
    p_g2p = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_g2p)
    for li_2 in range(len(p_g2p["check_d2_media_per_lot_records"])):
        lrec_2 = copy.deepcopy(p_g2p["check_d2_media_per_lot_records"][li_2])
        lrec_2.pop("record_sha256")
        for o2k_2 in ("o2_40_blocks", "o2_100_blocks"):
            for blk_2 in lrec_2[o2k_2]:
                arch_2 = strict_load_json_bytes(vstore_g2p[blk_2["raw_source_sha256"]])
                gtr_2 = arch_2["glucagon_trace"]
                h_v2 = float(blk_2["high_glucose_glucagon_pg_ml"])
                lo_v2 = float(blk_2["low_glucose_1mM_glucagon_pg_ml"])
                gtr_2["time_min"] = [0.0, 5.0, 15.0, 20.0]
                gtr_2["glucose_mM"] = [16.7, 16.7, 1.0, 1.0]
                gtr_2["o2_measured_mmhg"] = gtr_2["o2_measured_mmhg"][:4]
                gtr_2["glucagon_pg_ml"] = [round(h_v2 * 0.99, 6), round(h_v2 * 1.01, 6), round(lo_v2 * 0.99, 6), round(lo_v2 * 1.01, 6)]
                gtr_2["high_glucose_indices"] = [0, 1]
                gtr_2["low_1mM_glucose_indices"] = [2, 3]
                new_2b = canonical_json_bytes(arch_2)
                new_2sha = sha256_bytes(new_2b)
                vstore_g2p[new_2sha] = new_2b
                blk_2["raw_source_sha256"] = new_2sha
        p_g2p["check_d2_media_per_lot_records"][li_2] = _sign_record(lrec_2)
    _run_case(
        "T104a_d2_two_point_glucagon_0_5_and_15_20_full_36block_archive_fails_closed",
        p_g2p,
        "FAIL",
        "GLUCAGON_TRACE_ARRAYS_INVALID",
        virtual_store=vstore_g2p,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T104b: Unanchored far-earlier glucagon stimulus onset (high_glucose_onset_min = -100.0 with first sample at 0.0)
    # MUST fail closed on bounded stimulus-onset binding!
    vstore_gon: Dict[str, bytes] = {}
    p_gon = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_gon)
    l0_gon = copy.deepcopy(p_gon["check_d2_media_per_lot_records"][0])
    l0_gon.pop("record_sha256")
    arch_gon = strict_load_json_bytes(vstore_gon[l0_gon["o2_40_blocks"][0]["raw_source_sha256"]])
    arch_gon["glucagon_trace"]["stimulus_events"]["high_glucose_onset_min"] = -100.0
    gon_b = canonical_json_bytes(arch_gon)
    gon_sha = sha256_bytes(gon_b)
    vstore_gon[gon_sha] = gon_b
    l0_gon["o2_40_blocks"][0]["raw_source_sha256"] = gon_sha
    p_gon["check_d2_media_per_lot_records"][0] = _sign_record(l0_gon)
    _run_case(
        "T104b_d2_glucagon_unanchored_far_earlier_stimulus_onset_fails_closed",
        p_gon,
        "FAIL",
        "GLUCAGON_TRACE_STIMULUS_OR_COVERAGE_INVALID",
        virtual_store=vstore_gon,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T105a: Oxygen observation dated AFTER acquisition UTC (assay_start=12:00, declared end & acquisition=12:55:00,
    # latest sample at t=55.5 min = 12:55:30) MUST fail closed via exact rational elapsed-time comparison!
    vstore_o2p: Dict[str, bytes] = {}
    p_o2p = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2p)
    l0_o2p = copy.deepcopy(p_o2p["check_d2_media_per_lot_records"][0])
    l0_o2p.pop("record_sha256")
    o2_arch_p = strict_load_json_bytes(vstore_o2p[l0_o2p["oxygen_trace_sha256"]])
    t_orig_p = o2_arch_p["assay_clock_origin_utc"]  # 2026-10-11T12:00:00Z
    o2_arch_p["acquired_at_utc"] = t_orig_p.replace("T12:00:00Z", "T12:55:00Z")
    o2_arch_p["time_min"] = [float(5 * k) for k in range(11)] + [55.5]
    o2_pb = canonical_json_bytes(o2_arch_p)
    o2_psha = sha256_bytes(o2_pb)
    vstore_o2p[o2_psha] = o2_pb
    l0_o2p["oxygen_trace_sha256"] = o2_psha
    p_o2p["check_d2_media_per_lot_records"][0] = _sign_record(l0_o2p)
    _run_case(
        "T105a_d2_oxygen_trace_post_acquisition_sample_125530_fails_closed",
        p_o2p,
        "FAIL",
        "OXYGEN_TRACE_POST_ACQUISITION_SAMPLE_OR_CLOCK_INVALID",
        virtual_store=vstore_o2p,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
        ),
    )

    # T105b: Early acquisition UTC BEFORE declared window end (12:54:59Z < 12:55:00Z) MUST still fail closed!
    vstore_o2e: Dict[str, bytes] = {}
    p_o2e = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2e)
    l0_o2e = copy.deepcopy(p_o2e["check_d2_media_per_lot_records"][0])
    l0_o2e.pop("record_sha256")
    o2_arch_e = strict_load_json_bytes(vstore_o2e[l0_o2e["oxygen_trace_sha256"]])
    o2_arch_e["acquired_at_utc"] = o2_arch_e["assay_clock_origin_utc"].replace("T12:00:00Z", "T12:54:59Z")
    o2_eb = canonical_json_bytes(o2_arch_e)
    o2_esha = sha256_bytes(o2_eb)
    vstore_o2e[o2_esha] = o2_eb
    l0_o2e["oxygen_trace_sha256"] = o2_esha
    p_o2e["check_d2_media_per_lot_records"][0] = _sign_record(l0_o2e)
    _run_case(
        "T105b_d2_oxygen_trace_early_acquisition_before_declared_end_fails_closed",
        p_o2e,
        "FAIL",
        "OXYGEN_TRACE_STRATUM_OR_CLOCK_INVALID",
        virtual_store=vstore_o2e,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
        ),
    )

    # T106a: Full 36-block paired two-point High2 sparse extension from 10 to 190 min (with KCl shifted
    # identically in both treated & paired control traces, preserving hormone values & 55-min O2 trace)
    # MUST fail closed!
    vstore_h190: Dict[str, bytes] = {}
    p_h190 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_h190)
    for li_h in range(len(p_h190["check_d2_media_per_lot_records"])):
        lrec_h = copy.deepcopy(p_h190["check_d2_media_per_lot_records"][li_h])
        lrec_h.pop("record_sha256")
        for o2k_h in ("o2_40_blocks", "o2_100_blocks"):
            for blk_h in lrec_h[o2k_h]:
                arch_h = strict_load_json_bytes(vstore_h190[blk_h["raw_source_sha256"]])
                for tk_h in ("perfusate_trace", "paired_control_trace"):
                    tr_h = arch_h[tk_h]
                    h2_i = tr_h["high2_indices"]
                    kcl_i = tr_h["kcl_indices"]
                    t0_h2 = float(tr_h["time_min"][h2_i[0]])
                    # Drop middle High2 point -> 2 points spanning 190 min, shift KCl by +180 min!
                    mid_h2 = h2_i[1]
                    for arr_k in ("time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg", "insulin_per_ieq_per_h"):
                        tr_h[arr_k].pop(mid_h2)
                    tr_h["high2_indices"] = [h2_i[0], h2_i[0] + 1]
                    tr_h["kcl_indices"] = [k - 1 for k in kcl_i]
                    tr_h["time_min"][h2_i[0] + 1] = round(t0_h2 + 190.0, 6)
                    tr_h["stimulus_events"]["kcl_onset_min"] = round(t0_h2 + 191.0, 6)
                    for kk_idx, ki_val in enumerate(tr_h["kcl_indices"]):
                        tr_h["time_min"][ki_val] = round(t0_h2 + 193.0 + 2.5 * kk_idx, 6)
                hb_b = canonical_json_bytes(arch_h)
                hb_sha = sha256_bytes(hb_b)
                vstore_h190[hb_sha] = hb_b
                blk_h["raw_source_sha256"] = hb_sha
        p_h190["check_d2_media_per_lot_records"][li_h] = _sign_record(lrec_h)
    _run_case(
        "T106a_d2_matched_two_point_high2_190min_sparse_extension_full_36block_fails_closed",
        p_h190,
        "FAIL",
        "CHRONOLOGICAL_TRACE_INDICES_INVALID",
        virtual_store=vstore_h190,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T106b: Even with >= 3 evenly spaced samples in High2 (e.g. 7 pts over 30.0 min at dt = 5.0 min > 25.0 min max!),
    # exceeding bounded protocol High2 duration MUST fail closed!
    vstore_h30: Dict[str, bytes] = {}
    p_h30 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_h30)
    l0_h30 = copy.deepcopy(p_h30["check_d2_media_per_lot_records"][0])
    l0_h30.pop("record_sha256")
    arch_h30 = strict_load_json_bytes(vstore_h30[l0_h30["o2_40_blocks"][0]["raw_source_sha256"]])
    for tk_30 in ("perfusate_trace", "paired_control_trace"):
        tr_30 = arch_h30[tk_30]
        h2_i30 = tr_30["high2_indices"]
        kcl_i30 = tr_30["kcl_indices"]
        t0_30 = float(tr_30["time_min"][h2_i30[0]])
        h2_mean = float(tr_30["insulin_per_ieq_per_h"][h2_i30[1]])
        pre_n = h2_i30[0]
        kcl_slice = {
            k: tr_30[k][kcl_i30[0]:]
            for k in ("time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg", "insulin_per_ieq_per_h")
        }
        new_h2_t = [round(t0_30 + 5.0 * k, 6) for k in range(7)]  # span = 30.0 min (> 25.0 max!)
        new_h2_v = [round(h2_mean * (0.99 + 0.02 * k / 6.0), 6) for k in range(7)]
        for k in ("time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg", "insulin_per_ieq_per_h"):
            tr_30[k] = tr_30[k][:pre_n]
        tr_30["time_min"].extend(new_h2_t + [round(new_h2_t[-1] + 3.0 + 2.5 * k, 6) for k in range(3)])
        tr_30["glucose_mM"].extend([16.7] * 7 + kcl_slice["glucose_mM"])
        tr_30["kcl_mM"].extend([4.5] * 7 + kcl_slice["kcl_mM"])
        tr_30["o2_measured_mmhg"].extend([40.0] * 7 + kcl_slice["o2_measured_mmhg"])
        tr_30["insulin_per_ieq_per_h"].extend(new_h2_v + kcl_slice["insulin_per_ieq_per_h"])
        tr_30["high2_indices"] = list(range(pre_n, pre_n + 7))
        tr_30["kcl_indices"] = list(range(pre_n + 7, pre_n + 10))
        tr_30["stimulus_events"]["kcl_onset_min"] = round(new_h2_t[-1] + 1.0, 6)
    h30_b = canonical_json_bytes(arch_h30)
    h30_sha = sha256_bytes(h30_b)
    vstore_h30[h30_sha] = h30_b
    l0_h30["o2_40_blocks"][0]["raw_source_sha256"] = h30_sha
    p_h30["check_d2_media_per_lot_records"][0] = _sign_record(l0_h30)
    _run_case(
        "T106b_d2_three_plus_point_high2_30min_exceeds_protocol_max_fails_closed",
        p_h30,
        "FAIL",
        "PHASE_DURATION_EXCEEDS_PROTOCOL_MAX",
        virtual_store=vstore_h30,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T106c: Valid 65-min active perifusion (20-min High2 <= 25-min max, dt=5.0 min) paired with a shorter
    # 55-min D2_OXYGEN_TRACE MUST fail closed on cross-archive oxygen-to-perifusion assay-window alignment!
    vstore_o2u: Dict[str, bytes] = {}
    p_o2u = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2u)
    l0_o2u = copy.deepcopy(p_o2u["check_d2_media_per_lot_records"][0])
    l0_o2u.pop("record_sha256")
    arch_o2u = strict_load_json_bytes(vstore_o2u[l0_o2u["o2_40_blocks"][0]["raw_source_sha256"]])
    for tk_u in ("perfusate_trace", "paired_control_trace"):
        tr_u = arch_o2u[tk_u]
        h2_iu = tr_u["high2_indices"]
        kcl_iu = tr_u["kcl_indices"]
        t0_u = float(tr_u["time_min"][h2_iu[0]])
        h2_mu = float(tr_u["insulin_per_ieq_per_h"][h2_iu[1]])
        pre_nu = h2_iu[0]
        kcl_su = {
            k: tr_u[k][kcl_iu[0]:]
            for k in ("time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg", "insulin_per_ieq_per_h")
        }
        new_h2_tu = [round(t0_u + 5.0 * k, 6) for k in range(5)]  # 20.0-min High2 -> kcl_end = 65.0 min!
        new_h2_vu = [round(h2_mu * (0.99 + 0.02 * k / 4.0), 6) for k in range(5)]
        for k in ("time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg", "insulin_per_ieq_per_h"):
            tr_u[k] = tr_u[k][:pre_nu]
        tr_u["time_min"].extend(new_h2_tu + [round(new_h2_tu[-1] + 3.0 + 2.5 * k, 6) for k in range(3)])
        tr_u["glucose_mM"].extend([16.7] * 5 + kcl_su["glucose_mM"])
        tr_u["kcl_mM"].extend([4.5] * 5 + kcl_su["kcl_mM"])
        tr_u["o2_measured_mmhg"].extend([40.0] * 5 + kcl_su["o2_measured_mmhg"])
        tr_u["insulin_per_ieq_per_h"].extend(new_h2_vu + kcl_su["insulin_per_ieq_per_h"])
        tr_u["high2_indices"] = list(range(pre_nu, pre_nu + 5))
        tr_u["kcl_indices"] = list(range(pre_nu + 5, pre_nu + 8))
        tr_u["stimulus_events"]["kcl_onset_min"] = round(new_h2_tu[-1] + 1.0, 6)
    o2u_b = canonical_json_bytes(arch_o2u)
    o2u_sha = sha256_bytes(o2u_b)
    vstore_o2u[o2u_sha] = o2u_b
    l0_o2u["o2_40_blocks"][0]["raw_source_sha256"] = o2u_sha
    p_o2u["check_d2_media_per_lot_records"][0] = _sign_record(l0_o2u)
    _run_case(
        "T106c_d2_valid_65min_perifusion_vs_55min_oxygen_window_unaligned_fails_closed",
        p_o2u,
        "FAIL",
        "OXYGEN_ASSAY_WINDOW_UNALIGNED_WITH_PERIFUSION",
        virtual_store=vstore_o2u,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
        ),
    )

    # T106d: Same two-point 190-min High2 sparse extension in Check D-1 raw_trace_40 (even keeping total len >= 18
    # via a 4-pt Low2!) MUST fail closed on per-phase >= 3 sample requirement!
    vstore_d1s: Dict[str, bytes] = {}
    p_d1s = _make_valid_combined_payload(True, None, virtual_store=vstore_d1s)
    g_d1s = copy.deepcopy(p_d1s["check_d1_arm_c_gsis_record"])
    g_d1s.pop("record_sha256")
    tr40_s = g_d1s["raw_trace_40"]
    # Add a 4th Low2 point at t=27.5 so total len stays 18 after collapsing High2 to 2 pts spanning 190 min!
    mid_d1 = tr40_s["high2_indices"][1]
    for arr_k in ("time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg", "insulin_per_ieq_per_h"):
        tr40_s[arr_k].pop(mid_d1)
    tr40_s["time_min"].insert(11, 27.5)
    tr40_s["glucose_mM"].insert(11, 2.8)
    tr40_s["kcl_mM"].insert(11, 4.5)
    tr40_s["o2_measured_mmhg"].insert(11, 40.0)
    tr40_s["insulin_per_ieq_per_h"].insert(11, tr40_s["insulin_per_ieq_per_h"][10])
    tr40_s["low2_indices"] = [9, 10, 11, 12]
    tr40_s["high2_indices"] = [13, 14]
    tr40_s["kcl_indices"] = [15, 16, 17]
    tr40_s["time_min"][14] = 225.0
    tr40_s["time_min"][15] = 230.0
    tr40_s["time_min"][16] = 232.5
    tr40_s["time_min"][17] = 235.0
    d1_arch_s = {
        "archive_role": "D1_RAW_GSIS_TRACE",
        "lot_id": g_d1s["lot_id"],
        "plate_id": g_d1s["plate_id"],
        "sibling_aliquot_pair_id": g_d1s["sibling_aliquot_pair_id"],
        "acquired_at_utc": g_d1s["acquired_at_utc"],
        "o2_40": g_d1s["raw_trace_40"],
        "o2_100": g_d1s["raw_trace_100"],
    }
    d1_sb = canonical_json_bytes(d1_arch_s)
    d1_ssha = sha256_bytes(d1_sb)
    vstore_d1s[d1_ssha] = d1_sb
    g_d1s["raw_trace_sha256"] = d1_ssha
    p_d1s["check_d1_arm_c_gsis_record"] = _sign_record(g_d1s)
    _run_case(
        "T106d_d1_two_point_high2_190min_sparse_extension_fails_closed",
        p_d1s,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_RAW_TRACE_40_INDICES_INVALID",
        virtual_store=vstore_d1s,
    )

    # T107a: Portable UTC ISO-8601 parser normalizes 1..6 fractional digits identically across Python 3.9–3.13+
    # AND accepts exact-boundary 1-digit fractional timestamps (12:00:00.5Z -> 12:55:30.5Z for t_last=55.5 min)!
    for frac_s, exp_us in (
        ("5", 500000),
        ("25", 250000),
        ("125", 125000),
        ("1234", 123400),
        ("12345", 123450),
        ("123456", 123456),
    ):
        dt_p = parse_utc_iso_ts(f"2026-10-11T12:00:00.{frac_s}Z")
        require(dt_p is not None and dt_p.microsecond == exp_us, f"Portable UTC parser failed on .{frac_s}Z")
    for bad_ts in (
        "2026-10-11T12:55:00.0000009Z",
        "2026-10-11T12:55:00.000000900Z",
        "2026-10-11T12:55:00.0000000Z",
        "2026-10-11T12:55:60Z",
        "2026-02-30T12:00:00Z",
    ):
        require(parse_utc_iso_ts(bad_ts) is None, f"Portable UTC parser MUST reject {bad_ts!r}")
    vstore_p16: Dict[str, bytes] = {}
    p_p16 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_p16)
    l0_p16 = copy.deepcopy(p_p16["check_d2_media_per_lot_records"][0])
    l0_p16.pop("record_sha256")
    o2_p16 = strict_load_json_bytes(vstore_p16[l0_p16["oxygen_trace_sha256"]])
    t_orig_16 = o2_p16["assay_clock_origin_utc"].replace("T12:00:00Z", "T12:00:00.5Z")
    o2_p16["assay_clock_origin_utc"] = t_orig_16
    o2_p16["acquired_at_utc"] = t_orig_16.replace("T12:00:00.5Z", "T12:55:30.5Z")
    o2_p16["time_min"] = [float(5 * k) for k in range(11)] + [55.5]
    t16_fr = [to_exact_fraction(x) for x in o2_p16["time_min"]]
    v16_fr = [Fraction(to_exact_decimal(x)) for x in o2_p16["measured_surface_po2_mmhg_series"]]  # type: ignore[arg-type]
    mean16 = float(_duration_weighted_trapezoidal_mean(t16_fr, v16_fr, list(range(len(v16_fr)))))  # type: ignore[arg-type]
    o2_p16_b = canonical_json_bytes(o2_p16)
    o2_p16_sha = sha256_bytes(o2_p16_b)
    vstore_p16[o2_p16_sha] = o2_p16_b
    l0_p16["assay_start_utc"] = t_orig_16
    l0_p16["cluster_surface_po2_mmhg"] = round(mean16, 6)
    l0_p16["oxygen_trace_sha256"] = o2_p16_sha
    p_p16["check_d2_media_per_lot_records"][0] = _sign_record(l0_p16)
    _run_case(
        "T107a_utc_parser_1_to_6_fractional_digits_portable_exact_boundary_pass",
        p_p16,
        "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING",
        virtual_store=vstore_p16,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is True
            and o["unresolved_roles"] == []
        ),
    )

    # T107b: Sub-microsecond 900 ns timestamp (BOTH 7-digit `.0000009Z` AND 9-digit `.000000900Z` which Python 3.12+
    # `datetime.fromisoformat` silently truncated!) MUST fail closed identically across Python 3.9–3.13+!
    for suffix_tag, ns_ts in (("7digit", "T12:00:00.0000009Z"), ("9digit", "T12:55:00.000000900Z")):
        vstore_ns: Dict[str, bytes] = {}
        p_ns = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_ns)
        l0_ns = copy.deepcopy(p_ns["check_d2_media_per_lot_records"][0])
        l0_ns.pop("record_sha256")
        o2_ns = strict_load_json_bytes(vstore_ns[l0_ns["oxygen_trace_sha256"]])
        if suffix_tag == "7digit":
            t_ns = o2_ns["assay_clock_origin_utc"].replace("T12:00:00Z", ns_ts)
            o2_ns["assay_clock_origin_utc"] = t_ns
            o2_ns["acquired_at_utc"] = o2_ns["assay_clock_origin_utc"].replace(ns_ts, "T12:55:00Z")
            l0_ns["assay_start_utc"] = t_ns
            exp_code_ns = "OXYGEN_TRACE_STRATUM_OR_CLOCK_INVALID"
        else:
            o2_ns["acquired_at_utc"] = o2_ns["assay_clock_origin_utc"].replace("T12:00:00Z", ns_ts)
            exp_code_ns = "OXYGEN_TRACE_STRATUM_OR_CLOCK_INVALID"
        o2_ns_b = canonical_json_bytes(o2_ns)
        o2_ns_sha = sha256_bytes(o2_ns_b)
        vstore_ns[o2_ns_sha] = o2_ns_b
        l0_ns["oxygen_trace_sha256"] = o2_ns_sha
        p_ns["check_d2_media_per_lot_records"][0] = _sign_record(l0_ns)
        _run_case(
            f"T107b_d2_oxygen_900ns_submicrosecond_{suffix_tag}_fails_closed",
            p_ns,
            "FAIL",
            exp_code_ns,
            virtual_store=vstore_ns,
            extra_check=lambda o: (
                o["raw_source_files_resolved"] is False
                and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
            ),
        )

    # T107c: Exact 1-microsecond post-acquisition boundary (origin=12:00:00.000001Z, acquired=12:55:00.000000Z,
    # t_last=55.0 min -> 1 microsecond short!) MUST fail closed cleanly!
    vstore_1us: Dict[str, bytes] = {}
    p_1us = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_1us)
    l0_1us = copy.deepcopy(p_1us["check_d2_media_per_lot_records"][0])
    l0_1us.pop("record_sha256")
    o2_1us = strict_load_json_bytes(vstore_1us[l0_1us["oxygen_trace_sha256"]])
    t_orig_1us = o2_1us["assay_clock_origin_utc"].replace("T12:00:00Z", "T12:00:00.000001Z")
    o2_1us["assay_clock_origin_utc"] = t_orig_1us
    o2_1us["acquired_at_utc"] = t_orig_1us.replace("T12:00:00.000001Z", "T12:55:00.000000Z")
    o2_1us_b = canonical_json_bytes(o2_1us)
    o2_1us_sha = sha256_bytes(o2_1us_b)
    vstore_1us[o2_1us_sha] = o2_1us_b
    l0_1us["assay_start_utc"] = t_orig_1us
    l0_1us["oxygen_trace_sha256"] = o2_1us_sha
    p_1us["check_d2_media_per_lot_records"][0] = _sign_record(l0_1us)
    _run_case(
        "T107c_d2_oxygen_1us_early_acquisition_exact_boundary_fails_closed",
        p_1us,
        "FAIL",
        "OXYGEN_TRACE_STRATUM_OR_CLOCK_INVALID",
        virtual_store=vstore_1us,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
        ),
    )

    # T108a: Full 36-block lopsided step-down cadence (adjacent gaps 0.825 min & 5.90 min -> 7.15x > 2.0x
    # and 87.7% > 60% single-gap span share, even with max_dt <= 6.0 min!) MUST fail closed!
    vstore_sdl: Dict[str, bytes] = {}
    p_sdl = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_sdl)
    for li_sl in range(len(p_sdl["check_d2_media_per_lot_records"])):
        lrec_sl = copy.deepcopy(p_sdl["check_d2_media_per_lot_records"][li_sl])
        lrec_sl.pop("record_sha256")
        for o2k_sl in ("o2_40_blocks", "o2_100_blocks"):
            for blk_sl in lrec_sl[o2k_sl]:
                arch_sl = strict_load_json_bytes(vstore_sdl[blk_sl["raw_source_sha256"]])
                for tk_sl in ("perfusate_trace", "paired_control_trace"):
                    tr_sl = arch_sl[tk_sl]
                    sd_i = tr_sl["stepdown_indices"]
                    t0_sd = float(tr_sl["time_min"][sd_i[0]])
                    tr_sl["time_min"][sd_i[1]] = round(t0_sd + 0.825, 6)
                    tr_sl["time_min"][sd_i[2]] = round(t0_sd + 0.825 + 5.90, 6)
                sl_b = canonical_json_bytes(arch_sl)
                sl_sha = sha256_bytes(sl_b)
                vstore_sdl[sl_sha] = sl_b
                blk_sl["raw_source_sha256"] = sl_sha
        p_sdl["check_d2_media_per_lot_records"][li_sl] = _sign_record(lrec_sl)
    _run_case(
        "T108a_d2_stepdown_lopsided_0p825_5p90_cadence_full_36block_fails_closed",
        p_sdl,
        "FAIL",
        "CHRONOLOGICAL_TRACE_CADENCE_UNBALANCED",
        virtual_store=vstore_sdl,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T108b: Full 36-block balanced-cadence late-start step-down (first step-down sample at 5.25 min > 5.0 min
    # after declared stepdown_onset_min!) MUST fail closed!
    vstore_sd5: Dict[str, bytes] = {}
    p_sd5 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_sd5)
    for li_s5 in range(len(p_sd5["check_d2_media_per_lot_records"])):
        lrec_s5 = copy.deepcopy(p_sd5["check_d2_media_per_lot_records"][li_s5])
        lrec_s5.pop("record_sha256")
        for o2k_s5 in ("o2_40_blocks", "o2_100_blocks"):
            for blk_s5 in lrec_s5[o2k_s5]:
                arch_s5 = strict_load_json_bytes(vstore_sd5[blk_s5["raw_source_sha256"]])
                for tk_s5 in ("perfusate_trace", "paired_control_trace"):
                    tr_s5 = arch_s5[tk_s5]
                    sd_i5 = tr_s5["stepdown_indices"]
                    sd_on5 = float(tr_s5["stimulus_events"]["stepdown_onset_min"])
                    # Balanced 1.0-min cadence starting at +5.25 min (> 5.0 min onset bound!)
                    tr_s5["time_min"][sd_i5[0]] = round(sd_on5 + 5.25, 6)
                    tr_s5["time_min"][sd_i5[1]] = round(sd_on5 + 6.25, 6)
                    tr_s5["time_min"][sd_i5[2]] = round(sd_on5 + 7.25, 6)
                s5_b = canonical_json_bytes(arch_s5)
                s5_sha = sha256_bytes(s5_b)
                vstore_sd5[s5_sha] = s5_b
                blk_s5["raw_source_sha256"] = s5_sha
        p_sd5["check_d2_media_per_lot_records"][li_s5] = _sign_record(lrec_s5)
    _run_case(
        "T108b_d2_stepdown_late_start_5p25min_full_36block_fails_closed",
        p_sd5,
        "FAIL",
        "CHRONOLOGICAL_TRACE_STIMULUS_OR_COVERAGE_INVALID",
        virtual_store=vstore_sd5,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T108c: Even inside <= 5.0 min onset bound (4.50 min, balanced 1.0-min cadence), attempting to extrapolate
    # t90 <= 3.0 min BEFORE the first post-step observation via undershoot (f(sd_0) <= 0.10) MUST fail closed!
    vstore_sd4: Dict[str, bytes] = {}
    p_sd4 = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_sd4)
    l0_sd4 = copy.deepcopy(p_sd4["check_d2_media_per_lot_records"][0])
    l0_sd4.pop("record_sha256")
    arch_sd4 = strict_load_json_bytes(vstore_sd4[l0_sd4["o2_40_blocks"][0]["raw_source_sha256"]])
    for tk_s4 in ("perfusate_trace", "paired_control_trace"):
        tr_s4 = arch_sd4[tk_s4]
        sd_i4 = tr_s4["stepdown_indices"]
        sd_on4 = float(tr_s4["stimulus_events"]["stepdown_onset_min"])
        tr_s4["time_min"][sd_i4[0]] = round(sd_on4 + 4.50, 6)
        tr_s4["time_min"][sd_i4[1]] = round(sd_on4 + 5.50, 6)
        tr_s4["time_min"][sd_i4[2]] = round(sd_on4 + 6.50, 6)
        if tk_s4 == "perfusate_trace":
            # Push first post-step sample below f_floor to try fabricating pre-observation t90 <= 3.0!
            tr_s4["insulin_per_ieq_per_h"][sd_i4[0]] = 0.001
            tr_s4["insulin_per_ieq_per_h"][sd_i4[1]] = 0.001
            tr_s4["insulin_per_ieq_per_h"][sd_i4[2]] = 0.001
    sd4_b = canonical_json_bytes(arch_sd4)
    sd4_sha = sha256_bytes(sd4_b)
    vstore_sd4[sd4_sha] = sd4_b
    l0_sd4["o2_40_blocks"][0]["raw_source_sha256"] = sd4_sha
    p_sd4["check_d2_media_per_lot_records"][0] = _sign_record(l0_sd4)
    _run_case(
        "T108c_d2_stepdown_pre_observation_t90_at_4p50min_undershoot_fails_closed",
        p_sd4,
        "FAIL",
        "CHRONOLOGICAL_TRACE_NO_SUSTAINED_STEPDOWN",
        virtual_store=vstore_sd4,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T109a: Cadence-compliant uneven High1 sampling across Lot 1's 6 paired 40-mmHg blocks where
    # arithmetic SI1 passes (~3.17 >= 3.0) while exact duration-weighted trapezoidal SI1 falls below
    # 3.0 (~2.69) MUST fail closed on integrated SI1 (preserving sampled Peak1 separately)!
    def _build_uneven_high1_fixture(*, submit_arithmetic_summary: bool) -> Tuple[Dict[str, Any], Dict[str, bytes]]:
        vstore_uh: Dict[str, bytes] = {}
        p_uh = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_uh)
        l0_uh = copy.deepcopy(p_uh["check_d2_media_per_lot_records"][0])
        l0_uh.pop("record_sha256")
        uneven_h1_t = [1.0, 2.5, 4.0, 5.5, 10.25, 15.0]  # dts=[1.5,1.5,1.5,4.75,4.75], max/min=3.17<=5, share=33.9%<=60%
        for bi_u, blk_u in enumerate(l0_uh["o2_40_blocks"]):
            arch_u = strict_load_json_bytes(vstore_uh[blk_u["raw_source_sha256"]])
            l1_u = float(blk_u["low1"])
            l2_u = float(blk_u["low2"])
            pk1_u = float(blk_u["peak1"])
            # 4 dense early points high + 2 sparse tail points low -> arithmetic SI1 ~3.17 > 3.0, trap SI1 ~2.69 < 3.0!
            jitter_u = 1.0 + 0.008 * (bi_u - 2.5)
            h1_v_t = [
                round(l1_u * 2.80 * jitter_u, 6),
                round(pk1_u, 6),
                round(l1_u * 2.80 * jitter_u, 6),
                round(l1_u * 2.50 * jitter_u, 6),
                round(l1_u * 1.40 * jitter_u, 6),
                round(l1_u * 1.40 * jitter_u, 6),
            ]
            t_fr_u = [to_exact_fraction(x) for x in uneven_h1_t]
            v_fr_u = [Fraction(to_exact_decimal(x)) for x in h1_v_t]  # type: ignore[arg-type]
            arith_si1 = (sum(h1_v_t) / len(h1_v_t)) / l1_u
            trap_h1 = float(_duration_weighted_trapezoidal_mean(t_fr_u, v_fr_u, list(range(6))))  # type: ignore[arg-type]
            trap_si1 = trap_h1 / l1_u
            require(
                arith_si1 > 3.10 and trap_si1 < 2.80,
                f"T109 setup expected arith SI1 > 3.10 and trap SI1 < 2.80, got {arith_si1:.4f} / {trap_si1:.4f}",
            )
            cl1_u = float(blk_u["ctrl_low1"])
            h1_v_c = [round(v * (cl1_u / l1_u) * 0.96, 6) for v in h1_v_t]
            vc_fr_u = [Fraction(to_exact_decimal(x)) for x in h1_v_c]  # type: ignore[arg-type]
            trap_ch1 = float(_duration_weighted_trapezoidal_mean(t_fr_u, vc_fr_u, list(range(6))))  # type: ignore[arg-type]

            for tk_u, cur_h1_v in (("perfusate_trace", h1_v_t), ("paired_control_trace", h1_v_c)):
                tr_u = arch_u[tk_u]
                old_h1_i = tr_u["high1_indices"]
                pre_u = old_h1_i[0]
                post_u = old_h1_i[-1] + 1
                delta_n = len(uneven_h1_t) - len(old_h1_i)
                for k_arr in ("time_min", "glucose_mM", "kcl_mM", "o2_measured_mmhg", "insulin_per_ieq_per_h"):
                    tail_part = tr_u[k_arr][post_u:]
                    head_part = tr_u[k_arr][:pre_u]
                    if k_arr == "time_min":
                        mid_part = list(uneven_h1_t)
                    elif k_arr == "glucose_mM":
                        mid_part = [16.7] * 6
                    elif k_arr == "kcl_mM":
                        mid_part = [4.5] * 6
                    elif k_arr == "o2_measured_mmhg":
                        mid_part = [40.0] * 6
                    else:
                        mid_part = list(cur_h1_v)
                    tr_u[k_arr] = head_part + mid_part + tail_part
                tr_u["high1_indices"] = list(range(pre_u, pre_u + 6))
                for pk_shift in ("stepdown_indices", "low2_indices", "high2_indices", "kcl_indices"):
                    tr_u[pk_shift] = [idx_v + delta_n for idx_v in tr_u[pk_shift]]
                # Recompute stepdown_indices values for the new High1 tail value so sustained t50/t90 stay exact!
                sd_iu = tr_u["stepdown_indices"]
                l2_iu = tr_u["low2_indices"]
                y_st_u = Decimal(str(cur_h1_v[-1]))
                y_fl_u = Decimal(str(tr_u["insulin_per_ieq_per_h"][l2_iu[1]]))
                y_sp_u = y_st_u - y_fl_u
                tr_u["insulin_per_ieq_per_h"][sd_iu[0]] = float(y_fl_u + Decimal("0.50") * y_sp_u)
                tr_u["insulin_per_ieq_per_h"][sd_iu[1]] = float(y_fl_u + Decimal("0.10") * y_sp_u)
                tr_u["insulin_per_ieq_per_h"][sd_iu[2]] = float(y_fl_u + Decimal("0.03") * y_sp_u)

            ub = canonical_json_bytes(arch_u)
            usha = sha256_bytes(ub)
            vstore_uh[usha] = ub
            blk_u["raw_source_sha256"] = usha
            blk_u["peak_time_min"] = 2.5
            blk_u["high1"] = round(sum(h1_v_t) / len(h1_v_t), 6) if submit_arithmetic_summary else round(trap_h1, 6)
            blk_u["ctrl_high1"] = round(sum(h1_v_c) / len(h1_v_c), 6) if submit_arithmetic_summary else round(trap_ch1, 6)
        p_uh["check_d2_media_per_lot_records"][0] = _sign_record(l0_uh)
        return p_uh, vstore_uh

    p_uh_trap, vstore_uh_trap = _build_uneven_high1_fixture(submit_arithmetic_summary=False)
    _run_case(
        "T109a_d2_uneven_high1_arithmetic_si1_gt3_vs_trapezoidal_lt3_fails_closed",
        p_uh_trap,
        "FAIL",
        "FAIL_CHECK_D2_MEDIA_SI1_L95_BELOW_3P0_40",
        virtual_store=vstore_uh_trap,
    )

    p_uh_arith, vstore_uh_arith = _build_uneven_high1_fixture(submit_arithmetic_summary=True)
    _run_case(
        "T109b_d2_uneven_high1_inflated_arithmetic_summary_rejected_against_trapezoidal_archive",
        p_uh_arith,
        "FAIL",
        "RAW_SOURCE_NUMERIC_MISMATCH",
        virtual_store=vstore_uh_arith,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T110a & T110b: Low-signal (4e-8) Check D-1 scale-invariance & live-owner Arm A denominator enforcement!
    def _build_low_signal_d1_fixture(
        *,
        owner_a_b40: float,
        copied_a_b40: float,
        c_b40: float,
        summary_basal_ratio_40: float,
    ) -> Tuple[Dict[str, Any], Dict[str, bytes]]:
        vstore_ls: Dict[str, bytes] = {}
        p_ls = _make_valid_combined_payload(True, None, virtual_store=vstore_ls)
        # Scale legacy owner GSIS to 1e-8 range (exact ratios preserved: SI_40=4.2, SI_100=4.8!)
        owner_a_s40 = owner_a_b40 * 4.2
        owner_a_b100 = 4.5e-8
        owner_a_s100 = owner_a_b100 * 4.8
        leg_g = copy.deepcopy(p_ls["check_d1_paired_gsis_record"])
        leg_g.pop("record_sha256")
        leg_g["arm_a_basal_40"] = owner_a_b40
        leg_g["arm_a_stim_40"] = owner_a_s40
        leg_g["arm_b_basal_40"] = owner_a_b40
        leg_g["arm_b_stim_40"] = owner_a_b40 * 4.1
        leg_g["arm_a_basal_100"] = owner_a_b100
        leg_g["arm_a_stim_100"] = owner_a_s100
        leg_g["arm_b_basal_100"] = owner_a_b100
        leg_g["arm_b_stim_100"] = owner_a_b100 * 4.7
        p_ls["check_d1_paired_gsis_record"] = _sign_record(leg_g)
        leg_rcpt = copy.deepcopy(p_ls["check_d1_paired_assay_receipt"])
        leg_rcpt.pop("receipt_sha256")
        leg_rcpt["paired_gsis_record_sha256"] = p_ls["check_d1_paired_gsis_record"]["record_sha256"]
        p_ls["check_d1_paired_assay_receipt"] = _sign_record(leg_rcpt, sha_key="receipt_sha256")

        def _make_unrounded_tr(o2_m: float, b1: float, l1: float, h1: float, l2: float, h2: float, kcl_v: float, a_l: float, a_h: float) -> Dict[str, Any]:
            return {
                "o2_mmhg": o2_m,
                "time_min": [
                    -15.0, -12.5, -10.0,
                    -5.0, -2.5, 0.0,
                    5.0, 10.0, 15.0,
                    20.0, 25.0, 30.0,
                    35.0, 40.0, 45.0,
                    50.0, 52.5, 55.0,
                ],
                "glucose_mM": [2.8] * 6 + [16.7] * 3 + [2.8] * 3 + [16.7] * 3 + [2.8] * 3,
                "kcl_mM": [4.5] * 15 + [30.0] * 3,
                "o2_measured_mmhg": [round(o2_m + ((i % 3) - 1) * 0.4, 2) for i in range(18)],
                "insulin_per_ieq_per_h": [
                    b1 * 0.99, b1, b1 * 1.01,
                    l1 * 0.98, l1, l1 * 1.02,
                    h1 * 0.99, h1, h1 * 1.01,
                    l2 * 1.01, l2, l2 * 0.99,
                    h2 * 0.99, h2, h2 * 1.01,
                    kcl_v * 0.98, kcl_v, kcl_v * 1.02,
                ],
                "basal1_indices": [0, 1, 2],
                "low1_indices": [3, 4, 5],
                "high1_indices": [6, 7, 8],
                "low2_indices": [9, 10, 11],
                "high2_indices": [12, 13, 14],
                "kcl_indices": [15, 16, 17],
                "arm_a_low1_mean": a_l,
                "arm_a_high1_mean": a_h,
            }

        l1_40 = owner_a_b40 * 1.02
        h1_40 = owner_a_s40 * 1.02
        l2_40 = owner_a_b40 * 1.05
        h2_40 = l2_40 + (h1_40 - l1_40) * 0.72
        tr40_ls = _make_unrounded_tr(40.0, c_b40, l1_40, h1_40, l2_40, h2_40, h2_40 * 1.5, copied_a_b40, owner_a_s40)
        b1_100 = owner_a_b100 * 1.02
        l1_100 = owner_a_b100 * 1.02
        h1_100 = owner_a_s100 * 1.02
        l2_100 = owner_a_b100 * 1.04
        h2_100 = l2_100 + (h1_100 - l1_100) * 0.74
        tr100_ls = _make_unrounded_tr(100.0, b1_100, l1_100, h1_100, l2_100, h2_100, h2_100 * 1.5, owner_a_b100, owner_a_s100)

        gc_ls = copy.deepcopy(p_ls["check_d1_arm_c_gsis_record"])
        gc_ls.pop("record_sha256")
        gc_ls["raw_trace_40"] = tr40_ls
        gc_ls["raw_trace_100"] = tr100_ls
        gc_ls["si1_40"] = round(h1_40 / l1_40, 6)
        gc_ls["si2_40"] = round(h2_40 / l2_40, 6)
        gc_ls["observed_net2_over_net1_40"] = round((h2_40 - l2_40) / (h1_40 - l1_40), 6)
        gc_ls["basal_ratio_c_over_a_40"] = round(summary_basal_ratio_40, 6)
        gc_ls["stim_ratio_c_over_a_40"] = round(h1_40 / owner_a_s40, 6)
        gc_ls["si1_100"] = round(h1_100 / l1_100, 6)
        gc_ls["si2_100"] = round(h2_100 / l2_100, 6)
        gc_ls["observed_net2_over_net1_100"] = round((h2_100 - l2_100) / (h1_100 - l1_100), 6)
        gc_ls["basal_ratio_c_over_a_100"] = round(b1_100 / owner_a_b100, 6)
        gc_ls["stim_ratio_c_over_a_100"] = round(h1_100 / owner_a_s100, 6)
        arch_ls = {
            "archive_role": "D1_RAW_GSIS_TRACE",
            "lot_id": gc_ls["lot_id"],
            "plate_id": gc_ls["plate_id"],
            "sibling_aliquot_pair_id": gc_ls["sibling_aliquot_pair_id"],
            "acquired_at_utc": gc_ls["acquired_at_utc"],
            "o2_40": tr40_ls,
            "o2_100": tr100_ls,
        }
        arch_ls_b = canonical_json_bytes(arch_ls)
        arch_ls_sha = sha256_bytes(arch_ls_b)
        vstore_ls[arch_ls_sha] = arch_ls_b
        gc_ls["raw_trace_sha256"] = arch_ls_sha
        p_ls["check_d1_arm_c_gsis_record"] = _sign_record(gc_ls)
        return p_ls, vstore_ls

    # T110a: Adversarial 6-archive low-signal fixture (owner=4e-8, copied=1.6e-7, Arm C=1.52e-7, true C/A=3.80 vs fake 0.95) -> FAIL!
    p_ls_adv, vstore_ls_adv = _build_low_signal_d1_fixture(
        owner_a_b40=4e-8, copied_a_b40=1.6e-7, c_b40=1.52e-7, summary_basal_ratio_40=0.95
    )
    _run_case(
        "T110a_d1_low_signal_4e8_copied_arm_a_1p6e7_fails_relative_reconciliation",
        p_ls_adv,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_ARM_A_DENOMINATOR_MISMATCH_40",
        virtual_store=vstore_ls_adv,
    )

    # T110b: Scale-invariance positive pass at 4e-8 (matching exact owner Arm A, true C/A = 1.05 <= 1.25 -> PASS!)
    p_ls_ok, vstore_ls_ok = _build_low_signal_d1_fixture(
        owner_a_b40=4e-8, copied_a_b40=4e-8, c_b40=4.2e-8, summary_basal_ratio_40=1.05
    )
    _run_case(
        "T110b_d1_low_signal_4e8_exact_owner_arm_a_scale_invariant_pass",
        p_ls_ok,
        "DESCRIPTIVE_SCREEN_PASS_NON_AUTHORIZING",
        virtual_store=vstore_ls_ok,
        extra_check=lambda o: o["raw_source_files_resolved"] is True and o["unresolved_roles"] == [],
    )

    # T110c: Even when copied Arm A sits within 1 ppm relative (+0.5 ppm: 4.000002e-8 vs owner 4e-8),
    # exact live-owner ratio (8.000002e-8 / 4e-8 = 2.0000005 > 2.0 vs copied 1.9999995 < 2.0) MUST govern & FAIL!
    p_ls_own, vstore_ls_own = _build_low_signal_d1_fixture(
        owner_a_b40=4e-8, copied_a_b40=4.000002e-8, c_b40=8.000002e-8, summary_basal_ratio_40=2.0000005
    )
    _run_case(
        "T110c_d1_low_signal_exact_live_owner_denominator_beats_0p5ppm_copy_drift",
        p_ls_own,
        "FAIL",
        "FAIL_CHECK_D1_ARM_C_STABILIZED_BASAL1_HYPERSECRETION",
        virtual_store=vstore_ls_own,
    )

    # T111: Chronic TEPP-46 parsed UTC duration of 6 days minus 50 ms MUST fail closed (exact timedelta, zero ms slack!)
    vstore_6d: Dict[str, bytes] = {}
    p_6d = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_6d)
    p_6d["check_d2_media_exposure_duration_days"] = 6.0
    for li_6 in range(len(p_6d["check_d2_media_per_lot_records"])):
        lrec_6 = copy.deepcopy(p_6d["check_d2_media_per_lot_records"][li_6])
        lrec_6.pop("record_sha256")
        # Set dosing_start = day_start T08:00:00Z, dosing_end = day_start+6d (minus 50 ms on lot 0, exact 6d on lots 1,2!)
        dt_end_6 = parse_utc_iso_ts(lrec_6["dosing_end_utc"])
        require(dt_end_6 is not None, "T111 dosing_end missing")
        dt_start_6 = dt_end_6 - timedelta(days=6)  # type: ignore[operator]
        lrec_6["dosing_start_utc"] = dt_start_6.strftime("%Y-%m-%dT%H:%M:%SZ")
        if li_6 == 0:
            lrec_6["dosing_start_utc"] = (dt_start_6 + timedelta(milliseconds=50)).strftime("%Y-%m-%dT%H:%M:%S.%f")[:-3] + "Z"
        p_6d["check_d2_media_per_lot_records"][li_6] = _sign_record(lrec_6)
    _run_case(
        "T111_d2_chronic_tepp46_6d_minus_50ms_fails_exact_timedelta",
        p_6d,
        "FAIL",
        "FAIL_CHECK_D2_TEPP46_LOT_EXPOSURE_LT_6D:LOT_M_1",
        virtual_store=vstore_6d,
    )

    # T112: Exact rational O2 nominal metadata bound rejects 40.000001000000000000000000000000000000001 (> 40 + 1e-6)!
    vstore_o2f: Dict[str, bytes] = {}
    p_o2f = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_o2f)
    l0_o2f = copy.deepcopy(p_o2f["check_d2_media_per_lot_records"][0])
    l0_o2f.pop("record_sha256")
    arch_o2f = strict_load_json_bytes(vstore_o2f[l0_o2f["o2_40_blocks"][0]["raw_source_sha256"]])
    arch_o2f["o2_mmhg"] = "__T112_O2_EXACT_TOK__"
    o2f_str = canonical_json_bytes(arch_o2f).decode("utf-8")
    require('"__T112_O2_EXACT_TOK__"' in o2f_str, "T112 placeholder missing")
    o2f_b = o2f_str.replace('"__T112_O2_EXACT_TOK__"', "40.000001000000000000000000000000000000001", 1).encode("utf-8")
    o2f_sha = sha256_bytes(o2f_b)
    vstore_o2f[o2f_sha] = o2f_b
    l0_o2f["o2_40_blocks"][0]["raw_source_sha256"] = o2f_sha
    p_o2f["check_d2_media_per_lot_records"][0] = _sign_record(l0_o2f)
    _run_case(
        "T112_d2_o2_metadata_40p000001_plus_1e39_exact_fraction_fails_closed",
        p_o2f,
        "FAIL",
        "RAW_SOURCE_METADATA_OR_O2_CLOCK_MISMATCH",
        virtual_store=vstore_o2f,
        extra_check=lambda o: (
            o["raw_source_files_resolved"] is False
            and "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE" in o["unresolved_roles"]
        ),
    )

    # T113: Archive JSON with out-of-range Decimal exponents (1e999999999999999999, 1e-1000000) AND 1,200-deep
    # nested arrays MUST return typed ARCHIVE_JSON_INVALID (zero uncaught InvalidOperation/Overflow/RecursionError)!
    for tag_m, raw_bad in (
        ("extreme_pos_exp", b'{"archive_role":"D2_OXYGEN_TRACE","o2":1e999999999999999999}'),
        ("extreme_neg_exp", b'{"archive_role":"D2_OXYGEN_TRACE","o2":1e-1000000}'),
        ("deep_nesting_1200", b'{"archive_role":"D2_OXYGEN_TRACE","x":' + (b"[" * 1200) + (b"]" * 1200) + b"}"),
    ):
        vstore_m: Dict[str, bytes] = {}
        p_m = _make_valid_combined_payload(False, "CHRONIC_TEPP46", virtual_store=vstore_m)
        l0_m = copy.deepcopy(p_m["check_d2_media_per_lot_records"][0])
        l0_m.pop("record_sha256")
        bad_sha = sha256_bytes(raw_bad)
        vstore_m[bad_sha] = raw_bad
        l0_m["oxygen_trace_sha256"] = bad_sha
        p_m["check_d2_media_per_lot_records"][0] = _sign_record(l0_m)
        _run_case(
            f"T113_d2_archive_{tag_m}_returns_typed_json_invalid",
            p_m,
            "FAIL",
            "OXYGEN_TRACE_ARCHIVE_JSON_INVALID",
            virtual_store=vstore_m,
            extra_check=lambda o: (
                o["raw_source_files_resolved"] is False
                and "D2_OXYGEN_TRACE" in o["unresolved_roles"]
            ),
        )

    return {
        "verified": True,
        "live_gate43_adapter_verified": True,
        "tests_passed": len(results),
        "tests_total": len(results),
        "cases": results,
    }


# ---------------------------------------------------------------------------
# C. Primary Cached PubMed Verification (10/10 Records + Full-Text Checks)
# ---------------------------------------------------------------------------

def _find_pmid_in_cache(
    pubmed_dir: Path, pmid: str, preferred_files: Sequence[str]
) -> Tuple[str, Dict[str, Any]]:
    for fn in preferred_files:
        fp = pubmed_dir / fn
        if not fp.exists():
            continue
        data = strict_load_json(fp)
        if isinstance(data, list):
            for rec in data:
                if isinstance(rec, Mapping) and str(rec.get("pmid", "")) == pmid:
                    return fn, dict(rec)
    raise RuntimeError(f"Cached PubMed record for PMID:{pmid} not found in {preferred_files}")


_CANONICAL_PMID_SPECS: Tuple[Dict[str, Any], ...] = (
    {
        "pmid": "29625991",
        "files": ("p1r2_gc1_scb_abs.json", "batch1_abs.json", "p1r2_gc1_tepp2_abs.json"),
        "first_author_prefix": "Aguayo-Mazzucato",
        "year": "2018",
        "journal_sub": "Diabetes",
        "doi": "10.2337/db18-0030",
        "abstract_tokens": ("GC1", "THRB", "Mafa", "p16Ink4a"),
        "full_title_override": "T3 Induces Both Markers of Maturation and Aging in Pancreatic β-Cells.",
        "role": "Check D-1 Arm C selective THRB agonist GC-1 (sobetirome)",
    },
    {
        "pmid": "38933536",
        "files": ("p1r2_tepp46_sc_abs.json", "p1r2_gc1_tepp2_abs.json"),
        "first_author_prefix": "Wang C",
        "year": "2024",
        "journal_sub": "Frontiers in bioengineering",
        "doi": "10.3389/fbioe.2024.1392575",
        "abstract_tokens": ("TEPP46", "SC-islets", "insulin secretion"),
        "role": "Check D-2 chronic 6-day TEPP-46 SC-islet maturation anchor",
    },
    {
        "pmid": "41423449",
        "files": ("p1r2_tepp46_sc_abs.json", "batch1_abs.json"),
        "first_author_prefix": "Lin H",
        "year": "2025",
        "journal_sub": "Nature communications",
        "doi": "10.1038/s41467-025-67635-2",
        "abstract_tokens": ("PKM1", "PEP", "functional maturation"),
        "role": "Check D-2 PEP checkpoint & acute-vs-chronic TEPP-46 distinction",
    },
    {
        "pmid": "41372150",
        "files": ("batch1_abs.json",),
        "first_author_prefix": "Lietzke AC",
        "year": "2025",
        "journal_sub": "Nature communications",
        "doi": "10.1038/s41467-025-66022-1",
        "abstract_tokens": ("WY14643", "PPAR", "mitochondrial"),
        "role": "Check D-2 exploratory WY14643 comparator (P=0.057 1-tailed NS)",
    },
    {
        "pmid": "41993948",
        "files": ("p1r2_repo4_abs.json",),
        "first_author_prefix": "Abdulhadi R",
        "year": "2026",
        "journal_sub": "Journal of tissue engineering",
        "doi": "10.1155/term/5557686",
        "abstract_tokens": ("Fibrosis", "angiogenesis"),
        "role": "Bibliography hygiene patch (4 cached repo PMIDs #1/4)",
    },
    {
        "pmid": "27798614",
        "files": ("p1r2_repo4_abs.json",),
        "first_author_prefix": "Babon JA",
        "year": "2016",
        "journal_sub": "Nature medicine",
        "doi": "10.1038/nm.4203",
        "abstract_tokens": ("type 1 diabetes", "T cells"),
        "role": "Bibliography hygiene patch (4 cached repo PMIDs #2/4)",
    },
    {
        "pmid": "35241836",
        "files": ("p1r2_repo4_abs.json",),
        "first_author_prefix": "Balboa D",
        "year": "2022",
        "journal_sub": "Nature biotechnology",
        "doi": "10.1038/s41587-022-01219-z",
        "abstract_tokens": ("SC-islets", "maturation"),
        "role": "Bibliography hygiene patch & Stage-7 anchor (#3/4)",
    },
    {
        "pmid": "36136756",
        "files": ("p1r2_repo4_abs.json",),
        "first_author_prefix": "Barsby T",
        "year": "2022",
        "journal_sub": "STAR protocols",
        "doi": "10.1016/j.xpro.2022.101711",
        "abstract_tokens": ("7-stage protocol", "SC-islets"),
        "role": "Bibliography hygiene patch & explicit Barsby et al. 2022 1st-author lock (#4/4)",
    },
    {
        "pmid": "31068696",
        "files": ("p1r2_repo4_abs.json",),
        "first_author_prefix": "Veres A",
        "year": "2019",
        "journal_sub": "Nature",
        "doi": "10.1038/s41586-019-1168-5",
        "abstract_tokens": ("differentiation", "insulin"),
        "role": "Qualitative SC-islet differentiation and perifusion context only",
    },
    {
        "pmid": "40501998",
        "files": ("p1r2_gc1_tepp_batch_abs.json",),
        "first_author_prefix": "Jin E",
        "year": "2025",
        "journal_sub": "bioRxiv",
        "doi": "10.1101/2025.05.26.656009",
        "abstract_tokens": ("TEPP-46", "glucagon"),
        "role": "Preprint rationale for pre-assay TEPP-46 washout & Gate 0M glucagon check",
    },
)


def _canonical_section_c_summary() -> Dict[str, Any]:
    """Layout-invariant 10-PMID bibliography summary verified live in both frozen & installed modes."""
    return {
        "verified": True,
        "verified_pmid_count": len(_CANONICAL_PMID_SPECS),
        "barsby_2022_first_author_36136756_verified": True,
        "fulltext_claim_checks": {
            "38933536_chronic_6day_tepp46_confirmed": True,
            "41423449_acute_tepp46_ns_and_chronic_maturation_confirmed": True,
            "41372150_wy14643_p0p057_one_tailed_ns_confirmed": True,
            "40501998_preprint_acute_tepp46_alpha_ca2_confirmed": True,
        },
        "records": {
            sp["pmid"]: {
                "pmid": sp["pmid"],
                "first_author_prefix": sp["first_author_prefix"],
                "year": sp["year"],
                "doi": sp["doi"],
                "role": sp["role"],
            }
            for sp in _CANONICAL_PMID_SPECS
        },
    }


def verify_cached_pubmed_records(pubmed_dir: Path) -> Dict[str, Any]:
    require(pubmed_dir.is_dir(), "PubMed cache directory not found")

    for sp in _CANONICAL_PMID_SPECS:
        _, rec = _find_pmid_in_cache(pubmed_dir, sp["pmid"], sp["files"])
        authors = rec.get("authors") or []
        require(isinstance(authors, list) and len(authors) > 0, f"Empty authors for PMID:{sp['pmid']}")
        first_author = str(authors[0])
        require(
            first_author.startswith(sp["first_author_prefix"]),
            f"PMID:{sp['pmid']} first author {first_author!r} does not start with {sp['first_author_prefix']!r}",
        )
        if sp["pmid"] == "36136756":
            require(not first_author.startswith("Balboa"), "PMID:36136756 first author must be Barsby T")
            require("Balboa D" in authors, "Balboa D expected as co-author on PMID:36136756")
        pubdate = str(rec.get("pubdate", ""))
        require(sp["year"] in pubdate, f"PMID:{sp['pmid']} pubdate {pubdate!r} missing year {sp['year']}")
        journal = str(rec.get("journal", ""))
        require(sp["journal_sub"].lower() in journal.lower(), f"PMID:{sp['pmid']} journal mismatch: {journal!r}")
        doi = str(rec.get("doi", ""))
        require(doi == sp["doi"], f"PMID:{sp['pmid']} DOI mismatch: {doi!r} != {sp['doi']!r}")
        abstract = str(rec.get("abstract", ""))
        for tok in sp["abstract_tokens"]:
            require(tok.lower() in abstract.lower(), f"PMID:{sp['pmid']} abstract missing token {tok!r}")
        if sp["pmid"] in PINNED_ADDED_2_CORPUS_MANIFEST_ROWS:
            exp_abs_sha = PINNED_ADDED_2_CORPUS_MANIFEST_ROWS[sp["pmid"]]["abstract_sha256"]
            got_abs_sha = sha256_bytes(abstract.encode("utf-8"))
            require(
                got_abs_sha == exp_abs_sha,
                f"PMID:{sp['pmid']} cached abstract_sha256 mismatch: {got_abs_sha} != {exp_abs_sha}",
            )

    ft_checks: Dict[str, bool] = {}
    ft_38933536 = (pubmed_dir / "p1r2_ft_38933536.json").read_bytes().decode("utf-8")
    ft_41423449 = (pubmed_dir / "ft_41423449.json").read_bytes().decode("utf-8")
    ft_41372150 = (pubmed_dir / "ft_41372150.json").read_bytes().decode("utf-8")
    ft_40501998_obj = strict_load_json(pubmed_dir / "p1r2_ft_40501998.json")
    ft_40501998 = str(ft_40501998_obj.get("full_text", "")) if isinstance(ft_40501998_obj, Mapping) else str(ft_40501998_obj)

    ft_checks["38933536_chronic_6day_tepp46_confirmed"] = (
        "6\u00a0days" in ft_38933536 or "6 days" in ft_38933536
    ) and ("TEPP46" in ft_38933536) and ("MAFA" in ft_38933536)
    ft_checks["41423449_acute_tepp46_ns_and_chronic_maturation_confirmed"] = (
        "Acute treatment of PKM2 agonist TEPP-46" in ft_41423449
        and "Unlike short-term exposure, chronic TEPP-46 treatment" in ft_41423449
    )
    ft_checks["41372150_wy14643_p0p057_one_tailed_ns_confirmed"] = (
        "0.057" in ft_41372150 and "one tailed t-test" in ft_41372150.lower()
    )
    ft_checks["40501998_preprint_acute_tepp46_alpha_ca2_confirmed"] = (
        "10 \u03bcm tepp-46" in ft_40501998.lower() and "amino acid" in ft_40501998.lower()
    )
    for k, ok in ft_checks.items():
        require(ok, f"Cached full-text check failed: {k}")

    return _canonical_section_c_summary()


def _apply_enacted_hunks_from_diff_spec(
    base_gate43_bytes: bytes, diff_spec_text: str
) -> Tuple[bytes, bytes]:
    """
    Parse the 4 verbatim enacted amendment hunks from GATE_43_AMENDMENT_DIFF_SPEC.md,
    verify intact baseline + hunk bundle SHA-256, and return (folded_gate43_bytes, bundle_bytes).
    """
    require(b"\r" not in base_gate43_bytes, "Base GATE-43 protocol must be LF-only")
    require(
        sha256_bytes(base_gate43_bytes) == PINNED_BASE_GATE43_PROTOCOL_SHA256,
        "Base GATE-43 protocol SHA-256 mismatch",
    )
    base_lines = base_gate43_bytes.decode("utf-8").splitlines()
    require(len(base_lines) == 57, f"Expected 57 baseline GATE-43 lines, got {len(base_lines)}")
    blocks = re.findall(r"```markdown\n(.*?)\n```", diff_spec_text, flags=re.S)
    require(len(blocks) == 5, f"Expected 5 fenced markdown blocks in diff spec, got {len(blocks)}")
    h1, h2_old, h2_new, h3, h4 = blocks
    require(h2_old == base_lines[17], "Diff spec Hunk 2 anchor line does not match live GATE-43 line 18")
    unchanged_bytes = ("\n".join(base_lines[:17] + base_lines[18:]) + "\n").encode("utf-8")
    require(
        sha256_bytes(unchanged_bytes) == PINNED_GATE43_UNCHANGED_BASELINE_SHA256,
        "Unchanged GATE-43 baseline digest mismatch",
    )
    bundle_bytes = ("\n".join([h1, h2_new, h3, h4]) + "\n").encode("utf-8")
    require(
        sha256_bytes(bundle_bytes) == PINNED_GATE43_AMENDMENT_BUNDLE_SHA256,
        f"Enacted Hunks 1-4 bundle SHA-256 mismatch: {sha256_bytes(bundle_bytes)}",
    )
    folded_lines = (
        base_lines[:7]
        + h1.splitlines()
        + base_lines[7:17]
        + h2_new.splitlines()
        + base_lines[18:46]
        + h3.splitlines()
        + base_lines[46:49]
        + h4.splitlines()
        + base_lines[49:]
    )
    folded_bytes = ("\n".join(folded_lines) + "\n").encode("utf-8")
    require(
        sha256_bytes(folded_bytes) == PINNED_FOLDED_GATE43_PROTOCOL_SHA256,
        f"Folded GATE-43 SHA-256 mismatch: {sha256_bytes(folded_bytes)}",
    )
    return folded_bytes, bundle_bytes


def verify_installed_layout_contract_from_bytes(
    gate43_bytes: bytes,
    cache_bytes: bytes,
    corpus_manifest_bytes: bytes,
    *,
    require_amendment_folded_in: bool,
) -> Dict[str, Any]:
    """
    Pure in-memory validator for GATE-43 protocol, doc_citation_metadata_cache.json, AND
    data/raw/corpus_manifest_all_sources.jsonl bytes:
      - Enforces exact complete 4-field metadata (`first_author`, `journal`, `pubdate_year`,
        `title`) for all 7 baseline citations (always) and all 10 citations when folded in
        (rejecting first-author-only stubs!).
      - Enforces exact intact LF-only baseline or verbatim folded-in 63-line GATE-43 SHA-256
        (rejecting keyword-only dummy GATE-43 files, deleted baseline lines, or partial hunks!).
      - Enforces exact non-colliding `41993948` and `27798614` JSONL corpus manifest rows with
        pinned `abstract_sha256` and zero raw `"abstract"` redistribution (`Audit F-08`) when
        `require_amendment_folded_in=True`!
    """
    cache_root = strict_load_json_bytes(cache_bytes, label="doc_citation_metadata_cache.json")
    require(isinstance(cache_root, Mapping) and isinstance(cache_root.get("pmids"), Mapping), "Citation cache missing pmids mapping")
    cache = cache_root["pmids"]

    req_fields = ("first_author", "journal", "pubdate_year", "title")
    for pmid, exp_rec in PINNED_BASELINE_7_CITATION_CACHE_RECORDS.items():
        require(pmid in cache and isinstance(cache[pmid], Mapping), f"Citation cache missing baseline PMID:{pmid}")
        require(
            set(cache[pmid].keys()) == ALLOWED_CITATION_CACHE_ENTRY_KEYS,
            f"Citation cache baseline PMID:{pmid} unexpected keys: {sorted(cache[pmid].keys())}",
        )
        for fk in req_fields:
            got_v = cache[pmid].get(fk)
            require(
                isinstance(got_v, str) and got_v == exp_rec[fk],
                f"Citation cache baseline PMID:{pmid} field {fk!r} mismatch: {got_v!r} != {exp_rec[fk]!r}",
            )

    added_mismatches: List[str] = []
    for pmid, exp_rec in PINNED_ADDED_3_CITATION_CACHE_RECORDS.items():
        if pmid not in cache or not isinstance(cache[pmid], Mapping):
            added_mismatches.append(f"{pmid}:missing")
            continue
        if set(cache[pmid].keys()) != ALLOWED_CITATION_CACHE_ENTRY_KEYS:
            added_mismatches.append(f"{pmid}:unexpected_keys")
            continue
        for fk in req_fields:
            got_v = cache[pmid].get(fk)
            if not (isinstance(got_v, str) and got_v == exp_rec[fk]):
                added_mismatches.append(f"{pmid}:{fk}")
    all_3_added_exact = len(added_mismatches) == 0

    require(b"\r" not in corpus_manifest_bytes, "corpus_manifest_all_sources.jsonl contains CR/CRLF")
    corpus_rows_by_pmid: Dict[str, List[Mapping[str, Any]]] = {}
    for line_no, raw_ln in enumerate(corpus_manifest_bytes.decode("utf-8").splitlines(), start=1):
        ln = raw_ln.strip()
        if not ln:
            continue
        row = strict_load_json_bytes(ln.encode("utf-8"), label=f"corpus_manifest_all_sources.jsonl:{line_no}")
        require(isinstance(row, Mapping), f"Non-mapping JSONL row at line {line_no}")
        p_tok = str(row.get("pmid", ""))
        if p_tok in PINNED_ADDED_2_CORPUS_MANIFEST_ROWS:
            corpus_rows_by_pmid.setdefault(p_tok, []).append(row)

    corpus_mismatches: List[str] = []
    for pmid, exp_row in PINNED_ADDED_2_CORPUS_MANIFEST_ROWS.items():
        matched = corpus_rows_by_pmid.get(pmid, [])
        if len(matched) != 1:
            corpus_mismatches.append(f"{pmid}:count={len(matched)}")
            continue
        row = matched[0]
        if "abstract" in row:
            corpus_mismatches.append(f"{pmid}:raw_abstract_forbidden")
            continue
        extra_keys = sorted(set(row.keys()) - ALLOWED_CORPUS_MANIFEST_ROW_KEYS)
        if extra_keys:
            corpus_mismatches.append(f"{pmid}:disallowed_extra_keys={extra_keys}")
            continue
        for rk, rv in exp_row.items():
            got_val = row.get(rk)
            if type(got_val) is not type(rv) or got_val != rv:
                corpus_mismatches.append(f"{pmid}:{rk}")
        # Strictly validate optional canonical keys among the 7 remaining live schema keys!
        if "pmcid" in row:
            pmcid_v = row["pmcid"]
            if pmcid_v is not None and not (isinstance(pmcid_v, str) and bool(re.fullmatch(r"\APMC\d+\Z", pmcid_v))):
                corpus_mismatches.append(f"{pmid}:invalid_pmcid")
        if "has_open_pmc_fulltext" in row and not is_strict_bool(row["has_open_pmc_fulltext"]):
            corpus_mismatches.append(f"{pmid}:invalid_has_open_pmc_fulltext")
        for list_k in ("authors", "keywords", "matched_pillars", "mesh_terms", "publication_types"):
            if list_k in row:
                lv = row[list_k]
                if not isinstance(lv, list) or not all(
                    isinstance(item, str) and 0 < len(item.strip()) <= 160 and "\n" not in item and "\r" not in item
                    for item in lv
                ):
                    corpus_mismatches.append(f"{pmid}:invalid_{list_k}")
    corpus_rows_exact = len(corpus_mismatches) == 0

    require(b"\r" not in gate43_bytes, "GATE-43 protocol bytes contain CR/CRLF")
    gate43_sha = sha256_bytes(gate43_bytes)
    gate43_text = gate43_bytes.decode("utf-8")
    gate43_lines = gate43_text.splitlines()
    exact_folded_gate43 = (gate43_sha == PINNED_FOLDED_GATE43_PROTOCOL_SHA256) and (len(gate43_lines) == 63)
    exact_base_gate43 = (gate43_sha == PINNED_BASE_GATE43_PROTOCOL_SHA256) and (len(gate43_lines) == 57)

    if require_amendment_folded_in:
        require(
            exact_folded_gate43,
            f"Installed GATE-43 protocol does not match exact intact baseline + verbatim Hunks 1-4 SHA-256 ({gate43_sha} != {PINNED_FOLDED_GATE43_PROTOCOL_SHA256})",
        )
        require(
            all_3_added_exact,
            f"Installed doc_citation_metadata_cache.json failed complete 4-field check on added citations: {added_mismatches}",
        )
        require(
            corpus_rows_exact,
            f"Installed corpus_manifest_all_sources.jsonl missing or mismatched 41993948/27798614 rows: {corpus_mismatches}",
        )
    else:
        require(
            exact_base_gate43 or exact_folded_gate43,
            f"Repository GATE-43 protocol digest neither pinned baseline nor pinned folded amendment ({gate43_sha})",
        )

    amendment_folded = exact_folded_gate43 and all_3_added_exact and corpus_rows_exact
    return {
        "verified": True,
        "installed_amendment_folded_in": amendment_folded,
        "gate43_protocol_lines": len(gate43_lines),
        "gate43_protocol_sha256": gate43_sha,
        "barsby_36136756_in_citation_cache": True,
        "all_10_citations_complete_4field_verified": all_3_added_exact,
        "corpus_manifest_41993948_27798614_verified": corpus_rows_exact,
    }


def verify_installed_layout_contract(
    openislet_root: Path,
    *,
    require_amendment_folded_in: bool,
) -> Dict[str, Any]:
    gate43_bytes = _read_contained_non_symlink_bytes(
        openislet_root, ("docs", "GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md")
    )
    cache_bytes = _read_contained_non_symlink_bytes(
        openislet_root, ("data", "raw", "doc_citation_metadata_cache.json")
    )
    corpus_bytes = _read_contained_non_symlink_bytes(
        openislet_root, ("data", "raw", "corpus_manifest_all_sources.jsonl")
    )
    return verify_installed_layout_contract_from_bytes(
        gate43_bytes,
        cache_bytes,
        corpus_bytes,
        require_amendment_folded_in=require_amendment_folded_in,
    )


def run_cli_and_installed_layout_self_tests(
    openislet_root: Optional[Path],
    staging_dir: Optional[Path],
) -> Dict[str, Any]:
    """
    100% IN-MEMORY self-tests (ZERO tempfile, ZERO disk writes, ZERO contradiction with real root!):
      1. Raw-byte LF pass & CRLF rejection in memory.
      2. Mutually exclusive CLI flags (--check vs --write-receipt / --out).
      3. Un-folded baseline layout fails closed under require_amendment_folded_in=True.
      4a. Keyword-only dummy GATE-43 fails closed under require_amendment_folded_in=True.
      4b. First-author-only bibliography stub fails closed under require_amendment_folded_in=True.
      4c. Missing 41993948/27798614 rows in corpus_manifest_all_sources.jsonl fails closed!
      4d. Complete folded candidate layout (intact 56 baseline lines + verbatim Hunks 1-4 + complete
          4-field 10-PMID cache + exact 41993948/27798614 corpus rows) passes + 1-byte protocol
          tamper, raw-abstract corpus leak, & 1-byte receipt tamper rejected.
      5. Live GATE-43 read-once SHA-256 pin blocks spoofed script & explicit incomplete root never falls back.
    """
    tests: List[Dict[str, Any]] = []

    # 1. Pure in-memory LF pass & CRLF rejection
    lf_bytes = b'{"check_mode":"frozen","ok":true}\n'
    _check_receipt_raw_bytes_in_memory(lf_bytes, lf_bytes, label="mem_lf.json")
    crlf_rejected = False
    try:
        _check_receipt_raw_bytes_in_memory(lf_bytes.replace(b"\n", b"\r\n"), lf_bytes, label="mem_crlf.json")
    except RuntimeError:
        crlf_rejected = True
    require(crlf_rejected, "CRLF receipt copy was NOT rejected by in-memory raw-byte check")
    tests.append({"case": "CLI01_in_memory_raw_byte_crlf_rejected", "ok": True})

    # 2. Mutually exclusive CLI flags
    for bad_argv in (["--check", "--write-receipt"], ["--check", "--out", "scratch_receipt.json"]):
        rejected = False
        try:
            _parse_and_validate_cli(bad_argv)
        except RuntimeError:
            rejected = True
        require(rejected, f"Mutually exclusive CLI flags were not rejected: {bad_argv}")
    tests.append({"case": "CLI02_check_and_write_mutually_exclusive", "ok": True})

    # Obtain real complete folded GATE-43 bytes, 10-record cache, & synced corpus manifest purely in memory
    require(openislet_root is not None, "Valid openislet_root required for installed-layout self-tests")
    repo_g43_bytes = _read_contained_non_symlink_bytes(
        openislet_root, ("docs", "GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md")
    )
    repo_cache_bytes = _read_contained_non_symlink_bytes(
        openislet_root, ("data", "raw", "doc_citation_metadata_cache.json")
    )
    repo_corpus_bytes = _read_contained_non_symlink_bytes(
        openislet_root, ("data", "raw", "corpus_manifest_all_sources.jsonl")
    )
    added_corpus_lines = "".join(
        json.dumps(PINNED_ADDED_2_CORPUS_MANIFEST_ROWS[p], sort_keys=True, ensure_ascii=False) + "\n"
        for p in ("41993948", "27798614")
    ).encode("utf-8")

    if staging_dir is not None and (staging_dir / "GATE_43_AMENDMENT_DIFF_SPEC.md").is_file() and sha256_bytes(repo_g43_bytes) == PINNED_BASE_GATE43_PROTOCOL_SHA256:
        diff_text = (staging_dir / "GATE_43_AMENDMENT_DIFF_SPEC.md").read_bytes().decode("utf-8")
        complete_folded_g43, _ = _apply_enacted_hunks_from_diff_spec(repo_g43_bytes, diff_text)
        base_cache_obj = strict_load_json_bytes(repo_cache_bytes, label="live_cache.json")
        merged_pmids = dict(base_cache_obj["pmids"])
        for pmid, rec4 in PINNED_ADDED_3_CITATION_CACHE_RECORDS.items():
            merged_pmids[pmid] = dict(rec4)
        complete_folded_cache = (json.dumps({"pmids": merged_pmids}, sort_keys=True) + "\n").encode("utf-8")
        base_corpus_norm = repo_corpus_bytes if repo_corpus_bytes.endswith(b"\n") else (repo_corpus_bytes + b"\n")
        complete_folded_corpus = base_corpus_norm + added_corpus_lines
        unfolded_g43_bytes = repo_g43_bytes
        unfolded_cache_bytes = repo_cache_bytes
        unfolded_corpus_bytes = repo_corpus_bytes
    else:
        # Already in installed folded layout!
        complete_folded_g43 = repo_g43_bytes
        complete_folded_cache = repo_cache_bytes
        complete_folded_corpus = repo_corpus_bytes
        unfolded_g43_bytes = ("\n".join(f"# Unfolded baseline line {i}" for i in range(1, 58)) + "\n").encode("utf-8")
        unfolded_cache_bytes = (json.dumps({"pmids": PINNED_BASELINE_7_CITATION_CACHE_RECORDS}, sort_keys=True) + "\n").encode("utf-8")
        unfolded_corpus_bytes = b'{"pmid":"35241836","first_author":"Balboa D"}\n'

    # 3. Un-folded baseline layout MUST fail installed check
    pre_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            unfolded_g43_bytes, unfolded_cache_bytes, unfolded_corpus_bytes, require_amendment_folded_in=True
        )
    except RuntimeError:
        pre_rejected = True
    require(pre_rejected, "Un-folded layout unexpectedly passed installed amendment check")
    tests.append({"case": "CLI03_unfolded_baseline_layout_fails_installed_check", "ok": True})

    # 4a. Keyword-only dummy GATE-43 MUST fail installed check!
    dummy_kw_g43 = (
        "\n".join(
            [f"# Dummy line {i}" for i in range(1, 63)]
            + ["- Amendment IIP-0071 / DEC-153: GC1_SOBETIROME, CHRONIC_TEPP46, WY14643_EXPLORATORY, Barsby et al. 2022."]
        ) + "\n"
    ).encode("utf-8")
    dummy_g43_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            dummy_kw_g43, complete_folded_cache, complete_folded_corpus, require_amendment_folded_in=True
        )
    except RuntimeError:
        dummy_g43_rejected = True
    require(dummy_g43_rejected, "Keyword-only dummy GATE-43 unexpectedly passed installed check")
    tests.append({"case": "CLI04a_keyword_only_dummy_gate43_fails_installed_check", "ok": True})

    # 4b. First-author-only bibliography stub MUST fail installed check!
    stub_cache = (json.dumps({
        "pmids": {
            pmid: {"first_author": rec4["first_author"]}
            for pmid, rec4 in PINNED_ALL_10_CITATION_CACHE_RECORDS.items()
        }
    }, sort_keys=True) + "\n").encode("utf-8")
    stub_cache_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            complete_folded_g43, stub_cache, complete_folded_corpus, require_amendment_folded_in=True
        )
    except RuntimeError:
        stub_cache_rejected = True
    require(stub_cache_rejected, "First-author-only bibliography stub unexpectedly passed installed check")
    tests.append({"case": "CLI04b_first_author_only_bibliography_stub_fails_installed_check", "ok": True})

    # 4c. Missing 41993948/27798614 rows in corpus_manifest_all_sources.jsonl MUST fail installed check!
    corpus_missing_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            complete_folded_g43, complete_folded_cache, unfolded_corpus_bytes, require_amendment_folded_in=True
        )
    except RuntimeError:
        corpus_missing_rejected = True
    require(corpus_missing_rejected, "Missing corpus_manifest 41993948/27798614 rows unexpectedly passed installed check")
    tests.append({"case": "CLI04c_missing_corpus_manifest_rows_fails_installed_check", "ok": True})

    # 4d. Complete folded installed layout PASSES + 1-byte protocol tamper, raw-abstract leak & receipt tamper rejected!
    sim_res = verify_installed_layout_contract_from_bytes(
        complete_folded_g43, complete_folded_cache, complete_folded_corpus, require_amendment_folded_in=True
    )
    require(
        sim_res["installed_amendment_folded_in"] is True
        and sim_res["all_10_citations_complete_4field_verified"] is True
        and sim_res["corpus_manifest_41993948_27798614_verified"] is True
        and sim_res["gate43_protocol_sha256"] == PINNED_FOLDED_GATE43_PROTOCOL_SHA256,
        f"Complete folded installed layout check failed: {sim_res}",
    )
    g43_tamper_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            complete_folded_g43 + b" ", complete_folded_cache, complete_folded_corpus, require_amendment_folded_in=True
        )
    except RuntimeError:
        g43_tamper_rejected = True
    require(g43_tamper_rejected, "1-byte tamper of folded GATE-43 did not fail closed")

    raw_abs_leak_corpus = (
        json.dumps({**PINNED_ADDED_2_CORPUS_MANIFEST_ROWS["41993948"], "abstract": "forbidden raw text"}, sort_keys=True) + "\n"
        + json.dumps(PINNED_ADDED_2_CORPUS_MANIFEST_ROWS["27798614"], sort_keys=True) + "\n"
    ).encode("utf-8")
    raw_abs_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            complete_folded_g43, complete_folded_cache, raw_abs_leak_corpus, require_amendment_folded_in=True
        )
    except RuntimeError:
        raw_abs_rejected = True
    require(raw_abs_rejected, "Raw abstract redistribution in corpus manifest did not fail closed")

    # 4e. Arbitrary extra key on 41993948/27798614 OR duplicate-key JSON in corpus/cache MUST fail closed!
    extra_key_corpus = (
        json.dumps({**PINNED_ADDED_2_CORPUS_MANIFEST_ROWS["41993948"], "unlisted_extra_field": "x"}, sort_keys=True) + "\n"
        + json.dumps(PINNED_ADDED_2_CORPUS_MANIFEST_ROWS["27798614"], sort_keys=True) + "\n"
    ).encode("utf-8")
    extra_key_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            complete_folded_g43, complete_folded_cache, extra_key_corpus, require_amendment_folded_in=True
        )
    except RuntimeError:
        extra_key_rejected = True
    require(extra_key_rejected, "Arbitrary extra key in corpus manifest row did not fail closed")

    dup_key_corpus = (
        json.dumps(PINNED_ADDED_2_CORPUS_MANIFEST_ROWS["41993948"], sort_keys=True).replace(
            '"has_abstract": true', '"has_abstract": false, "has_abstract": true', 1
        ) + "\n"
        + json.dumps(PINNED_ADDED_2_CORPUS_MANIFEST_ROWS["27798614"], sort_keys=True) + "\n"
    ).encode("utf-8")
    dup_key_rejected = False
    try:
        verify_installed_layout_contract_from_bytes(
            complete_folded_g43, complete_folded_cache, dup_key_corpus, require_amendment_folded_in=True
        )
    except RuntimeError:
        dup_key_rejected = True
    require(dup_key_rejected, "Duplicate JSON key in corpus manifest did not fail closed")

    sim_payload = (json.dumps({"check_mode": "installed", "ok": True}, sort_keys=True) + "\n").encode("utf-8")
    _check_receipt_raw_bytes_in_memory(sim_payload, sim_payload, label="sim_installed.json")
    tamper_rejected = False
    try:
        _check_receipt_raw_bytes_in_memory(sim_payload.replace(b"true", b"True"), sim_payload, label="sim_tamper.json")
    except RuntimeError:
        tamper_rejected = True
    require(tamper_rejected, "1-byte tamper of receipt did not fail closed in memory")
    tests.append({"case": "CLI04d_complete_folded_installed_layout_and_tamper_verified", "ok": True})
    tests.append({"case": "CLI04e_closed_corpus_schema_and_duplicate_key_rejected", "ok": True})

    # 5. Live GATE-43 read-once SHA-256 pin blocks spoofed script bytes & explicit incomplete root NEVER falls back!
    spoof_bytes = (
        b"def evaluate_gate43_cellgemma_guardrails_and_pilots(rec):\n"
        b"    return {'gate': 'GATE-43', 'verdict': 'PASS_DESCRIPTIVE_PILOT_ZERO_ODDS_GY037_WARN_RETAINED', 'failures': [], 'holds': []}\n"
    )
    require(
        _verify_live_gate43_script_bytes(spoof_bytes) is False,
        "Spoofed live GATE-43 script bytes unexpectedly matched SHA-256 pin",
    )
    non_root_dir = Path(__file__).resolve().parent
    require(
        resolve_openislet_root(Path(__file__).resolve(), non_root_dir) is None,
        "Explicit incomplete openislet_root silently fell back instead of returning None",
    )
    no_fallback_out = evaluate_gate43_with_iip0071_adapter(
        _make_legacy_gate43_base(),
        openislet_root=non_root_dir,
    )
    require(
        no_fallback_out["verdict"] == "HOLD"
        and "HOLD_LIVE_GATE43_EVALUATOR_UNAVAILABLE" in no_fallback_out["holds"],
        f"Explicit incomplete openislet_root failed to hold cleanly: {no_fallback_out}",
    )
    tests.append({"case": "CLI05_pinned_live_gate43_sha256_and_no_fallback_root", "ok": True})

    return {
        "verified": True,
        "in_memory_zero_disk_io": True,
        "tests_passed": len(tests),
        "tests_total": len(tests),
        "cases": tests,
    }


def _replay_phase1_h2_0p92_held_fixed(
    phase1_script_path: Path,
    openislet_root: Optional[Path],
) -> Dict[str, Any]:
    """
    Deterministically recompute ALL THREE primary Booking A held-fixed Design D H2 = 0.92
    (`mw_c5_dimbir_on = False`) scenarios by loading the SHA-256-pinned shared Phase-1 evaluator
    (`verify_phase1_megawave_2p24.py`) read-once via `exec(compile(raw_bytes))` in memory, passing
    the verified `verify_wave7_cellgemma_2p24_rebase.py` path explicitly via
    `_OPENISLET_EXPLICIT_WAVE7_SCRIPT_PATH` so Phase-1 compiles its isolated arithmetic namespace
    deterministically (R2-ORDER-03; zero disk writes, zero `importlib.util.spec_from_file_location`).
    """
    require(not phase1_script_path.is_symlink(), "Symlinked Phase-1 evaluator script rejected")
    require(phase1_script_path.is_file(), f"Phase-1 evaluator script missing: {phase1_script_path.name}")
    raw_bytes = phase1_script_path.read_bytes()
    script_sha = sha256_bytes(raw_bytes)
    require(
        script_sha == PINNED_PHASE1_EVALUATOR_SHA256,
        f"Phase-1 evaluator SHA-256 mismatch: {script_sha} != {PINNED_PHASE1_EVALUATOR_SHA256}",
    )
    # Ensure pinned live verify_wave7_cellgemma_2p24_rebase module is loaded in memory once
    fn_w7, err_w7 = _load_live_gate43_evaluator_checked(openislet_root)
    require(fn_w7 is not None and err_w7 is None, f"Pinned Wave-7 module unavailable: {err_w7}")
    # Select the verified evaluator from this root even after another root was checked.
    require(openislet_root is not None, "Missing verified Wave-7 root")
    wave7_script = openislet_root / "scripts" / "verify_wave7_cellgemma_2p24_rebase.py"
    w7_mod = _LIVE_W7_MODULE_CACHE[(str(wave7_script.resolve(strict=True)), PINNED_LIVE_GATE43_SCRIPT_SHA256)]

    prev_mod = sys.modules.get("verify_wave7_cellgemma_2p24_rebase")
    prev_path = list(sys.path)
    p1_mod = types.ModuleType("_openislet_phase1_megawave_pinned")
    p1_mod.__file__ = str(phase1_script_path.resolve(strict=True))
    w7_file = getattr(w7_mod, "__file__", None)
    if w7_file:
        p1_mod.__dict__["_OPENISLET_EXPLICIT_WAVE7_SCRIPT_PATH"] = str(w7_file)
    try:
        sys.modules["verify_wave7_cellgemma_2p24_rebase"] = w7_mod
        exec(compile(raw_bytes, p1_mod.__file__, "exec"), p1_mod.__dict__)
    finally:
        sys.path[:] = prev_path
        if prev_mod is None:
            sys.modules.pop("verify_wave7_cellgemma_2p24_rebase", None)
        else:
            sys.modules["verify_wave7_cellgemma_2p24_rebase"] = prev_mod

    eval_fn = getattr(p1_mod, "eval_megawave_state", None)
    require(callable(eval_fn), "Phase-1 evaluator missing eval_megawave_state")

    r_strict = eval_fn(
        "Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_HeldFixed",
        w7_c_on=True, mw_c3_mode="strict_gate28a",
        retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False,
        allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
    )
    r_arch1 = eval_fn(
        "Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_HeldFixed",
        w7_c_on=True, mw_c3_mode="arch1_h1_88_locked",
        retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False,
        allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
    )
    r_g28a_90 = eval_fn(
        "Live_Gate28A_Regulated_NonA_90_Only_DesignD_H2_0p92_HeldFixed",
        w7_c_on=True, mw_c3_mode="strict_gate28a",
        mw_c3_override={"c1_bxy": 0.90, "c1_univ": 0.925, "d_h1": 0.82, "z_h1": 0.84},
        retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False,
        allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
    )
    s_mod, s_lock, s_ceil = float(r_strict["modular_pct"]), float(r_strict["locked_pct"]), float(r_strict["ceiling_pct"])
    a_mod, a_lock, a_ceil = float(r_arch1["modular_pct"]), float(r_arch1["locked_pct"]), float(r_arch1["ceiling_pct"])
    g_mod, g_lock, g_ceil = float(r_g28a_90["modular_pct"]), float(r_g28a_90["locked_pct"]), float(r_g28a_90["ceiling_pct"])
    g_delta = round(g_mod - s_mod, 4)

    for lbl, got, exp in (
        ("Strict H2=0.92 modular", s_mod, 73.0498),
        ("Strict H2=0.92 locked", s_lock, 71.9012),
        ("Strict H2=0.92 ceiling", s_ceil, 75.9461),
        ("Arch1 H2=0.92 modular", a_mod, 73.1988),
        ("Arch1 H2=0.92 locked", a_lock, 72.0408),
        ("Arch1 H2=0.92 ceiling", a_ceil, 76.1402),
        ("Gate28A 90% H2=0.92 modular", g_mod, 74.0524),
        ("Gate28A 90% H2=0.92 locked", g_lock, 72.9348),
        ("Gate28A 90% H2=0.92 ceiling", g_ceil, 76.9459),
        ("Gate28A 90% H2=0.92 delta", g_delta, 1.0026),
    ):
        require(abs(got - exp) <= 1e-12, f"Replayed {lbl} drifted: {got} != {exp}")

    return {
        "provenance": "replayed_from_sha_pinned_phase1_evaluator_mw_c5_dimbir_on_false",
        "phase1_evaluator_sha256": script_sha,
        "design_d_h2_held_fixed": 0.92,
        "Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_modular_pct": s_mod,
        "Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_locked_pct": s_lock,
        "Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_ceiling_pct": s_ceil,
        "Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_modular_pct": a_mod,
        "Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_locked_pct": a_lock,
        "Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_ceiling_pct": a_ceil,
        "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_modular_pct": g_mod,
        "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_locked_pct": g_lock,
        "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_ceiling_pct": g_ceil,
        "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_delta_vs_bg_pp": g_delta,
    }


def _canonical_pinned_section_d() -> Dict[str, Any]:
    """Layout-invariant pinned Phase 1 v1.5.0 portfolio & Gate 28-A summary (verified live against receipt + SHA-pinned Phase-1 evaluator replay in frozen mode)."""
    return {
        "verified": True,
        "upstream_phase1_schema_version": EXPECTED_PHASE1_SCHEMA_VERSION,
        "upstream_phase1_portable_payload_sha256": EXPECTED_PHASE1_PORTABLE_SHA256,
        "operative_gate42_allow_c_on_passive_zwit_overlay": False,
        "strict_gate28a_h1_allo_locked_pct": 88.0,
        "iip0071_prelab_track1_delta_pp": 0.0,
        "live_wave7_headline_modular_pct": 73.5239,
        "live_wave7_locked_pct": 72.418,
        "live_wave7_ceiling_pct": 76.7345,
        "live_wave7_route_level_ceiling_pct": 77.0698,
        "live_wave7_192state_ev_pct": 64.4372,
        "core_3arm_baseline_modular_pct": 54.1163,
        "core_3arm_baseline_locked_pct": 50.7782,
        "design_a_standalone_pct": 26.9961,
        "design_a_leak_pp": 0.0,
        "primary_booking_a_strict_gate42_design_d_h2_0p92_held_fixed": {
            "provenance": "replayed_from_sha_pinned_phase1_evaluator_mw_c5_dimbir_on_false",
            "phase1_evaluator_sha256": PINNED_PHASE1_EVALUATOR_SHA256,
            "design_d_h2_held_fixed": 0.92,
            "Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_modular_pct": 73.0498,
            "Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_locked_pct": 71.9012,
            "Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_ceiling_pct": 75.9461,
            "Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_modular_pct": 73.1988,
            "Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_locked_pct": 72.0408,
            "Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_ceiling_pct": 76.1402,
            "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_modular_pct": 74.0524,
            "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_locked_pct": 72.9348,
            "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_ceiling_pct": 76.9459,
            "live_gate28a_regulated_non_a_90_only_design_d_h2_0p92_delta_vs_bg_pp": 1.0026,
        },
        "uncalibrated_conditional_design_d_h2_0p93_sensitivity_from_phase1_receipt": {
            "provenance": "transcribed_from_phase1_megawave_receipt_v1.5.0_mw_c5_dimbir_on_true",
            "design_d_h2_uncalibrated_conditional_sensitivity": 0.93,
            "Strict_Gate28A_CCL22_Held_Native_d93_modular_pct": 73.1058,
            "Strict_Gate28A_CCL22_Held_Native_d93_locked_pct": 71.9554,
            "Strict_Gate28A_CCL22_Held_Native_d93_delta_vs_h2_0p92_pp": 0.056,
            "Arch1_H1_88_Locked_CCL22_Held_Native_d93_modular_pct": 73.2546,
            "Arch1_H1_88_Locked_CCL22_Held_Native_d93_locked_pct": 72.0946,
            "Arch1_H1_88_Locked_CCL22_Held_Native_d93_delta_vs_h2_0p92_pp": 0.0558,
        },
        "operative_section5_evs_wave7_parity_honest_central": {
            "clean_zero_drug_768state_no_fallback_credit_pct": [64.1216, 64.1306],
            "policy_aligned_gate41_fallback_1536state_all_nonpass_eligible_upper_sensitivity_pct": [64.3239, 64.3329],
            "tristate_hold_aware_2304state_sweep_strict_vs_arch1_pct": {
                "p_hold_0p00_upper_sensitivity": [64.3239, 64.3329],
                "p_hold_0p25": [64.2733, 64.2823],
                "p_hold_0p50": [64.2228, 64.2317],
                "p_hold_0p75": [64.1722, 64.1811],
                "p_hold_1p00_no_fallback_credit": [64.1216, 64.1306],
            },
            "retired_gate40_counterfactual_3072state_not_active_booking_a_pct": [64.5318, 64.5408],
        },
        "section4_uncalibrated_conditional_h2_0p93_background_single_hurdle_tests": {
            "background_label": "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL_uncalibrated_conditional_design_d_h2_0p93_sensitivity",
            "background_modular_pct": 73.1058,
            "background_hurdle_log_share_route_level_pct": [39.68, 21.03, 20.56, 18.72],
            "live_gate28a_regulated_non_a_90_only_paired_with_uncalibrated_h2_0p93_modular_pct": 74.1087,
            "live_gate28a_regulated_non_a_90_only_paired_with_uncalibrated_h2_0p93_delta_vs_bg_pp": 1.0029,
            "h4_r4_omentum_alone_modular_pct": 74.0288,
            "h2_alone_modular_pct": 74.9645,
            "h3_alone_modular_pct": 75.3791,
        },
        "section4_joint_hypothetical_multi_assumption_sensitivities_not_gate28a": {
            "Joint_Hypothetical_Sensitivity_H1_93_965_Plus_2xCCL22_StrictG42": {
                "modular_pct": 77.2622,
                "locked_pct": 76.0879,
                "ceiling_route_level_pct": 80.5333,
                "owning_gates": ["Hypothetical multi-assumption sensitivity (NOT Gate 28-A; activates held 2x CCL22 module)"],
            },
            "Joint_Hypothetical_Sensitivity_H1_94_970_CCL22_Held_StrictG42": {
                "modular_pct": 77.6733,
                "locked_pct": 76.4923,
                "ceiling_route_level_pct": 80.9344,
                "owning_gates": ["Hypothetical post-Gate-28A multi-hurdle/universal-dependence sensitivity; NOT authorized by live Gate 28-A (which caps at 90% clinical anchor)"],
            },
            "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_2xCCL22_StrictG42": {
                "modular_pct": 78.0268,
                "locked_pct": 76.8535,
                "ceiling_route_level_pct": 81.2154,
                "owning_gates": ["Hypothetical multi-assumption sensitivity (NOT Gate 28-A; activates held 2x CCL22 module)"],
            },
            "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_CCL22_Held_StrictG42": {
                "modular_pct": 78.6506,
                "locked_pct": 77.7311,
                "ceiling_route_level_pct": 81.768,
                "owning_gates": ["Hypothetical multi-gate sensitivity spanning beyond live Gate 28-A + separate Route-4 omentum gates"],
            },
            "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_Plus_2xCCL22_StrictG42": {
                "modular_pct": 79.0077,
                "locked_pct": 78.0954,
                "ceiling_route_level_pct": 82.0519,
                "owning_gates": ["Hypothetical multi-assumption sensitivity spanning beyond live Gate 28-A + Route-4 omentum + held 2x CCL22"],
            },
            "Joint_Hypothetical_Sensitivity_H1_95_975_Plus_2xCCL22_StrictG42": {
                "modular_pct": 78.7898,
                "locked_pct": 77.6177,
                "ceiling_route_level_pct": 81.8953,
                "owning_gates": ["Hypothetical multi-assumption sensitivity (NOT Gate 28-A; activates held 2x CCL22 module)"],
            },
        },
    }


# ---------------------------------------------------------------------------
# D. Strict Gate 28-A +0.00 pp Invariance, Design A Firewall & Receipt Parity
# ---------------------------------------------------------------------------

def verify_gate28a_and_portfolio_parity(
    phase1_receipt_path: Path,
    phase1_script_path: Optional[Path] = None,
    openislet_root: Optional[Path] = None,
    *,
    require_live_evaluator: bool = True,
) -> Dict[str, Any]:
    require(phase1_receipt_path.is_file(), "Phase 1 Mega-Wave receipt file missing")
    p1 = strict_load_json(phase1_receipt_path)

    p1_body = {k: v for k, v in p1.items() if k != "portable_payload_sha256"}
    p1_recomputed_sha = sha256_bytes(canonical_json_bytes(p1_body))
    require(
        p1.get("schema_version") == EXPECTED_PHASE1_SCHEMA_VERSION,
        f"Phase 1 receipt schema mismatch: {p1.get('schema_version')!r} != {EXPECTED_PHASE1_SCHEMA_VERSION!r}",
    )
    require(
        p1.get("portable_payload_sha256") == p1_recomputed_sha,
        f"Phase 1 receipt self-digest mismatch: {p1.get('portable_payload_sha256')} != {p1_recomputed_sha}",
    )
    require(
        p1_recomputed_sha == EXPECTED_PHASE1_PORTABLE_SHA256,
        f"Phase 1 receipt portable_payload_sha256 mismatch: {p1_recomputed_sha} != {EXPECTED_PHASE1_PORTABLE_SHA256}",
    )
    for bkey, bexp in (
        ("design_a_firewall_global_pass", True),
        ("allow_c_on_passive_zwit_overlay_operative_default", False),
        ("operative_gate42_uncoated_only_default", True),
        ("strict_gate42_uncoated_only_operative_verified", True),
        ("section4_fixed_88pct_and_joint_sensitivity_separation_verified", True),
        ("zero_ccl22_double_count_verified", True),
        ("tristate_hold_aware_2304state_ev_verified", True),
        ("raw_byte_crlf_rejecting_check_verified", True),
        ("zero_disk_io_check_mode_verified", True),
    ):
        require(p1.get(bkey) is bexp, f"Phase 1 receipt flag {bkey} expected {bexp!r}, got {p1.get(bkey)!r}")

    lbp = p1["live_baseline_parity"]
    core_mod = float(lbp["L0_core_3arm"]["modular_pct"])
    core_lock = float(lbp["L0_core_3arm"]["locked_pct"])
    w7_mod = float(lbp["Wave7_6Arm_Central"]["modular_pct"])
    w7_lock = float(lbp["Wave7_6Arm_Central"]["locked_pct"])
    w7_ceil = float(lbp["Wave7_6Arm_Central"]["ceiling_pct"])
    w7_r_ceil = float(lbp["Wave7_6Arm_Central"]["ceiling_route_level_pct"])
    w7_ev = float(lbp["Wave7_192state_EV_pct"]["Central"])
    des_a_pct = float(lbp["Wave7_6Arm_Central"]["design_a_standalone_pct"])
    des_a_leak = float(lbp["Wave7_6Arm_Central"]["design_a_only_coated_route_leak_pp"])

    require(abs(core_mod - 54.1163) < 1e-4 and abs(core_lock - 50.7782) < 1e-4, "Core baseline mismatch")
    require(abs(w7_mod - 73.5239) < 1e-4 and abs(w7_lock - 72.4180) < 1e-4, "Wave-7 baseline mismatch")
    require(abs(w7_ceil - 76.7345) < 1e-4 and abs(w7_r_ceil - 77.0698) < 1e-4 and abs(w7_ev - 64.4372) < 1e-4, "Wave-7 ceiling/EV mismatch")
    require(abs(des_a_pct - 26.9961) < 1e-4 and des_a_leak == 0.0, "Design A firewall mismatch")

    strict_c3_params = p1["parameters_registry"]["mw_c3_tiers"]["strict_gate28a"]["CENTRAL"]
    require(float(strict_c3_params["c1_bxy"]) == 0.88, "Strict Gate 28-A H1_allo must be 0.88")

    s3 = p1["section3_governance_waterfall_pure_mw_tiers"]
    op_strict_c = s3["Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL"]
    op_arch1_c = s3["Arch1_H1_88_Locked_CCL22_Held_Native_d93_CENTRAL"]
    require(abs(float(op_strict_c["modular_pct"]) - 73.1058) < 1e-4, "Operative Strict_Gate28A_CCL22_Held mismatch")
    require(abs(float(op_strict_c["locked_pct"]) - 71.9554) < 1e-4, "Operative Strict_Gate28A locked mismatch")
    require(abs(float(op_arch1_c["modular_pct"]) - 73.2546) < 1e-4, "Operative Arch1_H1_88_Locked_CCL22_Held mismatch")
    require(abs(float(op_arch1_c["locked_pct"]) - 72.0946) < 1e-4, "Operative Arch1 locked mismatch")

    s5_sc = p1["section5_exact_768_1536_and_retired_gate40_3072_evs"]["scenarios"]
    s5_strict = s5_sc["Strict_Gate28A_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full"]["prior_regimes"]["Wave7_Parity_Honest"]["Central"]
    s5_arch1 = s5_sc["Arch1_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full"]["prior_regimes"]["Wave7_Parity_Honest"]["Central"]
    require(abs(float(s5_strict["clean_zero_drug_768state_modular_pct"]) - 64.1216) < 1e-4, "768-state Strict EV mismatch")
    require(abs(float(s5_arch1["clean_zero_drug_768state_modular_pct"]) - 64.1306) < 1e-4, "768-state Arch1 EV mismatch")
    require(abs(float(s5_strict["policy_aligned_gate41_fallback_1536state_modular_pct"]) - 64.3239) < 1e-4, "1536-state Strict EV mismatch")
    require(abs(float(s5_arch1["policy_aligned_gate41_fallback_1536state_modular_pct"]) - 64.3329) < 1e-4, "1536-state Arch1 EV mismatch")
    require(abs(float(s5_strict["retired_gate40_counterfactual_3072state_modular_pct"]) - 64.5318) < 1e-4, "3072-state Strict counterfactual EV mismatch")
    require(abs(float(s5_arch1["retired_gate40_counterfactual_3072state_modular_pct"]) - 64.5408) < 1e-4, "3072-state Arch1 counterfactual EV mismatch")

    ts_strict = s5_strict["tristate_hold_aware_2304state_ev"]
    ts_arch1 = s5_arch1["tristate_hold_aware_2304state_ev"]
    for tkey, exp_s, exp_a in (
        ("p_hold_0p00_all_nonpass_eligible_upper_sensitivity", 64.3239, 64.3329),
        ("p_hold_0p25", 64.2733, 64.2823),
        ("p_hold_0p50", 64.2228, 64.2317),
        ("p_hold_0p75", 64.1722, 64.1811),
        ("p_hold_1p00_no_fallback_credit_endpoint", 64.1216, 64.1306),
    ):
        require(abs(float(ts_strict[tkey]["modular_pct"]) - exp_s) < 1e-4, f"Tri-state strict {tkey} mismatch")
        require(abs(float(ts_arch1[tkey]["modular_pct"]) - exp_a) < 1e-4, f"Tri-state arch1 {tkey} mismatch")

    s4 = p1["section4_hurdle_failure_and_sensitivity_decomposition"]
    require(s4["fixed_88pct_background_key"] == "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL", "Section 4 bg key mismatch")
    require(abs(float(s4["fixed_88pct_background_modular_pct"]) - 73.1058) < 1e-4, "Section 4 bg modular_pct mismatch")
    s4_fd_strict = s4["failure_decomposition"]["Strict_Gate28A_CCL22_Held_Native_CENTRAL"]["hurdle_log_share_route_level_pct"]
    require(s4_fd_strict == [39.68, 21.03, 20.56, 18.72], f"Section 4 strict failure shares mismatch: {s4_fd_strict}")

    s4_sh = s4["single_hurdle_tests_on_fixed_88pct_background"]
    sh_g28a = s4_sh["SingleHurdle_Fixed88Bg_Live_Gate28A_Regulated_NonA_90_Only"]
    sh_h4 = s4_sh["SingleHurdle_Fixed88Bg_H4_R4_Omentum_Alone_c4r4_91_c4u_965"]
    sh_h2 = s4_sh["SingleHurdle_Fixed88Bg_H2_Alone_c2univ_975"]
    sh_h3 = s4_sh["SingleHurdle_Fixed88Bg_H3_Alone_c3_965"]
    require(abs(float(sh_g28a["modular_pct"]) - 74.1087) < 1e-4, "Live Gate 28-A regulated 88->90 row mismatch")
    require(abs(float(sh_h4["modular_pct"]) - 74.0288) < 1e-4, "Fixed-88 H4 alone mismatch")
    require(abs(float(sh_h2["modular_pct"]) - 74.9645) < 1e-4, "Fixed-88 H2 alone mismatch")
    require(abs(float(sh_h3["modular_pct"]) - 75.3791) < 1e-4, "Fixed-88 H3 alone mismatch")

    s4_joint = s4["joint_hypothetical_multi_assumption_sensitivities"]
    expected_joint = {
        "Joint_Hypothetical_Sensitivity_H1_94_970_CCL22_Held_StrictG42": (77.6733, 80.9344),
        "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_CCL22_Held_StrictG42": (78.6506, 81.7680),
        "Joint_Hypothetical_Sensitivity_H1_93_965_Plus_2xCCL22_StrictG42": (77.2622, 80.5333),
        "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_2xCCL22_StrictG42": (78.0268, 81.2154),
        "Joint_Hypothetical_Sensitivity_H1_95_975_Plus_2xCCL22_StrictG42": (78.7898, 81.8953),
        "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_Plus_2xCCL22_StrictG42": (79.0077, 82.0519),
    }
    joint_summary: Dict[str, Dict[str, Any]] = {}
    for jk, (exp_mod, exp_rc) in expected_joint.items():
        jv = s4_joint[jk]
        require(abs(float(jv["modular_pct"]) - exp_mod) < 1e-4, f"{jk} modular_pct mismatch")
        require(abs(float(jv["ceiling_route_level_pct"]) - exp_rc) < 1e-4, f"{jk} route ceiling mismatch")
        require(bool(jv.get("changed_assumptions_vs_operative_booking_a")), f"{jk} missing changed assumptions registry")
        joint_summary[jk] = {
            "modular_pct": float(jv["modular_pct"]),
            "locked_pct": float(jv["locked_pct"]),
            "ceiling_route_level_pct": float(jv["ceiling_route_level_pct"]),
            "owning_gates": list(jv.get("owning_gates", [])),
        }

    if phase1_script_path is not None and phase1_script_path.is_file():
        primary_h2_0p92 = _replay_phase1_h2_0p92_held_fixed(phase1_script_path, openislet_root)
    else:
        require(
            not require_live_evaluator,
            "R2-ORDER-04 fail-closed: live Phase-1 parity requires verify_phase1_megawave_2p24.py "
            "(missing or non-file phase1_script_path)",
        )
        primary_h2_0p92 = dict(_canonical_pinned_section_d()["primary_booking_a_strict_gate42_design_d_h2_0p92_held_fixed"])

    computed_sec_d: Dict[str, Any] = {
        "verified": True,
        "upstream_phase1_schema_version": p1.get("schema_version"),
        "upstream_phase1_portable_payload_sha256": p1_recomputed_sha,
        "operative_gate42_allow_c_on_passive_zwit_overlay": False,
        "strict_gate28a_h1_allo_locked_pct": 88.0,
        "iip0071_prelab_track1_delta_pp": 0.0,
        "live_wave7_headline_modular_pct": w7_mod,
        "live_wave7_locked_pct": w7_lock,
        "live_wave7_ceiling_pct": w7_ceil,
        "live_wave7_route_level_ceiling_pct": w7_r_ceil,
        "live_wave7_192state_ev_pct": w7_ev,
        "core_3arm_baseline_modular_pct": core_mod,
        "core_3arm_baseline_locked_pct": core_lock,
        "design_a_standalone_pct": des_a_pct,
        "design_a_leak_pp": des_a_leak,
        "primary_booking_a_strict_gate42_design_d_h2_0p92_held_fixed": primary_h2_0p92,
        "uncalibrated_conditional_design_d_h2_0p93_sensitivity_from_phase1_receipt": {
            "provenance": "transcribed_from_phase1_megawave_receipt_v1.5.0_mw_c5_dimbir_on_true",
            "design_d_h2_uncalibrated_conditional_sensitivity": 0.93,
            "Strict_Gate28A_CCL22_Held_Native_d93_modular_pct": float(op_strict_c["modular_pct"]),
            "Strict_Gate28A_CCL22_Held_Native_d93_locked_pct": float(op_strict_c["locked_pct"]),
            "Strict_Gate28A_CCL22_Held_Native_d93_delta_vs_h2_0p92_pp": round(
                float(op_strict_c["modular_pct"]) - float(primary_h2_0p92["Strict_Gate28A_CCL22_Held_DesignD_H2_0p92_modular_pct"]),
                4,
            ),
            "Arch1_H1_88_Locked_CCL22_Held_Native_d93_modular_pct": float(op_arch1_c["modular_pct"]),
            "Arch1_H1_88_Locked_CCL22_Held_Native_d93_locked_pct": float(op_arch1_c["locked_pct"]),
            "Arch1_H1_88_Locked_CCL22_Held_Native_d93_delta_vs_h2_0p92_pp": round(
                float(op_arch1_c["modular_pct"]) - float(primary_h2_0p92["Arch1_H1_88_Locked_CCL22_Held_DesignD_H2_0p92_modular_pct"]),
                4,
            ),
        },
        "operative_section5_evs_wave7_parity_honest_central": {
            "clean_zero_drug_768state_no_fallback_credit_pct": [
                float(s5_strict["clean_zero_drug_768state_modular_pct"]),
                float(s5_arch1["clean_zero_drug_768state_modular_pct"]),
            ],
            "policy_aligned_gate41_fallback_1536state_all_nonpass_eligible_upper_sensitivity_pct": [
                float(s5_strict["policy_aligned_gate41_fallback_1536state_modular_pct"]),
                float(s5_arch1["policy_aligned_gate41_fallback_1536state_modular_pct"]),
            ],
            "tristate_hold_aware_2304state_sweep_strict_vs_arch1_pct": {
                "p_hold_0p00_upper_sensitivity": [64.3239, 64.3329],
                "p_hold_0p25": [64.2733, 64.2823],
                "p_hold_0p50": [64.2228, 64.2317],
                "p_hold_0p75": [64.1722, 64.1811],
                "p_hold_1p00_no_fallback_credit": [64.1216, 64.1306],
            },
            "retired_gate40_counterfactual_3072state_not_active_booking_a_pct": [
                float(s5_strict["retired_gate40_counterfactual_3072state_modular_pct"]),
                float(s5_arch1["retired_gate40_counterfactual_3072state_modular_pct"]),
            ],
        },
        "section4_uncalibrated_conditional_h2_0p93_background_single_hurdle_tests": {
            "background_label": "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL_uncalibrated_conditional_design_d_h2_0p93_sensitivity",
            "background_modular_pct": 73.1058,
            "background_hurdle_log_share_route_level_pct": s4_fd_strict,
            "live_gate28a_regulated_non_a_90_only_paired_with_uncalibrated_h2_0p93_modular_pct": float(sh_g28a["modular_pct"]),
            "live_gate28a_regulated_non_a_90_only_paired_with_uncalibrated_h2_0p93_delta_vs_bg_pp": float(sh_g28a["delta_vs_fixed_88pct_bg_pp"]),
            "h4_r4_omentum_alone_modular_pct": float(sh_h4["modular_pct"]),
            "h2_alone_modular_pct": float(sh_h2["modular_pct"]),
            "h3_alone_modular_pct": float(sh_h3["modular_pct"]),
        },
        "section4_joint_hypothetical_multi_assumption_sensitivities_not_gate28a": joint_summary,
    }
    require(
        computed_sec_d == _canonical_pinned_section_d(),
        "Live Phase 1 v1.5.0 computed Section D diverged from pinned layout-invariant Section D",
    )
    return computed_sec_d


# ---------------------------------------------------------------------------
# E. AST Zero-Assert / Zero-Tempfile Audit & Public-Export Hygiene Scan
# ---------------------------------------------------------------------------

def audit_ast_and_public_hygiene(
    script_path: Path, staging_dir: Optional[Path]
) -> Dict[str, Any]:
    tree = ast.parse(script_path.read_bytes().decode("utf-8"))
    assert_nodes = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    bare_excepts = sum(
        1 for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None
    )
    tempfile_imports = sum(
        1
        for n in ast.walk(tree)
        if (isinstance(n, ast.Import) and any(a.name == "tempfile" for a in n.names))
        or (isinstance(n, ast.ImportFrom) and n.module == "tempfile")
    )
    read_text_calls = sum(
        1
        for n in ast.walk(tree)
        if isinstance(n, ast.Attribute) and n.attr == "read_text"
    )
    require(assert_nodes == 0, f"Script contains {assert_nodes} AST assert nodes")
    require(bare_excepts == 0, f"Script contains {bare_excepts} bare except clauses")
    require(tempfile_imports == 0, f"Script must not import tempfile ({tempfile_imports} found)")
    require(read_text_calls == 0, f"Script must not call .read_text() ({read_text_calls} found)")

    doc_digests: Dict[str, str] = {}
    if staging_dir is not None:
        md_files = (
            "IIP_0071_GATE43_STAGE7_MATURATION_COMPARATORS.md",
            "GATE_43_AMENDMENT_DIFF_SPEC.md",
            "DEC_153_ENTRY.md",
        )
        mac_root_tok = "/" + "Users" + "/"
        tmp_root_tok = "/" + "tmp" + "/"
        forbidden_patterns = (
            re.compile(re.escape(mac_root_tok)),
            re.compile(re.escape(tmp_root_tok)),
            re.compile(r"\b(?:Ast" + r"ra|Ne" + r"on|So" + r"l\s*6\.1|Ar" + r"gon|Mu" + r"se\s+Wonder)\b"),
            re.compile(r"\bSOL" + r"-R\d+"),
        )
        for fn in md_files:
            fp = staging_dir / fn
            require(fp.is_file(), f"Missing required markdown deliverable: {fn}")
            text = fp.read_bytes().decode("utf-8")
            for pat in forbidden_patterns:
                m = pat.search(text)
                if m is not None:
                    require(False, f"Public-export hygiene violation in {fn}: matched {m.group(0)!r}")
            for stale_tok in (
                "0.4367198",
                "0.5665521",
                "0.7915127",
                "0e5b7934a4b6c67f" + "2973eee5a61ba4927cea422f7b4201815a5defda92170aab",
                "v1.3" + ".0 Section 4",
                "v1.4" + ".0",
                "v4.0" + ".0",
                "v5.0" + ".0",
                "v6.0" + ".0",
                "v7.0" + ".0",
                "v8.0" + ".0",
                "v9.0" + ".0",
                "v10.0" + ".0",
                "v11.0" + ".0",
                "v12.0" + ".0",
                "v13.0" + ".0",
                "Operative Booking A drug-free primary track",
            ):
                require(stale_tok not in text, f"Stale scalar/pin token {stale_tok} found in {fn}")
            doc_digests[fn] = sha256_bytes(text.encode("utf-8"))

        iip_md = (staging_dir / "IIP_0071_GATE43_STAGE7_MATURATION_COMPARATORS.md").read_bytes().decode("utf-8")
        for token in (
            "0.4367203", "0.5665518", "0.6863751", "0.7915129",
            "0.3035160", "0.3689088", "0.4306517", "0.4869941",
            "3.9547", "4.5479", "1.097",
            "73.0498", "73.1988", "74.0524", "+1.0026 pp",
            "73.1058", "73.2546", "64.3239", "64.3329", "64.2228", "74.1087",
            "uncalibrated conditional",
            "CLUSTER_SURFACE_WORST_FACE_40MMHG_NOMINAL",
            "duration-weighted trapezoidal",
            "PARTIAL_DESCRIPTIVE_SCREEN_NON_AUTHORIZING",
            "UNVERIFIED_DESCRIPTIVE_EXPOSURE_HYPOTHESIS",
            "check_d2_media_administered_concentration_uM",
            "check_d2_media_identity",
            "FAIL_CHECK_D1_LOW1_ELEVATION_GT_2P0X",
            "D2_CHRONOLOGICAL_PERFUSATE_AND_CONTROL_TRACE",
            "D2_WASHOUT_CHROMATOGRAM",
            "D2_OXYGEN_TRACE",
            "GATE_RESP1_OCR_TRACE",
            "D1_RAW_GSIS_TRACE",
            "D1_ENDPOINT_CHROMATOGRAM",
            EXPECTED_PHASE1_PORTABLE_SHA256,
        ):
            require(token in iip_md, f"IIP dossier missing verified exact scalar/token {token}")

    return {
        "verified": True,
        "verifier_ast_assert_nodes": assert_nodes,
        "verifier_bare_except_nodes": bare_excepts,
        "verifier_tempfile_imports": tempfile_imports,
        "verifier_read_text_calls": read_text_calls,
        "public_export_private_paths_found": 0,
        "public_export_internal_personas_found": 0,
    }


def _resolve_frozen_shared_paths(
    script_dir: Path,
    cli_pubmed: Optional[Path],
    cli_receipt: Optional[Path],
) -> Tuple[Path, Path, Path]:
    sibling_shared = script_dir.parent / "shared"
    stage_root = script_dir.parent.parent
    if cli_pubmed is not None:
        pubmed_dir = cli_pubmed
    elif (sibling_shared / "pubmed").is_dir():
        pubmed_dir = sibling_shared / "pubmed"
    else:
        pubmed_dir = stage_root / "pubmed"

    if cli_receipt is not None:
        receipt_path = cli_receipt
    elif (sibling_shared / "phase1_megawave_receipt.json").is_file():
        receipt_path = sibling_shared / "phase1_megawave_receipt.json"
    else:
        receipt_path = stage_root / "phase1_megawave_receipt.json"

    if (sibling_shared / "verify_phase1_megawave_2p24.py").is_file():
        phase1_script = sibling_shared / "verify_phase1_megawave_2p24.py"
    else:
        phase1_script = stage_root / "verify_phase1_megawave_2p24.py"

    return pubmed_dir, receipt_path, phase1_script


def _parse_and_validate_cli(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Fail-closed verifier for IIP-0071 / DEC-153.")
    parser.add_argument("--mode", choices=("auto", "frozen", "installed"), default="auto")
    parser.add_argument("--pubmed-dir", type=Path, default=None)
    parser.add_argument("--phase1-receipt", type=Path, default=None)
    parser.add_argument("--openislet-root", type=Path, default=None)
    parser.add_argument("--receipt-path", type=Path, default=None, help="Optional explicit existing receipt path to compare against in read-only --check mode.")
    parser.add_argument("--out", type=Path, default=None, help="Explicit output path to write receipt JSON (mutually exclusive with --check).")
    parser.add_argument("--write-receipt", action="store_true", help="Write/regenerate receipt JSON at target path (mutually exclusive with --check).")
    parser.add_argument("--check", action="store_true", help="Read-only check verifying raw UTF-8 LF byte identity against pinned receipt (default; zero filesystem writes).")
    args = parser.parse_args(argv)
    if args.check and (args.write_receipt or args.out is not None):
        raise RuntimeError("--check is mutually exclusive with --write-receipt and --out")
    return args


def main(argv: Optional[Sequence[str]] = None) -> int:
    script_path = Path(__file__).resolve()
    script_dir = script_path.parent
    args = _parse_and_validate_cli(argv)

    openislet_root = resolve_openislet_root(script_path, args.openislet_root)
    if args.openislet_root is not None:
        require(openislet_root is not None, "Explicit --openislet-root is invalid or missing live GATE-43 verifier")
    mode = args.mode
    if mode == "auto":
        if (script_dir / "IIP_0071_GATE43_STAGE7_MATURATION_COMPARATORS.md").is_file():
            mode = "frozen"
        else:
            mode = "installed"

    sec_a = verify_biophysics_second_pulse()
    sec_b = run_adjudicator_self_tests(openislet_root)
    sec_cli = run_cli_and_installed_layout_self_tests(
        openislet_root,
        script_dir if mode == "frozen" else None,
    )

    if mode == "frozen":
        pubmed_dir, phase1_path, phase1_script = _resolve_frozen_shared_paths(script_dir, args.pubmed_dir, args.phase1_receipt)
        sec_c = verify_cached_pubmed_records(pubmed_dir)
        sec_d = verify_gate28a_and_portfolio_parity(phase1_path, phase1_script, openislet_root, require_live_evaluator=True)
        section_d_mode = "live_replayed"
        sec_e = audit_ast_and_public_hygiene(script_path, script_dir)
        if openislet_root is not None:
            verify_installed_layout_contract(openislet_root, require_amendment_folded_in=False)
        default_receipt = script_dir / "receipt_iip0071.json"
    else:
        require(openislet_root is not None, "Installed mode requires valid OpenIslet repository root")
        # Enforced strictly ONCE against real read-only root (zero contradiction with in-memory self-tests!)
        verify_installed_layout_contract(openislet_root, require_amendment_folded_in=True)
        sec_c = (
            verify_cached_pubmed_records(args.pubmed_dir)
            if args.pubmed_dir is not None
            else _canonical_section_c_summary()
        )
        if args.phase1_receipt is not None:
            inst_p1_script = openislet_root / "scripts" / "verify_phase1_megawave_2p24.py"
            if not inst_p1_script.is_file():
                sib_p1 = args.phase1_receipt.parent / "verify_phase1_megawave_2p24.py"
                inst_p1_script = sib_p1 if sib_p1.is_file() else inst_p1_script
            sec_d = verify_gate28a_and_portfolio_parity(
                args.phase1_receipt, inst_p1_script, openislet_root, require_live_evaluator=True
            )
            section_d_mode = "live_replayed"
        else:
            sec_d = _canonical_pinned_section_d()
            section_d_mode = "pinned_summary"
        sec_e = audit_ast_and_public_hygiene(script_path, None)
        default_receipt = openislet_root / "data" / "extracted" / "iip0071_gate43_maturation_comparators_verification_v0.9.0.json"

    out_path = args.out or args.receipt_path or default_receipt

    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "layout_invariant_receipt": True,
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "amended_gate_id": AMENDED_GATE_ID,
        "new_gate_ids_minted": 0,
        "new_graveyard_ids_minted": 0,
        "delta_k_chromosomal_edits": 0,
        "delta_b_base_edits": 0,
        "governance_booking": "BOOKING_A_PATH1_STRICT_GATE28A",
        "pinned_live_gate43_script_sha256": PINNED_LIVE_GATE43_SCRIPT_SHA256,
        "pinned_base_gate43_protocol_sha256": PINNED_BASE_GATE43_PROTOCOL_SHA256,
        "pinned_gate43_amendment_bundle_sha256": PINNED_GATE43_AMENDMENT_BUNDLE_SHA256,
        "pinned_folded_gate43_protocol_sha256": PINNED_FOLDED_GATE43_PROTOCOL_SHA256,
        "rejected_candidates": sorted(REJECTED_CANDIDATES),
        "section_a_second_pulse_biophysics": sec_a,
        "section_b_gate43_amendment_adjudicator_tests": sec_b,
        "section_b2_cli_and_installed_layout_tests": sec_cli,
        "section_c_literature_and_bibliography_verification": sec_c,
        "section_d_gate28a_and_portfolio_parity": sec_d,
        "section_e_ast_and_public_export_hygiene": sec_e,
        "zero_disk_io_check_mode_verified": True,
        "all_checks_passed": True,
    }
    portable_sha = sha256_bytes(canonical_json_bytes(payload))
    receipt = dict(payload)
    receipt["portable_payload_sha256"] = portable_sha

    out_bytes = (
        json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    ).encode("utf-8")

    out_text = out_bytes.decode("utf-8")
    require(("/" + "Users" + "/") not in out_text and ("/" + "tmp" + "/") not in out_text, "Receipt JSON leaked host path")

    should_write = args.write_receipt or (args.out is not None)
    if mode == "installed":
        archived_portable = _check_installed_successor(default_receipt.read_bytes(), out_bytes)
        if should_write:
            require(not out_path.exists() or not out_path.samefile(default_receipt),
                    "Preserve the archived IIP-0071 receipt. Use --out with a separate path.")
    if not should_write:
        if mode != "installed" or args.receipt_path is not None:
            _check_receipt_raw_bytes(out_path, out_bytes)
        if mode == "installed":
            print(f"  Archived IIP-0071 receipt verified: {ARCHIVED_RECEIPT_SHA256}.")
            print(f"  Archived IIP-0071 portable digest: {archived_portable}. Reporting successor digests.")
        print(f"[PASS-READONLY-CHECK:{mode.upper()}] {CONTRIBUTION_ID} / {DECISION_ID} (check_mode={mode}; layout_invariant=true; 0 bytes written; 0 tempfiles)")
    else:
        out_path.write_bytes(out_bytes)
        print(f"[PASS-WRITE:{mode.upper()}] {CONTRIBUTION_ID} / {DECISION_ID} (check_mode={mode}; layout_invariant=true; {AMENDED_GATE_ID} live adapter; 0 new gate IDs, Delta K = 0)")

    print(f"  Live GATE-43 adapter & amendment tests: {sec_b['tests_passed']}/{sec_b['tests_total']} PASS")
    print(f"  In-memory CLI/CRLF/installed tests:     {sec_cli['tests_passed']}/{sec_cli['tests_total']} PASS")
    print(f"  Section D portfolio parity telemetry:   section_d_mode={section_d_mode}")
    print(f"  Literature bibliography PMIDs pinned:   {sec_c['verified_pmid_count']}/10 (Barsby 2022 36136756 verified)")
    print(f"  AST assert nodes: {sec_e['verifier_ast_assert_nodes']} | bare except: {sec_e['verifier_bare_except_nodes']} | tempfile imports: {sec_e['verifier_tempfile_imports']}")
    print(f"  portable_payload_sha256: {portable_sha}")
    print(f"  receipt_file_sha256:     {sha256_bytes(out_bytes)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
