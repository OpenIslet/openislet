#!/usr/bin/env python3
"""
Standalone Fail-Closed Verifier for OpenIslet Mega-Wave IIP-0070 / DEC-152 (v1.5.0):
  - Stage-0 Assembled-Device Two-Challenge Outlet, Exact-Rational Sustained-Crossing FITC-inulin
    Tracer Gate (Paired-Record Route Caps, Zero Epsilon Slack) & Canonical Live DEC-134 Whole-Device
    Insulin Tail Delegation (IIP-0029 / Rule S8 / DEC-134)
  - Preregistered Four-Endpoint 80 um vs 100 um Passive Cluster-Size Protocol (R1/R2/R3P Only;
    Lossless Exact-Rational Physical/Dose/Geometry/OCR Bounds, Strict Fail-First Precedence Before
    Missing-Field HOLD & Descriptive Non-Displacing Default)
  - OFFGRID_GUARD_028 Lossless-Decimal / Exact-Rational Lot-Reconciled Design D 2.0%-5.0%
    Overage-Only QC Aliquot Rule, Stage-0 Clopper-Pearson Sample-Size & Continuous NI Design Screen
    (Full 598-Lot Rule S8 & Gate 0V Adjudication Belongs Exclusively to Live Owning Evaluators Post-
    Data; full_owning_rule_s8_adjudicated=False, All Authority Flags False) & Static Read-Once
    SHA-256 + AST Boundary Inspection of Live evaluate_gate0v_composite_release.py
  - Hardware Graveyard Scope Exclusions GY-038 (340 mL/min AV Shunt) & GY-039 (40 mL/min Active Loop)
    with Verified Bibliographic Metadata Parity & Explicit Model-Input Assumption Disclosures

Exact Loader Pinning & Symlink Scope:
  - Rejects a symlink at the supplied lexical openislet_root directory itself and at every relative
    path component beneath openislet_root (while permitting OS mount-prefix canonicalization on
    ancestor directories above openislet_root), verifies child_real.is_relative_to(root_real),
    reads exact bytes once, checks exact SHA-256, and executes ONLY two self-contained zero-
    transitive-repo-I/O modules (verify_wave7_cellgemma_2p24_rebase.py and
    run_layer4_tissue_and_metabolic_twin.py) via compile(raw_bytes)+exec(), while inspecting
    evaluate_gate0v_composite_release.py purely statically via ast.parse() (never executed).

Strict Duplicate-Key-Rejecting Lossless JSON Parsing:
  - Every JSON load uses an object_pairs_hook rejecting duplicate keys at every nesting level and
    rejecting NaN/Infinity; all archive/evidence loads decode decimal tokens losslessly via
    parse_float=Decimal into exact arbitrary-precision rationals (Fraction).

ZERO filesystem writes (zero tempfile imports/calls) during bare invocation or --check mode:
all self-tests, virtual evidence stores, CRLF checks, and frozen/29-row/30-row installed-layout
byte-identity parity proofs run 100% in memory.

Supports both --mode frozen (co-located staging + frozen shared Phase-1 v1.5.0 receipt verification)
and --mode installed (post-fold-in repo layout with data/protocols/phase1_megawave_receipt_v1_5_0.json
and merged 29-row or 30-row off-grid graveyard) — producing the EXACT SAME byte-for-byte pinned
receipt across frozen, 29-row installed, and 30-row installed layouts.

Zero AST assert nodes. Zero bare except handlers.
Default bare invocation is strictly read-only (--check semantics verifying raw LF-only byte-for-byte
receipt identity); pass --write-receipt to regenerate receipt_iip0070.json or --out <path>:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_iip0070_stage0_testing_harvest.py
"""

from __future__ import annotations

import argparse
import ast
import copy
import hashlib
import json
import math
import os
import re
import sys
import types
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

PRELAB_INDEPENDENT_TRUST_ROOT_PROVISIONED: bool = False

CONTRIBUTION_ID = "IIP-0070"
DECISION_ID = "DEC-152"
GUARDRAIL_NAMESPACE = "OFFGRID_GUARD_028"
EXACT_CARD_TO_GUARD: Dict[str, str] = {
    "GY-038": "OFFGRID_GUARD_028A_AV_SHUNT_340ML_MIN_PERFUSED_CARTRIDGE_ANTICOAGULATION_AND_JAMMING",
    "GY-039": "OFFGRID_GUARD_028B_THIN_WALL_1UM_40ML_MIN_ACTIVE_CIRCULATING_GRAFT_PERFUSION_SHEAR_H2",
}
EXACT_CARD_ALLOWED_STATUSES: Dict[str, frozenset[str]] = {
    "GY-038": frozenset(
        {
            "PERMANENTLY_RETIRED_340ML_MIN_AV_SHUNT_PERFUSED_CARTRIDGE_ANTICOAGULATION_AND_JAMMING",
        }
    ),
    "GY-039": frozenset(
        {
            "PERMANENTLY_BLOCKED_1UM_THIN_WALL_40ML_MIN_ACTIVE_CIRCULATING_GRAFT_AND_5050_SPLIT_COMPANION",
        }
    ),
}
EXACT_CARD_ALLOWED_EVIDENCE_BASIS: Dict[str, frozenset[str]] = {
    "GY-038": frozenset(
        {
            "direct_in_silico_hydraulics_clinical_safety_and_contract_falsification",
        }
    ),
    "GY-039": frozenset(
        {
            "direct_in_silico_mass_transfer_perfusion_hydraulics_and_portfolio_falsification",
        }
    ),
}
ALLOWED_CURATION_STATUSES = frozenset({"provisional_stage0_computational_guardrail"})
GRAVEYARD_IDS = ("GY-038", "GY-039")
SIBLING_RESERVED_IDS = ("GY-040", "OFFGRID_GUARD_029")
EXPECTED_PHASE1_SCHEMA_VERSION = "openislet_phase1_megawave_w8_w9_receipt_v1.5.0"
EXPECTED_PHASE1_PORTABLE_SHA256 = (
    "b50d6c6ff524ce9c271307979a0ffac3801aad0ba5938c9c3cfb562fe9b0e454"
)
INSTALLED_PHASE1_RECEIPT_REL = Path("data") / "protocols" / "phase1_megawave_receipt_v1_5_0.json"
VALID_DEC134_VERDICTS = frozenset(
    {
        "PASS_DEC134_WASHOUT_TAIL_GATE",
        "FAIL_DEC134_WASHOUT_TAIL_EXCEEDED",
        "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE",
        "HOLD_DEC134_INDETERMINATE_TAIL",
        "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE",
    }
)
PINNED_LIVE_OPENISLET_SCRIPT_SHA256: Dict[str, str] = {
    "scripts/verify_wave7_cellgemma_2p24_rebase.py": (
        "045ee338590a31dcde1bd7a06c47c4b6d65091c59d2d34c3a40c44ea41ff0d71"
    ),
    "scripts/run_layer4_tissue_and_metabolic_twin.py": (
        "67fa13aabc0c5af03b16bd52bc47306a0522cae7b21c13162f8d167a0a60c7f5"
    ),
    "scripts/evaluate_gate0v_composite_release.py": (
        "fd0b99c4c2c3c9008bcbaf051634fda204b409b9e53944cabed1b1f1b8742397"
    ),
}
PINNED_EXTRA_PUBMED_RECORDS: Dict[str, Dict[str, Any]] = {
    "36925691": {
        "pmid": "36925691",
        "pmcid": "PMC10013798",
        "doi": "10.1002/btm2.10444",
        "first_author": "Santandreu AG",
        "journal": "Bioeng Transl Med",
        "pubdate_year": "2023",
        "title": "Characterization of human islet function in a convection-driven intravascular bioartificial pancreas.",
        "source_provenance": "NCBI PubMed efetch XML (PMID:36925691) & PMC Open Access XML (PMC10013798)",
        "verified_claim_excerpt": (
            "The modeling showed the need for minimum in vitro and in vivo islet perifusion rates of 28 and "
            "100 nl/min/IEQ, respectively to support metabolic insulin production requirements in the iBAP. "
            "In vivo IVGTT in a non-diabetic pig: The SNM-based iBAP with 500 IEQ and a perifusion rate of "
            "100-170 nl/min/IEQ showed stable C-peptide production in the fasting period; performed with "
            "lowest islet density (2.5%) for just 90 min and with a single pig."
        ),
    },
    "21961048": {
        "pmid": "21961048",
        "pmcid": "PMC3178551",
        "doi": "10.1371/journal.pone.0024904",
        "first_author": "Sankar KS",
        "journal": "PLoS One",
        "pubdate_year": "2011",
        "title": "Culturing pancreatic islets in microfluidic flow enhances morphology of the associated endothelial cells.",
        "source_provenance": "NCBI PubMed efetch XML (PMID:21961048 / PMC3178551)",
        "verified_claim_excerpt": (
            "Culturing the islets from C57BL6 mice in this device with media flowing between 1 and 7 ml/24 hr "
            "resulted in twice the EC-density and -connected length compared to classically cultured islets. "
            "We further examined the effect of flow on beta-cells showing dampened glucose-stimulated "
            "Ca(2+)-response from cells at the periphery of the islet where fluid shear-stress is greatest."
        ),
    },
    "24056576": {
        "pmid": "24056576",
        "pmcid": None,
        "doi": "10.1039/c3lc50680k",
        "first_author": "Silva PN",
        "journal": "Lab Chip",
        "pubdate_year": "2013",
        "title": "A microfluidic device designed to induce media flow throughout pancreatic islets while limiting shear-induced damage.",
        "source_provenance": "NCBI PubMed efetch XML (PMID:24056576)",
        "verified_claim_excerpt": (
            "Holding islets stationary in media flow using a dam-wall design also resulted in reduced "
            "glucose-stimulated metabolic and Ca(2+) responses at the periphery of the tissue consistent with "
            "shear-induced damage. We have now created a device that traps islets into sequential cup-shaped "
            "nozzles. This hydrodynamic trap design limits flow velocity around the perimeter of the islet "
            "while enhancing media flow through the tissue."
        ),
    },
}
FORBIDDEN_WRONG_PMIDS = frozenset({"21966384"})
_ID_FULLMATCH_RE = re.compile(r"\A[A-Za-z0-9._-]{3,64}\Z")
_SHA256_FULLMATCH_RE = re.compile(r"\A[0-9a-f]{64}\Z")
_PLACEHOLDER_HEX_PATTERNS = ("deadbeef", "cafebabe", "12345678", "01234567", "abcdef01")
_SLASH = chr(47)
_DOT = chr(46)
FORBIDDEN_PATH_TOKENS = (
    f"{_SLASH}Users{_SLASH}",
    f"{_SLASH}home{_SLASH}",
    f"{_SLASH}tmp{_SLASH}",
    f"{_DOT}gemini",
    "C:\\Users\\",
)
_PRIVATE_AUDIT_REGEX = re.compile(
    r"(?:private_audit|phase1_megawave_verified_dossier|"
    + ("as" + "tra")
    + r"|\b(?:"
    + "|".join(["ne" + "on", "s" + "ol", "ar" + "gon", "mu" + "se"])
    + r")\b)",
    re.IGNORECASE,
)
FORBIDDEN_PUBLIC_OVERCLAIM_TOKENS = (
    "fto-clean",
    "zero-exclusive-monopoly",
)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"[IIP-0070 FAIL-CLOSED] {msg}")


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_finite_real(val: Any) -> bool:
    if isinstance(val, bool):
        return False
    if isinstance(val, Decimal):
        if not val.is_finite():
            return False
        try:
            return math.isfinite(float(val))
        except (OverflowError, ValueError, TypeError):
            return False
    if not isinstance(val, (int, float)):
        return False
    try:
        return math.isfinite(float(val))
    except (OverflowError, ValueError, TypeError):
        return False


def to_strict_decimal(val: Any) -> Optional[Decimal]:
    if isinstance(val, bool):
        return None
    if isinstance(val, Decimal):
        return val if val.is_finite() else None
    if isinstance(val, int):
        return Decimal(val)
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        try:
            d = Decimal(str(val))
            return d if d.is_finite() else None
        except InvalidOperation:
            return None
    return None


def to_exact_fraction(val: Any) -> Optional[Fraction]:
    """Convert int, exact Decimal, or finite float into a bounded arbitrary-precision exact Fraction."""
    if isinstance(val, bool):
        return None
    if isinstance(val, Fraction):
        if val.numerator.bit_length() > 4096 or val.denominator.bit_length() > 4096:
            return None
        return val
    if isinstance(val, int):
        if val.bit_length() > 4096:
            return None
        return Fraction(val)
    if isinstance(val, Decimal):
        if not val.is_finite():
            return None
        if val.is_zero():
            return Fraction(0)
        exp = val.as_tuple().exponent
        if not isinstance(exp, int) or abs(val.adjusted()) > 1000 or abs(exp) > 2000:
            return None
        return Fraction(val)
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        try:
            d = Decimal(str(val))
            if not d.is_finite():
                return None
            if d.is_zero():
                return Fraction(0)
            exp = d.as_tuple().exponent
            if not isinstance(exp, int) or abs(d.adjusted()) > 1000 or abs(exp) > 2000:
                return None
            return Fraction(d)
        except (InvalidOperation, ValueError):
            return None
    return None


def _safe_display_float(val: Fraction, ndigits: int = 6) -> Optional[float]:
    try:
        fv = float(val)
        return round(fv, ndigits) if math.isfinite(fv) else None
    except (OverflowError, ValueError):
        return None


def read_utf8_lf_only(path: Path, label: str) -> str:
    raw = path.read_bytes()
    if b"\r" in raw:
        raise RuntimeError(f"[IIP-0070 FAIL-CLOSED] CR/CRLF bytes detected in {label} ({path.name}); LF-only required")
    return raw.decode("utf-8")


def is_valid_identifier(val: Any) -> bool:
    return isinstance(val, str) and _ID_FULLMATCH_RE.match(val) is not None


def is_authentic_sha256(val: Any) -> bool:
    if not isinstance(val, str) or _SHA256_FULLMATCH_RE.match(val) is None:
        return False
    if len(set(val)) <= 2:
        return False
    for pat in _PLACEHOLDER_HEX_PATTERNS:
        if pat * 2 in val:
            return False
    return True


def strict_parse_json(raw: str, label: str) -> Any:
    def _no_dups(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise RuntimeError(f"Duplicate JSON key {k!r} in {label}")
            out[k] = v
        return out

    def _reject_const(token: str) -> Any:
        raise RuntimeError(f"Non-finite JSON constant {token!r} in {label}")

    return json.loads(raw, object_pairs_hook=_no_dups, parse_constant=_reject_const)


def strict_parse_json_decimal(raw: str, label: str) -> Any:
    """Lossless JSON parser decoding decimal tokens directly into exact Decimal (never via binary64)."""
    def _no_dups(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise RuntimeError(f"Duplicate JSON key {k!r} in {label}")
            out[k] = v
        return out

    def _reject_const(token: str) -> Any:
        raise RuntimeError(f"Non-finite JSON constant {token!r} in {label}")

    return json.loads(
        raw,
        object_pairs_hook=_no_dups,
        parse_constant=_reject_const,
        parse_float=Decimal,
        parse_int=int,
    )


def canonical_json_sha256(obj: Any) -> str:
    encoded = json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def canonical_graveyard_row_sha256(entry: Mapping[str, Any]) -> str:
    """Layout-independent canonical digest of a graveyard row shared by frozen and installed modes."""
    normalized = {str(k): entry[k] for k in sorted(entry.keys())}
    return canonical_json_sha256(normalized)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def extract_dec152_canonical_slice(text: str) -> str:
    """Extract identical normalized ## DEC-152 section across DEC_152_ENTRY.md & PROJECT-DECISIONS-LOG.md."""
    idx = text.find("## DEC-152")
    require(idx >= 0, "DEC-152 section header not found")
    nxt = text.find("\n## DEC-", idx + 10)
    dec_slice = text[idx:] if nxt < 0 else text[idx:nxt]
    return dec_slice.strip() + "\n"


def verify_raw_receipt_bytes(existing_bytes: bytes, expected_bytes: bytes, label: str = "receipt") -> str:
    """Strictly compare raw LF-only UTF-8 bytes; rejects CRLF line endings and any 1-byte tamper."""
    require(b"\r" not in existing_bytes, f"Forbidden CR/CRLF line ending detected in {label}")
    require(b"\r" not in expected_bytes, f"Serialized expected bytes contain CR in {label}")
    existing_sha = hashlib.sha256(existing_bytes).hexdigest()
    expected_sha = hashlib.sha256(expected_bytes).hexdigest()
    require(
        existing_bytes == expected_bytes and existing_sha == expected_sha,
        f"Raw byte mismatch in {label}: on-disk {existing_sha} != recomputed {expected_sha}",
    )
    return existing_sha


def resolve_openislet_root(cli_root: Optional[str]) -> Path:
    if cli_root:
        raw_p = Path(cli_root).expanduser()
        require(not raw_p.is_symlink(), f"Symlink lexical --openislet-root rejected: {raw_p.name}")
        p = raw_p.resolve(strict=True)
        require(p.is_dir(), f"OpenIslet root not found: {p.name}")
        return p
    repo_parent = Path(__file__).resolve().parents[1]
    if (repo_parent / "scripts" / "verify_wave7_cellgemma_2p24_rebase.py").is_file():
        return repo_parent
    env_root = os.environ.get("OPENISLET_ROOT")
    if env_root:
        raw_p = Path(env_root).expanduser()
        require(not raw_p.is_symlink(), f"Symlink lexical OPENISLET_ROOT rejected: {raw_p.name}")
        p = raw_p.resolve(strict=True)
        require(p.is_dir(), f"OPENISLET_ROOT not found: {p.name}")
        return p
    raw_cand = Path.home() / "Developer" / "OpenIslet"
    require(not raw_cand.is_symlink(), "Symlink default OpenIslet root rejected")
    candidate = raw_cand.resolve(strict=True)
    require(
        candidate.is_dir(),
        "OpenIslet repository directory not found via repo-relative, OPENISLET_ROOT, or default home lookup",
    )
    return candidate


def resolve_phase1_receipt_path(
    mode: str,
    staging_dir: Path,
    openislet_root: Path,
    cli_phase1: Optional[str],
) -> Path:
    """Resolve Phase-1 receipt path fail-closed without silent fallback outside the active layout."""
    if cli_phase1:
        p = Path(cli_phase1).expanduser().resolve()
        require(p.is_file(), f"Explicit --phase1-receipt not found: {p}")
        return p
    if mode == "frozen":
        frozen_shared = staging_dir.parent / "shared" / "phase1_megawave_receipt.json"
        if frozen_shared.is_file():
            return frozen_shared.resolve()
        if staging_dir.parent.name == "phase2_staging":
            ws_receipt = staging_dir.parent.parent / "phase1_megawave_receipt.json"
            if ws_receipt.is_file():
                return ws_receipt.resolve()
        raise RuntimeError(
            "Required frozen shared Phase-1 receipt not found (checked ../shared/phase1_megawave_receipt.json "
            "and workspace staging parent); supply --phase1-receipt explicitly"
        )
    installed_p1 = openislet_root / INSTALLED_PHASE1_RECEIPT_REL
    if installed_p1.is_file():
        return installed_p1.resolve()
    raise RuntimeError(
        "Installed mode requires declared data/protocols/phase1_megawave_receipt_v1_5_0.json "
        "(or explicit --phase1-receipt override)"
    )


def _check_pinned_bytes_digest(rel_path: str, raw_bytes: bytes) -> bool:
    expected = PINNED_LIVE_OPENISLET_SCRIPT_SHA256.get(rel_path)
    if expected is None:
        return False
    return hashlib.sha256(raw_bytes).hexdigest() == expected


def _read_contained_non_symlink_bytes(openislet_root: Any, rel_path: str) -> Tuple[Path, bytes]:
    """
    Read-once contained file reader.
    Exact symlink check scope: rejects a symlink at the supplied lexical openislet_root path itself
    and at every relative path component beneath openislet_root (OS mount-prefix canonicalization on
    ancestor directories above openislet_root is permitted), enforces child_real.is_relative_to(root_real),
    and reads the target regular file once.
    """
    try:
        root_lexical = Path(openislet_root).expanduser()
    except (TypeError, ValueError) as exc:
        raise RuntimeError(f"Invalid openislet_root for {rel_path}: {exc}") from exc
    require(not root_lexical.is_symlink(), f"Symlink lexical openislet_root rejected for artifact: {rel_path}")
    try:
        root_real = root_lexical.resolve(strict=True)
    except (TypeError, ValueError, OSError) as exc:
        raise RuntimeError(f"Invalid openislet_root for artifact {rel_path}: {exc}") from exc
    require(root_real.is_dir(), f"OpenIslet root is not a directory: {rel_path}")

    rel_parts = Path(rel_path).parts
    require(bool(rel_parts) and not Path(rel_path).is_absolute() and ".." not in rel_parts, f"Invalid rel_path: {rel_path}")
    cur = root_real
    for part in rel_parts:
        cur = cur / part
        require(not cur.is_symlink(), f"Symlink component rejected for OpenIslet artifact: {rel_path}")

    try:
        child_real = cur.resolve(strict=True)
    except (TypeError, ValueError, OSError) as exc:
        raise RuntimeError(f"OpenIslet artifact missing: {rel_path}: {exc}") from exc
    require(
        child_real.is_relative_to(root_real) and child_real != root_real and child_real.is_file(),
        f"OpenIslet artifact escapes root or is not a regular file: {rel_path}",
    )
    return child_real, child_real.read_bytes()


def _read_verified_pinned_openislet_bytes(openislet_root: Any, rel_path: str) -> Tuple[Path, bytes]:
    """
    Read-once, lexical-root + relative-descendant symlink-rejecting, strict-containment,
    SHA-256-verified loader for pinned live OpenIslet scripts (zero TOCTOU re-open).
    """
    expected = PINNED_LIVE_OPENISLET_SCRIPT_SHA256.get(rel_path)
    require(expected is not None, f"Unpinned OpenIslet artifact requested: {rel_path}")
    child_real, raw_bytes = _read_contained_non_symlink_bytes(openislet_root, rel_path)
    actual = hashlib.sha256(raw_bytes).hexdigest()
    require(
        actual == expected,
        f"Pinned OpenIslet SHA-256 mismatch for {rel_path}: actual={actual} != pinned={expected}",
    )
    return child_real, raw_bytes


def _exec_verified_module_bytes(module_name: str, child_real: Path, raw_bytes: bytes) -> types.ModuleType:
    """Execute exact SHA-256-verified module bytes in memory via compile()+exec() (zero TOCTOU re-open)."""
    mod = types.ModuleType(module_name)
    mod.__file__ = str(child_real)
    mod.__package__ = ""
    prev = sys.modules.get(module_name)
    sys.modules[module_name] = mod
    try:
        code_obj = compile(raw_bytes, str(child_real), "exec")
        exec(code_obj, mod.__dict__)
    except Exception:
        if prev is None:
            sys.modules.pop(module_name, None)
        else:
            sys.modules[module_name] = prev
        raise
    return mod


def load_live_wave7_module(openislet_root: Path):
    """Load self-contained zero-transitive-repo-I/O live Wave-7 module from read-once SHA-256 bytes."""
    child_real, raw_bytes = _read_verified_pinned_openislet_bytes(
        openislet_root, "scripts/verify_wave7_cellgemma_2p24_rebase.py"
    )
    return _exec_verified_module_bytes("openislet_live_wave7_readonly", child_real, raw_bytes)


_VERIFIED_DEC134_OWNER_PROVENANCE: Dict[int, Tuple[Callable[..., Dict[str, Any]], Dict[str, Any]]] = {}


def _lookup_verified_dec134_owner_provenance(fn: Any) -> Optional[Dict[str, Any]]:
    """Return a copy of the SHA-pinned provenance record ONLY for callables created by load_live_dec134_evaluator."""
    if not callable(fn):
        return None
    entry = _VERIFIED_DEC134_OWNER_PROVENANCE.get(id(fn))
    if entry is None or entry[0] is not fn:
        return None
    return dict(entry[1])


def load_live_dec134_evaluator(openislet_root: Path) -> Callable[..., Dict[str, Any]]:
    """Load self-contained zero-transitive-repo-I/O canonical live DEC-134 evaluator from SHA-256 bytes."""
    child_real, raw_bytes = _read_verified_pinned_openislet_bytes(
        openislet_root, "scripts/run_layer4_tissue_and_metabolic_twin.py"
    )
    verified_sha = hashlib.sha256(raw_bytes).hexdigest()
    require(
        verified_sha == PINNED_LIVE_OPENISLET_SCRIPT_SHA256["scripts/run_layer4_tissue_and_metabolic_twin.py"],
        "Loaded DEC-134 owner script SHA-256 mismatch",
    )
    mod = _exec_verified_module_bytes("openislet_live_layer4_dec134_readonly", child_real, raw_bytes)
    fn = getattr(mod, "evaluate_whole_device_washout_gate_dec134", None)
    require(callable(fn), "Live Layer-4 module missing evaluate_whole_device_washout_gate_dec134")
    _VERIFIED_DEC134_OWNER_PROVENANCE[id(fn)] = (
        fn,
        {
            "dec134_owner_verified": True,
            "dec134_owner_sha256": verified_sha,
            "dec134_owner_script": "scripts/run_layer4_tissue_and_metabolic_twin.py",
            "dec134_owner_entrypoint": "evaluate_whole_device_washout_gate_dec134",
            "dec134_owner_mode": "canonical_sha_pinned_owner",
        },
    )
    return fn


def inspect_pinned_composite_release_boundary(openislet_root: Path) -> Dict[str, Any]:
    """
    Static read-once SHA-256 + AST inspection of scripts/evaluate_gate0v_composite_release.py ONLY.
    NEVER executes evaluate_gate0v_composite_release.py (zero unpinned transitive file opens!).
    Statically confirms that evaluate_composite_clinical_release hardcodes
    physical_qualification_complete=False (QUALIFICATION_SCOPE_MODELED_PENDING_PHYSICAL), keeping
    all pre-lab IIP-0070 offline screens cleanly delimited and strictly non-authorizing.
    """
    comp_real, comp_bytes = _read_verified_pinned_openislet_bytes(
        openislet_root, "scripts/evaluate_gate0v_composite_release.py"
    )
    tree = ast.parse(comp_bytes.decode("utf-8"), filename=comp_real.name)

    found_scope_const = False
    found_pass_verdicts = False
    found_eval_fn = False
    found_hardcoded_false = False
    found_hardcoded_true = False
    found_modeled_scope_ref = False

    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            if (
                node.target.id == "QUALIFICATION_SCOPE_MODELED_PENDING_PHYSICAL"
                and isinstance(node.value, ast.Constant)
                and node.value.value == "CONDITIONAL_ON_MODELED_ASSUMPTIONS_PENDING_PHYSICAL_QUALIFICATION"
            ):
                found_scope_const = True
        if isinstance(node, ast.Assign):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name) and tgt.id == "CLINICAL_RELEASE_PASS_VERDICTS":
                    literals = {
                        c.value
                        for c in ast.walk(node.value)
                        if isinstance(c, ast.Constant) and isinstance(c.value, str)
                    }
                    if {
                        "PASS_COMPOSITE_CLINICAL_RELEASE",
                        "PASS_COMPOSITE_AUTOLOGOUS_CLINICAL_RELEASE",
                    }.issubset(literals):
                        found_pass_verdicts = True
        if isinstance(node, ast.FunctionDef) and node.name == "evaluate_composite_clinical_release":
            found_eval_fn = True
            for sub in ast.walk(node):
                if isinstance(sub, ast.Dict):
                    for k_node, v_node in zip(sub.keys, sub.values):
                        if isinstance(k_node, ast.Constant) and k_node.value == "physical_qualification_complete":
                            if isinstance(v_node, ast.Constant) and v_node.value is False:
                                found_hardcoded_false = True
                            elif isinstance(v_node, ast.Constant) and v_node.value is True:
                                found_hardcoded_true = True
                        if isinstance(k_node, ast.Constant) and k_node.value == "qualification_scope":
                            if isinstance(v_node, ast.Name) and v_node.id == "QUALIFICATION_SCOPE_MODELED_PENDING_PHYSICAL":
                                found_modeled_scope_ref = True

    require(
        found_scope_const
        and found_pass_verdicts
        and found_eval_fn
        and found_hardcoded_false
        and (not found_hardcoded_true)
        and found_modeled_scope_ref,
        "Static AST boundary check failed on scripts/evaluate_gate0v_composite_release.py",
    )
    return {
        "owning_gate_script": "scripts/evaluate_gate0v_composite_release.py",
        "owning_gate_sha256": PINNED_LIVE_OPENISLET_SCRIPT_SHA256["scripts/evaluate_gate0v_composite_release.py"],
        "verification_method": "STATIC_READ_ONCE_SHA256_AND_AST_ONLY_NO_TRANSITIVE_EXEC",
        "runtime_delegate_executed": False,
        "owner_physical_qualification_complete_hardcoded_false": True,
    }


def _load_evidence_store(
    evidence_store: Any,
) -> Tuple[Optional[Any], Optional[Dict[str, Any]], bool, Optional[str]]:
    """
    Unified read-only evidence store loader accepting EITHER:
      - an on-disk directory Path/str (is_virtual=False; rejects symlink lexical root & symlink manifest), OR
      - an in-memory virtual store Mapping[str, bytes] (is_virtual=True, zero disk writes).
    """
    if evidence_store is None:
        return None, None, False, "MISSING_EVIDENCE_STORE"
    if isinstance(evidence_store, Mapping):
        raw_m = evidence_store.get("store_manifest.json")
        if not isinstance(raw_m, (bytes, bytearray)):
            return None, None, True, "STORE_MANIFEST_MISSING"
        try:
            manifest = strict_parse_json_decimal(bytes(raw_m).decode("utf-8"), "virtual:store_manifest.json")
        except (UnicodeDecodeError, ValueError, RuntimeError, InvalidOperation, RecursionError):
            return None, None, True, "STORE_MANIFEST_INVALID_JSON"
        if not isinstance(manifest, dict):
            return None, None, True, "STORE_MANIFEST_NOT_OBJECT"
        return evidence_store, manifest, True, None

    try:
        store_lexical = Path(evidence_store).expanduser()
    except (TypeError, ValueError):
        return None, None, False, "INVALID_EVIDENCE_STORE_PATH"
    if store_lexical.is_symlink():
        return None, None, False, "EVIDENCE_STORE_ROOT_SYMLINK_REJECTED"
    try:
        store_path = store_lexical.resolve(strict=True)
    except (TypeError, ValueError, OSError):
        return None, None, False, "INVALID_EVIDENCE_STORE_PATH"
    if not store_path.is_dir():
        return None, None, False, "EVIDENCE_STORE_DIR_NOT_FOUND"
    mpath_raw = store_path / "store_manifest.json"
    if mpath_raw.is_symlink():
        return None, None, False, "STORE_MANIFEST_SYMLINK_REJECTED"
    try:
        mpath = mpath_raw.resolve(strict=True)
    except (TypeError, ValueError, OSError):
        return None, None, False, "STORE_MANIFEST_MISSING"
    if not mpath.is_relative_to(store_path) or not mpath.is_file():
        return None, None, False, "STORE_MANIFEST_MISSING"
    try:
        manifest = strict_parse_json_decimal(mpath.read_bytes().decode("utf-8"), "store_manifest.json")
    except (UnicodeDecodeError, ValueError, RuntimeError, InvalidOperation, RecursionError):
        return None, None, False, "STORE_MANIFEST_INVALID_JSON"
    if not isinstance(manifest, dict):
        return None, None, False, "STORE_MANIFEST_NOT_OBJECT"
    return store_path, manifest, False, None


def _resolve_store_artifact(
    store_handle: Any,
    manifest: Mapping[str, Any],
    is_virtual: bool,
    artifact_key: str,
    expected_sha256: str,
) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    """
    Resolve, SHA-256-verify, and LOSSLESSLY decode a raw JSON artifact (parse_float=Decimal)
    from either a virtual bytes map or an on-disk store.
    """
    if not is_authentic_sha256(expected_sha256):
        return None, f"INVALID_OR_PLACEHOLDER_SHA256_{artifact_key.upper()}"
    artifacts_map = manifest.get("artifacts")
    if not isinstance(artifacts_map, Mapping):
        return None, "INVALID_STORE_MANIFEST_ARTIFACTS_MAP"
    rel_entry = artifacts_map.get(expected_sha256)
    if not isinstance(rel_entry, str) or not rel_entry.strip():
        return None, f"ARTIFACT_NOT_REGISTERED_IN_STORE_{artifact_key.upper()}"
    if ".." in Path(rel_entry).parts or Path(rel_entry).is_absolute():
        return None, f"ARTIFACT_PATH_ESCAPES_STORE_{artifact_key.upper()}"

    if is_virtual:
        raw_obj = store_handle.get(rel_entry)
        if not isinstance(raw_obj, (bytes, bytearray)):
            return None, f"ARTIFACT_FILE_MISSING_{artifact_key.upper()}"
        raw_bytes = bytes(raw_obj)
    else:
        try:
            store_root = Path(store_handle).resolve(strict=True)
        except (TypeError, ValueError, OSError):
            return None, f"ARTIFACT_PATH_ESCAPES_STORE_{artifact_key.upper()}"
        cur = store_root
        for part in Path(rel_entry).parts:
            cur = cur / part
            if cur.is_symlink():
                return None, f"ARTIFACT_SYMLINK_REJECTED_{artifact_key.upper()}"
        try:
            art_path = cur.resolve(strict=True)
        except (TypeError, ValueError, OSError):
            return None, f"ARTIFACT_FILE_MISSING_{artifact_key.upper()}"
        if not art_path.is_relative_to(store_root) or not art_path.is_file():
            return None, f"ARTIFACT_PATH_ESCAPES_STORE_{artifact_key.upper()}"
        raw_bytes = art_path.read_bytes()

    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    if actual_sha != expected_sha256:
        return None, f"ARTIFACT_RAW_BYTES_SHA256_MISMATCH_{artifact_key.upper()}"
    try:
        parsed = strict_parse_json_decimal(raw_bytes.decode("utf-8"), f"store_artifact:{artifact_key}")
    except (UnicodeDecodeError, ValueError, RuntimeError, InvalidOperation, RecursionError):
        return None, f"ARTIFACT_INVALID_JSON_{artifact_key.upper()}"
    if not isinstance(parsed, dict):
        return None, f"ARTIFACT_NOT_JSON_OBJECT_{artifact_key.upper()}"
    return parsed, None


# ---------------------------------------------------------------------------
# (A) Phase-1 v1.5.0 Receipt Content-Digest & Unconditional Numeric Parity
# ---------------------------------------------------------------------------
def verify_phase1_receipt_content(
    p1_doc: Any,
    expected_w7_mod_pct: float,
    canonical_bytes_fn: Any,
) -> Dict[str, Any]:
    """Fail-closed content-digest recomputation + unconditional live_baseline_parity check."""
    require(isinstance(p1_doc, dict), "Phase-1 receipt must be a JSON object")
    require(
        p1_doc.get("schema_version") == EXPECTED_PHASE1_SCHEMA_VERSION,
        f"Phase-1 receipt schema_version mismatch: got {p1_doc.get('schema_version')!r}, expected {EXPECTED_PHASE1_SCHEMA_VERSION!r}",
    )
    declared_sha = p1_doc.get("portable_payload_sha256")
    require(
        isinstance(declared_sha, str) and len(declared_sha) == 64,
        "Phase-1 receipt missing valid 64-hex portable_payload_sha256",
    )
    required_sections = (
        "live_baseline_parity",
        "section3_governance_waterfall_pure_mw_tiers",
        "section4_hurdle_failure_and_sensitivity_decomposition",
        "section5_exact_768_1536_and_retired_gate40_3072_evs",
    )
    for sec in required_sections:
        require(
            sec in p1_doc and isinstance(p1_doc[sec], dict) and len(p1_doc[sec]) > 0,
            f"Phase-1 receipt missing substantive section {sec!r} (rejects digest-only spoof)",
        )
    for flag in (
        "design_a_firewall_global_pass",
        "zero_assert_fail_closed_verified",
        "strict_gate42_uncoated_only_operative_verified",
        "section4_fixed_88pct_and_joint_sensitivity_separation_verified",
        "tristate_hold_aware_2304state_ev_verified",
        "raw_byte_crlf_rejecting_check_verified",
        "zero_disk_io_check_mode_verified",
    ):
        require(p1_doc.get(flag) is True, f"Phase-1 required flag {flag!r} not True")

    payload_body = {k: v for k, v in p1_doc.items() if k != "portable_payload_sha256"}
    recomputed_sha = hashlib.sha256(canonical_bytes_fn(payload_body)).hexdigest()
    require(
        recomputed_sha == declared_sha,
        f"Phase-1 content digest mismatch: recomputed {recomputed_sha} != declared {declared_sha}",
    )
    require(
        recomputed_sha == EXPECTED_PHASE1_PORTABLE_SHA256,
        f"Phase-1 content digest {recomputed_sha} != pinned {EXPECTED_PHASE1_PORTABLE_SHA256}",
    )

    lb = p1_doc["live_baseline_parity"]
    w7_blk = lb.get("Wave7_6Arm_Central")
    require(isinstance(w7_blk, dict), "Phase-1 live_baseline_parity missing Wave7_6Arm_Central dict")
    w7_mod_exact = w7_blk.get("modular_exact")
    w7_lock_exact = w7_blk.get("locked_exact")
    w7_ceil_exact = w7_blk.get("ceiling_exact")
    w7_da_pct = w7_blk.get("design_a_standalone_pct")
    w7_da_leak = w7_blk.get("design_a_only_coated_route_leak_pp")
    for kname, kval in (
        ("Wave7_6Arm_Central.modular_exact", w7_mod_exact),
        ("Wave7_6Arm_Central.locked_exact", w7_lock_exact),
        ("Wave7_6Arm_Central.ceiling_exact", w7_ceil_exact),
        ("Wave7_6Arm_Central.design_a_standalone_pct", w7_da_pct),
        ("Wave7_6Arm_Central.design_a_only_coated_route_leak_pp", w7_da_leak),
    ):
        require(is_finite_real(kval), f"Phase-1 {kname} missing or non-finite")
    require(
        is_finite_real(expected_w7_mod_pct) and abs(float(w7_mod_exact) - float(expected_w7_mod_pct)) <= 1e-6,
        f"Phase-1 Wave7_6Arm_Central.modular_exact ({w7_mod_exact}) != expected ({expected_w7_mod_pct})",
    )
    require(abs(float(w7_lock_exact) - 72.41796901) <= 1e-5, "Phase-1 Wave7 locked_exact mismatch")
    require(abs(float(w7_ceil_exact) - 76.73453640) <= 1e-5, "Phase-1 Wave7 ceiling_exact mismatch")
    require(abs(float(w7_da_pct) - 26.9961) <= 1e-4, "Phase-1 Design A standalone_pct mismatch")
    require(abs(float(w7_da_leak)) <= 1e-12, "Phase-1 Design A coated leak non-zero")

    l0_blk = lb.get("L0_core_3arm")
    require(isinstance(l0_blk, dict), "Phase-1 live_baseline_parity missing L0_core_3arm dict")
    require(
        is_finite_real(l0_blk.get("modular_exact"))
        and abs(float(l0_blk["modular_exact"]) - 54.116275172928866) <= 1e-6,
        "Phase-1 L0_core_3arm.modular_exact mismatch",
    )
    require(
        is_finite_real(l0_blk.get("locked_exact"))
        and abs(float(l0_blk["locked_exact"]) - 50.7781980352321) <= 1e-6,
        "Phase-1 L0_core_3arm.locked_exact mismatch",
    )

    return {
        "phase1_schema_version": EXPECTED_PHASE1_SCHEMA_VERSION,
        "phase1_portable_payload_sha256": recomputed_sha,
        "content_digest_recomputed_verified": True,
        "unconditional_wave7_modular_exact_verified": round(float(w7_mod_exact), 8),
        "substantive_sections_verified": len(required_sections),
    }


# ---------------------------------------------------------------------------
# (B) Biophysics & Frozen Deterministic 16-Case + 3-Case Hardware Replay
# ---------------------------------------------------------------------------
def sim_si2_rule_s8_shutoff(
    l2_base: float,
    net1: float,
    net2_ratio: float,
    tau_min: float,
    t_l2: float = 15.0,
    t_h2: float = 20.0,
) -> Tuple[float, float, float]:
    """Exact first-order shutoff carryover into OpenIslet Rule S8 15-min Low2 / 20-min High2."""
    net2 = net1 * net2_ratio
    h2_base = l2_base + net2
    if tau_min <= 0.0:
        return h2_base / l2_base, l2_base, h2_base
    c_l2 = net1 * (tau_min / t_l2) * (1.0 - math.exp(-t_l2 / tau_min))
    c_h2 = net1 * math.exp(-t_l2 / tau_min) * (tau_min / t_h2) * (1.0 - math.exp(-t_h2 / tau_min))
    l2_obs = l2_base + c_l2
    h2_obs = h2_base + c_h2
    return h2_obs / l2_obs, l2_obs, h2_obs


def sim_si2_symmetric_window(
    l2: float, h1: float, h2: float, tau_tot_min: float, window_min: float
) -> float:
    """Symmetric first-order step response over a pulse window of duration window_min."""
    if tau_tot_min <= 0.0:
        return h2 / l2
    f = (tau_tot_min / window_min) * (1.0 - math.exp(-window_min / tau_tot_min))
    l2_obs = l2 + (h1 - l2) * f
    h2_obs = h2 - (h2 - l2) * f + (h1 - l2) * math.exp(-window_min / tau_tot_min) * f
    return h2_obs / l2_obs


def verify_biophysics() -> Dict[str, Any]:
    # Unlinked illustrative model parameter assumptions for the replayed low-reserve hardware-rescue
    # scenario (no frozen perifusion trace or figure-extraction coordinate from PMID:31068696 claimed;
    # PMID:31068696 is cited solely for qualitative SC-islet differentiation context).
    l1_assumed = 10.30
    h1_assumed = 49.30
    l2_base = 6.64
    h2_assumed = 13.99
    net1 = 39.00
    net2_assumed = 7.35
    target1_ratio = net2_assumed / net1
    t_l2, t_h2 = 15.0, 20.0

    target1_rule_s8: Dict[str, float] = {}
    mod050_rule_s8: Dict[str, float] = {}
    age1w3_rule_s8: Dict[str, float] = {}
    for tau in (0, 1, 2, 3, 4, 5):
        si2_t1, _, _ = sim_si2_rule_s8_shutoff(l2_base, net1, target1_ratio, float(tau), t_l2, t_h2)
        si2_m5, _, _ = sim_si2_rule_s8_shutoff(l2_base, net1, 0.500, float(tau), t_l2, t_h2)
        si2_a3, _, _ = sim_si2_rule_s8_shutoff(l2_base, net1, 0.780, float(tau), t_l2, t_h2)
        target1_rule_s8[f"tau_{tau}m"] = round(si2_t1, 4)
        mod050_rule_s8[f"tau_{tau}m"] = round(si2_m5, 4)
        age1w3_rule_s8[f"tau_{tau}m"] = round(si2_a3, 4)

    require(abs(target1_rule_s8["tau_0m"] - 2.1069) <= 0.0005, f"Unexpected target1 tau=0 SI2: {target1_rule_s8['tau_0m']}")
    require(abs(target1_rule_s8["tau_1m"] - 1.5141) <= 0.0005, f"Unexpected target1 tau=1 SI2: {target1_rule_s8['tau_1m']}")
    require(abs(target1_rule_s8["tau_3m"] - 0.9751) <= 0.0005, f"Unexpected target1 tau=3 SI2: {target1_rule_s8['tau_3m']}")
    require(abs(target1_rule_s8["tau_4m"] - 0.8438) <= 0.0005, f"Unexpected target1 tau=4 SI2: {target1_rule_s8['tau_4m']}")
    for tau in (1, 2, 3, 4, 5):
        require(target1_rule_s8[f"tau_{tau}m"] < 2.0, f"target1 unexpectedly passed SI2>=2.0 at tau={tau}m")
    require(age1w3_rule_s8["tau_4m"] >= 2.0, "High-reserve age1w3 failed to clear SI2>=2.0 at tau=4m")

    min_net2_net1_for_si2_2x: Dict[str, float] = {}
    expected_rmins = {2: 0.4367, 3: 0.5666, 4: 0.6864, 5: 0.7915}
    for tau, exp_r in expected_rmins.items():
        ftau = float(tau)
        c_l2 = net1 * (ftau / t_l2) * (1.0 - math.exp(-t_l2 / ftau))
        c_h2 = net1 * math.exp(-t_l2 / ftau) * (ftau / t_h2) * (1.0 - math.exp(-t_h2 / ftau))
        r_min = (l2_base + 2.0 * c_l2 - c_h2) / net1
        require(abs(r_min - exp_r) <= 0.0005, f"min net2/net1 mismatch at tau={tau}m: {r_min:.6f} vs {exp_r}")
        min_net2_net1_for_si2_2x[f"tau_{tau}m"] = round(r_min, 6)

    v_slot_cm3 = 0.40
    a_one_side_cm2 = 200.0
    a_total_cm2 = 400.0
    gap_um = (v_slot_cm3 / a_one_side_cm2) * 1e4
    d_h_um = 2.0 * gap_um
    h_film_min_um = d_h_um / 8.235
    h_film_max_um = d_h_um / 7.54
    require(abs(gap_um - 20.0) <= 1e-9 and abs(d_h_um - 40.0) <= 1e-9, "Slot geometry mismatch")
    require(4.85 <= h_film_min_um <= 4.87 and 5.30 <= h_film_max_um <= 5.31, "Internal fluid film range mismatch")
    require(h_film_min_um > 4.8 * 1.0, "Internal film must exceed 1.0 um claimed total budget by ~5x")

    v_ieq_cm3 = (math.pi / 6.0) * ((150.0e-4) ** 3)
    v_tissue_cm3 = 500_000.0 * v_ieq_cm3
    v_fluid_cm3 = 1.0
    v_eff_ml = v_fluid_cm3 + v_tissue_cm3
    q_ml_min = 40.0
    q_cm3_s = q_ml_min / 60.0
    d_ins = 5.0e-7

    case_specs: Sequence[Tuple[str, str, float, Optional[float], float]] = (
        ("EXCH-01", "Idealized 1.0 um wall, infinite sink", 1.0, None, 0.0),
        ("EXCH-02", "Sensitivity 3.0 um wall, infinite sink", 3.0, None, 0.0),
        ("EXCH-03", "Internal fluid film alone (5.31 um), infinite sink", 5.31, None, 0.0),
        ("EXCH-04", "Bare 10 um porous membrane + film (45 um), infinite sink", 45.0, None, 0.0),
        ("EXCH-05", "10 um membrane + mild 50 um FBR (85 um), infinite sink", 85.0, None, 0.0),
        ("EXCH-06", "10 um membrane + mod 100 um FBR (135 um), infinite sink", 135.0, None, 0.0),
        ("PERF-01", "Human subcutis low (2 mL/100g/min), unphysical 1 um wall", 1.0, 0.44, 0.0),
        ("PERF-02", "Human subcutis typical (5 mL/100g/min), unphysical 1 um wall", 1.0, 1.10, 0.0),
        ("PERF-03", "Good omentum/muscle (15 mL/100g/min), unphysical 1 um wall", 1.0, 3.30, 0.0),
        ("PERF-04", "Hyperemic omentum (30 mL/100g/min), unphysical 1 um wall", 1.0, 6.60, 0.0),
        ("PERF-05", "Coupled realistic: 45 um wall + good omentum (15 mL/100g/min)", 45.0, 3.30, 0.0),
        ("PERF-06", "Coupled realistic: 85 um FBR + typical subcutis (5 mL/100g/min)", 85.0, 1.10, 0.0),
        ("LAG-01", "Ideal 1.0 um infinite sink + 1.0 min beta-cell shutoff lag", 1.0, None, 1.0),
        ("LAG-02", "Ideal 1.0 um infinite sink + 2.0 min beta-cell shutoff lag", 1.0, None, 2.0),
        ("LAG-03", "Ideal 1.0 um infinite sink + 3.0 min beta-cell shutoff lag", 1.0, None, 3.0),
        ("LAG-04", "Ideal 1.0 um infinite sink + 4.0 min beta-cell shutoff lag", 1.0, None, 4.0),
    )

    replay_cases: Dict[str, Dict[str, Any]] = {}
    conjunctive_pass_count = 0
    perf05_tau_dev = 0.0
    for cid, desc, h_um, q_pl, tau_c in case_specs:
        ntu = (d_ins / (h_um * 1e-4)) * a_total_cm2 / q_cm3_s
        eff = 1.0 - math.exp(-ntu)
        cl_ex = q_ml_min * eff
        cl_eff = cl_ex if q_pl is None else 1.0 / (1.0 / cl_ex + 1.0 / q_pl)
        tau_dev = v_eff_ml / cl_eff
        t90_dev = tau_dev * math.log(10.0)
        if cid == "PERF-05":
            perf05_tau_dev = tau_dev
        tau_tot = tau_dev + tau_c
        si2_15m, _, _ = sim_si2_rule_s8_shutoff(l2_base, net1, target1_ratio, tau_tot, t_l2, t_h2)
        si2_30m = sim_si2_symmetric_window(6.64, 49.30, 13.99, tau_tot, 30.0)
        si2_60m = sim_si2_symmetric_window(6.64, 49.30, 13.99, tau_tot, 60.0)
        wall_ok = h_um >= h_film_min_um
        non_shunt_finite = (q_pl is not None) and (0.0 < q_pl <= 6.60)
        conj_pass = wall_ok and non_shunt_finite and (si2_15m >= 2.0) and (si2_30m >= 2.0) and (si2_60m >= 2.0)
        if conj_pass:
            conjunctive_pass_count += 1
        replay_cases[cid] = {
            "description": desc,
            "h_eff_um": h_um,
            "q_plasma_ml_min": q_pl,
            "tau_cell_min": tau_c,
            "extraction_pct": round(eff * 100.0, 2),
            "cl_eff_ml_min": round(cl_eff, 3),
            "tau_dev_min": round(tau_dev, 3),
            "t90_dev_min": round(t90_dev, 3),
            "si2_15m_rule_s8": round(si2_15m, 3),
            "si2_30m": round(si2_30m, 3),
            "si2_60m": round(si2_60m, 3),
            "wall_feasible": wall_ok,
            "finite_non_shunt_perfusion": non_shunt_finite,
            "conjunctive_pass": conj_pass,
        }

    require(conjunctive_pass_count == 0, f"Expected 0/16 conjunctive PASS on target1 replay, got {conjunctive_pass_count}")
    for cid in ("EXCH-04", "EXCH-05", "EXCH-06", "PERF-01", "PERF-02", "PERF-03", "PERF-05", "PERF-06", "LAG-01", "LAG-02", "LAG-03", "LAG-04"):
        c = replay_cases[cid]
        require(c["si2_15m_rule_s8"] < 2.0 and c["si2_30m"] < 2.0 and c["si2_60m"] < 2.0, f"{cid} unexpectedly cleared >=2.0x")
    p4 = replay_cases["PERF-04"]
    require(p4["si2_60m"] > 2.0 and p4["si2_30m"] < 2.0 and p4["si2_15m_rule_s8"] < 2.0 and (not p4["wall_feasible"]), "PERF-04 boundary check failed")

    age1w3_h2 = l2_base + net1 * 0.780
    hi_15m, _, _ = sim_si2_rule_s8_shutoff(l2_base, net1, 0.780, perf05_tau_dev, t_l2, t_h2)
    hi_30m = sim_si2_symmetric_window(l2_base, 49.30, age1w3_h2, perf05_tau_dev, 30.0)
    hi_60m = sim_si2_symmetric_window(l2_base, 49.30, age1w3_h2, perf05_tau_dev, 60.0)
    require(
        abs(round(hi_15m, 3) - 3.698) <= 0.002
        and abs(round(hi_30m, 3) - 4.210) <= 0.002
        and abs(round(hi_60m, 3) - 4.812) <= 0.002,
        f"Higher-reserve PERF-05 scope sensitivity drift: {hi_15m:.3f}, {hi_30m:.3f}, {hi_60m:.3f}",
    )

    eps = v_fluid_cm3 / v_eff_ml
    d_p_cm = 80.0e-4
    mu_cgs = 0.01
    shear_3mm = 25.0 * mu_cgs * (q_cm3_s / (v_eff_ml / 0.3)) * (1.0 - eps) / (eps * eps * d_p_cm)
    shear_1mm = 25.0 * mu_cgs * (q_cm3_s / (v_eff_ml / 0.1)) * (1.0 - eps) / (eps * eps * d_p_cm)
    require(5.45 <= shear_3mm <= 5.60, f"3mm packed-bed wall shear mismatch: {shear_3mm:.3f} dyn/cm^2")
    require(1.80 <= shear_1mm <= 1.90, f"1mm packed-bed wall shear mismatch: {shear_1mm:.3f} dyn/cm^2")

    av_flow_ml_min = 339.87
    cardiac_output_ml_min = 5000.0
    cardiac_output_share_pct = (av_flow_ml_min / cardiac_output_ml_min) * 100.0
    extrapolation_factor = 500_000.0 / 500.0
    r_out_um = 165.0
    d_out_um = 2.0 * r_out_um
    r_in_um = 75.0
    d_in_um = 2.0 * r_in_um
    gap_radial_um = r_out_um - r_in_um
    d_over_gap_80 = 80.0 / gap_radial_um
    clearance_80 = gap_radial_um - 80.0
    clearance_100 = gap_radial_um - 100.0
    clearance_150 = gap_radial_um - 150.0
    require(abs(cardiac_output_share_pct - 6.7974) <= 0.01, "AV shunt cardiac output share drift")
    require(abs(extrapolation_factor - 1000.0) <= 1e-9, "AV shunt extrapolation factor drift")
    require(abs(gap_radial_um - 90.0) <= 1e-9 and abs(d_over_gap_80 - (80.0 / 90.0)) <= 1e-12, "GY-038 annular gap drift")
    require(clearance_80 == 10.0 and clearance_100 == -10.0 and clearance_150 == -60.0, "GY-038 steric clearance drift")

    avshunt_cases = {
        "AVSHUNT-01": {
            "description": "Dialysis-grade AV shunt flow & 1,000x scale extrapolation from 500 IEQ acute pig (PMID:36925691); excluded by OpenIslet zero-AV-shunt / zero-chronic-anticoagulation charter scope",
            "av_blood_flow_ml_min": av_flow_ml_min,
            "resting_cardiac_output_ml_min": cardiac_output_ml_min,
            "cardiac_output_share_pct": round(cardiac_output_share_pct, 2),
            "scale_extrapolation_factor_vs_pmid36925691": extrapolation_factor,
            "governance_scope_basis": "OPENISLET_ZERO_AV_SHUNT_ZERO_CHRONIC_ANTICOAGULATION_CHARTER_SCOPE_DECISION",
            "clinical_charter_exclusion_category": "ARTERIOVENOUS_VASCULAR_ANASTOMOSIS_OUT_OF_SCOPE",
            "verdict": "BLOCK_PROJECT_SCOPE_CHARTER_EXCLUSION",
        },
        "AVSHUNT-02": {
            "description": "Cylindrical-annulus clearance on 80 um clusters (r_out=165 um [D_out=330 um], r_in=75 um [D_in=150 um] -> 90 um radial gap)",
            "r_out_um": r_out_um,
            "d_out_um": d_out_um,
            "r_in_um": r_in_um,
            "d_in_um": d_in_um,
            "gap_radial_um": gap_radial_um,
            "cluster_diameter_um": 80.0,
            "d_over_gap_radial": round(d_over_gap_80, 4),
            "total_radial_clearance_um": clearance_80,
            "gy028_comparison_scope": "contextual_cylindrical_packed_flow_analogy_not_annular_limit",
            "verdict": "BLOCK_HIGH_ANNULAR_CONSTRICTION_RATIO",
        },
        "AVSHUNT-03": {
            "description": "Cylindrical-annulus steric interference on 100 um and 150 um clusters in 90 um radial gap",
            "gap_radial_um": gap_radial_um,
            "clearance_100um": clearance_100,
            "clearance_150um": clearance_150,
            "verdict": "BLOCK_PHYSICALLY_IMPOSSIBLE_NEGATIVE_CLEARANCE",
        },
    }

    q_vol_max = (3.9547e-12 / 60.0) / v_ieq_cm3
    q_vol_gsis = 1.5 * q_vol_max
    d_o2_t = 2.0e-5
    alpha_o2 = 1.27e-9
    cluster_table: Dict[str, Dict[str, float]] = {}
    for d_um in (65.0, 80.0, 100.0, 150.0):
        ieq_cl = (d_um / 150.0) ** 3
        n_cl = 500_000.0 / ieq_cl
        cells_cl = 800_000_000.0 / n_cl
        r_cm = (d_um / 2.0) * 1e-4
        dp_krogh = (q_vol_max * r_cm * r_cm) / (6.0 * d_o2_t * alpha_o2)
        dp_gsis = (q_vol_gsis * r_cm * r_cm) / (6.0 * d_o2_t * alpha_o2)
        n_per_face = 750.0 / ieq_cl
        p_sq_um = (1.0 / math.sqrt(n_per_face)) * 1e4
        p_hex_um = math.sqrt(2.0 / (math.sqrt(3.0) * n_per_face)) * 1e4
        nb_60 = 0.60 * cells_cl
        lam_60 = 0.05 * nb_60
        pois_60 = (1.0 + lam_60) * math.exp(-lam_60)
        n60_int = round(nb_60)
        binom_60 = (0.95 ** n60_int) + n60_int * 0.05 * (0.95 ** (n60_int - 1))
        nb_70 = 0.70 * cells_cl
        lam_70 = 0.05 * nb_70
        pois_70 = (1.0 + lam_70) * math.exp(-lam_70)
        n70_int = round(nb_70)
        binom_70 = (0.95 ** n70_int) + n70_int * 0.05 * (0.95 ** (n70_int - 1))
        cluster_table[f"d_{int(d_um)}um"] = {
            "clusters_millions": round(n_cl / 1e6, 3),
            "cells_per_cluster": round(cells_cl, 1),
            "pitch_sq_um": round(p_sq_um, 2),
            "pitch_hex_um": round(p_hex_um, 2),
            "krogh_dp_mmhg_gate_resp1_1x": round(dp_krogh, 2),
            "p_core_1x_at_25mmhg": round(25.0 - dp_krogh, 2),
            "p_core_1x_at_40mmhg": round(40.0 - dp_krogh, 2),
            "krogh_dp_mmhg_1p5x_gsis": round(dp_gsis, 2),
            "p_core_1p5x_gsis_at_25mmhg": round(25.0 - dp_gsis, 2),
            "p_core_1p5x_gsis_at_40mmhg": round(40.0 - dp_gsis, 2),
            "hub_le_1_60_30_10_poisson_pct": round(pois_60 * 100.0, 3),
            "hub_le_1_60_30_10_binom_pct": round(binom_60 * 100.0, 3),
            "hub_le_1_70_25_5_poisson_pct": round(pois_70 * 100.0, 3),
            "hub_le_1_70_25_5_binom_pct": round(binom_70 * 100.0, 3),
        }
    require(abs(cluster_table["d_80um"]["pitch_sq_um"] - 142.22) <= 0.02, "GY-020 80um square pitch mismatch")
    require(abs(cluster_table["d_80um"]["pitch_hex_um"] - 152.83) <= 0.02, "GY-020 80um hex pitch mismatch")
    require(abs(cluster_table["d_100um"]["pitch_sq_um"] - 198.76) <= 0.02, "GY-020 100um square pitch mismatch")
    require(abs(cluster_table["d_80um"]["krogh_dp_mmhg_gate_resp1_1x"] - 3.92) <= 0.02, "80um Krogh dP mismatch")
    require(abs(cluster_table["d_100um"]["krogh_dp_mmhg_gate_resp1_1x"] - 6.12) <= 0.02, "100um Krogh dP mismatch")
    require(abs(cluster_table["d_80um"]["p_core_1p5x_gsis_at_25mmhg"] - 19.13) <= 0.02, "80um 1.5x GSIS P_core@25 mismatch")
    require(abs(cluster_table["d_100um"]["p_core_1p5x_gsis_at_25mmhg"] - 15.82) <= 0.02, "100um 1.5x GSIS P_core@25 mismatch")
    require(abs(cluster_table["d_150um"]["p_core_1p5x_gsis_at_25mmhg"] - 4.35) <= 0.02, "150um 1.5x GSIS P_core@25 mismatch")
    ratio_60_pois = cluster_table["d_65um"]["hub_le_1_60_30_10_poisson_pct"] / cluster_table["d_80um"]["hub_le_1_60_30_10_poisson_pct"]
    require(17.0 <= ratio_60_pois <= 17.6, f"Matched 60:30:10 hub-beta Poisson reduction ratio drift: {ratio_60_pois:.2f}x")
    require(cluster_table["d_80um"]["hub_le_1_70_25_5_binom_pct"] <= 0.20, "Matched 70:25:5 80um binomial dropout drift")
    pitch_held_loss_pct = (1.0 - (80.0 / 100.0) ** 3) * 100.0
    require(abs(pitch_held_loss_pct - 48.8) <= 0.05, "Pitch-held dose halving check mismatch")

    return {
        "model_input_provenance_disclosure": {
            "target1_constants_assumption_status": "UNLINKED_ILLUSTRATIVE_MODEL_PARAMETER_ASSUMPTION_NO_FROZEN_TRACE_ROW_CLAIMED",
            "target1_parameters": {
                "l1": l1_assumed,
                "h1": h1_assumed,
                "l2": l2_base,
                "h2": h2_assumed,
                "net1": net1,
                "net2": net2_assumed,
                "net2_over_net1": round(target1_ratio, 6),
            },
            "moderate_and_high_reserve_assumptions": {
                "mod050_net2_over_net1": 0.5,
                "age1w3_class_net2_over_net1": 0.78,
                "assumption_status": "UNLINKED_ILLUSTRATIVE_SENSITIVITY_ASSUMPTION",
            },
            "pmid31068696_citation_scope": "QUALITATIVE_BIOLOGICAL_CONTEXT_ONLY_NO_DIGITIZED_SOURCE_ROW_EXTRACTION_CLAIMED",
            "active_perfusion_geometry_inputs_scope": "EVALUATED_PROPOSAL_DESIGN_SPECIFICATION_INPUTS",
        },
        "target1_rule_s8_15m_si2": target1_rule_s8,
        "mod050_rule_s8_15m_si2": mod050_rule_s8,
        "age1w3_rule_s8_15m_si2": age1w3_rule_s8,
        "rule_s8_min_net2_net1_for_si2_2x": min_net2_net1_for_si2_2x,
        "hardware_falsification_replay_16_cases": {
            "claim_scope": "SCOPED_TO_16_REPLAYED_TARGET1_ANALYTIC_CASES_AND_OPENISLET_PASSIVE_CHARTER_SCOPE",
            "acceptance_rule": "CONJUNCTIVE_WALL_GE_4P857UM_AND_FINITE_NONSHUNT_PERFUSION_AND_SI2_GE_2X_ON_15M_30M_60M",
            "total_cases": len(replay_cases),
            "conjunctive_pass_count": conjunctive_pass_count,
            "exchanger_slot_gap_um": round(gap_um, 2),
            "hydraulic_diameter_um": round(d_h_um, 2),
            "internal_film_min_um_sh8p235": round(h_film_min_um, 3),
            "internal_film_max_um_sh7p54": round(h_film_max_um, 3),
            "v_eff_ml": round(v_eff_ml, 6),
            "higher_reserve_perf05_sensitivity": {
                "lot_class": "age1w3_net2_net1_0p78",
                "case_id": "PERF-05",
                "tau_dev_min": round(perf05_tau_dev, 3),
                "si2_15m_rule_s8": round(hi_15m, 3),
                "si2_30m": round(hi_30m, 3),
                "si2_60m": round(hi_60m, 3),
                "interpretation": (
                    "Illustrative higher-reserve sensitivity (same PERF-05 pump and geometry with a higher modeled "
                    "second-pulse reserve net2/net1=0.78; NOT a controlled causal contrast isolating maturation vs "
                    "pump effects). Confirms the 0/16 replay is scoped specifically to low-reserve target1, while "
                    "GY-039 remains an OpenIslet passive-device architectural charter exclusion."
                ),
            },
            "cases": replay_cases,
        },
        "packed_bed_shear_dyn_cm2": {
            "wafer_3mm": round(shear_3mm, 3),
            "pancake_1mm": round(shear_1mm, 3),
            "void_fraction": round(eps, 4),
        },
        "avshunt_replay_3_cases": avshunt_cases,
        "harvest2_cluster_comparison": cluster_table,
        "gy020_pitch_held_dose_loss_pct": round(pitch_held_loss_pct, 2),
    }


# ---------------------------------------------------------------------------
# (C) Executable Harvest 1 Tracer + DEC-134 Gate, Harvest 2 Decision Rule &
#     OFFGRID_GUARD_028 Evaluators (Zero Disk I/O, Non-Authorizing Test Mode)
# ---------------------------------------------------------------------------
HARVEST1_TRACER_ROUTE_LIMITS_FRAC: Dict[str, Dict[str, Fraction]] = {
    "R1": {"t50_max_min": Fraction(2), "t90_max_min": Fraction(5)},
    "R2": {"t50_max_min": Fraction(6, 5), "t90_max_min": Fraction(3)},
    "R3P": {"t50_max_min": Fraction(6, 5), "t90_max_min": Fraction(3)},
    "R4": {"t50_max_min": Fraction(6, 5), "t90_max_min": Fraction(3)},
}
HARVEST1_TRACER_ROUTE_LIMITS_MIN: Dict[str, Dict[str, float]] = {
    "R1": {"t50_max_min": 2.0, "t90_max_min": 5.0},
    "R2": {"t50_max_min": 1.2, "t90_max_min": 3.0},
    "R3P": {"t50_max_min": 1.2, "t90_max_min": 3.0},
    "R4": {"t50_max_min": 1.2, "t90_max_min": 3.0},
}
HARVEST1_ROUTE_CLUSTER_DIAMETER_LIMITS_FRAC: Dict[str, Tuple[Fraction, Fraction]] = {
    "R1": (Fraction(40), Fraction(100)),
    "R2": (Fraction(40), Fraction(100)),
    "R3P": (Fraction(40), Fraction(100)),
    "R4": (Fraction(40), Fraction(65)),
}

HARVEST1_ALLOWED_GEOMETRY_MODES_BY_ROUTE: Dict[str, Any] = {
    "R1": frozenset({
        "FIXED_PITCH_GY028_MOLD",
        "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH",
        "OPEN_SHEET_OR_VARIABLE_PITCH",
    }),
    "R2": frozenset({
        "FIXED_PITCH_GY028_MOLD",
        "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH",
        "OPEN_SHEET_OR_VARIABLE_PITCH",
    }),
    "R3P": frozenset({
        "FIXED_PITCH_GY028_MOLD",
        "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH",
        "OPEN_SHEET_OR_VARIABLE_PITCH",
    }),
    "R4": frozenset({
        "R4_OMENTUM_STAGGERED_BILAYER_GY034",
    }),
}

HARVEST1_PITCH_ALIAS_KEYS: Tuple[str, ...] = (
    "fixture_pitch_um",
    "pitch_um",
    "mold_pitch_um",
    "fixed_pitch_um",
    "pillar_pitch_um",
    "bilayer_pitch_um",
)

TRACER_STEP_ORIGIN_KEYS: Tuple[str, ...] = (
    "step_down_time_min",
    "valve_switch_time_min",
    "low2_onset_min",
    "step_time_min",
    "event_time_min",
    "washout_onset_min",
    "t0_min",
    "origin_time_min",
    "step_origin_min",
)


def _strip_known_origin_prefixes(kl: str, prefixes: Tuple[str, ...]) -> str:
    """Repeatedly strip known record/scope prefixes so prefixed and unprefixed aliases normalize identically."""
    stem = kl
    changed = True
    while changed:
        changed = False
        for pref in prefixes:
            if stem.startswith(pref):
                stem = stem[len(pref):]
                changed = True
    return stem


def _is_bare_step_origin_key(stem: str) -> bool:
    """Identify normalized step-down / valve-switch / washout-onset clock origin stems (zero prefix suppression)."""
    if not stem or stem == "times_min":
        return False
    if stem in TRACER_STEP_ORIGIN_KEYS or stem == "t0" or stem.endswith("_t0") or stem.endswith("_t0_min"):
        return True
    return any(
        tok in stem
        for tok in (
            "step_down",
            "valve_switch",
            "low2_onset",
            "low2_start",
            "washout_onset",
            "washout_start",
            "step_onset",
            "step_event",
            "step_time",
            "step_origin",
            "event_time",
            "origin_time",
            "onset_min",
            "onset_time",
        )
    )


def _is_tracer_step_origin_key(key: Any) -> bool:
    """Identify tracer-scoped step-down clock origin keys on top-level payload (excluding dec134_/insulin_ keys)."""
    if not isinstance(key, str):
        return False
    kl = key.lower()
    if kl.startswith(("dec134_", "insulin_")):
        return False
    return _is_bare_step_origin_key(_strip_known_origin_prefixes(kl, ("tracer_",)))


def _is_dec134_step_origin_key(key: Any, *, nested: bool) -> bool:
    """
    Identify DEC-134 insulin step-down clock origin keys using IDENTICAL prefix normalization
    for BOTH nested dec134_insulin_trace keys (prefixed OR unprefixed, zero dec134_* suppression!)
    AND top-level payload keys carrying an explicit dec134_ / insulin_ scope prefix.
    """
    if not isinstance(key, str):
        return False
    kl = key.lower()
    if not nested and not kl.startswith(("dec134_", "insulin_")):
        return False
    return _is_bare_step_origin_key(_strip_known_origin_prefixes(kl, ("dec134_", "insulin_")))


def _resolve_and_verify_tracer_step_origin(
    payload: Mapping[str, Any],
    t_vals_f: Sequence[Fraction],
) -> Tuple[Optional[Fraction], Optional[str]]:
    """
    Enforce explicit step-down event origin binding on the cell-free FITC-inulin tracer trajectory
    (strictly separate from DEC-134's exact-rational absolute-time rebase):
      - If any tracer step-event origin key ('step_down_time_min', 'tracer_step_down_time_min',
        'valve_switch_time_min', etc.) is declared on the tracer record, validate every declared
        key as a finite non-negative exact Fraction <= 10,000,000 min (rejecting null, bool,
        non-numeric, negative, overflowing, or conflicting alias values), and require the first
        tracer observation to sit AT that exact declared step-down origin (t[0] == step_origin_f;
        rejecting both left-censored t[0] > step_origin_f and misaligned pre-step t[0] < step_origin_f).
      - If no origin key is declared, strictly require the first elapsed tracer observation to
        sit AT exact t[0] == 0 (never silently re-zeroing an omitted-origin trace to t[0]).
    """
    declared_origins: List[Fraction] = []
    for okey in sorted(payload.keys(), key=str):
        if _is_tracer_step_origin_key(okey):
            ov = to_exact_fraction(payload.get(okey))
            if ov is None or ov < 0 or ov > Fraction(10_000_000):
                return None, "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
            declared_origins.append(ov)
    if declared_origins:
        step_origin_f = declared_origins[0]
        if any(ov != step_origin_f for ov in declared_origins[1:]):
            return None, "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
    else:
        step_origin_f = Fraction(0)

    if not t_vals_f or t_vals_f[0] != step_origin_f:
        return None, "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
    return step_origin_f, None


def _resolve_and_verify_dec134_step_origin(
    dtrace: Mapping[str, Any],
    payload: Mapping[str, Any],
    dt_exact: Sequence[Fraction],
) -> Tuple[Optional[Fraction], str, Optional[str]]:
    """
    Validate ANY supplied step-down / Low2 onset event clock origin across BOTH nested
    dec134_insulin_trace (unprefixed OR dec134_/insulin_-prefixed, using identical alias
    normalization with zero prefix suppression!) AND top-level payload dec134_/insulin_ aliases:
      - Whenever ANY step-event origin key is present in either location, every declared alias
        must parse as a finite non-negative exact Fraction <= 10,000,000 min, all present aliases
        must match identically, and the first insulin observation MUST cover that exact step origin
        (dt_exact[0] == step_origin_f); left-censored (dt_exact[0] > step_origin_f), untrimmed
        pre-step (dt_exact[0] < step_origin_f), or malformed/conflicting/null/bool origins emit
        HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED.
      - When no step-event origin key is supplied, retain exact-rational zero-origin rebasing on
        valid offset clocks while explicitly surfacing the narrower scope
        'sampled_tail_relative_to_first_observation_no_step_event_declared'.
    """
    declared_origins: List[Fraction] = []
    for okey in sorted(dtrace.keys(), key=str):
        if _is_dec134_step_origin_key(okey, nested=True):
            ov = to_exact_fraction(dtrace.get(okey))
            if ov is None or ov < 0 or ov > Fraction(10_000_000):
                return None, "left_censored_or_unresolved_step_origin", "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
            declared_origins.append(ov)
    for pkey in sorted(payload.keys(), key=str):
        if _is_dec134_step_origin_key(pkey, nested=False):
            ov = to_exact_fraction(payload.get(pkey))
            if ov is None or ov < 0 or ov > Fraction(10_000_000):
                return None, "left_censored_or_unresolved_step_origin", "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
            declared_origins.append(ov)

    if not declared_origins:
        return None, "sampled_tail_relative_to_first_observation_no_step_event_declared", None

    step_origin_f = declared_origins[0]
    if any(ov != step_origin_f for ov in declared_origins[1:]):
        return None, "left_censored_or_unresolved_step_origin", "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
    if not dt_exact or dt_exact[0] != step_origin_f:
        return None, "left_censored_or_unresolved_step_origin", "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
    return step_origin_f, "step_aligned_uncensored_washout", None


def _is_valid_harvest1_geometry_mode(route: str, geom_mode: Any) -> bool:
    """Strict closed-allowlist exact string match (zero leading/trailing whitespace, zero fallback)."""
    allowed = HARVEST1_ALLOWED_GEOMETRY_MODES_BY_ROUTE.get(route)
    return isinstance(geom_mode, str) and allowed is not None and geom_mode in allowed


def _extract_record_pitches(rec: Mapping[str, Any]) -> Tuple[List[Fraction], bool]:
    """Collect EVERY pitch alias/key present on a record (zero masking of null, malformed, or conflicting aliases)."""
    pitches: List[Fraction] = []
    any_invalid_or_null = False
    for k in sorted(rec.keys(), key=str):
        if not isinstance(k, str):
            continue
        if k in HARVEST1_PITCH_ALIAS_KEYS or "pitch" in k.lower():
            pf = to_exact_fraction(rec.get(k))
            if pf is None or pf <= 0 or pf > Fraction(10_000):
                any_invalid_or_null = True
            else:
                pitches.append(pf)
    return pitches, any_invalid_or_null


def _reconcile_harvest1_pitches(
    cd_frac: Fraction,
    pitches: Sequence[Fraction],
    any_invalid_or_null: bool,
) -> Optional[str]:
    """
    Fail-first pitch reconciliation across ALL tracer, insulin, inline fixture, and registry pitch sources:
      1. ANY sub-140 um pitch (e.g., 104.16 um fixed-pitch mold) alongside cluster > 65 um immediately emits
         BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028 (never masked by a second alias or null!).
      2. ANY null/malformed/out-of-range pitch OR disagreement across pitch sources immediately emits
         HOLD_HARVEST1_CONFLICTING_OR_UNRESOLVED_FIXTURE_PITCH.
    """
    if any(p < Fraction(140) for p in pitches) and cd_frac > Fraction(65):
        return "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"
    if any_invalid_or_null or len(set(pitches)) > 1:
        return "HOLD_HARVEST1_CONFLICTING_OR_UNRESOLVED_FIXTURE_PITCH"
    return None


def _collect_and_validate_fixture_records(
    container: Mapping[str, Any],
    *,
    route: str,
    fixture_id: str,
    geometry_id: str,
    geom_mode: Any,
    fixture_registry: Optional[Mapping[str, Mapping[str, Any]]] = None,
) -> Tuple[List[Fraction], bool, Optional[str]]:
    """
    Validate ALL inline fixture aliases ('fixture_spec', 'fixture') AND optional fixture_registry[fixture_id]
    without letting any source silently overwrite or mask another; return pooled pitches + any error verdict.
    """
    fixture_records: List[Any] = []
    for fkey in ("fixture_spec", "fixture"):
        if fkey in container:
            fixture_records.append(container[fkey])
    if fixture_registry is not None:
        if not isinstance(fixture_registry, Mapping) or fixture_id not in fixture_registry:
            return [], False, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"
        fixture_records.append(fixture_registry[fixture_id])

    pitches: List[Fraction] = []
    any_invalid_or_null = False
    for fspec in fixture_records:
        if not isinstance(fspec, Mapping):
            return [], False, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"
        fgm = fspec.get("geometry_mode")
        if not _is_valid_harvest1_geometry_mode(route, fgm):
            return [], False, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"
        if (
            fspec.get("fixture_id") != fixture_id
            or fspec.get("geometry_id") != geometry_id
            or fspec.get("route") != route
            or fgm != geom_mode
        ):
            return [], False, "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH"
        fp, fi = _extract_record_pitches(fspec)
        pitches.extend(fp)
        any_invalid_or_null = any_invalid_or_null or fi
    return pitches, any_invalid_or_null, None


def _check_harvest1_route_cluster_cap(
    route: str,
    geom_mode: Any,
    cd_val: Any,
    pitches: Sequence[Fraction] = (),
    any_pitch_invalid: bool = False,
) -> Tuple[Optional[Fraction], Optional[str]]:
    """
    Exact-rational route cluster-diameter boundary validator (ZERO epsilon slack):
      - Requires a valid closed-allowlist geometry_mode for the route (unresolved -> HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE)
      - R4 strictly <= 65.0 um (GY-034)
      - FIXED_PITCH_GY028_MOLD (or ANY bound pitch source < 140 um such as 104.16 um) strictly <= 65.0 um (GY-028)
      - Conflicting/null/malformed pitch aliases emit HOLD_HARVEST1_CONFLICTING_OR_UNRESOLVED_FIXTURE_PITCH
      - Route envelope [lo, hi] enforced exactly on BOTH tracer and paired insulin records BEFORE display conversion.
    """
    cd_f = to_exact_fraction(cd_val)
    if cd_f is None or cd_f <= 0:
        return None, "MISSING_OR_INVALID"
    if not _is_valid_harvest1_geometry_mode(route, geom_mode):
        return cd_f, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"
    lo_cd, hi_cd = HARVEST1_ROUTE_CLUSTER_DIAMETER_LIMITS_FRAC[route]
    if route == "R4" and cd_f > Fraction(65):
        return cd_f, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY034"
    if geom_mode == "FIXED_PITCH_GY028_MOLD" and cd_f > Fraction(65):
        return cd_f, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"
    pitch_err = _reconcile_harvest1_pitches(cd_f, pitches, any_pitch_invalid)
    if pitch_err is not None:
        return cd_f, pitch_err
    if not (lo_cd <= cd_f <= hi_cd):
        return cd_f, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION"
    return cd_f, None


def _interp_first_crossing(dt_arr: Sequence[float], s_arr: Sequence[float], target_s: float) -> Optional[float]:
    if s_arr[0] <= target_s:
        return 0.0
    for i in range(len(s_arr) - 1):
        s0, s1 = s_arr[i], s_arr[i + 1]
        if s0 >= target_s >= s1 and s0 > s1:
            frac = (s0 - target_s) / (s0 - s1)
            return dt_arr[i] + frac * (dt_arr[i + 1] - dt_arr[i])
    return None


def _interp_first_crossing_exact(
    dt_arr: Sequence[Fraction], s_arr: Sequence[Fraction], target_s: Fraction
) -> Optional[Fraction]:
    if s_arr[0] <= target_s:
        return Fraction(0)
    for i in range(len(s_arr) - 1):
        s0, s1 = s_arr[i], s_arr[i + 1]
        if s0 >= target_s >= s1 and s0 > s1:
            return dt_arr[i] + (s0 - target_s) * (dt_arr[i + 1] - dt_arr[i]) / (s0 - s1)
    return None


def _validate_sustained_washout_crossings_exact(
    dt_arr: Sequence[Fraction], s_arr: Sequence[Fraction]
) -> Tuple[Optional[Fraction], Optional[Fraction], Optional[str]]:
    """
    Compute exact-rational t50 and t90 crossings and enforce STRICT ZERO-SLACK sustained crossing:
      - No subsequent point strictly after t50 may rebound > 0.50 (exact Fraction(1, 2)),
      - No subsequent point strictly after t90 may rebound > 0.10 (exact Fraction(1, 10)).
    """
    t50 = _interp_first_crossing_exact(dt_arr, s_arr, Fraction(1, 2))
    t90 = _interp_first_crossing_exact(dt_arr, s_arr, Fraction(1, 10))
    span_min = dt_arr[-1]
    if t50 is None or t90 is None or t50 <= 0 or t90 <= t50 or t90 > span_min:
        return None, None, "HOLD_TRACE_CENSORED_OR_INCONSISTENT"
    for t_el, s_el in zip(dt_arr, s_arr):
        if t_el > t50 and s_el > Fraction(1, 2):
            return t50, t90, "HOLD_TRACER_NON_SUSTAINED_REBOUND"
        if t_el > t90 and s_el > Fraction(1, 10):
            return t50, t90, "HOLD_TRACER_NON_SUSTAINED_REBOUND"
    return t50, t90, None


def _interp_first_crossing_exact(
    dt_frac: Sequence[Fraction],
    s_frac: Sequence[Fraction],
    target: Fraction,
) -> Optional[Fraction]:
    """Exact arbitrary-precision rational piecewise-linear first crossing (R2-MODEL-09)."""
    if not dt_frac or len(dt_frac) != len(s_frac):
        return None
    if s_frac[0] <= target:
        return Fraction(0)
    for i in range(len(s_frac) - 1):
        s0, s1 = s_frac[i], s_frac[i + 1]
        if s0 >= target >= s1 and s0 > s1:
            return dt_frac[i] + (s0 - target) * (dt_frac[i + 1] - dt_frac[i]) / (s0 - s1)
    return None


def _compute_monotone_washout_bounds_exact(
    dt_frac: Sequence[Fraction],
    s_frac: Sequence[Fraction],
) -> Dict[str, Any]:
    """Compute exact data-supported bounds across all non-increasing survival curves through (dt_frac, s_frac) (R2-MODEL-02)."""
    area_lb = Fraction(0)
    area_ub = Fraction(0)
    for i in range(len(dt_frac) - 1):
        width = dt_frac[i + 1] - dt_frac[i]
        area_lb += width * s_frac[i + 1]
        area_ub += width * s_frac[i]

    def _crossing_interval(target: Fraction) -> Tuple[Optional[Fraction], Optional[Fraction]]:
        if s_frac[0] <= target:
            return Fraction(0), Fraction(0)
        for i in range(len(s_frac) - 1):
            if s_frac[i] > target >= s_frac[i + 1]:
                return dt_frac[i], dt_frac[i + 1]
            if s_frac[i] == target:
                return dt_frac[i], dt_frac[i]
        return None, None

    t50_lb, t50_ub = _crossing_interval(Fraction(1, 2))
    t90_lb, t90_ub = _crossing_interval(Fraction(1, 10))
    straddles = bool(
        (t50_lb is not None and t50_ub is not None and t50_lb <= Fraction(9, 2) < t50_ub)
        or (t90_lb is not None and t90_ub is not None and t90_lb <= Fraction(11) < t90_ub)
        or (area_lb <= Fraction(11, 2) < area_ub)
    )
    return {
        "t50_monotone_interval_min": [round(float(t50_lb), 6), round(float(t50_ub), 6)] if t50_lb is not None and t50_ub is not None else None,
        "t90_monotone_interval_min": [round(float(t90_lb), 6), round(float(t90_ub), 6)] if t90_lb is not None and t90_ub is not None else None,
        "observed_integral_monotone_interval_min": [round(float(area_lb), 6), round(float(area_ub), 6)],
        "monotone_interval_straddles_threshold": straddles,
    }


def _check_washout_sampling_cadence_exact(dt_rel_frac: Sequence[Fraction]) -> bool:
    """Enforce sampling cadence floor: <= 0.5 min for t < 5.0 min and <= 1.0 min for t >= 5.0 min (R2-MODEL-02)."""
    for i in range(len(dt_rel_frac) - 1):
        step_f = dt_rel_frac[i + 1] - dt_rel_frac[i]
        if dt_rel_frac[i] < Fraction(5) and step_f > Fraction(1, 2):
            return False
        if dt_rel_frac[i] >= Fraction(5) and step_f > Fraction(1):
            return False
    return True


def _canonical_dec134_parity_reference(
    times_min: Sequence[Any],
    remaining_fraction: Sequence[Any],
    *,
    mass_recovery_fraction: Optional[Any] = None,
    enforce_sampling_cadence: bool = True,
) -> Dict[str, Any]:
    """
    STRICTLY NON-AUTHORIZING internal numerical parity reference mirroring OpenIslet live
    evaluate_whole_device_washout_gate_dec134. Evaluates zero-origin rebase, sampling cadence
    (R2-MODEL-02), and inclusive crossing/area thresholds in exact Fraction arithmetic (R2-MODEL-09)
    so binary64 conversion never flips inclusive boundaries. NEVER substituted as a fallback owner
    to grant PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING!
    """
    if len(times_min) < 2 or len(times_min) != len(remaining_fraction):
        return {"decision_id": "DEC-134", "verdict": "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE", "passes_gate": False}
    t_frac_raw = [to_exact_fraction(x) for x in times_min]
    s_frac_raw = [to_exact_fraction(x) for x in remaining_fraction]
    if any(x is None for x in t_frac_raw) or any(x is None for x in s_frac_raw):
        return {"decision_id": "DEC-134", "verdict": "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE", "passes_gate": False}
    t_frac = [x for x in t_frac_raw if x is not None]
    s_frac = [x for x in s_frac_raw if x is not None]
    if any(t_frac[i + 1] <= t_frac[i] for i in range(len(t_frac) - 1)):
        return {"decision_id": "DEC-134", "verdict": "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE", "passes_gate": False}
    t0_frac = t_frac[0]
    dt_rel_frac = [t - t0_frac for t in t_frac]
    rec_frac = to_exact_fraction(mass_recovery_fraction)
    if (
        t0_frac < 0
        or t0_frac > Fraction(10_000_000)
        or dt_rel_frac[-1] < Fraction(15)
        or dt_rel_frac[-1] > Fraction(10_000)
        or any(not (Fraction(0) <= sv <= Fraction(23, 20)) for sv in s_frac)
        or not (Fraction(9, 10) <= s_frac[0] <= Fraction(11, 10))
        or any(a < b for a, b in zip(s_frac, s_frac[1:]))
        or any(v > 0 and float(v) == 0 for v in s_frac)
        or s_frac[-1] > Fraction(1, 10)
        or rec_frac is None
        or not (Fraction(4, 5) <= rec_frac <= Fraction(6, 5))
    ):
        return {"decision_id": "DEC-134", "verdict": "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE", "passes_gate": False}
    if enforce_sampling_cadence and not _check_washout_sampling_cadence_exact(dt_rel_frac):
        return {
            "decision_id": "DEC-134",
            "verdict": "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE",
            "passes_gate": False,
            "estimation_basis": "PIECEWISE_LINEAR_INTERPOLATED_ESTIMATE",
            "monotone_bounds": _compute_monotone_washout_bounds_exact(dt_rel_frac, s_frac),
        }
    s_arr = [float(x) for x in s_frac]
    t50_frac = _interp_first_crossing_exact(dt_rel_frac, s_frac, Fraction(1, 2))
    t90_frac = _interp_first_crossing_exact(dt_rel_frac, s_frac, Fraction(1, 10))
    # DEC-166 + R2-MODEL-09: Exact piecewise-linear trapezoidal area in Fraction arithmetic.
    observed_frac = Fraction(0)
    for a, b, x, y in zip(dt_rel_frac, dt_rel_frac[1:], s_frac, s_frac[1:]):
        observed_frac += (b - a) * (x + y) * Fraction(1, 2)
    observed = float(observed_frac)
    t50 = float(t50_frac) if t50_frac is not None else None
    t90 = float(t90_frac) if t90_frac is not None else None
    bounded = s_frac[-1] == 0
    if (
        t50_frac is None
        or t50_frac > Fraction(9, 2)
        or observed_frac > Fraction(11, 2)
        or t90_frac is None
        or t90_frac > Fraction(11)
    ):
        verdict = "FAIL_DEC134_WASHOUT_TAIL_EXCEEDED"
    elif not bounded:
        verdict = "HOLD_DEC134_INDETERMINATE_TAIL"
    else:
        verdict = "PASS_DEC134_WASHOUT_TAIL_GATE"
    return {
        "decision_id": "DEC-134",
        "verdict": verdict,
        "passes_gate": verdict == "PASS_DEC134_WASHOUT_TAIL_GATE",
        "estimation_basis": "PIECEWISE_LINEAR_INTERPOLATED_ESTIMATE",
        "monotone_bounds": _compute_monotone_washout_bounds_exact(dt_rel_frac, s_frac),
        "t50_min": round(t50, 6) if t50 is not None else None,
        "observed_integral_min": observed,
        "residual_fraction": s_arr[-1],
        "tail_area_upper_bound_min": 0.0 if bounded else None,
        "tail_basis": "ZERO_AT_REPORTED_RESOLUTION" if bounded else "UNBOUNDED_POSITIVE_RESIDUAL",
        "mean_transit_min": round(observed, 6) if bounded else None,
        "t90_min": round(t90, 6) if t90 is not None else None,
    }


def _validate_dec134_delegate_result(
    dec_res: Any,
    ref_dec: Mapping[str, Any],
) -> Tuple[Optional[str], Optional[Tuple[str, float, Optional[float], float]]]:
    """
    Validate DEC-134 owner return schema and cross-check unrounded verdict + 6-decimal display metrics
    against _canonical_dec134_parity_reference (NEVER re-thresholding rounded display strings, and
    checking isinstance(..., str) before set membership so list/dict verdicts never raise TypeError).
    """
    raw_dec_verdict = dec_res.get("verdict") if isinstance(dec_res, Mapping) else None
    if (
        not isinstance(dec_res, Mapping)
        or dec_res.get("decision_id") != "DEC-134"
        or not isinstance(raw_dec_verdict, str)
        or raw_dec_verdict not in VALID_DEC134_VERDICTS
        or not isinstance(dec_res.get("passes_gate"), bool)
    ):
        return "HOLD_MALFORMED_DEC134_DELEGATE", None

    dec_verdict = raw_dec_verdict
    dec_passes = dec_res["passes_gate"]
    if dec_passes != (dec_verdict == "PASS_DEC134_WASHOUT_TAIL_GATE"):
        return "HOLD_MALFORMED_DEC134_DELEGATE", None
    if ref_dec["verdict"] == "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE":
        if dec_verdict != "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE":
            return "HOLD_MALFORMED_DEC134_DELEGATE", None
        return "HOLD_INVALID_DEC134_INSULIN_TRACE", None
    if dec_verdict == "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE":
        return "HOLD_MALFORMED_DEC134_DELEGATE", None

    dt50 = dec_res.get("t50_min")
    dmean = dec_res.get("mean_transit_min")
    dt90 = dec_res.get("t90_min")
    if (
        dec_verdict != ref_dec["verdict"]
        or dec_passes != ref_dec["passes_gate"]
        or not is_finite_real(dt50)
        or not is_finite_real(dt90)
        or float(dt50) <= 0.0
        or float(dt90) <= float(dt50)
        or ref_dec.get("t50_min") is None
        or ref_dec.get("t90_min") is None
        or abs(float(dt50) - float(ref_dec["t50_min"])) > 1e-4
        or abs(float(dt90) - float(ref_dec["t90_min"])) > 1e-4
        or not is_finite_real(dec_res.get("observed_integral_min"))
        or abs(float(dec_res["observed_integral_min"]) - float(ref_dec["observed_integral_min"])) > 1e-9
        or not is_finite_real(dec_res.get("residual_fraction"))
        or abs(float(dec_res["residual_fraction"]) - float(ref_dec["residual_fraction"])) > 1e-9
        or any(key not in dec_res or dec_res[key] != ref_dec[key] for key in (
            "tail_area_upper_bound_min", "tail_basis"
        ))
    ):
        return "HOLD_MALFORMED_DEC134_DELEGATE", None
    if ref_dec["mean_transit_min"] is None:
        if "mean_transit_min" not in dec_res or dmean is not None or dec_passes:
            return "HOLD_MALFORMED_DEC134_DELEGATE", None
        return None, (dec_verdict, float(dt50), None, float(dt90))
    if (not is_finite_real(dmean) or float(dmean) <= 0.0
            or abs(float(dmean) - float(ref_dec["mean_transit_min"])) > 1e-4):
        return "HOLD_MALFORMED_DEC134_DELEGATE", None
    return None, (dec_verdict, float(dt50), float(dmean), float(dt90))


def evaluate_harvest1_tracer_and_outlet_gate(
    payload: Any,
    *,
    dec134_evaluator: Optional[Callable[..., Dict[str, Any]]] = None,
    fixture_registry: Optional[Mapping[str, Mapping[str, Any]]] = None,
) -> Dict[str, Any]:
    """
    Fail-closed Harvest 1 cell-free FITC-inulin tracer washout screen + canonical live DEC-134
    whole-device insulin secretion tail delegation (STRICTLY NON-AUTHORIZING PRE-LAB SCREEN):
      - Enforces exact geometry_id, fixture_id, lot_id, route, mandatory closed-allowlist geometry_mode,
        reconciled fixture pitch aliases, and exact-rational cluster_diameter_um binding across BOTH
        tracer and supplied insulin records BEFORE adjudication.
      - Validates all physical domains in exact Fraction BEFORE any float()/round() display conversion.
      - Rejects ANY negative raw tracer concentration immediately (FAIL_NEGATIVE_TRACER_VALUE),
        non-sustained t50/t90 rebounds (>50% after t50 or >10% after t90 -> HOLD_TRACER_NON_SUSTAINED_REBOUND),
        and any non-monotonic/under-sampled/censored/inconsistent trace with HOLD.
      - Strictly separates tracer-only runs (combined_gate_passed=False) from combined tracer +
        owning DEC-134 runs; REQUIRES a loader-verified SHA-pinned DEC-134 owner produced by
        load_live_dec134_evaluator(...) for any combined PASS (absent, non-callable, unverified, or
        raising owners return typed HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED with
        combined_gate_passed=False and dec134_owner_verified=False — NEVER falling back to local parity
        reference for combined PASS!), and ALWAYS keeps route_retirement_authorized=False and
        clinical_release_authorized=False.
    """
    base_hold = {
        "passed": False,
        "tracer_screen_passed": False,
        "combined_gate_passed": False,
        "dec134_insulin_tail_checked": False,
        "dec134_owner_verified": False,
        "dec134_owner_mode": "none",
        "route_retirement_authorized": False,
        "clinical_release_authorized": False,
        "release_authorizing": False,
        "pre_lab_offline_screening_only": True,
        "independent_trust_root_provisioned": PRELAB_INDEPENDENT_TRUST_ROOT_PROVISIONED,
        "authority_scope": "STAGE0_BENCH_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING",
    }
    if not isinstance(payload, Mapping):
        return {**base_hold, "verdict": "HOLD_INVALID_PAYLOAD_TYPE"}
    route = payload.get("route")
    if not isinstance(route, str) or route not in HARVEST1_TRACER_ROUTE_LIMITS_MIN:
        return {**base_hold, "verdict": "HOLD_INVALID_OR_UNREGISTERED_ROUTE"}
    if "route_id" in payload and payload["route_id"] is not None and payload["route_id"] != route:
        return {**base_hold, "verdict": "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH", "route": route}

    geometry_id = payload.get("geometry_id")
    fixture_id = payload.get("fixture_id")
    lot_id = payload.get("lot_id")
    cluster_diam = payload.get("cluster_diameter_um")
    geom_mode = payload.get("geometry_mode")
    cd_frac_raw = to_exact_fraction(cluster_diam)
    if (
        not is_valid_identifier(geometry_id)
        or not is_valid_identifier(fixture_id)
        or not is_valid_identifier(lot_id)
        or cd_frac_raw is None
        or cd_frac_raw <= 0
    ):
        return {**base_hold, "verdict": "HOLD_HARVEST1_MISSING_GEOMETRY_OR_LOT_BINDING", "route": route}

    # Reconcile ALL pitch aliases on payload + ALL inline fixture records ('fixture_spec'/'fixture') + fixture_registry
    tracer_pitches, tracer_pitch_invalid = _extract_record_pitches(payload)
    fix_pitches, fix_pitch_invalid, fix_err = _collect_and_validate_fixture_records(
        payload,
        route=route,
        fixture_id=fixture_id,
        geometry_id=geometry_id,
        geom_mode=geom_mode,
        fixture_registry=fixture_registry,
    )
    if fix_err is not None:
        return {**base_hold, "verdict": fix_err, "route": route}
    all_tracer_pitches = tracer_pitches + fix_pitches
    any_tracer_pitch_invalid = tracer_pitch_invalid or fix_pitch_invalid

    cd_frac, cd_err = _check_harvest1_route_cluster_cap(
        route,
        geom_mode,
        cd_frac_raw,
        pitches=all_tracer_pitches,
        any_pitch_invalid=any_tracer_pitch_invalid,
    )
    if cd_frac is None:
        return {**base_hold, "verdict": "HOLD_HARVEST1_MISSING_GEOMETRY_OR_LOT_BINDING", "route": route}

    if cd_err is not None:
        if cd_err in ("HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE", "HOLD_HARVEST1_CONFLICTING_OR_UNRESOLVED_FIXTURE_PITCH"):
            return {**base_hold, "verdict": cd_err, "route": route}
        lo_cd_f, hi_cd_f = HARVEST1_ROUTE_CLUSTER_DIAMETER_LIMITS_FRAC[route]
        extra_meta: Dict[str, Any] = {"cluster_diameter_um": _safe_display_float(cd_frac, 4)}
        if cd_err in ("BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY034", "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"):
            extra_meta["route_cluster_diameter_max_um"] = 65.0
        else:
            extra_meta["route_cluster_diameter_bounds_um"] = [float(lo_cd_f), float(hi_cd_f)]
        return {**base_hold, "verdict": cd_err, "route": route, **extra_meta}

    # Safe display float ONLY after cd_frac is verified inside [40, 100] um
    cd_f = float(cd_frac)

    analyte = payload.get("tracer_analyte")
    if analyte != "FITC_INULIN_5P8KDA":
        return {**base_hold, "verdict": "HOLD_UNQUALIFIED_TRACER_ANALYTE", "route": route}

    raw_trace = payload.get("tracer_trace")
    if not isinstance(raw_trace, list) or len(raw_trace) < 2:
        return {**base_hold, "verdict": "HOLD_MISSING_ORDERED_TRACER_TRACE", "route": route}

    meta_fracs: Dict[str, Fraction] = {}
    for k in (
        "baseline_conc",
        "prestep_plateau_conc",
        "flow_rate_ml_min",
        "expected_eluted_mass",
        "prestep_plateau_cv_pct",
        "baseline_snr",
    ):
        fv = to_exact_fraction(payload.get(k))
        if fv is None:
            return {**base_hold, "verdict": f"HOLD_INVALID_OR_MISSING_{k.upper()}", "route": route}
        meta_fracs[k] = fv

    c_base_f = meta_fracs["baseline_conc"]
    c_plat_f = meta_fracs["prestep_plateau_conc"]
    q_flow_f = meta_fracs["flow_rate_ml_min"]
    m_exp_f = meta_fracs["expected_eluted_mass"]
    cv_pct_f = meta_fracs["prestep_plateau_cv_pct"]
    snr_f = meta_fracs["baseline_snr"]
    if (
        c_base_f < 0
        or c_plat_f <= c_base_f
        or q_flow_f <= 0
        or q_flow_f > Fraction(1000)
        or m_exp_f <= 0
        or not (0 <= cv_pct_f <= Fraction(5))
        or snr_f < Fraction(10)
        or snr_f > Fraction(1_000_000)
    ):
        return {**base_hold, "verdict": "HOLD_INVALID_OR_CENSORED_TRACER_TRACE", "route": route}

    t_vals_f: List[Fraction] = []
    c_vals_f: List[Fraction] = []
    for pt in raw_trace:
        if isinstance(pt, Mapping):
            t_raw, c_raw = pt.get("t_min"), pt.get("conc")
        elif isinstance(pt, (list, tuple)) and len(pt) == 2:
            t_raw, c_raw = pt[0], pt[1]
        else:
            return {**base_hold, "verdict": "HOLD_MALFORMED_TRACER_POINT", "route": route}
        tv = to_exact_fraction(t_raw)
        cv = to_exact_fraction(c_raw)
        if tv is None or cv is None:
            return {**base_hold, "verdict": "HOLD_NONFINITE_TRACER_POINT", "route": route}
        if tv < 0:
            return {**base_hold, "verdict": "HOLD_NEGATIVE_TRACER_TIMESTAMP", "route": route}
        if cv < 0:
            return {**base_hold, "verdict": "FAIL_NEGATIVE_TRACER_VALUE", "route": route}
        t_vals_f.append(tv)
        c_vals_f.append(cv)

    for i in range(len(t_vals_f) - 1):
        if t_vals_f[i + 1] <= t_vals_f[i]:
            return {**base_hold, "verdict": "HOLD_NON_ASCENDING_TRACER_TIMESTAMPS", "route": route}

    # Explicit step-down origin anchoring (NEVER silently re-zero omitted t=0 or left-censored traces!)
    step_origin_f, origin_err = _resolve_and_verify_tracer_step_origin(payload, t_vals_f)
    if origin_err is not None or step_origin_f is None:
        return {**base_hold, "verdict": origin_err or "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED", "route": route}

    dt_arr_f = [t - step_origin_f for t in t_vals_f]
    span_f = dt_arr_f[-1]
    if span_f < Fraction(15) or span_f > Fraction(10_000):
        return {**base_hold, "verdict": "HOLD_INVALID_OR_CENSORED_TRACER_TRACE", "route": route}

    for i in range(len(dt_arr_f) - 1):
        step_f = dt_arr_f[i + 1] - dt_arr_f[i]
        if dt_arr_f[i] < Fraction(5) and step_f > Fraction(1, 2):
            return {**base_hold, "verdict": "HOLD_INVALID_TRACER_SAMPLING_CADENCE", "route": route}
        if dt_arr_f[i] >= Fraction(5) and step_f > Fraction(1):
            return {**base_hold, "verdict": "HOLD_INVALID_TRACER_SAMPLING_CADENCE", "route": route}

    denom_f = c_plat_f - c_base_f
    s_arr_f = [(c - c_base_f) / denom_f for c in c_vals_f]
    if not (Fraction(9, 10) <= s_arr_f[0] <= Fraction(11, 10)) or any(
        s < Fraction(-1, 20) or s > Fraction(23, 20) for s in s_arr_f
    ):
        return {**base_hold, "verdict": "HOLD_INVALID_OR_CENSORED_TRACER_TRACE", "route": route}

    derived_end_res_frac = s_arr_f[-1]
    if derived_end_res_frac > Fraction(1, 20) or derived_end_res_frac < Fraction(-1, 20):
        return {
            **base_hold,
            "verdict": "HOLD_INVALID_OR_CENSORED_TRACER_TRACE",
            "route": route,
            "derived_end_residual_pct": _safe_display_float(derived_end_res_frac * Fraction(100), 4),
        }
    derived_end_res_pct = float(derived_end_res_frac * 100)

    # Exact-rational signed baseline-adjusted trapezoidal mass recovery (NO pre-clipping of negative
    # baseline-relative samples: int_0^T (conc(t) - baseline_conc) dt via exact Fraction trapezoids!).
    eluted_area_f = Fraction(0)
    for i in range(len(dt_arr_f) - 1):
        e0 = c_vals_f[i] - c_base_f
        e1 = c_vals_f[i + 1] - c_base_f
        eluted_area_f += Fraction(1, 2) * (e0 + e1) * (dt_arr_f[i + 1] - dt_arr_f[i])
    derived_recovery_frac = (q_flow_f * eluted_area_f) / m_exp_f
    if not (Fraction(85, 100) <= derived_recovery_frac <= Fraction(115, 100)):
        return {
            **base_hold,
            "verdict": "HOLD_INVALID_OR_CENSORED_TRACER_TRACE",
            "route": route,
            "derived_mass_recovery_pct": _safe_display_float(derived_recovery_frac * Fraction(100), 4),
        }
    derived_recovery_pct = float(derived_recovery_frac * 100)

    derived_t50_f, derived_t90_f, cross_err = _validate_sustained_washout_crossings_exact(dt_arr_f, s_arr_f)
    if cross_err is not None or derived_t50_f is None or derived_t90_f is None:
        return {**base_hold, "verdict": cross_err or "HOLD_TRACE_CENSORED_OR_INCONSISTENT", "route": route}

    derived_t50 = float(derived_t50_f)
    derived_t90 = float(derived_t90_f)
    span_min = float(span_f)

    declared_checks = (
        ("trace_duration_min", span_f, Fraction(1, 20)),
        ("end_residual_pct", derived_end_res_frac * Fraction(100), Fraction(1, 4)),
        ("mass_recovery_pct", derived_recovery_frac * Fraction(100), Fraction(1, 2)),
        ("t50_tracer_device_min", derived_t50_f, Fraction(1, 20)),
        ("t90_tracer_device_min", derived_t90_f, Fraction(1, 20)),
    )
    for kname, derived_val_f, tol_f in declared_checks:
        if kname in payload and payload[kname] is not None:
            raw_decl = payload[kname]
            decl_frac = to_exact_fraction(raw_decl)
            if decl_frac is None:
                return {**base_hold, "verdict": "HOLD_TRACE_CENSORED_OR_INCONSISTENT", "route": route}
            if kname in ("t50_tracer_device_min", "t90_tracer_device_min") and (decl_frac <= 0 or decl_frac > span_f):
                return {**base_hold, "verdict": "HOLD_TRACE_CENSORED_OR_INCONSISTENT", "route": route}
            if abs(decl_frac - derived_val_f) > tol_f:
                return {**base_hold, "verdict": "HOLD_TRACE_CENSORED_OR_INCONSISTENT", "route": route}

    limits = HARVEST1_TRACER_ROUTE_LIMITS_MIN[route]
    limits_f = HARVEST1_TRACER_ROUTE_LIMITS_FRAC[route]
    tracer_within_limits = (derived_t50_f <= limits_f["t50_max_min"]) and (derived_t90_f <= limits_f["t90_max_min"])

    # Validate ANY supplied DEC-134 insulin-tail evidence BEFORE any route disposition/retirement!
    dec134_keys_present = [
        k for k in payload.keys()
        if isinstance(k, str) and (k.lower().startswith("dec134_") or _is_dec134_step_origin_key(k, nested=False))
    ]
    if not dec134_keys_present:
        if tracer_within_limits:
            return {
                **base_hold,
                "verdict": "TRACER_ONLY_SCREEN_PASS_NON_AUTHORIZING",
                "tracer_screen_passed": True,
                "passed": False,
                "combined_gate_passed": False,
                "dec134_insulin_tail_checked": False,
                "dec134_owner_verified": False,
                "dec134_owner_mode": "tracer_only_no_insulin_trace",
                "route_retirement_authorized": False,
                "route": route,
                "derived_t50_min": round(derived_t50, 4),
                "derived_t90_min": round(derived_t90, 4),
                "derived_end_residual_pct": round(derived_end_res_pct, 4),
                "derived_mass_recovery_pct": round(derived_recovery_pct, 4),
                "route_t50_limit_min": limits["t50_max_min"],
                "route_t90_limit_min": limits["t90_max_min"],
            }
        return {
            **base_hold,
            "verdict": "TRACER_ONLY_EXCESS_LAG_PENDING_DEC134",
            "tracer_screen_passed": False,
            "passed": False,
            "combined_gate_passed": False,
            "dec134_insulin_tail_checked": False,
            "dec134_owner_verified": False,
            "dec134_owner_mode": "tracer_only_no_insulin_trace",
            "route_retirement_authorized": False,
            "route": route,
            "derived_t50_min": round(derived_t50, 4),
            "derived_t90_min": round(derived_t90, 4),
            "route_t50_limit_min": limits["t50_max_min"],
            "route_t90_limit_min": limits["t90_max_min"],
        }

    # Validate supplied DEC-134 insulin trace AND exact geometry/fixture/lot/route cross-binding first!
    dtrace = payload.get("dec134_insulin_trace")
    if not isinstance(dtrace, Mapping):
        return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}

    ins_routes = [dtrace.get(k) for k in ("route", "route_id") if dtrace.get(k) is not None]
    ins_geom = dtrace.get("geometry_id")
    ins_fix = dtrace.get("fixture_id")
    ins_lot = dtrace.get("lot_id")
    ins_cd = dtrace.get("cluster_diameter_um")
    ins_geom_mode = dtrace.get("geometry_mode")
    ins_cd_raw = to_exact_fraction(ins_cd)
    if (
        not ins_routes
        or not is_valid_identifier(ins_geom)
        or not is_valid_identifier(ins_fix)
        or not is_valid_identifier(ins_lot)
        or ins_cd_raw is None
        or ins_cd_raw <= 0
    ):
        return {**base_hold, "verdict": "HOLD_HARVEST1_MISSING_INSULIN_SCOPE_BINDING", "route": route}

    ins_pitches, ins_pitch_invalid = _extract_record_pitches(dtrace)
    ins_fix_pitches, ins_fix_pitch_invalid, ins_fix_err = _collect_and_validate_fixture_records(
        dtrace,
        route=route,
        fixture_id=ins_fix,
        geometry_id=ins_geom,
        geom_mode=ins_geom_mode,
        fixture_registry=None,
    )
    if ins_fix_err is not None:
        return {**base_hold, "verdict": ins_fix_err, "route": route}
    combined_pitches = all_tracer_pitches + ins_pitches + ins_fix_pitches
    any_combined_pitch_invalid = any_tracer_pitch_invalid or ins_pitch_invalid or ins_fix_pitch_invalid

    ins_cd_frac, ins_cd_err = _check_harvest1_route_cluster_cap(
        route,
        ins_geom_mode,
        ins_cd_raw,
        pitches=combined_pitches,
        any_pitch_invalid=any_combined_pitch_invalid,
    )
    if ins_cd_frac is None:
        return {**base_hold, "verdict": "HOLD_HARVEST1_MISSING_INSULIN_SCOPE_BINDING", "route": route}
    if ins_cd_err is not None:
        if ins_cd_err in ("HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE", "HOLD_HARVEST1_CONFLICTING_OR_UNRESOLVED_FIXTURE_PITCH"):
            return {**base_hold, "verdict": ins_cd_err, "route": route}
        return {
            **base_hold,
            "verdict": ins_cd_err,
            "route": route,
            "insulin_cluster_diameter_um": _safe_display_float(ins_cd_frac, 4),
        }
    if ins_geom_mode != geom_mode:
        return {**base_hold, "verdict": "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH", "route": route}
    if (
        any(ir != route for ir in ins_routes)
        or ins_geom != geometry_id
        or ins_fix != fixture_id
        or ins_lot != lot_id
        or ins_cd_frac != cd_frac
    ):
        return {**base_hold, "verdict": "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH", "route": route}

    d_times = dtrace.get("times_min")
    d_rem = dtrace.get("remaining_fraction")
    d_rec = dtrace.get("mass_recovery_fraction")
    d_rec_frac = to_exact_fraction(d_rec)
    if (
        not isinstance(d_times, list)
        or not isinstance(d_rem, list)
        or len(d_times) < 2
        or len(d_times) != len(d_rem)
        or d_rec_frac is None
        or d_rec_frac <= 0
    ):
        return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}
    d_times_frac = [to_exact_fraction(x) for x in d_times]
    d_rem_frac = [to_exact_fraction(x) for x in d_rem]
    if any(x is None or x < 0 for x in d_times_frac) or any(
        x is None or not (Fraction(0) <= x <= Fraction(23, 20)) for x in d_rem_frac
    ):
        return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}
    dt_exact = [x for x in d_times_frac if x is not None]
    dr_exact = [x for x in d_rem_frac if x is not None]
    if any(dt_exact[i + 1] <= dt_exact[i] for i in range(len(dt_exact) - 1)):
        return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}
    if (not (Fraction(9, 10) <= dr_exact[0] <= Fraction(11, 10))
            or any(a < b for a, b in zip(dr_exact, dr_exact[1:]))
            or any(x > 0 and float(x) == 0 for x in dr_exact)):
        return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}
    for k_neg in ("dec134_insulin_t50_min", "dec134_insulin_mean_min", "dec134_insulin_t90_min"):
        if k_neg in payload and payload[k_neg] is not None:
            kf = to_exact_fraction(payload[k_neg])
            if kf is None or kf <= 0 or kf > Fraction(10_000):
                return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}

    # Validate any declared step-down / Low2 onset event origin on dec134_insulin_trace FIRST
    # (blocking left-censored t_ins[0] > step_origin_f, pre-step t_ins[0] < step_origin_f, or malformed/conflicting aliases!)
    ins_step_origin_f, dec134_origin_scope, ins_origin_err = _resolve_and_verify_dec134_step_origin(
        dtrace, payload, dt_exact
    )
    if ins_origin_err is not None:
        return {
            **base_hold,
            "verdict": ins_origin_err,
            "dec134_insulin_origin_scope": dec134_origin_scope,
            "dec134_step_event_bound": False,
            "route": route,
        }

    # Exact-rational zero-origin rebase BEFORE binary64 conversion for BOTH canonical owner AND parity
    # reference (strictly shift-invariant across any nonnegative clock origin <= 10,000,000 min!).
    dt0_exact = dt_exact[0]
    dt_rel_exact = [t - dt0_exact for t in dt_exact]
    # Exact-rational DEC-134 completeness bounds (zero float64 rounding at 15 min / 0.10 / [0.80, 1.20])
    if (
        dt_rel_exact[-1] < Fraction(15)
        or dt_rel_exact[-1] > Fraction(10_000)
        or dt0_exact > Fraction(10_000_000)
        or dr_exact[-1] > Fraction(1, 10)
        or not (Fraction(4, 5) <= d_rec_frac <= Fraction(6, 5))
    ):
        return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}

    # R2-MODEL-02: Enforce sampling cadence floor on dec134_insulin_trace (matching tracer trace cadence)
    # so sparse traces like [0, 8, 15] / [1, 0, 0] cannot claim a pass via piecewise-linear interpolation.
    if not _check_washout_sampling_cadence_exact(dt_rel_exact):
        return {
            **base_hold,
            "verdict": "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE",
            "route": route,
            "dec134_insulin_origin_scope": dec134_origin_scope,
            "dec134_step_event_bound": ins_step_origin_f is not None,
            "dec134_monotone_bounds": _compute_monotone_washout_bounds_exact(dt_rel_exact, dr_exact),
        }

    d_times_rel_f = [float(x) for x in dt_rel_exact]
    d_rem_f = [float(x) for x in dr_exact]
    d_rec_f = float(d_rec_frac)
    if any(d_times_rel_f[i + 1] <= d_times_rel_f[i] for i in range(len(d_times_rel_f) - 1)):
        return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}
    # R2-MODEL-09: Pass exact Fractions (pre-binary64) into the parity reference!
    ref_dec = _canonical_dec134_parity_reference(dt_rel_exact, dr_exact, mass_recovery_fraction=d_rec_frac)

    # Mandatory loader-verified SHA-pinned DEC-134 owner gate (NEVER silently fall back to local parity
    # reference when dec134_evaluator is None, non-callable, unverified, or raises an exception!).
    if dec134_evaluator is None:
        return {
            **base_hold,
            "verdict": "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED",
            "dec134_owner_verified": False,
            "dec134_owner_mode": "missing_owner",
            "dec134_owner_error": "DEC134_OWNER_MISSING",
            "route": route,
        }
    if not callable(dec134_evaluator):
        return {
            **base_hold,
            "verdict": "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED",
            "dec134_owner_verified": False,
            "dec134_owner_mode": "noncallable_owner",
            "dec134_owner_error": f"DEC134_OWNER_NOT_CALLABLE:{type(dec134_evaluator).__name__}",
            "route": route,
        }
    owner_prov = _lookup_verified_dec134_owner_provenance(dec134_evaluator)
    if owner_prov is None:
        return {
            **base_hold,
            "verdict": "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED",
            "dec134_owner_verified": False,
            "dec134_owner_mode": "unverified_callable_rejected",
            "dec134_owner_error": "DEC134_OWNER_NOT_LOADER_VERIFIED",
            "route": route,
        }

    try:
        dec_res = dec134_evaluator(
            dt_rel_exact,
            dr_exact,
            mass_recovery_fraction=d_rec_frac,
        )
    except Exception as exc:
        return {
            **base_hold,
            "verdict": "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED",
            "dec134_owner_verified": False,
            "dec134_owner_mode": "owner_invocation_exception",
            "dec134_owner_error": type(exc).__name__,
            "route": route,
        }

    val_err, parsed_dec = _validate_dec134_delegate_result(dec_res, ref_dec)
    if val_err is not None or parsed_dec is None:
        return {
            **base_hold,
            "verdict": val_err or "HOLD_MALFORMED_DEC134_DELEGATE",
            "dec134_owner_verified": False,
            "dec134_owner_mode": "owner_output_rejected",
            "route": route,
        }
    dec_verdict, dt50, dmean, dt90 = parsed_dec
    if dec_verdict == "HOLD_DEC134_INDETERMINATE_TAIL":
        return {
            **base_hold,
            **owner_prov,
            "verdict": dec_verdict,
            "route": route,
            "dec134_insulin_origin_scope": dec134_origin_scope,
            "dec134_step_event_bound": ins_step_origin_f is not None,
            "dec134_summary": ref_dec,
        }

    for dkey, cval_f in (
        ("dec134_insulin_t50_min", to_exact_fraction(dt50)),
        ("dec134_insulin_mean_min", to_exact_fraction(dmean)),
        ("dec134_insulin_t90_min", to_exact_fraction(dt90)),
    ):
        if dkey in payload and payload[dkey] is not None:
            dk_f = to_exact_fraction(payload[dkey])
            if dk_f is None or cval_f is None or abs(dk_f - cval_f) > Fraction(1, 20):
                return {**base_hold, "verdict": "HOLD_INVALID_DEC134_INSULIN_TRACE", "route": route}

    # Both tracer and loader-verified SHA-pinned DEC-134 owner evidence are valid & scope-bound!
    dec134_origin_meta: Dict[str, Any] = {
        "dec134_insulin_origin_scope": dec134_origin_scope,
        "dec134_step_event_bound": ins_step_origin_f is not None,
    }
    if not tracer_within_limits:
        return {
            **base_hold,
            **owner_prov,
            **dec134_origin_meta,
            "verdict": "FLAG_GEOMETRY_EXCESS_DEVICE_WASHOUT_LAG_PENDING_OWNING_REVIEW",
            "recommended_disposition": "RETIRE_GEOMETRY_PENDING_OWNING_DECISION",
            "dec134_insulin_tail_checked": True,
            "route_retirement_authorized": False,
            "route": route,
            "geometry_id": geometry_id,
            "fixture_id": fixture_id,
            "lot_id": lot_id,
            "cluster_diameter_um": cd_f,
            "derived_t50_min": round(derived_t50, 4),
            "derived_t90_min": round(derived_t90, 4),
            "route_t50_limit_min": limits["t50_max_min"],
            "route_t90_limit_min": limits["t90_max_min"],
        }
    if dec_verdict == "FAIL_DEC134_WASHOUT_TAIL_EXCEEDED":
        return {
            **base_hold,
            **owner_prov,
            **dec134_origin_meta,
            "verdict": "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW",
            "recommended_disposition": "RETIRE_GEOMETRY_PENDING_OWNING_DECISION",
            "tracer_screen_passed": True,
            "dec134_insulin_tail_checked": True,
            "route_retirement_authorized": False,
            "route": route,
            "geometry_id": geometry_id,
            "fixture_id": fixture_id,
            "lot_id": lot_id,
            "cluster_diameter_um": cd_f,
            "dec134_t50_min": round(dt50, 4),
            "dec134_mean_transit_min": round(dmean, 4) if dmean is not None else None,
            "dec134_observed_integral_min": ref_dec["observed_integral_min"],
            "dec134_residual_fraction": ref_dec["residual_fraction"],
            "dec134_t90_min": round(dt90, 4),
        }

    return {
        **base_hold,
        **owner_prov,
        **dec134_origin_meta,
        "verdict": "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING",
        "passed": True,
        "tracer_screen_passed": True,
        "combined_gate_passed": True,
        "dec134_insulin_tail_checked": True,
        "route_retirement_authorized": False,
        "clinical_release_authorized": False,
        "release_authorizing": False,
        "route": route,
        "geometry_id": geometry_id,
        "fixture_id": fixture_id,
        "lot_id": lot_id,
        "cluster_diameter_um": cd_f,
        "derived_t50_min": round(derived_t50, 4),
        "derived_t90_min": round(derived_t90, 4),
        "derived_end_residual_pct": round(derived_end_res_pct, 4),
        "derived_mass_recovery_pct": round(derived_recovery_pct, 4),
        "route_t50_limit_min": limits["t50_max_min"],
        "route_t90_limit_min": limits["t90_max_min"],
        "dec134_summary": {
            "verdict": dec_verdict,
            "t50_min": round(dt50, 4),
            "mean_transit_min": round(dmean, 4),
            "tail_basis": ref_dec["tail_basis"],
            "t90_min": round(dt90, 4),
            "origin_scope": dec134_origin_scope,
            "step_event_bound": ins_step_origin_f is not None,
        },
    }


def evaluate_harvest2_cluster_selection_rule(payload: Any) -> Dict[str, Any]:
    """
    Preregistered unambiguous four-endpoint Harvest 2 decision rule (IIP-0070 §3.2):
      - Unit: paired split-lot blocks (n >= 6); Denominator: ACTUAL_MATCHED_IMPLANTED_IEQ_DOSE
      - Enforces compatible variable-pitch GY-020 Contrast B1 geometry (rejects R4 per GY-034 &
        fixed-pitch GY-028 molds), actual matched viable IEQ dose (within 5% around 1,500 IEQ/cm^2),
        and positive physical OCR ratio (> 0 and <= 1.097) using LOSSLESS exact rationals (Fraction)
        with ZERO float64 rounding slack at any hard physical or statistical boundary!
      - Strict FAIL-FIRST precedence: ANY independent hard physical or point/U95 breach (including
        min_block_po2_80_mmhg < 15.0 mmHg, OCR > 1.097, gate0m/rule_s8 False, or >15% yield loss)
        is evaluated BEFORE returning HOLD on missing/incomplete other endpoints (e.g., 14 mmHg with
        missing glucagon immediately returns RETAIN_100UM_INCUMBENT_FAIL)!
      - Summary-only standalone calls remain strictly descriptive & non-displacing
        (incumbent_100um_displaced=False, retain_100um_incumbent=True, descriptive_screen_only=True).
    """
    base = {
        "descriptive_screen_only": True,
        "descriptive_screen_passed": False,
        "promote_80um_eligible": False,
        "incumbent_100um_displaced": False,
        "retain_100um_incumbent": True,
        "screening_authorized": False,
        "adoption_authorized": False,
        "clinical_adoption_authorized": False,
        "release_authorizing": False,
        "physical_qualification_complete": False,
        "pre_lab_offline_screening_only": True,
        "independent_trust_root_provisioned": PRELAB_INDEPENDENT_TRUST_ROOT_PROVISIONED,
    }
    if not isinstance(payload, Mapping):
        return {**base, "verdict": "HOLD_INVALID_PAYLOAD_TYPE"}
    route = payload.get("route")
    if route not in ("R1", "R2", "R3P"):
        return {**base, "verdict": "BLOCK_HARVEST2_EXCLUDED_ROUTE_GY034_OR_GY028"}
    if payload.get("geometry_mode") != "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH":
        return {**base, "verdict": "BLOCK_HARVEST2_EXCLUDED_FIXED_PITCH_GY028"}

    # Parse ALL numeric fields losslessly into exact Fraction without early-HOLD masking hard failures!
    p80_f = to_exact_fraction(payload.get("pitch_80um_um"))
    p100_f = to_exact_fraction(payload.get("pitch_100um_um"))
    if (
        (p80_f is not None and not (Fraction(140) <= p80_f <= Fraction(155)))
        or (p100_f is not None and not (Fraction(195) <= p100_f <= Fraction(216)))
        or (p80_f is not None and p100_f is not None and abs(p80_f - p100_f) <= Fraction(5))
    ):
        return {**base, "verdict": "BLOCK_HARVEST2_EXCLUDED_FIXED_PITCH_GY028"}

    d80_f = to_exact_fraction(payload.get("actual_implanted_ieq_cm2_80"))
    d100_f = to_exact_fraction(payload.get("actual_implanted_ieq_cm2_100"))
    if (d80_f is not None and (d80_f <= 0 or not (Fraction(1350) <= d80_f <= Fraction(1650)))) or (
        d100_f is not None and (d100_f <= 0 or not (Fraction(1350) <= d100_f <= Fraction(1650)))
    ):
        return {**base, "verdict": "FAIL_HARVEST2_PAIRED_DOSE_MISMATCH"}
    if d80_f is not None and d100_f is not None and Fraction(20) * abs(d80_f - d100_f) > max(d80_f, d100_f):
        return {**base, "verdict": "FAIL_HARVEST2_PAIRED_DOSE_MISMATCH"}

    req_nums = (
        "po2_diff_l95_mmhg",
        "po2_diff_point_mmhg",
        "po2_diff_u95_mmhg",
        "min_block_po2_80_mmhg",
        "gate_resp1_ocr_ratio",
        "net2_net1_diff_l95",
        "net2_net1_diff_point",
        "net2_net1_diff_u95",
        "gcg_auc_ratio_l95",
        "gcg_auc_ratio_point",
        "gcg_auc_ratio_u95",
        "eta_reagg_ratio_l95",
        "eta_reagg_ratio_point",
        "eta_reagg_ratio_u95",
    )
    v: Dict[str, Fraction] = {}
    missing_or_invalid: List[str] = []
    for k in req_nums:
        fv = to_exact_fraction(payload.get(k))
        if fv is None:
            missing_or_invalid.append(k)
        else:
            v[k] = fv

    gate0m_ok = payload.get("gate0m_all_endpoints_passed")
    rule_s8_ok = payload.get("harvest1_rule_s8_passed")

    # (1) Independent physical domain bounds (lower AND finite physical upper bounds, checked BEFORE missing-field HOLDs!)
    if "gate_resp1_ocr_ratio" in v and (v["gate_resp1_ocr_ratio"] <= 0 or v["gate_resp1_ocr_ratio"] > Fraction(100)):
        return {**base, "verdict": "FAIL_HARVEST2_INVALID_PHYSICAL_OCR_RATIO"}
    if (
        ("min_block_po2_80_mmhg" in v and not (Fraction(0) <= v["min_block_po2_80_mmhg"] <= Fraction(160)))
        or any(k in v and abs(v[k]) > Fraction(160) for k in ("po2_diff_l95_mmhg", "po2_diff_point_mmhg", "po2_diff_u95_mmhg"))
        or any(k in v and abs(v[k]) > Fraction(10) for k in ("net2_net1_diff_l95", "net2_net1_diff_point", "net2_net1_diff_u95"))
        or ("gcg_auc_ratio_l95" in v and not (Fraction(0) <= v["gcg_auc_ratio_l95"] <= Fraction(100)))
        or any(k in v and not (Fraction(0) < v[k] <= Fraction(100)) for k in ("gcg_auc_ratio_point", "gcg_auc_ratio_u95"))
        or ("eta_reagg_ratio_l95" in v and not (Fraction(0) <= v["eta_reagg_ratio_l95"] <= Fraction(10)))
        or any(k in v and not (Fraction(0) < v[k] <= Fraction(10)) for k in ("eta_reagg_ratio_point", "eta_reagg_ratio_u95"))
    ):
        return {**base, "verdict": "FAIL_HARVEST2_INVALID_PHYSICAL_METRIC"}

    # Check CI ordering on EVERY supplied partial pair (L95<=point, point<=U95, L95<=U95) BEFORE
    # allowing an upper bound U95 < margin to contribute to RETAIN_100UM_INCUMBENT_FAIL, while
    # preserving strict fail-first precedence for any independently valid failing scalar/point!
    ci_triples = (
        ("po2_diff_l95_mmhg", "po2_diff_point_mmhg", "po2_diff_u95_mmhg", Fraction(2)),
        ("net2_net1_diff_l95", "net2_net1_diff_point", "net2_net1_diff_u95", Fraction(-1, 20)),
        ("gcg_auc_ratio_l95", "gcg_auc_ratio_point", "gcg_auc_ratio_u95", Fraction(17, 20)),
        ("eta_reagg_ratio_l95", "eta_reagg_ratio_point", "eta_reagg_ratio_u95", Fraction(17, 20)),
    )
    bad_ci_ordering = False
    endpoint_hard_fail = False
    for lk, pk, uk, margin_f in ci_triples:
        # Independently valid point-estimate scalar failure ALWAYS fires first (never masked by missingness!)
        if pk in v and v[pk] < margin_f:
            endpoint_hard_fail = True
        pair_bad_order = (
            (lk in v and pk in v and v[lk] > v[pk])
            or (pk in v and uk in v and v[pk] > v[uk])
            or (lk in v and uk in v and v[lk] > v[uk])
        )
        if pair_bad_order:
            bad_ci_ordering = True
        elif uk in v and v[uk] < margin_f:
            endpoint_hard_fail = True

    # (2) Strict FAIL-FIRST precedence on ALL independent supplied hard floors (exact Fraction, zero float rounding!)
    scalar_hard_fail = (
        ("min_block_po2_80_mmhg" in v and v["min_block_po2_80_mmhg"] < Fraction(15))
        or ("gate_resp1_ocr_ratio" in v and v["gate_resp1_ocr_ratio"] > Fraction(1097, 1000))
        or (gate0m_ok is False)
        or (rule_s8_ok is False)
    )
    if scalar_hard_fail or endpoint_hard_fail:
        return {**base, "verdict": "RETAIN_100UM_INCUMBENT_FAIL"}

    # (3) Now enforce completeness & structural validity HOLDs (ONLY after confirming zero independent hard failures!)
    if p80_f is None or p100_f is None:
        return {**base, "verdict": "HOLD_HARVEST2_MISSING_PITCH_GEOMETRY"}
    if payload.get("assay_loading_denominator") != "ACTUAL_MATCHED_IMPLANTED_IEQ_DOSE":
        return {**base, "verdict": "HOLD_HARVEST2_WRONG_ASSAY_DENOMINATOR"}
    if d80_f is None or d100_f is None:
        return {**base, "verdict": "HOLD_HARVEST2_MISSING_PAIRED_IMPLANTED_DOSE"}
    n_blocks = payload.get("n_paired_split_lot_blocks")
    if not is_strict_int(n_blocks) or n_blocks < 6:
        return {**base, "verdict": "HOLD_INCONCLUSIVE_RETAIN_100UM"}
    if bad_ci_ordering:
        return {**base, "verdict": "HOLD_INVALID_CI_ORDERING"}
    if missing_or_invalid:
        return {**base, "verdict": f"HOLD_INVALID_OR_MISSING_{missing_or_invalid[0].upper()}"}
    if not isinstance(gate0m_ok, bool) or not isinstance(rule_s8_ok, bool):
        return {**base, "verdict": "HOLD_INVALID_BOOLEAN_FLAG"}

    # (4) Co-primary exact-rational one-sided L95 bounds
    all_four_pass = (
        v["po2_diff_l95_mmhg"] >= Fraction(2)
        and v["net2_net1_diff_l95"] >= Fraction(-1, 20)
        and v["gcg_auc_ratio_l95"] >= Fraction(17, 20)
        and v["eta_reagg_ratio_l95"] >= Fraction(17, 20)
    )
    if not all_four_pass:
        return {**base, "verdict": "HOLD_INCONCLUSIVE_RETAIN_100UM"}

    return {
        **base,
        "verdict": "DESCRIPTIVE_SCREEN_80UM_CANDIDATE_ELIGIBLE_RETAIN_100UM_PENDING_ARCHIVE",
        "descriptive_screen_passed": True,
        "promote_80um_eligible": False,
        "incumbent_100um_displaced": False,
        "retain_100um_incumbent": True,
        "route": route,
    }


def evaluate_offgrid_guard_028_design_d_aliquot(
    payload: Any,
    *,
    evidence_store: Optional[Any] = None,
    evidence_store_dir: Optional[Any] = None,
) -> Dict[str, Any]:
    """
    Fail-closed OFFGRID_GUARD_028 Stage-0 prospective QC aliquot screening gate (STRICTLY NON-AUTHORIZING):
      - Unconditional exact (product_id, route, lot_id) binding across payload & both archived records
      - Exact Decimal single-lot mass balance & physical cell-to-IEQ conservation
      - Exact unrounded Decimal [0.02, 0.05] band (rejects 1.999% -> HOLD, >5% / 50:50 -> BLOCK)
      - Mandatory archived total_batch_ieq, therapeutic_reserved_ieq, overage_available_ieq, and
        qc_aliquot_ieq in EQUAL_INPUT_YIELD_RECORD (NEVER optional), rerunning ALL binding exact-Decimal
        mass-balance & band predicates directly from archived quantities with ZERO tolerance slack!
      - Keeps screening_authorized=False, adoption_authorized=False, clinical_adoption_authorized=False,
        qualification_authorized=False, release_authorizing=False, physical_qualification_complete=False,
        and pre_lab_offline_screening_only=True across ALL offline, virtual, and caller-supplied directories.
    """
    store_arg = evidence_store if evidence_store is not None else evidence_store_dir
    base_deny = {
        "screening_authorized": False,
        "adoption_authorized": False,
        "offline_arithmetic_screen_passed": False,
        "aliquot_archive_reconciled": False,
        "evidence_store_verified": False,
        "qualification_authorized": False,
        "clinical_adoption_authorized": False,
        "release_authorizing": False,
        "physical_qualification_complete": False,
        "pre_lab_offline_screening_only": True,
        "independent_trust_root_provisioned": PRELAB_INDEPENDENT_TRUST_ROOT_PROVISIONED,
        "test_mode_non_authorizing": isinstance(store_arg, Mapping),
        "authority_scope": "PROSPECTIVE_QC_ALIQUOT_SCREENING_ONLY_NON_AUTHORIZING",
        "rule_id": GUARDRAIL_NAMESPACE,
    }
    if not isinstance(payload, Mapping):
        return {**base_deny, "verdict": "HOLD_INVALID_PAYLOAD_TYPE"}

    req_adopt = payload.get("request_clinical_adoption", False)
    if not isinstance(req_adopt, bool):
        return {**base_deny, "verdict": "HOLD_INVALID_BOOLEAN_FLAG"}
    if req_adopt:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_QC_ALIQUOT_CANNOT_AUTHORIZE_CLINICAL_ADOPTION"}

    product_id = payload.get("product_id")
    route = payload.get("route")
    if not is_valid_identifier(product_id) or not isinstance(route, str) or route not in HARVEST1_TRACER_ROUTE_LIMITS_MIN:
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_MISSING_PRODUCT_OR_ROUTE"}
    if "route_id" in payload and payload["route_id"] is not None and payload["route_id"] != route:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_STORE_SCOPE_MISMATCH"}

    lot_id = payload.get("lot_id")
    paired_lot_id = payload.get("paired_full_dose_lot_id")
    if not is_valid_identifier(lot_id) or not is_valid_identifier(paired_lot_id):
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_MISSING_OR_INVALID_LOT_ID"}
    if lot_id != paired_lot_id:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_LOT_ID_MISMATCH"}

    frac_vals: Dict[str, Fraction] = {}
    for num_k in ("total_batch_ieq", "therapeutic_reserved_ieq", "overage_available_ieq", "qc_aliquot_ieq"):
        fv = to_exact_fraction(payload.get(num_k))
        if fv is None or fv <= 0:
            return {**base_deny, "verdict": f"HOLD_OFFGRID_GUARD_028_INVALID_{num_k.upper()}"}
        frac_vals[num_k] = fv

    total_ieq = frac_vals["total_batch_ieq"]
    ther_ieq = frac_vals["therapeutic_reserved_ieq"]
    overage_ieq = frac_vals["overage_available_ieq"]
    aliquot_ieq = frac_vals["qc_aliquot_ieq"]

    if ther_ieq + overage_ieq > total_ieq:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_MASS_BALANCE_VIOLATION"}
    if ther_ieq < Fraction(500_000):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_SUBTHERAPEUTIC_RESERVED_DOSE"}
    if aliquot_ieq > overage_ieq:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_THERAPEUTIC_DOSE_ENCROACHMENT"}

    yrec = payload.get("equal_input_yield_record")
    if not isinstance(yrec, Mapping):
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_MISSING_MEASURED_LOT_YIELD"}
    if not is_valid_identifier(yrec.get("lot_id")) or yrec["lot_id"] != lot_id:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_YIELD_LOT_MISMATCH"}
    if yrec.get("product_id") != product_id or yrec.get("route") != route:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_STORE_SCOPE_MISMATCH"}
    if not is_authentic_sha256(yrec.get("artifact_sha256")):
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_UNVERIFIED_PAIRED_EVIDENCE"}
    if not is_strict_int(yrec.get("starting_cells_n")) or yrec["starting_cells_n"] <= 0:
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_INVALID_MEASURED_LOT_YIELD"}

    rec_ieq = to_exact_fraction(yrec.get("recoverable_viable_ieq"))
    eta_rec = to_exact_fraction(yrec.get("eta_recovery"))
    inc_eta = to_exact_fraction(yrec.get("incumbent_comparator_eta_recovery"))
    if (
        rec_ieq is None
        or rec_ieq <= 0
        or eta_rec is None
        or not (Fraction(0) < eta_rec <= Fraction(1))
        or inc_eta is None
        or not (Fraction(0) < inc_eta <= Fraction(1))
    ):
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_INVALID_MEASURED_LOT_YIELD"}

    if (
        rec_ieq < ther_ieq + aliquot_ieq
        or rec_ieq < ther_ieq + overage_ieq
        or rec_ieq != total_ieq
    ):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_LOT_MASS_BALANCE_MISMATCH"}

    start_cells = Fraction(yrec["starting_cells_n"])
    if start_cells < Fraction(500) * rec_ieq:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_PHYSICAL_CELL_IEQ_VIOLATION"}
    if not (Fraction(500) * rec_ieq <= start_cells * eta_rec <= Fraction(5000) * rec_ieq):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_PHYSICAL_CELL_IEQ_VIOLATION"}

    aliquot_frac = aliquot_ieq / rec_ieq
    # Exact physical rational cross-products evaluated FIRST BEFORE any optional declared_aliquot_fraction
    # reconciliation so a conflicting optional declaration can NEVER downgrade a >5% hard BLOCK into HOLD!
    # aliquot / rec_ieq > 1/20 <=> 20 * aliquot > rec_ieq; < 1/50 <=> 50 * aliquot < rec_ieq
    if Fraction(20) * aliquot_ieq > rec_ieq:
        return {
            **base_deny,
            "verdict": "BLOCK_OFFGRID_GUARD_028_LOT_SPLIT_EXCEEDS_5PCT_CAP",
            "aliquot_fraction": _safe_display_float(aliquot_frac, 6),
        }
    if Fraction(50) * aliquot_ieq < rec_ieq:
        return {
            **base_deny,
            "verdict": "HOLD_OFFGRID_GUARD_028_ALIQUOT_BELOW_2PCT_REPRESENTATIVE_FLOOR",
            "aliquot_fraction": _safe_display_float(aliquot_frac, 6),
        }
    if "declared_aliquot_fraction" in payload and payload["declared_aliquot_fraction"] is not None:
        decl_frac = to_exact_fraction(payload["declared_aliquot_fraction"])
        if decl_frac is None:
            return {**base_deny, "verdict": "HOLD_INVALID_NUMERIC_INPUT"}
        if abs(decl_frac - aliquot_frac) > Fraction(1, 1_000_000):
            return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_ALIQUOT_FRACTION_MISMATCH"}
        in_band_actual = (Fraction(50) * aliquot_ieq >= rec_ieq) and (Fraction(20) * aliquot_ieq <= rec_ieq)
        in_band_decl = (Fraction(1, 50) <= decl_frac <= Fraction(1, 20))
        if in_band_actual != in_band_decl:
            return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_ALIQUOT_FRACTION_MISMATCH"}
    if total_ieq > Fraction(10**12):
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_INVALID_TOTAL_BATCH_IEQ"}

    if Fraction(20) * eta_rec < Fraction(19) * inc_eta:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_PAIRED_YIELD"}

    prec = payload.get("paired_potency_record")
    if not isinstance(prec, Mapping):
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_UNVERIFIED_PAIRED_EVIDENCE"}
    if not is_valid_identifier(prec.get("lot_id")) or prec["lot_id"] != lot_id:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_POTENCY_LOT_MISMATCH"}
    if prec.get("product_id") != product_id or prec.get("route") != route:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_STORE_SCOPE_MISMATCH"}
    if not is_authentic_sha256(prec.get("artifact_sha256")):
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_UNVERIFIED_PAIRED_EVIDENCE"}

    pot_keys = ("si1", "si2", "net2_over_net1", "low2_over_low1", "glucagon_fold", "gate_resp1_ocr_ratio")
    p_nums: Dict[str, Fraction] = {}
    for pk in pot_keys:
        pf = to_exact_fraction(prec.get(pk))
        if pf is None:
            return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_UNVERIFIED_PAIRED_EVIDENCE"}
        p_nums[pk] = pf
    if (
        p_nums["si1"] < Fraction(3)
        or p_nums["si1"] > Fraction(1000)
        or p_nums["si2"] < Fraction(2)
        or p_nums["si2"] > Fraction(1000)
        or p_nums["net2_over_net1"] < Fraction(9, 20)
        or p_nums["net2_over_net1"] > Fraction(100)
        or p_nums["low2_over_low1"] > Fraction(3, 2)
        or p_nums["low2_over_low1"] <= 0
        or p_nums["glucagon_fold"] < Fraction(2)
        or p_nums["glucagon_fold"] > Fraction(1000)
        or p_nums["gate_resp1_ocr_ratio"] > Fraction(1097, 1000)
        or p_nums["gate_resp1_ocr_ratio"] <= 0
    ):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_PAIRED_POTENCY"}

    if store_arg is None:
        return {
            **base_deny,
            "verdict": "SCREENING_ONLY_NON_AUTHORIZING",
            "offline_arithmetic_screen_passed": True,
            "authority_scope": "SCREENING_ONLY_NON_AUTHORIZING_PENDING_EVIDENCE_STORE",
            "product_id": product_id,
            "route": route,
            "lot_id": lot_id,
            "aliquot_fraction": round(float(aliquot_frac), 6),
            "allowed_band": "0.02_to_0.05",
        }

    store_handle, manifest, is_virtual, err = _load_evidence_store(store_arg)
    if err or store_handle is None or manifest is None:
        return {**base_deny, "verdict": f"HOLD_OFFGRID_GUARD_028_{err}"}

    y_disk, y_err = _resolve_store_artifact(store_handle, manifest, is_virtual, "yield", yrec["artifact_sha256"])
    if y_err or y_disk is None:
        return {**base_deny, "verdict": f"HOLD_OFFGRID_GUARD_028_{y_err}"}
    p_disk, p_err = _resolve_store_artifact(store_handle, manifest, is_virtual, "potency", prec["artifact_sha256"])
    if p_err or p_disk is None:
        return {**base_deny, "verdict": f"HOLD_OFFGRID_GUARD_028_{p_err}"}

    # Unconditional strict role & exact (product_id, route, lot_id) scope binding on BOTH archived artifacts
    if y_disk.get("record_role") != "EQUAL_INPUT_YIELD_RECORD" or p_disk.get("record_role") != "PAIRED_POTENCY_RECORD":
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ARCHIVE_ROLE_MISMATCH"}
    if y_disk.get("lot_id") != lot_id or p_disk.get("lot_id") != lot_id:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_STORE_ARTIFACT_LOT_MISMATCH"}
    if (
        y_disk.get("product_id") != product_id
        or p_disk.get("product_id") != product_id
        or y_disk.get("route") != route
        or p_disk.get("route") != route
    ):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_STORE_SCOPE_MISMATCH"}

    # Mandatory archived dose-accounting quantities decoded LOSSLESSLY as exact Decimal -> exact Fraction!
    d_dose: Dict[str, Fraction] = {}
    for req_dose_k in ("total_batch_ieq", "therapeutic_reserved_ieq", "overage_available_ieq", "qc_aliquot_ieq"):
        if req_dose_k not in y_disk:
            return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_ARCHIVE_MISSING_DOSE_ACCOUNTING"}
        of = to_exact_fraction(y_disk.get(req_dose_k))
        if of is None or of <= 0:
            return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_YIELD"}
        d_dose[req_dose_k] = of

    d_total = d_dose["total_batch_ieq"]
    d_ther = d_dose["therapeutic_reserved_ieq"]
    d_overage = d_dose["overage_available_ieq"]
    d_aliquot = d_dose["qc_aliquot_ieq"]

    # Complete lossless reconstruction of EVERY archived yield field (zero binary64 rounding!)
    if not is_strict_int(y_disk.get("starting_cells_n")) or y_disk["starting_cells_n"] <= 0:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_YIELD"}
    d_start = Fraction(y_disk["starting_cells_n"])
    d_rec_ieq = to_exact_fraction(y_disk.get("recoverable_viable_ieq"))
    d_eta = to_exact_fraction(y_disk.get("eta_recovery"))
    d_inc_eta = to_exact_fraction(y_disk.get("incumbent_comparator_eta_recovery"))
    if (
        d_rec_ieq is None
        or d_rec_ieq <= 0
        or d_eta is None
        or not (Fraction(0) < d_eta <= Fraction(1))
        or d_inc_eta is None
        or not (Fraction(0) < d_inc_eta <= Fraction(1))
    ):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_YIELD"}

    # Rerun ALL binding mass-balance, therapeutic-reserve, overage-only, physical, and [0.02, 0.05] band
    # predicates directly via exact rational cross-products on archived lossless tokens!
    if d_ther + d_overage > d_total or d_rec_ieq < d_ther + d_aliquot or d_rec_ieq < d_ther + d_overage or d_rec_ieq != d_total:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_MASS_BALANCE"}
    if d_ther < Fraction(500_000):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_SUBTHERAPEUTIC_RESERVE"}
    if d_aliquot > d_overage:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_DOSE_ENCROACHMENT"}
    d_aliquot_frac = d_aliquot / d_rec_ieq
    if Fraction(20) * d_aliquot > d_rec_ieq:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_LOT_SPLIT_EXCEEDS_5PCT_CAP"}
    if Fraction(50) * d_aliquot < d_rec_ieq:
        return {**base_deny, "verdict": "HOLD_OFFGRID_GUARD_028_ALIQUOT_BELOW_2PCT_REPRESENTATIVE_FLOOR"}
    if d_total > Fraction(10**12):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_YIELD"}

    if d_start < Fraction(500) * d_rec_ieq:
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_YIELD"}
    if not (Fraction(500) * d_rec_ieq <= d_start * d_eta <= Fraction(5000) * d_rec_ieq) or (
        Fraction(20) * d_eta < Fraction(19) * d_inc_eta
    ):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_YIELD"}

    # EXACT rational equality between archived dose/yield quantities and caller payload (ZERO tolerance slack!)
    if (
        d_total != total_ieq
        or d_ther != ther_ieq
        or d_overage != overage_ieq
        or d_aliquot != aliquot_ieq
        or d_start != start_cells
        or d_rec_ieq != rec_ieq
        or d_eta != eta_rec
        or d_inc_eta != inc_eta
    ):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ARCHIVED_EVIDENCE_CONFLICT"}

    # Complete lossless reconstruction of EVERY archived potency field
    d_pot: Dict[str, Fraction] = {}
    for pk in pot_keys:
        dpf = to_exact_fraction(p_disk.get(pk))
        if dpf is None:
            return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_POTENCY"}
        d_pot[pk] = dpf
    if (
        d_pot["si1"] < Fraction(3)
        or d_pot["si1"] > Fraction(1000)
        or d_pot["si2"] < Fraction(2)
        or d_pot["si2"] > Fraction(1000)
        or d_pot["net2_over_net1"] < Fraction(9, 20)
        or d_pot["net2_over_net1"] > Fraction(100)
        or d_pot["low2_over_low1"] > Fraction(3, 2)
        or d_pot["low2_over_low1"] <= 0
        or d_pot["glucagon_fold"] < Fraction(2)
        or d_pot["glucagon_fold"] > Fraction(1000)
        or d_pot["gate_resp1_ocr_ratio"] > Fraction(1097, 1000)
        or d_pot["gate_resp1_ocr_ratio"] <= 0
    ):
        return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_POTENCY"}

    for pk in pot_keys:
        if d_pot[pk] != p_nums[pk]:
            return {**base_deny, "verdict": "BLOCK_OFFGRID_GUARD_028_ARCHIVED_EVIDENCE_CONFLICT"}

    if is_virtual:
        return {
            **base_deny,
            "verdict": "TEST_VIRTUAL_STORE_ALIQUOT_SCREEN_NON_AUTHORIZING",
            "screening_authorized": False,
            "offline_arithmetic_screen_passed": True,
            "aliquot_archive_reconciled": True,
            "evidence_store_verified": True,
            "test_mode_non_authorizing": True,
            "authority_scope": "TEST_VIRTUAL_STORE_NON_AUTHORIZING",
            "product_id": product_id,
            "route": route,
            "lot_id": lot_id,
            "aliquot_fraction": round(float(d_aliquot_frac), 6),
            "allowed_band": "0.02_to_0.05",
        }

    # Caller-supplied on-disk directories are NOT independently provisioned trust authorities -> strictly non-authorizing!
    return {
        **base_deny,
        "verdict": "OFFLINE_ALIQUOT_ARCHIVE_RECONCILED_NON_AUTHORIZING",
        "screening_authorized": False,
        "offline_arithmetic_screen_passed": True,
        "aliquot_archive_reconciled": True,
        "evidence_store_verified": True,
        "test_mode_non_authorizing": False,
        "authority_scope": "OFFLINE_CALLER_DIRECTORY_NON_AUTHORIZING_PENDING_TRUST_ROOT",
        "product_id": product_id,
        "route": route,
        "lot_id": lot_id,
        "aliquot_fraction": round(float(d_aliquot_frac), 6),
        "allowed_band": "0.02_to_0.05",
    }


def evaluate_offgrid_guard_028_clinical_adoption(payload: Any) -> Dict[str, Any]:
    """
    PERMANENTLY SCREENING-ONLY Stage-0 OFFGRID_GUARD_028 sample-size & Clopper-Pearson U95 design screen.
    Computes exact Clopper-Pearson binary-failure upper confidence bounds and exact-rational continuous
    non-inferiority threshold screens (>= 0.995). NEVER adjudicates full Rule S8 (absolute Z1/Z2/RefAdult
    floors, unit normalization, conditional clock comparison) or Gate 0V composite clinical release —
    both belong exclusively to live owning evaluators once physical Stage-0 lot data exist
    (full_owning_rule_s8_adjudicated=False, clinical_adoption_authorized=False ALWAYS).
    """
    base = {
        "status": "HOLD",
        "stage0_continuous_ni_screen_passed": False,
        "binary_power_screen_met": False,
        "full_owning_rule_s8_adjudicated": False,
        "binary_harm_u95_certified": False,
        "adoption_authorized": False,
        "clinical_adoption_authorized": False,
        "qualification_authorized": False,
        "release_authorizing": False,
        "physical_qualification_complete": False,
        "pre_lab_offline_screening_only": True,
        "independent_trust_root_provisioned": PRELAB_INDEPENDENT_TRUST_ROOT_PROVISIONED,
        "authority_scope": "STAGE0_SAMPLE_SIZE_AND_DESIGN_SCREEN_ONLY_NON_AUTHORIZING",
        "rule_id": GUARDRAIL_NAMESPACE,
    }
    if not isinstance(payload, Mapping):
        return {**base, "verdict": "HOLD_INVALID_PAYLOAD_TYPE"}

    n_blocks = payload.get("n_paired_blocks")
    k_fail = payload.get("k_binary_failures")
    pot_l95_f = to_exact_fraction(payload.get("continuous_potency_l95_t"))
    yld_l95_f = to_exact_fraction(payload.get("continuous_yield_l95_t"))
    s8_ok = payload.get("two_pulse_rule_s8_passed")
    claim_bin = payload.get("claim_binary_harm_u95_le_0p5pct", True)

    if (
        not is_strict_int(n_blocks)
        or not is_strict_int(k_fail)
        or n_blocks <= 0
        or n_blocks > 10_000_000
        or k_fail < 0
        or k_fail > n_blocks
    ):
        return {**base, "verdict": "HOLD_INVALID_COUNT_INPUTS"}
    if (
        pot_l95_f is None
        or yld_l95_f is None
        or pot_l95_f <= 0
        or yld_l95_f <= 0
        or pot_l95_f > Fraction(100)
        or yld_l95_f > Fraction(10)
    ):
        return {**base, "verdict": "HOLD_INVALID_CONTINUOUS_L95"}
    if not isinstance(s8_ok, bool) or not isinstance(claim_bin, bool):
        return {**base, "verdict": "HOLD_INVALID_BOOLEAN_FLAG"}

    if k_fail >= 1:
        return {**base, "status": "BLOCK", "verdict": "BLOCK_OFFGRID_GUARD_028_OBSERVED_INCUMBENT_FAILURE"}
    if n_blocks < 6:
        return {**base, "verdict": "HOLD_OFFGRID_GUARD_028_INSUFFICIENT_PAIRED_BLOCKS"}
    if not s8_ok:
        return {**base, "verdict": "HOLD_OFFGRID_GUARD_028_MISSING_RULE_S8_PASS"}
    if pot_l95_f < Fraction(995, 1000) or yld_l95_f < Fraction(995, 1000):
        return {**base, "status": "BLOCK", "verdict": "BLOCK_OFFGRID_GUARD_028_CONTINUOUS_LOSS_EXCEEDS_0P5PCT"}

    u95_binary = 1.0 - (0.05 ** (1.0 / n_blocks))
    req_n = 598
    if claim_bin and n_blocks < req_n:
        return {
            **base,
            "status": "HOLD",
            "stage0_continuous_ni_screen_passed": True,
            "verdict": "HOLD_OFFGRID_GUARD_028_BINARY_HARM_U95_UNDERPOWERED",
            "u95_binary_pct": round(u95_binary * 100.0, 4),
            "required_n_for_0p5pct_u95": req_n,
        }
    if not claim_bin:
        return {
            **base,
            "status": "SCREENING_ELIGIBLE_PENDING_OWNING_GATE",
            "stage0_continuous_ni_screen_passed": True,
            "verdict": "SCREENING_ELIGIBLE_STAGE0_CONTINUOUS_NI_PENDING_OWNING_GATE",
            "u95_binary_pct": round(u95_binary * 100.0, 4),
            "required_n_for_0p5pct_u95": req_n,
        }
    return {
        **base,
        "status": "SCREENING_ELIGIBLE_PENDING_OWNING_GATE",
        "stage0_continuous_ni_screen_passed": True,
        "binary_power_screen_met": True,
        "full_owning_rule_s8_adjudicated": False,
        "binary_harm_u95_certified": False,
        "clinical_adoption_authorized": False,
        "verdict": "SCREENING_ELIGIBLE_PENDING_OWNING_GATE",
        "owning_adjudicators_required_post_data": [
            "scripts/wetlab_contract.py (complete Rule S8 absolute Z1/Z2/RefAdult floors & unit normalization)",
            "scripts/evaluate_gate0v_composite_release.py (Gate 0V composite clinical release)",
        ],
        "u95_binary_pct": round(u95_binary * 100.0, 4),
        "required_n_for_0p5pct_u95": req_n,
    }


def verify_offgrid_guard_028_prelab_owning_boundary(openislet_root: Path) -> Dict[str, Any]:
    """
    Crisp pre-lab OFFGRID_GUARD_028 owning-gate boundary & Clopper-Pearson sample-size verification:
      - Verifies exact Clopper-Pearson thresholds: U95(0, 6) = 39.3038%, n_min = 598,
        U95(0, 597) = 0.5005% (> 0.5%) vs U95(0, 598) = 0.4997% (<= 0.5%).
      - Performs static read-once SHA-256 + AST inspection of scripts/evaluate_gate0v_composite_release.py
        ONLY (zero unpinned transitive execution!), confirming physical_qualification_complete=False.
      - Transparently marks full_owning_rule_s8_adjudicated=False and all clinical/release authority
        flags False: complete 598-lot Rule S8 & Gate 0V adjudication belongs exclusively to live
        owning evaluators once physical Stage-0 lot data exist.
    """
    boundary = inspect_pinned_composite_release_boundary(openislet_root)
    u95_6 = 1.0 - (0.05 ** (1.0 / 6.0))
    u95_597 = 1.0 - (0.05 ** (1.0 / 597.0))
    u95_598 = 1.0 - (0.05 ** (1.0 / 598.0))
    req_n = math.ceil(math.log(0.05) / math.log(0.995))
    require(req_n == 598, f"Unexpected Clopper-Pearson n_min: {req_n}")
    require(
        (199**597) * 20 > (200**597) and (199**598) * 20 <= (200**598),
        "Exact integer Clopper-Pearson boundary proof at 597->598 failed",
    )
    require(u95_597 > 0.005 and u95_598 <= 0.005, "Clopper-Pearson boundary transition at 597->598 failed")
    return {
        "rule_id": GUARDRAIL_NAMESPACE,
        "verdict": "HOLD_PRELAB_STAGE0_DESIGN_SCREEN_ONLY_PENDING_LIVE_OWNING_DATA",
        "owning_gate_script": boundary["owning_gate_script"],
        "owning_gate_sha256": boundary["owning_gate_sha256"],
        "boundary_verification_method": boundary["verification_method"],
        "production_owning_gate_boundary_verified": True,
        "production_owning_gate_runtime_executed": False,
        "owner_physical_qualification_complete_hardcoded_false": True,
        "full_owning_rule_s8_adjudicated": False,
        "adoption_authorized": False,
        "clinical_adoption_authorized": False,
        "binary_harm_u95_certified": False,
        "qualification_authorized": False,
        "release_authorizing": False,
        "physical_qualification_complete": False,
        "pre_lab_offline_screening_only": True,
        "independent_trust_root_provisioned": PRELAB_INDEPENDENT_TRUST_ROOT_PROVISIONED,
        "clopper_pearson_u95_0_of_6_pct": round(u95_6 * 100.0, 4),
        "clopper_pearson_u95_0_of_597_pct": round(u95_597 * 100.0, 4),
        "clopper_pearson_u95_0_of_598_pct": round(u95_598 * 100.0, 4),
        "required_n_for_0p5pct_u95": req_n,
        "owning_adjudicators_required_post_data": [
            "scripts/wetlab_contract.py (Rule S8 absolute Z1/Z2/RefAdult floors & unit normalization)",
            "scripts/evaluate_gate0v_composite_release.py (Gate 0V composite clinical release)",
        ],
    }


def _make_exp_tracer_trace(tau_min: float, span_min: float = 20.0, dt_early: float = 0.5, dt_late: float = 1.0, scale: float = 1.0) -> Tuple[List[Dict[str, float]], float]:
    times: List[float] = []
    t = 0.0
    while t < 5.0 - 1e-9:
        times.append(round(t, 6))
        t += dt_early
    t = 5.0
    while t <= span_min + 1e-9:
        times.append(round(t, 6))
        t += dt_late
    c_base = 2.0
    c_plat = 102.0
    trace = [{"t_min": tv, "conc": round(c_base + (c_plat - c_base) * scale * math.exp(-tv / tau_min), 6)} for tv in times]
    area = 0.0
    for i in range(len(trace) - 1):
        e0 = trace[i]["conc"] - c_base
        e1 = trace[i + 1]["conc"] - c_base
        area += 0.5 * (e0 + e1) * (trace[i + 1]["t_min"] - trace[i]["t_min"])
    return trace, round(area, 6)


def _add_virtual_artifact(vstore: Dict[str, bytes], manifest_arts: Dict[str, str], filename: str, obj: Dict[str, Any]) -> str:
    raw = (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    digest = hashlib.sha256(raw).hexdigest()
    vstore[filename] = raw
    manifest_arts[digest] = filename
    return digest


def run_policy_and_tracer_self_tests(
    dec134_evaluator: Callable[..., Dict[str, Any]],
    openislet_root: Path,
) -> Dict[str, int]:
    """100% IN-MEMORY self-test suite (ZERO disk writes, ZERO tempfile calls)."""
    vstore: Dict[str, bytes] = {}
    m_arts: Dict[str, str] = {}
    cand_prod = "ISLET1_DESIGN_D1B_LEAN_K2"
    cand_route = "R3P"
    cand_lot = "LOT-D-0001"

    # Build virtual artifacts for aliquot tests (complete role/scope-bound yield + mandatory dose accounting + potency)
    y_art_obj = {
        "record_role": "EQUAL_INPUT_YIELD_RECORD",
        "product_id": cand_prod,
        "route": cand_route,
        "lot_id": "LOT-D-001",
        "total_batch_ieq": 525_000.0,
        "therapeutic_reserved_ieq": 500_000.0,
        "overage_available_ieq": 25_000.0,
        "qc_aliquot_ieq": 15_750.0,
        "starting_cells_n": 900_000_000,
        "recoverable_viable_ieq": 525_000.0,
        "eta_recovery": 0.9333,
        "incumbent_comparator_eta_recovery": 0.9400,
    }
    y_sha = _add_virtual_artifact(vstore, m_arts, "yield_lot_d001.json", y_art_obj)
    p_art_obj = {
        "record_role": "PAIRED_POTENCY_RECORD",
        "product_id": cand_prod,
        "route": cand_route,
        "lot_id": "LOT-D-001",
        "si1": 4.8,
        "si2": 2.9,
        "net2_over_net1": 0.62,
        "low2_over_low1": 1.15,
        "glucagon_fold": 2.6,
        "gate_resp1_ocr_ratio": 1.02,
    }
    p_sha = _add_virtual_artifact(vstore, m_arts, "potency_lot_d001.json", p_art_obj)

    y_art_2pct = {**y_art_obj, "qc_aliquot_ieq": 10_500.0}
    y_sha_2pct = _add_virtual_artifact(vstore, m_arts, "yield_lot_d001_2pct.json", y_art_2pct)
    y_art_530 = {
        **y_art_obj,
        "total_batch_ieq": 530_000.0,
        "overage_available_ieq": 30_000.0,
        "qc_aliquot_ieq": 26_500.0,
        "recoverable_viable_ieq": 530_000.0,
        "starting_cells_n": 908_000_000,
    }
    y_sha_530 = _add_virtual_artifact(vstore, m_arts, "yield_lot_d001_530k.json", y_art_530)

    # Negative aliquot archives: missing dose accounting, adverse subtherapeutic reserve, adverse yield/potency,
    # AND raw-JSON lossless edge tokens just outside [2.0%, 5.0%] (including tokens that round to exact
    # 10500.0 / 26500.0 under IEEE-754 binary64!).
    y_no_dose_obj = {k: v for k, v in y_art_obj.items() if k not in ("therapeutic_reserved_ieq", "overage_available_ieq", "qc_aliquot_ieq")}
    y_no_dose_sha = _add_virtual_artifact(vstore, m_arts, "yield_missing_dose.json", y_no_dose_obj)
    y_subther_sha = _add_virtual_artifact(vstore, m_arts, "yield_subther.json", {**y_art_obj, "therapeutic_reserved_ieq": 400_000.0, "overage_available_ieq": 125_000.0})
    y_adverse_sha = _add_virtual_artifact(vstore, m_arts, "yield_adverse.json", {**y_art_obj, "starting_cells_n": 100, "eta_recovery": 0.10})
    p_adverse_sha = _add_virtual_artifact(vstore, m_arts, "potency_adverse.json", {**p_art_obj, "si1": 1.0, "glucagon_fold": 0.5, "gate_resp1_ocr_ratio": 1.4})
    p_conflict_sha = _add_virtual_artifact(vstore, m_arts, "potency_conflict.json", {**p_art_obj, "si1": 4.2})
    p_tampered_sha = _add_virtual_artifact(vstore, m_arts, "potency_tampered.json", {**p_art_obj, "si2": 2.91})
    vstore["potency_tampered.json"] = vstore["potency_tampered.json"] + b" "
    unreg_pot_sha = hashlib.sha256(b"unregistered_potency_artifact_v2").hexdigest()

    def _add_raw_json_virtual_artifact(filename: str, raw_text: str) -> str:
        raw_b = raw_text.encode("utf-8")
        dig = hashlib.sha256(raw_b).hexdigest()
        vstore[filename] = raw_b
        m_arts[dig] = filename
        return dig

    y_edge_below_2pct_sha = _add_raw_json_virtual_artifact(
        "yield_edge_below_2pct.json",
        json.dumps(y_art_2pct, indent=2, sort_keys=True).replace("10500.0", "10499.999999999999") + "\n",
    )
    y_edge_above_5pct_sha = _add_raw_json_virtual_artifact(
        "yield_edge_above_5pct.json",
        json.dumps(y_art_530, indent=2, sort_keys=True).replace("26500.0", "26500.000000000001") + "\n",
    )
    y_edge_below_2pct_subulp_sha = _add_raw_json_virtual_artifact(
        "yield_edge_below_2pct_subulp.json",
        json.dumps(y_art_2pct, indent=2, sort_keys=True).replace("10500.0", "10499.9999999999999999") + "\n",
    )
    y_edge_above_5pct_subulp_sha = _add_raw_json_virtual_artifact(
        "yield_edge_above_5pct_subulp.json",
        json.dumps(y_art_530, indent=2, sort_keys=True).replace("26500.0", "26500.0000000000000001") + "\n",
    )
    # Duplicate-key JSON rejection probes (top-level & nested keys in archived artifacts & manifest)
    y_dup_key_sha = _add_raw_json_virtual_artifact(
        "yield_dup_key.json",
        '{"record_role": "EQUAL_INPUT_YIELD_RECORD", "product_id": "ISLET1_DESIGN_D1B_LEAN_K2", '
        '"route": "R3P", "lot_id": "LOT-D-001", "total_batch_ieq": 525000.0, '
        '"therapeutic_reserved_ieq": 500000.0, "overage_available_ieq": 25000.0, '
        '"qc_aliquot_ieq": 500000.0, "qc_aliquot_ieq": 15750.0, "starting_cells_n": 900000000, '
        '"recoverable_viable_ieq": 525000.0, "eta_recovery": 0.9333, '
        '"incumbent_comparator_eta_recovery": 0.9400}\n',
    )
    p_nested_dup_sha = _add_raw_json_virtual_artifact(
        "potency_nested_dup.json",
        '{"record_role": "PAIRED_POTENCY_RECORD", "product_id": "ISLET1_DESIGN_D1B_LEAN_K2", '
        '"route": "R3P", "lot_id": "LOT-D-001", "si1": 4.8, "si2": 2.9, '
        '"net2_over_net1": 0.62, "low2_over_low1": 1.15, "glucagon_fold": 2.6, '
        '"gate_resp1_ocr_ratio": 1.02, "meta": {"status": "FAIL", "status": "PASS"}}\n',
    )

    vstore["store_manifest.json"] = (json.dumps({"artifacts": m_arts}, indent=2, sort_keys=True) + "\n").encode("utf-8")
    vstore_dup_manifest = dict(vstore)
    vstore_dup_manifest["store_manifest.json"] = (
        '{"artifacts": {}, "artifacts": ' + json.dumps(m_arts, sort_keys=True) + "}\n"
    ).encode("utf-8")

    # (1) OFFGRID_GUARD_028 Design D Aliquot Tests (35 cases — 100% in-memory, lossless Decimal & dup-key safe)
    valid_aliquot = {
        "product_id": cand_prod,
        "route": cand_route,
        "lot_id": "LOT-D-001",
        "paired_full_dose_lot_id": "LOT-D-001",
        "total_batch_ieq": 525_000.0,
        "therapeutic_reserved_ieq": 500_000.0,
        "overage_available_ieq": 25_000.0,
        "qc_aliquot_ieq": 15_750.0,
        "declared_aliquot_fraction": 0.03,
        "equal_input_yield_record": {**y_art_obj, "artifact_sha256": y_sha},
        "paired_potency_record": {**p_art_obj, "artifact_sha256": p_sha},
    }
    aliquot_cases: List[Tuple[str, Any, Optional[Mapping[str, bytes]], bool, bool, str]] = [
        ("A01_unbound_offline_non_authorizing", valid_aliquot, None, False, False, "SCREENING_ONLY_NON_AUTHORIZING"),
        ("A02_virtual_store_3pct_reconciled_non_authorizing", valid_aliquot, vstore, True, True, "TEST_VIRTUAL_STORE_ALIQUOT_SCREEN_NON_AUTHORIZING"),
        ("A03_virtual_store_exact_2pct_lower_boundary", {**valid_aliquot, "qc_aliquot_ieq": 10_500.0, "declared_aliquot_fraction": 0.02, "equal_input_yield_record": {**y_art_2pct, "artifact_sha256": y_sha_2pct}}, vstore, True, True, "TEST_VIRTUAL_STORE_ALIQUOT_SCREEN_NON_AUTHORIZING"),
        ("A04_virtual_store_exact_5pct_upper_boundary", {**valid_aliquot, "total_batch_ieq": 530_000.0, "overage_available_ieq": 30_000.0, "qc_aliquot_ieq": 26_500.0, "declared_aliquot_fraction": 0.05, "equal_input_yield_record": {**y_art_530, "artifact_sha256": y_sha_530}}, vstore, True, True, "TEST_VIRTUAL_STORE_ALIQUOT_SCREEN_NON_AUTHORIZING"),
        ("A05_hold_1p999pct_below_2pct", {**valid_aliquot, "qc_aliquot_ieq": 10_494.75, "declared_aliquot_fraction": 0.01999}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ALIQUOT_BELOW_2PCT_REPRESENTATIVE_FLOOR"),
        ("A06_hold_1p999999pct_no_epsilon_slack", {**valid_aliquot, "qc_aliquot_ieq": 10_499.99, "declared_aliquot_fraction": None}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ALIQUOT_BELOW_2PCT_REPRESENTATIVE_FLOOR"),
        ("A07_block_5050_therapeutic_split", {**valid_aliquot, "total_batch_ieq": 1_000_000.0, "overage_available_ieq": 500_000.0, "qc_aliquot_ieq": 500_000.0, "declared_aliquot_fraction": 0.50, "equal_input_yield_record": {**y_art_obj, "recoverable_viable_ieq": 1_000_000.0, "starting_cells_n": 1_700_000_000, "artifact_sha256": y_sha}}, None, False, False, "BLOCK_OFFGRID_GUARD_028_LOT_SPLIT_EXCEEDS_5PCT_CAP"),
        ("A08_block_1_ieq_claiming_520k_lot", {**valid_aliquot, "total_batch_ieq": 520_000.0, "overage_available_ieq": 20_000.0, "qc_aliquot_ieq": 10_400.0, "declared_aliquot_fraction": 0.02, "equal_input_yield_record": {**y_art_obj, "starting_cells_n": 1, "recoverable_viable_ieq": 1.0, "artifact_sha256": y_sha}}, None, False, False, "BLOCK_OFFGRID_GUARD_028_LOT_MASS_BALANCE_MISMATCH"),
        ("A09_block_1_starting_cell_claiming_525k", {**valid_aliquot, "equal_input_yield_record": {**y_art_obj, "starting_cells_n": 1, "artifact_sha256": y_sha}}, None, False, False, "BLOCK_OFFGRID_GUARD_028_PHYSICAL_CELL_IEQ_VIOLATION"),
        ("A10_block_adverse_archived_yield_with_favorable_summary", {**valid_aliquot, "equal_input_yield_record": {**y_art_obj, "artifact_sha256": y_adverse_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_YIELD"),
        ("A11_block_adverse_archived_potency_si1_gcg_ocr", {**valid_aliquot, "paired_potency_record": {**p_art_obj, "artifact_sha256": p_adverse_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_POTENCY"),
        ("A12_block_archived_vs_summary_potency_conflict", {**valid_aliquot, "paired_potency_record": {**p_art_obj, "artifact_sha256": p_conflict_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_ARCHIVED_EVIDENCE_CONFLICT"),
        ("A13_hold_bare_boolean_without_paired_potency", {k: v for k, v in valid_aliquot.items() if k != "paired_potency_record"} | {"two_pulse_gsis_verified": True}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_UNVERIFIED_PAIRED_EVIDENCE"),
        ("A14_hold_placeholder_sha256_potency", {**valid_aliquot, "paired_potency_record": {**p_art_obj, "artifact_sha256": "0" * 64}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_UNVERIFIED_PAIRED_EVIDENCE"),
        ("A15_block_adverse_inline_potency_si2_1p5", {**valid_aliquot, "paired_potency_record": {**p_art_obj, "si2": 1.5, "artifact_sha256": p_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_ADVERSE_PAIRED_POTENCY"),
        ("A16_block_lot_id_mismatch", {**valid_aliquot, "paired_full_dose_lot_id": "LOT-D-999"}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_LOT_ID_MISMATCH"),
        ("A17_hold_newline_suffixed_lot_id", {**valid_aliquot, "lot_id": "LOT-D-001\n", "paired_full_dose_lot_id": "LOT-D-001\n"}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_MISSING_OR_INVALID_LOT_ID"),
        ("A18_block_therapeutic_encroachment", {**valid_aliquot, "overage_available_ieq": 10_000.0, "qc_aliquot_ieq": 15_750.0}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_THERAPEUTIC_DOSE_ENCROACHMENT"),
        ("A19_block_clinical_adoption_from_aliquot", {**valid_aliquot, "request_clinical_adoption": True}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_QC_ALIQUOT_CANNOT_AUTHORIZE_CLINICAL_ADOPTION"),
        ("A20_hold_unregistered_store_digest", {**valid_aliquot, "paired_potency_record": {**p_art_obj, "artifact_sha256": unreg_pot_sha}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ARTIFACT_NOT_REGISTERED_IN_STORE_POTENCY"),
        ("A21_hold_tampered_store_bytes", {**valid_aliquot, "paired_potency_record": {**p_art_obj, "artifact_sha256": p_tampered_sha}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ARTIFACT_RAW_BYTES_SHA256_MISMATCH_POTENCY"),
        ("A22_hold_nan_ieq", {**valid_aliquot, "qc_aliquot_ieq": float("nan")}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_INVALID_QC_ALIQUOT_IEQ"),
        ("A23_hold_non_dict_input", ["not", "a", "dict"], vstore, False, False, "HOLD_INVALID_PAYLOAD_TYPE"),
        ("A24_hold_archive_missing_dose_accounting", {**valid_aliquot, "equal_input_yield_record": {**y_art_obj, "artifact_sha256": y_no_dose_sha}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ARCHIVE_MISSING_DOSE_ACCOUNTING"),
        ("A25_block_same_archive_reused_for_different_withdrawal", {**valid_aliquot, "qc_aliquot_ieq": 10_500.0, "declared_aliquot_fraction": 0.02, "equal_input_yield_record": {**y_art_obj, "artifact_sha256": y_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_ARCHIVED_EVIDENCE_CONFLICT"),
        ("A26_block_same_archive_reused_across_routes", {**valid_aliquot, "route": "R1", "equal_input_yield_record": {**y_art_obj, "route": "R1", "artifact_sha256": y_sha}, "paired_potency_record": {**p_art_obj, "route": "R1", "artifact_sha256": p_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_STORE_SCOPE_MISMATCH"),
        ("A27_hold_missing_product_or_route_on_payload", {k: v for k, v in valid_aliquot.items() if k != "route"}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_MISSING_PRODUCT_OR_ROUTE"),
        ("A28_block_adverse_archived_subtherapeutic_reserve", {**valid_aliquot, "equal_input_yield_record": {**y_art_obj, "artifact_sha256": y_subther_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_ADVERSE_ARCHIVED_SUBTHERAPEUTIC_RESERVE"),
        ("A29_hold_lossless_archived_just_below_2pct", {**valid_aliquot, "qc_aliquot_ieq": 10_500.0, "declared_aliquot_fraction": 0.02, "equal_input_yield_record": {**y_art_2pct, "artifact_sha256": y_edge_below_2pct_sha}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ALIQUOT_BELOW_2PCT_REPRESENTATIVE_FLOOR"),
        ("A30_block_lossless_archived_just_above_5pct", {**valid_aliquot, "total_batch_ieq": 530_000.0, "overage_available_ieq": 30_000.0, "qc_aliquot_ieq": 26_500.0, "declared_aliquot_fraction": 0.05, "equal_input_yield_record": {**y_art_530, "artifact_sha256": y_edge_above_5pct_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_LOT_SPLIT_EXCEEDS_5PCT_CAP"),
        ("A31_hold_lossless_archived_sub_ulp_below_2pct", {**valid_aliquot, "qc_aliquot_ieq": 10_500.0, "declared_aliquot_fraction": 0.02, "equal_input_yield_record": {**y_art_2pct, "artifact_sha256": y_edge_below_2pct_subulp_sha}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ALIQUOT_BELOW_2PCT_REPRESENTATIVE_FLOOR"),
        ("A32_block_lossless_archived_sub_ulp_above_5pct", {**valid_aliquot, "total_batch_ieq": 530_000.0, "overage_available_ieq": 30_000.0, "qc_aliquot_ieq": 26_500.0, "declared_aliquot_fraction": 0.05, "equal_input_yield_record": {**y_art_530, "artifact_sha256": y_edge_above_5pct_subulp_sha}}, vstore, False, False, "BLOCK_OFFGRID_GUARD_028_LOT_SPLIT_EXCEEDS_5PCT_CAP"),
        ("A33_hold_duplicate_key_archived_yield_json", {**valid_aliquot, "equal_input_yield_record": {**y_art_obj, "artifact_sha256": y_dup_key_sha}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ARTIFACT_INVALID_JSON_YIELD"),
        ("A34_hold_nested_duplicate_key_archived_potency_json", {**valid_aliquot, "paired_potency_record": {**p_art_obj, "artifact_sha256": p_nested_dup_sha}}, vstore, False, False, "HOLD_OFFGRID_GUARD_028_ARTIFACT_INVALID_JSON_POTENCY"),
        ("A35_hold_duplicate_key_store_manifest_json", valid_aliquot, vstore_dup_manifest, False, False, "HOLD_OFFGRID_GUARD_028_STORE_MANIFEST_INVALID_JSON"),
        ("A36_block_5050_split_even_with_conflicting_0p05_declared_fraction", {**valid_aliquot, "total_batch_ieq": 1_000_000.0, "overage_available_ieq": 500_000.0, "qc_aliquot_ieq": 500_000.0, "declared_aliquot_fraction": 0.05, "equal_input_yield_record": {**y_art_obj, "recoverable_viable_ieq": 1_000_000.0, "starting_cells_n": 1_700_000_000, "artifact_sha256": y_sha}}, None, False, False, "BLOCK_OFFGRID_GUARD_028_LOT_SPLIT_EXCEEDS_5PCT_CAP"),
        ("A37_block_5050_split_even_with_malformed_declared_fraction", {**valid_aliquot, "total_batch_ieq": 1_000_000.0, "overage_available_ieq": 500_000.0, "qc_aliquot_ieq": 500_000.0, "declared_aliquot_fraction": "bad", "equal_input_yield_record": {**y_art_obj, "recoverable_viable_ieq": 1_000_000.0, "starting_cells_n": 1_700_000_000, "artifact_sha256": y_sha}}, None, False, False, "BLOCK_OFFGRID_GUARD_028_LOT_SPLIT_EXCEEDS_5PCT_CAP"),
        ("A38_hold_in_band_3pct_with_conflicting_0p04_declared_fraction", {**valid_aliquot, "declared_aliquot_fraction": 0.04}, None, False, False, "HOLD_OFFGRID_GUARD_028_ALIQUOT_FRACTION_MISMATCH"),
    ]
    for tname, inp, st, exp_rec, exp_ev, exp_verdict in aliquot_cases:
        out = evaluate_offgrid_guard_028_design_d_aliquot(inp, evidence_store=st)
        require(
            out["aliquot_archive_reconciled"] is exp_rec
            and out["evidence_store_verified"] is exp_ev
            and out["screening_authorized"] is False
            and out["adoption_authorized"] is False
            and out["clinical_adoption_authorized"] is False
            and out["qualification_authorized"] is False
            and out["release_authorizing"] is False
            and out["physical_qualification_complete"] is False
            and out["pre_lab_offline_screening_only"] is True
            and out["verdict"] == exp_verdict,
            f"Aliquot test {tname} failed: {out}",
        )

    # (2) Stage-0 Clopper-Pearson Sample-Size & Continuous NI Design Screen (9 cases — NEVER authorizes!)
    five_scalar_n598 = {
        "n_paired_blocks": 598,
        "k_binary_failures": 0,
        "continuous_potency_l95_t": Decimal("0.9980"),
        "continuous_yield_l95_t": Decimal("0.9980"),
        "two_pulse_rule_s8_passed": True,
        "claim_binary_harm_u95_le_0p5pct": True,
    }
    standalone_adoption_cases = [
        ("C01_hold_n6_k0_binary_u95_39p3pct", {**five_scalar_n598, "n_paired_blocks": 6}, "HOLD_OFFGRID_GUARD_028_BINARY_HARM_U95_UNDERPOWERED"),
        ("C02_screen_stage0_continuous_ni_only", {**five_scalar_n598, "n_paired_blocks": 6, "claim_binary_harm_u95_le_0p5pct": False}, "SCREENING_ELIGIBLE_STAGE0_CONTINUOUS_NI_PENDING_OWNING_GATE"),
        ("C03_block_k1_failure", {**five_scalar_n598, "n_paired_blocks": 6, "k_binary_failures": 1}, "BLOCK_OFFGRID_GUARD_028_OBSERVED_INCUMBENT_FAILURE"),
        ("C04_block_continuous_loss_gt_0p5pct", {**five_scalar_n598, "n_paired_blocks": 6, "continuous_potency_l95_t": 0.990}, "BLOCK_OFFGRID_GUARD_028_CONTINUOUS_LOSS_EXCEEDS_0P5PCT"),
        ("C05_unbound_5_scalars_n598_NEVER_authorizes", five_scalar_n598, "SCREENING_ELIGIBLE_PENDING_OWNING_GATE"),
        ("C06_block_exact_decimal_0p99499999999999999_below_0p995", {**five_scalar_n598, "continuous_potency_l95_t": Decimal("0.99499999999999999")}, "BLOCK_OFFGRID_GUARD_028_CONTINUOUS_LOSS_EXCEEDS_0P5PCT"),
        ("C07_hold_impossible_potency_l95_1e500", {**five_scalar_n598, "continuous_potency_l95_t": Decimal("1e500")}, "HOLD_INVALID_CONTINUOUS_L95"),
        ("C08_hold_impossible_yield_l95_1e500", {**five_scalar_n598, "continuous_yield_l95_t": Decimal("1e500")}, "HOLD_INVALID_CONTINUOUS_L95"),
        ("C09_hold_impossible_n_blocks_10p500", {**five_scalar_n598, "n_paired_blocks": 10**500}, "HOLD_INVALID_COUNT_INPUTS"),
    ]
    for tname, inp, exp_verdict in standalone_adoption_cases:
        out = evaluate_offgrid_guard_028_clinical_adoption(inp)
        require(
            out["adoption_authorized"] is False
            and out["clinical_adoption_authorized"] is False
            and out["full_owning_rule_s8_adjudicated"] is False
            and out["binary_harm_u95_certified"] is False
            and out["release_authorizing"] is False
            and out["physical_qualification_complete"] is False
            and out["verdict"] == exp_verdict,
            f"Standalone adoption test {tname} failed: {out}",
        )
    c1 = evaluate_offgrid_guard_028_clinical_adoption(standalone_adoption_cases[0][1])
    require(abs(c1["u95_binary_pct"] - 39.3038) <= 0.001 and c1["required_n_for_0p5pct_u95"] == 598, "U95(0,6) Clopper-Pearson check failed")

    # (3) Static Pre-Lab Owning-Gate Boundary & Pinned-Script Integrity Checks (4 checks, zero transitive exec!)
    boundary_res = verify_offgrid_guard_028_prelab_owning_boundary(openislet_root)
    require(
        boundary_res["production_owning_gate_boundary_verified"] is True
        and boundary_res["production_owning_gate_runtime_executed"] is False
        and boundary_res["owner_physical_qualification_complete_hardcoded_false"] is True
        and boundary_res["full_owning_rule_s8_adjudicated"] is False
        and boundary_res["adoption_authorized"] is False
        and boundary_res["clinical_adoption_authorized"] is False
        and boundary_res["binary_harm_u95_certified"] is False
        and boundary_res["release_authorizing"] is False
        and boundary_res["physical_qualification_complete"] is False
        and boundary_res["verdict"] == "HOLD_PRELAB_STAGE0_DESIGN_SCREEN_ONLY_PENDING_LIVE_OWNING_DATA",
        f"Static owning-gate boundary check failed: {boundary_res}",
    )

    spoof_rejected = False
    try:
        verify_offgrid_guard_028_prelab_owning_boundary(Path(__file__).resolve().parent)
    except RuntimeError:
        spoof_rejected = True
    require(spoof_rejected, "Spoofed openislet_root was not rejected before static AST boundary inspection")

    # Pure in-memory 1-byte tamper check on every pinned live OpenIslet script
    for rel_pin in PINNED_LIVE_OPENISLET_SCRIPT_SHA256:
        _, real_bytes = _read_contained_non_symlink_bytes(openislet_root, rel_pin)
        require(_check_pinned_bytes_digest(rel_pin, real_bytes), f"Pinned bytes check failed for {rel_pin}")
        require(not _check_pinned_bytes_digest(rel_pin, real_bytes + b" "), f"1-byte tamper not rejected for {rel_pin}")

    dup_json_rejected = False
    try:
        strict_parse_json_decimal('{"a": 1, "b": {"x": 1, "x": 2}}', "dup_probe")
    except RuntimeError:
        dup_json_rejected = True
    require(dup_json_rejected, "strict_parse_json_decimal failed to reject nested duplicate JSON key")
    boundary_checks_count = 4

    # (4) Harvest 1 Trajectory-Derived Tracer + Canonical Live DEC-134 Tests (30 cases — ALL non-authorizing!)
    tr_r3p_ok, mass_r3p_ok = _make_exp_tracer_trace(tau_min=1.0, span_min=20.0)
    tr_r1_ok, mass_r1_ok = _make_exp_tracer_trace(tau_min=1.8, span_min=20.0)
    tr_r3p_bad_t50: List[Dict[str, float]] = [
        {"t_min": 0.0, "conc": 102.0}, {"t_min": 0.5, "conc": 90.0}, {"t_min": 1.0, "conc": 75.0},
        {"t_min": 1.5, "conc": 58.0}, {"t_min": 2.0, "conc": 42.0}, {"t_min": 2.5, "conc": 14.0},
        {"t_min": 3.0, "conc": 6.0}, {"t_min": 3.5, "conc": 4.0}, {"t_min": 4.0, "conc": 3.0},
        {"t_min": 4.5, "conc": 2.5}, {"t_min": 5.0, "conc": 2.3},
    ] + [{"t_min": float(t), "conc": 2.0 + 0.3 * math.exp(-(t - 5.0) / 3.0)} for t in range(6, 21)]
    mass_r3p_bad_t50 = sum(
        0.5 * ((tr_r3p_bad_t50[i]["conc"] - 2.0) + (tr_r3p_bad_t50[i + 1]["conc"] - 2.0))
        * (tr_r3p_bad_t50[i + 1]["t_min"] - tr_r3p_bad_t50[i]["t_min"])
        for i in range(len(tr_r3p_bad_t50) - 1)
    )
    tr_r1_slow, mass_r1_slow = _make_exp_tracer_trace(tau_min=2.4, span_min=20.0)
    tr_15m_4pct, mass_15m_4pct = _make_exp_tracer_trace(tau_min=4.66, span_min=15.0)
    tr_coarse, mass_coarse = _make_exp_tracer_trace(tau_min=1.0, span_min=20.0, dt_early=2.0, dt_late=1.0)
    tr_censored, mass_censored = _make_exp_tracer_trace(tau_min=7.06, span_min=15.0)
    tr_neg_raw = copy.deepcopy(tr_r3p_ok)
    tr_neg_raw[-1]["conc"] = -0.5

    # Non-sustained rebound curve: crosses 10% near 1.2065 min, then rebounds to 14.9% across min 3..12!
    tr_rebound_14p9: List[Dict[str, float]] = [
        {"t_min": 0.0, "conc": 102.0}, {"t_min": 0.5, "conc": 55.0}, {"t_min": 1.0, "conc": 18.0},
        {"t_min": 1.5, "conc": 8.0}, {"t_min": 2.0, "conc": 9.5}, {"t_min": 2.5, "conc": 12.0},
        {"t_min": 3.0, "conc": 16.9}, {"t_min": 3.5, "conc": 16.9}, {"t_min": 4.0, "conc": 16.9},
        {"t_min": 4.5, "conc": 16.9}, {"t_min": 5.0, "conc": 16.9},
    ] + [{"t_min": float(t), "conc": 16.9 if t <= 12 else (2.0 + 3.0 * math.exp(-(t - 12.0) / 2.0))} for t in range(6, 21)]
    mass_rebound_14p9 = sum(
        0.5 * ((tr_rebound_14p9[i]["conc"] - 2.0) + (tr_rebound_14p9[i + 1]["conc"] - 2.0))
        * (tr_rebound_14p9[i + 1]["t_min"] - tr_rebound_14p9[i]["t_min"])
        for i in range(len(tr_rebound_14p9) - 1)
    )

    dec_ts_ok = [0.5 * i for i in range(41)]
    # Explicit finite-support triangular survival controls. Do not truncate or
    # round an exponential at the observation horizon to manufacture a zero.
    dec_rem_ok = [max(0.0, 1.0 - t / 6.0) for t in dec_ts_ok]
    dec_ts_fail = [0.5 * i for i in range(61)]
    dec_rem_fail = [round(math.exp(-t / 5.5), 6) for t in dec_ts_fail]
    dec_rem_inc = [round(math.exp(-t / 12.0), 6) for t in dec_ts_ok]

    def _make_ins_block(
        route_v: str,
        geom_v: str,
        fix_v: str,
        lot_v: str,
        cd_v: Any,
        ts: List[float],
        rem: List[float],
        geom_mode_v: str = "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH",
    ) -> Dict[str, Any]:
        return {
            "route": route_v,
            "geometry_id": geom_v,
            "geometry_mode": geom_mode_v,
            "fixture_id": fix_v,
            "lot_id": lot_v,
            "cluster_diameter_um": cd_v,
            "times_min": ts,
            "remaining_fraction": rem,
            "mass_recovery_fraction": 0.96,
        }

    tracer_only_base = {
        "route": "R3P",
        "geometry_id": "GEOM-R3P-B1-80",
        "geometry_mode": "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH",
        "fixture_id": "FIX-BENCH-01",
        "lot_id": "LOT-H1-001",
        "cluster_diameter_um": 80.0,
        "tracer_analyte": "FITC_INULIN_5P8KDA",
        "tracer_trace": tr_r3p_ok,
        "baseline_conc": 2.0,
        "prestep_plateau_conc": 102.0,
        "flow_rate_ml_min": 1.0,
        "expected_eluted_mass": mass_r3p_ok,
        "prestep_plateau_cv_pct": 2.1,
        "baseline_snr": 25.0,
    }
    valid_combined = {
        **tracer_only_base,
        "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_ok, dec_rem_ok),
    }
    valid_r1_combined = {
        **tracer_only_base,
        "route": "R1",
        "geometry_id": "GEOM-R1-SLAB-80",
        "tracer_trace": tr_r1_ok,
        "expected_eluted_mass": mass_r1_ok,
        "dec134_insulin_trace": _make_ins_block("R1", "GEOM-R1-SLAB-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_ok, dec_rem_ok),
    }
    valid_r4_60um = {
        **tracer_only_base,
        "route": "R4",
        "geometry_id": "GEOM-R4-STAG-60",
        "geometry_mode": "R4_OMENTUM_STAGGERED_BILAYER_GY034",
        "cluster_diameter_um": 60.0,
        "dec134_insulin_trace": _make_ins_block(
            "R4", "GEOM-R4-STAG-60", "FIX-BENCH-01", "LOT-H1-001", 60.0, dec_ts_ok, dec_rem_ok,
            geom_mode_v="R4_OMENTUM_STAGGERED_BILAYER_GY034",
        ),
    }
    malformed_dec134 = lambda t, r, mass_recovery_fraction=None: {"decision_id": "DEC-134", "verdict": "UNEXPECTED_GARBAGE", "passes_gate": False}
    forged_pass_dec134 = lambda t, r, mass_recovery_fraction=None: {
        "decision_id": "DEC-134",
        "verdict": "PASS_DEC134_WASHOUT_TAIL_GATE",
        "passes_gate": True,
        "t50_min": 2.0,
        "mean_transit_min": 2.5,
        "t90_min": 6.0,
    }

    # Micro-rebound traces just above stated cutoffs (0.1000005 after t90; 0.5000005 after t50)
    # AND exact inclusive flat 0.10 after t90 dropping to <= 0.05 at end!
    tr_rebound_0p1000005 = copy.deepcopy(tr_r3p_ok)
    for pt in tr_rebound_0p1000005:
        if pt["t_min"] == 3.0:
            pt["conc"] = Decimal("12.00005")  # (12.00005 - 2) / 100 = 0.1000005
    mass_rebound_0p1000005 = float(
        sum(
            Fraction(1, 2)
            * ((to_exact_fraction(tr_rebound_0p1000005[i]["conc"]) - Fraction(2)) + (to_exact_fraction(tr_rebound_0p1000005[i + 1]["conc"]) - Fraction(2)))
            * (to_exact_fraction(tr_rebound_0p1000005[i + 1]["t_min"]) - to_exact_fraction(tr_rebound_0p1000005[i]["t_min"]))
            for i in range(len(tr_rebound_0p1000005) - 1)
        )
    )
    tr_rebound_0p5000005 = copy.deepcopy(tr_r3p_ok)
    for pt in tr_rebound_0p5000005:
        if pt["t_min"] == 1.5:
            pt["conc"] = Decimal("52.00005")  # (52.00005 - 2) / 100 = 0.5000005 strictly after t50 (~0.723m)
    mass_rebound_0p5000005 = float(
        sum(
            Fraction(1, 2)
            * ((to_exact_fraction(tr_rebound_0p5000005[i]["conc"]) - Fraction(2)) + (to_exact_fraction(tr_rebound_0p5000005[i + 1]["conc"]) - Fraction(2)))
            * (to_exact_fraction(tr_rebound_0p5000005[i + 1]["t_min"]) - to_exact_fraction(tr_rebound_0p5000005[i]["t_min"]))
            for i in range(len(tr_rebound_0p5000005) - 1)
        )
    )
    tr_exact_0p10_flat = copy.deepcopy(tr_r3p_ok)
    for pt in tr_exact_0p10_flat:
        if pt["t_min"] == 3.0:
            pt["conc"] = Decimal("12.0")  # exact S(t) == 0.10 inclusive
    mass_exact_0p10_flat = float(
        sum(
            Fraction(1, 2)
            * ((to_exact_fraction(tr_exact_0p10_flat[i]["conc"]) - Fraction(2)) + (to_exact_fraction(tr_exact_0p10_flat[i + 1]["conc"]) - Fraction(2)))
            * (to_exact_fraction(tr_exact_0p10_flat[i + 1]["t_min"]) - to_exact_fraction(tr_exact_0p10_flat[i]["t_min"]))
            for i in range(len(tr_exact_0p10_flat) - 1)
        )
    )

    valid_r4_65um = {
        **tracer_only_base,
        "route": "R4",
        "geometry_id": "GEOM-R4-STAG-65",
        "geometry_mode": "R4_OMENTUM_STAGGERED_BILAYER_GY034",
        "cluster_diameter_um": 65.0,
        "dec134_insulin_trace": _make_ins_block(
            "R4", "GEOM-R4-STAG-65", "FIX-BENCH-01", "LOT-H1-001", 65.0, dec_ts_ok, dec_rem_ok,
            geom_mode_v="R4_OMENTUM_STAGGERED_BILAYER_GY034",
        ),
    }
    def _densify_exact_washout(
        ts_in: Sequence[Any], rem_in: Sequence[Any]
    ) -> Tuple[List[Fraction], List[Fraction]]:
        """Insert exact piecewise-linear points satisfying <=0.5 min (<5m) and <=1.0 min (>=5m) cadence."""
        tf = [to_exact_fraction(x) for x in ts_in]
        sf = [to_exact_fraction(x) for x in rem_in]
        assert_tf = [x for x in tf if x is not None]
        assert_sf = [x for x in sf if x is not None]
        t0 = assert_tf[0]
        out_t: List[Fraction] = [assert_tf[0]]
        out_s: List[Fraction] = [assert_sf[0]]
        for i in range(len(assert_tf) - 1):
            ta, tb = assert_tf[i], assert_tf[i + 1]
            sa, sb = assert_sf[i], assert_sf[i + 1]
            cur_t = ta
            while cur_t < tb:
                max_step = Fraction(1, 2) if (cur_t - t0) < Fraction(5) else Fraction(1)
                nxt_t = min(tb, cur_t + max_step)
                frac = (nxt_t - ta) / (tb - ta)
                nxt_s = sa + frac * (sb - sa)
                out_t.append(nxt_t)
                out_s.append(nxt_s)
                cur_t = nxt_t
        return out_t, out_s

    # Trace with true unrounded t50 = 4.5000001 min (> 4.50 -> owner FAIL) displayed as 4.500000
    dec_ts_4p5000001, dec_rem_4p5000001 = _densify_exact_washout(
        [Decimal("0.0"), Decimal("4.0"), Decimal("5.0"), Decimal("6.0"), Decimal("15.0")],
        [Decimal("1.0"), Decimal("0.75"), Decimal("0.2500001"), Decimal("0.08"), Decimal("0.01")],
    )
    r1_no_gm = {k: v for k, v in valid_r1_combined.items() if k != "geometry_mode"}
    r1_no_gm["dec134_insulin_trace"] = {k: v for k, v in valid_r1_combined["dec134_insulin_trace"].items() if k != "geometry_mode"}

    tracer_cases: List[Tuple[str, Dict[str, Any], Callable[..., Dict[str, Any]], bool, bool, str]] = [
        ("TR01_pass_r3p_combined_tracer_and_live_dec134", valid_combined, dec134_evaluator, True, True, "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"),
        ("TR02_pass_r1_slab_combined", valid_r1_combined, dec134_evaluator, True, True, "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"),
        ("TR03_tracer_only_never_returns_combined_pass", tracer_only_base, dec134_evaluator, False, False, "TRACER_ONLY_SCREEN_PASS_NON_AUTHORIZING"),
        ("TR04_tracer_only_slow_pending_dec134_no_retire", {**tracer_only_base, "tracer_trace": tr_r3p_bad_t50, "expected_eluted_mass": mass_r3p_bad_t50}, dec134_evaluator, False, False, "TRACER_ONLY_EXCESS_LAG_PENDING_DEC134"),
        ("TR05_fail_negative_raw_tracer_value", {**valid_combined, "tracer_trace": tr_neg_raw}, dec134_evaluator, False, False, "FAIL_NEGATIVE_TRACER_VALUE"),
        ("TR06_flag_r3p_t50_1p7min_non_authorizing", {**valid_combined, "tracer_trace": tr_r3p_bad_t50, "expected_eluted_mass": mass_r3p_bad_t50}, dec134_evaluator, False, False, "FLAG_GEOMETRY_EXCESS_DEVICE_WASHOUT_LAG_PENDING_OWNING_REVIEW"),
        ("TR07_hold_slow_tracer_with_invalid_supplied_insulin", {**valid_combined, "tracer_trace": tr_r3p_bad_t50, "expected_eluted_mass": mass_r3p_bad_t50, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_ok, dec_rem_inc)}, dec134_evaluator, False, False, "HOLD_INVALID_DEC134_INSULIN_TRACE"),
        ("TR08_hold_unverified_malformed_dec134_delegate", valid_combined, malformed_dec134, False, False, "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED"),
        ("TR09_flag_r1_t90_5p5min_non_authorizing", {**valid_r1_combined, "tracer_trace": tr_r1_slow, "expected_eluted_mass": mass_r1_slow}, dec134_evaluator, False, False, "FLAG_GEOMETRY_EXCESS_DEVICE_WASHOUT_LAG_PENDING_OWNING_REVIEW"),
        ("TR10_hold_scalar_only_no_ordered_trace", {"route": "R3P", "geometry_id": "GEOM-R3P-B1-80", "geometry_mode": "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH", "fixture_id": "FIX-BENCH-01", "lot_id": "LOT-H1-001", "cluster_diameter_um": 80.0, "tracer_analyte": "FITC_INULIN_5P8KDA", "trace_duration_min": 15.0, "end_residual_pct": 4.0, "mass_recovery_pct": 98.0, "prestep_plateau_cv_pct": 2.0, "baseline_snr": 25.0, "t90_tracer_device_min": 16.0}, dec134_evaluator, False, False, "HOLD_MISSING_ORDERED_TRACER_TRACE"),
        ("TR11_hold_impossible_t90_16m_on_15m_4pct_trace", {**valid_combined, "tracer_trace": tr_15m_4pct, "expected_eluted_mass": mass_15m_4pct, "t90_tracer_device_min": 16.0}, dec134_evaluator, False, False, "HOLD_TRACE_CENSORED_OR_INCONSISTENT"),
        ("TR12_hold_coarse_early_sampling_cadence", {**valid_combined, "tracer_trace": tr_coarse, "expected_eluted_mass": mass_coarse}, dec134_evaluator, False, False, "HOLD_INVALID_TRACER_SAMPLING_CADENCE"),
        ("TR13_hold_low_derived_mass_recovery_78pct", {**valid_combined, "expected_eluted_mass": mass_r3p_ok / 0.78}, dec134_evaluator, False, False, "HOLD_INVALID_OR_CENSORED_TRACER_TRACE"),
        ("TR14_hold_censored_12pct_end_residual", {**valid_combined, "tracer_trace": tr_censored, "expected_eluted_mass": mass_censored}, dec134_evaluator, False, False, "HOLD_INVALID_OR_CENSORED_TRACER_TRACE"),
        ("TR15_hold_unqualified_analyte", {**valid_combined, "tracer_analyte": "UNQUALIFIED_DYE"}, dec134_evaluator, False, False, "HOLD_UNQUALIFIED_TRACER_ANALYTE"),
        ("TR16_hold_negative_dec134_time", {**valid_combined, "dec134_insulin_t50_min": -1.0}, dec134_evaluator, False, False, "HOLD_INVALID_DEC134_INSULIN_TRACE"),
        ("TR17_flag_live_dec134_heavy_tail_gt_11m_non_authorizing", {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_fail, dec_rem_fail)}, dec134_evaluator, False, False, "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW"),
        ("TR18_hold_unverified_forged_passing_dec134_delegate", {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_fail, dec_rem_fail)}, forged_pass_dec134, False, False, "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED"),
        ("TR19_block_r4_100um_cluster_fast_tracer_gy034", {**valid_r4_60um, "cluster_diameter_um": 100.0}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY034"),
        ("TR20_block_r4_100um_cluster_slow_tracer_gy034", {**valid_r4_60um, "cluster_diameter_um": 100.0, "tracer_trace": tr_r3p_bad_t50, "expected_eluted_mass": mass_r3p_bad_t50}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY034"),
        ("TR21_block_mismatched_insulin_route_lot_fast_tracer", {**valid_combined, "dec134_insulin_trace": _make_ins_block("R1", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-OTHER-99", 80.0, dec_ts_ok, dec_rem_ok)}, dec134_evaluator, False, False, "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH"),
        ("TR22_block_mismatched_insulin_route_lot_slow_tracer", {**valid_combined, "tracer_trace": tr_r3p_bad_t50, "expected_eluted_mass": mass_r3p_bad_t50, "dec134_insulin_trace": _make_ins_block("R1", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-OTHER-99", 80.0, dec_ts_ok, dec_rem_ok)}, dec134_evaluator, False, False, "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH"),
        ("TR23_hold_rebound_14p9pct_after_1p2min_t90_r4", {**valid_r4_60um, "tracer_trace": tr_rebound_14p9, "expected_eluted_mass": mass_rebound_14p9}, dec134_evaluator, False, False, "HOLD_TRACER_NON_SUSTAINED_REBOUND"),
        ("TR24_hold_missing_geometry_or_lot_binding", {k: v for k, v in valid_combined.items() if k != "geometry_id"}, dec134_evaluator, False, False, "HOLD_HARVEST1_MISSING_GEOMETRY_OR_LOT_BINDING"),
        ("TR25_block_r4_paired_insulin_65p0000005um_exceeds_gy034_cap", {**valid_r4_65um, "dec134_insulin_trace": _make_ins_block("R4", "GEOM-R4-STAG-65", "FIX-BENCH-01", "LOT-H1-001", 65.0000005, dec_ts_ok, dec_rem_ok, geom_mode_v="R4_OMENTUM_STAGGERED_BILAYER_GY034")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY034"),
        ("TR26_block_r4_paired_insulin_60p0000005um_exact_identity_mismatch", {**valid_r4_60um, "dec134_insulin_trace": _make_ins_block("R4", "GEOM-R4-STAG-60", "FIX-BENCH-01", "LOT-H1-001", 60.0000005, dec_ts_ok, dec_rem_ok, geom_mode_v="R4_OMENTUM_STAGGERED_BILAYER_GY034")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH"),
        ("TR27_pass_r4_exact_inclusive_65p0um_both_records", valid_r4_65um, dec134_evaluator, True, True, "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"),
        ("TR28_hold_micro_rebound_0p1000005_after_t90_zero_slack", {**valid_combined, "tracer_trace": tr_rebound_0p1000005, "expected_eluted_mass": mass_rebound_0p1000005}, dec134_evaluator, False, False, "HOLD_TRACER_NON_SUSTAINED_REBOUND"),
        ("TR29_hold_micro_rebound_0p5000005_after_t50_zero_slack", {**valid_combined, "tracer_trace": tr_rebound_0p5000005, "expected_eluted_mass": mass_rebound_0p5000005}, dec134_evaluator, False, False, "HOLD_TRACER_NON_SUSTAINED_REBOUND"),
        ("TR30_pass_exact_inclusive_0p10_flat_after_t90", {**valid_combined, "tracer_trace": tr_exact_0p10_flat, "expected_eluted_mass": mass_exact_0p10_flat}, dec134_evaluator, True, True, "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"),
        ("TR31_hold_missing_geometry_mode_on_r1_80um", r1_no_gm, dec134_evaluator, False, False, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"),
        ("TR32_hold_trailing_space_fixed_pitch_mode", {**valid_r1_combined, "geometry_mode": "FIXED_PITCH_GY028_MOLD ", "dec134_insulin_trace": _make_ins_block("R1", "GEOM-R1-SLAB-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_ok, dec_rem_ok, geom_mode_v="FIXED_PITCH_GY028_MOLD ")}, dec134_evaluator, False, False, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"),
        ("TR33_block_exact_fixed_pitch_r1_80um_gy028", {**valid_r1_combined, "geometry_mode": "FIXED_PITCH_GY028_MOLD", "dec134_insulin_trace": _make_ins_block("R1", "GEOM-R1-SLAB-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_ok, dec_rem_ok, geom_mode_v="FIXED_PITCH_GY028_MOLD")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"),
        ("TR34_hold_missing_geometry_mode_on_insulin_only", {**valid_combined, "dec134_insulin_trace": {k: v for k, v in valid_combined["dec134_insulin_trace"].items() if k != "geometry_mode"}}, dec134_evaluator, False, False, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"),
        ("TR35_block_mismatched_valid_geometry_modes", {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_ok, dec_rem_ok, geom_mode_v="OPEN_SHEET_OR_VARIABLE_PITCH")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_TRACER_INSULIN_SCOPE_MISMATCH"),
        ("TR36_hold_r4_with_non_r4_geometry_mode", {**valid_r4_60um, "geometry_mode": "OPEN_SHEET_OR_VARIABLE_PITCH"}, dec134_evaluator, False, False, "HOLD_HARVEST1_UNRESOLVED_GEOMETRY_MODE"),
        ("TR37_block_104p16um_pitch_with_80um_cluster_even_if_mislabeled", {**valid_r1_combined, "fixture_pitch_um": Decimal("104.16")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"),
        ("TR38_owner_fail_4p5000001_rounded_display_4p500000_preserved", {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_4p5000001, dec_rem_4p5000001)}, dec134_evaluator, False, False, "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW"),
        ("TR39_block_extreme_diameter_1e500_no_overflow", {**valid_combined, "cluster_diameter_um": Decimal("1e500")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION"),
        ("TR40_hold_tiny_positive_expected_mass_1e_m500_no_overflow", {**valid_combined, "expected_eluted_mass": Decimal("1e-500")}, dec134_evaluator, False, False, "HOLD_INVALID_OR_CENSORED_TRACER_TRACE"),
        ("TR41_block_extreme_insulin_diameter_1e500_no_overflow", {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", Decimal("1e500"), dec_ts_ok, dec_rem_ok)}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION"),
        ("TR42_block_conflicting_pitch_alias_142p22_beside_104p16_r3p_80um", {**valid_combined, "fixture_pitch_um": Decimal("142.22"), "pitch_um": Decimal("104.16")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"),
        ("TR43_block_null_pitch_alias_beside_104p16_r3p_80um", {**valid_combined, "fixture_pitch_um": None, "pitch_um": Decimal("104.16")}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"),
        ("TR44_hold_conflicting_valid_pitches_142p22_vs_152p83", {**valid_combined, "fixture_pitch_um": Decimal("142.22"), "pitch_um": Decimal("152.83")}, dec134_evaluator, False, False, "HOLD_HARVEST1_CONFLICTING_OR_UNRESOLVED_FIXTURE_PITCH"),
        ("TR45_block_inline_fixture_spec_104p16_pitch_on_80um", {**valid_combined, "fixture_spec": {"fixture_id": "FIX-BENCH-01", "geometry_id": "GEOM-R3P-B1-80", "route": "R3P", "geometry_mode": "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH", "pitch_um": Decimal("104.16")}}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"),
        ("TR46_block_inline_fixture_alias_104p16_pitch_on_80um", {**valid_combined, "fixture": {"fixture_id": "FIX-BENCH-01", "geometry_id": "GEOM-R3P-B1-80", "route": "R3P", "geometry_mode": "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH", "mold_pitch_um": Decimal("104.16")}}, dec134_evaluator, False, False, "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028"),
        ("TR47_hold_unverified_list_dec134_verdict_no_typeerror", valid_combined, lambda t, r, mass_recovery_fraction=None: {"decision_id": "DEC-134", "verdict": ["PASS_DEC134_WASHOUT_TAIL_GATE"], "passes_gate": True}, False, False, "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED"),
    ]
    pinned_dec134_sha = PINNED_LIVE_OPENISLET_SCRIPT_SHA256["scripts/run_layer4_tissue_and_metabolic_twin.py"]
    for tname, inp, ev_fn, exp_pass, exp_comb, exp_verdict in tracer_cases:
        out = evaluate_harvest1_tracer_and_outlet_gate(inp, dec134_evaluator=ev_fn)
        require(
            out["passed"] is exp_pass
            and out["combined_gate_passed"] is exp_comb
            and out["route_retirement_authorized"] is False
            and out["clinical_release_authorized"] is False
            and out["release_authorizing"] is False
            and out["pre_lab_offline_screening_only"] is True
            and out["verdict"] == exp_verdict,
            f"Tracer test {tname} failed: {out}",
        )
        if exp_comb:
            require(
                out.get("dec134_owner_verified") is True
                and out.get("dec134_owner_mode") == "canonical_sha_pinned_owner"
                and out.get("dec134_owner_sha256") == pinned_dec134_sha
                and out.get("dec134_owner_entrypoint") == "evaluate_whole_device_washout_gate_dec134",
                f"Tracer test {tname} missing SHA-pinned DEC-134 owner provenance: {out}",
            )
    # TR48: Bound fixture_registry carrying sub-140 um pitch (104.16 um) on 80 um cluster MUST block GY-028!
    reg_104 = {
        "FIX-BENCH-01": {
            "fixture_id": "FIX-BENCH-01",
            "geometry_id": "GEOM-R3P-B1-80",
            "route": "R3P",
            "geometry_mode": "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH",
            "fixture_pitch_um": Decimal("104.16"),
        }
    }
    tr48_out = evaluate_harvest1_tracer_and_outlet_gate(valid_combined, dec134_evaluator=dec134_evaluator, fixture_registry=reg_104)
    require(
        tr48_out["passed"] is False
        and tr48_out["combined_gate_passed"] is False
        and tr48_out["verdict"] == "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY028",
        f"TR48 fixture_registry sub-140 um pitch check failed: {tr48_out}",
    )
    # TR49: Direct delegate-schema validation defense-in-depth (malformed/forged/list/dict verdicts -> HOLD_MALFORMED_DEC134_DELEGATE, zero TypeError!)
    ref_ok = _canonical_dec134_parity_reference(dec_ts_ok, dec_rem_ok, mass_recovery_fraction=0.96)
    ref_fail = _canonical_dec134_parity_reference(dec_ts_fail, dec_rem_fail, mass_recovery_fraction=0.96)
    for bad_res, ref_case in (
        ({"decision_id": "DEC-134", "verdict": "UNEXPECTED_GARBAGE", "passes_gate": False}, ref_ok),
        ({"decision_id": "DEC-134", "verdict": "PASS_DEC134_WASHOUT_TAIL_GATE", "passes_gate": True, "t50_min": 2.0, "mean_transit_min": 2.5, "t90_min": 6.0}, ref_fail),
        ({"decision_id": "DEC-134", "verdict": ["PASS_DEC134_WASHOUT_TAIL_GATE"], "passes_gate": True}, ref_ok),
        ({"decision_id": "DEC-134", "verdict": {"v": "PASS"}, "passes_gate": True}, ref_ok),
    ):
        err_v, parsed_v = _validate_dec134_delegate_result(bad_res, ref_case)
        require(err_v == "HOLD_MALFORMED_DEC134_DELEGATE" and parsed_v is None, f"TR49 delegate schema guard failed: {bad_res} -> {err_v}")

    # TR50..TR53: Absent (None), non-callable ({}), unverified bare callable (even exact parity ref!), and raising callable MUST HOLD (NEVER combined PASS!)
    def _raise_val_err(*_a: Any, **_kw: Any) -> Dict[str, Any]:
        raise ValueError("injected_owner_failure")

    for tname, bad_owner, exp_mode in (
        ("TR50_hold_missing_dec134_owner_none", None, "missing_owner"),
        ("TR51_hold_noncallable_dict_dec134_owner", {}, "noncallable_owner"),
        ("TR52_hold_unverified_bare_callable_matching_math", _canonical_dec134_parity_reference, "unverified_callable_rejected"),
        ("TR53_hold_unverified_raising_owner_never_escapes", _raise_val_err, "unverified_callable_rejected"),
    ):
        tr_bad = evaluate_harvest1_tracer_and_outlet_gate(valid_combined, dec134_evaluator=bad_owner)
        require(
            tr_bad["verdict"] == "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED"
            and tr_bad["passed"] is False
            and tr_bad["combined_gate_passed"] is False
            and tr_bad["dec134_insulin_tail_checked"] is False
            and tr_bad["dec134_owner_verified"] is False
            and tr_bad["dec134_owner_mode"] == exp_mode
            and tr_bad["route_retirement_authorized"] is False
            and tr_bad["clinical_release_authorized"] is False,
            f"{tname} failed: {tr_bad}",
        )

    # TR54: Even if a loader-verified owner raises ValueError during evaluation, it is caught cleanly as typed HOLD (NEVER escapes!)
    _VERIFIED_DEC134_OWNER_PROVENANCE[id(_raise_val_err)] = (
        _raise_val_err,
        {
            "dec134_owner_verified": True,
            "dec134_owner_sha256": pinned_dec134_sha,
            "dec134_owner_script": "scripts/run_layer4_tissue_and_metabolic_twin.py",
            "dec134_owner_entrypoint": "evaluate_whole_device_washout_gate_dec134",
            "dec134_owner_mode": "canonical_sha_pinned_owner",
        },
    )
    try:
        tr54_out = evaluate_harvest1_tracer_and_outlet_gate(valid_combined, dec134_evaluator=_raise_val_err)
    finally:
        _VERIFIED_DEC134_OWNER_PROVENANCE.pop(id(_raise_val_err), None)
    require(
        tr54_out["verdict"] == "HOLD_HARVEST1_DEC134_OWNER_UNVERIFIED_OR_FAILED"
        and tr54_out["passed"] is False
        and tr54_out["combined_gate_passed"] is False
        and tr54_out["dec134_owner_verified"] is False
        and tr54_out["dec134_owner_mode"] == "owner_invocation_exception"
        and tr54_out["dec134_owner_error"] == "ValueError",
        f"TR54 verified owner exception guard failed: {tr54_out}",
    )

    # TR55..TR60: Exact-rational DEC-134 zero-origin timestamp rebase & shift-invariance across
    # origin in {0, +1.06, +3.55, +60.0} min for ALL inclusive bounds (span=15.0, t50=4.50,
    # mean_transit=5.50, t90=11.0, end_rem=0.10, rec in {0.80, 1.20}) and just-over-limit failures!
    shift_origins = (Decimal("0"), Decimal("1.06"), Decimal("3.55"), Decimal("60.0"))
    dec_ts_span15 = [Decimal(i) * Decimal("0.5") for i in range(31)]  # 0.0..15.0 exact
    dec_rem_span15 = [max(Decimal(0), Decimal(1) - t / Decimal(8)) for t in dec_ts_span15]

    # TR55: Exact 15.0 min span across all 4 origins (both Decimal and float [1.06..16.06]) -> ALL PASS identically!
    tr55_base_summary: Optional[Dict[str, Any]] = None
    for off in shift_origins:
        ts_shifted = [t + off for t in dec_ts_span15]
        for ts_variant in (ts_shifted, [float(t) for t in ts_shifted]):
            out55 = evaluate_harvest1_tracer_and_outlet_gate(
                {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, ts_variant, dec_rem_span15)},
                dec134_evaluator=dec134_evaluator,
            )
            require(
                out55["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
                and out55["passed"] is True
                and out55["combined_gate_passed"] is True
                and out55["route_retirement_authorized"] is False
                and out55["dec134_owner_verified"] is True,
                f"TR55 exact 15m span shift invariance failed at offset {off}: {out55}",
            )
            if tr55_base_summary is None:
                tr55_base_summary = out55["dec134_summary"]
            else:
                require(out55["dec134_summary"] == tr55_base_summary, f"TR55 summary drifted at offset {off}: {out55['dec134_summary']} != {tr55_base_summary}")

    # TR56: Simultaneous exact inclusive bounds (span==15.0, t50==4.50, mean_transit==5.50, t90==11.0)
    # plus exact recovery {0.80, 1.20} and zero residual across all 4 origins -> ALL PASS identically!
    dec_ts_all_inc, dec_rem_all_inc = _densify_exact_washout(
        [Decimal("0"), Decimal("4.5"), Decimal("11.0"), Decimal("14.5"), Decimal("15.0")],
        [Decimal("1.0"), Decimal("0.5"), Decimal("0.1"), Decimal("0.0"), Decimal("0.0")],
    )
    for off in shift_origins:
        off_f = to_exact_fraction(off)
        for rec_edge in (Decimal("0.80"), Decimal("0.96"), Decimal("1.20")):
            ins56 = _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + off_f for t in dec_ts_all_inc], dec_rem_all_inc)
            ins56["mass_recovery_fraction"] = rec_edge
            out56 = evaluate_harvest1_tracer_and_outlet_gate({**valid_combined, "dec134_insulin_trace": ins56}, dec134_evaluator=dec134_evaluator)
            require(
                out56["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
                and out56["passed"] is True
                and out56["combined_gate_passed"] is True
                and out56["dec134_summary"]["t50_min"] == 4.5
                and out56["dec134_summary"]["mean_transit_min"] == 5.5
                and out56["dec134_summary"]["t90_min"] == 11.0,
                f"TR56 exact inclusive boundaries failed at offset {off}, rec {rec_edge}: {out56}",
            )
    # The exact 0.10 endpoint clears window completeness but leaves unbounded residual area.
    dec_ts_end010, dec_rem_end010 = _densify_exact_washout(
        [Decimal("3.55"), Decimal("5.55"), Decimal("14.55"), Decimal("18.55")],
        [Decimal("1.0"), Decimal("0.5"), Decimal("0.1"), Decimal("0.1")],
    )
    out56b = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, dec_ts_end010, dec_rem_end010)},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        out56b["verdict"] == "HOLD_DEC134_INDETERMINATE_TAIL"
        and out56b["combined_gate_passed"] is False
        and out56b["dec134_owner_verified"] is True
        and out56b["dec134_summary"]["mean_transit_min"] is None,
        f"TR56 exact end_remaining=0.10 inclusive at +3.55 shift failed: {out56b}",
    )

    # TR57: Exact t50 == 4.500000000000001 min (> 4.50) across ALL 4 origins (0, +1.06, +3.55, +60.0) -> ALL FLAG!
    dec_ts_t50_over, dec_rem_t50_over = _densify_exact_washout(
        [Decimal("0"), Decimal("4.500000000000001"), Decimal("6.0"), Decimal("15.0")],
        [Decimal("1.0"), Decimal("0.5"), Decimal("0.08"), Decimal("0.01")],
    )
    for off in shift_origins:
        off_f = to_exact_fraction(off)
        out57 = evaluate_harvest1_tracer_and_outlet_gate(
            {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + off_f for t in dec_ts_t50_over], dec_rem_t50_over)},
            dec134_evaluator=dec134_evaluator,
        )
        require(
            out57["verdict"] == "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW"
            and out57["passed"] is False
            and out57["combined_gate_passed"] is False
            and out57["route_retirement_authorized"] is False
            and out57["dec134_owner_verified"] is True,
            f"TR57 t50=4.500000000000001 shift invariance failed at offset {off}: {out57}",
        )

    # TR58: Exact t90 == 11.000000000000002 min (> 11.0, passing t50 & mean_transit) at 0 and +60.0 -> BOTH FLAG!
    dec_ts_t90_over, dec_rem_t90_over = _densify_exact_washout(
        [Decimal("0"), Decimal("3.0"), Decimal("11.000000000000002"), Decimal("14.0"), Decimal("15.0")],
        [Decimal("1.0"), Decimal("0.5"), Decimal("0.1"), Decimal("0.0"), Decimal("0.0")],
    )
    for off in (Decimal("0"), Decimal("60.0")):
        off_f = to_exact_fraction(off)
        out58 = evaluate_harvest1_tracer_and_outlet_gate(
            {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + off_f for t in dec_ts_t90_over], dec_rem_t90_over)},
            dec134_evaluator=dec134_evaluator,
        )
        require(
            out58["verdict"] == "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW"
            and out58["passed"] is False
            and out58["combined_gate_passed"] is False,
            f"TR58 t90>11.0 shift invariance failed at offset {off}: {out58}",
        )

    # TR59: Exact mean_transit > 5.50 min (passing t50=4.50 & t90=11.0) at 0 and +60.0 -> BOTH FLAG!
    dec_ts_mean_over, dec_rem_mean_over = _densify_exact_washout(
        [Decimal("0"), Decimal("4.5"), Decimal("11.0"), Decimal("14.50000000000004"), Decimal("15.0")],
        [Decimal("1.0"), Decimal("0.5"), Decimal("0.1"), Decimal("0.0"), Decimal("0.0")],
    )
    for off in (Decimal("0"), Decimal("60.0")):
        off_f = to_exact_fraction(off)
        out59 = evaluate_harvest1_tracer_and_outlet_gate(
            {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + off_f for t in dec_ts_mean_over], dec_rem_mean_over)},
            dec134_evaluator=dec134_evaluator,
        )
        require(
            out59["verdict"] == "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW"
            and out59["passed"] is False
            and out59["combined_gate_passed"] is False,
            f"TR59 mean_transit>5.50 shift invariance failed at offset {off}: {out59}",
        )

    # TR60: Exact sub-15m span (14.999999999999999 min) at 0 and +60.0 AND extreme origin 1e500 -> ALL HOLD!
    dec_ts_sub15 = [Decimal("0"), Decimal("4.0"), Decimal("10.0"), Decimal("14.999999999999999")]
    dec_rem_sub15 = [Decimal("1.0"), Decimal("0.5"), Decimal("0.1"), Decimal("0.01")]
    for off in (Decimal("0"), Decimal("60.0"), Decimal("1e500")):
        out60 = evaluate_harvest1_tracer_and_outlet_gate(
            {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + off for t in dec_ts_sub15], dec_rem_sub15)},
            dec134_evaluator=dec134_evaluator,
        )
        require(
            out60["verdict"] == "HOLD_INVALID_DEC134_INSULIN_TRACE"
            and out60["passed"] is False
            and out60["combined_gate_passed"] is False,
            f"TR60 sub-15m or extreme-origin DEC-134 guard failed at offset {off}: {out60}",
        )

    # TR61..TR68: Tracer step-down origin anchoring & anti-left-censoring suite!
    # Build synthetic R3P step-down with 0.16 min outlet plateau (full trace t90 = 3.0353 min > 3.0 -> FLAG;
    # omitting t=0 leaves t[0]=0.16 with 88.7% mass recovery vs full-trace expected mass -> MUST HOLD!)
    plateau_times = (
        [Decimal("0.0"), Decimal("0.16")]
        + [Decimal("0.5") * i for i in range(1, 11)]
        + [Decimal(t) for t in range(6, 21)]
    )
    tr_r3p_plateau_full = [
        {
            "t_min": tv,
            "conc": Decimal(str(round(2.0 + 100.0 * math.exp(-max(0.0, float(tv) - 0.16) / 1.248), 6))),
        }
        for tv in plateau_times
    ]
    mass_r3p_plateau_full = float(
        sum(
            Fraction(1, 2)
            * ((to_exact_fraction(tr_r3p_plateau_full[i]["conc"]) - Fraction(2)) + (to_exact_fraction(tr_r3p_plateau_full[i + 1]["conc"]) - Fraction(2)))
            * (to_exact_fraction(tr_r3p_plateau_full[i + 1]["t_min"]) - to_exact_fraction(tr_r3p_plateau_full[i]["t_min"]))
            for i in range(len(tr_r3p_plateau_full) - 1)
        )
    )
    # TR61: Full trace including t=0.0 flags excess lag (derived_t90 = 3.0353 min > 3.0 min on R3P)
    tr61_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_r3p_plateau_full, "expected_eluted_mass": mass_r3p_plateau_full},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr61_out["verdict"] == "FLAG_GEOMETRY_EXCESS_DEVICE_WASHOUT_LAG_PENDING_OWNING_REVIEW"
        and tr61_out["passed"] is False
        and tr61_out["combined_gate_passed"] is False
        and tr61_out["derived_t90_min"] > 3.0,
        f"TR61 full 0.16m-plateau R3P trace failed to flag excess lag: {tr61_out}",
    )

    # TR62: Omitting ONLY t=0.0 (first retained point at 0.16 min, no step_down_time_min) -> HOLD, NEVER PASS!
    tr62_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_r3p_plateau_full[1:], "expected_eluted_mass": mass_r3p_plateau_full},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr62_out["verdict"] == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
        and tr62_out["passed"] is False
        and tr62_out["combined_gate_passed"] is False
        and tr62_out["route_retirement_authorized"] is False,
        f"TR62 omitted-origin 0.16m bypass was not held: {tr62_out}",
    )

    # TR63: Omitted t=0.0 WITH explicit step_down_time_min=0.0 (t[0]=0.16 > 0.0) -> HOLD!
    tr63_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "step_down_time_min": Decimal("0.0"), "tracer_trace": tr_r3p_plateau_full[1:], "expected_eluted_mass": mass_r3p_plateau_full},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr63_out["verdict"] == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
        and tr63_out["passed"] is False
        and tr63_out["combined_gate_passed"] is False,
        f"TR63 explicit origin=0 with t[0]=0.16 was not held: {tr63_out}",
    )

    # TR64: Valid absolute-clock tracer trace anchored to explicit step_down_time_min (+10.0 & +1.06 on 15m span)
    # AND valve_switch_time_min alias -> PASS with bit-identical t50/t90 to origin 0!
    tr64_ref = evaluate_harvest1_tracer_and_outlet_gate(valid_combined, dec134_evaluator=dec134_evaluator)
    for origin_key, off in (("step_down_time_min", Decimal("10.0")), ("valve_switch_time_min", Decimal("10.0")), ("step_down_time_min", Decimal("1.06"))):
        tr_shifted = [{"t_min": Decimal(str(pt["t_min"])) + off, "conc": Decimal(str(pt["conc"]))} for pt in tr_r3p_ok]
        tr64_out = evaluate_harvest1_tracer_and_outlet_gate(
            {**valid_combined, origin_key: off, "tracer_trace": tr_shifted},
            dec134_evaluator=dec134_evaluator,
        )
        require(
            tr64_out["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
            and tr64_out["passed"] is True
            and tr64_out["combined_gate_passed"] is True
            and tr64_out["derived_t50_min"] == tr64_ref["derived_t50_min"]
            and tr64_out["derived_t90_min"] == tr64_ref["derived_t90_min"],
            f"TR64 explicit {origin_key}={off} shift invariance failed: {tr64_out}",
        )

    # TR65: Declared step_down_time_min=10.0 with left-censored first sample at 10.16 -> HOLD!
    tr_shifted_10_censored = [{"t_min": Decimal(str(pt["t_min"])) + Decimal("10.0"), "conc": Decimal(str(pt["conc"]))} for pt in tr_r3p_plateau_full[1:]]
    tr65_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "step_down_time_min": Decimal("10.0"), "tracer_trace": tr_shifted_10_censored, "expected_eluted_mass": mass_r3p_plateau_full},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr65_out["verdict"] == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
        and tr65_out["passed"] is False
        and tr65_out["combined_gate_passed"] is False,
        f"TR65 left-censored absolute-clock trace (10.16 > 10.0) was not held: {tr65_out}",
    )

    # TR66: Declared step_down_time_min=10.0 with untrimmed pre-step datum at t=9.5 -> HOLD!
    tr_shifted_10_prestep = [{"t_min": Decimal("9.5"), "conc": Decimal("102.0")}] + [
        {"t_min": Decimal(str(pt["t_min"])) + Decimal("10.0"), "conc": Decimal(str(pt["conc"]))} for pt in tr_r3p_ok
    ]
    tr66_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "step_down_time_min": Decimal("10.0"), "tracer_trace": tr_shifted_10_prestep},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr66_out["verdict"] == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
        and tr66_out["passed"] is False
        and tr66_out["combined_gate_passed"] is False,
        f"TR66 untrimmed pre-step datum (9.5 < 10.0) was not held: {tr66_out}",
    )

    # TR67: Conflicting, null, non-numeric, negative, or overflowing origin declarations -> ALL HOLD!
    tr_shifted_10_ok = [{"t_min": Decimal(str(pt["t_min"])) + Decimal("10.0"), "conc": Decimal(str(pt["conc"]))} for pt in tr_r3p_ok]
    for bad_origin_fields in (
        {"step_down_time_min": Decimal("10.0"), "valve_switch_time_min": Decimal("10.16"), "tracer_trace": tr_shifted_10_ok},
        {"step_down_time_min": None},
        {"step_down_time_min": "10.0"},
        {"step_down_time_min": Decimal("-1.0")},
        {"step_down_time_min": Decimal("1e500")},
    ):
        tr67_out = evaluate_harvest1_tracer_and_outlet_gate({**valid_combined, **bad_origin_fields}, dec134_evaluator=dec134_evaluator)
        require(
            tr67_out["verdict"] == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
            and tr67_out["passed"] is False
            and tr67_out["combined_gate_passed"] is False,
            f"TR67 malformed/conflicting origin guard failed for {bad_origin_fields}: {tr67_out}",
        )

    # TR68: Fail-first precedence: negative raw tracer conc AND R4 GY-034 cap still dominate omitted t=0!
    tr_neg_and_omitted = copy.deepcopy(tr_r3p_plateau_full[1:])
    tr_neg_and_omitted[-1]["conc"] = Decimal("-0.5")
    tr68a = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_neg_and_omitted, "expected_eluted_mass": mass_r3p_plateau_full},
        dec134_evaluator=dec134_evaluator,
    )
    tr68b = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_r4_60um, "cluster_diameter_um": 100.0, "tracer_trace": tr_r3p_plateau_full[1:], "expected_eluted_mass": mass_r3p_plateau_full},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr68a["verdict"] == "FAIL_NEGATIVE_TRACER_VALUE"
        and tr68b["verdict"] == "BLOCK_HARVEST1_ROUTE_CLUSTER_SIZE_VIOLATION_GY034",
        f"TR68 fail-first precedence over origin HOLD failed: {tr68a}, {tr68b}",
    )

    # TR69..TR74: DEC-134 insulin step-event origin validation, anti-left-censoring & explicit origin_scope!
    # Complete insulin washout trace starting at step_down_time_min=10.0 with true t50=4.6 min (> 4.50 -> FLAG),
    # whereas omitting ONLY the event-time sample at t=10.0 leaves t_ins[0]=10.3 (span=15.0, apparent t50=4.3 <= 4.50)!
    ins_step10_full_ts, ins_step10_full_rem = _densify_exact_washout(
        [Decimal("10.0"), Decimal("10.3"), Decimal("14.6"), Decimal("16.0"), Decimal("25.3")],
        [Decimal("1.0"), Decimal("1.0"), Decimal("0.5"), Decimal("0.08"), Decimal("0.01")],
    )
    tr_step10_ok = [{"t_min": Decimal(str(pt["t_min"])) + Decimal("10.0"), "conc": Decimal(str(pt["conc"]))} for pt in tr_r3p_ok]
    # TR69: Full step-aligned insulin trace flags t50=4.6 min; omitting t=10.0 with step_down_time_min=10 MUST HOLD!
    ins69_full = {**_make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, ins_step10_full_ts, ins_step10_full_rem), "step_down_time_min": Decimal("10.0")}
    tr69_full = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "step_down_time_min": Decimal("10.0"), "tracer_trace": tr_step10_ok, "dec134_insulin_trace": ins69_full},
        dec134_evaluator=dec134_evaluator,
    )
    ins69_cens = {**_make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, ins_step10_full_ts[1:], ins_step10_full_rem[1:]), "step_down_time_min": Decimal("10.0")}
    tr69_cens = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "step_down_time_min": Decimal("10.0"), "tracer_trace": tr_step10_ok, "dec134_insulin_trace": ins69_cens},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr69_full["verdict"] == "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW"
        and tr69_full["dec134_insulin_origin_scope"] == "step_aligned_uncensored_washout"
        and tr69_full["dec134_step_event_bound"] is True
        and tr69_cens["verdict"] == "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
        and tr69_cens["passed"] is False
        and tr69_cens["combined_gate_passed"] is False
        and tr69_cens["dec134_step_event_bound"] is False
        and tr69_cens["route_retirement_authorized"] is False,
        f"TR69 step-aligned vs left-censored DEC-134 origin check failed: full={tr69_full}, cens={tr69_cens}",
    )

    # TR70: Valid step-aligned offset insulin traces across multiple aliases (step_down_time_min, low2_onset_min,
    # valve_switch_time_min, washout_onset_min, t0_min, top-level dec134_step_down_time_min) -> PASS with step_aligned_uncensored_washout!
    for alias_k, off_v, top_level in (
        ("step_down_time_min", Decimal("10.0"), False),
        ("low2_onset_min", Decimal("3.55"), False),
        ("valve_switch_time_min", Decimal("1.06"), False),
        ("washout_onset_min", Decimal("60.0"), False),
        ("t0_min", Decimal("10.0"), False),
        ("dec134_step_down_time_min", Decimal("10.0"), True),
    ):
        off_vf = to_exact_fraction(off_v)
        ins70 = _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + off_vf for t in dec_ts_all_inc], dec_rem_all_inc)
        pay70 = {**valid_combined, "dec134_insulin_trace": ins70}
        if top_level:
            pay70[alias_k] = off_v
        else:
            ins70[alias_k] = off_v
        out70 = evaluate_harvest1_tracer_and_outlet_gate(pay70, dec134_evaluator=dec134_evaluator)
        require(
            out70["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
            and out70["combined_gate_passed"] is True
            and out70["dec134_insulin_origin_scope"] == "step_aligned_uncensored_washout"
            and out70["dec134_step_event_bound"] is True
            and out70["dec134_summary"]["origin_scope"] == "step_aligned_uncensored_washout"
            and out70["dec134_summary"]["step_event_bound"] is True,
            f"TR70 valid step-aligned DEC-134 alias {alias_k}={off_v} failed: {out70}",
        )

    # TR71: Untrimmed pre-step insulin datum (t_ins[0]=9.5 < step_down_time_min=10.0) -> HOLD!
    ins71 = {
        **_make_ins_block(
            "R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0,
            [Fraction(19, 2)] + [t + Fraction(10) for t in dec_ts_all_inc],
            [Fraction(1)] + list(dec_rem_all_inc),
        ),
        "step_down_time_min": Decimal("10.0"),
    }
    tr71_out = evaluate_harvest1_tracer_and_outlet_gate({**valid_combined, "dec134_insulin_trace": ins71}, dec134_evaluator=dec134_evaluator)
    require(
        tr71_out["verdict"] == "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
        and tr71_out["passed"] is False
        and tr71_out["combined_gate_passed"] is False,
        f"TR71 pre-step insulin datum (9.5 < 10.0) was not held: {tr71_out}",
    )

    # TR72: Conflicting, null, bool, negative, non-numeric, or overflowing insulin step-origin aliases -> ALL HOLD!
    ins72_base = _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + Fraction(10) for t in dec_ts_all_inc], dec_rem_all_inc)
    for extra_ins, extra_pay in (
        ({"step_down_time_min": Decimal("10.0"), "low2_onset_min": Decimal("10.3")}, {}),
        ({"step_down_time_min": None}, {}),
        ({"valve_switch_time_min": False}, {}),
        ({"washout_onset_min": Decimal("-1.0")}, {}),
        ({"event_time_min": Decimal("1e500")}, {}),
        ({"step_time_min": "10.0"}, {}),
        ({}, {"dec134_step_down_time_min": Decimal("9.7")}),
    ):
        tr72_out = evaluate_harvest1_tracer_and_outlet_gate(
            {**valid_combined, **extra_pay, "dec134_insulin_trace": {**ins72_base, **extra_ins}},
            dec134_evaluator=dec134_evaluator,
        )
        require(
            tr72_out["verdict"] == "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
            and tr72_out["passed"] is False
            and tr72_out["combined_gate_passed"] is False,
            f"TR72 malformed/conflicting DEC-134 origin guard failed for {extra_ins}/{extra_pay}: {tr72_out}",
        )

    # TR73: Unbound offset clock (NO step-event key declared on dec134_insulin_trace) keeps exact rebasing
    # AND explicitly surfaces narrower scope 'sampled_tail_relative_to_first_observation_no_step_event_declared'!
    tr73_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "dec134_insulin_trace": _make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + Fraction(106, 100) for t in dec_ts_all_inc], dec_rem_all_inc)},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr73_out["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
        and tr73_out["combined_gate_passed"] is True
        and tr73_out["dec134_insulin_origin_scope"] == "sampled_tail_relative_to_first_observation_no_step_event_declared"
        and tr73_out["dec134_step_event_bound"] is False
        and tr73_out["dec134_summary"]["origin_scope"] == "sampled_tail_relative_to_first_observation_no_step_event_declared"
        and tr73_out["dec134_summary"]["step_event_bound"] is False,
        f"TR73 unbound offset DEC-134 origin_scope check failed: {tr73_out}",
    )

    # TR74: Extended tracer alias coverage (low2_onset_min left-censored -> HOLD) AND slow tracer + left-censored insulin -> HOLD!
    tr74a = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "low2_onset_min": Decimal("10.0"), "tracer_trace": tr_shifted_10_censored, "expected_eluted_mass": mass_r3p_plateau_full},
        dec134_evaluator=dec134_evaluator,
    )
    tr74b = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_r3p_bad_t50, "expected_eluted_mass": mass_r3p_bad_t50, "dec134_insulin_trace": ins69_cens},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr74a["verdict"] == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
        and tr74b["verdict"] == "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED",
        f"TR74 extended alias / slow-tracer left-censored insulin check failed: {tr74a}, {tr74b}",
    )

    # TR75: Solo nested dec134_-prefixed aliases inside dec134_insulin_trace with left-censored t_ins[0]=10.3 -> HOLD!
    for nested_pref_k in (
        "dec134_step_down_time_min",
        "dec134_valve_switch_time_min",
        "dec134_low2_onset_min",
        "dec134_insulin_step_down_time_min",
        "DEC134_STEP_DOWN_TIME_MIN",
        "insulin_step_down_time_min",
    ):
        ins75 = {
            **_make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, ins_step10_full_ts[1:], ins_step10_full_rem[1:]),
            nested_pref_k: Decimal("10.0"),
        }
        tr75_out = evaluate_harvest1_tracer_and_outlet_gate(
            {**valid_combined, "step_down_time_min": Decimal("10.0"), "tracer_trace": tr_step10_ok, "dec134_insulin_trace": ins75},
            dec134_evaluator=dec134_evaluator,
        )
        require(
            tr75_out["verdict"] == "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
            and tr75_out["passed"] is False
            and tr75_out["combined_gate_passed"] is False
            and tr75_out["dec134_step_event_bound"] is False
            and tr75_out["route_retirement_authorized"] is False,
            f"TR75 nested prefixed alias {nested_pref_k} was not held: {tr75_out}",
        )

    # TR76: Conflicting nested unprefixed (10.3 matching t[0]) + nested prefixed (10.0) aliases -> HOLD!
    # Also verify tracer top-level conflicting step_down_time_min vs tracer_step_down_time_min -> HOLD!
    ins76_conf = {
        **_make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, ins_step10_full_ts[1:], ins_step10_full_rem[1:]),
        "step_down_time_min": Decimal("10.3"),
        "dec134_step_down_time_min": Decimal("10.0"),
    }
    tr76a = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "step_down_time_min": Decimal("10.0"), "tracer_trace": tr_step10_ok, "dec134_insulin_trace": ins76_conf},
        dec134_evaluator=dec134_evaluator,
    )
    tr76b = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "step_down_time_min": Decimal("10.0"), "tracer_step_down_time_min": Decimal("10.16"), "tracer_trace": tr_step10_ok},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr76a["verdict"] == "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED"
        and tr76a["combined_gate_passed"] is False
        and tr76b["verdict"] == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
        and tr76b["combined_gate_passed"] is False,
        f"TR76 conflicting prefixed/unprefixed aliases failed: ins={tr76a}, tracer={tr76b}",
    )

    # TR77: Matching nested dec134_step_down_time_min=10.0 with t_ins[0]=10.0 -> PASS (passing curve) & FLAG (t50=4.60 curve),
    # BOTH reporting step_aligned_uncensored_washout and dec134_step_event_bound=True; plus matching tracer_step_down_time_min=10.0!
    ins77_pass = {
        **_make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, [t + Fraction(10) for t in dec_ts_all_inc], dec_rem_all_inc),
        "dec134_step_down_time_min": Decimal("10.0"),
    }
    ins77_flag = {
        **_make_ins_block("R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0, ins_step10_full_ts, ins_step10_full_rem),
        "dec134_step_down_time_min": Decimal("10.0"),
    }
    tr77_pass = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_step_down_time_min": Decimal("10.0"), "tracer_trace": tr_step10_ok, "dec134_insulin_trace": ins77_pass},
        dec134_evaluator=dec134_evaluator,
    )
    tr77_flag = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_step_down_time_min": Decimal("10.0"), "tracer_trace": tr_step10_ok, "dec134_insulin_trace": ins77_flag},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr77_pass["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
        and tr77_pass["combined_gate_passed"] is True
        and tr77_pass["dec134_insulin_origin_scope"] == "step_aligned_uncensored_washout"
        and tr77_pass["dec134_step_event_bound"] is True
        and tr77_flag["verdict"] == "FLAG_GEOMETRY_FAIL_DEC134_INSULIN_TAIL_PENDING_OWNING_REVIEW"
        and tr77_flag["combined_gate_passed"] is False
        and tr77_flag["dec134_insulin_origin_scope"] == "step_aligned_uncensored_washout"
        and tr77_flag["dec134_step_event_bound"] is True,
        f"TR77 matching nested dec134_step_down_time_min controls failed: pass={tr77_pass}, flag={tr77_flag}",
    )

    # TR78: Boundary control with negative baseline-relative sample ([100, 50, 10, 5, -1, 0, ...] at 0.5-min
    # early spacing then 1.0-min late spacing through 15.0 min; expected_eluted_mass=67.5).
    # Exact signed baseline-adjusted trapezoidal mass = 57.0 -> 57/67.5 = 84.4444% (< 85% -> MUST HOLD, NEVER PASS!).
    tr_neg_excess_times = [Decimal("0.5") * i for i in range(11)] + [Decimal(t) for t in range(6, 16)]
    tr_neg_excess_vals = [Decimal("100"), Decimal("50"), Decimal("10"), Decimal("5"), Decimal("-1")]
    tr_neg_excess = [
        {
            "t_min": tv,
            "conc": Decimal("2.0") + (tr_neg_excess_vals[idx] if idx < len(tr_neg_excess_vals) else Decimal("0")),
        }
        for idx, tv in enumerate(tr_neg_excess_times)
    ]
    tr78_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_neg_excess, "expected_eluted_mass": Decimal("67.5")},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr78_out["verdict"] == "HOLD_INVALID_OR_CENSORED_TRACER_TRACE"
        and tr78_out["passed"] is False
        and tr78_out["combined_gate_passed"] is False
        and tr78_out["route_retirement_authorized"] is False
        and tr78_out.get("derived_mass_recovery_pct") == 84.4444,
        f"TR78 negative baseline-relative signed-trapezoid 84.4444% boundary failed: {tr78_out}",
    )

    # TR79: Exact signed-trapezoid positive control (95.0% exact), exact 85.0% inclusive boundary (PASS),
    # and sub-ULP <85.0% exact boundary (HOLD) on the identical negative baseline-relative trace!
    tr79_pass95 = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_neg_excess, "expected_eluted_mass": Decimal("60.0")},
        dec134_evaluator=dec134_evaluator,
    )
    tr79_exact85 = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_neg_excess, "flow_rate_ml_min": Decimal("0.85"), "expected_eluted_mass": Decimal("57.0")},
        dec134_evaluator=dec134_evaluator,
    )
    tr79_sub85 = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_neg_excess, "flow_rate_ml_min": Decimal("0.84999999999999999"), "expected_eluted_mass": Decimal("57.0")},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr79_pass95["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
        and tr79_pass95["derived_mass_recovery_pct"] == 95.0
        and tr79_exact85["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
        and tr79_exact85["derived_mass_recovery_pct"] == 85.0
        and tr79_sub85["verdict"] == "HOLD_INVALID_OR_CENSORED_TRACER_TRACE"
        and tr79_sub85["combined_gate_passed"] is False,
        f"TR79 signed-trapezoid positive/boundary controls failed: p95={tr79_pass95}, e85={tr79_exact85}, s85={tr79_sub85}",
    )

    # TR80: Unobserved 30-min tail past minute 15 attempting to drag 213.21% signed recovery down to 100% -> HOLD!
    tr_213_vals = [Decimal("100"), Decimal("50"), Decimal("10"), Decimal("4"), Decimal("-1")]
    tr_213_15m = [
        {
            "t_min": tv,
            "conc": Decimal("5.0") + (tr_213_vals[idx] if idx < len(tr_213_vals) else Decimal("0")),
        }
        for idx, tv in enumerate(tr_neg_excess_times)
    ]
    tr80_base = evaluate_harvest1_tracer_and_outlet_gate(
        {
            **valid_combined,
            "baseline_conc": Decimal("5.0"),
            "prestep_plateau_conc": Decimal("105.0"),
            "tracer_trace": tr_213_15m,
            "expected_eluted_mass": Decimal("26.5"),
        },
        dec134_evaluator=dec134_evaluator,
    )
    tr80_tail45 = evaluate_harvest1_tracer_and_outlet_gate(
        {
            **valid_combined,
            "baseline_conc": Decimal("5.0"),
            "prestep_plateau_conc": Decimal("105.0"),
            "tracer_trace": tr_213_15m + [{"t_min": Decimal("45.0"), "conc": Decimal("3.0")}],
            "expected_eluted_mass": Decimal("26.5"),
        },
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr80_base["verdict"] == "HOLD_INVALID_OR_CENSORED_TRACER_TRACE"
        and tr80_base.get("derived_mass_recovery_pct") == 213.2075
        and tr80_tail45["verdict"] == "HOLD_INVALID_TRACER_SAMPLING_CADENCE"
        and tr80_tail45["passed"] is False
        and tr80_tail45["combined_gate_passed"] is False
        and tr80_tail45["route_retirement_authorized"] is False,
        f"TR80 30-min post-15m below-baseline tail guard failed: base={tr80_base}, tail45={tr80_tail45}",
    )

    # TR81: Unobserved 10-min tail past minute 15 attempting to lift 84.4444% signed recovery up to 100% -> HOLD!
    tr81_tail25 = evaluate_harvest1_tracer_and_outlet_gate(
        {
            **valid_combined,
            "tracer_trace": tr_neg_excess + [{"t_min": Decimal("25.0"), "conc": Decimal("4.1")}],
            "expected_eluted_mass": Decimal("67.5"),
        },
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr81_tail25["verdict"] == "HOLD_INVALID_TRACER_SAMPLING_CADENCE"
        and tr81_tail25["passed"] is False
        and tr81_tail25["combined_gate_passed"] is False
        and tr81_tail25["route_retirement_authorized"] is False,
        f"TR81 10-min post-15m positive tail guard failed: {tr81_tail25}",
    )

    # TR82: Dense post-15-min (1.0 min cadence through 20.0 min) PASSES with 0 false positives, while
    # exact sub-ULP >1.0 min gap past minute 15 (15.0 -> 16.0000000000000001) emits HOLD_INVALID_TRACER_SAMPLING_CADENCE!
    tr_20m_dense = tr_neg_excess + [{"t_min": Decimal(t), "conc": Decimal("2.0")} for t in range(16, 21)]
    tr_20m_subulp_gap = tr_neg_excess + [
        {"t_min": Decimal("16.0000000000000001"), "conc": Decimal("2.0")},
        {"t_min": Decimal("17.0"), "conc": Decimal("2.0")},
        {"t_min": Decimal("18.0"), "conc": Decimal("2.0")},
        {"t_min": Decimal("19.0"), "conc": Decimal("2.0")},
        {"t_min": Decimal("20.0"), "conc": Decimal("2.0")},
    ]
    tr82_pass = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_20m_dense, "expected_eluted_mass": Decimal("60.0")},
        dec134_evaluator=dec134_evaluator,
    )
    tr82_gap = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "tracer_trace": tr_20m_subulp_gap, "expected_eluted_mass": Decimal("60.0")},
        dec134_evaluator=dec134_evaluator,
    )
    require(
        tr82_pass["verdict"] == "PASS_HARVEST1_COMBINED_TRACER_AND_DEC134_SCREEN_NON_AUTHORIZING"
        and tr82_pass["combined_gate_passed"] is True
        and tr82_gap["verdict"] == "HOLD_INVALID_TRACER_SAMPLING_CADENCE"
        and tr82_gap["combined_gate_passed"] is False,
        f"TR82 dense post-15m vs sub-ULP post-15m gap control failed: pass={tr82_pass}, gap={tr82_gap}",
    )

    # TR83 (R2-MODEL-02): Sparse [0, 8, 15] / [1, 0, 0] washout trace rejected fail-closed with cadence HOLD & monotone bounds
    sparse_ins = _make_ins_block(
        "R3P", "GEOM-R3P-B1-80", "FIX-BENCH-01", "LOT-H1-001", 80.0,
        [Decimal("0"), Decimal("8"), Decimal("15")],
        [Decimal("1"), Decimal("0"), Decimal("0")],
    )
    sparse_ins["mass_recovery_fraction"] = Decimal("1.0")
    tr83_out = evaluate_harvest1_tracer_and_outlet_gate(
        {**valid_combined, "dec134_insulin_trace": sparse_ins}, dec134_evaluator=dec134_evaluator
    )
    tr83_ref = _canonical_dec134_parity_reference(
        [Decimal("0"), Decimal("8"), Decimal("15")],
        [Decimal("1"), Decimal("0"), Decimal("0")],
        mass_recovery_fraction=Decimal("1.0"),
    )
    require(
        tr83_out["verdict"] == "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE"
        and tr83_out["passed"] is False
        and tr83_out["combined_gate_passed"] is False
        and tr83_out["dec134_monotone_bounds"]["monotone_interval_straddles_threshold"] is True
        and tr83_ref["verdict"] == "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE",
        f"TR83 sparse [0,8,15] cadence guard failed: out={tr83_out}, ref={tr83_ref}",
    )

    # TR84 (R2-MODEL-09): Exact Fraction arithmetic prevents BOTH binary64 false-FAIL ([0,4.48,4.69,8,15] -> t50=4.5 exact)
    # AND binary64 false-PASS ([0,4.5000000000000001,10,15] -> t50>4.5 exact)!
    ref84_pass = _canonical_dec134_parity_reference(
        [Decimal("0"), Decimal("4.48"), Decimal("4.69"), Decimal("8"), Decimal("15")],
        [Decimal("1"), Decimal("0.504"), Decimal("0.462"), Decimal("0.1"), Decimal("0")],
        mass_recovery_fraction=Decimal("1.0"),
        enforce_sampling_cadence=False,
    )
    ref84_fail = _canonical_dec134_parity_reference(
        [Decimal("0"), Decimal("4.5000000000000001"), Decimal("10"), Decimal("15")],
        [Decimal("1"), Decimal("0.5"), Decimal("0.1"), Decimal("0")],
        mass_recovery_fraction=Decimal("1.0"),
        enforce_sampling_cadence=False,
    )
    dense84_ts_pass, dense84_rem_pass = _densify_exact_washout(
        [Decimal("0"), Decimal("4.48"), Decimal("4.69"), Decimal("8"), Decimal("15")],
        [Decimal("1"), Decimal("0.504"), Decimal("0.462"), Decimal("0.1"), Decimal("0")],
    )
    dense84_ref_pass = _canonical_dec134_parity_reference(
        dense84_ts_pass, dense84_rem_pass, mass_recovery_fraction=Decimal("1.0"), enforce_sampling_cadence=True
    )
    dense84_ts_fail, dense84_rem_fail = _densify_exact_washout(
        [Decimal("0"), Decimal("4.5000000000000001"), Decimal("10"), Decimal("15")],
        [Decimal("1"), Decimal("0.5"), Decimal("0.1"), Decimal("0")],
    )
    dense84_ref_fail = _canonical_dec134_parity_reference(
        dense84_ts_fail, dense84_rem_fail, mass_recovery_fraction=Decimal("1.0"), enforce_sampling_cadence=True
    )
    require(
        ref84_pass["verdict"] == "PASS_DEC134_WASHOUT_TAIL_GATE"
        and ref84_pass["t50_min"] == 4.5
        and dense84_ref_pass["verdict"] == "PASS_DEC134_WASHOUT_TAIL_GATE"
        and ref84_fail["verdict"] == "FAIL_DEC134_WASHOUT_TAIL_EXCEEDED"
        and dense84_ref_fail["verdict"] == "FAIL_DEC134_WASHOUT_TAIL_EXCEEDED",
        f"TR84 exact Fraction boundary check failed: pass={ref84_pass}, fail={ref84_fail}",
    )

    harvest1_tests_total = len(tracer_cases) + 37

    # (5) Harvest 2 Preregistered Four-Endpoint Decision Rule Tests (20 cases — exact rational, physical upper bounds & fail-first!)
    h2_pass = {
        "route": "R3P",
        "geometry_mode": "DOSE_MATCHED_GY020_CONTRAST_B1_VARIABLE_PITCH",
        "pitch_80um_um": 142.22,
        "pitch_100um_um": 198.76,
        "assay_loading_denominator": "ACTUAL_MATCHED_IMPLANTED_IEQ_DOSE",
        "actual_implanted_ieq_cm2_80": 1500.0,
        "actual_implanted_ieq_cm2_100": 1500.0,
        "n_paired_split_lot_blocks": 6,
        "po2_diff_l95_mmhg": 2.4,
        "po2_diff_point_mmhg": 3.3,
        "po2_diff_u95_mmhg": 4.2,
        "min_block_po2_80_mmhg": 18.5,
        "gate_resp1_ocr_ratio": 1.03,
        "net2_net1_diff_l95": -0.02,
        "net2_net1_diff_point": 0.01,
        "net2_net1_diff_u95": 0.04,
        "gcg_auc_ratio_l95": 0.91,
        "gcg_auc_ratio_point": 0.97,
        "gcg_auc_ratio_u95": 1.04,
        "eta_reagg_ratio_l95": 0.90,
        "eta_reagg_ratio_point": 0.95,
        "eta_reagg_ratio_u95": 1.01,
        "gate0m_all_endpoints_passed": True,
        "harvest1_rule_s8_passed": True,
    }
    h2_cases = [
        ("H2_01_descriptive_screen_pass_retains_incumbent", h2_pass, True, "DESCRIPTIVE_SCREEN_80UM_CANDIDATE_ELIGIBLE_RETAIN_100UM_PENDING_ARCHIVE"),
        ("H2_02_block_r4_omentum_gy034", {**h2_pass, "route": "R4"}, False, "BLOCK_HARVEST2_EXCLUDED_ROUTE_GY034_OR_GY028"),
        ("H2_03_block_fixed_pitch_r3p_gy028", {**h2_pass, "geometry_mode": "FIXED_PITCH_GY028_MOLD"}, False, "BLOCK_HARVEST2_EXCLUDED_FIXED_PITCH_GY028"),
        ("H2_04_block_identical_pitch_values", {**h2_pass, "pitch_80um_um": 198.76, "pitch_100um_um": 198.76}, False, "BLOCK_HARVEST2_EXCLUDED_FIXED_PITCH_GY028"),
        ("H2_05_fail_paired_dose_mismatch_768_vs_1500", {**h2_pass, "actual_implanted_ieq_cm2_80": 768.0, "actual_implanted_ieq_cm2_100": 1500.0}, False, "FAIL_HARVEST2_PAIRED_DOSE_MISMATCH"),
        ("H2_06_fail_negative_ocr_ratio", {**h2_pass, "gate_resp1_ocr_ratio": -0.5}, False, "FAIL_HARVEST2_INVALID_PHYSICAL_OCR_RATIO"),
        ("H2_07_hold_wrong_denominator_equal_starting_cells", {**h2_pass, "assay_loading_denominator": "EQUAL_STARTING_CELLS"}, False, "HOLD_HARVEST2_WRONG_ASSAY_DENOMINATOR"),
        ("H2_08_fail_first_20pct_point_yield_loss_even_with_straddling_ci", {**h2_pass, "eta_reagg_ratio_l95": 0.72, "eta_reagg_ratio_point": 0.80, "eta_reagg_ratio_u95": 0.90}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_09_hold_straddling_net2_net1_ci_with_passing_point", {**h2_pass, "net2_net1_diff_l95": -0.07, "net2_net1_diff_point": -0.02, "net2_net1_diff_u95": 0.03}, False, "HOLD_INCONCLUSIVE_RETAIN_100UM"),
        ("H2_10_fail_dominates_straddling_ci", {**h2_pass, "net2_net1_diff_l95": -0.07, "net2_net1_diff_point": -0.02, "net2_net1_diff_u95": 0.03, "gcg_auc_ratio_l95": 0.70, "gcg_auc_ratio_point": 0.75, "gcg_auc_ratio_u95": 0.80}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_11_fail_exact_decimal_14p9999999999999999_below_15mmhg", {**h2_pass, "min_block_po2_80_mmhg": Decimal("14.9999999999999999")}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_12_fail_exact_decimal_1p0970000000000001_above_ocr_cap", {**h2_pass, "gate_resp1_ocr_ratio": Decimal("1.0970000000000001")}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_13_fail_first_14mmhg_with_missing_glucagon_never_holds", {k: v for k, v in h2_pass.items() if not k.startswith("gcg_")} | {"min_block_po2_80_mmhg": Decimal("14.0")}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_14_fail_first_ocr_1p2_with_missing_yield_never_holds", {k: v for k, v in h2_pass.items() if not k.startswith("eta_")} | {"gate_resp1_ocr_ratio": Decimal("1.20")}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_15_hold_exact_decimal_1p9999999999999999_po2_diff_l95", {**h2_pass, "po2_diff_l95_mmhg": Decimal("1.9999999999999999")}, False, "HOLD_INCONCLUSIVE_RETAIN_100UM"),
        ("H2_16_fail_impossible_po2_1e500_mmhg", {**h2_pass, "min_block_po2_80_mmhg": Decimal("1e500")}, False, "FAIL_HARVEST2_INVALID_PHYSICAL_METRIC"),
        ("H2_17_fail_impossible_po2_500_mmhg_with_missing_gcg", {k: v for k, v in h2_pass.items() if not k.startswith("gcg_")} | {"min_block_po2_80_mmhg": Decimal("500")}, False, "FAIL_HARVEST2_INVALID_PHYSICAL_METRIC"),
        ("H2_18_fail_impossible_eta_ratio_50", {**h2_pass, "eta_reagg_ratio_point": Decimal("50"), "eta_reagg_ratio_u95": Decimal("60")}, False, "FAIL_HARVEST2_INVALID_PHYSICAL_METRIC"),
        ("H2_19_fail_impossible_gcg_ratio_500", {**h2_pass, "gcg_auc_ratio_point": Decimal("500"), "gcg_auc_ratio_u95": Decimal("600")}, False, "FAIL_HARVEST2_INVALID_PHYSICAL_METRIC"),
        ("H2_20_fail_impossible_po2_diff_200_mmhg", {**h2_pass, "po2_diff_point_mmhg": Decimal("200"), "po2_diff_u95_mmhg": Decimal("210")}, False, "FAIL_HARVEST2_INVALID_PHYSICAL_METRIC"),
        ("H2_21_fail_first_yield_point_0p75_with_reversed_l95_and_missing_gcg", {k: v for k, v in h2_pass.items() if not k.startswith("gcg_")} | {"eta_reagg_ratio_l95": Decimal("0.90"), "eta_reagg_ratio_point": Decimal("0.75"), "eta_reagg_ratio_u95": Decimal("0.95")}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_22_hold_reversed_partial_gcg_l95_0p90_u95_0p70_missing_point", {**h2_pass, "gcg_auc_ratio_l95": Decimal("0.90"), "gcg_auc_ratio_point": None, "gcg_auc_ratio_u95": Decimal("0.70")}, False, "HOLD_INVALID_CI_ORDERING"),
        ("H2_23_hold_reversed_partial_gcg_point_0p92_u95_0p70_missing_l95", {**h2_pass, "gcg_auc_ratio_l95": None, "gcg_auc_ratio_point": Decimal("0.92"), "gcg_auc_ratio_u95": Decimal("0.70")}, False, "HOLD_INVALID_CI_ORDERING"),
        ("H2_24_fail_first_separately_valid_po2_14mmhg_with_reversed_partial_gcg", {**h2_pass, "min_block_po2_80_mmhg": Decimal("14.0"), "gcg_auc_ratio_l95": Decimal("0.90"), "gcg_auc_ratio_point": None, "gcg_auc_ratio_u95": Decimal("0.70")}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
        ("H2_25_fail_well_ordered_partial_gcg_l95_0p60_u95_0p70_missing_point", {**h2_pass, "gcg_auc_ratio_l95": Decimal("0.60"), "gcg_auc_ratio_point": None, "gcg_auc_ratio_u95": Decimal("0.70")}, False, "RETAIN_100UM_INCUMBENT_FAIL"),
    ]
    for tname, inp, exp_desc_pass, exp_verdict in h2_cases:
        out = evaluate_harvest2_cluster_selection_rule(inp)
        require(
            out["descriptive_screen_passed"] is exp_desc_pass
            and out["incumbent_100um_displaced"] is False
            and out["retain_100um_incumbent"] is True
            and out["clinical_adoption_authorized"] is False
            and out["verdict"] == exp_verdict,
            f"Harvest 2 test {tname} failed: {out}",
        )

    return {
        "offgrid_guard_028_aliquot_tests_passed": len(aliquot_cases),
        "offgrid_guard_028_standalone_adoption_tests_passed": len(standalone_adoption_cases),
        "offgrid_guard_028_prelab_boundary_checks_passed": boundary_checks_count,
        "harvest1_tracer_and_live_dec134_tests_passed": harvest1_tests_total,
        "harvest2_decision_rule_tests_passed": len(h2_cases),
        "canonical_live_dec134_invoked": True,
        "composite_release_static_ast_boundary_verified": True,
        "composite_release_runtime_delegate_executed": False,
        "full_owning_rule_s8_adjudicated": False,
        "pinned_live_openislet_scripts_sha256_verified": True,
        "in_memory_zero_disk_io_self_tests_verified": True,
    }


# ---------------------------------------------------------------------------
# (D) Live 2^24 Parity, Latent-Allocation Interval & Design D Leverage
# ---------------------------------------------------------------------------
def verify_live_2p24_and_design_d_leverage(
    openislet_root: Path, phase1_receipt_path: Path
) -> Dict[str, Any]:
    w7 = load_live_wave7_module(openislet_root)
    live_dec134_fn = load_live_dec134_evaluator(openislet_root)
    captured: Dict[str, Any] = {}
    orig_eval = w7.eval_exact_n_arm

    def _spy_eval(*args: Any, **kwargs: Any) -> Any:
        captured["args"] = args
        captured["kwargs"] = kwargs
        return orig_eval(*args, **kwargs)

    w7.eval_exact_n_arm = _spy_eval
    try:
        res = w7._eval_wave7_in_wave6_state(
            "W7_COMBINED_CENTRAL", a_on=True, b_on=True, c_on=True, tier="CENTRAL", ceiling_lift=True
        )
    finally:
        w7.eval_exact_n_arm = orig_eval

    l0 = w7.eval_core_3arm_l0()
    require(abs(l0["modular_exact"] - 54.116275172928866) <= 1e-9, "Core 3-arm modular drift")
    require(abs(l0["locked_exact"] - 50.7781980352321) <= 1e-9, "Core 3-arm locked drift")

    mod_pct = float(res["modular_exact"])
    locked_pct = float(res["locked_exact"])
    ceil_pct = float(res["ceiling_exact"])
    design_a_pct = float(res["design_a_standalone_exact"]) * 100.0
    design_a_leak_pp = float(res["design_a_only_coated_route_modular_mass_pp"])
    h1_allo_locked_pct = float(res["design_a_4_marginals_exact"][0]) * 100.0

    require(abs(mod_pct - 73.52394775) <= 1e-6, f"Live Wave-7 modular mismatch: {mod_pct:.8f}%")
    require(abs(locked_pct - 72.41796901) <= 1e-6, f"Live Wave-7 locked mismatch: {locked_pct:.8f}%")
    require(abs(ceil_pct - 76.73453640) <= 1e-6, f"Live Wave-7 ceiling mismatch: {ceil_pct:.8f}%")
    require(abs(design_a_pct - 26.996112) <= 1e-5, f"Design A frozen standalone mismatch: {design_a_pct:.6f}%")
    require(abs(design_a_leak_pp) <= 1e-12, f"Design A coated-route leak non-zero: {design_a_leak_pp}")
    require(abs(h1_allo_locked_pct - 88.0) <= 1e-9, f"Gate 28-A H1_allo lock mismatch: {h1_allo_locked_pct}")

    p1_doc = strict_parse_json(read_utf8_lf_only(phase1_receipt_path, "phase1_receipt"), "phase1_receipt")
    p1_check = verify_phase1_receipt_content(p1_doc, mod_pct, w7.canonical_json_bytes)

    spoof_failed = False
    try:
        verify_phase1_receipt_content(
            {"schema_version": EXPECTED_PHASE1_SCHEMA_VERSION, "portable_payload_sha256": EXPECTED_PHASE1_PORTABLE_SHA256},
            mod_pct,
            w7.canonical_json_bytes,
        )
    except RuntimeError:
        spoof_failed = True
    require(spoof_failed, "Digest-only Phase-1 spoof payload was not rejected")

    zero_odds_rejected = False
    try:
        verify_phase1_receipt_content(p1_doc, 0.0, w7.canonical_json_bytes)
    except RuntimeError:
        zero_odds_rejected = True
    require(zero_odds_rejected, "Phase-1 quantitative parity failed to reject expected_w7_mod_pct=0.0")

    _arms_h4_eval, dists, _caps, routes_vec, cell_classes, compat_map = captured["args"]
    d1, d2, d3, d4 = dists

    p_unc_down = sum(p for m4, p in enumerate(d4) if (m4 & 63) == 0)
    p_all6_down = d4[0]
    u0_lift = p_unc_down - p_all6_down
    univ_shock_share_pct = (0.05 / p_unc_down) * 100.0
    coated_shock_lower_pct = ((0.05 - u0_lift) / p_all6_down) * 100.0
    coated_shock_upper_pct = (0.05 / p_all6_down) * 100.0
    require(abs(p_unc_down * 100.0 - 6.595539) <= 1e-4, f"Uncoated outage prob mismatch: {p_unc_down*100:.6f}%")
    require(abs(univ_shock_share_pct - 75.8088) <= 0.01, f"Universal shock share mismatch: {univ_shock_share_pct:.4f}%")
    require(abs(coated_shock_lower_pct - 68.5671) <= 0.01, f"Coated shock lower bound mismatch: {coated_shock_lower_pct:.4f}%")
    require(abs(coated_shock_upper_pct - 98.5026) <= 0.01, f"Coated shock upper bound mismatch: {coated_shock_upper_pct:.4f}%")

    win_bits_for_m4: List[int] = []
    for m4 in range(len(d4)):
        up_routes = {routes_vec[j] for j in range(len(routes_vec)) if (m4 >> j) & 1}
        wb = 0
        for i in range(len(cell_classes)):
            if compat_map[cell_classes[i]] & up_routes:
                wb |= 1 << i
        win_bits_for_m4.append(wb)

    d123: Dict[int, float] = {}
    for m1, p1 in enumerate(d1):
        if p1 == 0.0:
            continue
        c_m1 = m1 | (((m1 >> 1) & 1) << 6) | (((m1 >> 3) & 1) << 7)
        for m2, p2 in enumerate(d2):
            if p2 == 0.0:
                continue
            m12 = c_m1 & m2
            for m3, p3 in enumerate(d3):
                if p3 == 0.0:
                    continue
                k = m12 & m3
                d123[k] = d123.get(k, 0.0) + p1 * p2 * p3

    mod_recomp = 0.0
    m_a = 0.0
    m_all6 = 0.0
    compat_plus_all6 = 0.0
    for m123, p123 in d123.items():
        for m4, p4 in enumerate(d4):
            if p4 == 0.0:
                continue
            if (m123 & win_bits_for_m4[m4]) != 0:
                mod_recomp += p123 * p4
            elif (m4 & 63) == 0:
                if m123 & 1:
                    m_a += p123 * p4
                if m123 & 63:
                    m_all6 += p123 * p4
            elif m123 & 63:
                compat_plus_all6 += p123 * p4

    require(abs(mod_recomp * 100.0 - mod_pct) <= 1e-10, "Independent 2^24 modular recomputation mismatch")
    proj_a_2_3 = (mod_recomp + m_a * (2.0 / 3.0)) * 100.0
    proj_all6_2_3 = (mod_recomp + m_all6 * (2.0 / 3.0)) * 100.0
    require(abs(m_a * 100.0 - 2.06210) <= 1e-4 and abs(proj_a_2_3 - 74.8987) <= 1e-3, "Design A narrow pool mismatch")
    require(abs(m_all6 * 100.0 - 4.21170) <= 1e-4 and abs(proj_all6_2_3 - 76.3317) <= 1e-3, "All-6 narrow pool mismatch")

    gain_d_eligible = 0.0
    harm_d_incumbent = 0.0
    for m1, p1 in enumerate(d1):
        if p1 == 0.0:
            continue
        c_m1 = m1 | (((m1 >> 1) & 1) << 6) | (((m1 >> 3) & 1) << 7)
        d1_on = (m1 >> 4) & 1
        allo_on = (m1 & 15) != 0
        for m2, p2 in enumerate(d2):
            if p2 == 0.0 or not ((m2 >> 4) & 1):
                continue
            for m3, p3 in enumerate(d3):
                if p3 == 0.0 or not ((m3 >> 4) & 1):
                    continue
                p123 = p1 * p2 * p3
                m123_no_d = (c_m1 & m2 & m3) & ~16
                p4_pivotal = sum(
                    p4
                    for m4, p4 in enumerate(d4)
                    if p4 > 0.0 and (m123_no_d & win_bits_for_m4[m4]) == 0 and (win_bits_for_m4[m4] & 16)
                )
                if d1_on:
                    harm_d_incumbent += p123 * p4_pivotal
                elif allo_on:
                    gain_d_eligible += p123 * p4_pivotal

    gain_d_pp = gain_d_eligible * 100.0
    harm_d_pp = harm_d_incumbent * 100.0
    harm_to_gain_ratio = harm_d_pp / gain_d_pp
    breakeven_harm_at_r50_pct = (0.50 / harm_to_gain_ratio) * 100.0
    # Purely illustrative stress-test assumption at h = 3/14 (21.43%); no frozen cohort rows claimed
    illustrative_h_21p43_net_pp = gain_d_pp * 1.0 - harm_d_pp * (3.0 / 14.0)
    max_guard028_exposure_pp = harm_d_pp * 0.005

    require(abs(gain_d_pp - 0.610058) <= 1e-4, f"Design D gain slope mismatch: {gain_d_pp:.6f}")
    require(abs(harm_d_pp - 4.758451) <= 1e-4, f"Design D harm slope mismatch: {harm_d_pp:.6f}")
    require(abs(harm_to_gain_ratio - 7.80) <= 1e-9, f"Design D harm-to-gain ratio drift: {harm_to_gain_ratio:.9f}")
    require(abs(breakeven_harm_at_r50_pct - 6.410256) <= 1e-4, "Break-even harm at r=50% mismatch")
    require(illustrative_h_21p43_net_pp < -0.40, f"Illustrative h=21.43% sensitivity check failed: {illustrative_h_21p43_net_pp:.6f}")

    policy_tests = run_policy_and_tracer_self_tests(live_dec134_fn, openislet_root)

    return {
        "booking_a_track1_delta_pp": 0.0,
        "live_wave7_modular_pct": round(mod_pct, 8),
        "live_wave7_locked_pct": round(locked_pct, 8),
        "live_wave7_ceiling_pct": round(ceil_pct, 8),
        "core_3arm_modular_pct": round(l0["modular_exact"], 4),
        "core_3arm_locked_pct": round(l0["locked_exact"], 4),
        "gate28a_h1_allo_locked_pct": round(h1_allo_locked_pct, 2),
        "design_a_standalone_pct": round(design_a_pct, 6),
        "design_a_coated_leak_pp": round(design_a_leak_pp, 6),
        "uncoated_h4_all4_down_pct": round(p_unc_down * 100.0, 6),
        "all6_h4_zero_pct": round(p_all6_down * 100.0, 6),
        "universal_5pct_shock_share_of_uncoated_pct": round(univ_shock_share_pct, 4),
        "coated_h4_zero_latent_shock_interval_pct": [round(coated_shock_lower_pct, 4), round(coated_shock_upper_pct, 4)],
        "narrow_pool_M_design_a_pp": round(m_a * 100.0, 5),
        "narrow_pool_M_all6_pp": round(m_all6 * 100.0, 5),
        "separate_compat_plus_all6_pp": round(compat_plus_all6 * 100.0, 5),
        "falsified_uniform_2_3_design_a_pct": round(proj_a_2_3, 4),
        "falsified_uniform_2_3_all6_pct": round(proj_all6_2_3, 4),
        "design_d_leverage": {
            "gain_slope_pp_per_r": round(gain_d_pp, 6),
            "harm_slope_pp_per_h": round(harm_d_pp, 6),
            "exact_harm_to_gain_ratio": round(harm_to_gain_ratio, 6),
            "breakeven_harm_at_r50_pct": round(breakeven_harm_at_r50_pct, 4),
            "illustrative_h_21p43pct_sensitivity_delta_at_r100_pp": round(illustrative_h_21p43_net_pp, 4),
            "illustrative_sensitivity_assumption_scope": "ILLUSTRATIVE_ASSUMPTION_ONLY_NO_FROZEN_SOURCE_COHORT_ROWS",
            "guard028_0p5pct_sensitivity_exposure_pp": round(max_guard028_exposure_pp, 4),
            "u95_binary_0_of_6_pct": round((1.0 - (0.05 ** (1.0 / 6.0))) * 100.0, 4),
            "required_n_for_0p5pct_binary_u95": math.ceil(math.log(0.05) / math.log(0.995)),
        },
        "policy_and_tracer_self_tests": policy_tests,
        "phase1_receipt_verification": p1_check,
        "phase1_digest_only_spoof_rejected": spoof_failed,
        "phase1_zero_expected_odds_rejected": zero_odds_rejected,
    }


# ---------------------------------------------------------------------------
# (E) Layout-Invariant Graveyard Card Validation (Frozen, 29-Row & 30-Row)
# ---------------------------------------------------------------------------
def validate_graveyard_card_strict(
    entry: Any,
    expected_cid: str,
    common_req_keys: Sequence[str],
    union_allowed_keys: Sequence[str],
    cite_cache: Mapping[str, Any],
) -> List[str]:
    """Enforce exact card-to-guard bijection, strict card-specific enums, and type-safe PMID checks."""
    require(isinstance(entry, dict), f"{expected_cid}: graveyard entry must be a JSON object")
    ekeys = set(entry.keys())
    missing = set(common_req_keys) - ekeys
    extra = ekeys - set(union_allowed_keys)
    require(not missing, f"{expected_cid}: missing mandatory keys {sorted(missing)}")
    require(not extra, f"{expected_cid}: unrecognized schema keys {sorted(extra)}")

    cid = entry.get("graveyard_card_id")
    gid = entry.get("guardrail_id")
    require(isinstance(cid, str) and cid == expected_cid, f"Expected card {expected_cid}, got {cid!r}")
    expected_gid = EXACT_CARD_TO_GUARD[expected_cid]
    require(isinstance(gid, str) and gid == expected_gid, f"{cid}: guardrail_id must be exact {expected_gid!r}, got {gid!r}")

    sev = entry.get("severity_level")
    require(isinstance(sev, str) and sev == "BLOCK", f"{cid}: severity_level must be string 'BLOCK', got {sev!r}")
    contrib = entry.get("contribution_id")
    require(isinstance(contrib, str) and contrib == CONTRIBUTION_ID, f"{cid}: contribution_id must be {CONTRIBUTION_ID!r}")
    dec = entry.get("decision_id")
    require(isinstance(dec, str) and dec == DECISION_ID, f"{cid}: decision_id must be {DECISION_ID!r}")

    status = entry.get("status")
    require(
        isinstance(status, str) and status in EXACT_CARD_ALLOWED_STATUSES[expected_cid],
        f"{cid}: status {status!r} not in card-specific allowlist",
    )
    curation = entry.get("curation_status")
    require(
        isinstance(curation, str) and curation in ALLOWED_CURATION_STATUSES,
        f"{cid}: invalid curation_status {curation!r}",
    )
    ev_basis = entry.get("evidence_basis_class")
    require(
        isinstance(ev_basis, str) and ev_basis in EXACT_CARD_ALLOWED_EVIDENCE_BASIS[expected_cid],
        f"{cid}: evidence_basis_class {ev_basis!r} not in card-specific allowlist",
    )

    summary = entry.get("summary")
    assay = entry.get("cheapest_falsification_assay")
    require(isinstance(summary, str) and len(summary.strip()) >= 200, f"{cid}: summary must be string >= 200 chars")
    require(isinstance(assay, str) and len(assay.strip()) >= 80, f"{cid}: cheapest_falsification_assay must be string >= 80 chars")

    pmids = entry.get("pmids")
    require(isinstance(pmids, list) and len(pmids) >= 4, f"{cid}: pmids must be list of >= 4 PMIDs")
    seen_pmids: set[str] = set()
    validated_pmids: List[str] = []
    for p in pmids:
        require(
            isinstance(p, str) and p.isascii() and p.isdigit() and len(p) >= 6,
            f"{cid}: invalid PMID token type or format {p!r}",
        )
        require(p not in seen_pmids, f"{cid}: duplicate PMID {p!r}")
        require(p not in FORBIDDEN_WRONG_PMIDS, f"{cid}: forbidden misattributed PMID {p!r}")
        require(p in cite_cache or p in PINNED_EXTRA_PUBMED_RECORDS, f"{cid}: unverified PMID {p!r}")
        seen_pmids.add(p)
        validated_pmids.append(p)
    return validated_pmids


def validate_merged_installed_graveyard_object(
    gy_doc: Mapping[str, Any],
    common_req_keys: Sequence[str],
    union_allowed_keys: Sequence[str],
    cite_cache: Mapping[str, Any],
) -> Dict[str, Any]:
    """Validate an installed/merged idea_graveyard_v0.5.json containing >= 29 off-grid rows with GY-038/039."""
    grid = gy_doc["graveyard_entries"]
    offgrid = gy_doc["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    require(len(grid) == 10, f"CHK-05 requires exactly 10 grid entries, got {len(grid)}")
    require(len(offgrid) >= 29, f"Installed merged graveyard must contain >= 29 off-grid rows, got {len(offgrid)}")
    card_ids: List[str] = []
    guard_ids: List[str] = []
    for item in offgrid:
        require(isinstance(item, dict), "Graveyard row must be dict")
        c = item.get("graveyard_card_id")
        g = item.get("guardrail_id")
        require(isinstance(c, str) and isinstance(g, str), "Graveyard row IDs must be strings")
        card_ids.append(c)
        guard_ids.append(g)
    require(len(card_ids) == len(set(card_ids)), "Duplicate graveyard_card_id in merged graveyard")
    require(len(guard_ids) == len(set(guard_ids)), "Duplicate guardrail_id in merged graveyard")
    by_card = {item["graveyard_card_id"]: item for item in offgrid}
    pmids_seen: set[str] = set()
    row_digests: Dict[str, str] = {}
    for cid in GRAVEYARD_IDS:
        require(cid in by_card, f"Missing {cid} in merged installed graveyard")
        pmids_seen.update(validate_graveyard_card_strict(by_card[cid], cid, common_req_keys, union_allowed_keys, cite_cache))
        row_digests[cid] = canonical_graveyard_row_sha256(by_card[cid])
    return {
        "grid_count": len(grid),
        "offgrid_count": len(offgrid),
        "verified_cards": list(GRAVEYARD_IDS),
        "unique_pmids": len(pmids_seen),
        "canonical_row_sha256s": row_digests,
    }


def _evaluate_graveyard_layout_invariant(
    mode: str,
    live_gy: Mapping[str, Any],
    staged_gy: Optional[Sequence[Mapping[str, Any]]],
    cite_cache: Mapping[str, Any],
    iip_text: str,
) -> Dict[str, Any]:
    """
    Produce a 100% layout-invariant graveyard verification section identical across:
      - frozen (27 live + 2 staged),
      - installed 29-row merged, and
      - installed 30-row merged (with GY-040).
    Runs 100% in memory (zero disk writes).
    """
    live_grid = live_gy["graveyard_entries"]
    live_offgrid = live_gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    require(len(live_grid) == 10, f"CHK-05 requires exactly 10 grid graveyard entries, found {len(live_grid)}")

    # The original receipt describes GY-038..040. Never infer mandatory
    # fields by intersecting an evolving input (a missing key would erase its own check).
    common_req_keys = {
        "graveyard_card_id", "guardrail_id", "contribution_id", "curation_status",
        "evidence_basis_class", "severity_level", "status", "summary", "pmids",
        "cheapest_falsification_assay",
    }
    for row in live_offgrid:
        fields = common_req_keys
        if row.get("graveyard_card_id") == "GY-044":
            fields = (common_req_keys - {"cheapest_falsification_assay"}) | {"falsification_or_retirement_criteria"}
        missing_fields = sorted(fields - row.keys())
        require(not missing_fields, f"Missing graveyard fields {missing_fields} in {row.get('graveyard_card_id')}")
    union_allowed_keys = set().union(*(row.keys() for row in live_offgrid))
    common_list = sorted(common_req_keys)
    union_list = sorted(union_allowed_keys)

    verified_pmids_all: set[str] = set()
    canonical_row_digests: Dict[str, str] = {}

    if mode == "frozen":
        require(len(live_offgrid) == 27, f"Frozen mode expects 27 live off-grid entries through GY-037, found {len(live_offgrid)}")
        require(isinstance(staged_gy, list) and len(staged_gy) == 2, "Staged graveyard JSON must be a 2-element list")

        live_card_ids = {item["graveyard_card_id"] for item in live_offgrid}
        live_guard_ids = {item["guardrail_id"] for item in live_offgrid}
        live_grid_ids = {item["graveyard_id"] for item in live_grid}

        for idx, entry in enumerate(staged_gy):
            cid = GRAVEYARD_IDS[idx]
            pmids = validate_graveyard_card_strict(entry, cid, common_list, union_list, cite_cache)
            require(cid not in live_card_ids, f"Duplicate live graveyard_card_id: {cid}")
            gid = entry["guardrail_id"]
            require(gid not in live_guard_ids and gid not in live_grid_ids, f"Duplicate live guardrail_id: {gid}")
            for reserved in SIBLING_RESERVED_IDS:
                require(cid != reserved and not gid.startswith(reserved), f"Collision with sibling reserved ID {reserved}")
            verified_pmids_all.update(pmids)
            canonical_row_digests[cid] = canonical_graveyard_row_sha256(entry)

        # In-memory simulated 29-row and 30-row installed merges (zero disk writes!)
        sim_29 = copy.deepcopy(dict(live_gy))
        sim_29["off_grid_molecular_dead_end_guardrails"]["guardrails"].extend(copy.deepcopy(list(staged_gy)))
        r29 = validate_merged_installed_graveyard_object(sim_29, common_list, union_list, cite_cache)
        require(r29["offgrid_count"] == 29 and r29["canonical_row_sha256s"] == canonical_row_digests, "Simulated 29-row merge mismatch")

        sim_30 = copy.deepcopy(sim_29)
        sim_30["off_grid_molecular_dead_end_guardrails"]["guardrails"].append(
            {
                "guardrail_id": "OFFGRID_GUARD_029_SIMULATED_SIBLING_PLACEHOLDER",
                "graveyard_card_id": "GY-040",
                "severity_level": "BLOCK",
                "curation_status": "provisional_stage0_computational_guardrail",
                "evidence_basis_class": "direct_in_silico_krogh_transport_falsification",
                "contribution_id": "IIP-0072",
                "decision_id": "DEC-154",
                "status": "SIMULATED_SIBLING_CARD",
                "summary": "S" * 210,
                "cheapest_falsification_assay": "A" * 90,
                "pmids": ["31068696", "35241836", "36136756", "38993891"],
            }
        )
        r30 = validate_merged_installed_graveyard_object(sim_30, common_list, union_list, cite_cache)
        require(r30["offgrid_count"] == 30 and r30["canonical_row_sha256s"] == canonical_row_digests, "Simulated 30-row merge mismatch")
        cards_for_neg = list(staged_gy)
    else:
        r_inst = validate_merged_installed_graveyard_object(live_gy, common_list, union_list, cite_cache)
        canonical_row_digests = r_inst["canonical_row_sha256s"]
        by_card = {item["graveyard_card_id"]: item for item in live_offgrid}
        cards_for_neg = [by_card["GY-038"], by_card["GY-039"]]
        for c in cards_for_neg:
            verified_pmids_all.update(c["pmids"])

    malformed_probes = [
        ("M01_unregistered_guard_suffix", {**cards_for_neg[0], "guardrail_id": "OFFGRID_GUARD_028_BOGUS"}),
        ("M02_swapped_card_guard_pair", {**cards_for_neg[0], "guardrail_id": EXACT_CARD_TO_GUARD["GY-039"]}),
        ("M03_null_status", {**cards_for_neg[0], "status": None}),
        ("M04_bool_curation_status", {**cards_for_neg[0], "curation_status": True}),
        ("M05_numeric_evidence_basis", {**cards_for_neg[0], "evidence_basis_class": 12345}),
        ("M06_non_block_severity", {**cards_for_neg[1], "severity_level": "WARN"}),
        ("M07_malformed_clinical_cert_status", {**cards_for_neg[0], "status": "CLINICALLY_CERTIFIED_READY_FOR_TRIAL"}),
        ("M08_arbitrary_evidence_basis", {**cards_for_neg[1], "evidence_basis_class": "arbitrary_unregistered_basis_class"}),
        ("M09_nested_list_pmid_no_typeerror", {**cards_for_neg[0], "pmids": [["36925691"], "31068696", "25782016", "42425151"]}),
        ("M10_dict_pmid_no_typeerror", {**cards_for_neg[0], "pmids": [{"pmid": "36925691"}, "31068696", "25782016", "42425151"]}),
    ]
    for mname, bad_card in malformed_probes:
        rejected = False
        target_cid = "GY-039" if mname in ("M06_non_block_severity", "M08_arbitrary_evidence_basis") else "GY-038"
        try:
            validate_graveyard_card_strict(bad_card, target_cid, common_list, union_list, cite_cache)
        except RuntimeError:
            rejected = True
        require(rejected, f"Malformed graveyard probe {mname} was not rejected with RuntimeError!")

    md_pmids = sorted(set(re.findall(r"PMID:(\d+)", iip_text)))
    require(len(md_pmids) >= 20, f"Expected >= 20 unique verified PMIDs in IIP-0070, found {len(md_pmids)}")
    for bad_pmid in FORBIDDEN_WRONG_PMIDS:
        require(bad_pmid not in iip_text, f"Forbidden misattributed PMID {bad_pmid} found in IIP-0070 markdown")
    for p in md_pmids:
        require(p in cite_cache or p in PINNED_EXTRA_PUBMED_RECORDS, f"Unverified PMID in IIP-0070 markdown: {p}")
    require("Barsby T et al." in iip_text and "PMID:36136756" in iip_text, "PMID:36136756 must be attributed to Barsby et al. 2022")

    # Bibliographic metadata parity across ALL cited PMIDs in IIP-0070 Section 7
    # (verifies author surname, publication year, journal, title, plus DOI/PMCID for extra records;
    # does NOT claim automated semantic verification of prose factual claims).
    sec7_idx = iip_text.find("## 7.")
    require(sec7_idx >= 0, "Missing Section 7 literature registry in IIP-0070 markdown")
    sec7_lines = [ln.strip() for ln in iip_text[sec7_idx:].splitlines() if re.match(r"^\d+\.\s+", ln.strip())]
    bib_by_pmid: Dict[str, str] = {}
    for ln in sec7_lines:
        m_pm = re.search(r"PMID:(\d+)", ln)
        if m_pm:
            bib_by_pmid[m_pm.group(1)] = ln

    def _norm_words(s: str) -> str:
        return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()

    for p in md_pmids:
        require(p in bib_by_pmid, f"Cited PMID:{p} missing numbered metadata entry in IIP-0070 Section 7")
        rec = cite_cache[p] if p in cite_cache else PINNED_EXTRA_PUBMED_RECORDS[p]
        line = bib_by_pmid[p]
        surname = str(rec["first_author"]).split()[0]
        year = str(rec["pubdate_year"])
        journal = str(rec["journal"])
        title_norm = _norm_words(str(rec["title"]))
        line_norm = _norm_words(line)
        require(surname.lower() in line.lower(), f"Section 7 author surname mismatch for PMID:{p}: expected {surname!r}")
        require(year in line, f"Section 7 year mismatch for PMID:{p}: expected {year!r}")
        require(_norm_words(journal) in line_norm, f"Section 7 journal mismatch for PMID:{p}: expected {journal!r}")
        require(title_norm in line_norm, f"Section 7 title mismatch for PMID:{p}: expected {rec['title']!r}")
        if p in PINNED_EXTRA_PUBMED_RECORDS:
            extra_rec = PINNED_EXTRA_PUBMED_RECORDS[p]
            require(str(extra_rec["doi"]) in line, f"Section 7 DOI missing for extra PMID:{p}: {extra_rec['doi']}")
            if extra_rec.get("pmcid"):
                require(str(extra_rec["pmcid"]) in line, f"Section 7 PMCID missing for extra PMID:{p}: {extra_rec['pmcid']}")

    pinned_extra_sha = canonical_json_sha256(PINNED_EXTRA_PUBMED_RECORDS)

    return {
        "live_grid_entries_preserved": len(live_grid),
        "staged_card_ids": list(GRAVEYARD_IDS),
        "staged_guardrail_ids": [EXACT_CARD_TO_GUARD[c] for c in GRAVEYARD_IDS],
        "canonical_row_sha256s": canonical_row_digests,
        "mandatory_keys_verified": common_list,
        "graveyard_unique_pmids_verified": len(verified_pmids_all),
        "iip_markdown_unique_pmids_verified": len(md_pmids),
        "bibliographic_metadata_parity_verified": True,
        "pinned_extra_pubmed_records_sha256": pinned_extra_sha,
        "pinned_extra_pubmed_records": PINNED_EXTRA_PUBMED_RECORDS,
        "barsby_2022_pmid36136756_verified": True,
        "malformed_card_probes_rejected": len(malformed_probes),
        "layout_invariant_29_and_30_row_parity_verified": True,
    }


# ---------------------------------------------------------------------------
# (F) Public-Export Hygiene Scan + Self AST Hygiene Check (Layout-Invariant)
# ---------------------------------------------------------------------------
def scan_text_for_leaks(text: str, label: str, *, check_overclaims: bool = False) -> None:
    for tok in FORBIDDEN_PATH_TOKENS:
        require(tok not in text, f"Forbidden private path token detected in {label}")
    m = _PRIVATE_AUDIT_REGEX.search(text)
    require(m is None, f"Forbidden internal persona or private-artifact token detected in {label}")
    home_user = Path.home().name
    if len(home_user) >= 4 and home_user.lower() not in ("root", "user", "home", "runner"):
        require(home_user.lower() not in text.lower(), f"Host account identifier leaked in {label}")
    if check_overclaims:
        lower = text.lower()
        for bad_claim in FORBIDDEN_PUBLIC_OVERCLAIM_TOKENS:
            require(bad_claim not in lower, f"Forbidden Track-2 clearance overclaim {bad_claim!r} detected in {label}")


def verify_ast_hygiene(script_path: Path) -> Dict[str, Any]:
    tree = ast.parse(read_utf8_lf_only(script_path, "verifier_script"), filename=script_path.name)
    assert_nodes = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    bare_excepts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None]
    tempfile_imports = [
        n.lineno
        for n in ast.walk(tree)
        if (isinstance(n, ast.Import) and any(a.name == "tempfile" for a in n.names))
        or (isinstance(n, ast.ImportFrom) and n.module == "tempfile")
    ]
    spec_from_file_calls = [
        n.lineno
        for n in ast.walk(tree)
        if isinstance(n, ast.Attribute) and n.attr == "spec_from_file_location"
    ]
    require(len(assert_nodes) == 0, f"Forbidden ast.Assert nodes found at lines: {assert_nodes}")
    require(len(bare_excepts) == 0, f"Forbidden bare except handlers found at lines: {bare_excepts}")
    require(len(tempfile_imports) == 0, f"Forbidden tempfile imports found at lines: {tempfile_imports}")
    require(len(spec_from_file_calls) == 0, f"Forbidden TOCTOU spec_from_file_location found at lines: {spec_from_file_calls}")
    return {
        "ast_assert_count": 0,
        "bare_except_count": 0,
        "tempfile_import_count": 0,
        "spec_from_file_location_count": 0,
    }


def verify_public_hygiene_invariant(
    iip_text: str,
    dec_text: str,
    gy_row_shas: Mapping[str, str],
    gy_cards_json_for_scan: Optional[str],
    script_sha256: str,
) -> Dict[str, Any]:
    """Layout-invariant public hygiene & deliverable digests identical across frozen, 29-row, and 30-row."""
    scan_text_for_leaks(iip_text, "iip_markdown", check_overclaims=True)
    dec_slice = extract_dec152_canonical_slice(dec_text)
    scan_text_for_leaks(dec_slice, "dec152_section", check_overclaims=True)
    if gy_cards_json_for_scan is not None:
        scan_text_for_leaks(gy_cards_json_for_scan, "graveyard_cards", check_overclaims=True)

    for bad_pmid in FORBIDDEN_WRONG_PMIDS:
        require(bad_pmid not in iip_text, f"Forbidden misattributed PMID {bad_pmid} in IIP-0070 markdown")
        require(bad_pmid not in dec_slice, f"Forbidden misattributed PMID {bad_pmid} in DEC-152 markdown")
        if gy_cards_json_for_scan is not None:
            require(bad_pmid not in gy_cards_json_for_scan, f"Forbidden misattributed PMID {bad_pmid} in graveyard cards")

    for marker in ("IIP-0070", "DEC-152", "GY-038", "GY-039", "OFFGRID_GUARD_028", "73.52", "26.9961", "0.000000", "7.80", "54.12", "FITC-inulin", "2,304"):
        require(marker in iip_text, f"Missing required marker {marker!r} in IIP-0070 markdown")
        require(marker in dec_slice, f"Missing required marker {marker!r} in DEC-152 markdown")

    return {
        "private_path_leaks": 0,
        "internal_persona_leaks": 0,
        "forbidden_track2_overclaims": 0,
        "deliverable_sha256s": {
            "iip_markdown_sha256": hashlib.sha256(iip_text.encode("utf-8")).hexdigest(),
            "dec152_section_sha256": hashlib.sha256(dec_slice.encode("utf-8")).hexdigest(),
            "gy038_canonical_row_sha256": gy_row_shas["GY-038"],
            "gy039_canonical_row_sha256": gy_row_shas["GY-039"],
            "verifier_script_sha256": script_sha256,
        },
    }


def _assemble_receipt_bytes(
    ast_res: Dict[str, Any],
    bio_res: Dict[str, Any],
    portfolio_res: Dict[str, Any],
    gy_res: Dict[str, Any],
    hygiene_res: Dict[str, Any],
) -> Tuple[str, str, bytes]:
    payload: Dict[str, Any] = {
        "schema_version": "1.5.0",
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "guardrail_namespace": GUARDRAIL_NAMESPACE,
        "graveyard_cards": list(GRAVEYARD_IDS),
        "booking_mode": "BOOKING_A_STRICT_ZERO_PRELAB_DELTA",
        "new_gate_ids_added": [],
        "all_checks_passed": True,
        "pre_lab_offline_screening_only": True,
        "independent_trust_root_provisioned": False,
        "full_owning_rule_s8_adjudicated": False,
        "owner_physical_qualification_complete_hardcoded_false_static_ast_verified": True,
        "composite_release_runtime_delegate_executed": False,
        "pinned_live_script_scope": {
            "executed_zero_transitive_repo_io": [
                "scripts/verify_wave7_cellgemma_2p24_rebase.py",
                "scripts/run_layer4_tissue_and_metabolic_twin.py",
            ],
            "statically_ast_inspected_not_executed": [
                "scripts/evaluate_gate0v_composite_release.py",
            ],
            "post_data_owning_adjudicators_not_simulated_offline": [
                "scripts/wetlab_contract.py (Rule S8 absolute Z1/Z2/RefAdult floors & unit normalization)",
                "scripts/evaluate_gate0v_composite_release.py (Gate 0V composite clinical release)",
            ],
            "symlink_check_scope": (
                "Rejects a symlink at the supplied lexical openislet_root directory itself and at every "
                "relative path component beneath openislet_root (OS mount-prefix canonicalization on "
                "ancestor directories above openislet_root is permitted)."
            ),
        },
        "duplicate_key_rejecting_decimal_json_verified": True,
        "lossless_decimal_exact_rational_bounds_verified": True,
        "harvest2_lossless_fail_first_precedence_verified": True,
        "zero_slack_sustained_washout_and_paired_r4_cap_verified": True,
        "dec134_exact_origin_rebase_and_tracer_origin_anchoring_verified": True,
        "tracer_signed_baseline_trapezoidal_recovery_verified": True,
        "raw_byte_crlf_rejection_verified": True,
        "zero_disk_io_check_mode_verified": True,
        "layout_invariant_frozen_29_30_byte_match_verified": True,
        "ast_hygiene": ast_res,
        "biophysics_verification": bio_res,
        "portfolio_and_design_d_leverage": portfolio_res,
        "graveyard_schema_and_citations": gy_res,
        "public_export_hygiene": hygiene_res,
    }
    portable_sha = canonical_json_sha256(payload)
    receipt = dict(payload)
    receipt["portable_payload_sha256"] = portable_sha
    serialized = json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    serialized_bytes = serialized.encode("utf-8")
    receipt_sha = hashlib.sha256(serialized_bytes).hexdigest()
    return portable_sha, receipt_sha, serialized_bytes


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Fail-closed verifier for OpenIslet IIP-0070 / DEC-152")
    parser.add_argument("--mode", choices=("frozen", "installed"), default="frozen", help="Execution layout mode")
    parser.add_argument("--openislet-root", default=None, help="Optional path to read-only OpenIslet repository")
    parser.add_argument("--phase1-receipt", default=None, help="Path to frozen or installed Phase-1 v1.5.0 receipt JSON")
    parser.add_argument("--iip-doc", default=None, help="Optional override path for IIP-0070 markdown")
    parser.add_argument("--dec-doc", default=None, help="Optional override path for DEC-152 / PROJECT-DECISIONS-LOG.md")
    parser.add_argument("--receipt-path", default=None, help="Optional override path for pinned receipt comparison")
    parser.add_argument("--out", default=None, help="Optional output path to write generated receipt JSON (mutually exclusive with --check and --write-receipt)")
    parser.add_argument("--check", action="store_true", default=False, help="Read-only zero-disk-I/O check verifying raw LF-only byte-for-byte identity against pinned receipt")
    parser.add_argument("--write-receipt", action="store_true", default=False, help="Regenerate and overwrite deterministic receipt JSON on disk (mutually exclusive with --check and --out)")
    parser.add_argument("--no-write-receipt", dest="write_receipt", action="store_false", help="Explicit read-only mode verifying raw byte-for-byte identity against pinned receipt")
    args = parser.parse_args(argv)

    if args.check and (args.out is not None or args.write_receipt):
        raise RuntimeError(
            "[IIP-0070 FAIL-CLOSED] --check is mutually exclusive with --out and --write-receipt (zero disk writes permitted in --check mode)"
        )
    if args.out is not None and args.write_receipt:
        raise RuntimeError(
            "[IIP-0070 FAIL-CLOSED] --out and --write-receipt are mutually exclusive; specify only one write target"
        )

    staging_dir = Path(__file__).resolve().parent
    script_path = Path(__file__).resolve()
    script_sha256 = sha256_file(script_path)
    openislet_root = resolve_openislet_root(args.openislet_root)
    phase1_receipt_path = resolve_phase1_receipt_path(args.mode, staging_dir, openislet_root, args.phase1_receipt)

    if args.mode == "frozen":
        iip_doc_path = Path(args.iip_doc).resolve() if args.iip_doc else (staging_dir / "IIP_0070_ASTRA_STAGE0_TESTING_HARVEST_AND_HARDWARE_GRAVEYARD.md")
        dec_doc_path = Path(args.dec_doc).resolve() if args.dec_doc else (staging_dir / "DEC_152_ENTRY.md")
        default_receipt_path = staging_dir / "receipt_iip0070.json"
    else:
        iip_doc_path = Path(args.iip_doc).resolve() if args.iip_doc else (openislet_root / "docs" / "IIP_0070_STAGE0_TESTING_HARVEST_AND_HARDWARE_GRAVEYARD.md")
        dec_doc_path = Path(args.dec_doc).resolve() if args.dec_doc else openislet_root / "docs" / (
            "DEC_152_ENTRY.md" if (openislet_root / ".openislet_public_bundle").is_file()
            else "PROJECT-DECISIONS-LOG.md"
        )
        default_receipt_path = openislet_root / "data" / "extracted" / "iip0070_stage0_testing_harvest_verification_v0.9.1.json"

    pinned_receipt_path = Path(args.receipt_path).resolve() if args.receipt_path else default_receipt_path

    require(iip_doc_path.is_file(), f"Missing IIP-0070 markdown: {iip_doc_path.name}")
    require(dec_doc_path.is_file(), f"Missing DEC-152 markdown: {dec_doc_path.name}")
    iip_text = read_utf8_lf_only(iip_doc_path, "IIP-0070 markdown")
    dec_text = read_utf8_lf_only(dec_doc_path, "DEC-152 markdown")

    _, live_gy_bytes = _read_contained_non_symlink_bytes(openislet_root, "data/graveyard/idea_graveyard_v0.5.json")
    _, cache_bytes = _read_contained_non_symlink_bytes(openislet_root, "data/raw/doc_citation_metadata_cache.json")
    live_gy = strict_parse_json(live_gy_bytes.decode("utf-8"), "live_graveyard")
    cite_cache = strict_parse_json(cache_bytes.decode("utf-8"), "citation_cache")["pmids"]

    staged_gy: Optional[List[Dict[str, Any]]] = None
    gy_scan_text: Optional[str] = None
    if args.mode == "frozen":
        staged_gy_path = staging_dir / "GRAVEYARD_ENTRIES_GY038_GY039.json"
        require(staged_gy_path.is_file(), "Missing staged GRAVEYARD_ENTRIES_GY038_GY039.json")
        gy_scan_text = read_utf8_lf_only(staged_gy_path, "GRAVEYARD_ENTRIES_GY038_GY039.json")
        staged_gy = strict_parse_json(gy_scan_text, "staged_gy038_gy039")
    else:
        by_c = {item.get("graveyard_card_id"): item for item in live_gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]}
        require("GY-038" in by_c and "GY-039" in by_c, "Installed graveyard missing GY-038/GY-039")
        gy_scan_text = json.dumps([by_c["GY-038"], by_c["GY-039"]], ensure_ascii=False)

    ast_res = verify_ast_hygiene(script_path)
    bio_res = verify_biophysics()
    portfolio_res = verify_live_2p24_and_design_d_leverage(openislet_root, phase1_receipt_path)
    gy_res = _evaluate_graveyard_layout_invariant(args.mode, live_gy, staged_gy, cite_cache, iip_text)
    hygiene_res = verify_public_hygiene_invariant(
        iip_text, dec_text, gy_res["canonical_row_sha256s"], gy_scan_text, script_sha256
    )

    portable_sha, receipt_sha, serialized_bytes = _assemble_receipt_bytes(
        ast_res, bio_res, portfolio_res, gy_res, hygiene_res
    )
    scan_text_for_leaks(serialized_bytes.decode("utf-8"), "receipt_iip0070.json", check_overclaims=True)

    # Pure in-memory proof that frozen (27+2), installed 29-row, AND installed 30-row produce BYTE-IDENTICAL receipts!
    if args.mode == "frozen" and staged_gy is not None:
        sim_29 = copy.deepcopy(live_gy)
        sim_29["off_grid_molecular_dead_end_guardrails"]["guardrails"].extend(copy.deepcopy(staged_gy))
        sim_30 = copy.deepcopy(sim_29)
        sim_30["off_grid_molecular_dead_end_guardrails"]["guardrails"].append(
            {
                "guardrail_id": "OFFGRID_GUARD_029_SIMULATED_SIBLING_PLACEHOLDER",
                "graveyard_card_id": "GY-040",
                "severity_level": "BLOCK",
                "curation_status": "provisional_stage0_computational_guardrail",
                "evidence_basis_class": "direct_in_silico_krogh_transport_falsification",
                "contribution_id": "IIP-0072",
                "decision_id": "DEC-154",
                "status": "SIMULATED_SIBLING_CARD",
                "summary": "S" * 210,
                "cheapest_falsification_assay": "A" * 90,
                "pmids": ["31068696", "35241836", "36136756", "38993891"],
            }
        )
        sim_log_text = "## DEC-150 — Earlier Entry\n- Prior.\n\n" + dec_text + "\n## DEC-153 — Next Entry\n- Later.\n"
        for label, sim_gy in (("installed_29_row", sim_29), ("installed_30_row", sim_30)):
            sim_gy_res = _evaluate_graveyard_layout_invariant("installed", sim_gy, None, cite_cache, iip_text)
            sim_hyg_res = verify_public_hygiene_invariant(
                iip_text, sim_log_text, sim_gy_res["canonical_row_sha256s"], gy_scan_text, script_sha256
            )
            _, sim_rsha, sim_bytes = _assemble_receipt_bytes(ast_res, bio_res, portfolio_res, sim_gy_res, sim_hyg_res)
            require(
                sim_bytes == serialized_bytes and sim_rsha == receipt_sha,
                f"In-memory {label} receipt diverged from frozen receipt ({sim_rsha} != {receipt_sha})",
            )

    # Pure in-memory CRLF rejection self-test (zero disk writes!)
    crlf_rejected = False
    try:
        verify_raw_receipt_bytes(serialized_bytes.replace(b"\n", b"\r\n"), serialized_bytes, "crlf_probe")
    except RuntimeError:
        crlf_rejected = True
    require(crlf_rejected, "Raw-byte receipt check failed to reject CRLF line endings")

    raw_receipt_byte_match = False
    if args.out is not None:
        out_path = Path(args.out).expanduser().resolve()
        out_path.write_bytes(serialized_bytes)
    elif args.write_receipt:
        pinned_receipt_path.write_bytes(serialized_bytes)
    else:
        require(pinned_receipt_path.is_file(), f"Pinned receipt missing for read-only check: {pinned_receipt_path.name}")
        existing_bytes = pinned_receipt_path.read_bytes()
        verify_raw_receipt_bytes(existing_bytes, serialized_bytes, pinned_receipt_path.name)
        raw_receipt_byte_match = True

    print(
        json.dumps(
            {
                "status": "PASS",
                "mode": args.mode,
                "contribution_id": CONTRIBUTION_ID,
                "decision_id": DECISION_ID,
                "portable_payload_sha256": portable_sha,
                "receipt_sha256": receipt_sha,
                "raw_receipt_byte_match_checked": raw_receipt_byte_match,
                "crlf_rejection_verified": crlf_rejected,
                "zero_disk_io_check_mode_verified": True,
                "live_wave7_modular_pct": portfolio_res["live_wave7_modular_pct"],
                "design_a_standalone_pct": portfolio_res["design_a_standalone_pct"],
                "design_d_harm_to_gain_ratio": portfolio_res["design_d_leverage"]["exact_harm_to_gain_ratio"],
                "hardware_16_case_conjunctive_pass_count": bio_res["hardware_falsification_replay_16_cases"]["conjunctive_pass_count"],
                "policy_and_tracer_tests": portfolio_res["policy_and_tracer_self_tests"],
                "malformed_card_probes_rejected": gy_res["malformed_card_probes_rejected"],
                "ast_assert_count": ast_res["ast_assert_count"],
                "tempfile_import_count": ast_res["tempfile_import_count"],
                "private_or_persona_leaks": 0,
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
