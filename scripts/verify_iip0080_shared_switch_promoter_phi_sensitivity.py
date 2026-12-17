#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
IIP-0080 / DEC-162 / GY-042 (`OFFGRID_GUARD_031`):
Track 2 v2 Shared `PGK1_300` Switch-Promoter Audit, Full `phi_inc in [0, 1]` &
Maximum Mixing and Nested H1-H3 Sensitivity Replay, and Fail-Closed Additive `G48-02`
Paired-Clone Reporting Verifier.

Pure Python stdlib ONLY, ZERO `ast.Assert` nodes, ZERO bare `except:` handlers,
ZERO disk writes during `--check`, strict duplicate-key & non-finite JSON
rejection, deterministic `-B` vs `-O -B` parity, and strict Zero-LIMS-Touch /
immutable Track 2 v2 wave preservation:
  1. Verifies SHA-256 pins of frozen `scripts/wetlab_contract.py`,
     `scripts/rank_islet1_stacks.py`, `scripts/verify_track2_v2_open80.py`,
     `data/extracted/ws7_open80_receipt.json`,
     `data/extracted/ws3_public_section9p1_metadata.json`, and
     `data/extracted/ws6_4a_openv3_results.json` (0-byte untouched).
  2. Replays frozen `scripts/verify_track2_v2_open80.py` via its earned-policy
     public entry point `evaluate_earned_track2_v2_portfolio(...)` across
     `phi_inc in {0.00, 0.25, 0.50, 0.75, 1.00}` (holding common-shock ceilings
     `c_k`, H2 auto/allo coupling `phi_c = 0.25`, and 5-arm Arm-Z couplings
     `(phi_z_h1=0.55, phi_z_h2=0.80, phi_z_h3=0.80)` fixed) AND computes the
     maximum within-model mixing-weight sensitivity (independent cross-block
     residuals) and separate nested H1-H3 comonotone comparator (one independent
     uniform per hurdle shared across arms), both with fixed H4, for all 10
     canonical non-AE `Model 1b` scenarios, asserting `0.000000 pp` exact parity
     at `phi_inc = 0.25` and `0.50` against `ws7_open80_receipt.json`, single-
     rounded deltas from unrounded `modular_exact_pct` / `locked_exact_pct`,
     monotonicity, exact 2-arm affine linearity (`|d2| < 1e-12`), and smooth
     multi-arm convexity. A separate O-miR reporting check replays six staged
     attribution gaps from unrounded inputs without modifying the WS7 archive.
  3. Audits `scripts/verify_track2_v2_open80.py` source code (`G48-02` = 0,
     `PGK1` = 5 all `DIAG_OSH1_PGK1_VTCN1_PD4`, `phi_0p75` = 0, `1.0 - phi` = 3)
     and audits exact nucleotide DNA in `ws3_public_section9p1_metadata.json`:
     verifies `itr_sha256` on all 8 donors, proves all 6 `PGK1_300` donors share
     the 100% byte-identical 300-bp promoter (`70.0%` GC, `38` CpGs, `+` strand),
     proves all 8 donors share 100% byte-identical DNA for both flanking PD4 CTCF
     insulators (`PD_CTCF_L_HBB5HS5_80_DIV`, `PD_CTCF_R_MYCMINE_80_DIV`) and
     `BGH_PA_225_HARD`, and verifies diploid occupancy across both mutually
     exclusive `OSH2_Switch2_C_Cterm` and `OSH2_Switch2_D_Cterm_DEVDGGSP` co-leads.
  4. Verifies revocable precautionary `WARN` guardrail `GY-042`
     (`OFFGRID_GUARD_031_SHARED_PROMOTER_SWITCH_CORRELATION_UNMEASURED`), parent
     metadata (`DEC-162`, `IIP-0080`), uniqueness across all 42 rules (`10` grid
     + `32` off-grid), and exact verified PMIDs.
  5. Provides a fail-closed read-only shadow evaluator (`release_authorizing = False`,
     `authority_scope = "SHADOW_DIAGNOSTIC_ONLY"`, `live_odds_delta_pp = 0.0`)
     for the additive `G48-02` disaggregated per-switch-layer, paired per-clone
     Day-60 methylation/retention reporting contract plus `39` internal self-tests.

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0080_shared_switch_promoter_phi_sensitivity.py --write-receipt
  PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0080_shared_switch_promoter_phi_sensitivity.py --check
  PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0080_shared_switch_promoter_phi_sensitivity.py --evaluate-g48-02-record <record.json>
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

sys.dont_write_bytecode = True

SCHEMA_VERSION = "iip0080_shared_switch_promoter_phi_sensitivity_v0.9.1"
DECISION_ID = "DEC-162"
CONTRIBUTION_ID = "IIP-0080"
GRAVEYARD_CARD_ID = "GY-042"
GUARDRAIL_ID = "OFFGRID_GUARD_031_SHARED_PROMOTER_SWITCH_CORRELATION_UNMEASURED"

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
DEFAULT_RECEIPT_REL = "data/extracted/iip0080_shared_switch_promoter_phi_sensitivity_v0.9.1.json"

# The archived v0.9.1 receipt stays byte-for-byte intact. The current
# replay may differ only in its ranker provenance and derived digest.
ARCHIVED_RANKER_SHA256 = "80503de41a3cb8dce6cb070feda0cd5c3e586fa44fcb997b20f3b99b8f25cf85"
CURRENT_RANKER_SHA256 = "33da037ac21e7bc9db8755fa3a0e245878eba5974eb76477ab952b72aaa96124"
ARCHIVED_RECEIPT_SHA256 = "c3cfe14c997b54921544807fd134080871920cbadb7d8b5f025ebf93b029ff13"
CURRENT_RECEIPT_SHA256 = "c220f720b4f5abca0bd244e01642ab16a0c6c08420ed685dab023c3713397026"

FROZEN_SHA256_PINS: Dict[str, str] = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/rank_islet1_stacks.py": CURRENT_RANKER_SHA256,
    "scripts/verify_track2_v2_open80.py": "8490c7b2ffe1fa9c96b684bb88dedb03fa1dd351fb6faae88f61d737dbe5d61b",
    "data/extracted/ws7_open80_receipt.json": "149d0e38331e2e12f4e45691ef43f184854381a7cd74725f50fc4e468dcef8d9",
    "data/extracted/ws3_public_section9p1_metadata.json": "24582cbe37dd243bc879eb844d41382951940962b8c2ecdd1e9f31abd0af7d7f",
    "data/extracted/ws6_4a_openv3_results.json": "613bc7b28f07bbaddc9cb27c03965f514d10e1d9402ccd56ce17e93c613a34c6",
}

PHI_GRID: Tuple[float, ...] = (0.00, 0.25, 0.50, 0.75, 1.00)

CANONICAL_SCENARIO_SPECS: Tuple[Tuple[str, str, str], ...] = (
    ("E3_Earned_3Arm_Locked_ZD", "frozen_deliverable_earned_core_3arm", "scenarios"),
    ("E3_Earned_2Arm_noX_ZD", "frozen_deliverable_earned_core_3arm", "sensitivities"),
    ("E4_Earned_3Arm_Locked_ATG", "frozen_deliverable_earned_core_3arm", "scenarios"),
    ("E5_Earned_G28A_3Arm_ZD", "frozen_deliverable_earned_core_3arm", "scenarios"),
    ("E6_Earned_G28A_3Arm_ATG", "frozen_deliverable_earned_core_3arm", "scenarios"),
    ("E3_Staged_5Arm_FollowOn_ZD", "conditional_staged_follow_on_5arm", "scenarios"),
    ("E3_Staged_4Arm_noX_ZD", "conditional_staged_follow_on_5arm", "sensitivities"),
    ("E4_Staged_5Arm_FollowOn_ATG", "conditional_staged_follow_on_5arm", "scenarios"),
    ("E5_Staged_G28A_EligOnly_5Arm_ZD", "conditional_staged_follow_on_5arm", "scenarios"),
    ("E6_Staged_G28A_EligOnly_5Arm_ATG", "conditional_staged_follow_on_5arm", "scenarios"),
)

EXCLUDED_OUT_OF_SCOPE_WS7_SENSITIVITIES: Tuple[str, ...] = (
    "E4_AE_Downside_3Arm_ATG",
    "E6_AE_Downside_3Arm_ATG",
    "E4_AE_Downside_5Arm_ATG",
    "E6_AE_Downside_5Arm_ATG",
    "E3_Earned_3Arm_PostG48_AlloR4_ZD",
    "E3_Staged_5Arm_PostG48_AlloR4_ZD",
    "model_1a_conservative",
    "fixed_c4u0p950_baseline",
)

EXPECTED_GY042_PMIDS: Tuple[str, ...] = ("35795779", "26052521", "27626039", "43082766")
EXPECTED_PGK1_DONORS: Tuple[str, ...] = (
    "DIAG_OSH1_PGK1_VTCN1_PD4",
    "OSH1_IL1RN",
    "OSH1_Switch1",
    "OSH2_FSP1",
    "OSH2_Switch2_C_Cterm",
    "OSH2_Switch2_D_Cterm_DEVDGGSP",
)

TIER1_LOCKED_SHIELDED_OPEN_ARMS: Tuple[str, ...] = (
    "Open-S",
    "D-Open-v2",
    "Open-N",
    "O-Null-v2",
    "Open-C",
    "X-Open-v2",
)
TIER2_DEFERRED_OPEN_ARMS: Tuple[str, ...] = (
    "O-miR-Open",
    "Arm-Z-Open-EP",
)
ALLOWED_SHIELDED_OPEN_ARMS: Tuple[str, ...] = TIER1_LOCKED_SHIELDED_OPEN_ARMS + TIER2_DEFERRED_OPEN_ARMS

ALLOWED_OSH1A_SWITCH_DONORS: Tuple[str, ...] = ("OSH1_Switch1",)
ALLOWED_OSH2A_SWITCH_DONORS: Tuple[str, ...] = (
    "OSH2_Switch2_C_Cterm",
    "OSH2_Switch2_D_Cterm_DEVDGGSP",
)

ALLOWED_CONTINGENCY_PROMOTERS: Tuple[str, ...] = ("EEF1A1_230_HARD_V2",)

# Matched on delimiter-split lowercase tokens to prevent substring collisions (e.g. "INSULATED_..." vs "INS_300")
FORBIDDEN_GY002_EXACT_TOKENS: Tuple[str, ...] = (
    "cdk1",
    "g6pc2",
    "ins",
    "insulin",
    "gcg",
    "sst",
    "iapp",
    "pdx1",
    "nkx6",
    "nkx61",
    "mafa",
    "neurog3",
    "pax4",
    "oct4",
    "pou5f1",
    "nanog",
    "sox2",
    "tert",
    "htert",
    "mki67",
    "ki67",
    "ccnb1",
    "aurkb",
    "top2a",
    "uromodulin",
)
# Unambiguous multi-character stems safe for normalized-string substring matching
FORBIDDEN_GY002_STEM_TOKENS: Tuple[str, ...] = (
    "cdk1",
    "g6pc2",
    "insulin",
    "pdx1",
    "nkx6",
    "mafa",
    "neurog3",
    "pax4",
    "pou5f1",
    "nanog",
    "oct4",
    "sox2",
    "htert",
    "mki67",
    "ccnb1",
    "aurkb",
    "top2a",
    "uromodulin",
    "cellcycle",
    "lineagerestricted",
)

FORBIDDEN_NON_CASPASE_CARGO_TOKENS: Tuple[str, ...] = (
    "casp",
    "icasp",
    "revcasp",
    "ic8",
    "ic9",
    "fkbp",
    "esr1",
    "ert2",
    "suicide",
    "kill",
    "switch",
    "divguard",
    "fcy1",
    "fur1",
    "hsvtk",
    "htmpk",
    "thymidinekinase",
    "dck",
    "bim",
    "bid",
    "bax",
    "bak",
    "puma",
    "noxa",
)

G48_02_MAX_METHYLATION_PCT = 20.0
G48_02_MIN_RETENTION_PCT = 80.0
G48_02_MIN_ASSAY_DAY = 60.0
G48_02_MAX_ASSAY_DAY = 3650.0
G48_02_MIN_PAIRED_CLONES = 3
SUBTHRESHOLD_METHYLATION_WATCH_PCT = 12.0
SUBTHRESHOLD_RETENTION_WATCH_PCT = 88.0
SUBTHRESHOLD_PEARSON_WATCH_R = 0.70

_WS7_MOD_CACHE: Dict[Path, Any] = {}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED IIP-0080 VERIFIER ERROR: {msg}")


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
    if not isinstance(val, (int, float)) or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _norm_token(val: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", val.strip().lower())


def _split_tokens(val: str) -> List[str]:
    return [tok for tok in re.split(r"[^a-z0-9]+", val.strip().lower()) if tok]


FORBIDDEN_GY002_TOKEN_REGEXES: Tuple[re.Pattern[str], ...] = (
    re.compile(r"^(?:[hmr])?ins[12]?(?:p|\d+)?$"),
    re.compile(r"^(?:[hm])?(?:gcg|sst|iapp|tert|ki67)(?:p|\d+)?$"),
)

def _is_clean_printable_ascii_id(val: Any) -> bool:
    return (
        isinstance(val, str)
        and len(val) > 0
        and val == val.strip()
        and all(32 <= ord(ch) <= 126 for ch in val)
    )


def _is_gy002_forbidden_promoter(promoter_name: str) -> bool:
    parts = _split_tokens(promoter_name)
    parts_set = set(parts)
    if any(tok in parts_set for tok in FORBIDDEN_GY002_EXACT_TOKENS):
        return True
    if any(rx.match(tok) is not None for tok in parts for rx in FORBIDDEN_GY002_TOKEN_REGEXES):
        return True
    norm = _norm_token(promoter_name)
    return any(stem in norm for stem in FORBIDDEN_GY002_STEM_TOKENS)


def _load_ws7_module(repo_root: Path) -> Tuple[Any, str]:
    ws7_path = (repo_root / "scripts" / "verify_track2_v2_open80.py").resolve()
    require(ws7_path.is_file(), f"Missing {ws7_path}")
    digest = _sha256_file(ws7_path)
    expected = FROZEN_SHA256_PINS["scripts/verify_track2_v2_open80.py"]
    require(
        digest == expected,
        f"verify_track2_v2_open80.py SHA-256 drift: expected {expected}, got {digest}",
    )
    if ws7_path not in _WS7_MOD_CACHE:
        mod_name = f"openislet_ws7_ro_{_sha256_bytes(str(ws7_path).encode('utf-8'))[:16]}"
        spec = importlib.util.spec_from_file_location(mod_name, str(ws7_path))
        require(spec is not None and spec.loader is not None, f"Failed to load spec for {ws7_path}")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _WS7_MOD_CACHE[ws7_path] = mod
    return _WS7_MOD_CACHE[ws7_path], digest


def verify_frozen_pins(repo_root: Path) -> Dict[str, Any]:
    checked: Dict[str, Dict[str, Any]] = {}
    mismatches: List[str] = []
    for rel, expected_sha in sorted(FROZEN_SHA256_PINS.items()):
        p = repo_root / rel
        if not p.is_file():
            mismatches.append(f"MISSING_FILE:{rel}")
            checked[rel] = {"expected_sha256": expected_sha, "actual_sha256": None, "match": False}
            continue
        actual_sha = _sha256_file(p)
        ok = actual_sha == expected_sha
        if not ok:
            mismatches.append(f"SHA256_MISMATCH:{rel}:{actual_sha}!={expected_sha}")
        checked[rel] = {"expected_sha256": expected_sha, "actual_sha256": actual_sha, "match": ok}
    return {
        "all_frozen_pins_verified": len(mismatches) == 0,
        "mismatches": mismatches,
        "pins": checked,
    }


def audit_ws7_source_code(repo_root: Path) -> Dict[str, Any]:
    ws7_path = repo_root / "scripts" / "verify_track2_v2_open80.py"
    lines = _read_bytes_lf(ws7_path).decode("utf-8").splitlines()
    g48_02_lines: List[int] = []
    pgk1_lines: List[Tuple[int, str]] = []
    phi_0p75_lines: List[int] = []
    affine_mix_lines: List[int] = []
    for idx, line in enumerate(lines, start=1):
        if "G48-02" in line:
            g48_02_lines.append(idx)
        if "PGK1" in line:
            pgk1_lines.append((idx, line.strip()))
        if "phi_0p75" in line:
            phi_0p75_lines.append(idx)
        if "1.0 - phi" in line:
            affine_mix_lines.append(idx)

    all_pgk1_are_diag_donor = len(pgk1_lines) == 5 and all(
        "DIAG_OSH1_PGK1_VTCN1_PD4" in text for _, text in pgk1_lines
    )
    audit_ok = (
        len(g48_02_lines) == 0
        and all_pgk1_are_diag_donor
        and len(phi_0p75_lines) == 0
        and len(affine_mix_lines) == 3
    )
    return {
        "script_path": "scripts/verify_track2_v2_open80.py",
        "line_count": len(lines),
        "g48_02_occurrence_count": len(g48_02_lines),
        "pgk1_line_count": len(pgk1_lines),
        "pgk1_line_numbers": [ln for ln, _ in pgk1_lines],
        "all_pgk1_occurrences_are_diag_donor_name": all_pgk1_are_diag_donor,
        "phi_0p75_occurrence_count": len(phi_0p75_lines),
        "affine_frechet_mix_line_numbers": affine_mix_lines,
        "code_audit_verified": audit_ok,
    }


def audit_ws3_pgk1_sequence_identity(repo_root: Path) -> Dict[str, Any]:
    ws3_path = repo_root / "data" / "extracted" / "ws3_public_section9p1_metadata.json"
    ws3 = _load_json_strict(ws3_path)
    require(isinstance(ws3, Mapping), "ws3_public_section9p1_metadata.json must be a JSON object")
    donors = ws3.get("locked_donors_7_plus_1_backup")
    require(isinstance(donors, Mapping) and len(donors) == 8, "Expected 8 locked donors (7+1 backup) in ws3 metadata")

    pgk1_slices: Dict[str, Dict[str, Any]] = {}
    donor_promoters: Dict[str, str] = {}
    flanking_part_shas: Dict[str, Dict[str, str]] = {
        "PD_CTCF_L_HBB5HS5_80_DIV": {},
        "PD_CTCF_R_MYCMINE_80_DIV": {},
        "BGH_PA_225_HARD": {},
    }
    all_itr_shas_verified = True
    all_promoter_fields_agree = True

    for donor_id in sorted(donors.keys()):
        d = donors[donor_id]
        dna = str(d["full_itr_to_itr_dna"])
        if _sha256_bytes(dna.encode("ascii")) != str(d.get("itr_sha256", "")):
            all_itr_shas_verified = False
        if len(dna) != int(d.get("itr_to_itr_bp", -1)):
            all_itr_shas_verified = False

        parts = d["part_layout"]
        parts_by_name = {str(p["part"]): p for p in parts}
        prom_parts = [
            p for p in parts
            if str(p["part"]) in ("PGK1_300", "EEF1A1_230_HARD_V2", "CDK1_300")
        ]
        require(len(prom_parts) == 1, f"Expected exactly 1 promoter part on {donor_id}, got {len(prom_parts)}")
        pp = prom_parts[0]
        prom_name = str(pp["part"])
        donor_promoters[donor_id] = prom_name
        if str(d.get("promoter", "")) != prom_name:
            all_promoter_fields_agree = False

        for flank_name in ("PD_CTCF_L_HBB5HS5_80_DIV", "PD_CTCF_R_MYCMINE_80_DIV", "BGH_PA_225_HARD"):
            require(flank_name in parts_by_name, f"Missing flanking part {flank_name} on {donor_id}")
            fp = parts_by_name[flank_name]
            fseq = dna[int(fp["start_1based"]) - 1 : int(fp["end_1based"])]
            require(len(fseq) == int(fp["length_bp"]), f"Length mismatch on {donor_id}.{flank_name}")
            flanking_part_shas[flank_name][donor_id] = _sha256_bytes(fseq.encode("ascii"))

        if prom_name == "PGK1_300":
            require(str(pp.get("strand")) == "+", f"Expected + strand on {donor_id}.PGK1_300")
            s0 = int(pp["start_1based"]) - 1
            e0 = int(pp["end_1based"])
            seq = dna[s0:e0]
            require(len(seq) == 300, f"Expected 300-bp PGK1_300 slice on {donor_id}, got {len(seq)}")
            gc_pct = round(100.0 * sum(1 for ch in seq if ch in ("G", "C")) / len(seq), 2)
            require(gc_pct == float(pp["gc_pct"]), f"GC% mismatch on {donor_id}.PGK1_300")
            cpg_count = sum(1 for i in range(len(seq) - 1) if seq[i : i + 2] == "CG")
            pgk1_slices[donor_id] = {
                "locus": str(d["locus"]),
                "start_1based": int(pp["start_1based"]),
                "end_1based": int(pp["end_1based"]),
                "strand": str(pp["strand"]),
                "length_bp": len(seq),
                "gc_pct": gc_pct,
                "cpg_dinucleotide_count": cpg_count,
                "sha256": _sha256_bytes(seq.encode("ascii")),
            }

    unique_pgk1_shas = sorted({v["sha256"] for v in pgk1_slices.values()})
    all_pgk1_byte_identical = (
        tuple(sorted(pgk1_slices.keys())) == EXPECTED_PGK1_DONORS
        and len(unique_pgk1_shas) == 1
    )

    flank_canonical_shas: Dict[str, Optional[str]] = {}
    all_flanks_dna_identical = True
    for flank_name, per_donor in flanking_part_shas.items():
        uniq = sorted(set(per_donor.values()))
        if len(per_donor) != 8 or len(uniq) != 1:
            all_flanks_dna_identical = False
            flank_canonical_shas[flank_name] = None
        else:
            flank_canonical_shas[flank_name] = uniq[0]

    genotypes = ws3["diploid_phased_genotype_map"]["genotypes"]
    genotype_pgk1_summary: Dict[str, Dict[str, Any]] = {}
    canonical_slot_map = {
        "D-Open-v2": ("OSH1_Switch1", "OSH1_IL1RN", "OSH2_Switch2_C_Cterm", "OSH2_FSP1"),
        "X-Open-v2": ("OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1"),
        "O-Null-v2": ("OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_DivGuard_ONullOnly"),
        "G0_Reference_Switch_Only": ("OSH1_Switch1", "OSH1_Switch1", "OSH2_Switch2_C_Cterm", "OSH2_Switch2_C_Cterm"),
    }
    co_lead_d_verified_all_genotypes = True
    for gname, slots in canonical_slot_map.items():
        require(gname in genotypes, f"Missing genotype {gname} in ws3 metadata")
        g_raw = genotypes[gname]
        require(slots[0] in str(g_raw["osh1_allele_a"]), f"{gname} osh1_allele_a mismatch")
        require(slots[1] in str(g_raw["osh1_allele_b"]), f"{gname} osh1_allele_b mismatch")
        require(slots[2] in str(g_raw["osh2_allele_a"]), f"{gname} osh2_allele_a mismatch")
        require(slots[3] in str(g_raw["osh2_allele_b"]), f"{gname} osh2_allele_b mismatch")
        if "OSH2_Switch2_D_Cterm_DEVDGGSP" not in str(g_raw["osh2_allele_a"]):
            co_lead_d_verified_all_genotypes = False
        proms_c = [donor_promoters[d_id] for d_id in slots]
        slots_d = (slots[0], slots[1], "OSH2_Switch2_D_Cterm_DEVDGGSP", slots[3])
        if gname == "G0_Reference_Switch_Only":
            slots_d = (slots[0], slots[1], "OSH2_Switch2_D_Cterm_DEVDGGSP", "OSH2_Switch2_D_Cterm_DEVDGGSP")
        proms_d = [donor_promoters[d_id] for d_id in slots_d]
        require(proms_c == proms_d, f"{gname} co-lead D promoter mismatch vs C")
        pgk_count = sum(1 for pr in proms_c if pr == "PGK1_300")
        switch_pgk_count = sum(1 for pr in (donor_promoters[slots[0]], donor_promoters[slots[2]]) if pr == "PGK1_300")
        genotype_pgk1_summary[gname] = {
            "default_4allele_donors_switch2_c": list(slots),
            "co_lead_4allele_donors_switch2_d": list(slots_d),
            "default_4allele_promoters": proms_c,
            "pgk1_300_allele_count": pgk_count,
            "total_occupied_alleles": 4,
            "switch_layers_on_pgk1_300": switch_pgk_count,
            "total_switch_layers": 2,
            "both_switch_layers_share_identical_pgk1_300": switch_pgk_count == 2,
            "co_lead_d_identical_pgk1_occupancy": proms_c == proms_d,
        }

    expected_counts = {
        "D-Open-v2": 4,
        "X-Open-v2": 3,
        "O-Null-v2": 2,
        "G0_Reference_Switch_Only": 4,
    }
    genotype_counts_ok = all(
        genotype_pgk1_summary[k]["pgk1_300_allele_count"] == v
        and genotype_pgk1_summary[k]["both_switch_layers_share_identical_pgk1_300"]
        for k, v in expected_counts.items()
    )
    non_pgk_constitutive = sorted(d for d, pr in donor_promoters.items() if pr == "EEF1A1_230_HARD_V2")
    cell_cycle_restricted = sorted(d for d, pr in donor_promoters.items() if pr == "CDK1_300")

    return {
        "total_locked_donors_audited": len(donors),
        "all_8_donor_itr_sha256_verified": all_itr_shas_verified,
        "all_8_donor_promoter_fields_agree": all_promoter_fields_agree,
        "pgk1_300_donor_count": len(pgk1_slices),
        "pgk1_300_donors": sorted(pgk1_slices.keys()),
        "pgk1_300_byte_identical_across_all_6_donors": all_pgk1_byte_identical,
        "pgk1_300_canonical_sha256": unique_pgk1_shas[0] if len(unique_pgk1_shas) == 1 else None,
        "pgk1_300_length_bp": 300,
        "pgk1_300_gc_pct": pgk1_slices["OSH1_Switch1"]["gc_pct"],
        "pgk1_300_cpg_dinucleotide_count": pgk1_slices["OSH1_Switch1"]["cpg_dinucleotide_count"],
        "all_8_donors_share_byte_identical_pd4_ctcf_and_bgh_pa_dna": all_flanks_dna_identical,
        "shared_flanking_element_dna_sha256": flank_canonical_shas,
        "co_lead_switch2_d_verified_across_all_genotypes": co_lead_d_verified_all_genotypes,
        "sole_constitutive_non_pgk1_donor_in_frozen_registry": non_pgk_constitutive,
        "cell_cycle_restricted_gy002_barred_donor": cell_cycle_restricted,
        "g48_04_backup_concentrates_pgk1_300": donor_promoters.get("DIAG_OSH1_PGK1_VTCN1_PD4") == "PGK1_300",
        "genotype_pgk1_occupancy": genotype_pgk1_summary,
        "pgk1_sequence_audit_verified": bool(
            all_itr_shas_verified
            and all_promoter_fields_agree
            and all_pgk1_byte_identical
            and all_flanks_dna_identical
            and co_lead_d_verified_all_genotypes
            and genotype_counts_ok
            and non_pgk_constitutive == ["OSH1_VTCN1"]
            and cell_cycle_restricted == ["OSH2_DivGuard_ONullOnly"]
        ),
    }


def audit_gy042_graveyard_entry(repo_root: Path) -> Dict[str, Any]:
    gy_path = repo_root / "data" / "graveyard" / "idea_graveyard_v0.5.json"
    gy_doc = _load_json_strict(gy_path)
    grid = gy_doc.get("graveyard_entries")
    og_block = gy_doc.get("off_grid_molecular_dead_end_guardrails")
    require(isinstance(grid, list) and isinstance(og_block, Mapping), "Invalid graveyard JSON structure")
    guardrails = og_block.get("guardrails")
    require(isinstance(guardrails, list), "Missing guardrails list")

    errors: List[str] = []
    if len(grid) != 10:
        errors.append(f"Expected 10 grid rules, got {len(grid)}")
    if len(guardrails) < 32:
        errors.append(f"Expected >= 32 off-grid guardrails (through GY-042), got {len(guardrails)}")

    # Parent metadata checks
    latest_dec = str(og_block.get("latest_update_decision_id", ""))
    contrib_str = str(og_block.get("contribution_id", ""))
    dec_nums = [int(m.group(1)) for m in re.finditer(r"(?<![A-Za-z0-9])DEC[_-](\d+)(?![0-9])", latest_dec)]
    if not dec_nums or max(dec_nums) < 162:
        errors.append(f"Parent metadata latest_update_decision_id={latest_dec!r} must be >= DEC-162")
    if "IIP-0080" not in contrib_str:
        errors.append(f"Parent metadata contribution_id={contrib_str!r} must include IIP-0080")

    # Uniqueness across all 32 off-grid card IDs and guardrail IDs
    card_ids = [str(g.get("graveyard_card_id", "")) for g in guardrails]
    guardrail_ids = [str(g.get("guardrail_id", "")) for g in guardrails]
    if len(card_ids) != len(set(card_ids)):
        errors.append("Duplicate graveyard_card_id detected in off-grid guardrails")
    if len(guardrail_ids) != len(set(guardrail_ids)):
        errors.append("Duplicate guardrail_id detected in off-grid guardrails")

    gy042_matches = [g for g in guardrails if g.get("graveyard_card_id") == GRAVEYARD_CARD_ID]
    gy042 = gy042_matches[0] if len(gy042_matches) == 1 else None
    if len(gy042_matches) != 1:
        errors.append(f"Expected exactly 1 GY-042 entry, found {len(gy042_matches)}")
    else:
        if gy042.get("guardrail_id") != GUARDRAIL_ID:
            errors.append(f"Unexpected guardrail_id: {gy042.get('guardrail_id')!r}")
        if gy042.get("severity_level") != "WARN":
            errors.append(f"GY-042 severity_level must be WARN, got {gy042.get('severity_level')!r}")
        if gy042.get("contribution_id") != CONTRIBUTION_ID:
            errors.append(f"GY-042 contribution_id must be {CONTRIBUTION_ID}")
        if gy042.get("decision_id") != DECISION_ID:
            errors.append(f"GY-042 decision_id must be {DECISION_ID}")
        if gy042.get("gate_id") != "GATE-48":
            errors.append(f"GY-042 gate_id must be GATE-48, got {gy042.get('gate_id')!r}")
        if gy042.get("status") != "REVOCABLE_PRECAUTIONARY_WARN_ZERO_SCORING_PENALTY":
            errors.append(f"Unexpected GY-042 status: {gy042.get('status')!r}")
        pmids = [str(x) for x in (gy042.get("pmids") or [])]
        if len(pmids) != len(EXPECTED_GY042_PMIDS) or set(pmids) != set(EXPECTED_GY042_PMIDS):
            errors.append(f"GY-042 pmids mismatch or duplicate: {pmids} vs {EXPECTED_GY042_PMIDS}")
        assay = str(gy042.get("cheapest_falsification_assay", "")).strip()
        if not assay:
            errors.append("GY-042 cheapest_falsification_assay must be non-empty")
        summary = str(gy042.get("summary", ""))
        for req_tok in ("Wunderlich", "EEF1A1_230_HARD_V2", "CDK1_300", "GY-002", "PGK1_300", "G48-02"):
            if req_tok not in summary:
                errors.append(f"GY-042 summary missing required token {req_tok!r}")

    return {
        "graveyard_grid_count": len(grid),
        "graveyard_off_grid_count": len(guardrails),
        "graveyard_total_count": len(grid) + len(guardrails),
        "parent_latest_update_decision_id": latest_dec,
        "parent_contribution_id_includes_iip0080": "IIP-0080" in contrib_str,
        "all_off_grid_ids_unique": len(card_ids) == len(set(card_ids)) and len(guardrail_ids) == len(set(guardrail_ids)),
        "gy042_present": gy042 is not None,
        "gy042_guardrail_id": gy042.get("guardrail_id") if gy042 else None,
        "gy042_severity_level": gy042.get("severity_level") if gy042 else None,
        "gy042_pmids": list(gy042.get("pmids") or []) if gy042 else [],
        "errors": errors,
        "gy042_audit_verified": len(errors) == 0,
    }


def _nested_hurdle(marginals: Sequence[float]) -> Dict[int, float]:
    """Arm i succeeds exactly when one shared uniform is <= its marginal."""
    require(all(0.0 <= p <= 1.0 for p in marginals), "Invalid nested marginal")
    cuts = sorted({0.0, 1.0, *marginals})
    mass = {
        sum(1 << i for i, p in enumerate(marginals) if p >= hi): hi - lo
        for lo, hi in zip(cuts, cuts[1:])
    }
    require(abs(math.fsum(mass.values()) - 1.0) < 1e-12, "Nested mass drift")
    for i, p in enumerate(marginals):
        for j in range(i + 1):  # Diagonal checks each marginal too.
            pair = (1 << i) | (1 << j)
            joint = math.fsum(w for mask, w in mass.items() if mask & pair == pair)
            require(abs(joint - min(p, marginals[j])) < 1e-12, f"Nested pair drift at {i}, {j}")
    return mass


def _nested_h1_h3_percentages(
    arms: Sequence[Mapping[str, Any]], h4: Mapping[str, Any]
) -> Tuple[float, float]:
    """Independent draws across hurdles, nested arms within H1-H3, frozen route law at H4."""
    survivors = {(1 << len(arms)) - 1: 1.0}
    for hurdle in ("h1", "h2", "h3"):
        law = _nested_hurdle([float(arm[hurdle]) for arm in arms])
        combined: Dict[int, float] = {}
        for mask, w in survivors.items():
            for passing, v in law.items():
                joint = mask & passing
                combined[joint] = combined.get(joint, 0.0) + w * v
        survivors = combined

    modular, locked = [], []
    for mask, weight in enumerate(h4["d_route"]):
        routes = {r for i, r in enumerate(h4["routes"]) if mask & (1 << i)}
        mod = sum(1 << i for i, a in enumerate(arms) if routes.intersection(a["routes"]))
        lock = sum(1 << i for i, a in enumerate(arms) if a["home"] in routes)
        modular.append(weight * math.fsum(w for m, w in survivors.items() if m & mod))
        locked.append(weight * math.fsum(w for m, w in survivors.items() if m & lock))
    p_mod, p_lock = math.fsum(modular), math.fsum(locked)
    require(0.0 <= p_lock <= p_mod + 1e-12 and p_mod <= 1.0 + 1e-12, "Invalid nested portfolio")
    return 100.0 * p_mod, 100.0 * p_lock


def _earned_inputs(repo_root: Path) -> Tuple[Any, Mapping[str, Any], Mapping[str, Any]]:
    ws7_mod, _ = _load_ws7_module(repo_root)
    ws6_path = repo_root / "data" / "extracted" / "ws6_4a_openv3_results.json"
    receipt_path = repo_root / "data" / "extracted" / "ws7_open80_receipt.json"

    ws6_ing = ws7_mod.ingest_and_verify_ws6_4a_json(ws6_path)
    receipt = _load_json_strict(receipt_path)
    return ws7_mod, ws6_ing["recomputed_h4_distributions"], receipt["earned_track2_v2_iip0073_0076"]


def replay_omir_gap_reporting(repo_root: Path) -> Dict[str, Any]:
    """Recompute the staged O-miR attribution gap before rounding either operand."""
    ws7, h4_laws, earned = _earned_inputs(repo_root)
    staged = earned["conditional_staged_follow_on_5arm"]
    full = staged["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]
    reduced = staged["sensitivities"]["E3_Staged_4Arm_without_OmiR_ZD"]
    archived = staged["fixed_joint_exclusive_vs_rebuilt_4arm_contrast"]
    arm = "O-miR-Open"

    def evaluate(sc: Mapping[str, Any], law: Mapping[str, Any], phi: float) -> Dict[str, Any]:
        return ws7.evaluate_earned_track2_v2_portfolio(
            scenario_id=sc["code"],
            arms=[dict(sc["arm_marginals"][nm], name=nm) for nm in sc["arm_names"]],
            route_names=law["routes"],
            d4_route=law["d_route"],
            drug_regimen=sc["drug_regimen"],
            declared_drugs=sc["declared_drugs"],
            phi_inc=phi,
            phi_c=0.25,
            enforce_pre_g48_allo_r4_hold=True,
            return_joint_distributions=True,
            **sc["ceilings"],
        )

    rows: Dict[str, Any] = {}
    for model in ("fixed_c4u0p950_baseline", "model_1a_conservative", "model_1b_central"):
        source = full["ws6_source_model_keys"][model]
        law = h4_laws[source.get("ws7_recomputed_outcome_key", source["ws6_source_scenario_id"])]
        rows[model] = {}
        for key, phi in (("phi_0p25", 0.25), ("phi_0p50", 0.50)):
            full_result = evaluate(full, law, phi)
            reduced_result = evaluate(reduced, law, phi)
            joint = full_result["_joint_distributions"]
            exclusive = 100.0 * joint["d1234_mod"][1 << joint["arm_names"].index(arm)]
            contrast = full_result["modular_exact_pct"] - reduced_result["modular_exact_pct"]
            gap = abs(contrast - exclusive)
            frozen = archived[model][key]
            require(
                full_result["modular_pct"] == full[model][key]["modular_pct"]
                and reduced_result["modular_pct"] == reduced[model][key]["modular_pct"]
                and round(exclusive, 4) == frozen["fixed_joint_exclusive_arm_pp"][arm]
                and round(contrast, 4) == frozen["rebuilt_4arm_scenario_contrasts_pp"][arm],
                f"O-miR attribution input drift for {model} {key}",
            )
            rows[model][key] = {
                "fixed_joint_exclusive_pp": round(exclusive, 10),
                "rebuilt_removal_contrast_pp": round(contrast, 10),
                "abs_diff_pp": round(gap, 4),
                "archived_ws7_abs_diff_pp": frozen["abs_diff_exclusive_vs_rebuilt_pp"][arm],
            }
    return rows


def replay_track2_v2_phi_sensitivity(repo_root: Path) -> Dict[str, Any]:
    ws7_mod, h4_laws, earned_root = _earned_inputs(repo_root)
    h4_1b = h4_laws["4R_TwoGate_c4u0p960__model_1b_plus_4a"]
    scenarios_out: Dict[str, Dict[str, Any]] = {}
    all_parity_ok = True
    all_monotone_ok = True
    all_shape_ok = True
    all_maximum_mixing_le_phi_inc_1p00 = True

    for code, tier_key, container_key in CANONICAL_SCENARIO_SPECS:
        sc = earned_root[tier_key][container_key][code]
        arm_names = list(sc["arm_names"])
        arm_map = sc["arm_marginals"]
        arms: List[Dict[str, Any]] = []
        for nm in arm_names:
            row = dict(arm_map[nm])
            row["name"] = nm
            arms.append(row)

        regimen = str(sc["drug_regimen"])
        drugs = list(sc["declared_drugs"])
        ceilings = dict(sc["ceilings"])

        phi_points: Dict[str, Dict[str, float]] = {}
        exact_mod_seq: List[float] = []
        exact_lock_seq: List[float] = []

        for phi in PHI_GRID:
            pkey = f"phi_{phi:.2f}".replace(".", "p")
            out = ws7_mod.evaluate_earned_track2_v2_portfolio(
                scenario_id=f"IIP0080_{code}_{pkey}",
                arms=arms,
                route_names=h4_1b["routes"],
                d4_route=h4_1b["d_route"],
                drug_regimen=regimen,
                declared_drugs=drugs,
                phi_inc=float(phi),
                phi_c=0.25,
                enforce_pre_g48_allo_r4_hold=True,
                **ceilings,
            )
            mod_exact = float(out["modular_exact_pct"])
            lock_exact = float(out["locked_exact_pct"])
            exact_mod_seq.append(mod_exact)
            exact_lock_seq.append(lock_exact)
            phi_points[pkey] = {
                "phi_inc": float(phi),
                "modular_pct": float(out["modular_pct"]),
                "modular_exact_pct": round(mod_exact, 8),
                "locked_pct": float(out["locked_pct"]),
                "locked_exact_pct": round(lock_exact, 8),
            }

        # Maximum WS7 mixing weights still leave independent cross-block residuals.
        max_mix_ceilings = dict(ceilings)
        has_arm_z = any(bool(a.get("is_ep_z")) for a in arms)
        if has_arm_z:
            max_mix_ceilings["phi_z_h1"] = 1.0
            max_mix_ceilings["phi_z_h2"] = 1.0
            max_mix_ceilings["phi_z_h3"] = 1.0
        out_max_mix = ws7_mod.evaluate_earned_track2_v2_portfolio(
            scenario_id=f"IIP0080_{code}_maximum_mixing",
            arms=arms,
            route_names=h4_1b["routes"],
            d4_route=h4_1b["d_route"],
            drug_regimen=regimen,
            declared_drugs=drugs,
            phi_inc=1.0,
            phi_c=1.0,
            enforce_pre_g48_allo_r4_hold=True,
            **max_mix_ceilings,
        )
        max_mix_mod_exact = float(out_max_mix["modular_exact_pct"])
        max_mix_lock_exact = float(out_max_mix["locked_exact_pct"])
        if max_mix_mod_exact > exact_mod_seq[4] + 1e-12:
            all_maximum_mixing_le_phi_inc_1p00 = False

        nested_mod, nested_lock = _nested_h1_h3_percentages(arms, h4_1b)

        # Exact 0.000000 pp parity against frozen ws7_open80_receipt.json at phi_inc=0.25 and 0.50
        pinned_25_mod = float(sc["phi_0p25"]["modular_pct"])
        pinned_50_mod = float(sc["phi_0p50"]["modular_pct"])
        pinned_25_lock = float(sc["phi_0p25"]["locked_pct"])
        pinned_50_lock = float(sc["phi_0p50"]["locked_pct"])

        max_parity_err = max(
            abs(phi_points["phi_0p25"]["modular_pct"] - pinned_25_mod),
            abs(phi_points["phi_0p50"]["modular_pct"] - pinned_50_mod),
            abs(phi_points["phi_0p25"]["locked_pct"] - pinned_25_lock),
            abs(phi_points["phi_0p50"]["locked_pct"] - pinned_50_lock),
        )
        parity_ok = max_parity_err == 0.0
        all_parity_ok = all_parity_ok and parity_ok

        # Monotonicity across phi_inc in [0.00, 1.00] on unrounded values
        mod_monotone = all(exact_mod_seq[i] >= exact_mod_seq[i + 1] for i in range(len(exact_mod_seq) - 1))
        lock_monotone = all(exact_lock_seq[i] >= exact_lock_seq[i + 1] for i in range(len(exact_lock_seq) - 1))
        monotone_ok = mod_monotone and lock_monotone
        all_monotone_ok = all_monotone_ok and monotone_ok

        # Exact unrounded first and second finite differences
        d1_raw = [exact_mod_seq[i + 1] - exact_mod_seq[i] for i in range(len(exact_mod_seq) - 1)]
        d2_raw = [d1_raw[i + 1] - d1_raw[i] for i in range(len(d1_raw) - 1)]
        max_abs_d2_raw = max(abs(x) for x in d2_raw)
        min_d2_raw = min(d2_raw)

        if len(arm_names) == 2:
            expected_shape = "EXACT_AFFINE_LINEAR_IN_PHI_INC"
            shape_ok = max_abs_d2_raw < 1e-12
        else:
            expected_shape = "SMOOTH_STRICTLY_CONVEX_IN_PHI_INC"
            shape_ok = min_d2_raw > 0.0
        all_shape_ok = all_shape_ok and shape_ok

        scenarios_out[code] = {
            "claimed_tier": str(sc["claimed_tier"]),
            "ceiling_regime": str(sc["ceiling_regime"]),
            "drug_regimen": regimen,
            "n_arms": len(arm_names),
            "arm_names": arm_names,
            "fixed_non_swept_couplings": {
                "phi_c_h2_auto_allo": 0.25,
                "phi_z_h1": ceilings.get("phi_z_h1"),
                "phi_z_h2": ceilings.get("phi_z_h2"),
                "phi_z_h3": ceilings.get("phi_z_h3"),
            },
            "phi_inc_grid": phi_points,
            "delta_phi_inc_0p50_to_1p00_modular_pp": round(exact_mod_seq[4] - exact_mod_seq[2], 4),
            "delta_phi_inc_0p00_to_1p00_modular_pp": round(exact_mod_seq[4] - exact_mod_seq[0], 4),
            "delta_phi_inc_0p25_to_0p75_modular_pp": round(exact_mod_seq[3] - exact_mod_seq[1], 4),
            "delta_phi_inc_0p50_to_1p00_locked_pp": round(exact_lock_seq[4] - exact_lock_seq[2], 4),
            "delta_phi_inc_0p00_to_1p00_locked_pp": round(exact_lock_seq[4] - exact_lock_seq[0], 4),
            "maximum_within_model_mixing": {
                "couplings_set_to_1p00": (
                    ["phi_inc", "phi_c", "phi_z_h1", "phi_z_h2", "phi_z_h3"]
                    if has_arm_z
                    else ["phi_inc", "phi_c"]
                ),
                "modular_pct": float(out_max_mix["modular_pct"]),
                "modular_exact_pct": round(max_mix_mod_exact, 8),
                "locked_pct": float(out_max_mix["locked_pct"]),
                "locked_exact_pct": round(max_mix_lock_exact, 8),
                "delta_vs_phi_inc_0p50_modular_pp": round(max_mix_mod_exact - exact_mod_seq[2], 4),
                "gap_below_phi_inc_1p00_modular_pp": round(max_mix_mod_exact - exact_mod_seq[4], 4),
                "delta_vs_phi_inc_0p50_locked_pp": round(max_mix_lock_exact - exact_lock_seq[2], 4),
            },
            "nested_h1_h3_comonotone": {
                "modular_pct": round(nested_mod, 4),
                "modular_exact_pct": round(nested_mod, 8),
                "locked_pct": round(nested_lock, 4),
                "locked_exact_pct": round(nested_lock, 8),
                "delta_vs_maximum_mixing_modular_pp": round(nested_mod - max_mix_mod_exact, 8),
                "pairwise_minimum_checks_per_hurdle": len(arms) * (len(arms) - 1) // 2,
            },
            "first_differences_modular_pp": [round(x, 8) + 0.0 for x in d1_raw],
            "second_differences_modular_pp": [round(x, 8) + 0.0 for x in d2_raw],
            "curve_shape_classification": expected_shape,
            "curve_shape_verified": shape_ok,
            "monotone_non_increasing_verified": monotone_ok,
            "pinned_phi_0p25_0p50_max_abs_error_pp": max_parity_err,
            "pinned_parity_exact_zero_drift": parity_ok,
        }

    return {
        "model_family": "Model 1b central (4R_TwoGate_c4u0p960__model_1b_plus_4a)",
        "entry_point": "evaluate_earned_track2_v2_portfolio (earned_policy_mode=True)",
        "phi_inc_grid_values": list(PHI_GRID),
        "scenario_count": len(scenarios_out),
        "excluded_out_of_scope_ws7_sensitivities": list(EXCLUDED_OUT_OF_SCOPE_WS7_SENSITIVITIES),
        "all_pinned_parity_exact_zero_drift": all_parity_ok,
        "all_scenarios_monotone_non_increasing": all_monotone_ok,
        "all_curve_shapes_verified": all_shape_ok,
        "all_maximum_mixing_le_phi_inc_1p00": all_maximum_mixing_le_phi_inc_1p00,
        "modeling_scope_note": (
            "The primary phi_inc grid is a within-incumbent Fréchet mixing sensitivity sweep "
            "across Hurdles 1-3 in scripts/verify_track2_v2_open80.py holding common-shock "
            "ceilings c_k, H2 auto/allo coupling phi_c = 0.25, and 5-arm Arm-Z couplings "
            "(phi_z_h1=0.55, phi_z_h2=0.80, phi_z_h3=0.80) fixed (on E3_Earned_2Arm_noX_ZD, "
            "phi_inc enters Hurdle 3 only because O-Null h1 == c1_psc and H2 auto/allo is governed "
            "by phi_c = 0.25). The maximum within-model mixing-weight sensitivity sets "
            "phi_inc = phi_c = 1.0 (and phi_z = 1.0 where applicable), retaining independent "
            "cross-block residuals. The separate nested H1-H3 comonotone comparator uses one "
            "independent uniform per hurdle shared across arms, preserving each marginal. "
            "Both retain the fixed Model 1b H4 law. Neither gives a universal probability bound. "
            "Gate 48 remains a Stage-0 conditioning event (+0.00 pp live odds)."
        ),
        "scenarios": scenarios_out,
    }


def _sample_pearson_r(xs: Sequence[float], ys: Sequence[float]) -> Tuple[Optional[float], str]:
    n = len(xs)
    if n < 2 or len(ys) != n:
        return None, "INSUFFICIENT_PAIRED_POINTS"
    mx = sum(xs) / n
    my = sum(ys) / n
    dx = [x - mx for x in xs]
    dy = [y - my for y in ys]
    vx = sum(a * a for a in dx)
    vy = sum(b * b for b in dy)
    if vx <= 1e-15 or vy <= 1e-15:
        return None, "ZERO_VARIANCE_IN_AT_LEAST_ONE_SWITCH_LAYER"
    num = sum(a * b for a, b in zip(dx, dy))
    r = num / math.sqrt(vx * vy)
    r_clamped = max(-1.0, min(1.0, r))
    return round(r_clamped, 6) + 0.0, "COMPUTED"


def _validate_pct(val: Any, field_name: str, violations: List[str]) -> Optional[float]:
    if not _is_finite_real(val):
        violations.append(f"INVALID_NON_FINITE_OR_BOOL_METRIC:{field_name}")
        return None
    fval = float(val)
    if fval < 0.0 or fval > 100.0:
        violations.append(f"OUT_OF_RANGE_PERCENTAGE:{field_name}={fval}")
        return None
    return fval + 0.0


def evaluate_g48_02_paired_clone_reporting_record(record: Any) -> Dict[str, Any]:
    """
    Fail-closed read-only shadow evaluator for the additive IIP-0080 / DEC-162
    `G48-02` disaggregated per-switch-layer, paired per-clone Day-60 methylation
    and expression retention reporting contract.

    Strictly `release_authorizing = False`, `authority_scope = "SHADOW_DIAGNOSTIC_ONLY"`,
    `live_odds_delta_pp = 0.0`, and `gy042_auto_revoked = False`.
    """
    violations: List[str] = []
    warnings: List[str] = []

    def _base_response(
        verdict: str,
        *,
        arm_tier: Optional[str] = None,
        contingency_promoter: Optional[str] = None,
        proposed_contingency_promoter_validated: bool = False,
        gy042_revocation_candidate: bool = False,
        summary_metrics: Optional[Dict[str, Any]] = None,
        control_assessment: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        return {
            "schema_version": SCHEMA_VERSION,
            "decision_id": DECISION_ID,
            "contribution_id": CONTRIBUTION_ID,
            "graveyard_card_id": GRAVEYARD_CARD_ID,
            "mode": "READ_ONLY_SHADOW_MODE",
            "release_authorizing": False,
            "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
            "live_odds_delta_pp": 0.0,
            "arm_tier": arm_tier,
            "gy042_auto_revoked": False,
            "gy042_revocation_candidate": gy042_revocation_candidate,
            "verdict": verdict,
            "pass": verdict == "PASS_G48_02_MARGINAL_THRESHOLDS_MET",
            "recommended_contingency_promoter": contingency_promoter,
            "proposed_contingency_promoter_validated": proposed_contingency_promoter_validated,
            "violations": violations,
            "warnings": warnings,
            "paired_summary": summary_metrics,
            "same_promoter_non_caspase_control_assessment": control_assessment,
        }

    if not isinstance(record, Mapping):
        violations.append("RECORD_NOT_OBJECT")
        return _base_response("HOLD_G48_02_INCOMPLETE_OR_UNPAIRED_REPORTING")

    # 1. Strictly type-check pooled_summary_only & optional cell_state_confounding_detected
    if "pooled_summary_only" in record:
        ps_val = record["pooled_summary_only"]
        if not isinstance(ps_val, bool):
            violations.append(f"INVALID_POOLED_SUMMARY_ONLY_TYPE:{type(ps_val).__name__}")
        elif ps_val is True:
            violations.append("POOLED_ONLY_REPORTING_FORBIDDEN_REQUIRES_DISAGGREGATED_PAIRED_CLONES")

    cell_state_confounded = False
    if "cell_state_confounding_detected" in record and record["cell_state_confounding_detected"] is not None:
        csc_val = record["cell_state_confounding_detected"]
        if not isinstance(csc_val, bool):
            violations.append(f"INVALID_CELL_STATE_CONFOUNDING_TYPE:{type(csc_val).__name__}")
        elif csc_val is True:
            cell_state_confounded = True

    # 2. Identity & scope validation (strict printable ASCII, alphanumeric content, no control chars or outer whitespace)
    bank_id = record.get("bank_id")
    if not _is_clean_printable_ascii_id(bank_id) or not _norm_token(str(bank_id)):
        violations.append("MISSING_OR_INVALID_ASCII_BANK_ID")
        bank_id_clean = ""
    else:
        bank_id_clean = str(bank_id)

    arm_code = record.get("arm_code")
    arm_tier: Optional[str] = None
    if not _is_clean_printable_ascii_id(arm_code) or str(arm_code) not in ALLOWED_SHIELDED_OPEN_ARMS:
        violations.append(f"UNSUPPORTED_OR_NON_SHIELDED_OPEN_ARM:{arm_code!r}")
    else:
        arm_clean = str(arm_code)
        if arm_clean in TIER1_LOCKED_SHIELDED_OPEN_ARMS:
            arm_tier = "TIER1_LOCKED_7_DONOR_CORE"
        else:
            arm_tier = "TIER2_DEFERRED_OUTSIDE_7_DONOR_LOCK"
            warnings.append("DEFERRED_FOLLOW_ON_ARM_OUTSIDE_LOCKED_7_DONOR_REGISTRY")

    assay_day = record.get("g48_02_assay_day")
    if not _is_finite_real(assay_day) or float(assay_day) < G48_02_MIN_ASSAY_DAY or float(assay_day) > G48_02_MAX_ASSAY_DAY:
        violations.append(f"G48_02_ASSAY_DAY_OUT_OF_BOUNDS_60_TO_3650:{assay_day!r}")
        assay_day_f = None
    else:
        assay_day_f = float(assay_day)

    lineage_gates = record.get("lineage_gates_verified")
    if not isinstance(lineage_gates, Mapping):
        violations.append("MISSING_LINEAGE_GATES_VERIFIED")
    else:
        if lineage_gates.get("oct4_sox2_hpsc_gated") is not True:
            violations.append("MISSING_OCT4_SOX2_HPSC_GATING")
        if lineage_gates.get("cpeptide_nkx61_scbeta_gated") is not True:
            violations.append("MISSING_CPEPTIDE_NKX61_SCBETA_GATING")

    # 3. Validate proposed contingency promoter (GY-002 fail-closed firewall; strict ASCII on registered match)
    proposed_prom_raw = record.get("proposed_contingency_promoter")
    proposed_prom_clean: Optional[str] = None
    unregistered_prom_token: Optional[str] = None
    gy002_violation = False
    unregistered_prom_violation = False
    if proposed_prom_raw is not None:
        if not isinstance(proposed_prom_raw, str) or not proposed_prom_raw.strip():
            violations.append("INVALID_PROPOSED_CONTINGENCY_PROMOTER_TYPE")
        else:
            p_stripped = proposed_prom_raw.strip()
            if _is_gy002_forbidden_promoter(p_stripped):
                violations.append(f"GY002_FORBIDDEN_RESTRICTED_SWITCH_PROMOTER:{p_stripped}")
                gy002_violation = True
            elif not _is_clean_printable_ascii_id(proposed_prom_raw) or not _norm_token(proposed_prom_raw):
                violations.append(f"INVALID_ASCII_PROPOSED_CONTINGENCY_PROMOTER:{proposed_prom_raw!r}")
            elif proposed_prom_raw not in ALLOWED_CONTINGENCY_PROMOTERS:
                unregistered_prom_token = proposed_prom_raw
                unregistered_prom_violation = True
            else:
                proposed_prom_clean = proposed_prom_raw

    # 4. Validate optional same-promoter non-caspase cargo control (SC-beta required + paired optional hPSC)
    ctrl_raw = record.get("same_promoter_non_caspase_control")
    control_assessment: Optional[Dict[str, Any]] = None
    if ctrl_raw is not None:
        ctrl_violations: List[str] = []
        if not isinstance(ctrl_raw, Mapping):
            ctrl_violations.append("INVALID_NON_CASPASE_CONTROL_OBJECT")
        else:
            c_prom = ctrl_raw.get("promoter_id")
            c_cargo = ctrl_raw.get("cargo_id")
            if c_prom != "PGK1_300":
                ctrl_violations.append(f"NON_CASPASE_CONTROL_MUST_USE_PGK1_300:{c_prom!r}")
            if not _is_clean_printable_ascii_id(c_cargo) or not _norm_token(str(c_cargo)):
                ctrl_violations.append("NON_CASPASE_CONTROL_MISSING_OR_INVALID_CARGO_ID")
            else:
                cargo_norm = _norm_token(str(c_cargo))
                if any(tok in cargo_norm for tok in FORBIDDEN_NON_CASPASE_CARGO_TOKENS):
                    ctrl_violations.append(f"NON_CASPASE_CONTROL_DISGUISED_CASPASE_OR_SWITCH_CARGO:{c_cargo}")
            c_meth = _validate_pct(ctrl_raw.get("scbeta_day60_methylation_pct"), "control.scbeta_day60_methylation_pct", ctrl_violations)
            c_ret = _validate_pct(ctrl_raw.get("scbeta_day60_retention_pct"), "control.scbeta_day60_retention_pct", ctrl_violations)

            has_hpsc_m = "hpsc_day60_methylation_pct" in ctrl_raw and ctrl_raw["hpsc_day60_methylation_pct"] is not None
            has_hpsc_r = "hpsc_day60_retention_pct" in ctrl_raw and ctrl_raw["hpsc_day60_retention_pct"] is not None
            c_hpsc_m: Optional[float] = None
            c_hpsc_r: Optional[float] = None
            if has_hpsc_m != has_hpsc_r:
                ctrl_violations.append("NON_CASPASE_CONTROL_UNPAIRED_OPTIONAL_HPSC_METRICS")
            elif has_hpsc_m and has_hpsc_r:
                c_hpsc_m = _validate_pct(ctrl_raw.get("hpsc_day60_methylation_pct"), "control.hpsc_day60_methylation_pct", ctrl_violations)
                c_hpsc_r = _validate_pct(ctrl_raw.get("hpsc_day60_retention_pct"), "control.hpsc_day60_retention_pct", ctrl_violations)

            if not ctrl_violations and c_meth is not None and c_ret is not None:
                scbeta_silenced = (c_meth >= G48_02_MAX_METHYLATION_PCT) or (c_ret < G48_02_MIN_RETENTION_PCT)
                hpsc_silenced = (
                    (c_hpsc_m is not None and c_hpsc_m >= G48_02_MAX_METHYLATION_PCT)
                    or (c_hpsc_r is not None and c_hpsc_r < G48_02_MIN_RETENTION_PCT)
                )
                ctrl_silenced = scbeta_silenced or hpsc_silenced
                control_assessment = {
                    "promoter_id": c_prom,
                    "cargo_id": c_cargo,
                    "scbeta_day60_methylation_pct": c_meth,
                    "scbeta_day60_retention_pct": c_ret,
                    "hpsc_day60_methylation_pct": c_hpsc_m,
                    "hpsc_day60_retention_pct": c_hpsc_r,
                    "control_silenced": ctrl_silenced,
                    "axis_interpretation": "PROMOTER_AXIS_SIGNAL" if ctrl_silenced else "CONTROL_STABLE",
                }
        violations.extend(ctrl_violations)

    # 5. Validate paired clones list (mandatory per-clone bank_id + uniform OSH2_Switch2 co-lead per bank)
    clones_raw = record.get("paired_clones")
    if not isinstance(clones_raw, list):
        violations.append("MISSING_PAIRED_CLONES_LIST")
        clones_raw = []
    elif len(clones_raw) < G48_02_MIN_PAIRED_CLONES:
        violations.append(f"INSUFFICIENT_PAIRED_CLONES:got_{len(clones_raw)}_min_{G48_02_MIN_PAIRED_CLONES}")

    seen_clone_norms: set[str] = set()
    seen_osh2a_donors: set[str] = set()
    parsed_clones: List[Dict[str, Any]] = []

    for idx, cl in enumerate(clones_raw):
        if not isinstance(cl, Mapping):
            violations.append(f"CLONE_ENTRY_NOT_OBJECT:idx={idx}")
            continue
        cid = cl.get("clone_id")
        if not _is_clean_printable_ascii_id(cid):
            violations.append(f"MISSING_OR_INVALID_ASCII_CLONE_ID:idx={idx}:{cid!r}")
            continue
        cid_str = str(cid)
        cid_norm = _norm_token(cid_str)
        if not cid_norm:
            violations.append(f"NON_ALPHANUMERIC_CLONE_ID:{cid!r}")
            continue
        if cid_norm in seen_clone_norms:
            violations.append(f"DUPLICATE_CLONE_ID:{cid!r}")
            continue
        seen_clone_norms.add(cid_norm)

        cl_bank = cl.get("bank_id")
        if not _is_clean_printable_ascii_id(cl_bank):
            violations.append(f"MISSING_OR_INVALID_ASCII_CLONE_BANK_ID:{cid}")
        elif str(cl_bank) != bank_id_clean:
            violations.append(f"CROSS_BANK_CLONE_MIXING:{cid}:{cl_bank!r}!={bank_id_clean!r}")

        l1 = cl.get("osh1a_switch1")
        l2 = cl.get("osh2a_switch2")
        if not isinstance(l1, Mapping) or not isinstance(l2, Mapping):
            violations.append(f"UNPAIRED_SWITCH_LAYERS:{cid}")
            continue

        d1 = l1.get("donor_id")
        d2 = l2.get("donor_id")
        if d1 not in ALLOWED_OSH1A_SWITCH_DONORS:
            violations.append(f"INVALID_OSH1A_SWITCH1_DONOR:{cid}:{d1!r}")
        if d2 not in ALLOWED_OSH2A_SWITCH_DONORS:
            violations.append(f"INVALID_OSH2A_SWITCH2_DONOR:{cid}:{d2!r}")
        else:
            seen_osh2a_donors.add(str(d2))

        if l1.get("promoter_id") != "PGK1_300":
            violations.append(f"INVALID_OSH1A_PROMOTER_ID:{cid}:{l1.get('promoter_id')!r}")
        if l2.get("promoter_id") != "PGK1_300":
            violations.append(f"INVALID_OSH2A_PROMOTER_ID:{cid}:{l2.get('promoter_id')!r}")

        l1_hpsc_m = _validate_pct(l1.get("hpsc_day60_methylation_pct"), f"{cid}.osh1a.hpsc_meth", violations)
        l1_hpsc_r = _validate_pct(l1.get("hpsc_day60_retention_pct"), f"{cid}.osh1a.hpsc_ret", violations)
        l1_beta_m = _validate_pct(l1.get("scbeta_day60_methylation_pct"), f"{cid}.osh1a.scbeta_meth", violations)
        l1_beta_r = _validate_pct(l1.get("scbeta_day60_retention_pct"), f"{cid}.osh1a.scbeta_ret", violations)

        l2_hpsc_m = _validate_pct(l2.get("hpsc_day60_methylation_pct"), f"{cid}.osh2a.hpsc_meth", violations)
        l2_hpsc_r = _validate_pct(l2.get("hpsc_day60_retention_pct"), f"{cid}.osh2a.hpsc_ret", violations)
        l2_beta_m = _validate_pct(l2.get("scbeta_day60_methylation_pct"), f"{cid}.osh2a.scbeta_meth", violations)
        l2_beta_r = _validate_pct(l2.get("scbeta_day60_retention_pct"), f"{cid}.osh2a.scbeta_ret", violations)

        # Optional G48-02 MYC MINE outer-39-bp CpG methylation check (< 20.0% when supplied)
        l1_mycmine_m: Optional[float] = None
        l2_mycmine_m: Optional[float] = None
        if "mycmine_outer39bp_methylation_pct" in l1 and l1["mycmine_outer39bp_methylation_pct"] is not None:
            l1_mycmine_m = _validate_pct(l1["mycmine_outer39bp_methylation_pct"], f"{cid}.osh1a.mycmine_outer39bp_meth", violations)
        if "mycmine_outer39bp_methylation_pct" in l2 and l2["mycmine_outer39bp_methylation_pct"] is not None:
            l2_mycmine_m = _validate_pct(l2["mycmine_outer39bp_methylation_pct"], f"{cid}.osh2a.mycmine_outer39bp_meth", violations)

        vals = (l1_hpsc_m, l1_hpsc_r, l1_beta_m, l1_beta_r, l2_hpsc_m, l2_hpsc_r, l2_beta_m, l2_beta_r)
        if any(v is None for v in vals):
            continue

        s1_pass = (
            l1_hpsc_m < G48_02_MAX_METHYLATION_PCT
            and l1_beta_m < G48_02_MAX_METHYLATION_PCT
            and l1_hpsc_r >= G48_02_MIN_RETENTION_PCT
            and l1_beta_r >= G48_02_MIN_RETENTION_PCT
            and (l1_mycmine_m is None or l1_mycmine_m < G48_02_MAX_METHYLATION_PCT)
        )
        s2_pass = (
            l2_hpsc_m < G48_02_MAX_METHYLATION_PCT
            and l2_beta_m < G48_02_MAX_METHYLATION_PCT
            and l2_hpsc_r >= G48_02_MIN_RETENTION_PCT
            and l2_beta_r >= G48_02_MIN_RETENTION_PCT
            and (l2_mycmine_m is None or l2_mycmine_m < G48_02_MAX_METHYLATION_PCT)
        )
        parsed_clones.append({
            "clone_id": cid_str,
            "s1_pass": s1_pass,
            "s2_pass": s2_pass,
            "l1_hpsc_m": l1_hpsc_m,
            "l1_hpsc_r": l1_hpsc_r,
            "l1_beta_m": l1_beta_m,
            "l1_beta_r": l1_beta_r,
            "l2_hpsc_m": l2_hpsc_m,
            "l2_hpsc_r": l2_hpsc_r,
            "l2_beta_m": l2_beta_m,
            "l2_beta_r": l2_beta_r,
            "l1_mycmine_m": l1_mycmine_m,
            "l2_mycmine_m": l2_mycmine_m,
        })

    if len(seen_osh2a_donors) > 1:
        violations.append(
            f"MIXED_MUTUALLY_EXCLUSIVE_OSH2A_CO_LEADS_IN_SAME_BANK:{sorted(seen_osh2a_donors)}"
        )

    # Bank-wide paired optionality on MYC MINE outer-39-bp methylation: if supplied on any layer of any clone,
    # require it on BOTH osh1a_switch1 and osh2a_switch2 across EVERY clone in the bank.
    if parsed_clones:
        any_mycmine = any((c["l1_mycmine_m"] is not None or c["l2_mycmine_m"] is not None) for c in parsed_clones)
        all_mycmine_paired = all((c["l1_mycmine_m"] is not None and c["l2_mycmine_m"] is not None) for c in parsed_clones)
        if any_mycmine and not all_mycmine_paired:
            violations.append("UNPAIRED_OR_INCOMPLETE_OPTIONAL_MYCMINE_METRICS")

    # Fail-closed priority: GY-002 > structural/input violations > cell-state confounding > biological FAIL > procedural HOLD
    if gy002_violation:
        return _base_response("REJECT_FORBIDDEN_CONTINGENCY_PROMOTER_GY002", arm_tier=arm_tier, control_assessment=control_assessment)
    if violations:
        if unregistered_prom_violation and unregistered_prom_token is not None:
            violations.append(f"UNREGISTERED_CONTINGENCY_PROMOTER:{unregistered_prom_token}")
        return _base_response("HOLD_G48_02_INCOMPLETE_OR_UNPAIRED_REPORTING", arm_tier=arm_tier, control_assessment=control_assessment)
    if cell_state_confounded:
        violations.append("CELL_STATE_COMPOSITION_CONFOUNDING_DETECTED_PER_G48_02")
        if unregistered_prom_violation and unregistered_prom_token is not None:
            violations.append(f"UNREGISTERED_CONTINGENCY_PROMOTER:{unregistered_prom_token}")
        return _base_response("HOLD_G48_02_CELL_STATE_CONFOUNDING_DETECTED", arm_tier=arm_tier, control_assessment=control_assessment)

    # 6. Compute paired concordance & compartment-matched Pearson correlations
    both_pass = sum(1 for c in parsed_clones if c["s1_pass"] and c["s2_pass"])
    s1_only_fail = sum(1 for c in parsed_clones if (not c["s1_pass"]) and c["s2_pass"])
    s2_only_fail = sum(1 for c in parsed_clones if c["s1_pass"] and (not c["s2_pass"]))
    both_fail = sum(1 for c in parsed_clones if (not c["s1_pass"]) and (not c["s2_pass"]))

    r_beta_m, r_beta_m_status = _sample_pearson_r(
        [c["l1_beta_m"] for c in parsed_clones], [c["l2_beta_m"] for c in parsed_clones]
    )
    r_beta_r, r_beta_r_status = _sample_pearson_r(
        [c["l1_beta_r"] for c in parsed_clones], [c["l2_beta_r"] for c in parsed_clones]
    )
    r_hpsc_m, r_hpsc_m_status = _sample_pearson_r(
        [c["l1_hpsc_m"] for c in parsed_clones], [c["l2_hpsc_m"] for c in parsed_clones]
    )
    r_hpsc_r, r_hpsc_r_status = _sample_pearson_r(
        [c["l1_hpsc_r"] for c in parsed_clones], [c["l2_hpsc_r"] for c in parsed_clones]
    )

    max_beta_m = max(max(c["l1_beta_m"], c["l2_beta_m"]) for c in parsed_clones)
    min_beta_r = min(min(c["l1_beta_r"], c["l2_beta_r"]) for c in parsed_clones)
    max_hpsc_m = max(max(c["l1_hpsc_m"], c["l2_hpsc_m"]) for c in parsed_clones)
    min_hpsc_r = min(min(c["l1_hpsc_r"], c["l2_hpsc_r"]) for c in parsed_clones)
    max_promoter_meth = max(max_beta_m, max_hpsc_m)

    mycmine_all_vals = [
        v for c in parsed_clones for v in (c["l1_mycmine_m"], c["l2_mycmine_m"]) if v is not None
    ]
    max_mycmine_m: Optional[float] = max(mycmine_all_vals) if mycmine_all_vals else None
    mycmine_paired = [
        (c["l1_mycmine_m"], c["l2_mycmine_m"])
        for c in parsed_clones
        if c["l1_mycmine_m"] is not None and c["l2_mycmine_m"] is not None
    ]
    if mycmine_paired:
        r_mycmine_m, r_mycmine_m_status = _sample_pearson_r(
            [p[0] for p in mycmine_paired], [p[1] for p in mycmine_paired]
        )
    else:
        r_mycmine_m, r_mycmine_m_status = None, "NOT_SUPPLIED"

    max_meth = max(max_promoter_meth, max_mycmine_m) if max_mycmine_m is not None else max_promoter_meth
    min_ret = min(min_beta_r, min_hpsc_r)

    # Compartment-matched subthreshold correlated OR per-clone concordant co-drift watch (noise-robust across all 5 axes)
    subthreshold_watch_axes: List[str] = []
    if both_pass == len(parsed_clones):
        beta_m_concordant = any(
            c["l1_beta_m"] >= SUBTHRESHOLD_METHYLATION_WATCH_PCT and c["l2_beta_m"] >= SUBTHRESHOLD_METHYLATION_WATCH_PCT
            for c in parsed_clones
        )
        beta_r_concordant = any(
            c["l1_beta_r"] <= SUBTHRESHOLD_RETENTION_WATCH_PCT and c["l2_beta_r"] <= SUBTHRESHOLD_RETENTION_WATCH_PCT
            for c in parsed_clones
        )
        hpsc_m_concordant = any(
            c["l1_hpsc_m"] >= SUBTHRESHOLD_METHYLATION_WATCH_PCT and c["l2_hpsc_m"] >= SUBTHRESHOLD_METHYLATION_WATCH_PCT
            for c in parsed_clones
        )
        hpsc_r_concordant = any(
            c["l1_hpsc_r"] <= SUBTHRESHOLD_RETENTION_WATCH_PCT and c["l2_hpsc_r"] <= SUBTHRESHOLD_RETENTION_WATCH_PCT
            for c in parsed_clones
        )

        if (max_beta_m >= SUBTHRESHOLD_METHYLATION_WATCH_PCT and r_beta_m is not None and r_beta_m >= SUBTHRESHOLD_PEARSON_WATCH_R) or beta_m_concordant:
            subthreshold_watch_axes.append("scbeta_methylation")
        if (min_beta_r <= SUBTHRESHOLD_RETENTION_WATCH_PCT and r_beta_r is not None and r_beta_r >= SUBTHRESHOLD_PEARSON_WATCH_R) or beta_r_concordant:
            subthreshold_watch_axes.append("scbeta_retention")
        if (max_hpsc_m >= SUBTHRESHOLD_METHYLATION_WATCH_PCT and r_hpsc_m is not None and r_hpsc_m >= SUBTHRESHOLD_PEARSON_WATCH_R) or hpsc_m_concordant:
            subthreshold_watch_axes.append("hpsc_methylation")
        if (min_hpsc_r <= SUBTHRESHOLD_RETENTION_WATCH_PCT and r_hpsc_r is not None and r_hpsc_r >= SUBTHRESHOLD_PEARSON_WATCH_R) or hpsc_r_concordant:
            subthreshold_watch_axes.append("hpsc_retention")
        if mycmine_paired:
            mycmine_concordant = any(
                p[0] >= SUBTHRESHOLD_METHYLATION_WATCH_PCT and p[1] >= SUBTHRESHOLD_METHYLATION_WATCH_PCT
                for p in mycmine_paired
            )
            l1_mm_max = max(p[0] for p in mycmine_paired)
            l2_mm_max = max(p[1] for p in mycmine_paired)
            if (max(l1_mm_max, l2_mm_max) >= SUBTHRESHOLD_METHYLATION_WATCH_PCT and r_mycmine_m is not None and r_mycmine_m >= SUBTHRESHOLD_PEARSON_WATCH_R) or mycmine_concordant:
                subthreshold_watch_axes.append("mycmine_outer39bp_methylation")

    subthreshold_watch = len(subthreshold_watch_axes) > 0
    if subthreshold_watch:
        warnings.append(f"SUBTHRESHOLD_CORRELATED_DRIFT_WATCH:{','.join(subthreshold_watch_axes)}")

    # A marginal pass supplies no evidence of independence. Keep the
    # magnitude-based watch distinct from an uninformative correlation.
    correlations = [r_beta_m, r_beta_r, r_hpsc_m, r_hpsc_r]
    if mycmine_paired:
        correlations.append(r_mycmine_m)
    correlation_hold = any(r is None or r >= SUBTHRESHOLD_PEARSON_WATCH_R for r in correlations)

    def matched_breach(c: Mapping[str, Any]) -> bool:
        for axis in ("hpsc_m", "beta_m", "hpsc_r", "beta_r", "mycmine_m"):
            x, y = c["l1_" + axis], c["l2_" + axis]
            if x is None or y is None:
                continue
            if axis.endswith("_m") and min(x, y) >= G48_02_MAX_METHYLATION_PCT:
                return True
            if axis.endswith("_r") and max(x, y) < G48_02_MIN_RETENTION_PCT:
                return True
        return False

    matched = sum(matched_breach(c) for c in parsed_clones)
    unmatched = both_fail - matched
    summary_metrics = {
        "correlation_review_required": correlation_hold,
        "matched_dual_layer_failures": matched,
        "unmatched_dual_layer_failures": unmatched,
        "bank_id": bank_id_clean,
        "arm_code": str(arm_code),
        "arm_tier": arm_tier,
        "osh2a_switch2_donor_id": sorted(seen_osh2a_donors)[0],
        "assay_day": assay_day_f,
        "n_paired_clones": len(parsed_clones),
        "contingency_table": {
            "both_pass": both_pass,
            "switch1_only_fail": s1_only_fail,
            "switch2_only_fail": s2_only_fail,
            "both_fail": both_fail,
        },
        "max_observed_methylation_pct": round(max_meth, 4),
        "max_promoter_methylation_pct": round(max_promoter_meth, 4),
        "max_mycmine_outer39bp_methylation_pct": round(max_mycmine_m, 4) if max_mycmine_m is not None else None,
        "min_observed_retention_pct": round(min_ret, 4),
        "max_scbeta_methylation_pct": round(max_beta_m, 4),
        "min_scbeta_retention_pct": round(min_beta_r, 4),
        "max_hpsc_methylation_pct": round(max_hpsc_m, 4),
        "min_hpsc_retention_pct": round(min_hpsc_r, 4),
        "pearson_r_scbeta_methylation": r_beta_m,
        "pearson_r_scbeta_methylation_status": r_beta_m_status,
        "pearson_r_scbeta_retention": r_beta_r,
        "pearson_r_scbeta_retention_status": r_beta_r_status,
        "pearson_r_hpsc_methylation": r_hpsc_m,
        "pearson_r_hpsc_methylation_status": r_hpsc_m_status,
        "pearson_r_hpsc_retention": r_hpsc_r,
        "pearson_r_hpsc_retention_status": r_hpsc_r_status,
        "pearson_r_mycmine_outer39bp_methylation": r_mycmine_m,
        "pearson_r_mycmine_outer39bp_methylation_status": r_mycmine_m_status,
        "subthreshold_positive_correlation_watch": subthreshold_watch,
        "subthreshold_watch_axes": subthreshold_watch_axes,
    }

    # 7. Adjudicate biological pass/fail outcomes FIRST (biological FAIL never downgraded to procedural HOLD)
    if both_fail >= 1:
        if matched:
            violations.append(f"MATCHED_DUAL_LAYER_BREACH:clones={matched}")
        if unmatched:
            violations.append(f"UNMATCHED_DUAL_LAYER_BREACH:clones={unmatched}")
        if unregistered_prom_violation and unregistered_prom_token is not None:
            violations.append(f"UNREGISTERED_CONTINGENCY_PROMOTER:{unregistered_prom_token}")
        if control_assessment is not None and not control_assessment["control_silenced"]:
            warnings.append("NON_CASPASE_CONTROL_STABLE_DESPITE_DUAL_LAYER_BREACH")
        return _base_response(
            "FAIL_G48_02_MATCHED_DUAL_LAYER_BREACH" if matched else "FAIL_G48_02_UNMATCHED_DUAL_LAYER_BREACH",
            arm_tier=arm_tier,
            contingency_promoter="EEF1A1_230_HARD_V2",
            proposed_contingency_promoter_validated=(proposed_prom_clean == "EEF1A1_230_HARD_V2"),
            gy042_revocation_candidate=False,
            summary_metrics=summary_metrics,
            control_assessment=control_assessment,
        )

    if s1_only_fail >= 1 or s2_only_fail >= 1:
        violations.append(f"SINGLE_LAYER_G48_02_THRESHOLD_BREACH:s1_only={s1_only_fail},s2_only={s2_only_fail}")
        if unregistered_prom_violation and unregistered_prom_token is not None:
            violations.append(f"UNREGISTERED_CONTINGENCY_PROMOTER:{unregistered_prom_token}")
        if proposed_prom_clean is not None:
            violations.append(f"SPURIOUS_CONTINGENCY_PROMOTER_WITHOUT_CO_SILENCING:{proposed_prom_clean}")
        if control_assessment is not None and control_assessment["control_silenced"]:
            warnings.append("PROMOTER_AXIS_CONTROL_SILENCED_WITH_SINGLE_LAYER_BREACH")
        return _base_response(
            "FAIL_G48_02_SINGLE_LAYER_THRESHOLD_BREACH",
            arm_tier=arm_tier,
            contingency_promoter=None,
            proposed_contingency_promoter_validated=False,
            gy042_revocation_candidate=False,
            summary_metrics=summary_metrics,
            control_assessment=control_assessment,
        )

    # Procedural contingency holds when no biological failure occurred
    if unregistered_prom_violation and unregistered_prom_token is not None:
        violations.append(f"UNREGISTERED_CONTINGENCY_PROMOTER:{unregistered_prom_token}")
        return _base_response(
            "HOLD_UNREGISTERED_CONTINGENCY_PROMOTER",
            arm_tier=arm_tier,
            contingency_promoter=None,
            gy042_revocation_candidate=False,
            summary_metrics=summary_metrics,
            control_assessment=control_assessment,
        )

    if proposed_prom_clean is not None:
        violations.append(f"SPURIOUS_CONTINGENCY_PROMOTER_WITHOUT_CO_SILENCING:{proposed_prom_clean}")
        return _base_response(
            "HOLD_SPURIOUS_CONTINGENCY_PROMOTER_WITHOUT_CO_SILENCING",
            arm_tier=arm_tier,
            contingency_promoter=None,
            gy042_revocation_candidate=False,
            summary_metrics=summary_metrics,
            control_assessment=control_assessment,
        )

    # 8. Require strict ascending post-assay longitudinal durability tracking plan (all t > assay_day, <= 3650)
    long_plan = record.get("post_day60_longitudinal_plan")
    long_ok = False
    if isinstance(long_plan, Mapping) and long_plan.get("declared") is True and assay_day_f is not None:
        tps = long_plan.get("planned_timepoints_days")
        if (
            isinstance(tps, list)
            and len(tps) >= 1
            and all(_is_strict_int(t) and t <= int(G48_02_MAX_ASSAY_DAY) and t > assay_day_f for t in tps)
            and all(tps[i] < tps[i + 1] for i in range(len(tps) - 1))
        ):
            long_ok = True
    if not long_ok:
        violations.append("MISSING_OR_INVALID_POST_DAY60_LONGITUDINAL_PLAN")
        return _base_response(
            "HOLD_G48_02_MISSING_POST_DAY60_LONGITUDINAL_PLAN",
            arm_tier=arm_tier,
            contingency_promoter=None,
            gy042_revocation_candidate=False,
            summary_metrics=summary_metrics,
            control_assessment=control_assessment,
        )

    # 9. Passing screen — withhold gy042_revocation_candidate if control silenced, drift watch fired, or Tier-2 deferred arm
    ctrl_silenced_flag = bool(control_assessment is not None and control_assessment["control_silenced"])
    if ctrl_silenced_flag:
        warnings.append("PROMOTER_AXIS_CONTROL_SILENCED_DESPITE_SWITCH_PASS")

    rev_candidate = (
        arm_tier == "TIER1_LOCKED_7_DONOR_CORE"
        and not subthreshold_watch
        and not correlation_hold
        and not ctrl_silenced_flag
    )
    return _base_response(
        "PASS_G48_02_MARGINAL_THRESHOLDS_MET",
        arm_tier=arm_tier,
        contingency_promoter=None,
        gy042_revocation_candidate=rev_candidate,
        summary_metrics=summary_metrics,
        control_assessment=control_assessment,
    )


def _mk_ref_passing_record() -> Dict[str, Any]:
    return {
        "bank_id": "BANK-OPENS-G48-001",
        "arm_code": "D-Open-v2",
        "g48_02_assay_day": 60,
        "lineage_gates_verified": {
            "oct4_sox2_hpsc_gated": True,
            "cpeptide_nkx61_scbeta_gated": True,
        },
        "post_day60_longitudinal_plan": {
            "declared": True,
            "planned_timepoints_days": [90, 120, 180],
        },
        "same_promoter_non_caspase_control": {
            "promoter_id": "PGK1_300",
            "cargo_id": "mScarlet3_Reporter",
            "hpsc_day60_methylation_pct": 6.1,
            "hpsc_day60_retention_pct": 95.0,
            "scbeta_day60_methylation_pct": 8.4,
            "scbeta_day60_retention_pct": 93.1,
        },
        "paired_clones": [
            {
                "clone_id": "CL-01",
                "bank_id": "BANK-OPENS-G48-001",
                "osh1a_switch1": {
                    "donor_id": "OSH1_Switch1",
                    "promoter_id": "PGK1_300",
                    "hpsc_day60_methylation_pct": 6.2,
                    "hpsc_day60_retention_pct": 94.5,
                    "scbeta_day60_methylation_pct": 8.1,
                    "scbeta_day60_retention_pct": 91.2,
                },
                "osh2a_switch2": {
                    "donor_id": "OSH2_Switch2_C_Cterm",
                    "promoter_id": "PGK1_300",
                    "hpsc_day60_methylation_pct": 7.4,
                    "hpsc_day60_retention_pct": 93.8,
                    "scbeta_day60_methylation_pct": 9.3,
                    "scbeta_day60_retention_pct": 90.4,
                },
            },
            {
                "clone_id": "CL-02",
                "bank_id": "BANK-OPENS-G48-001",
                "osh1a_switch1": {
                    "donor_id": "OSH1_Switch1",
                    "promoter_id": "PGK1_300",
                    "hpsc_day60_methylation_pct": 7.9,
                    "hpsc_day60_retention_pct": 92.1,
                    "scbeta_day60_methylation_pct": 10.5,
                    "scbeta_day60_retention_pct": 88.9,
                },
                "osh2a_switch2": {
                    "donor_id": "OSH2_Switch2_C_Cterm",
                    "promoter_id": "PGK1_300",
                    "hpsc_day60_methylation_pct": 6.5,
                    "hpsc_day60_retention_pct": 95.0,
                    "scbeta_day60_methylation_pct": 7.8,
                    "scbeta_day60_retention_pct": 92.6,
                },
            },
            {
                "clone_id": "CL-03",
                "bank_id": "BANK-OPENS-G48-001",
                "osh1a_switch1": {
                    "donor_id": "OSH1_Switch1",
                    "promoter_id": "PGK1_300",
                    "hpsc_day60_methylation_pct": 5.8,
                    "hpsc_day60_retention_pct": 95.2,
                    "scbeta_day60_methylation_pct": 9.0,
                    "scbeta_day60_retention_pct": 90.1,
                },
                "osh2a_switch2": {
                    "donor_id": "OSH2_Switch2_C_Cterm",
                    "promoter_id": "PGK1_300",
                    "hpsc_day60_methylation_pct": 8.0,
                    "hpsc_day60_retention_pct": 91.9,
                    "scbeta_day60_methylation_pct": 8.6,
                    "scbeta_day60_retention_pct": 91.5,
                },
            },
        ],
    }


def _deep_copy_json(obj: Any) -> Any:
    return json.loads(json.dumps(obj))


def run_internal_self_tests() -> Dict[str, Any]:
    results: List[Dict[str, Any]] = []

    def _add(name: str, ok: bool, detail: str = "") -> None:
        results.append({"test": name, "passed": bool(ok), "detail": detail})

    # T01: Clean uniform Switch2_C reference pass remains shadow-only & non-auto-revoking
    r1 = evaluate_g48_02_paired_clone_reporting_record(_mk_ref_passing_record())
    _add(
        "T01_clean_uniform_switch2_c_pass_shadow_only",
        r1["pass"] is True
        and r1["verdict"] == "PASS_G48_02_MARGINAL_THRESHOLDS_MET"
        and r1["arm_tier"] == "TIER1_LOCKED_7_DONOR_CORE"
        and r1["release_authorizing"] is False
        and r1["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
        and r1["live_odds_delta_pp"] == 0.0
        and r1["gy042_auto_revoked"] is False
        and r1["gy042_revocation_candidate"] is True
        and r1["paired_summary"]["osh2a_switch2_donor_id"] == "OSH2_Switch2_C_Cterm",
    )

    # T02: Uniform Switch2_D bank PASSES; mixing C & D co-leads inside same bank FAILS CLOSED
    rec2a = _deep_copy_json(_mk_ref_passing_record())
    for cl in rec2a["paired_clones"]:
        cl["osh2a_switch2"]["donor_id"] = "OSH2_Switch2_D_Cterm_DEVDGGSP"
    r2a = evaluate_g48_02_paired_clone_reporting_record(rec2a)
    rec2b = _deep_copy_json(_mk_ref_passing_record())
    rec2b["paired_clones"][2]["osh2a_switch2"]["donor_id"] = "OSH2_Switch2_D_Cterm_DEVDGGSP"
    r2b = evaluate_g48_02_paired_clone_reporting_record(rec2b)
    _add(
        "T02_uniform_switch2_d_passes_and_mixed_cd_bank_rejected",
        r2a["pass"] is True
        and r2a["paired_summary"]["osh2a_switch2_donor_id"] == "OSH2_Switch2_D_Cterm_DEVDGGSP"
        and r2b["pass"] is False
        and any("MIXED_MUTUALLY_EXCLUSIVE_OSH2A_CO_LEADS_IN_SAME_BANK" in v for v in r2b["violations"]),
    )

    # T03: Anakok 2026 trap — low methylation (<20%) BUT low retention (35% < 80%) on BOTH layers MUST FAIL the matched endpoint
    rec3 = _deep_copy_json(_mk_ref_passing_record())
    rec3["paired_clones"][0]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = 10.4
    rec3["paired_clones"][0]["osh1a_switch1"]["scbeta_day60_retention_pct"] = 35.0
    rec3["paired_clones"][0]["osh2a_switch2"]["scbeta_day60_methylation_pct"] = 10.9
    rec3["paired_clones"][0]["osh2a_switch2"]["scbeta_day60_retention_pct"] = 38.2
    r3 = evaluate_g48_02_paired_clone_reporting_record(rec3)
    _add(
        "T03_anakok_low_methylation_low_retention_cosilencing_triggers_eef1a1",
        r3["pass"] is False
        and r3["verdict"] == "FAIL_G48_02_MATCHED_DUAL_LAYER_BREACH"
        and r3["recommended_contingency_promoter"] == "EEF1A1_230_HARD_V2"
        and r3["gy042_revocation_candidate"] is False,
    )

    # T04: Methylation boundary exactly 20.0% FAILS (strictly < 20.0%)
    rec4 = _deep_copy_json(_mk_ref_passing_record())
    rec4["paired_clones"][1]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = 20.0
    r4 = evaluate_g48_02_paired_clone_reporting_record(rec4)
    _add(
        "T04_methylation_exact_20pct_fails_strict_lt_20",
        r4["pass"] is False and r4["verdict"] == "FAIL_G48_02_SINGLE_LAYER_THRESHOLD_BREACH",
    )

    # T05: Retention boundary exactly 80.0% PASSES, 79.99% FAILS
    rec5a = _deep_copy_json(_mk_ref_passing_record())
    rec5a["paired_clones"][2]["osh2a_switch2"]["scbeta_day60_retention_pct"] = 80.0
    r5a = evaluate_g48_02_paired_clone_reporting_record(rec5a)
    rec5b = _deep_copy_json(_mk_ref_passing_record())
    rec5b["paired_clones"][2]["osh2a_switch2"]["scbeta_day60_retention_pct"] = 79.99
    r5b = evaluate_g48_02_paired_clone_reporting_record(rec5b)
    _add(
        "T05_retention_80pct_boundary_exact",
        r5a["pass"] is True and r5b["pass"] is False and r5b["verdict"] == "FAIL_G48_02_SINGLE_LAYER_THRESHOLD_BREACH",
    )

    # T06: hPSC failure fails even when SC-beta passes
    rec6 = _deep_copy_json(_mk_ref_passing_record())
    rec6["paired_clones"][0]["osh2a_switch2"]["hpsc_day60_methylation_pct"] = 24.5
    r6 = evaluate_g48_02_paired_clone_reporting_record(rec6)
    _add(
        "T06_hpsc_layer_breach_not_masked_by_scbeta_pass",
        r6["pass"] is False and r6["verdict"] == "FAIL_G48_02_SINGLE_LAYER_THRESHOLD_BREACH",
    )

    # T07: GY-002 restricted promoters (CDK1_300, G6PC2, INS_300, OCT4, hTERT, MKI67, CCNB1) rejected; INSULATED_ACTB_300 is HELD (not false-positive GY-002!)
    gy002_cases = ("CDK1_300", "G6PC2_core_promoter", "INS_300", "OCT4_core", "hTERT_300", "MKI67_promoter", "CCNB1_300")
    all_gy002_rejected = True
    for pname in gy002_cases:
        rc = _deep_copy_json(_mk_ref_passing_record())
        rc["proposed_contingency_promoter"] = pname
        if evaluate_g48_02_paired_clone_reporting_record(rc)["verdict"] != "REJECT_FORBIDDEN_CONTINGENCY_PROMOTER_GY002":
            all_gy002_rejected = False
    rec7_insul = _deep_copy_json(_mk_ref_passing_record())
    rec7_insul["proposed_contingency_promoter"] = "INSULATED_ACTB_300"
    r7_insul = evaluate_g48_02_paired_clone_reporting_record(rec7_insul)
    _add(
        "T07_gy002_token_matching_and_no_insulated_false_positive",
        all_gy002_rejected and r7_insul["verdict"] == "HOLD_UNREGISTERED_CONTINGENCY_PROMOTER",
    )

    # T08: EEF1A1_230_HARD_V2 rejected as spurious on clean passing bank, validated only on a dual-layer breach
    rec8a = _deep_copy_json(_mk_ref_passing_record())
    rec8a["proposed_contingency_promoter"] = "EEF1A1_230_HARD_V2"
    r8a = evaluate_g48_02_paired_clone_reporting_record(rec8a)
    rec8b = _deep_copy_json(rec3)
    rec8b["proposed_contingency_promoter"] = "EEF1A1_230_HARD_V2"
    r8b = evaluate_g48_02_paired_clone_reporting_record(rec8b)
    _add(
        "T08_spurious_contingency_on_pass_held_and_validated_on_cosilencing",
        r8a["pass"] is False
        and r8a["verdict"] == "HOLD_SPURIOUS_CONTINGENCY_PROMOTER_WITHOUT_CO_SILENCING"
        and r8b["verdict"] == "FAIL_G48_02_MATCHED_DUAL_LAYER_BREACH"
        and r8b["proposed_contingency_promoter_validated"] is True,
    )

    # T09: Pooled-only bool True AND non-bool "true" / 1 rejected
    rec9a = _deep_copy_json(_mk_ref_passing_record())
    rec9a["pooled_summary_only"] = True
    rec9b = _deep_copy_json(_mk_ref_passing_record())
    rec9b["pooled_summary_only"] = "true"
    _add(
        "T09_pooled_summary_only_bool_and_nonbool_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec9a)["pass"] is False
        and evaluate_g48_02_paired_clone_reporting_record(rec9b)["pass"] is False
        and any("INVALID_POOLED_SUMMARY_ONLY_TYPE" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec9b)["violations"]),
    )

    # T10: Fewer than 3 paired clones HELD
    rec10 = _deep_copy_json(_mk_ref_passing_record())
    rec10["paired_clones"] = rec10["paired_clones"][:2]
    r10 = evaluate_g48_02_paired_clone_reporting_record(rec10)
    _add(
        "T10_fewer_than_3_clones_held",
        r10["pass"] is False and any("INSUFFICIENT_PAIRED_CLONES" in v for v in r10["violations"]),
    )

    # T11: Duplicate normalized clone_id AND whitespace-padded clone_id rejected
    rec11a = _deep_copy_json(_mk_ref_passing_record())
    rec11a["paired_clones"][1]["clone_id"] = "cl_01"
    rec11b = _deep_copy_json(_mk_ref_passing_record())
    rec11b["paired_clones"][1]["clone_id"] = " CL-02 "
    _add(
        "T11_duplicate_normalized_and_whitespace_clone_id_rejected",
        any("DUPLICATE_CLONE_ID" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec11a)["violations"])
        and any("INVALID_ASCII_CLONE_ID" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec11b)["violations"]),
    )

    # T12: Missing clone bank_id AND cross-bank clone mixing both rejected
    rec12a = _deep_copy_json(_mk_ref_passing_record())
    del rec12a["paired_clones"][0]["bank_id"]
    rec12b = _deep_copy_json(_mk_ref_passing_record())
    rec12b["paired_clones"][2]["bank_id"] = "BANK-OTHER-999"
    _add(
        "T12_missing_and_mismatched_clone_bank_id_rejected",
        any("MISSING_OR_INVALID_ASCII_CLONE_BANK_ID" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec12a)["violations"])
        and any("CROSS_BANK_CLONE_MIXING" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec12b)["violations"]),
    )

    # T13: Bool-as-number and NaN rejected
    rec13a = _deep_copy_json(_mk_ref_passing_record())
    rec13a["paired_clones"][0]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = True
    rec13b = _deep_copy_json(_mk_ref_passing_record())
    rec13b["paired_clones"][0]["osh1a_switch1"]["scbeta_day60_retention_pct"] = float("nan")
    _add(
        "T13_bool_and_nan_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec13a)["pass"] is False
        and evaluate_g48_02_paired_clone_reporting_record(rec13b)["pass"] is False,
    )

    # T14: Reference Arm A and Open-M rejected
    rec14a = _deep_copy_json(_mk_ref_passing_record())
    rec14a["arm_code"] = "A"
    rec14b = _deep_copy_json(_mk_ref_passing_record())
    rec14b["arm_code"] = "Open-M"
    _add(
        "T14_reference_arm_a_and_open_m_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec14a)["pass"] is False
        and evaluate_g48_02_paired_clone_reporting_record(rec14b)["pass"] is False,
    )

    # T15: Assay day < 60 AND absurd assay day 1e300 rejected
    rec15a = _deep_copy_json(_mk_ref_passing_record())
    rec15a["g48_02_assay_day"] = 45
    rec15b = _deep_copy_json(_mk_ref_passing_record())
    rec15b["g48_02_assay_day"] = 1e300
    _add(
        "T15_assay_day_below_60_and_above_3650_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec15a)["pass"] is False
        and evaluate_g48_02_paired_clone_reporting_record(rec15b)["pass"] is False,
    )

    # T16: Ungated SC-beta or hPSC rejected
    rec16 = _deep_copy_json(_mk_ref_passing_record())
    rec16["lineage_gates_verified"]["cpeptide_nkx61_scbeta_gated"] = False
    _add(
        "T16_ungated_scbeta_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec16)["pass"] is False,
    )

    # T17: Post-assay longitudinal plan rejects t <= assay_day, duplicates, unsorted, and > 3650
    bad_plans = (
        (60, [60]),
        (120, [90, 180]),
        (60, [90, 90, 180]),
        (60, [180, 90]),
        (60, [90, 10**10]),
    )
    all_bad_plans_held = True
    for aday, tps in bad_plans:
        rc = _deep_copy_json(_mk_ref_passing_record())
        rc["g48_02_assay_day"] = aday
        rc["post_day60_longitudinal_plan"] = {"declared": True, "planned_timepoints_days": tps}
        if evaluate_g48_02_paired_clone_reporting_record(rc)["verdict"] != "HOLD_G48_02_MISSING_POST_DAY60_LONGITUDINAL_PLAN":
            all_bad_plans_held = False
    _add("T17_invalid_past_duplicate_unsorted_huge_longitudinal_plans_held", all_bad_plans_held)

    # T18: Disguised caspase/FKBP/ESR1/iC9 cargo in non-caspase control rejected
    bad_cargos = ("iCasp8_dead_mutant", "FKBP12_F36V_dimerizer", "ESR1_LBD_fusion", "iC9_v2")
    _add(
        "T18_disguised_switch_cargos_in_control_rejected",
        all(
            evaluate_g48_02_paired_clone_reporting_record(
                dict(_deep_copy_json(_mk_ref_passing_record()), same_promoter_non_caspase_control={
                    "promoter_id": "PGK1_300",
                    "cargo_id": cg,
                    "scbeta_day60_methylation_pct": 8.0,
                    "scbeta_day60_retention_pct": 92.0,
                })
            )["pass"] is False
            for cg in bad_cargos
        ),
    )

    # T19: Silenced non-caspase control (SC-beta or hPSC) withholds gy042_revocation_candidate and warns
    rec19a = _deep_copy_json(_mk_ref_passing_record())
    rec19a["same_promoter_non_caspase_control"]["scbeta_day60_methylation_pct"] = 72.0
    rec19a["same_promoter_non_caspase_control"]["scbeta_day60_retention_pct"] = 5.0
    r19a = evaluate_g48_02_paired_clone_reporting_record(rec19a)
    rec19b = _deep_copy_json(_mk_ref_passing_record())
    rec19b["same_promoter_non_caspase_control"]["hpsc_day60_methylation_pct"] = 45.0
    r19b = evaluate_g48_02_paired_clone_reporting_record(rec19b)
    _add(
        "T19_silenced_non_caspase_control_withholds_revocation_and_warns",
        r19a["pass"] is True
        and r19a["gy042_revocation_candidate"] is False
        and any("PROMOTER_AXIS_CONTROL_SILENCED" in w for w in r19a["warnings"])
        and r19b["gy042_revocation_candidate"] is False
        and r19b["same_promoter_non_caspase_control_assessment"]["control_silenced"] is True,
    )

    # T20: Zero-variance clone metrics return None correlation safely
    rec20 = _deep_copy_json(_mk_ref_passing_record())
    for cl in rec20["paired_clones"]:
        cl["osh1a_switch1"]["scbeta_day60_methylation_pct"] = 8.0
    r20 = evaluate_g48_02_paired_clone_reporting_record(rec20)
    _add(
        "T20_zero_variance_pearson_safe_none",
        r20["pass"] is True and r20["paired_summary"]["pearson_r_scbeta_methylation"] is None,
    )

    # T21: SC-beta subthreshold drift watch triggers AND withholds gy042_revocation_candidate
    rec21 = _deep_copy_json(_mk_ref_passing_record())
    for idx, (m1, m2) in enumerate(((12.5, 13.0), (15.5, 16.0), (18.5, 19.0))):
        rec21["paired_clones"][idx]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = m1
        rec21["paired_clones"][idx]["osh2a_switch2"]["scbeta_day60_methylation_pct"] = m2
    r21 = evaluate_g48_02_paired_clone_reporting_record(rec21)
    _add(
        "T21_scbeta_subthreshold_watch_triggers_and_withholds_revocation",
        r21["pass"] is True
        and r21["paired_summary"]["subthreshold_positive_correlation_watch"] is True
        and "scbeta_methylation" in r21["paired_summary"]["subthreshold_watch_axes"]
        and r21["gy042_revocation_candidate"] is False,
    )

    # T22: hPSC subthreshold drift watch triggers independently AND withholds gy042_revocation_candidate
    rec22 = _deep_copy_json(_mk_ref_passing_record())
    for idx, (m1, m2) in enumerate(((13.0, 13.5), (16.0, 16.5), (19.0, 19.5))):
        rec22["paired_clones"][idx]["osh1a_switch1"]["hpsc_day60_methylation_pct"] = m1
        rec22["paired_clones"][idx]["osh2a_switch2"]["hpsc_day60_methylation_pct"] = m2
    r22 = evaluate_g48_02_paired_clone_reporting_record(rec22)
    _add(
        "T22_hpsc_subthreshold_watch_triggers_and_withholds_revocation",
        r22["pass"] is True
        and r22["paired_summary"]["subthreshold_positive_correlation_watch"] is True
        and "hpsc_methylation" in r22["paired_summary"]["subthreshold_watch_axes"]
        and r22["gy042_revocation_candidate"] is False,
    )

    # T23: No cross-compartment axis mismatch (elevated uncorrelated hPSC + tiny safe correlated SC-beta -> watch stays False)
    rec23 = _deep_copy_json(_mk_ref_passing_record())
    for idx, (hm1, hm2, bm1, bm2) in enumerate(((13.0, 6.0, 2.0, 2.0), (5.0, 13.0, 2.1, 2.1), (9.0, 9.0, 2.2, 2.2))):
        rec23["paired_clones"][idx]["osh1a_switch1"]["hpsc_day60_methylation_pct"] = hm1
        rec23["paired_clones"][idx]["osh2a_switch2"]["hpsc_day60_methylation_pct"] = hm2
        rec23["paired_clones"][idx]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = bm1
        rec23["paired_clones"][idx]["osh2a_switch2"]["scbeta_day60_methylation_pct"] = bm2
    r23 = evaluate_g48_02_paired_clone_reporting_record(rec23)
    _add(
        "T23_no_cross_compartment_subthreshold_watch_mismatch",
        r23["pass"] is True and r23["paired_summary"]["subthreshold_positive_correlation_watch"] is False,
    )

    # T24: Deferred Tier-2 arm (Arm-Z-Open-EP) warns and withholds standalone GY-042 revocation
    rec24 = _deep_copy_json(_mk_ref_passing_record())
    rec24["arm_code"] = "Arm-Z-Open-EP"
    r24 = evaluate_g48_02_paired_clone_reporting_record(rec24)
    _add(
        "T24_deferred_tier2_arm_warns_and_withholds_revocation",
        r24["pass"] is True
        and r24["arm_tier"] == "TIER2_DEFERRED_OUTSIDE_7_DONOR_LOCK"
        and r24["gy042_revocation_candidate"] is False
        and any("DEFERRED_FOLLOW_ON_ARM" in w for w in r24["warnings"]),
    )

    # T25: Optional G48-02 MYC MINE outer-39-bp CpG methylation >= 20% fails the switch layer (bank-wide paired)
    rec25 = _deep_copy_json(_mk_ref_passing_record())
    for cl in rec25["paired_clones"]:
        cl["osh1a_switch1"]["mycmine_outer39bp_methylation_pct"] = 8.0
        cl["osh2a_switch2"]["mycmine_outer39bp_methylation_pct"] = 8.5
    rec25["paired_clones"][0]["osh1a_switch1"]["mycmine_outer39bp_methylation_pct"] = 22.4
    r25 = evaluate_g48_02_paired_clone_reporting_record(rec25)
    _add(
        "T25_mycmine_outer39bp_methylation_ge_20_fails_layer",
        r25["pass"] is False and r25["verdict"] == "FAIL_G48_02_SINGLE_LAYER_THRESHOLD_BREACH",
    )

    # T26: Optional cell_state_confounding_detected=True HOLDs; non-bool rejected
    rec26a = _deep_copy_json(_mk_ref_passing_record())
    rec26a["cell_state_confounding_detected"] = True
    rec26b = _deep_copy_json(_mk_ref_passing_record())
    rec26b["cell_state_confounding_detected"] = "yes"
    _add(
        "T26_cell_state_confounding_held_and_nonbool_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec26a)["verdict"] == "HOLD_G48_02_CELL_STATE_CONFOUNDING_DETECTED"
        and evaluate_g48_02_paired_clone_reporting_record(rec26b)["verdict"] == "HOLD_G48_02_INCOMPLETE_OR_UNPAIRED_REPORTING",
    )

    # T27 (Stage-2 HIGH-01): Single-layer biological FAIL never masked/downgraded to procedural HOLD by proposed_contingency_promoter
    rec27 = _deep_copy_json(_mk_ref_passing_record())
    rec27["paired_clones"][0]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = 55.0
    rec27["proposed_contingency_promoter"] = "EEF1A1_230_HARD_V2"
    rec27["same_promoter_non_caspase_control"]["scbeta_day60_methylation_pct"] = 60.0
    r27 = evaluate_g48_02_paired_clone_reporting_record(rec27)
    _add(
        "T27_single_layer_fail_precedence_over_spurious_contingency",
        r27["verdict"] == "FAIL_G48_02_SINGLE_LAYER_THRESHOLD_BREACH"
        and any("SINGLE_LAYER_G48_02_THRESHOLD_BREACH" in v for v in r27["violations"])
        and any("SPURIOUS_CONTINGENCY_PROMOTER_WITHOUT_CO_SILENCING" in v for v in r27["violations"])
        and any("PROMOTER_AXIS_CONTROL_SILENCED_WITH_SINGLE_LAYER_BREACH" in w for w in r27["warnings"]),
    )

    # T28 (Stage-2 MEDIUM-01): Unicode fullwidth/Cyrillic homoglyph clone_id & outer whitespace on bank_id/arm_code rejected
    rec28a = _deep_copy_json(_mk_ref_passing_record())
    rec28a["paired_clones"][1]["clone_id"] = "\uff23\uff2c-01"
    rec28b = _deep_copy_json(_mk_ref_passing_record())
    rec28b["paired_clones"][1]["clone_id"] = "\u0421L-01"
    rec28c = _deep_copy_json(_mk_ref_passing_record())
    rec28c["paired_clones"][0]["bank_id"] = " BANK-OPENS-G48-001 "
    rec28d = _deep_copy_json(_mk_ref_passing_record())
    rec28d["arm_code"] = "Open-S "
    _add(
        "T28_unicode_homoglyphs_and_outer_whitespace_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec28a)["pass"] is False
        and evaluate_g48_02_paired_clone_reporting_record(rec28b)["pass"] is False
        and evaluate_g48_02_paired_clone_reporting_record(rec28c)["pass"] is False
        and evaluate_g48_02_paired_clone_reporting_record(rec28d)["pass"] is False,
    )

    # T29 (Stage-2 MEDIUM-02): Uniform zero-variance concordant high co-drift (19.5% / 80.5%) triggers watch & withholds revocation
    rec29 = _deep_copy_json(_mk_ref_passing_record())
    for cl in rec29["paired_clones"]:
        for lk in ("osh1a_switch1", "osh2a_switch2"):
            cl[lk]["scbeta_day60_methylation_pct"] = 19.5
            cl[lk]["scbeta_day60_retention_pct"] = 80.5
    r29 = evaluate_g48_02_paired_clone_reporting_record(rec29)
    _add(
        "T29_uniform_zero_variance_concordant_codrift_triggers_watch",
        r29["pass"] is True
        and r29["paired_summary"]["subthreshold_positive_correlation_watch"] is True
        and "scbeta_methylation" in r29["paired_summary"]["subthreshold_watch_axes"]
        and "scbeta_retention" in r29["paired_summary"]["subthreshold_watch_axes"]
        and r29["gy042_revocation_candidate"] is False,
    )

    # T30 (Stage-2 MEDIUM-03): MYC MINE outer-39-bp exposed in paired_summary & tracked in subthreshold watch (bank-wide paired)
    rec30a = _deep_copy_json(_mk_ref_passing_record())
    for cl in rec30a["paired_clones"]:
        cl["osh1a_switch1"]["mycmine_outer39bp_methylation_pct"] = 8.0
        cl["osh2a_switch2"]["mycmine_outer39bp_methylation_pct"] = 8.5
    rec30a["paired_clones"][0]["osh1a_switch1"]["mycmine_outer39bp_methylation_pct"] = 20.0
    rec30a["paired_clones"][0]["osh2a_switch2"]["mycmine_outer39bp_methylation_pct"] = 20.0
    r30a = evaluate_g48_02_paired_clone_reporting_record(rec30a)
    rec30b = _deep_copy_json(_mk_ref_passing_record())
    for idx, (m1, m2) in enumerate(((13.0, 13.5), (16.0, 16.5), (19.0, 19.5))):
        rec30b["paired_clones"][idx]["osh1a_switch1"]["mycmine_outer39bp_methylation_pct"] = m1
        rec30b["paired_clones"][idx]["osh2a_switch2"]["mycmine_outer39bp_methylation_pct"] = m2
    r30b = evaluate_g48_02_paired_clone_reporting_record(rec30b)
    _add(
        "T30_mycmine_exposed_in_summary_and_subthreshold_watch",
        r30a["verdict"] == "FAIL_G48_02_MATCHED_DUAL_LAYER_BREACH"
        and r30a["paired_summary"]["max_mycmine_outer39bp_methylation_pct"] == 20.0
        and r30a["paired_summary"]["max_observed_methylation_pct"] == 20.0
        and r30b["paired_summary"]["subthreshold_positive_correlation_watch"] is True
        and "mycmine_outer39bp_methylation" in r30b["paired_summary"]["subthreshold_watch_axes"]
        and r30b["gy042_revocation_candidate"] is False,
    )

    # T31 (Stage-2 LOW-01): Invalid non-caspase control emits control_assessment=None & rejects unpaired hPSC control
    rec31a = _deep_copy_json(_mk_ref_passing_record())
    rec31a["same_promoter_non_caspase_control"]["cargo_id"] = "iCasp9_dead"
    r31a = evaluate_g48_02_paired_clone_reporting_record(rec31a)
    rec31b = _deep_copy_json(_mk_ref_passing_record())
    del rec31b["same_promoter_non_caspase_control"]["hpsc_day60_retention_pct"]
    r31b = evaluate_g48_02_paired_clone_reporting_record(rec31b)
    _add(
        "T31_invalid_or_unpaired_control_emits_none_assessment",
        r31a["pass"] is False
        and r31a["same_promoter_non_caspase_control_assessment"] is None
        and r31b["pass"] is False
        and r31b["same_promoter_non_caspase_control_assessment"] is None
        and any("UNPAIRED_OPTIONAL_HPSC_METRICS" in v for v in r31b["violations"]),
    )

    # T32 (Stage-2 LOW-02): GY-002 token regexes catch INS1/INS2/hINS/TERTp/Ki67p/hIAPP/GCG300/SST300 without false-positive on INSULATED/INSULATOR
    gy002_variants = ("INS1_300", "INS2_300", "hINS_promoter", "TERTp", "Ki67p", "hIAPP_300", "GCG300", "SST300")
    all_v_rejected = all(
        evaluate_g48_02_paired_clone_reporting_record(
            dict(_deep_copy_json(_mk_ref_passing_record()), proposed_contingency_promoter=vn)
        )["verdict"] == "REJECT_FORBIDDEN_CONTINGENCY_PROMOTER_GY002"
        for vn in gy002_variants
    )
    insul_ok = all(
        evaluate_g48_02_paired_clone_reporting_record(
            dict(_deep_copy_json(_mk_ref_passing_record()), proposed_contingency_promoter=okn)
        )["verdict"] == "HOLD_UNREGISTERED_CONTINGENCY_PROMOTER"
        for okn in ("INSULATED_ACTB_300", "INSULATOR_UBC_400")
    )
    _add("T32_gy002_alphanumeric_variants_rejected_and_insulated_safe", all_v_rejected and insul_ok)

    # T33 (Stage-2 LOW-03): Zero negative-zero floats in serialized receipt & _sample_pearson_r
    r_orth, _ = _sample_pearson_r([0.1, 0.2, 0.3], [0.2, 0.1, 0.2])
    _add(
        "T33_no_negative_zero_normalization",
        json.dumps([round(-1.42e-14, 8) + 0.0, r_orth]) == "[0.0, 0.0]",
    )

    # T34 (Stage-3 MEDIUM-01): Noisy uniform concordant co-drift (+/-0.1% with negative sample r=-1.0) still triggers watch
    rec34 = _deep_copy_json(_mk_ref_passing_record())
    for idx, ((m1, m2), (r1v, r2v)) in enumerate((
        ((19.4, 19.6), (80.6, 80.4)),
        ((19.5, 19.5), (80.5, 80.5)),
        ((19.6, 19.4), (80.4, 80.6)),
    )):
        rec34["paired_clones"][idx]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = m1
        rec34["paired_clones"][idx]["osh2a_switch2"]["scbeta_day60_methylation_pct"] = m2
        rec34["paired_clones"][idx]["osh1a_switch1"]["scbeta_day60_retention_pct"] = r1v
        rec34["paired_clones"][idx]["osh2a_switch2"]["scbeta_day60_retention_pct"] = r2v
    r34 = evaluate_g48_02_paired_clone_reporting_record(rec34)
    _add(
        "T34_noisy_concordant_codrift_triggers_watch_despite_neg_r",
        r34["pass"] is True
        and r34["paired_summary"]["pearson_r_scbeta_methylation"] == -1.0
        and r34["paired_summary"]["subthreshold_positive_correlation_watch"] is True
        and "scbeta_methylation" in r34["paired_summary"]["subthreshold_watch_axes"]
        and "scbeta_retention" in r34["paired_summary"]["subthreshold_watch_axes"]
        and r34["gy042_revocation_candidate"] is False,
    )

    # T35 (Stage-3 MEDIUM-02): Unpaired osh1a-only OR 1/3-clone partial optional MYC MINE metrics fail closed
    rec35a = _deep_copy_json(_mk_ref_passing_record())
    for cl in rec35a["paired_clones"]:
        cl["osh1a_switch1"]["mycmine_outer39bp_methylation_pct"] = 15.0
    rec35b = _deep_copy_json(_mk_ref_passing_record())
    rec35b["paired_clones"][0]["osh1a_switch1"]["mycmine_outer39bp_methylation_pct"] = 8.0
    rec35b["paired_clones"][0]["osh2a_switch2"]["mycmine_outer39bp_methylation_pct"] = 8.5
    _add(
        "T35_unpaired_or_partial_optional_mycmine_rejected",
        any("UNPAIRED_OR_INCOMPLETE_OPTIONAL_MYCMINE_METRICS" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec35a)["violations"])
        and any("UNPAIRED_OR_INCOMPLETE_OPTIONAL_MYCMINE_METRICS" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec35b)["violations"]),
    )

    # T36 (Stage-3 LOW-01): Dual-layer and single-layer FAIL take precedence over HOLD_UNREGISTERED_CONTINGENCY_PROMOTER
    rec36a = _deep_copy_json(rec3)
    rec36a["proposed_contingency_promoter"] = "INSULATED_ACTB_300"
    r36a = evaluate_g48_02_paired_clone_reporting_record(rec36a)
    rec36b = _deep_copy_json(_mk_ref_passing_record())
    rec36b["paired_clones"][0]["osh1a_switch1"]["scbeta_day60_methylation_pct"] = 55.0
    rec36b["proposed_contingency_promoter"] = "INSULATED_ACTB_300"
    r36b = evaluate_g48_02_paired_clone_reporting_record(rec36b)
    _add(
        "T36_biological_fail_precedence_over_unregistered_contingency_hold",
        r36a["verdict"] == "FAIL_G48_02_MATCHED_DUAL_LAYER_BREACH"
        and r36a["recommended_contingency_promoter"] == "EEF1A1_230_HARD_V2"
        and r36a["proposed_contingency_promoter_validated"] is False
        and any("UNREGISTERED_CONTINGENCY_PROMOTER:INSULATED_ACTB_300" in v for v in r36a["violations"])
        and r36b["verdict"] == "FAIL_G48_02_SINGLE_LAYER_THRESHOLD_BREACH"
        and any("UNREGISTERED_CONTINGENCY_PROMOTER:INSULATED_ACTB_300" in v for v in r36b["violations"]),
    )

    # T37 (Stage-3 LOW-03): Padded/control-char contingency promoter & punctuation-only cargo_id/bank_id rejected
    rec37a = _deep_copy_json(rec3)
    rec37a["proposed_contingency_promoter"] = "\tEEF1A1_230_HARD_V2\n"
    rec37b = _deep_copy_json(_mk_ref_passing_record())
    rec37b["same_promoter_non_caspase_control"]["cargo_id"] = "---"
    rec37c = _deep_copy_json(_mk_ref_passing_record())
    rec37c["bank_id"] = "---"
    _add(
        "T37_padded_contingency_and_punctuation_only_ids_rejected",
        any("INVALID_ASCII_PROPOSED_CONTINGENCY_PROMOTER" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec37a)["violations"])
        and any("NON_CASPASE_CONTROL_MISSING_OR_INVALID_CARGO_ID" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec37b)["violations"])
        and any("MISSING_OR_INVALID_ASCII_BANK_ID" in v for v in evaluate_g48_02_paired_clone_reporting_record(rec37c)["violations"]),
    )

    # T38 (Stage-3 LOW-03): Padded GY-002 promoter still triggers hard REJECT_FORBIDDEN_CONTINGENCY_PROMOTER_GY002
    rec38 = _deep_copy_json(_mk_ref_passing_record())
    rec38["proposed_contingency_promoter"] = " CDK1_300\n"
    _add(
        "T38_padded_gy002_promoter_still_hard_rejected",
        evaluate_g48_02_paired_clone_reporting_record(rec38)["verdict"] == "REJECT_FORBIDDEN_CONTINGENCY_PROMOTER_GY002",
    )

    # T39 (Stage-4 LOW-01 & LOW-02): Huge JSON ints (10**400) fail closed without OverflowError & -0.0 inputs normalize to 0.0
    rec39a = _deep_copy_json(_mk_ref_passing_record())
    rec39a["g48_02_assay_day"] = 10**400
    r39a = evaluate_g48_02_paired_clone_reporting_record(rec39a)
    rec39b = _deep_copy_json(_mk_ref_passing_record())
    rec39b["post_day60_longitudinal_plan"]["planned_timepoints_days"] = [90, 10**400]
    r39b = evaluate_g48_02_paired_clone_reporting_record(rec39b)
    rec39c = _deep_copy_json(_mk_ref_passing_record())
    for cl in rec39c["paired_clones"]:
        cl["osh1a_switch1"]["hpsc_day60_methylation_pct"] = -0.0
        cl["osh2a_switch2"]["hpsc_day60_methylation_pct"] = -0.0
    rec39c["same_promoter_non_caspase_control"]["hpsc_day60_methylation_pct"] = -0.0
    r39c = evaluate_g48_02_paired_clone_reporting_record(rec39c)
    _add(
        "T39_huge_json_int_no_overflow_and_neg_zero_input_normalized",
        r39a["verdict"] == "HOLD_G48_02_INCOMPLETE_OR_UNPAIRED_REPORTING"
        and r39b["verdict"] == "HOLD_G48_02_MISSING_POST_DAY60_LONGITUDINAL_PLAN"
        and r39c["pass"] is True
        and "-0.0" not in json.dumps(r39c),
    )

    passed = sum(1 for r in results if r["passed"])
    return {
        "total": len(results),
        "passed": passed,
        "all_passed": passed == len(results),
        "results": results,
    }


def build_verification_receipt(repo_root: Path) -> Dict[str, Any]:
    pins = verify_frozen_pins(repo_root)
    code_audit = audit_ws7_source_code(repo_root)
    seq_audit = audit_ws3_pgk1_sequence_identity(repo_root)
    gy042_audit = audit_gy042_graveyard_entry(repo_root)
    phi_replay = replay_track2_v2_phi_sensitivity(repo_root)
    self_tests = run_internal_self_tests()

    all_ok = bool(
        pins["all_frozen_pins_verified"]
        and code_audit["code_audit_verified"]
        and seq_audit["pgk1_sequence_audit_verified"]
        and gy042_audit["gy042_audit_verified"]
        and phi_replay["all_pinned_parity_exact_zero_drift"]
        and phi_replay["all_scenarios_monotone_non_increasing"]
        and phi_replay["all_curve_shapes_verified"]
        and phi_replay["all_maximum_mixing_le_phi_inc_1p00"]
        and self_tests["all_passed"]
    )

    core_payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "graveyard_card_id": GRAVEYARD_CARD_ID,
        "guardrail_id": GUARDRAIL_ID,
        "mode": "READ_ONLY_SHADOW_MODE",
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "proposal_3_pre_lab_donor_mutation": "DEFERRED_CONDITIONAL_STAGE0_CONTINGENCY_EEF1A1_230_HARD_V2_ONLY",
        "proposal_4_numeric_gate48_penalty_pp": 0.0,
        "frozen_pins_verification": pins,
        "ws7_code_audit": code_audit,
        "ws3_pgk1_sequence_identity_audit": seq_audit,
        "gy042_graveyard_audit": gy042_audit,
        "track2_v2_phi_sensitivity_replay": phi_replay,
        "staged_omir_single_rounding_report": replay_omir_gap_reporting(repo_root),
        "g48_02_paired_reporting_self_tests": {
            "total": self_tests["total"],
            "passed": self_tests["passed"],
            "all_passed": self_tests["all_passed"],
            "test_names": [r["test"] for r in self_tests["results"]],
        },
        "all_checks_passed": all_ok,
    }
    portable_sha = _sha256_bytes(_canonical_json(core_payload).encode("utf-8"))
    return {**core_payload, "portable_payload_sha256": portable_sha}


def serialize_receipt(payload: Mapping[str, Any]) -> str:
    text = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    require("\r" not in text, "Serialized receipt contains CR byte")
    return text


def _ranker_successor(archive: bytes) -> bytes:
    """Derive the only admissible current receipt from fixed historical evidence."""
    if _sha256_bytes(archive) != ARCHIVED_RECEIPT_SHA256:
        raise ValueError("Historical receipt byte mismatch")
    receipt = json.loads(archive)
    row = receipt["frozen_pins_verification"]["pins"]["scripts/rank_islet1_stacks.py"]
    for field in ("expected_sha256", "actual_sha256"):
        if row[field] != ARCHIVED_RANKER_SHA256:
            raise ValueError("Unexpected archived ranker")
        row[field] = CURRENT_RANKER_SHA256
    del receipt["portable_payload_sha256"]
    receipt["portable_payload_sha256"] = _sha256_bytes(_canonical_json(receipt).encode("utf-8"))
    data = (json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    if _sha256_bytes(data) != CURRENT_RECEIPT_SHA256:
        raise ValueError("Successor receipt byte mismatch")
    return data


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="IIP-0080 / DEC-162 / GY-042 Track 2 v2 Shared Switch-Promoter & phi Sensitivity Verifier."
    )
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT, help="OpenIslet repository root")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write-receipt", action="store_true", help="Write a separate .successor.json, preserving v0.9.1")
    mode.add_argument("--check", action="store_true", help="Recompute in memory and verify byte-exact receipt parity (zero disk writes)")
    mode.add_argument(
        "--evaluate-g48-02-record",
        type=Path,
        default=None,
        help="Evaluate an additive G48-02 paired per-clone reporting JSON record in shadow mode",
    )
    args = parser.parse_args(argv)
    repo_root = args.repo_root.resolve()

    if args.evaluate_g48_02_record is not None:
        rec = _load_json_strict(args.evaluate_g48_02_record)
        out = evaluate_g48_02_paired_clone_reporting_record(rec)
        print(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False))
        return 0 if out["pass"] else 2

    receipt = build_verification_receipt(repo_root)
    serialized = serialize_receipt(receipt)
    receipt_path = repo_root / DEFAULT_RECEIPT_REL

    if not receipt["all_checks_passed"]:
        print(serialized, file=sys.stderr)
        return 1

    expected = _ranker_successor(_read_bytes_lf(receipt_path))
    require(expected == serialized.encode("utf-8"), "RECEIPT_DRIFT: current ranker replay mismatch")
    if args.write_receipt:
        target = receipt_path.with_suffix(".successor.json")
        require(not target.exists() or not target.samefile(receipt_path), "Historical receipt is immutable")
        receipt_path = target
        receipt_path.write_text(serialized, encoding="utf-8")
        digest = _sha256_bytes(serialized.encode("utf-8"))
        print(
            f"[WROTE] {receipt_path.relative_to(repo_root)} | sha256={digest} | "
            f"portable_sha256={receipt['portable_payload_sha256']} | "
            f"scenarios={receipt['track2_v2_phi_sensitivity_replay']['scenario_count']} | "
            f"self_tests={receipt['g48_02_paired_reporting_self_tests']['passed']}/"
            f"{receipt['g48_02_paired_reporting_self_tests']['total']} | "
            f"live_odds_delta_pp={receipt['live_odds_delta_pp']}"
        )
        return 0

    digest = _sha256_bytes(expected)
    print(
        f"[CHECK PASS] {DEFAULT_RECEIPT_REL} | Zero disk writes | successor_sha256={digest} | "
        f"portable_sha256={receipt['portable_payload_sha256']} | "
        f"scenarios={receipt['track2_v2_phi_sensitivity_replay']['scenario_count']} | "
        f"self_tests={receipt['g48_02_paired_reporting_self_tests']['passed']}/"
        f"{receipt['g48_02_paired_reporting_self_tests']['total']} | "
        f"gy={receipt['gy042_graveyard_audit']['graveyard_total_count']} | "
        f"live_odds_delta_pp={receipt['live_odds_delta_pp']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
