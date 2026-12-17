#!/usr/bin/env python3
"""OpenIslet /checks v1 — Stage 7 Unified Immutable Public Snapshot Builder (IIP-0084).

Strictly READ-ONLY against the OpenIslet science repository, OpenIslet-Website repository,
and user-home .openislet (never acquires or touches land.lock). Writes exclusively inside the
designated Stage 7 staging output paths and refuses writes into live repositories or
docs_and_draft/.

Zero AST `assert` statements (100% active under `python3 -O -B -W error`), zero bare
`except:` clauses, zero `.pyc`/`__pycache__`, zero host-specific user paths in code or
emitted JSON, zero GPU spend (`gpu_spend_usd == 0.0`), zero odds mutation
(`live_odds_delta_pp == 0.0`), and zero release authorization (`release_authorizing == False`).

Usage:
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B -W error build_stage7_public_snapshot.py
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B -W error build_stage7_public_snapshot.py --check
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

import jsonschema

STAGING_DIR = Path(__file__).resolve().parent
if str(STAGING_DIR) not in sys.path:
    sys.path.insert(0, str(STAGING_DIR))

import build_stage6_retrospective_cases as s6mod  # noqa: E402
import checks_schema_v1 as cs  # noqa: E402
import reconcile_stage1_post_audit as r1  # noqa: E402
import verify_stage5_transport_check as s5mod  # noqa: E402

STAGE7_SNAPSHOT_SCHEMA_VERSION = "openislet_checks_stage7_public_snapshot_v1.0.0"
PACKAGE_PLACEHOLDER_ID = "IIP-0084"
PACKAGE_SLUG = "checks_v1"

# Constructed dynamically without embedding host-specific path literals.
HOST_USER_PATH_MARKER = "/" + "Users" + "/"


def default_openislet_root() -> Path:
    env_val = os.environ.get("OPENISLET_REPO_ROOT")
    if env_val and env_val.strip():
        return Path(env_val.strip())
    return Path.home() / "Developer" / "OpenIslet"


def default_website_root() -> Path:
    env_val = os.environ.get("OPENISLET_WEBSITE_ROOT")
    if env_val and env_val.strip():
        return Path(env_val.strip())
    return Path.home() / "Developer" / "OpenIslet-Website"


DEFAULT_STAGE1_SNAPSHOT = STAGING_DIR / "stage1_reconciliation_snapshot.json"
DEFAULT_STAGE4_LEDGER = STAGING_DIR / "stage4_evidence_ledger.json"
DEFAULT_STAGE5_REPORT = STAGING_DIR / "stage5_transport_verification.json"
DEFAULT_STAGE6_REPORT = STAGING_DIR / "stage6_retrospective_cases.json"
DEFAULT_OUTPUT_PATH = STAGING_DIR / "checks_v1_public_snapshot.json"
DEFAULT_OVERLAY_SNAPSHOT_PATH = (
    STAGING_DIR / "stage7_website_overlay" / "src" / "data" / "checks_v1_public_snapshot.json"
)
DEFAULT_GRAVEYARD_SPEC_PATH = (
    STAGING_DIR / "stage7_website_overlay" / "connector" / "graveyard_12arm_selector_spec.json"
)
GRAVEYARD_SPEC_SCHEMA_VERSION = "openislet_connector_graveyard_12arm_selector_spec_v1.0.0"

# Explicit primary display-section routing for every unified claim record.
# Refusal-boundary demonstrations are separated cleanly from live repository discrepancies.
REFUSAL_BOUNDARY_CLAIM_IDS: Tuple[str, ...] = (
    "CLM-S4-P0-1A-OPENS-V1-VS-V2",
    "CLM-S4-P0-1B-DESIGN-A-V080-VS-V090",
    "CLM-S4-P0-2B-ALLO-R4-DISJOINT",
    "CLM-S4-P0-3-GATE49-SCOPE-HONESTY",
)

EXACT_AND_TRANSPORT_DEFAULT_CLAIM_IDS: Tuple[str, ...] = (
    "CLM-S4-EXACT-REG-PINS-001",
    "CLM-S4-EXACT-TOPO-DISJOINT-002",
    "CLM-S4-P0-1C-OPENS-V2-COHERENT",
    "CLM-S5-MODEL-TRANSPORT-SHUTOFF-001",
)

STAGE5_TRANSPORT_CLAIM_ID = "CLM-S5-MODEL-TRANSPORT-SHUTOFF-001"

RETROSPECTIVE_CLAIM_IDS: Tuple[str, ...] = (
    "CLM-STAGE6-RETRO-BETAAIR-NCT02064309",
    "CLM-STAGE6-RETRO-PECDIRECT-NCT03163511",
    "CLM-STAGE6-RETRO-VX264-NCT05791201",
)

UNRESOLVED_SUBGROUP_ORDER: Tuple[Tuple[str, str, Tuple[str, ...]], ...] = (
    (
        "active_open_holds",
        "Active open legal, FTO, and Stage-0 wet-lab holds (GATE-46..52)",
        (
            "CLM-S4-HOLD-GATE46-OPENC",
            "CLM-S4-HOLD-GATE49-OPENFOKI",
            "CLM-S4-HOLD-GATE47-4AOPENV3",
            "CLM-S4-HOLD-GATE48-OPENSWITCH2",
            "CLM-S4-HOLD-GATE52-OPENN",
        ),
    ),
    (
        "live_repository_contradictions",
        "Live public-bundle repository contradictions requiring reconciliation (CONTRADICTION-01, 02, 04, 05)",
        (
            "CLM-S4-CONTRA-01-DEC166-167",
            "CLM-S4-CONTRA-02-README-X-SCORE",
            "CLM-S4-CONTRA-04-DESIGN-A-GATE34",
            "CLM-S4-CONTRA-05-ALLOWLIST-CI-YML",
        ),
    ),
    (
        "common_mode_safeguard_failure",
        "Common-mode dual-switch dependency (P0-4 PGK1_300 shared promoter)",
        ("CLM-S4-P0-4-PGK1-SHARED-PROMOTER",),
    ),
    (
        "failed_benchmarks",
        "Failed pre-registered benchmark stop-rule (CellGemma-e4b Step-0)",
        ("CLM-S4-EMP-CELLGEMMA-STEP0",),
    ),
    (
        "governed_warnings",
        "Governed precautionary Idea Graveyard warnings (GY-037/042/043/044)",
        (
            "CLM-S4-WARN-GY037",
            "CLM-S4-WARN-GY042",
            "CLM-S4-WARN-GY043",
            "CLM-S4-WARN-GY044",
        ),
    ),
    (
        "pending_cross_obligation_and_unverified_runs",
        "Pending cross-obligation feasibility & unverified prior GPU runs",
        (
            "CLM-S4-P0-2A-OPEN-ROUTES-CONDITIONAL",
            "CLM-S4-EXPL-IIP0074-WS5A",
        ),
    ),
    (
        "regressed_exact_or_transport_checks",
        "Regressed specification or transport checks",
        (),
    ),
)

UNRESOLVED_DEFAULT_CLAIM_IDS: Tuple[str, ...] = tuple(
    cid for _, _, cids in UNRESOLVED_SUBGROUP_ORDER for cid in cids
)

APPLICABLE_STAGE0_GATE_CLASSIFICATIONS: Set[str] = {
    "required_base",
    "route_conditional_only",
    "optional_module_only",
    "route_conditional_and_optional_module",
    "v090_candidate_extra_only",
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _read_json_strict(path: Path) -> Tuple[Dict[str, Any], str]:
    if not path.is_file():
        raise FileNotFoundError(f"Required input JSON file not found: {path}")
    raw = path.read_bytes()
    file_sha = _sha256_bytes(raw)
    parsed = json.loads(raw.decode("utf-8"))
    if not isinstance(parsed, dict):
        raise ValueError(f"Expected JSON object at {path}, got {type(parsed).__name__}")
    return parsed, file_sha


def _render_canonical_json(payload: Mapping[str, Any]) -> str:
    return json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"


def _is_within(target: Path, boundary: Path) -> bool:
    try:
        target.relative_to(boundary)
        return True
    except ValueError:
        return False


def refuse_forbidden_write(
    target: Path,
    *,
    openislet_root: Path,
    website_root: Path,
) -> None:
    """Fail closed if target lies inside live repos, user-home .openislet, or sibling docs_and_draft/."""
    resolved = target.resolve()
    forbidden_roots = (
        openislet_root.resolve(),
        website_root.resolve(),
        (Path.home() / "Developer" / "OpenIslet").resolve(),
        (Path.home() / "Developer" / "OpenIslet-Website").resolve(),
        (Path.home() / ".openislet").resolve(),
        (STAGING_DIR / "docs_and_draft").resolve(),
    )
    for boundary in forbidden_roots:
        if _is_within(resolved, boundary):
            raise PermissionError(
                f"Refusing write inside protected read-only or sibling boundary: {resolved.name}"
            )


def _verify_portable_sha256(doc: Mapping[str, Any], label: str) -> str:
    recorded = doc.get("portable_payload_sha256")
    if not isinstance(recorded, str) or not re.fullmatch(r"[0-9a-f]{64}", recorded):
        raise ValueError(f"{label} missing valid 64-hex portable_payload_sha256")
    stripped = {k: v for k, v in doc.items() if k != "portable_payload_sha256"}
    recomputed = cs.canonical_sha256(stripped)
    if recorded != recomputed:
        raise ValueError(
            f"{label} portable_payload_sha256 integrity mismatch: "
            f"recorded={recorded[:16]} != recomputed={recomputed[:16]}"
        )
    return recorded


def verify_upstream_freshness(
    *,
    openislet_root: Path,
    stage1_path: Path,
    stage4_path: Path,
    stage5_path: Path,
    stage6_path: Path,
) -> Dict[str, Any]:
    """Dynamically verify Stage 1, 4, 5, and 6 artifacts against live public-bundle OpenIslet digests.

    Fails closed (raises RuntimeError/ValueError) if:
      - any upstream artifact's portable_payload_sha256 is tampered with,
      - ANY public-bundle Stage 1 inspected_file_sha256 or registry source pin differs from live disk,
      - ANY Stage 5 inspected OpenIslet script differs from live disk,
      - Stage 1 `public_reproducible_stage1_payload_sha256`, Stage 4 `public_projection_sha256`,
        Stage 5 `portable_payload_sha256`, or Stage 6 `public_portable_payload_sha256` is missing,
        malformed, or disagrees with independent recomputation (ASTRA-R03-02), or
      - cross-stage Stage 1 / registry pins disagree across Stages 1, 4, and 6.

    Checks public-bundle freshness strictly across `public_allowlist` so Stage 7 replays
    bit-for-bit identically on a standalone 1,036-file public mirror without requiring excluded
    private files (`CLAUDE.md`, `docs/PROJECT-DECISIONS-LOG.md`, rankings) (ASTRA-R03-01).
    """
    if not openislet_root.is_dir():
        raise FileNotFoundError("OpenIslet science repository root does not exist")

    s1, s1_file_sha = _read_json_strict(stage1_path)
    s4, s4_file_sha = _read_json_strict(stage4_path)
    s5, s5_file_sha = _read_json_strict(stage5_path)
    s6, s6_file_sha = _read_json_strict(stage6_path)

    s1_portable_sha = _verify_portable_sha256(s1, "stage1_reconciliation_snapshot.json")
    s4_portable_sha = _verify_portable_sha256(s4, "stage4_evidence_ledger.json")
    s5_portable_sha = _verify_portable_sha256(s5, "stage5_transport_verification.json")
    s6_portable_sha = _verify_portable_sha256(s6, "stage6_retrospective_cases.json")

    public_allowlist = cs.load_public_bundle_allowlist(openislet_root)
    manifest_live_sha = _sha256_file(openislet_root / "manifest.json")

    # 1. Dynamic freshness check of EVERY public-bundle Stage 1 inspected_file_sha256 against live disk
    #    (skipping non-allowlist private workspace files; whole-workspace freshness stays inside Stage 1).
    inspected_map = s1.get("inspected_file_sha256")
    if not isinstance(inspected_map, Mapping) or len(inspected_map) == 0:
        raise ValueError("Stage 1 snapshot missing non-empty inspected_file_sha256 mapping")

    public_inspected_paths = [rel for rel in sorted(inspected_map.keys()) if rel in public_allowlist]
    if len(public_inspected_paths) == 0:
        raise ValueError("Stage 1 snapshot has zero public-allowlist inspected_file_sha256 entries")

    stale_files: List[Dict[str, str]] = []
    for rel_path in public_inspected_paths:
        expected_sha = inspected_map[rel_path]
        live_path = openislet_root / rel_path
        if not live_path.is_file():
            stale_files.append(
                {
                    "path": rel_path,
                    "reason": "MISSING_ON_LIVE_DISK",
                    "expected_sha256": str(expected_sha),
                }
            )
            continue
        actual_sha = _sha256_file(live_path)
        if actual_sha != expected_sha:
            stale_files.append(
                {
                    "path": rel_path,
                    "reason": "SHA256_DRIFT_VS_LIVE_DISK",
                    "expected_sha256": str(expected_sha),
                    "live_sha256": actual_sha,
                }
            )

    if stale_files:
        drift_paths = ", ".join(item["path"] for item in stale_files[:5])
        raise RuntimeError(
            f"STALE_STAGE1_SNAPSHOT: {len(stale_files)} live public OpenIslet source file(s) "
            f"differ from stage1_reconciliation_snapshot.json ({drift_paths}). "
            f"Re-run Stage 1..6 before building Stage 7."
        )

    # 2. Verify live registry file & all 13 registry source_sha256 pins against live disk.
    reg_pins = s1.get("registry_and_source_pins")
    if not isinstance(reg_pins, Mapping):
        raise ValueError("Stage 1 snapshot missing registry_and_source_pins")
    reg_rel = str(reg_pins.get("registry_path") or "data/protocols/blueprint_spec_registry.json")
    reg_expected_sha = str(reg_pins.get("registry_disk_sha256") or "")
    reg_live_path = openislet_root / reg_rel
    if not reg_live_path.is_file():
        raise RuntimeError(f"Live registry file missing: {reg_rel}")
    reg_live_sha = _sha256_file(reg_live_path)
    if reg_live_sha != reg_expected_sha:
        raise RuntimeError(
            f"STALE_REGISTRY_SHA256: live {reg_rel} ({reg_live_sha[:16]}) != "
            f"Stage 1 ({reg_expected_sha[:16]})"
        )

    pin_verifications = reg_pins.get("source_pin_verifications")
    if not isinstance(pin_verifications, list) or len(pin_verifications) != 13:
        raise ValueError("Stage 1 snapshot expected 13 registry source_pin_verifications")
    for pin in pin_verifications:
        p_rel = str(pin["path"])
        p_exp = str(pin["registry_expected_sha256"])
        p_live = openislet_root / p_rel
        if not p_live.is_file() or _sha256_file(p_live) != p_exp:
            raise RuntimeError(f"STALE_REGISTRY_SOURCE_PIN: {p_rel} drifted vs live disk")

    # 2b. Verify all 14 construct FASTA files tracked by Stage 1 against live disk.
    fasta_map = s1.get("product_to_fasta_and_sequence_map")
    if not isinstance(fasta_map, Mapping) or not isinstance(fasta_map.get("fasta_files"), list):
        raise ValueError("Stage 1 snapshot missing product_to_fasta_and_sequence_map.fasta_files")
    fasta_files = fasta_map["fasta_files"]
    for f_entry in fasta_files:
        f_rel = str(f_entry["path"])
        f_exp = str(f_entry["sha256"])
        f_live = openislet_root / f_rel
        if not f_live.is_file() or _sha256_file(f_live) != f_exp:
            raise RuntimeError(f"STALE_STAGE1_FASTA_PIN: {f_rel} drifted or missing vs live disk")

    # 3. Verify Stage 5 inspected OpenIslet scripts against live disk.
    s5_scripts = s5.get("inspected_openislet_scripts_sha256")
    if not isinstance(s5_scripts, Mapping) or len(s5_scripts) == 0:
        raise ValueError("Stage 5 verification missing inspected_openislet_scripts_sha256")
    for rel_script, expected_sha in sorted(s5_scripts.items()):
        live_script = openislet_root / rel_script
        if not live_script.is_file() or _sha256_file(live_script) != expected_sha:
            raise RuntimeError(f"STALE_STAGE5_SCRIPT_PIN: {rel_script} drifted vs live disk")

    # 4. Cross-stage pin linkage consistency AND independent recomputation of EVERY upstream
    #    public digest before publishing (ASTRA-R02-02 & ASTRA-R03-02).
    s1_public_reproducible_sha = r1.compute_public_reproducible_stage1_payload_sha256(s1, public_allowlist)
    s1_pub_recorded = s1.get("public_reproducible_stage1_payload_sha256")
    if not isinstance(s1_pub_recorded, str) or not re.fullmatch(r"[0-9a-f]{64}", s1_pub_recorded):
        raise ValueError("STAGE1_MISSING_OR_MALFORMED_PUBLIC_REPRODUCIBLE_SHA")
    if s1_pub_recorded != s1_public_reproducible_sha:
        raise ValueError(
            f"STAGE1_PUBLIC_REPRODUCIBLE_SHA_MISMATCH: "
            f"recorded={s1_pub_recorded[:16]} != recomputed={s1_public_reproducible_sha[:16]}"
        )

    if s4.get("stage1_snapshot_portable_sha256") is not None and s4.get("stage1_snapshot_portable_sha256") != s1_portable_sha:
        raise RuntimeError("STAGE4_STAGE1_PORTABLE_SHA_MISMATCH")
    if s4.get("stage1_snapshot_file_sha256") is not None and s4.get("stage1_snapshot_file_sha256") != s1_file_sha:
        raise RuntimeError("STAGE4_STAGE1_FILE_SHA_MISMATCH")
    if (
        s4.get("stage1_public_reproducible_payload_sha256") is not None
        and s4.get("stage1_public_reproducible_payload_sha256") != s1_public_reproducible_sha
    ):
        raise RuntimeError("STAGE4_STAGE1_PUBLIC_SHA_MISMATCH")
    if s4.get("registry_sha256") != reg_expected_sha:
        raise RuntimeError("STAGE4_REGISTRY_SHA_MISMATCH")

    # Verify Stage 6 public bundle pin (always required) and optional internal Stage 1 pin
    s6_pub_bundle_pin = s6.get("public_bundle_pin")
    if not isinstance(s6_pub_bundle_pin, Mapping):
        raise ValueError("Stage 6 artifact missing public_bundle_pin")
    if s6_pub_bundle_pin.get("registry_disk_sha256") != reg_expected_sha:
        raise RuntimeError("STAGE6_PUBLIC_REGISTRY_SHA_MISMATCH")
    if s6_pub_bundle_pin.get("manifest_sha256") != manifest_live_sha:
        raise RuntimeError("STAGE6_PUBLIC_MANIFEST_SHA_MISMATCH")

    s6_pin = s6.get("stage1_snapshot_pin")
    if s6_pin is not None:
        if not isinstance(s6_pin, Mapping):
            raise ValueError("Stage 6 stage1_snapshot_pin must be a mapping or null")
        if s6_pin.get("portable_payload_sha256") != s1_portable_sha:
            raise RuntimeError("STAGE6_STAGE1_PORTABLE_SHA_MISMATCH")
        if (
            s6_pin.get("public_reproducible_stage1_payload_sha256") is not None
            and s6_pin.get("public_reproducible_stage1_payload_sha256") != s1_public_reproducible_sha
        ):
            raise RuntimeError("STAGE6_STAGE1_PUBLIC_SHA_MISMATCH")
        if s6_pin.get("registry_disk_sha256") != reg_expected_sha:
            raise RuntimeError("STAGE6_REGISTRY_SHA_MISMATCH")

    # Independently recompute Stage 4 public_projection_sha256 and require exact match (ASTRA-R03-02).
    s4_pub_claims = [
        rec
        for rec in (s4.get("claim_records") or [])
        if isinstance(rec, Mapping)
        and not (
            (rec.get("publication_permission") or {}).get("permitted") is False
            and (rec.get("provenance") or {}).get("rights_status") == "private_local_only"
        )
    ]
    s4_public_claims_sha = cs.canonical_sha256(s4_pub_claims)
    s4_public_proj_recorded = s4.get("public_projection_sha256")
    if not isinstance(s4_public_proj_recorded, str) or not re.fullmatch(r"[0-9a-f]{64}", s4_public_proj_recorded):
        raise ValueError("STAGE4_MISSING_OR_MALFORMED_PUBLIC_PROJECTION_SHA256")
    s4_recomp_proj = cs.build_public_projection(
        release_generation=str(s4.get("release_generation") or ""),
        registry_sha256=str(s4.get("registry_sha256") or ""),
        records=list(s4.get("claim_records") or []),
        require_evidence_payload=True,
        public_allowlist=public_allowlist,
    )
    s4_public_proj_sha = str(s4_recomp_proj["projection_sha256"])
    if s4_public_proj_recorded != s4_public_proj_sha:
        raise ValueError(
            f"STAGE4_PUBLIC_PROJECTION_SHA_MISMATCH: "
            f"recorded={s4_public_proj_recorded[:16]} != recomputed={s4_public_proj_sha[:16]}"
        )

    # Independently recompute Stage 6 public_portable_payload_sha256 and require exact match (NO fallback!).
    s6_pub_recorded = s6.get("public_portable_payload_sha256")
    if not isinstance(s6_pub_recorded, str) or not re.fullmatch(r"[0-9a-f]{64}", s6_pub_recorded):
        raise ValueError("STAGE6_MISSING_OR_MALFORMED_PUBLIC_PORTABLE_SHA256")
    s6_public_sha = s6mod.canonical_public_payload_sha256(s6)
    if s6_pub_recorded != s6_public_sha:
        raise ValueError(
            f"STAGE6_PUBLIC_PORTABLE_SHA_MISMATCH: "
            f"recorded={s6_pub_recorded[:16]} != recomputed={s6_public_sha[:16]}"
        )

    # 5. Read live odds_snapshot strictly read-only for before/after invariance proof.
    reg_live_doc, _ = _read_json_strict(reg_live_path)
    odds_snapshot = reg_live_doc.get("odds_snapshot")
    if not isinstance(odds_snapshot, Mapping):
        raise ValueError("Live blueprint_spec_registry.json missing odds_snapshot")

    return {
        "stage1": s1,
        "stage4": s4,
        "stage5": s5,
        "stage6": s6,
        "registry_live_doc": reg_live_doc,
        "odds_payload_before": json.loads(json.dumps(odds_snapshot)),
        "internal_private_hashes_excluded_from_public": {
            "stage1_file_sha256": s1_file_sha,
            "stage1_portable_sha256": s1_portable_sha,
            "stage4_file_sha256": s4_file_sha,
            "stage4_portable_sha256": s4_portable_sha,
        },
        "pins": {
            "public_reproducible_stage1_payload_sha256": s1_public_reproducible_sha,
            "stage1_public_source_files_verified": len(public_inspected_paths),
            "stage1_live_fasta_files_verified": len(fasta_files),
            "stage1_live_source_drift_count": 0,
            "registry_disk_sha256": reg_expected_sha,
            "registry_source_pins_verified": len(pin_verifications),
            "stage4_public_projection_sha256": s4_public_proj_sha,
            "stage4_public_claims_sha256": s4_public_claims_sha,
            "stage5_portable_sha256": s5_portable_sha,
            "stage5_live_scripts_verified": len(s5_scripts),
            "stage6_public_portable_payload_sha256": s6_public_sha,
        },
    }


def _claim_has_open_concern(rec: Mapping[str, Any]) -> bool:
    """Match checks_schema_v1.build_public_projection open_concerns predicate exactly."""
    open_adv = [
        item for item in (rec.get("open_adverse_findings") or []) if item.get("status") == "OPEN"
    ]
    return (rec["state"]["finding"] in cs.ADVERSE_OR_OPEN_FINDINGS) or (len(open_adv) > 0)


def _is_clean_favourable_claim(rec: Mapping[str, Any]) -> bool:
    """True only when a claim is explicitly applicable, favourable, completed, current,
    and carries zero OPEN adverse findings (ASTRA-R02-06)."""
    st = rec["state"]
    return (
        st["applicability"] in cs.APPLICABLE_STATES
        and st["finding"] in cs.FAVOURABLE_FINDINGS
        and st["execution"] == "completed"
        and st["freshness"] == "current"
        and not _claim_has_open_concern(rec)
    )


_FRACTION_STRING_RE = re.compile(
    r"^\s*(\d+)\s*/\s*(\d+)(?:\s*\(\s*([0-9]+(?:\.[0-9]+)?)\s*%\s*\))?\s*$"
)


def _parse_and_validate_fraction_string(raw: Any, field_label: str) -> Tuple[int, int, Optional[float]]:
    if not isinstance(raw, str):
        raise ValueError(f"STAGE6_INVALID_FRACTION_TYPE: {field_label} must be a string, got {raw!r}")
    m = _FRACTION_STRING_RE.match(raw)
    if not m:
        raise ValueError(f"STAGE6_MALFORMED_FRACTION: {field_label}={raw!r} is not a valid 'num/den' fraction")
    num = int(m.group(1))
    den = int(m.group(2))
    pct = float(m.group(3)) if m.group(3) is not None else None
    if den <= 0:
        raise ValueError(f"STAGE6_ZERO_DENOMINATOR: {field_label}={raw!r} has non-positive denominator")
    if num > den:
        raise ValueError(f"STAGE6_FRACTION_OVERFLOW: {field_label}={raw!r} has numerator {num} > denominator {den}")
    if pct is not None:
        expected_pct = 100.0 * float(num) / float(den)
        if abs(pct - expected_pct) > 0.15:
            raise ValueError(
                f"STAGE6_FRACTION_PCT_MISMATCH: {field_label}={raw!r} percentage {pct}% disagrees with {num}/{den} ({expected_pct:.2f}%)"
            )
    return num, den, pct


def _extract_subject_str_field(subject: Mapping[str, Any], key: str) -> Optional[str]:
    val = subject.get(key)
    if isinstance(val, Mapping):
        if val.get("state") == "present" and isinstance(val.get("value"), str):
            return val["value"].strip()
        return None
    if isinstance(val, str) and val.strip():
        return val.strip()
    return None


MANDATORY_STAGE5_VERIFICATION_CHECKS: Tuple[str, ...] = s5mod.MANDATORY_STAGE5_VERIFICATION_CHECKS

REQUIRED_STAGE6_WORKED_CASE_IDS: Tuple[str, ...] = (
    "CASE-01-BETAO2-BETAAIR-NCT02064309",
    "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511",
    "CASE-03-VERTEX-VX264-NCT05791201",
)


def validate_stage5_transport_consistency(
    stage5_doc: Mapping[str, Any],
    *,
    openislet_root: Optional[Path] = None,
) -> None:
    """Delegate directly to the single authoritative Stage-5 receipt validator (ASTRA-R04-01),
    and when `openislet_root` is supplied, replay the fast (<5 ms) live 240-step cap probe
    against `verify_iip0056_route4_omentum_and_exvivo_rest.py` so conflicting step-limit accounts
    cannot pass Stage-7 compilation (ASTRA-R06-03).
    """
    s5mod.validate_stage5_transport_receipt(stage5_doc)
    if openislet_root is not None:
        live_cap_trig, live_cap_msg = s5mod.verify_live_step_cap_limitation(openislet_root)
        lim = stage5_doc.get("openislet_solver_limitations_observed") or {}
        if lim.get("hardcoded_240_step_cap_triggered_at_dt_0p5s") is not live_cap_trig:
            raise ValueError(
                "STAGE5_LIVE_STEP_CAP_MISMATCH: imported hardcoded_240_step_cap_triggered_at_dt_0p5s="
                f"{lim.get('hardcoded_240_step_cap_triggered_at_dt_0p5s')!r} != live={live_cap_trig!r}"
            )
        if str(lim.get("step_cap_error_message") or "") != live_cap_msg:
            raise ValueError(
                "STAGE5_LIVE_STEP_CAP_MESSAGE_MISMATCH: imported step_cap_error_message disagrees with live solver."
            )
        s5_vd = ((stage5_doc.get("stage5_conditional_model_claim_record") or {}).get("evidence_payload") or {}).get(
            "valid_domain"
        ) or {}
        if s5_vd.get("openislet_solver_step_cap_limitation") != s5mod.format_step_cap_limitation_note(live_cap_trig):
            raise ValueError(
                "STAGE5_LIVE_STEP_CAP_DISCLOSURE_MISMATCH: claim valid_domain step-cap note disagrees with live solver."
            )


def _strict_metric_equal(actual: Any, expected: Any) -> bool:
    """Strict type-safe equality (never equating bool with int, 1e-9 tolerance for floats)."""
    if isinstance(expected, bool) or isinstance(actual, bool):
        return type(actual) is bool and type(expected) is bool and actual is expected
    if isinstance(expected, int) and isinstance(actual, int):
        return actual == expected
    if isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
        return math.isfinite(float(actual)) and abs(float(actual) - float(expected)) <= 1e-9
    if isinstance(expected, list) and isinstance(actual, list):
        return len(actual) == len(expected) and all(_strict_metric_equal(a, b) for a, b in zip(actual, expected))
    return type(actual) is type(expected) and actual == expected


def _derive_expected_stage6_case_facts(
    wc: Mapping[str, Any],
    *,
    stage6_doc: Mapping[str, Any],
    recomp_adj: Mapping[str, Any],
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Derive ONE authoritative, typed, source-bound expected fact map for a Stage-6 worked case
    (ASTRA-R03-03).

    Returns `(expected_observed_metrics, expected_consumed_fields_subset)` so EVERY single key in
    `claim_record.evidence_payload.observed_metrics` AND every duplicated count/percentage/unit/
    exposure/linkage/missingness/fraction field in `consumed_fields` and worked-case sections is
    reconciled with zero omissions!
    """
    case_id = str(wc["case_id"])
    canonical_cohort = str(wc.get("linked_cohort_id") or "").strip()
    cohort_resolution = str(wc.get("cohort_id_resolution") or "").strip()
    if not cohort_resolution:
        raise ValueError(f"STAGE6_MISSING_COHORT_ID_RESOLUTION ({case_id})")

    prior_exp = wc.get("prior_repo_exposure")
    if not isinstance(prior_exp, Mapping):
        raise ValueError(f"STAGE6_MISSING_PRIOR_REPO_EXPOSURE ({case_id})")
    exposed_flag = prior_exp.get("exposed_in_repo")
    if not isinstance(exposed_flag, bool):
        raise ValueError(f"STAGE6_NON_BOOL_EXPOSED_IN_REPO ({case_id})")
    pub_matches = prior_exp.get("public_bundle_matching_files")
    if not isinstance(pub_matches, list) or not all(isinstance(p, str) and p.strip() for p in pub_matches):
        raise ValueError(f"STAGE6_INVALID_PUBLIC_MATCHING_FILES ({case_id})")
    pub_hits = prior_exp.get("public_bundle_scan_file_hits")
    if not cs._is_strict_int(pub_hits) or pub_hits != len(pub_matches):
        raise ValueError(
            f"STAGE6_PUBLIC_EXPOSURE_HITS_COUNT_MISMATCH ({case_id}): "
            f"public_bundle_scan_file_hits={pub_hits!r} != len(public_bundle_matching_files)={len(pub_matches)}"
        )
    if exposed_flag and pub_hits <= 0:
        raise ValueError(f"STAGE6_EXPOSED_WITH_ZERO_PUBLIC_HITS ({case_id})")
    if exposed_flag and (wc.get("adjudication_input") or {}).get("used_in_rule_or_model_development") is not True:
        raise ValueError(f"STAGE6_EXPOSED_CASE_ADJUDICATION_INPUT_MISMATCH ({case_id})")

    pub_pin = stage6_doc.get("public_bundle_pin") if isinstance(stage6_doc.get("public_bundle_pin"), Mapping) else {}
    allowlist_file_count = prior_exp.get("public_bundle_allowlist_file_count")
    scannable_files_checked = prior_exp.get("public_bundle_scannable_files_checked")
    if not cs._is_strict_int(allowlist_file_count) or allowlist_file_count <= 0:
        raise ValueError(f"STAGE6_INVALID_ALLOWLIST_FILE_COUNT ({case_id}): {allowlist_file_count!r}")
    if not cs._is_strict_int(scannable_files_checked) or scannable_files_checked <= 0 or scannable_files_checked > allowlist_file_count:
        raise ValueError(
            f"STAGE6_INVALID_SCANNABLE_FILES_CHECKED ({case_id}): {scannable_files_checked!r} vs allowlist={allowlist_file_count!r}"
        )
    if pub_hits > scannable_files_checked:
        raise ValueError(
            f"STAGE6_EXPOSURE_HITS_EXCEED_SCANNABLE_DENOM ({case_id}): {pub_hits}>{scannable_files_checked}"
        )
    if pub_pin.get("public_allowlist_file_count") != allowlist_file_count:
        raise ValueError(
            f"STAGE6_ALLOWLIST_COUNT_VS_PIN_MISMATCH ({case_id}): case={allowlist_file_count} != pin={pub_pin.get('public_allowlist_file_count')!r}"
        )
    if pub_pin.get("public_exposure_scan_universe_files") != scannable_files_checked:
        raise ValueError(
            f"STAGE6_SCANNABLE_COUNT_VS_PIN_MISMATCH ({case_id}): case={scannable_files_checked} != pin={pub_pin.get('public_exposure_scan_universe_files')!r}"
        )
    scan_summary = stage6_doc.get("public_exposure_scan_summary")
    if isinstance(scan_summary, Mapping):
        if scan_summary.get("public_allowlist_file_count") != allowlist_file_count:
            raise ValueError(f"STAGE6_ALLOWLIST_COUNT_VS_SUMMARY_MISMATCH ({case_id})")
        if scan_summary.get("scannable_text_files_checked") != scannable_files_checked:
            raise ValueError(f"STAGE6_SCANNABLE_COUNT_VS_SUMMARY_MISMATCH ({case_id})")
    scan_hits_map = (
        scan_summary.get("worked_case_public_file_hits")
        if isinstance(scan_summary, Mapping) and isinstance(scan_summary.get("worked_case_public_file_hits"), Mapping)
        else {}
    )
    cand_key_map = {
        "CASE-01-BETAO2-BETAAIR-NCT02064309": "betaAir",
        "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511": "PEC_Direct",
        "CASE-03-VERTEX-VX264-NCT05791201": "VX_264",
    }
    cand_key = cand_key_map.get(case_id)
    if cand_key is not None and scan_hits_map.get(cand_key) != pub_hits:
        raise ValueError(
            f"STAGE6_SCAN_SUMMARY_HITS_MISMATCH ({case_id}): "
            f"summary[{cand_key!r}]={scan_hits_map.get(cand_key)!r} != case={pub_hits}"
        )

    misses = wc.get("original_misses")
    if not isinstance(misses, list):
        raise ValueError(f"STAGE6_INVALID_ORIGINAL_MISSES ({case_id})")

    base_obs: Dict[str, Any] = {
        "case_id": case_id,
        "canonical_cohort_id": canonical_cohort,
        "cohort_id_resolution": cohort_resolution,
        "adjudication_classification": recomp_adj["classification"],
        "all_adjudication_classifications": list(recomp_adj["all_classifications"]),
        "independent_win_permitted": recomp_adj["independent_win_permitted"],
        "quantitative_replay_eligible": recomp_adj["eligible_for_out_of_sample_scoring"],
        "original_misses_count": len(misses),
        "prior_repo_exposed": exposed_flag,
        "public_bundle_scan_file_hits": pub_hits,
    }
    base_cf: Dict[str, Any] = {
        "canonical_cohort_id": canonical_cohort,
        "cohort_id_resolution": cohort_resolution,
        "independent_win_permitted": recomp_adj["independent_win_permitted"],
        "quantitative_replay_eligible": recomp_adj["eligible_for_out_of_sample_scoring"],
        "prior_repo_exposed": exposed_flag,
        "public_bundle_scan_file_hits": pub_hits,
        "public_bundle_scannable_files_checked": scannable_files_checked,
        "public_bundle_allowlist_file_count": allowlist_file_count,
    }

    if case_id == "CASE-01-BETAO2-BETAAIR-NCT02064309":
        sep = wc.get("separated_endpoints")
        if not isinstance(sep, Mapping):
            raise ValueError(f"STAGE6_MISSING_SEPARATED_ENDPOINTS ({case_id})")
        clin = sep.get("clinical_plasma_c_peptide") or {}
        exv = sep.get("ex_vivo_intact_device_vs_slab_perifusion") or {}
        hist = sep.get("explanted_slab_histology_and_survival") or {}
        ludwig = hist.get("separate_ludwig_2013_reference") or {}

        cohort_n = clin.get("cohort_n_patients")
        devices_n = clin.get("implanted_devices_total")
        load_ratio = exv.get("intact_device_vs_slab_load_ratio")
        fbr_n = hist.get("participants_fbr_count")
        amyloid_n = hist.get("participants_amyloid_count")
        slab_glc_n = exv.get("participants_slab_glucose_responsive_count")
        slab_gpais_n = exv.get("participants_slab_gpais_responsive_count")
        part_unit = clin.get("participants_denominator_unit") or "human_participant"
        narr_win = clin.get("narrative_c_peptide_window_short")
        fig2a_win = clin.get("figure2a_legend_c_peptide_window_short")
        in_situ_win = hist.get("carlsson_2018_in_situ_window_short")
        ludwig_pmid = str(ludwig.get("pmid") or "").strip()

        for nm, iv in (
            ("cohort_n_patients", cohort_n),
            ("implanted_devices_total", devices_n),
            ("intact_device_vs_slab_load_ratio", load_ratio),
            ("participants_fbr_count", fbr_n),
            ("participants_amyloid_count", amyloid_n),
            ("participants_slab_glucose_responsive_count", slab_glc_n),
            ("participants_slab_gpais_responsive_count", slab_gpais_n),
        ):
            if not cs._is_strict_int(iv) or iv < 0:
                raise ValueError(f"STAGE6_INVALID_CASE1_INT_FACT ({nm}={iv!r})")
        if cohort_n <= 0 or devices_n <= 0:
            raise ValueError("STAGE6_INVALID_CASE1_POSITIVE_DENOMINATOR")
        for nm, iv in (
            ("participants_fbr_count", fbr_n),
            ("participants_amyloid_count", amyloid_n),
            ("participants_slab_glucose_responsive_count", slab_glc_n),
            ("participants_slab_gpais_responsive_count", slab_gpais_n),
        ):
            if iv > cohort_n:
                raise ValueError(f"STAGE6_CASE1_COUNT_EXCEEDS_COHORT ({nm}={iv}>{cohort_n})")
        for nm, sv in (
            ("participants_denominator_unit", part_unit),
            ("narrative_c_peptide_window_short", narr_win),
            ("figure2a_legend_c_peptide_window_short", fig2a_win),
            ("carlsson_2018_in_situ_window_short", in_situ_win),
            ("separate_ludwig_2013_reference.pmid", ludwig_pmid),
        ):
            if not isinstance(sv, str) or not sv.strip():
                raise ValueError(f"STAGE6_MISSING_CASE1_STR_FACT ({nm})")
        # Cross-verify narrative/legend windows & primary PMID against source_records & claim_statement (ASTRA-R05-02)
        src_recs_c1 = wc.get("source_records") or []
        if not isinstance(src_recs_c1, list) or len(src_recs_c1) != 1 or not isinstance(src_recs_c1[0], Mapping):
            raise ValueError("STAGE6_CASE1_INVALID_SOURCE_RECORDS")
        src_pmid_c1 = str(src_recs_c1[0].get("pmid") or "").strip()
        if not src_pmid_c1 or not src_pmid_c1.isdigit():
            raise ValueError(f"STAGE6_CASE1_INVALID_SOURCE_PMID: {src_pmid_c1!r}")
        if str(src_recs_c1[0].get("source_id") or "").strip() != f"PMID:{src_pmid_c1}":
            raise ValueError("STAGE6_CASE1_SOURCE_ID_VS_PMID_MISMATCH")
        if str(src_recs_c1[0].get("nct_id") or "").strip() != canonical_cohort:
            raise ValueError("STAGE6_CASE1_SOURCE_NCT_MISMATCH")
        cr_c1 = wc.get("claim_record") if isinstance(wc.get("claim_record"), Mapping) else {}
        stmt_c1 = str(cr_c1.get("claim_statement") or "")
        if f"PMID:{src_pmid_c1}" not in stmt_c1:
            raise ValueError("STAGE6_CASE1_PMID_MISSING_IN_CLAIM_STATEMENT")
        if narr_win not in str((clin.get("narrative_detectability_window") or {}).get("reported_duration") or ""):
            raise ValueError("STAGE6_CASE1_NARRATIVE_WINDOW_CONFLICT")
        if narr_win not in stmt_c1:
            raise ValueError("STAGE6_CASE1_NARRATIVE_WINDOW_MISSING_IN_CLAIM_STATEMENT")
        if "8 weeks" not in str((clin.get("figure_legend_fasting_detectability_window") or {}).get("reported_duration") or ""):
            raise ValueError("STAGE6_CASE1_FIG2A_WINDOW_CONFLICT")
        if not fig2a_win.endswith(" fasting"):
            raise ValueError(f"STAGE6_CASE1_FIG2A_SHORT_WINDOW_INVALID: {fig2a_win!r}")
        fig2a_cf_win = fig2a_win[: -len(" fasting")]
        if fig2a_cf_win not in str((clin.get("figure_legend_fasting_detectability_window") or {}).get("reported_duration") or ""):
            raise ValueError("STAGE6_CASE1_FIG2A_CF_WINDOW_CONFLICT")
        if fig2a_cf_win not in stmt_c1:
            raise ValueError("STAGE6_CASE1_FIG2A_WINDOW_MISSING_IN_CLAIM_STATEMENT")
        if "3-6 months" not in str(hist.get("carlsson_2018_in_situ_duration_reported") or ""):
            raise ValueError("STAGE6_CASE1_IN_SITU_WINDOW_CONFLICT")
        narr_cf_win = f"{narr_win} (published PMC6055594 §3.2; CEG R1_0112:O10 redacted summary pointer)"

        exp_obs = {
            **base_obs,
            "participants_total_n": cohort_n,
            "participants_denominator_unit": part_unit,
            "implanted_devices_total": devices_n,
            "intact_device_vs_slab_load_ratio": load_ratio,
            "participants_fbr_count": fbr_n,
            "participants_fbr_fraction": f"{fbr_n}/{cohort_n}",
            "participants_amyloid_count": amyloid_n,
            "participants_amyloid_fraction": f"{amyloid_n}/{cohort_n}",
            "participants_slab_glucose_responsive_count": slab_glc_n,
            "participants_slab_glucose_responsive_fraction": f"{slab_glc_n}/{cohort_n}",
            "participants_slab_gpais_responsive_count": slab_gpais_n,
            "participants_slab_gpais_responsive_fraction": f"{slab_gpais_n}/{cohort_n}",
            "carlsson_2018_in_situ_window": in_situ_win,
            "narrative_c_peptide_window": narr_win,
            "figure2a_legend_c_peptide_window": fig2a_win,
            "separate_ludwig_2013_10mo_pmid": ludwig_pmid,
        }
        exp_cf = {
            **base_cf,
            "pmid": src_pmid_c1,
            "nct_id": canonical_cohort,
            "cohort_n_patients": cohort_n,
            "participants_total_n": cohort_n,
            "participants_denominator_unit": part_unit,
            "implanted_devices_total": devices_n,
            "intact_device_vs_slab_load_ratio": load_ratio,
            "participants_fbr_count": fbr_n,
            "participants_fbr_fraction": f"{fbr_n}/{cohort_n}",
            "participants_amyloid_count": amyloid_n,
            "participants_amyloid_fraction": f"{amyloid_n}/{cohort_n}",
            "participants_slab_glucose_responsive_count": slab_glc_n,
            "participants_slab_glucose_responsive_fraction": f"{slab_glc_n}/{cohort_n}",
            "participants_slab_gpais_responsive_count": slab_gpais_n,
            "participants_slab_gpais_responsive_fraction": f"{slab_gpais_n}/{cohort_n}",
            "narrative_c_peptide_window": narr_cf_win,
            "figure2a_legend_fasting_c_peptide_window": fig2a_cf_win,
            "in_situ_explant_window_carlsson_2018": in_situ_win,
        }
        return exp_obs, exp_cf

    if case_id == "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511":
        dd = wc.get("denominator_discipline")
        ocl = wc.get("overlapping_cohort_linkage")
        if not isinstance(dd, Mapping) or not isinstance(ocl, Mapping):
            raise ValueError(f"STAGE6_MISSING_CASE2_BLOCKS ({case_id})")
        cpep = dd.get("participant_meal_stimulated_c_peptide") or {}
        sent = dd.get("participant_any_sentinel_histology") or {}
        expl = dd.get("explanted_unit_histology") or {}

        cohort_n = cpep.get("cohort_n")
        sent_cohort_n = sent.get("cohort_n")
        resp_n = cpep.get("responders_n")
        non_resp_n = cpep.get("non_responders_n")
        resp_pct = cpep.get("percentage_reported")
        sent_n = sent.get("responders_n")
        sent_pct = sent.get("percentage_computed")
        expl_pct = expl.get("percentage_reported")
        part_unit = cpep.get("unit_of_analysis")
        expl_unit = expl.get("unit_of_analysis")
        overlap_ver = wc.get("participant_level_overlap_verified")

        if not cs._is_strict_int(cohort_n) or cohort_n <= 0 or sent_cohort_n != cohort_n:
            raise ValueError(f"STAGE6_CASE2_COHORT_N_CONFLICT: cpep={cohort_n!r}, sent={sent_cohort_n!r}")
        if not cs._is_strict_int(resp_n) or resp_n < 0 or resp_n > cohort_n:
            raise ValueError(f"STAGE6_CASE2_INVALID_RESPONDER_N: {resp_n!r}/{cohort_n!r}")
        if not cs._is_strict_int(non_resp_n) or non_resp_n != (cohort_n - resp_n):
            raise ValueError(f"STAGE6_CASE2_NON_RESPONDER_SUM_CONFLICT: {resp_n}+{non_resp_n}!={cohort_n}")
        if not cs._is_strict_int(sent_n) or sent_n < 0 or sent_n > cohort_n:
            raise ValueError(f"STAGE6_CASE2_INVALID_SENTINEL_N: {sent_n!r}/{cohort_n!r}")
        exp_resp_pct = round(100.0 * float(resp_n) / float(cohort_n), 1)
        if not cs._is_strict_number(resp_pct) or abs(float(resp_pct) - exp_resp_pct) > 0.05:
            raise ValueError(f"STAGE6_CASE2_CPEP_PCT_MISMATCH: {resp_pct!r} != {exp_resp_pct}")
        exp_sent_pct = round(100.0 * float(sent_n) / float(cohort_n), 2)
        if not cs._is_strict_number(sent_pct) or abs(float(sent_pct) - exp_sent_pct) > 0.05:
            raise ValueError(f"STAGE6_CASE2_SENTINEL_PCT_MISMATCH: {sent_pct!r} != {exp_sent_pct}")
        if not cs._is_strict_number(expl_pct) or float(expl_pct) < 0.0 or float(expl_pct) > 100.0:
            raise ValueError(f"STAGE6_CASE2_INVALID_EXPLANTED_PCT: {expl_pct!r}")
        if part_unit != "human_participant" or expl_unit != "explanted_device_unit":
            raise ValueError(f"STAGE6_CASE2_DENOMINATOR_UNIT_CONFLICT: part={part_unit!r}, expl={expl_unit!r}")
        if not isinstance(overlap_ver, bool):
            raise ValueError(f"STAGE6_CASE2_NON_BOOL_OVERLAP: {overlap_ver!r}")
        if ocl.get("participant_level_overlap_verified") is not overlap_ver or ocl.get("patient_level_overlap_reconciled") is not overlap_ver:
            raise ValueError("STAGE6_CASE2_OVERLAP_FLAG_CONFLICT_VS_LINKAGE")
        linked_reports = ocl.get("linked_reports")
        if not isinstance(linked_reports, list) or len(linked_reports) < 2:
            raise ValueError("STAGE6_CASE2_MISSING_LINKED_REPORTS")
        linked_pmids = sorted(str(r.get("pmid") or "").strip() for r in linked_reports if isinstance(r, Mapping))
        if any(not p for p in linked_pmids):
            raise ValueError("STAGE6_CASE2_EMPTY_LINKED_PMID")

        psg = wc.get("product_substitution_guard")
        if not isinstance(psg, Mapping):
            raise ValueError(f"STAGE6_CASE2_MISSING_PRODUCT_GUARD ({case_id})")
        eval_prod_code = str(psg.get("evaluated_product_code") or "").strip()
        sys_is_req = psg.get("systemic_immunosuppression_required")
        if eval_prod_code != "VC-02":
            raise ValueError(f"STAGE6_CASE2_UNEXPECTED_PRODUCT_CODE: {eval_prod_code!r}")
        if type(sys_is_req) is not bool or sys_is_req is not True:
            raise ValueError(f"STAGE6_CASE2_INVALID_IMMUNOSUPPRESSION_FLAG: {sys_is_req!r}")
        if str(psg.get("evaluated_nct_id") or "").strip() != canonical_cohort:
            raise ValueError("STAGE6_CASE2_PRODUCT_GUARD_NCT_MISMATCH")
        cr_c2 = wc.get("claim_record") if isinstance(wc.get("claim_record"), Mapping) else {}
        ctx_c2 = cr_c2.get("context") if isinstance(cr_c2.get("context"), Mapping) else {}
        if eval_prod_code not in str(ctx_c2.get("device_architecture") or ""):
            raise ValueError("STAGE6_CASE2_PRODUCT_CODE_MISSING_IN_CONTEXT")
        if "systemic" not in str(ctx_c2.get("immunosuppression_regimen") or "").lower():
            raise ValueError("STAGE6_CASE2_IMMUNOSUPPRESSION_MISSING_IN_CONTEXT")

        exp_obs = {
            **base_obs,
            "participants_total_n": cohort_n,
            "participants_denominator_unit": part_unit,
            "participants_stimulated_c_peptide_count": resp_n,
            "participants_stimulated_c_peptide_fraction": f"{resp_n}/{cohort_n}",
            "participants_stimulated_c_peptide_pct": float(resp_pct),
            "participants_sentinel_histology_count": sent_n,
            "participants_sentinel_histology_fraction": f"{sent_n}/{cohort_n}",
            "participants_any_sentinel_histology_fraction": f"{sent_n}/{cohort_n}",
            "explanted_units_histology_pct": float(expl_pct),
            "explanted_units_denominator_unit": expl_unit,
            "linked_pmids": linked_pmids,
            "participant_level_overlap_verified": overlap_ver,
        }
        exp_cf = {
            **base_cf,
            "evaluated_product_code": eval_prod_code,
            "systemic_immunosuppression_required": sys_is_req,
            "participant_cohort_n": cohort_n,
            "participants_total_n": cohort_n,
            "participants_denominator_unit": part_unit,
            "participant_c_peptide_responders_n": resp_n,
            "participants_stimulated_c_peptide_count": resp_n,
            "participants_stimulated_c_peptide_fraction": f"{resp_n}/{cohort_n}",
            "participant_c_peptide_responders_pct": float(resp_pct),
            "participant_any_sentinel_histology_n": sent_n,
            "participants_sentinel_histology_count": sent_n,
            "participants_sentinel_histology_fraction": f"{sent_n}/{cohort_n}",
            "explanted_unit_histology_pct": float(expl_pct),
            "explanted_units_denominator_unit": expl_unit,
            "linked_pmids": linked_pmids,
            "participant_level_overlap_verified": overlap_ver,
        }
        return exp_obs, exp_cf

    if case_id == "CASE-03-VERTEX-VX264-NCT05791201":
        df = wc.get("disclosed_facts_only")
        uep = wc.get("undisclosed_engineering_parameters")
        if not isinstance(df, Mapping) or not isinstance(uep, Mapping) or len(uep) == 0:
            raise ValueError(f"STAGE6_MISSING_CASE3_BLOCKS ({case_id})")
        ct = df.get("clinicaltrials_gov_record") or {}
        nct_id = str(ct.get("nct_id") or "").strip()
        reg_status = str(ct.get("overall_status") or "").strip()
        enrolled_n = ct.get("enrolled_n")
        o1_count = ct.get("ceg_o1_posted_numerical_results_count")
        o1_status = str(ct.get("ceg_o1_results_status") or "").strip()
        o1_date = str(ct.get("ceg_registry_snapshot_date") or "").strip()
        sponsor_date = str(df.get("sponsor_announcement_date") or "").strip()
        day90_met = df.get("day90_primary_c_peptide_endpoint_met")
        o2_ep_status = str(df.get("ceg_o2_day90_endpoint_status") or "").strip()
        o2_dir = str(df.get("ceg_o2_direction") or "").strip()
        elig_status = str(wc.get("eligibility_status") or "").strip()
        excl_acct = wc.get("exclusion_accounting")
        fvm_perm = wc.get("fvm_pass_fail_permitted")
        causal_claimed = wc.get("causal_mechanism_claimed")

        if nct_id != canonical_cohort:
            raise ValueError(f"STAGE6_CASE3_NCT_ID_MISMATCH: {nct_id!r} != {canonical_cohort!r}")
        if not reg_status or not re.fullmatch(r"[A-Z][A-Z0-9_]+", reg_status):
            raise ValueError(f"STAGE6_CASE3_INVALID_REGISTRY_STATUS: {reg_status!r}")
        if type(day90_met) is not bool or day90_met is not False:
            raise ValueError(f"STAGE6_CASE3_INVALID_DAY90_ENDPOINT_FLAG: {day90_met!r}")
        if o2_ep_status != "day90_endpoint_not_met_stated" or o2_dir != "unfavorable_or_toxic":
            raise ValueError(
                f"STAGE6_CASE3_CEG_O2_ENDPOINT_CONFLICT: status={o2_ep_status!r}, direction={o2_dir!r}"
            )
        if not cs._is_strict_int(enrolled_n) or enrolled_n <= 0:
            raise ValueError(f"STAGE6_CASE3_INVALID_ENROLLED_N: {enrolled_n!r}")
        if not cs._is_strict_int(o1_count) or o1_count < 0:
            raise ValueError(f"STAGE6_CASE3_INVALID_O1_COUNT: {o1_count!r}")
        if not isinstance(excl_acct, bool) or not isinstance(fvm_perm, bool) or not isinstance(causal_claimed, bool):
            raise ValueError("STAGE6_CASE3_NON_BOOL_SAFETY_FLAGS")
        if causal_claimed is not bool(df.get("mechanistic_cause_established_in_disclosure")):
            raise ValueError("STAGE6_CASE3_CAUSAL_FLAG_CONFLICT")

        undisc_total = len(uep)
        undisc_cnt = sum(1 for p in uep.values() if isinstance(p, Mapping) and p.get("value") is None)
        guessed_cnt = sum(
            1
            for p in uep.values()
            if isinstance(p, Mapping) and (p.get("guessed_value_permitted") is True or p.get("value") is not None)
        )
        if undisc_cnt > 0 and fvm_perm:
            raise ValueError("STAGE6_CASE3_FVM_PERMITTED_WITH_UNDISCLOSED_PARAMS")

        exp_obs = {
            **base_obs,
            "nct_id": nct_id,
            "registry_status": reg_status,
            "day90_primary_c_peptide_endpoint_met": day90_met,
            "eligibility_status": elig_status,
            "exclusion_accounting": excl_acct,
            "participants_total_n": enrolled_n,
            "registry_enrollment_n": enrolled_n,
            "participants_denominator_unit": "human_participant",
            "ceg_o1_posted_numerical_results_count": o1_count,
            "ceg_o1_results_status": o1_status,
            "ceg_registry_snapshot_date": o1_date,
            "sponsor_disclosure_date": sponsor_date,
            "undisclosed_engineering_parameters_count": undisc_cnt,
            "undisclosed_engineering_parameters_total": undisc_total,
            "undisclosed_engineering_parameters_fraction": f"{undisc_cnt}/{undisc_total}",
            "guessed_parameters_count": guessed_cnt,
            "fvm_pass_fail_permitted": fvm_perm,
            "causal_mechanism_claimed": causal_claimed,
        }
        exp_cf = {
            **base_cf,
            "nct_id": nct_id,
            "registry_status": reg_status,
            "day90_primary_c_peptide_endpoint_met": day90_met,
            "participants_total_n": enrolled_n,
            "registry_enrollment_n": enrolled_n,
            "participants_denominator_unit": "human_participant",
            "ceg_o1_posted_results_count": o1_count,
            "ceg_o1_posted_numerical_results_count": o1_count,
            "ceg_o1_results_status": o1_status,
            "ceg_registry_snapshot_date": o1_date,
            "sponsor_disclosure_date": sponsor_date,
            "undisclosed_engineering_parameter_count": undisc_cnt,
            "undisclosed_engineering_parameters_count": undisc_cnt,
            "undisclosed_engineering_parameters_total": undisc_total,
            "undisclosed_engineering_parameters_fraction": f"{undisc_cnt}/{undisc_total}",
            "guessed_parameters_count": guessed_cnt,
        }
        return exp_obs, exp_cf

    raise ValueError(f"STAGE6_UNKNOWN_WORKED_CASE_ID: {case_id!r}")


def _assert_strict_typed_equal(actual: Any, expected: Any, path: str) -> None:
    """Enforce exact closed key-set, exact Python type (distinguishing bool vs int!), and exact value equality."""
    if type(actual) is not type(expected):
        raise ValueError(
            f"STAGE6_ELIGIBILITY_TYPE_MISMATCH ({path}): "
            f"actual={actual!r} ({type(actual).__name__}) != expected={expected!r} ({type(expected).__name__})"
        )
    if isinstance(expected, dict):
        missing = sorted(set(expected.keys()) - set(actual.keys()))
        extra = sorted(set(actual.keys()) - set(expected.keys()))
        if missing or extra:
            raise ValueError(
                f"STAGE6_ELIGIBILITY_KEY_SET_MISMATCH ({path}): missing={missing}, extra={extra}"
            )
        for k in sorted(expected.keys()):
            _assert_strict_typed_equal(actual[k], expected[k], f"{path}.{k}")
        return
    if isinstance(expected, list):
        if len(actual) != len(expected):
            raise ValueError(
                f"STAGE6_ELIGIBILITY_LIST_LEN_MISMATCH ({path}): {len(actual)} != {len(expected)}"
            )
        for idx, (a_item, e_item) in enumerate(zip(actual, expected)):
            _assert_strict_typed_equal(a_item, e_item, f"{path}[{idx}]")
        return
    if actual != expected:
        raise ValueError(
            f"STAGE6_ELIGIBILITY_VALUE_MISMATCH ({path}): actual={actual!r} != expected={expected!r}"
        )


def validate_stage6_case_consistency(stage6_doc: Mapping[str, Any]) -> Dict[str, Any]:
    """Fail-closed Stage-6 worked-case reconciliation before Stage-7 compilation (ASTRA-R02-09, R03-03 & R04-02).

    Enforces exact unique required case rows (zero missing, duplicate, or extra rows), derives ONE
    authoritative typed source-bound fact map per worked case, cross-validates 100% of keys in
    `claim_record.evidence_payload.observed_metrics` and duplicated `consumed_fields`, recomputes
    the COMPLETE typed `eligibility_summary` directly via `build_stage6_retrospective_cases.compute_eligibility_summary`,
    rejects ANY field/type/count/key mismatch, and returns the freshly recomputed `eligibility_summary`
    so Stage 7 derives public tallies exclusively from the recomputed object.
    """
    worked_cases = stage6_doc.get("worked_cases")
    if not isinstance(worked_cases, list) or len(worked_cases) == 0:
        raise ValueError("STAGE6_MISSING_WORKED_CASES")

    elig = stage6_doc.get("eligibility_summary")
    if not isinstance(elig, Mapping):
        raise ValueError("STAGE6_MISSING_ELIGIBILITY_SUMMARY")

    # Enforce exact unique required worked_cases set (zero missing, duplicate, or extra rows!)
    seen_case_ids: List[str] = []
    seen_case_set: Set[str] = set()
    for idx, wc in enumerate(worked_cases):
        if not isinstance(wc, Mapping):
            raise ValueError(f"STAGE6_INVALID_WORKED_CASE at index {idx}")
        cid = str(wc.get("case_id") or "").strip()
        if not cid:
            raise ValueError(f"STAGE6_EMPTY_CASE_ID at index {idx}")
        if cid in seen_case_set:
            raise ValueError(f"STAGE6_DUPLICATE_WORKED_CASE_ID: {cid!r}")
        seen_case_ids.append(cid)
        seen_case_set.add(cid)

    req_case_set = set(REQUIRED_STAGE6_WORKED_CASE_IDS)
    missing_cases = sorted(req_case_set - seen_case_set)
    extra_cases = sorted(seen_case_set - req_case_set)
    if missing_cases or extra_cases or len(worked_cases) != len(REQUIRED_STAGE6_WORKED_CASE_IDS):
        raise ValueError(
            f"STAGE6_WORKED_CASES_INVENTORY_MISMATCH: missing={missing_cases}, extra={extra_cases}, "
            f"observed={seen_case_ids!r}"
        )

    for idx, wc in enumerate(worked_cases):
        case_id = str(wc.get("case_id") or "").strip()
        cr = wc.get("claim_record")
        if not isinstance(cr, Mapping):
            raise ValueError(f"STAGE6_MISSING_CLAIM_RECORD for {case_id}")
        subj = cr.get("subject") if isinstance(cr.get("subject"), Mapping) else {}
        inp = cr.get("inputs") if isinstance(cr.get("inputs"), Mapping) else {}
        cf = inp.get("consumed_fields") if isinstance(inp.get("consumed_fields"), Mapping) else {}
        ep = cr.get("evidence_payload") if isinstance(cr.get("evidence_payload"), Mapping) else {}
        obs = ep.get("observed_metrics") if isinstance(ep.get("observed_metrics"), Mapping) else {}

        # 0. Run Stage-6 domain & fact-coherence self-checks
        coh_chk = s6mod.validate_worked_case_fact_coherence(wc)
        if not coh_chk["valid"]:
            raise ValueError(f"STAGE6_WORKED_CASE_COHERENCE_FAILED ({case_id}): {coh_chk['refusal_reasons']}")
        exp_chk = s6mod.validate_no_prior_exposure_independent_win(wc)
        if not exp_chk["valid"]:
            raise ValueError(f"STAGE6_EXPOSURE_POLICY_FAILED ({case_id}): {exp_chk['refusal_reasons']}")
        if case_id == "CASE-01-BETAO2-BETAAIR-NCT02064309":
            dom_chk = s6mod.validate_beta_air_endpoint_completeness(wc)
            if not dom_chk["valid"]:
                raise ValueError(f"STAGE6_CASE1_DOMAIN_CHECK_FAILED: {dom_chk['refusal_reasons']}")
        elif case_id == "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511":
            dom_chk = s6mod.validate_pec_direct_denominator_and_cohort(wc)
            if not dom_chk["valid"]:
                raise ValueError(f"STAGE6_CASE2_DOMAIN_CHECK_FAILED: {dom_chk['refusal_reasons']}")
        elif case_id == "CASE-03-VERTEX-VX264-NCT05791201":
            dom_chk = s6mod.validate_vx264_missingness_and_no_guessed_fvm(wc)
            if not dom_chk["valid"]:
                raise ValueError(f"STAGE6_CASE3_DOMAIN_CHECK_FAILED: {dom_chk['refusal_reasons']}")

        # 1. Re-run adjudicate_retrospective_evidence_record from adjudication_input and verify exact parity
        adj_in = wc.get("adjudication_input")
        adj_rec = wc.get("adjudication")
        if not isinstance(adj_in, Mapping) or not isinstance(adj_rec, Mapping):
            raise ValueError(f"STAGE6_MISSING_ADJUDICATION for {case_id}")
        recomp_adj = cs.adjudicate_retrospective_evidence_record(adj_in)

        if adj_rec.get("classification") != recomp_adj["classification"]:
            raise ValueError(
                f"STAGE6_ADJUDICATION_CLASSIFICATION_MISMATCH ({case_id}): "
                f"recorded={adj_rec.get('classification')!r} != recomputed={recomp_adj['classification']!r}"
            )
        if list(adj_rec.get("all_classifications") or []) != recomp_adj["all_classifications"]:
            raise ValueError(f"STAGE6_ADJUDICATION_ALL_CLASSIFICATIONS_MISMATCH ({case_id})")
        if adj_rec.get("independent_win_permitted") is not recomp_adj["independent_win_permitted"]:
            raise ValueError(f"STAGE6_ADJUDICATION_INDEPENDENT_WIN_MISMATCH ({case_id})")
        if adj_rec.get("eligible_for_out_of_sample_scoring") is not recomp_adj["eligible_for_out_of_sample_scoring"]:
            raise ValueError(f"STAGE6_ADJUDICATION_ELIGIBILITY_MISMATCH ({case_id})")

        wc_indep_win = wc.get("independent_win_permitted")
        wc_quant_elig = wc.get("quantitative_replay_eligible")
        if type(wc_indep_win) is not bool or type(wc_quant_elig) is not bool:
            raise ValueError(f"STAGE6_NON_BOOL_ELIGIBILITY_FLAGS ({case_id})")
        if wc_indep_win is not recomp_adj["independent_win_permitted"]:
            raise ValueError(f"STAGE6_CASE_VS_ADJUDICATION_INDEPENDENT_WIN_CONFLICT ({case_id})")
        if wc_quant_elig is not recomp_adj["eligible_for_out_of_sample_scoring"]:
            raise ValueError(f"STAGE6_CASE_VS_ADJUDICATION_REPLAY_ELIGIBLE_CONFLICT ({case_id})")

        elig_status_raw = wc.get("eligibility_status")
        if not isinstance(elig_status_raw, str) or not elig_status_raw.strip():
            raise ValueError(f"STAGE6_MISSING_ELIGIBILITY_STATUS ({case_id})")
        elig_status_norm = elig_status_raw.strip()
        if wc_indep_win and wc_quant_elig:
            if elig_status_norm in ("ineligible", "in_sample_or_exposed_regression_only"):
                raise ValueError(f"STAGE6_ELIGIBLE_CASE_HAS_INELIGIBLE_STATUS ({case_id}): {elig_status_norm!r}")
        else:
            if elig_status_norm not in ("ineligible", "in_sample_or_exposed_regression_only"):
                raise ValueError(
                    f"STAGE6_ELIGIBILITY_STATUS_CONTRADICTS_ADJUDICATION ({case_id}): {elig_status_raw!r}"
                )

        misses = wc.get("original_misses")
        if not isinstance(misses, list):
            raise ValueError(f"STAGE6_INVALID_ORIGINAL_MISSES ({case_id})")
        src_recs = wc.get("source_records")
        if not isinstance(src_recs, list) or len(src_recs) == 0 or not all(isinstance(r, Mapping) for r in src_recs):
            raise ValueError(f"STAGE6_INVALID_SOURCE_RECORDS ({case_id})")

        # 2. Canonical cohort ID reconciliation across worked_case, subject, adjudication, consumed_fields, observed_metrics
        canonical_cohort = str(wc.get("linked_cohort_id") or "").strip()
        if not canonical_cohort:
            raise ValueError(f"STAGE6_MISSING_LINKED_COHORT_ID ({case_id})")
        if wc.get("cohort_id") is not None and str(wc.get("cohort_id")).strip() != canonical_cohort:
            raise ValueError(f"STAGE6_CASE_COHORT_ID_MISMATCH ({case_id})")

        subj_cohort = _extract_subject_str_field(subj, "cohort_id")
        if subj_cohort != canonical_cohort:
            raise ValueError(
                f"STAGE6_SUBJECT_COHORT_ID_MISMATCH ({case_id}): subject.cohort_id={subj_cohort!r} != {canonical_cohort!r}"
            )
        if str(adj_rec.get("linked_cohort_id") or "").strip() != canonical_cohort:
            raise ValueError(f"STAGE6_ADJUDICATION_LINKED_COHORT_MISMATCH ({case_id})")
        if adj_rec.get("cohort_id") is not None and str(adj_rec.get("cohort_id")).strip() != canonical_cohort:
            raise ValueError(f"STAGE6_ADJUDICATION_COHORT_MISMATCH ({case_id})")
        if str(adj_in.get("linked_cohort_id") or "").strip() != canonical_cohort:
            raise ValueError(f"STAGE6_ADJUDICATION_INPUT_LINKED_COHORT_MISMATCH ({case_id})")
        if adj_in.get("cohort_id") is not None and str(adj_in.get("cohort_id")).strip() != canonical_cohort:
            raise ValueError(f"STAGE6_ADJUDICATION_INPUT_COHORT_MISMATCH ({case_id})")

        # 3. Validate ALL formatted fraction strings in observed_metrics (no num > den or bad pct)
        for obs_k, obs_v in obs.items():
            if isinstance(obs_v, str) and (obs_k.endswith("_fraction") or _FRACTION_STRING_RE.match(obs_v)):
                _parse_and_validate_fraction_string(obs_v, f"{case_id}.observed_metrics.{obs_k}")

        # 4. Complete single-source-of-truth cross-validation of 100% of observed_metrics keys
        #    and every duplicated consumed_fields key (rejecting conflicting, missing, or extra keys!).
        expected_obs, expected_cf = _derive_expected_stage6_case_facts(
            wc, stage6_doc=stage6_doc, recomp_adj=recomp_adj
        )
        missing_obs = sorted(set(expected_obs.keys()) - set(obs.keys()))
        extra_obs = sorted(set(obs.keys()) - set(expected_obs.keys()))
        if missing_obs:
            raise ValueError(f"STAGE6_MISSING_REQUIRED_OBSERVED_METRICS ({case_id}): {missing_obs}")
        if extra_obs:
            raise ValueError(f"STAGE6_UNVERIFIED_EXTRA_OBSERVED_METRICS ({case_id}): {extra_obs}")
        for obs_k, exp_v in sorted(expected_obs.items()):
            act_v = obs[obs_k]
            if not _strict_metric_equal(act_v, exp_v):
                raise ValueError(
                    f"STAGE6_OBSERVED_METRIC_FACT_MISMATCH ({case_id}.{obs_k}): "
                    f"observed={act_v!r} != authoritative={exp_v!r}"
                )

        missing_cf = sorted(set(expected_cf.keys()) - set(cf.keys()))
        extra_cf = sorted(set(cf.keys()) - set(expected_cf.keys()))
        if missing_cf:
            raise ValueError(f"STAGE6_MISSING_REQUIRED_CONSUMED_FIELDS ({case_id}): {missing_cf}")
        if extra_cf:
            raise ValueError(f"STAGE6_UNVERIFIED_EXTRA_CONSUMED_FIELDS ({case_id}): {extra_cf}")
        for cf_k, exp_v in sorted(expected_cf.items()):
            if not _strict_metric_equal(cf[cf_k], exp_v):
                raise ValueError(
                    f"STAGE6_CONSUMED_FIELD_FACT_MISMATCH ({case_id}.{cf_k}): "
                    f"consumed={cf[cf_k]!r} != authoritative={exp_v!r}"
                )

    # 5. Recompute the COMPLETE typed eligibility_summary directly from validated worked_cases
    #    via build_stage6_retrospective_cases.compute_eligibility_summary (ASTRA-R04-02) and
    #    enforce exact closed key-set, exact Python type, arithmetic bounds, and value equality!
    expected_elig = s6mod.compute_eligibility_summary(worked_cases)
    n_cases = expected_elig["total_worked_cases"]
    if type(n_cases) is not int or n_cases != len(worked_cases):
        raise ValueError("STAGE6_RECOMPUTED_TOTAL_WORKED_CASES_INVALID")
    for bounded_k in (
        "distinct_cohorts_represented",
        "eligible_quantitative_replays",
        "ineligible_count",
        "in_sample_regression_only_count",
        "total_not_eligible_for_quantitative_replay",
        "prior_repo_exposed_count",
        "overlapping_cohort_linked_count",
        "partial_or_conflicting_missingness_count",
        "abstentions_silently_dropped",
    ):
        b_val = expected_elig[bounded_k]
        if type(b_val) is not int or b_val < 0 or b_val > n_cases:
            raise ValueError(f"STAGE6_RECOMPUTED_COUNT_OUT_OF_RANGE ({bounded_k}={b_val!r}, N={n_cases})")
    if (
        expected_elig["eligible_quantitative_replays"]
        + expected_elig["ineligible_count"]
        + expected_elig["in_sample_regression_only_count"]
        != n_cases
    ):
        raise ValueError("STAGE6_RECOMPUTED_ELIGIBILITY_PARTITION_SUM_MISMATCH")
    if (
        expected_elig["total_not_eligible_for_quantitative_replay"]
        != expected_elig["ineligible_count"] + expected_elig["in_sample_regression_only_count"]
    ):
        raise ValueError("STAGE6_RECOMPUTED_NOT_ELIGIBLE_SUM_MISMATCH")
    if expected_elig["abstentions_silently_dropped"] != 0:
        raise ValueError("STAGE6_ABSTENTIONS_SILENTLY_DROPPED_NONZERO")
    if expected_elig["eligible_quantitative_replays"] == 0:
        if expected_elig["replay_banner"] != "No eligible quantitative replay yet":
            raise ValueError("STAGE6_ZERO_REPLAY_BANNER_MISMATCH")
        if expected_elig["pooled_hit_rate_permitted"] is not False or expected_elig["pooled_hit_rate_value"] is not None:
            raise ValueError("STAGE6_POOLED_HIT_RATE_FORBIDDEN_AT_ZERO_REPLAYS")

    _assert_strict_typed_equal(dict(elig), expected_elig, "stage6.eligibility_summary")
    return expected_elig


def validate_upstream_record_facts_against_live_disk(
    all_claims: Sequence[Mapping[str, Any]],
    *,
    openislet_root: Path,
    registry_live_doc: Mapping[str, Any],
) -> None:
    """Validate per-type upstream record facts directly against live repository sources
    BEFORE concatenating into Stage 7 (ASTRA-R02-04).

    Enforces:
      - Every raw_source_digests entry on every public claim matches live on-disk SHA-256.
      - Every source_receipt_sha256 matches both inputs.raw_source_digests and live disk.
      - CLM-S4-EXACT-REG-PINS-001 digests_verified exact key set and SHA-256 values match
        live blueprint_spec_registry.json['source_sha256'].
      - CLM-S4-EXACT-TOPO-DISJOINT-002 exclusive_bucket_counts, total_pairs, and overlap_count
        match the independently recomputed 12x27=324 matrix from live
        data/protocols/stage0_master_gate_topology_v0.9.1.json.
    """
    live_sha_cache: Dict[str, str] = {}

    def _live_file_sha(rel_path: str) -> str:
        if rel_path not in live_sha_cache:
            full_path = openislet_root / rel_path
            if not full_path.is_file():
                raise ValueError(f"UPSTREAM_LIVE_SOURCE_MISSING: {rel_path!r} does not exist on disk")
            live_sha_cache[rel_path] = _sha256_file(full_path)
        return live_sha_cache[rel_path]

    live_reg_pins = registry_live_doc.get("source_sha256")
    if not isinstance(live_reg_pins, Mapping) or len(live_reg_pins) == 0:
        raise ValueError("Live blueprint_spec_registry.json missing non-empty source_sha256 map")

    topo_live_doc, _ = _read_json_strict(openislet_root / "data/protocols/stage0_master_gate_topology_v0.9.1.json")
    live_topo_summary = r1.classify_topology_matrix(topo_live_doc)
    live_topo_buckets = dict(live_topo_summary["arm_gate_exclusive_counts"])
    live_topo_total_pairs = int(live_topo_summary["arm_gate_matrix_total_pairs"])

    for rec in all_claims:
        cid = str(rec.get("claim_id") or "").strip()
        inp = rec.get("inputs") if isinstance(rec.get("inputs"), Mapping) else {}
        raw_digs = inp.get("raw_source_digests") if isinstance(inp.get("raw_source_digests"), Mapping) else {}
        c_fields = inp.get("consumed_fields") if isinstance(inp.get("consumed_fields"), Mapping) else {}
        ep = rec.get("evidence_payload") if isinstance(rec.get("evidence_payload"), Mapping) else {}
        st = rec.get("state") if isinstance(rec.get("state"), Mapping) else {}

        # 1. Verify every raw_source_digests entry against live on-disk bytes
        for rel_path, recorded_sha in raw_digs.items():
            disk_sha = _live_file_sha(str(rel_path))
            if recorded_sha != disk_sha:
                raise ValueError(
                    f"UPSTREAM_RAW_SOURCE_DIGEST_DRIFT ({cid}): {rel_path!r} recorded={str(recorded_sha)[:16]} != live_disk={disk_sha[:16]}"
                )

        # 2. Verify any source_receipt_sha256 / source_receipt_path against both inputs & live disk
        if "source_receipt_sha256" in ep or "source_receipt_path" in ep:
            r_path = ep.get("source_receipt_path")
            r_sha = ep.get("source_receipt_sha256")
            if not isinstance(r_path, str) or not r_path.strip():
                raise ValueError(f"UPSTREAM_MISSING_SOURCE_RECEIPT_PATH ({cid})")
            r_path_clean = r_path.strip()
            disk_r_sha = _live_file_sha(r_path_clean)
            if r_sha != disk_r_sha or raw_digs.get(r_path_clean) != disk_r_sha:
                raise ValueError(
                    f"UPSTREAM_SOURCE_RECEIPT_SHA256_MISMATCH ({cid}): path={r_path_clean!r} "
                    f"payload={str(r_sha)[:16]} raw_inputs={str(raw_digs.get(r_path_clean))[:16]} live_disk={disk_r_sha[:16]}"
                )

        # 3. Exact 13-pin registry key set, config & performed-check receipt check on CLM-S4-EXACT-REG-PINS-001
        if cid == "CLM-S4-EXACT-REG-PINS-001" and st.get("finding") == "matches_spec":
            cfg_reg = inp.get("configuration") if isinstance(inp.get("configuration"), Mapping) else {}
            obs_reg = ep.get("observed_summary") if isinstance(ep.get("observed_summary"), Mapping) else {}
            if cfg_reg.get("compare_manifest") is not True or cfg_reg.get("compare_disk") is not True:
                raise ValueError(
                    f"UPSTREAM_REG_PINS_CONFIG_DISABLED ({cid}): matches_spec requires compare_manifest=True and compare_disk=True"
                )
            if obs_reg.get("manifest_compared") is not True or obs_reg.get("disk_compared") is not True:
                raise ValueError(
                    f"UPSTREAM_REG_PINS_MISSING_COMPARED_RECEIPT ({cid}): matches_spec requires manifest_compared=True and disk_compared=True"
                )
            dig_v = ep.get("digests_verified")
            if not isinstance(dig_v, Mapping):
                raise ValueError(f"UPSTREAM_REG_PINS_MISSING_DIGESTS_VERIFIED ({cid})")
            if set(dig_v.keys()) != set(live_reg_pins.keys()):
                raise ValueError(
                    f"UPSTREAM_REG_PINS_KEY_SET_MISMATCH ({cid}): "
                    f"extra={sorted(set(dig_v.keys()) - set(live_reg_pins.keys()))}, "
                    f"missing={sorted(set(live_reg_pins.keys()) - set(dig_v.keys()))}"
                )
            for pin_path, exp_pin_sha in live_reg_pins.items():
                if dig_v.get(pin_path) != exp_pin_sha or raw_digs.get(pin_path) != exp_pin_sha:
                    raise ValueError(
                        f"UPSTREAM_REG_PIN_DIGEST_MISMATCH ({cid}): {pin_path!r} disagrees with live registry source_sha256"
                    )
            if ep.get("checked_object_count") != len(live_reg_pins) or ep.get("matched_count") != len(live_reg_pins):
                raise ValueError(f"UPSTREAM_REG_PIN_COUNT_MISMATCH ({cid})")

        # 4. Independently recomputed 324-pair 7-bucket topology histogram check on CLM-S4-EXACT-TOPO-DISJOINT-002
        if cid == "CLM-S4-EXACT-TOPO-DISJOINT-002" and st.get("finding") == "matches_spec":
            obs = ep.get("observed_summary") if isinstance(ep.get("observed_summary"), Mapping) else {}
            obs_buckets = obs.get("exclusive_bucket_counts")
            if not isinstance(obs_buckets, Mapping) or dict(obs_buckets) != live_topo_buckets:
                raise ValueError(
                    f"UPSTREAM_TOPOLOGY_BUCKET_HISTOGRAM_MISMATCH ({cid}): "
                    f"observed={dict(obs_buckets) if isinstance(obs_buckets, Mapping) else obs_buckets!r} != live={live_topo_buckets!r}"
                )
            if obs.get("total_pairs") != live_topo_total_pairs:
                raise ValueError(
                    f"UPSTREAM_TOPOLOGY_TOTAL_PAIRS_MISMATCH ({cid}): {obs.get('total_pairs')!r} != {live_topo_total_pairs}"
                )
            for cf_bk in ("exclusive_counts", "exclusive_bucket_counts"):
                if isinstance(c_fields.get(cf_bk), Mapping) and dict(c_fields[cf_bk]) != live_topo_buckets:
                    raise ValueError(
                        f"UPSTREAM_TOPOLOGY_CONSUMED_BUCKETS_MISMATCH ({cid}.{cf_bk})"
                    )

        # 5. Live on-disk source-predicate cross-verification for Stage-6 retrospective claims (ASTRA-R05-02)
        if cid == "CLM-STAGE6-RETRO-VX264-NCT05791201":
            live_ceg, _ = _read_json_strict(openislet_root / "data/extracted/context_evidence_graph_v1.json")
            live_gy, _ = _read_json_strict(openislet_root / "data/graveyard/idea_graveyard_v0.5.json")
            live_outcomes = live_ceg.get("outcomes") or {}
            live_gy_cards = s6mod._index_graveyard_cards(live_gy)
            live_vx = s6mod.parse_vx264_registry_evidence(
                None,
                live_outcomes.get("NCT:NCT05791201:O1") or {},
                live_outcomes.get("NCT:NCT05791201:O2") or {},
                live_gy_cards.get("GY-027"),
            )
            if live_vx["conflict_detected"]:
                raise ValueError(
                    f"UPSTREAM_STAGE6_VX264_LIVE_SOURCE_CONFLICT: {live_vx['conflict_reasons']}"
                )
            for k_cf, live_val in (
                ("nct_id", live_vx["nct_id"]),
                ("registry_status", live_vx["ceg_o1_overall_status"]),
                ("registry_enrollment_n", live_vx["ceg_o1_enrollment_n"]),
                ("ceg_o1_posted_numerical_results_count", live_vx["ceg_o1_posted_numerical_results_count"]),
                ("ceg_o1_results_status", live_vx["ceg_o1_results_status"]),
                ("ceg_registry_snapshot_date", live_vx["ceg_registry_snapshot_date"]),
                ("sponsor_disclosure_date", live_vx["sponsor_announcement_date"]),
                ("day90_primary_c_peptide_endpoint_met", live_vx["day90_primary_c_peptide_endpoint_met"]),
            ):
                if not _strict_metric_equal(c_fields.get(k_cf), live_val):
                    raise ValueError(
                        f"UPSTREAM_STAGE6_VX264_CONSUMED_VS_LIVE_SOURCE_MISMATCH ({k_cf}): "
                        f"claim={c_fields.get(k_cf)!r} != live={live_val!r}"
                    )
        elif cid == "CLM-STAGE6-RETRO-BETAAIR-NCT02064309":
            live_ext1, _ = _read_json_strict(openislet_root / "data/extracted/29288549.json")
            live_pmid1 = str((live_ext1.get("study_metadata") or {}).get("pmid") or "").strip()
            if c_fields.get("pmid") != live_pmid1:
                raise ValueError(
                    f"UPSTREAM_STAGE6_BETAAIR_PMID_VS_LIVE_SOURCE_MISMATCH: {c_fields.get('pmid')!r} != {live_pmid1!r}"
                )
        elif cid == "CLM-STAGE6-RETRO-PECDIRECT-NCT03163511":
            live_ext2a, _ = _read_json_strict(openislet_root / "data/extracted/35028608.json")
            live_ext2b, _ = _read_json_strict(openislet_root / "data/extracted/34861146.json")
            live_pmids2 = sorted(
                [
                    str((live_ext2a.get("study_metadata") or {}).get("pmid") or "").strip(),
                    str((live_ext2b.get("study_metadata") or {}).get("pmid") or "").strip(),
                ]
            )
            if c_fields.get("linked_pmids") != live_pmids2:
                raise ValueError(
                    f"UPSTREAM_STAGE6_PECDIRECT_PMIDS_VS_LIVE_SOURCE_MISMATCH: {c_fields.get('linked_pmids')!r} != {live_pmids2!r}"
                )
            live_ceg2, _ = _read_json_strict(openislet_root / "data/extracted/context_evidence_graph_v1.json")
            live_r1_0190 = s6mod._index_ceg_studies(live_ceg2).get("R1_0190") or {}
            live_imm = str(live_r1_0190.get("immune_context") or "").lower()
            if "systemic immunosuppression" in live_imm and c_fields.get("systemic_immunosuppression_required") is not True:
                raise ValueError("UPSTREAM_STAGE6_PECDIRECT_IMMUNOSUPPRESSION_VS_LIVE_SOURCE_MISMATCH")


def _build_arm_binding_context(stage1: Mapping[str, Any]) -> Dict[str, Any]:
    """Build authoritative structured lookup tables for exact arm-to-claim linkage."""
    arms = list(stage1["design_tiers"]["arms"])
    canonical_order = [str(arm["canonical_id"]) for arm in arms]
    product_id_to_arm = {str(arm["product_id"]): str(arm["canonical_id"]) for arm in arms}
    track2_v2_arm_id_to_arm = {
        str(arm["track2_v2_arm_id"]): str(arm["canonical_id"])
        for arm in arms
        if arm.get("track2_v2_arm_id") is not None
    }

    gate_to_applicable_arms: Dict[str, List[str]] = {}
    for row in stage1["stage0_gate_topology"]["arm_gate_matrix_324"]:
        if row["classification"] in APPLICABLE_STAGE0_GATE_CLASSIFICATIONS:
            gid = str(row["gate_id"])
            aid = str(row["arm_id"])
            gate_to_applicable_arms.setdefault(gid, [])
            if aid not in gate_to_applicable_arms[gid]:
                gate_to_applicable_arms[gid].append(aid)

    # Keep canonical arm ordering everywhere.
    order_rank = {aid: idx for idx, aid in enumerate(canonical_order)}
    for gid, arm_list in gate_to_applicable_arms.items():
        arm_list.sort(key=lambda a: order_rank.get(a, 999))

    return {
        "canonical_order": canonical_order,
        "order_rank": order_rank,
        "product_id_to_arm": product_id_to_arm,
        "track2_v2_arm_id_to_arm": track2_v2_arm_id_to_arm,
        "gate_to_applicable_arms": gate_to_applicable_arms,
    }


def _resolve_linked_canonical_arms(
    rec: Mapping[str, Any],
    arm_ctx: Mapping[str, Any],
) -> List[str]:
    """Bind a claim strictly to canonical arms using structured subject fields and Stage-0 topology.

    NEVER performs naive single-letter substring searches on free text and NEVER fallback-joins
    null track2_v2_arm_id (e.g. Open-M) or archival non-interchangeable product IDs.
    """
    subj = rec["subject"]
    subj_type = str(subj["subject_type"])
    subj_id = str(subj["subject_id"])
    prod_id = subj.get("product_id")
    t2_arm = subj.get("track2_v2_arm_id")
    gate_id = subj.get("gate_id")

    order_rank: Mapping[str, int] = arm_ctx["order_rank"]
    product_id_to_arm: Mapping[str, str] = arm_ctx["product_id_to_arm"]
    track2_v2_arm_id_to_arm: Mapping[str, str] = arm_ctx["track2_v2_arm_id_to_arm"]
    gate_to_applicable_arms: Mapping[str, List[str]] = arm_ctx["gate_to_applicable_arms"]

    # Cohort-scoped external/benchmark records do not bind to internal OpenIslet arms.
    if subj_type == "study_cohort":
        return []

    linked: Set[str] = set()

    # 1. Direct structured product_id or non-null track2_v2_arm_id match.
    if isinstance(prod_id, str) and prod_id in product_id_to_arm:
        linked.add(product_id_to_arm[prod_id])
    if isinstance(t2_arm, str) and t2_arm in track2_v2_arm_id_to_arm:
        linked.add(track2_v2_arm_id_to_arm[t2_arm])

    # 2. Explicit multi-character canonical arm tokens delimited in subject_id
    #    (never matching bare 1-char letters A/B/X/Y/D/Z unless explicitly prefixed Reference:<ARM>:).
    subj_tokens = [tok for tok in subj_id.replace(":", "_").split("_") if tok]
    multi_char_arms = {aid for aid in arm_ctx["canonical_order"] if len(aid) > 1}
    for tok in subj_tokens:
        if tok in multi_char_arms:
            linked.add(tok)
    for single_arm in ("A", "B", "X", "Y", "D", "Z"):
        if f"Reference:{single_arm}:" in subj_id:
            linked.add(single_arm)

    # 3. If no arm-specific product/token matched and a Stage-0 gate_id is bound on a
    #    gate/route/component/design_family/assembly claim, derive exact applicable arms from
    #    Stage 1's authoritative 324-pair arm-gate matrix (excluding forbidden & unclassified).
    if not linked and isinstance(gate_id, str) and gate_id in gate_to_applicable_arms:
        if subj_type in ("gate", "route", "component", "design_family", "assembly"):
            linked.update(gate_to_applicable_arms[gate_id])

    return sorted(linked, key=lambda a: order_rank.get(a, 999))


def _build_claim_display_card(
    rec: Mapping[str, Any],
    *,
    primary_section: str,
    arm_ctx: Mapping[str, Any],
    as_of_date: str,
) -> Dict[str, Any]:
    """Create a normalized, strictly-derived display entry for a single validated claim."""
    st = rec["state"]
    subj = rec["subject"]
    ctx = rec["context"]
    horizon = ctx.get("horizon") or ctx.get("in_situ_window") or ""
    if rec["claim_id"] in RETROSPECTIVE_CLAIM_IDS:
        # Do not silently drop a malformed explicit endpoint window.
        horizon = ctx.get("horizon", ctx.get("in_situ_window", rec["evidence_payload"].get("time_window")))
        if not isinstance(horizon, str) or not horizon.strip():
            raise ValueError(f"Missing retrospective endpoint window for {rec['claim_id']}")
        horizon = horizon.strip()
    raw_digs = rec.get("inputs", {}).get("raw_source_digests") or {}
    open_adv = [
        item for item in (rec.get("open_adverse_findings") or []) if item.get("status") == "OPEN"
    ]
    return {
        "claim_id": rec["claim_id"],
        "primary_section": primary_section,
        "is_refusal_boundary_probe": primary_section == "refusal_boundary_demonstrations",
        "evidence_type": rec["evidence_type"],
        "subject_type": subj["subject_type"],
        "subject_id": subj["subject_id"],
        "subject_product_id": subj.get("product_id"),
        "subject_product_revision": subj.get("product_revision"),
        "subject_gate_id": subj.get("gate_id"),
        "subject_route_id": subj.get("route_id"),
        "linked_canonical_arms": _resolve_linked_canonical_arms(rec, arm_ctx),
        "claim_statement": rec["claim_statement"],
        "display_prose": rec.get("display_prose") or rec["claim_statement"],
        "context_scope": str(
            ctx.get("population_or_material")
            or ctx.get("species_and_population")
            or ctx.get("cell_source")
            or subj["subject_id"]
        ),
        "context_horizon": str(horizon),
        "as_of_date": as_of_date,
        "public_source_locators": sorted(str(k) for k in raw_digs.keys()),
        "state": {
            "applicability": st["applicability"],
            "execution": st["execution"],
            "finding": st["finding"],
            "freshness": st["freshness"],
            "authority": st["authority"],
        },
        "open_adverse_count": len(open_adv),
        "open_adverse_finding_ids": [item["finding_id"] for item in open_adv],
        "owning_source": rec["ownership"]["owning_source"],
        "decision_it_may_change": rec["ownership"]["decision_it_may_change"],
        "named_reviewer": rec["ownership"]["named_reviewer"],
        "exclusions": list(ctx["exclusions"]),
        "run_key": rec["run_key"],
        "assessment_key": rec["assessment_key"],
        "live_odds_delta_pp": rec["live_odds_delta_pp"],
        "odds_mutation_permitted": rec["odds_mutation_permitted"],
    }


def _extract_study_denominators(stage1: Mapping[str, Any]) -> Dict[str, Any]:
    r1 = stage1["ring1_multitier_denominators"]
    tiers = r1["ring1_tiers"]
    ceg = r1["ceg_separate_denominators"]
    waterfall = r1["exclusions_waterfall"]
    edits = r1["edit_and_corpus_counts"]
    non_emp = r1.get("non_empirical_scope_limit_reconciliation") or {}

    raw_studies = int(tiers["raw_extracted_studies"])
    ceg_studies = int(ceg["ceg_total_records"])
    if raw_studies == ceg_studies:
        raise ValueError("Invalid study denominators: Ring-1 raw studies conflated with CEG total")

    active_emp = int(tiers["active_empirical_studies"])
    strict_peer = int(tiers["strict_peer_reviewed_empirical_studies"])
    flagged_ids = list(non_emp.get("flagged_study_ids") or [])
    excl_flagged_active = int(
        non_emp.get("excluding_flagged_non_empirical_active_count", active_emp - len(flagged_ids))
    )
    excl_flagged_strict = int(
        non_emp.get("excluding_flagged_non_empirical_strict_peer_reviewed_count", strict_peer - len(flagged_ids))
    )

    return {
        "ring1_raw_studies": raw_studies,
        "ring1_non_superseded_studies": int(tiers["non_superseded_studies"]),
        "ring1_active_deduplicated": int(tiers["active_deduplicated_studies"]),
        "ring1_active_empirical": active_emp,
        "ring1_strict_peer_reviewed_empirical": strict_peer,
        "ring1_excluding_flagged_non_empirical_active": excl_flagged_active,
        "ring1_excluding_flagged_non_empirical_strict_peer_reviewed": excl_flagged_strict,
        "non_empirical_scope_limit_reconciliation": {
            "flagged_study_ids": flagged_ids,
            "flagged_count": len(flagged_ids),
            "source_reported_active_empirical_label": active_emp,
            "source_reported_strict_peer_reviewed_empirical_label": strict_peer,
            "excluding_flagged_non_empirical_active_count": excl_flagged_active,
            "excluding_flagged_non_empirical_strict_peer_reviewed_count": excl_flagged_strict,
            "conditional_on_other_exclusions": bool(non_emp.get("conditional_on_other_exclusions", True)),
            "proves_all_remaining_papers_empirical": bool(non_emp.get("proves_all_remaining_papers_empirical", False)),
            "reconciliation_note": str(non_emp.get("reconciliation_note") or ""),
        },
        "ceg_studies": ceg_studies,
        "ceg_empirical_primary_studies": int(ceg["ceg_empirical_primary_studies"]),
        "ceg_non_empirical_or_duplicate_records": int(ceg["ceg_non_empirical_or_duplicate_records"]),
        "ring1_strictly_separate_from_ceg": True,
        "non_conflation_rule": str(ceg["non_conflation_rule"]),
        "exclusions_waterfall": {
            "superseded_preprint_studies_excluded": int(waterfall["superseded_preprint_studies_excluded"]),
            "citation_only_studies_excluded": int(waterfall["citation_only_studies_excluded"]),
            "review_studies_in_corpus": int(waterfall["review_studies_in_corpus"]),
            "active_preprints_without_in_corpus_peer_reviewed_twin": int(
                waterfall["active_preprints_without_in_corpus_peer_reviewed_twin"]
            ),
            "flagged_non_empirical_computational_studies_inside_source_labels": len(flagged_ids),
            "arithmetic_waterfall_exact": bool(waterfall["arithmetic_waterfall_exact"]),
        },
        "edit_and_corpus_counts": {
            "raw_edit_entries": int(edits["raw_edit_entries"]),
            "expanded_gene_occurrences": int(edits["expanded_gene_occurrences"]),
            "arms": int(edits["arms"]),
            "atomic_effects": int(edits["atomic_effects"]),
        },
    }


def _extract_design_catalog_summary(stage1: Mapping[str, Any]) -> Dict[str, Any]:
    dt = stage1["design_tiers"]
    topo_arms = stage1["stage0_gate_topology"]["per_arm_breakdown"]

    tier_label_map = {
        "tier1_locked_core": "Open Track — Tier-1 Locked Core (Track 2 v2)",
        "regional_fallback_iip0069": "Open Track — Regional Matched Donor-Bank Fallback (IIP-0069; excluded from Track 2 v2 headlines)",
        "tier2_conditional_staged_followon": "Open Track — Tier-2 Segregated Staged Follow-On (Track 2 v2)",
        "core_3_frozen": "Reference Track — Core-3 Frozen Baseline (v0.8.0)",
        "core_3": "Reference Track — Core-3 Scored Comparator (2,160-grid)",
        "staged_3_active_wave6_megawave": "Reference Track — Staged Stage-0 Research Concept",
    }

    open_arms: List[Dict[str, Any]] = []
    reference_arms: List[Dict[str, Any]] = []
    for arm in dt["arms"]:
        cid = str(arm["canonical_id"])
        topo_counts = topo_arms[cid]["counts"]
        entry = {
            "canonical_id": cid,
            "track": arm["track"],
            "tier": arm["tier"],
            "tier_label": tier_label_map.get(str(arm["tier"]), str(arm["tier"])),
            "stage_label": "Pre-lab computational specification only (Stage-0 wet-lab unexecuted)",
            "product_id": arm["product_id"],
            "track2_v2_arm_id": arm["track2_v2_arm_id"],
            "track2_v2_arm_id_is_null": arm["track2_v2_arm_id_is_null"],
            "archival_non_interchangeable_product_id": arm["archival_non_interchangeable_product_id"],
            "v090_hygiene_candidate_id": arm["v090_hygiene_candidate_id"],
            "home_route": arm["home_route"],
            "allowed_routes": list(arm["allowed_routes"]),
            "route_policy": arm["route_policy"],
            "licence_status": arm["licence_status"],
            "gating_condition": arm["gating_condition"],
            "gate_counts_27": {
                "required_base": int(topo_counts["required_base"]),
                "route_conditional_only": int(topo_counts["route_conditional_only"]),
                "optional_module_only": int(topo_counts["optional_module_only"]),
                "route_conditional_and_optional_module": int(
                    topo_counts["route_conditional_and_optional_module"]
                ),
                "v090_candidate_extra_only": int(topo_counts["v090_candidate_extra_only"]),
                "forbidden": int(topo_counts["forbidden"]),
                "unclassified_in_arm_record": int(topo_counts["unclassified_in_arm_record"]),
            },
        }
        if arm["track"] == "open":
            open_arms.append(entry)
        else:
            reference_arms.append(entry)

    return {
        "total_arms": len(open_arms) + len(reference_arms),
        "open_family_count": len(open_arms),
        "reference_family_count": len(reference_arms),
        "registry_open_core_public_families_count": int(dt["registry_open_core_public_families_count"]),
        "registry_open_staged_followons_count": int(dt["registry_open_staged_followons_count"]),
        "registry_reference_core_count": int(dt["registry_reference_core_count"]),
        "registry_reference_staged_count": int(dt["registry_reference_staged_count"]),
        "open_family": open_arms,
        "reference_family": reference_arms,
        "non_interchangeable_identity_boundaries": list(dt["non_interchangeable_identity_boundaries"]),
    }


def _cellgemma_exclusion(record: Mapping[str, Any]) -> str:
    tracks = [record.get(key) for key in ("track1_status", "track2_status")]
    if any(value not in ("PASSED", "FAILED") for value in tracks):
        raise ValueError("CellGemma requires two explicit Step-0 track results")
    return (
        "CellGemma remains withheld from /checks v1 (GY-037 WARN). "
        f"Pre-registered Step-0 tracks: passing {tracks.count('PASSED')}/2 "
        f"(failing {tracks.count('FAILED')}/2). "
        "The run used 3 generations per condition per regime instead of the planned 15."
    )


def _extract_missing_and_withheld(
    stage1: Mapping[str, Any],
    claim_by_id: Mapping[str, Mapping[str, Any]],
    registry_live_doc: Mapping[str, Any],
) -> Dict[str, Any]:
    topo = stage1["stage0_gate_topology"]
    exc = topo["arm_gate_exclusive_counts"]
    fasta_map = stage1["product_to_fasta_and_sequence_map"]
    fasta_files = fasta_map["fasta_files"]
    # Dynamically inspect actual registry source_pin_verifications AND live registry JSON text
    # instead of relying on any non-existent flag key.
    registry_pinned_paths: Set[str] = {
        str(pin["path"]) for pin in stage1["registry_and_source_pins"]["source_pin_verifications"]
    }
    registry_serialized = json.dumps(registry_live_doc, sort_keys=True)
    pinned_in_registry_count = sum(
        1
        for f in fasta_files
        if str(f["path"]) in registry_pinned_paths
        or str(f["path"]) in registry_serialized
        or str(f["filename"]) in registry_serialized
    )
    tracked_fasta_count = int(fasta_map["tracked_fasta_count"])
    fb = stage1["failed_benchmark_history"]
    ws5a = stage1["prior_simulations_and_rule_c3"]["ws5a_openswitch2_structural_and_md"]

    cellgemma_claim = claim_by_id["CLM-S4-EMP-CELLGEMMA-STEP0"]
    ws5a_claim = claim_by_id["CLM-S4-EXPL-IIP0074-WS5A"]

    return {
        "section_title": "Missing applicable evidence & withheld items",
        "section_summary": (
            "Explicit accounting of out-of-scope matrix pairs, unlisted arm-gate pairs, "
            "missing registry FASTA pins, withheld failed-benchmark columns, unverified raw "
            "prior GPU runs, and Rule C3 non-commercial quarantines. None of these items is "
            "silently dropped or counted as a pass."
        ),
        "arm_gate_matrix_total_pairs": int(topo["arm_gate_matrix_total_pairs"]),
        "forbidden_arm_gate_pairs": {
            "count": int(exc["forbidden"]),
            "denominator": int(topo["arm_gate_matrix_total_pairs"]),
            "share_pct": float(topo["forbidden_share_pct"]),
            "applicability_state": "forbidden_out_of_scope",
            "explanation": (
                f"{int(exc['forbidden'])}/{int(topo['arm_gate_matrix_total_pairs'])} "
                f"({float(topo['forbidden_share_pct']):.2f}%) arm-gate pairs in the Stage-0 matrix "
                "are explicitly forbidden out-of-scope and never counted in pass rates or required denominators."
            ),
        },
        "unlisted_arm_gate_pairs": {
            "count": int(exc["unclassified_in_arm_record"]),
            "denominator": int(topo["arm_gate_matrix_total_pairs"]),
            "classification": "unclassified_in_arm_record",
            "by_gate": dict(topo["unclassified_in_arm_record_by_gate"]),
            "explanation": (
                f"{int(exc['unclassified_in_arm_record'])}/{int(topo['arm_gate_matrix_total_pairs'])} "
                "arm-gate pairs are unlisted in individual arm records and are surfaced "
                "explicitly rather than inferred as passing or inapplicable."
            ),
        },
        "arm_gate_exclusive_partition_324": {k: int(v) for k, v in exc.items()},
        "fasta_registry_pins": {
            "pinned_in_blueprint_spec_registry_count": pinned_in_registry_count,
            "tracked_fasta_count": tracked_fasta_count,
            "all_fastas_in_manifest_with_matching_sha256": bool(
                fasta_map["all_fastas_in_manifest_with_matching_sha256"]
            ),
            "mapping_state_counts": dict(fasta_map["fasta_mapping_state_counts"]),
            "explanation": (
                f"{pinned_in_registry_count}/{tracked_fasta_count} tracked construct FASTA files "
                f"are directly pinned inside blueprint_spec_registry.json (all {tracked_fasta_count} "
                f"manifest-tracked={bool(fasta_map['all_fastas_in_manifest_with_matching_sha256'])}; "
                f"{int(fasta_map['fasta_mapping_state_counts'].get('mapped_to_product_variant_ids_in_product_definitions', 0))} "
                "map to product_variant_id in islet1_product_definitions_v0.8.0.json, "
                f"{int(fasta_map['fasta_mapping_state_counts'].get('referenced_in_protocol_side_contracts_or_decision_tree_not_canonical_arm_1to1', 0))} "
                "are referenced in protocol side contracts, and "
                f"{int(fasta_map['fasta_mapping_state_counts'].get('unmapped_in_protocols_extracted_or_archival_only', 0))} "
                "are archival/unmapped)."
            ),
        },
        "withheld_cellgemma_column": {
            "withheld": True,
            "linked_claim_id": cellgemma_claim["claim_id"],
            "linked_guardrail_id": "GY-037",
            "model_id": str(fb["model_id"]),
            "track1_status": str(fb["track1_status"]),
            "track2_status": str(fb["track2_status"]),
            "step0_cap_hits": int(fb["generation_cap_truncation"]["step0_cap_hits"]),
            "step0_total_runs": int(fb["generation_cap_truncation"]["step0_total_runs"]),
            "disposition": str(fb["v1_checks_disposition"]),
        },
        "archived_unverified_gpu_runs": {
            "linked_claim_id": ws5a_claim["claim_id"],
            "source_doc": str(ws5a_claim["evidence_payload"]["source_doc"]),
            "prediction_engine_ids": list(ws5a_claim["evidence_payload"]["prediction_engine_ids"]),
            "public_verifier_path": str(ws5a["public_verifier_path"]),
            "public_verifier_passes_ws5a_none": bool(ws5a["public_verifier_passes_ws5a_none"]),
            "raw_run_verified_here": False,
            "execution_state": ws5a_claim["state"]["execution"],
            "reported_md_scope": str(ws5a_claim["evidence_payload"]["reported_md_scope"]),
            "explanation": (
                "Prior GPU structural predictions (Boltz-2, OpenFold3-patched, Protenix-v1) and "
                "5.0 ns apo Switch2_C_Cterm monomer OpenMM MD are archived strictly as reported, "
                "raw runs unverified here; the public verifier runs with ws5a_results=None and "
                "ws5a_manifest=None and grants zero biological clearance."
            ),
        },
        "rule_c3_excluded_noncommercial_policy": {
            "policy_id": "RULE-C3-PROVENANCE-GATE",
            "public_rows_emitted": 0,
            "public_counts_emitted": 0,
            "private_hashes_emitted": 0,
            "derived_statuses_emitted": 0,
            "excluded_categories": [
                "Non-commercial CC BY-NC 4.0 kinase-prediction resource (Kinome — quarantined private R&D under Rule C3; zero public rows, counts, hashes, or derived statuses)",
                "Non-commercial regulatory-genomics safe-harbor pre-screens (quarantined private R&D under Rule C3; zero public rows, counts, hashes, or derived statuses)",
            ],
            "text_lint_clean": True,
        },
    }


def _extract_where_models_miss_and_retrospective(
    stage5: Mapping[str, Any],
    stage6: Mapping[str, Any],
    claim_by_id: Mapping[str, Mapping[str, Any]],
    arm_ctx: Mapping[str, Any],
    as_of_date: str,
    recomputed_elig: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    elig = recomputed_elig if recomputed_elig is not None else s6mod.compute_eligibility_summary(stage6["worked_cases"])
    worked_summaries: List[Dict[str, Any]] = []
    all_original_misses: List[Dict[str, Any]] = []

    for wc in stage6["worked_cases"]:
        if isinstance(wc.get("live_odds_delta_pp"), bool) or wc.get("live_odds_delta_pp") != 0.0:
            raise ValueError(f"Stage 6 worked case {wc.get('case_id')} violated live_odds_delta_pp == 0.0")
        if wc.get("release_authorizing") is not False:
            raise ValueError(f"Stage 6 worked case {wc.get('case_id')} violated release_authorizing == False")
        if isinstance(wc.get("gpu_spend_usd"), bool) or wc.get("gpu_spend_usd") != 0.0:
            raise ValueError(f"Stage 6 worked case {wc.get('case_id')} violated gpu_spend_usd == 0.0")
        cid = wc["claim_record"]["claim_id"]
        misses = list(wc.get("original_misses") or [])
        for miss in misses:
            all_original_misses.append(
                {
                    "case_id": wc["case_id"],
                    "programme_name": wc["programme_name"],
                    "linked_cohort_id": wc["linked_cohort_id"],
                    "miss_id": miss["miss_id"],
                    "miss_category": miss["miss_category"],
                    "description": miss["description"],
                    "source_locator": miss["source_locator"],
                    "retained_permanently": bool(miss["retained_permanently"]),
                }
            )
        worked_summaries.append(
            {
                "case_id": wc["case_id"],
                "claim_id": cid,
                "programme_name": wc["programme_name"],
                "display_name": wc["display_name"],
                "linked_cohort_id": wc["linked_cohort_id"],
                "case_role": wc["case_role"],
                "eligibility_status": wc["eligibility_status"],
                "quantitative_replay_eligible": bool(wc["quantitative_replay_eligible"]),
                "independent_win_permitted": bool(wc["independent_win_permitted"]),
                "adjudication_classifications": list(wc["adjudication"]["all_classifications"]),
                "primary_adjudication_classification": wc["adjudication"]["classification"],
                "original_misses_count": len(misses),
                "original_miss_ids": [m["miss_id"] for m in misses],
                "claim_card": _build_claim_display_card(
                    claim_by_id[cid],
                    primary_section="where_models_still_miss_and_retrospective_cases",
                    arm_ctx=arm_ctx,
                    as_of_date=as_of_date,
                ),
            }
        )

    bpr15_rows = stage5["bpr15_equal_half_time_counterexample"]["cross_check_vs_openislet_layer4"]
    bpr15_nadir_thr = float(stage5["threshold_contract"]["bpr15_glucose_nadir_min_mM"])
    lim = stage5["openislet_solver_limitations_observed"]
    disc = lim["piecewise_zc_default_discontinuity_at_170um"]

    prosp = stage6["prospective_lane"]
    if isinstance(prosp.get("live_odds_delta_pp"), bool) or prosp.get("live_odds_delta_pp") != 0.0:
        raise ValueError("Stage 6 prospective_lane violated live_odds_delta_pp == 0.0")
    if prosp.get("release_authorizing") is not False:
        raise ValueError("Stage 6 prospective_lane violated release_authorizing == False")
    prospective_summary = {
        "schema_version": prosp["schema_version"],
        "registration_gate_status": prosp["registration_gate_status"],
        "registered_predictions": list(prosp["registered_predictions"]),
        "registered_predictions_count": len(prosp["registered_predictions"]),
        "pre_outcome_lock_required": bool(prosp["pre_outcome_lock_required"]),
        "independent_timestamp_rfc3161_required": bool(
            prosp["independent_timestamp_rfc3161_required"]
        ),
        "rfc3161_standard_reference": prosp["rfc3161_standard_reference"],
        "named_company_failure_leaderboard_prohibited": bool(
            prosp["named_company_failure_leaderboard_prohibited"]
        ),
        "named_programmes_restricted_to_retrospective_notes_only": bool(
            prosp["named_programmes_restricted_to_retrospective_notes_only"]
        ),
        "abandoned_predictions_must_be_preserved": bool(
            prosp["abandoned_predictions_must_be_preserved"]
        ),
        "amendments_and_all_dispositions_must_be_published": bool(
            prosp["amendments_and_all_dispositions_must_be_published"]
        ),
        "entry_criteria_for_first_registration": prosp["entry_criteria_for_first_registration"],
        "required_precommitment_fields_count": len(prosp["required_precommitment_fields"]),
        "live_odds_delta_pp": float(prosp["live_odds_delta_pp"]),
        "release_authorizing": bool(prosp["release_authorizing"]),
    }

    return {
        "section_title": "Where our models still miss & retrospective cases",
        "replay_banner": str(elig["replay_banner"]),
        "eligible_quantitative_replays": int(elig["eligible_quantitative_replays"]),
        "pooled_hit_rate_permitted": bool(elig["pooled_hit_rate_permitted"]),
        "pooled_hit_rate_value": elig["pooled_hit_rate_value"],
        "distinct_cohorts_represented": int(elig["distinct_cohorts_represented"]),
        "distinct_cohort_ids": list(elig["distinct_cohort_ids"]),
        "in_sample_regression_only_count": int(elig["in_sample_regression_only_count"]),
        "ineligible_count": int(elig["ineligible_count"]),
        "overlapping_cohort_linked_count": int(elig["overlapping_cohort_linked_count"]),
        "original_misses_logged": len(all_original_misses),
        "abstentions_silently_dropped": int(elig["abstentions_silently_dropped"]),
        "retrospective_cases": worked_summaries,
        "original_misses": all_original_misses,
        "transport_model_limitations_and_counterexample": {
            "bpr15_equal_half_time_counterexample": {
                "shared_t50_min": float(bpr15_rows[0]["independent_t50_min"]),
                "nadir_threshold_mM": bpr15_nadir_thr,
                "max_nadir_diff_at_dt0p25_mM": float(
                    stage5["bpr15_equal_half_time_counterexample"]["max_nadir_diff_at_dt0p25_mM"]
                ),
                "curves": [
                    {
                        "curve_id": row["curve_id"],
                        "t50_min": float(row["independent_t50_min"]),
                        "t90_min": float(row["independent_t90_min"]),
                        "nadir_mM": float(row["independent_nadir_dt0p10_mM"]),
                        "passes_nadir_screen": bool(row["independent_passes_nadir_screen"]),
                    }
                    for row in bpr15_rows
                ],
                "takeaway": (
                    f"{len(bpr15_rows)} transport curves with identical half-time "
                    f"t50 = {float(bpr15_rows[0]['independent_t50_min']):.6f} min evaluated against the "
                    f"{s5mod.format_threshold_number(bpr15_nadir_thr, 2)} mM exercise nadir threshold (dt=0.10 min RK4: "
                    + ", ".join(
                        f"{float(row['independent_nadir_dt0p10_mM']):.6f} mM "
                        f"({'pass: at or above ' + s5mod.format_threshold_number(bpr15_nadir_thr, 2) + ' mM' if row['independent_passes_nadir_screen'] else 'fail < ' + s5mod.format_threshold_number(bpr15_nadir_thr, 2) + ' mM'})"
                        for row in bpr15_rows
                    )
                    + "), showing single-point t50 cannot certify tail safety."
                ),
            },
            "piecewise_zc_default_discontinuity_at_170um": {
                "h_169p9_um_t50_min": float(disc["h_169p9_um_t50_min"]),
                "h_170p0_um_t50_min": float(disc["h_170p0_um_t50_min"]),
                "jump_min": float(disc["jump_min"]),
                "note": str(disc["note"]),
            },
            "hardcoded_240_step_cap_triggered_at_dt_0p5s": bool(
                lim["hardcoded_240_step_cap_triggered_at_dt_0p5s"]
            ),
            "stops_at_t50_omits_t90_and_tail": bool(lim["stops_at_t50_omits_t90_and_tail"]),
        },
        "prospective_lane": prospective_summary,
    }


def _extract_exact_and_verified_transport(
    stage5: Mapping[str, Any],
    claim_by_id: Mapping[str, Mapping[str, Any]],
    exact_claim_ids: Sequence[str],
    arm_ctx: Mapping[str, Any],
    as_of_date: str,
) -> Dict[str, Any]:
    tc = s5mod.extract_and_validate_stage5_threshold_contract(stage5)
    analytic = stage5["analytic_fourier_limiting_cases"]
    dir_clean = analytic["dirichlet_clean_uniform_slab_H120um"]
    robin_10 = analytic["robin_10um_fibrin_uniform_slab_H120um"]
    unilat = analytic["unilateral_top_adiabatic_uniform_slab_H120um"]
    unilat_robin = analytic["unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um"]
    fast_diff = analytic["reaction_limited_fast_diffusion_asymptote_1000xD"]

    het = stage5["heterogeneous_3d_direct_crosscheck"]
    asym = het["asymmetric_bilayer_adiabatic_robin_crosscheck"]
    conv = stage5["mesh_and_timestep_convergence_study"]
    cons = stage5["dimensional_and_conservation_verification"]["mass_and_flux_conservation"]

    cards = [
        _build_claim_display_card(
            claim_by_id[cid],
            primary_section="exact_matches_and_verified_transport",
            arm_ctx=arm_ctx,
            as_of_date=as_of_date,
        )
        for cid in exact_claim_ids
    ]

    analytic_limits = [
        {
            "case_id": "dirichlet_clean_uniform_slab_H120um",
            "analytic_t50_min": float(dir_clean["exact_analytic"]["t50_analytic_min"]),
            "fvm_nz48_t50_min": float(dir_clean["fvm_nz_refinement"][-1]["t50_3d_fvm_min"]),
            "abs_error_min": float(
                dir_clean["fvm_nz_refinement"][-1]["abs_error_vs_analytic_min"]
            ),
            "within_analytic_tol": bool(dir_clean["within_analytic_tol"]),
        },
        {
            "case_id": "robin_10um_fibrin_uniform_slab_H120um",
            "analytic_t50_min": float(robin_10["exact_analytic"]["t50_analytic_min"]),
            "fvm_nz48_t50_min": float(robin_10["fvm_nz48_t50_min"]),
            "abs_error_min": float(robin_10["abs_error_vs_analytic_min"]),
            "within_analytic_tol": bool(robin_10["within_analytic_tol"]),
        },
        {
            "case_id": "unilateral_top_adiabatic_uniform_slab_H120um",
            "analytic_t50_min": float(unilat["exact_analytic"]["t50_analytic_min"]),
            "fvm_nz48_t50_min": float(unilat["fvm_nz48_t50_min"]),
            "abs_error_min": float(unilat["abs_error_vs_analytic_min"]),
            "within_analytic_tol": bool(unilat["within_analytic_tol"]),
        },
        {
            "case_id": "unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um",
            "analytic_t50_min": float(unilat_robin["exact_analytic"]["t50_analytic_min"]),
            "fvm_nz48_t50_min": float(unilat_robin["fvm_nz48_t50_min"]),
            "abs_error_min": float(unilat_robin["abs_error_vs_analytic_min"]),
            "within_analytic_tol": bool(unilat_robin["within_analytic_tol"]),
        },
    ]
    s5_claim = stage5["stage5_conditional_model_claim_record"]
    s5_cq = s5_claim["evidence_payload"]["computed_quantities"]
    s5_all_passed = bool(stage5["all_verification_checks_passed"])
    s5_failed_checks = list(stage5.get("failed_verification_checks") or [])
    s5_open_adv_items = [
        {
            "finding_id": str(item["finding_id"]),
            "finding": str(item["finding"]),
            "origin_run_key": str(item["origin_run_key"]),
            "origin_assessment_key": str(item["origin_assessment_key"]),
            "status": str(item["status"]),
            "display_note": str(item.get("display_note") or "Earlier concern still open."),
        }
        for item in (s5_claim.get("open_adverse_findings") or [])
        if isinstance(item, Mapping) and item.get("status") == "OPEN"
    ]
    s5_has_open_adverse = _claim_has_open_concern(s5_claim)
    s5_is_current = (s5_claim["state"]["freshness"] == "current")
    transport_verified = s5_all_passed and (not s5_has_open_adverse) and s5_is_current
    ana_disp = s5mod.format_threshold_number(float(tc["analytic_tol_min"]), 2)
    solv_disp = s5mod.format_threshold_number(float(tc["solver_agreement_tol_min"]), 2)

    if transport_verified:
        section_title = "Exact specification matches & verified existing transport calculation"
        epistemic_scope_note = (
            "Exact matches verify file digests, topology invariants, and declared construct "
            "coherence only — never biological efficacy or clinical safety. Transport "
            "verification is synthetic model evidence checking OpenIslet's existing 3D FVM "
            "solver against independent analytic, spectral, and BDF2 solvers under threshold "
            f"contract {tc['contract_version']} (analytic_tol={ana_disp} min, "
            f"solver_tol={solv_disp} min); a new coupled multiphysics "
            "rewrite remains explicitly deferred."
        )
        verification_status = "verified_within_tolerance"
        transport_failure_disclosure: Optional[Dict[str, Any]] = None
    elif not s5_is_current:
        section_title = "Exact specification matches (existing transport verification STALE — see unresolved)"
        epistemic_scope_note = (
            f"WARNING: Stage 5 transport verification is STALE ({s5_claim['state']['freshness']}); "
            f"{s5_claim['claim_id']} has been routed to unresolved_live_concerns pending reassessment. "
            "Exact matches below verify file digests, topology invariants, and declared construct "
            "coherence only — never biological efficacy or clinical safety."
        )
        verification_status = "withheld_stale_reassessment"
        transport_failure_disclosure = {
            "claim_id": str(s5_claim["claim_id"]),
            "finding": str(s5_claim["state"]["finding"]),
            "verification_status": verification_status,
            "current_numerical_checks_passed": s5_all_passed,
            "failed_verification_checks": s5_failed_checks,
            "open_adverse_finding_ids": [x["finding_id"] for x in s5_open_adv_items],
            "open_prior_adverse_findings": s5_open_adv_items,
            "summary": str(s5_claim.get("display_prose") or s5_claim["claim_statement"]),
            "claim_statement": str(s5_claim["claim_statement"]),
            "anchor": f"#{str(s5_claim['claim_id']).lower()}",
            "primary_section": "unresolved_live_concerns",
        }
    elif not s5_all_passed:
        fail_reason_list = ", ".join(s5_failed_checks) if s5_failed_checks else str(s5_claim["state"]["finding"])
        section_title = "Exact specification matches (existing transport verification FAILED — see unresolved)"
        epistemic_scope_note = (
            f"WARNING: Stage 5 independent transport verification FAILED ({fail_reason_list}); "
            f"{s5_claim['claim_id']} has been routed to unresolved_live_concerns. "
            "Exact matches below verify file digests, topology invariants, and declared construct "
            "coherence only — never biological efficacy or clinical safety."
        )
        verification_status = "failed_independent_verification"
        transport_failure_disclosure = {
            "claim_id": str(s5_claim["claim_id"]),
            "finding": str(s5_claim["state"]["finding"]),
            "verification_status": verification_status,
            "current_numerical_checks_passed": False,
            "failed_verification_checks": s5_failed_checks,
            "open_adverse_finding_ids": [x["finding_id"] for x in s5_open_adv_items],
            "open_prior_adverse_findings": s5_open_adv_items,
            "summary": str(s5_claim.get("display_prose") or s5_claim["claim_statement"]),
            "claim_statement": str(s5_claim["claim_statement"]),
            "anchor": f"#{str(s5_claim['claim_id']).lower()}",
            "primary_section": "unresolved_live_concerns",
        }
    else:
        open_id_list = ", ".join(x["finding_id"] for x in s5_open_adv_items)
        section_title = "Exact specification matches (existing transport has OPEN earlier adverse concerns — see unresolved)"
        epistemic_scope_note = (
            f"WARNING: While today's 18 numerical transport checks passed under {tc['contract_version']} "
            f"(analytic_tol={ana_disp} min, solver_tol={solv_disp} min), {len(s5_open_adv_items)} earlier OPEN "
            f"adverse finding(s) ({open_id_list}) remain undischarged without a verified LinkedDisposition; "
            f"{s5_claim['claim_id']} remains routed to unresolved_live_concerns. "
            "Exact matches below verify file digests, topology invariants, and declared construct "
            "coherence only — never biological efficacy or clinical safety."
        )
        verification_status = "open_adverse_concern_unresolved"
        transport_failure_disclosure = {
            "claim_id": str(s5_claim["claim_id"]),
            "finding": str(s5_claim["state"]["finding"]),
            "verification_status": verification_status,
            "current_numerical_checks_passed": True,
            "failed_verification_checks": s5_failed_checks,
            "open_adverse_finding_ids": [x["finding_id"] for x in s5_open_adv_items],
            "open_prior_adverse_findings": s5_open_adv_items,
            "summary": str(s5_claim.get("display_prose") or s5_claim["claim_statement"]),
            "claim_statement": str(s5_claim["claim_statement"]),
            "anchor": f"#{str(s5_claim['claim_id']).lower()}",
            "primary_section": "unresolved_live_concerns",
        }

    return {
        "section_title": section_title,
        "epistemic_scope_note": epistemic_scope_note,
        "synthetic_model_evidence": bool(stage5["synthetic_model_evidence"]),
        "new_coupled_multiphysics_rewrite_deferred": bool(
            stage5["new_coupled_multiphysics_rewrite_deferred"]
        ),
        "transport_failure_disclosure": transport_failure_disclosure,
        "claims": cards,
        "transport_verification_summary": {
            "claim_id": s5_claim["claim_id"],
            "synthetic_model_evidence": True,
            "threshold_contract": dict(tc),
            "all_verification_checks_passed": s5_all_passed,
            "verification_status": verification_status,
            "failed_verification_checks": s5_failed_checks,
            "open_prior_adverse_findings": s5_open_adv_items,
            "transport_failure_disclosure": transport_failure_disclosure,
            "max_uniform_spectral_diff_min": float(s5_cq["max_uniform_spectral_diff_min"]),
            "max_uniform_bdf2_diff_min": float(s5_cq["max_uniform_bdf2_diff_min"]),
            "analytic_fourier_limits_verified_count": sum(
                1 for lim in analytic_limits if lim["within_analytic_tol"]
            ),
            "analytic_limits": analytic_limits,
            "reaction_limited_fast_diffusion_asymptote": {
                "exact_asymptote_t50_min": float(fast_diff["exact_asymptote_t50_min"]),
                "fvm_t50_min": float(fast_diff["fvm_t50_min"]),
                "abs_error_min": float(fast_diff["abs_error_min"]),
                "within_analytic_tol": bool(fast_diff["within_analytic_tol"]),
            },
            "asymmetric_3d_bilayer_spectral_and_bdf2_crosscheck": {
                "openislet_fvm_t50_min": float(asym["openislet_fvm_t50_min"]),
                "independent_3d_spectral_t50_min": float(
                    asym["independent_direct_3d"]["t50_independent_direct_3d_min"]
                ),
                "independent_3d_bdf2_t50_min": float(
                    asym["independent_direct_3d"]["t50_independent_3d_bdf2_min"]
                ),
                "independent_3d_spectral_t90_min": float(
                    asym["independent_direct_3d"]["t90_independent_direct_3d_min"]
                ),
                "independent_3d_bdf2_t90_min": float(
                    asym["independent_direct_3d"]["t90_independent_3d_bdf2_min"]
                ),
                "t50_abs_diff_min": float(asym["t50_abs_diff_min"]),
                "bdf2_t50_abs_diff_min": float(asym["bdf2_t50_abs_diff_min"]),
                "within_solver_tol": bool(asym["within_solver_tol"]),
                "ss_rel_mass_balance_error": float(
                    asym["independent_direct_3d"]["ss_rel_mass_balance_error"]
                ),
            },
            "mesh_and_bdf2_convergence": {
                "case": str(conv["case"]),
                "spatial_t50_spread_min": float(conv["spatial_t50_spread_min"]),
                "spatial_t90_spread_min": float(conv["spatial_t90_spread_min"]),
                "all_conservation_bounds_passed": bool(cons["all_conservation_bounds_passed"]),
                "max_independent_bdf2_cum_rel_mbe": float(cons["max_independent_bdf2_cum_rel_mbe"]),
            },
            "valid_domain_crosschecks_count": len(
                stage5["valid_domain_fvm_and_independent_crosschecks"]
            ),
        },
    }


def _build_coherence_surface_view(
    *,
    projection: Mapping[str, Any],
    study_denominators: Mapping[str, Any],
    display_sections: Mapping[str, Any],
    exclusions: Sequence[str],
    odds_snapshot_sha256: str,
) -> Dict[str, Any]:
    """Build the canonical cross-surface coherence summary shared by page and MCP views."""
    return {
        "release_generation": projection["release_generation"],
        "registry_sha256": projection["registry_sha256"],
        "projection_sha256": projection["projection_sha256"],
        "odds_snapshot_sha256": odds_snapshot_sha256,
        "live_odds_delta_pp": 0.0,
        "release_authorizing": False,
        "studies": study_denominators["ring1_raw_studies"],
        "ceg_studies": study_denominators["ceg_studies"],
        "counts": {
            "total_claims": len(projection["public_rows"]),
            "required_applicable_denominator": projection["required_applicable_denominator"],
            "coverage_current": projection["coverage_counts"]["current"],
            "projection_open_concerns": projection["coverage_counts"]["open_concerns"],
            "projection_what_is_still_unresolved": len(projection["what_is_still_unresolved"]),
            "unresolved_live_concerns": len(
                display_sections["unresolved_live_concerns"]["claims"]
            ),
            "refusal_boundary_demonstrations": len(
                display_sections["refusal_boundary_demonstrations"]["claims"]
            ),
            "retrospective_cases": len(
                display_sections["where_models_still_miss_and_retrospective_cases"][
                    "retrospective_cases"
                ]
            ),
            "eligible_quantitative_replays": display_sections[
                "where_models_still_miss_and_retrospective_cases"
            ]["eligible_quantitative_replays"],
            "original_misses_logged": display_sections[
                "where_models_still_miss_and_retrospective_cases"
            ]["original_misses_logged"],
            "prospective_registered_predictions": display_sections[
                "where_models_still_miss_and_retrospective_cases"
            ]["prospective_lane"]["registered_predictions_count"],
            "exact_and_transport_claims": len(
                display_sections["exact_matches_and_verified_transport"]["claims"]
            ),
            "forbidden_arm_gate_pairs": display_sections["missing_applicable_evidence_and_withheld"][
                "forbidden_arm_gate_pairs"
            ]["count"],
            "unlisted_arm_gate_pairs": display_sections["missing_applicable_evidence_and_withheld"][
                "unlisted_arm_gate_pairs"
            ]["count"],
            "studies": study_denominators["ring1_raw_studies"],
            "ring1_active_deduplicated": study_denominators["ring1_active_deduplicated"],
            "ring1_active_empirical": study_denominators["ring1_active_empirical"],
            "ring1_strict_peer_reviewed_empirical": study_denominators[
                "ring1_strict_peer_reviewed_empirical"
            ],
            "ring1_excluding_flagged_non_empirical_active": study_denominators[
                "ring1_excluding_flagged_non_empirical_active"
            ],
            "ring1_excluding_flagged_non_empirical_strict_peer_reviewed": study_denominators[
                "ring1_excluding_flagged_non_empirical_strict_peer_reviewed"
            ],
            "ceg_studies": study_denominators["ceg_studies"],
            "cegStudies": study_denominators["ceg_studies"],
        },
        "exclusions": list(exclusions),
    }


def build_stage7_public_snapshot(
    *,
    openislet_root: Optional[Path] = None,
    stage1_path: Path = DEFAULT_STAGE1_SNAPSHOT,
    stage4_path: Path = DEFAULT_STAGE4_LEDGER,
    stage5_path: Path = DEFAULT_STAGE5_REPORT,
    stage6_path: Path = DEFAULT_STAGE6_REPORT,
) -> Dict[str, Any]:
    """Assemble and strictly validate the unified Stage 7 immutable public snapshot."""
    root = (openislet_root if openislet_root is not None else default_openislet_root()).resolve()

    fresh = verify_upstream_freshness(
        openislet_root=root,
        stage1_path=stage1_path,
        stage4_path=stage4_path,
        stage5_path=stage5_path,
        stage6_path=stage6_path,
    )
    s1 = fresh["stage1"]
    s4 = fresh["stage4"]
    s5 = fresh["stage5"]
    s6 = fresh["stage6"]
    odds_payload_before = fresh["odds_payload_before"]

    # ASTRA-R01-01: Load the exact 1,036-file public bundle allowlist dynamically from OpenIslet/manifest.json.
    public_allowlist = cs.load_public_bundle_allowlist(root)

    # Gather strictly PUBLIC-eligible claim records:
    # 24 public Stage-4 records (private_local_only CLM-S4-CONTRA-03-CLAUDE-MD stays in private ledger only!)
    # + 1 Stage-5 + 3 Stage-6 = 28 unified public claims.
    stage4_all_claims = list(s4["claim_records"])
    stage4_claims: List[Dict[str, Any]] = []
    stage4_excluded_private: List[str] = []
    for rec in stage4_all_claims:
        perm_rec = rec.get("publication_permission") or {}
        prov_rec = rec.get("provenance") or {}
        if perm_rec.get("permitted") is False and prov_rec.get("rights_status") == "private_local_only":
            stage4_excluded_private.append(str(rec.get("claim_id") or ""))
            continue
        stage4_claims.append(rec)

    # Validate Stage-5 transport verification AND Stage-6 worked cases fail-closed BEFORE
    # concatenating upstream records (ASTRA-R02-09, R03-03, R03-06, R04-01, R04-02 & R06-03).
    validate_stage5_transport_consistency(s5, openislet_root=root)
    recomputed_stage6_elig = validate_stage6_case_consistency(s6)

    stage5_claim = s5["stage5_conditional_model_claim_record"]
    stage6_claims = [wc["claim_record"] for wc in s6["worked_cases"]]
    all_claims: List[Dict[str, Any]] = stage4_claims + [stage5_claim] + stage6_claims

    if len(stage4_claims) != 24 or len(stage6_claims) != 3 or len(all_claims) != 28:
        raise ValueError(
            f"Expected 24+1+3=28 public-eligible claim records (after private_local_only exclusion), got "
            f"{len(stage4_claims)}+1+{len(stage6_claims)}={len(all_claims)} (excluded={stage4_excluded_private})"
        )

    # Validate per-type upstream record facts against live disk BEFORE unification (ASTRA-R02-04).
    validate_upstream_record_facts_against_live_disk(
        all_claims,
        openislet_root=root,
        registry_live_doc=fresh["registry_live_doc"],
    )

    # Strict validation on EVERY public claim record via Draft 2020-12 strict schema,
    # checks_schema_v1.validate_claim_record(require_evidence_payload=True, public_allowlist=...),
    # and evaluate_publication_permission (Rule C3 + exact 1,036-file public allowlist gate).
    draft_validator = jsonschema.Draft202012Validator(cs.CLAIM_RECORD_JSON_SCHEMA_V1_STRICT)
    seen_ids: Set[str] = set()
    claim_by_id: Dict[str, Dict[str, Any]] = {}
    counts_by_evidence_type: Dict[str, int] = {}
    counts_by_finding: Dict[str, int] = {}
    counts_by_execution: Dict[str, int] = {}

    for rec in all_claims:
        cid = str(rec.get("claim_id") or "").strip()
        if not cid:
            raise ValueError("Encountered claim record with empty claim_id")
        if cid in seen_ids:
            raise ValueError(f"Duplicate claim_id detected during Stage 7 unification: {cid!r}")
        seen_ids.add(cid)

        schema_errors = [err.message for err in draft_validator.iter_errors(rec)]
        if schema_errors:
            raise ValueError(
                f"Draft 2020-12 strict schema validation failed for {cid}: {schema_errors[:3]}"
            )

        val = cs.validate_claim_record(
            rec,
            require_evidence_payload=True,
            public_allowlist=public_allowlist,
        )
        if not val["valid"]:
            raise ValueError(f"validate_claim_record failed for {cid}: {val['errors']}")

        raw_digs = (rec.get("inputs") or {}).get("raw_source_digests")
        perm = cs.evaluate_publication_permission(
            rec.get("provenance") or {},
            public_text_fields=cs._extract_public_text_fields(rec),
            raw_source_digests=raw_digs,
            public_allowlist=public_allowlist,
            claim_record=rec,
        )
        if not perm["permitted"]:
            raise ValueError(
                f"Rule C3 / public-allowlist publication_permission denied for public claim {cid}: {perm['reasons']}"
            )

        if rec.get("live_odds_delta_pp") != 0.0 or isinstance(rec.get("live_odds_delta_pp"), bool):
            raise ValueError(f"Claim {cid} violates +0.00 pp live_odds_delta_pp isolation")
        if rec.get("odds_mutation_permitted") is not False:
            raise ValueError(f"Claim {cid} violates odds_mutation_permitted == False")

        claim_by_id[cid] = rec
        ev_type = rec["evidence_type"]
        fnd = rec["state"]["finding"]
        exe = rec["state"]["execution"]
        counts_by_evidence_type[ev_type] = counts_by_evidence_type.get(ev_type, 0) + 1
        counts_by_finding[fnd] = counts_by_finding.get(fnd, 0) + 1
        counts_by_execution[exe] = counts_by_execution.get(exe, 0) + 1

    # Verify known claim inventory covers all 28 unified public claims with zero unknown/dropped records.
    known_inventory = (
        set(UNRESOLVED_DEFAULT_CLAIM_IDS)
        | set(RETROSPECTIVE_CLAIM_IDS)
        | set(EXACT_AND_TRANSPORT_DEFAULT_CLAIM_IDS)
        | set(REFUSAL_BOUNDARY_CLAIM_IDS)
    )
    if known_inventory != seen_ids:
        missing_in_sections = sorted(seen_ids - known_inventory)
        extra_in_sections = sorted(known_inventory - seen_ids)
        raise ValueError(
            f"Primary display section inventory mismatch: missing={missing_in_sections}, "
            f"extra={extra_in_sections}"
        )

    # Check Stage 1, 4, 5, 6 global safety invariants (strict non-bool 0.0 checks).
    for stage_label, stage_doc in (("stage1", s1), ("stage4", s4), ("stage5", s5), ("stage6", s6)):
        if isinstance(stage_doc.get("live_odds_delta_pp"), bool) or stage_doc.get("live_odds_delta_pp") != 0.0:
            raise ValueError(f"{stage_label} violated live_odds_delta_pp == 0.0")
        if stage_doc.get("release_authorizing") is not False:
            raise ValueError(f"{stage_label} violated release_authorizing == False")
        if isinstance(stage_doc.get("gpu_spend_usd"), bool) or stage_doc.get("gpu_spend_usd") != 0.0:
            raise ValueError(f"{stage_label} violated gpu_spend_usd == 0.0")
    if s5.get("synthetic_model_evidence") is not True:
        raise ValueError("stage5 violated synthetic_model_evidence == True")

    registry_sha256 = str(s4["registry_sha256"])
    # ASTRA-R03-01 & ASTRA-R04-03: Derive public_bundle_latest_decision, release_generation, AND
    # CONTRA-01 live parity STRICTLY from ONE source-bound public decision engine inside the
    # 1,036-file allowlist (NEVER from excluded docs/PROJECT-DECISIONS-LOG.md!).
    pub_dec_eval = r1.evaluate_public_decision_declarations(root, public_allowlist)
    public_bundle_latest_decision = str(pub_dec_eval["authoritative_public_latest"])
    if s1.get("public_bundle_latest_decision") != public_bundle_latest_decision:
        raise ValueError(
            f"STAGE1_PUBLIC_DECISION_MISMATCH: stage1={s1.get('public_bundle_latest_decision')!r} "
            f"!= live={public_bundle_latest_decision!r}"
        )
    if s4.get("public_bundle_latest_decision") != public_bundle_latest_decision:
        raise ValueError(
            f"STAGE4_PUBLIC_DECISION_MISMATCH: stage4={s4.get('public_bundle_latest_decision')!r} "
            f"!= live={public_bundle_latest_decision!r}"
        )
    expected_release_gen = f"gen-post-audit-{public_bundle_latest_decision.lower()}-{registry_sha256[:12]}"
    release_generation = str(s4["release_generation"])
    if release_generation != expected_release_gen:
        raise ValueError(
            f"STAGE4_PUBLIC_RELEASE_GENERATION_MISMATCH: stage4={release_generation!r} != expected={expected_release_gen!r}"
        )

    c1_rec = claim_by_id.get("CLM-S4-CONTRA-01-DEC166-167")
    if not isinstance(c1_rec, Mapping):
        raise ValueError("STAGE7_MISSING_CONTRA01_CLAIM")
    c1_inp_cf = (c1_rec.get("inputs") or {}).get("consumed_fields") or {}
    c1_ep = c1_rec.get("evidence_payload") or {}
    c1_subj = c1_rec.get("subject") or {}
    c1_state = c1_rec.get("state") or {}
    c1_exp_finding = "contradicts_spec" if pub_dec_eval["contradiction_detected"] else "matches_spec"
    if (
        c1_inp_cf.get("authoritative_public_latest") != public_bundle_latest_decision
        or (c1_ep.get("expected_summary") or {}).get("all_public_surfaces_latest_decision")
        != public_bundle_latest_decision
        or c1_subj.get("product_revision") != public_bundle_latest_decision
    ):
        raise ValueError(
            f"STAGE7_CONTRA01_PUBLIC_DECISION_MISMATCH: release={public_bundle_latest_decision!r}, "
            f"consumed={c1_inp_cf.get('authoritative_public_latest')!r}, "
            f"expected_summary={(c1_ep.get('expected_summary') or {}).get('all_public_surfaces_latest_decision')!r}, "
            f"subject_rev={c1_subj.get('product_revision')!r}"
        )
    if (
        dict(c1_ep.get("observed_summary") or {}) != pub_dec_eval["release_declarations"]
        or list(c1_ep.get("surfaces_compared") or []) != pub_dec_eval["surfaces_compared"]
        or sorted(c1_ep.get("mismatched_items") or []) != pub_dec_eval["lagging_surfaces"]
        or c1_ep.get("checked_object_count") != pub_dec_eval["checked_surface_count"]
        or c1_ep.get("matched_count") != pub_dec_eval["matched_surface_count"]
        or c1_ep.get("contradiction_count") != pub_dec_eval["lagging_surface_count"]
        or c1_state.get("finding") != c1_exp_finding
    ):
        raise ValueError(
            f"STAGE7_CONTRA01_LIVE_DECLARATION_PARITY_MISMATCH: finding={c1_state.get('finding')!r} "
            f"!= expected={c1_exp_finding!r}, lagging={c1_ep.get('mismatched_items')!r} "
            f"!= live={pub_dec_eval['lagging_surfaces']!r}"
        )
    as_of_date = str(s1["registry_and_source_pins"]["registry_versioning"].get("last_updated") or "unknown")

    # Build unified public projection through checks_schema_v1.build_public_projection (allowlist-locked!).
    projection = cs.build_public_projection(
        release_generation=release_generation,
        registry_sha256=registry_sha256,
        records=all_claims,
        require_evidence_payload=True,
        public_allowlist=public_allowlist,
    )
    if len(projection["public_rows"]) != len(all_claims):
        raise ValueError(
            f"Unified projection dropped public rows unexpectedly: {len(projection['public_rows'])} != {len(all_claims)}"
        )

    arm_ctx = _build_arm_binding_context(s1)

    # Dynamically route every claim into its primary display section from LIVE claim state.
    refusal_ids: List[str] = list(REFUSAL_BOUNDARY_CLAIM_IDS)
    retro_ids: List[str] = list(RETROSPECTIVE_CLAIM_IDS)
    unresolved_by_subgroup: Dict[str, List[str]] = {
        sub_id: [] for sub_id, _, _ in UNRESOLVED_SUBGROUP_ORDER
    }
    subgroup_lookup: Dict[str, str] = {
        cid: sub_id for sub_id, _, sub_cids in UNRESOLVED_SUBGROUP_ORDER for cid in sub_cids
    }
    exact_and_transport_ids: List[str] = []

    # Preserve deterministic ordering: evaluate default exact/transport claims first, then default unresolved.
    for cid in EXACT_AND_TRANSPORT_DEFAULT_CLAIM_IDS:
        rec = claim_by_id[cid]
        if cid == STAGE5_TRANSPORT_CLAIM_ID:
            if (
                rec["state"]["applicability"] in cs.APPLICABLE_STATES
                and not _claim_has_open_concern(rec)
                and rec["state"]["execution"] == "completed"
                and rec["state"]["freshness"] == "current"
            ):
                exact_and_transport_ids.append(cid)
            else:
                unresolved_by_subgroup["regressed_exact_or_transport_checks"].append(cid)
        else:
            if _is_clean_favourable_claim(rec):
                exact_and_transport_ids.append(cid)
            else:
                unresolved_by_subgroup["regressed_exact_or_transport_checks"].append(cid)

    for cid in UNRESOLVED_DEFAULT_CLAIM_IDS:
        rec = claim_by_id[cid]
        if _is_clean_favourable_claim(rec):
            exact_and_transport_ids.append(cid)
        else:
            unresolved_by_subgroup[subgroup_lookup[cid]].append(cid)

    # Verify exact 4-way dynamic partition covers all 28 unified public claims with zero overlap or omission.
    unresolved_ids_flat = [
        cid for sub_id, _, _ in UNRESOLVED_SUBGROUP_ORDER for cid in unresolved_by_subgroup[sub_id]
    ]
    dynamic_sets = {
        "unresolved_live_concerns": set(unresolved_ids_flat),
        "where_models_still_miss_and_retrospective_cases": set(retro_ids),
        "exact_matches_and_verified_transport": set(exact_and_transport_ids),
        "refusal_boundary_demonstrations": set(refusal_ids),
    }
    union_assigned: Set[str] = set()
    for sec_name, id_set in dynamic_sets.items():
        overlap = union_assigned & id_set
        if overlap:
            raise ValueError(f"Dynamic display section overlap in {sec_name}: {sorted(overlap)}")
        union_assigned |= id_set
    if union_assigned != seen_ids:
        raise ValueError(
            f"Dynamic display section partition mismatch: missing={sorted(seen_ids - union_assigned)}, "
            f"extra={sorted(union_assigned - seen_ids)}"
        )

    # Build the 5 explicitly separated display sections.
    unresolved_subgroups: List[Dict[str, Any]] = []
    unresolved_flat_cards: List[Dict[str, Any]] = []
    for sub_id, sub_title, _ in UNRESOLVED_SUBGROUP_ORDER:
        sub_cids = unresolved_by_subgroup[sub_id]
        if not sub_cids:
            continue
        cards = [
            _build_claim_display_card(
                claim_by_id[cid],
                primary_section="unresolved_live_concerns",
                arm_ctx=arm_ctx,
                as_of_date=as_of_date,
            )
            for cid in sub_cids
        ]
        unresolved_subgroups.append(
            {
                "subgroup_id": sub_id,
                "title": sub_title,
                "count": len(cards),
                "claim_ids": list(sub_cids),
                "claims": cards,
            }
        )
        unresolved_flat_cards.extend(cards)

    n_holds = len(unresolved_by_subgroup["active_open_holds"])
    n_contra = len(unresolved_by_subgroup["live_repository_contradictions"])
    n_p04 = len(unresolved_by_subgroup["common_mode_safeguard_failure"])
    n_bench = len(unresolved_by_subgroup["failed_benchmarks"])
    n_warns = len(unresolved_by_subgroup["governed_warnings"])
    n_pending = len(unresolved_by_subgroup["pending_cross_obligation_and_unverified_runs"])
    n_regressed = len(unresolved_by_subgroup["regressed_exact_or_transport_checks"])

    unresolved_summary_parts = [
        f"{n_holds} active legal/wet-lab holds (GATE-46..52)",
        f"{n_contra} live repository contradictions",
        f"{n_p04} common-mode dual-switch dependency (P0-4 PGK1_300)",
        f"{n_bench} failed pre-registered benchmark",
        f"{n_warns} governed precautionary warnings (GY-037/042/043/044)",
        f"{n_pending} pending cross-obligation / unverified GPU run records",
    ]
    if n_regressed:
        unresolved_summary_parts.append(f"{n_regressed} regressed exact/transport checks")

    display_sections: Dict[str, Any] = {
        "unresolved_live_concerns": {
            "section_title": "What is still unresolved?",
            "section_summary": (
                "Adverse-first register of "
                + ", ".join(unresolved_summary_parts)
                + ". Refusal-boundary test probes are strictly separated below so they cannot be "
                "mistaken for live discrepancies."
            ),
            "stage1_tracked_open_holds_total": len(s1["open_holds"]),
            "claims_count": len(unresolved_flat_cards),
            "subgroups": unresolved_subgroups,
            "claims": unresolved_flat_cards,
        },
        "missing_applicable_evidence_and_withheld": _extract_missing_and_withheld(
            s1, claim_by_id, fresh["registry_live_doc"]
        ),
        "where_models_still_miss_and_retrospective_cases": _extract_where_models_miss_and_retrospective(
            s5, s6, claim_by_id, arm_ctx, as_of_date, recomputed_elig=recomputed_stage6_elig
        ),
        "exact_matches_and_verified_transport": _extract_exact_and_verified_transport(
            s5, claim_by_id, exact_and_transport_ids, arm_ctx, as_of_date
        ),
        "refusal_boundary_demonstrations": {
            "section_title": "Refusal-boundary demonstrations (synthetic fail-closed guard probes)",
            "section_summary": (
                f"Explicitly separated from live repository discrepancies. These {len(refusal_ids)} records "
                "prove that P0-1, P0-2, and P0-3 refuse invalid cross-revision composites, forbidden "
                "allogeneic R4-Open combinations, and overclaimed diploid genome-integrity labels."
            ),
            "is_live_repository_discrepancy": False,
            "claims_count": len(refusal_ids),
            "claims": [
                _build_claim_display_card(
                    claim_by_id[cid],
                    primary_section="refusal_boundary_demonstrations",
                    arm_ctx=arm_ctx,
                    as_of_date=as_of_date,
                )
                for cid in refusal_ids
            ],
        },
    }

    study_denominators = _extract_study_denominators(s1)
    design_catalog_summary = _extract_design_catalog_summary(s1)

    mw = display_sections["missing_applicable_evidence_and_withheld"]
    wm = display_sections["where_models_still_miss_and_retrospective_cases"]
    canonical_exclusions: List[str] = [
        "No candidate design has been tested in a wet lab or clinical trial yet.",
        "Every check on /checks v1 carries +0.00 pp live computational odds impact and grants zero biological or clinical release authorization.",
        _cellgemma_exclusion(mw["withheld_cellgemma_column"]),
        "Rule C3 quarantined non-commercial resources receive zero public claim rows, zero counts, zero private hashes, and zero derived statuses.",
        (
            f"{mw['forbidden_arm_gate_pairs']['count']}/{mw['arm_gate_matrix_total_pairs']} forbidden and "
            f"{mw['unlisted_arm_gate_pairs']['count']}/{mw['arm_gate_matrix_total_pairs']} unlisted arm-gate pairs "
            "are surfaced explicitly and never collapsed into passing coverage."
        ),
        (
            f"Retrospective cases carry '{wm['replay_banner']}' "
            f"({wm['eligible_quantitative_replays']} eligible quantitative replays; pooled hit rate prohibited); "
            f"prospective lane has {wm['prospective_lane']['registered_predictions_count']} registered predictions."
        ),
    ]

    # Re-read live odds_snapshot strictly read-only AFTER all Stage 7 computations to prove
    # zero mutation via validate_public_export_bundle.
    reg_after_doc, _ = _read_json_strict(root / "data/protocols/blueprint_spec_registry.json")
    odds_payload_after = reg_after_doc["odds_snapshot"]
    odds_sha_before = cs.canonical_sha256(odds_payload_before)
    odds_sha_after = cs.canonical_sha256(odds_payload_after)

    canonical_surface_view = _build_coherence_surface_view(
        projection=projection,
        study_denominators=study_denominators,
        display_sections=display_sections,
        exclusions=canonical_exclusions,
        odds_snapshot_sha256=odds_sha_after,
    )

    all_display_cards: List[Dict[str, Any]] = (
        list(display_sections["unresolved_live_concerns"]["claims"])
        + [
            rc["claim_card"]
            for rc in display_sections["where_models_still_miss_and_retrospective_cases"]["retrospective_cases"]
        ]
        + list(display_sections["exact_matches_and_verified_transport"]["claims"])
        + list(display_sections["refusal_boundary_demonstrations"]["claims"])
    )

    bundle_verdict = cs.validate_public_export_bundle(
        projection=projection,
        odds_payload_before=odds_payload_before,
        odds_payload_after=odds_payload_after,
        page_view=canonical_surface_view,
        connector_view=json.loads(json.dumps(canonical_surface_view)),
        last_coherent_generation=release_generation,
        expected_records=all_claims,
        expected_studies=study_denominators["ring1_raw_studies"],
        expected_ceg_studies=study_denominators["ceg_studies"],
        expected_exclusions=canonical_exclusions,
        page_claims=all_display_cards,
        connector_claims=all_display_cards,
        public_allowlist=public_allowlist,
    )
    if not bundle_verdict["publication_accepted"]:
        raise RuntimeError(
            f"validate_public_export_bundle REJECTED Stage 7 snapshot: {bundle_verdict['reasons']}"
        )

    # Exact arithmetic reconciliation between the 5 display sections and projection totals (fail-closed).
    unresolved_live_adverse = sum(
        1 for cid in unresolved_ids_flat if _claim_has_open_concern(claim_by_id[cid])
    )
    retro_adverse = sum(
        1 for cid in retro_ids if _claim_has_open_concern(claim_by_id[cid])
    )
    exact_transport_adverse = sum(
        1 for cid in exact_and_transport_ids if _claim_has_open_concern(claim_by_id[cid])
    )
    refusal_demo_adverse = sum(
        1 for cid in refusal_ids if _claim_has_open_concern(claim_by_id[cid])
    )
    primary_sum = (
        len(unresolved_ids_flat)
        + len(retro_ids)
        + len(exact_and_transport_ids)
        + len(refusal_ids)
    )
    open_concerns_sum = (
        unresolved_live_adverse + retro_adverse + exact_transport_adverse + refusal_demo_adverse
    )
    if primary_sum != len(all_claims):
        raise RuntimeError(
            f"Section reconciliation failed: primary_sum={primary_sum} != total={len(all_claims)}"
        )
    if open_concerns_sum != projection["coverage_counts"]["open_concerns"]:
        raise RuntimeError(
            f"Section reconciliation failed: open_concerns_sum={open_concerns_sum} != "
            f"projection.open_concerns={projection['coverage_counts']['open_concerns']}"
        )

    section_reconciliation = {
        "total_unified_claims": len(all_claims),
        "primary_section_counts": {
            "unresolved_live_concerns": len(unresolved_ids_flat),
            "where_models_still_miss_and_retrospective_cases": len(retro_ids),
            "exact_matches_and_verified_transport": len(exact_and_transport_ids),
            "refusal_boundary_demonstrations": len(refusal_ids),
        },
        "primary_section_sum_equals_total": True,
        "projection_open_concerns_total": projection["coverage_counts"]["open_concerns"],
        "projection_open_concerns_breakdown": {
            "live_adverse_findings": unresolved_live_adverse + retro_adverse + exact_transport_adverse,
            "refusal_boundary_probe_adverse_findings": refusal_demo_adverse,
            "sum_matches_projection_open_concerns": True,
        },
        "projection_what_is_still_unresolved_total": len(projection["what_is_still_unresolved"]),
        "matches_spec_exact_claims_count": counts_by_finding.get("matches_spec", 0),
    }

    snapshot: Dict[str, Any] = {
        "schema_version": STAGE7_SNAPSHOT_SCHEMA_VERSION,
        "claim_schema_version": cs.SCHEMA_VERSION,
        "public_export_schema_version": cs.PUBLIC_EXPORT_SCHEMA_VERSION,
        "package_id": PACKAGE_PLACEHOLDER_ID,
        "package_slug": PACKAGE_SLUG,
        "iip_number_status": "UNNUMBERED_PLACEHOLDER_PENDING_OPEN80_LANDING",
        "authority_scope": "READ_ONLY_STAGE7_UNIFIED_IMMUTABLE_PUBLIC_SNAPSHOT",
        "release_generation": release_generation,
        "registry_sha256": registry_sha256,
        "registry_versioning": dict(s1["registry_and_source_pins"]["registry_versioning"]),
        "public_bundle_latest_decision": public_bundle_latest_decision,
        "live_odds_delta_pp": 0.0,
        "odds_mutation_permitted": False,
        "release_authorizing": False,
        "gpu_spend_usd": 0.0,
        "epistemic_notice": (
            "None of OpenIslet's candidate designs has been tested in a wet lab or clinical trial "
            "yet. Every record on /checks v1 is non-authorizing, produces +0.00 pp change to live "
            "computational odds, and separates exact specification checks, governance rules, "
            "synthetic transport models, failed benchmarks, and retrospective case notes."
        ),
        "ui_policy_invariants": {
            "green_clearance_badges_permitted": False,
            "traffic_light_totals_permitted": False,
            "rankings_or_leaderboards_permitted": False,
            "percent_complete_bars_permitted": False,
            "color_only_status_permitted": False,
            "adverse_first_ordering_required": True,
            "text_alongside_color_required": True,
            "replay_banner_required": "No eligible quantitative replay yet",
        },
        "upstream_freshness_and_pins": fresh["pins"],
        "odds_isolation_receipt": {
            "source_path": "data/protocols/blueprint_spec_registry.json#odds_snapshot",
            "odds_snapshot_sha256_before": odds_sha_before,
            "odds_snapshot_sha256_after": odds_sha_after,
            "odds_unchanged": odds_sha_before == odds_sha_after,
            "live_odds_delta_pp": 0.0,
            "release_authorizing": False,
        },
        "study_denominators": study_denominators,
        "design_catalog_summary": design_catalog_summary,
        "claim_summary_counts": {
            "total_claims": len(all_claims),
            "stage4_claims": len(stage4_claims),
            "stage5_claims": 1,
            "stage6_claims": len(stage6_claims),
            "by_evidence_type": dict(sorted(counts_by_evidence_type.items())),
            "by_finding": dict(sorted(counts_by_finding.items())),
            "by_execution": dict(sorted(counts_by_execution.items())),
            "all_strict_draft202012_valid": True,
            "all_publication_permitted": True,
            "rule_c3_leaks_detected": 0,
            "duplicate_claim_ids_detected": 0,
        },
        "section_reconciliation": section_reconciliation,
        "display_sections": display_sections,
        "projection": projection,
        "cross_surface_coherence": {
            "canonical_surface_view": canonical_surface_view,
            "bundle_validation": bundle_verdict,
        },
        "claim_records": all_claims,
    }

    # Cross-runtime deterministic integrity digests (ASTRA-R02-12):
    # BOTH content_integrity_sha256 and portable_payload_sha256 use cross_runtime_canonical_sha256
    # so Python, src/data/checks.ts, and connector/src/core/checks.ts recompute and verify BOTH
    # bit-for-bit at runtime (zero unchecked portable_payload_sha256 reporting!).
    snapshot["content_integrity_sha256"] = cs.cross_runtime_canonical_sha256(snapshot)
    snapshot["portable_payload_sha256"] = cs.cross_runtime_canonical_sha256(snapshot)

    # Deep recursive private-key & excluded-path audit across the entire public snapshot (ASTRA-R02-03)
    snap_priv_keys, snap_priv_paths = cs.scan_record_for_forbidden_private_exports(
        snapshot,
        allow_private_local=False,
        check_excluded_paths=True,
    )
    if snap_priv_keys or snap_priv_paths:
        raise RuntimeError(
            f"Forbidden private keys/paths detected in Stage 7 public snapshot: "
            f"keys={snap_priv_keys[:3]}, paths={snap_priv_paths[:3]}"
        )

    rendered = _render_canonical_json(snapshot)
    if HOST_USER_PATH_MARKER in rendered:
        raise RuntimeError("Host user path leakage detected in Stage 7 public snapshot JSON")
    c3_hits = [pat.pattern for pat in cs.C3_TEXT_LINT_PATTERNS if pat.search(rendered)]
    if c3_hits:
        raise RuntimeError(f"Rule C3 text-lint leakage detected in Stage 7 snapshot: {c3_hits}")
    claude_sha = (s1.get("inspected_file_sha256") or {}).get("CLAUDE.md")
    if (
        (isinstance(claude_sha, str) and claude_sha in rendered)
        or "CLAUDE.md" in rendered
        or "CLM-S4-CONTRA-03-CLAUDE-MD" in rendered
    ):
        raise RuntimeError("Private CLAUDE.md reference/digest or CLM-S4-CONTRA-03 leaked into Stage 7 public snapshot!")
    for priv_label, priv_hash in (fresh.get("internal_private_hashes_excluded_from_public") or {}).items():
        if isinstance(priv_hash, str) and priv_hash in rendered:
            raise RuntimeError(
                f"Aggregate private upstream hash {priv_label} leaked into Stage 7 public snapshot (ASTRA-R02-02)!"
            )

    return snapshot


def build_graveyard_12arm_selector_spec(
    *,
    snapshot: Mapping[str, Any],
    stage1: Mapping[str, Any],
    website_root: Optional[Path] = None,
) -> Dict[str, Any]:
    """Build deterministic patch specification expanding check_against_graveyard from 3 to 12 arms.

    Preserves 100% backward compatibility for A/B/X combinatorial-grid evaluation while
    adding canonical routing for all 12 published Open & Reference arms without fabricating
    combinatorial-grid scores for off-grid designs, and strictly separates Ring-1 (642) vs
    CEG record denominators for the selected registry.
    """
    web_audit = stage1["export_and_cross_surface_contract"]["website_cross_surface_audit"]
    sd = snapshot["study_denominators"]
    dc = snapshot["design_catalog_summary"]
    all_arms = list(dc["open_family"]) + list(dc["reference_family"])
    canonical_12 = [arm["canonical_id"] for arm in all_arms]
    if len(canonical_12) != 12:
        raise ValueError(f"Expected 12 canonical published arms, got {len(canonical_12)}")

    # Optional read-only SHA-256 baseline pin of live connector source files (never written).
    wroot = (website_root if website_root is not None else default_website_root()).resolve()
    target_file_pins: Dict[str, Optional[str]] = {}
    for rel in (
        "connector/src/server.ts",
        "connector/src/core/graveyard.ts",
        "connector/src/core/blueprint.ts",
    ):
        p = wroot / rel
        target_file_pins[rel] = _sha256_file(p) if p.is_file() else None

    core_grid_arms = ("A", "B", "X")
    arm_routing_table: List[Dict[str, Any]] = []
    for arm in all_arms:
        cid = arm["canonical_id"]
        is_grid = cid in core_grid_arms
        arm_routing_table.append(
            {
                "canonical_id": cid,
                "track": arm["track"],
                "tier": arm["tier"],
                "product_id": arm["product_id"],
                "track2_v2_arm_id": arm["track2_v2_arm_id"],
                "combinatorial_grid_evaluated": is_grid,
                "evaluation_mode": (
                    "exact_6axis_grid_plus_offgrid_guardrails"
                    if is_grid
                    else "off_grid_stage0_guardrail_lookup_only"
                ),
                "fabricating_grid_modules_prohibited": not is_grid,
                "allowed_routes": list(arm["allowed_routes"]),
                "archival_non_interchangeable_product_id": arm[
                    "archival_non_interchangeable_product_id"
                ],
                "v090_hygiene_candidate_id": arm["v090_hygiene_candidate_id"],
            }
        )

    web_audit_available = bool(web_audit.get("available"))
    before_enum = list(web_audit.get("mcp_check_against_graveyard_design_enum") or ["A", "B", "X"])
    overview_enum = list(web_audit.get("mcp_get_blueprint_overview_design_enum") or canonical_12)
    observed_overview_keys = dict(web_audit.get("connector_overview_bundle_counts_schema") or {})
    observed_release_keys = dict(web_audit.get("connector_release_bundle_counts_schema") or {})

    spec: Dict[str, Any] = {
        "schema_version": GRAVEYARD_SPEC_SCHEMA_VERSION,
        "package_id": PACKAGE_PLACEHOLDER_ID,
        "package_slug": PACKAGE_SLUG,
        "authority_scope": "READ_ONLY_STAGED_PATCH_SPECIFICATION",
        "release_generation": snapshot["release_generation"],
        "registry_sha256": snapshot["registry_sha256"],
        "snapshot_portable_sha256": snapshot["portable_payload_sha256"],
        "projection_sha256": snapshot["projection"]["projection_sha256"],
        "live_odds_delta_pp": 0.0,
        "release_authorizing": False,
        "target_tool": "check_against_graveyard",
        "current_live_state_observed": {
            "website_audit_available": web_audit_available,
            "check_against_graveyard_design_enum": before_enum,
            "check_against_graveyard_design_enum_count": len(before_enum),
            "get_blueprint_overview_design_enum": overview_enum,
            "get_blueprint_overview_design_enum_count": len(overview_enum),
            "discoverable_vs_executable_selector_gap_present": bool(
                web_audit.get(
                    "mcp_discoverable_vs_executable_selector_gap_still_present",
                    len(before_enum) < len(canonical_12),
                )
            ),
            "target_source_sha256_pins": target_file_pins,
        },
        "target_selector_contract": {
            "before_enum": before_enum,
            "after_enum": canonical_12,
            "after_enum_count": len(canonical_12),
            "normalizer_function": "resolvePublishedDesign (reused from connector/src/core/blueprint.ts)",
            "zod_schema_replacement": "z.preprocess(resolvePublishedDesign, z.enum(PUBLISHED_DESIGNS)).optional()",
            "mixed_offgrid_design_with_grid_modules_policy": (
                "REFUSE_EXPLICIT_ERROR: passing combinatorial-grid `modules` alongside an off-grid "
                "published `design` MUST return an explicit isError problem response rather than "
                "silently ignoring `modules` or fabricating a 6-axis grid score."
            ),
            "backward_compatibility": {
                "core_grid_designs_unchanged": list(core_grid_arms),
                "golden_graveyard_parity_preserved": True,
                "legacy_aliases_resolved": {
                    "Open-Self": "Open-S",
                    "D-Open": "Open-S",
                    "D-Open-v2": "Open-S",
                    "Open-Null": "Open-N",
                    "O-Null": "Open-N",
                    "O-Null-v2": "Open-N",
                    "Open-HLA-C": "Open-C",
                    "X-Open": "Open-C",
                    "X-Open-v2": "Open-C",
                    "Open-Match": "Open-M",
                    "O-Haplo": "Open-M",
                    "O-miR": "O-miR-Open",
                    "Open-miR": "O-miR-Open",
                    "Open-Z": "Arm-Z-Open-EP",
                    "Arm-Z-Open": "Arm-Z-Open-EP",
                    "Islet-X": "X",
                    "Y-v3": "Y",
                    "ISLET1_DESIGN_Y_V3": "Y",
                    "D1": "D",
                    "D1b": "D",
                    "ISLET1_DESIGN_D1B_LEAN_K2": "D",
                    "Arm Z-EnSC": "Z",
                    "Z-EnSC": "Z",
                    "ISLET1_ARM_Z_ENSC_V090": "Z",
                },
                "non_interchangeable_identity_guards": [
                    "Open-S (D-Open-v2) MUST NOT inherit archival ISLET1_OPEN_DOPEN_V1 or alias to Reference D.",
                    "Open-C (X-Open-v2) MUST NOT alias to Reference X; GATE-46 Kyoto/CiRA licence hold stays attached.",
                    "Open-M (ISLET1_OPEN_OHAPLO_V1) preserves track2_v2_arm_id=null without fallback-joining.",
                    "Arm-Z-Open-EP MUST NOT alias to Reference Z (Arm Z-EnSC).",
                    "Reference A (ISLET1_DESIGN_A_V080_REF) MUST NOT silently merge with ISLET1_DESIGN_A_V090_TBP_CANDIDATE.",
                ],
            },
            "arm_routing_table": arm_routing_table,
        },
        "study_denominator_non_conflation_contract": {
            "ring1_raw_studies": sd["ring1_raw_studies"],
            "ring1_active_deduplicated": sd["ring1_active_deduplicated"],
            "ring1_active_empirical": sd["ring1_active_empirical"],
            "ring1_strict_peer_reviewed_empirical": sd["ring1_strict_peer_reviewed_empirical"],
            "ring1_excluding_flagged_non_empirical_active": sd["ring1_excluding_flagged_non_empirical_active"],
            "ring1_excluding_flagged_non_empirical_strict_peer_reviewed": sd[
                "ring1_excluding_flagged_non_empirical_strict_peer_reviewed"
            ],
            "flagged_non_empirical_study_ids": list(
                sd["non_empirical_scope_limit_reconciliation"]["flagged_study_ids"]
            ),
            "ceg_studies": sd["ceg_studies"],
            "ceg_empirical_primary_studies": sd["ceg_empirical_primary_studies"],
            "ring1_must_not_equal_ceg": sd["ring1_raw_studies"] != sd["ceg_studies"],
            "release_json_dual_key_fix": {
                "observed_overview_bundle_keys": observed_overview_keys,
                "observed_release_bundle_keys": observed_release_keys,
                "required_keys_both_surfaces": {
                    "studies": sd["ring1_raw_studies"],
                    "ceg_studies": sd["ceg_studies"],
                    "cegStudies": sd["ceg_studies"],
                },
            },
        },
        "patch_hunks": [
            {
                "file": "connector/src/server.ts",
                "target_symbol": "check_against_graveyard.inputSchema.design",
                "before": "design: z.enum(['A', 'B', 'X']).optional()",
                "after": "design: z.preprocess(resolvePublishedDesign, z.enum(PUBLISHED_DESIGNS)).optional()",
                "behavior_note": (
                    "Delegates A/B/X to checkExact() unchanged; routes the 9 off-grid arms "
                    "(Open-S, Open-N, Open-C, Open-M, O-miR-Open, Arm-Z-Open-EP, Y, D, Z) to "
                    "checkOffGridArmGuardrails() returning combinatorial_grid_evaluated=false "
                    "plus applicable off-grid GY-011..GY-044 Stage-0 guardrails and open holds, "
                    "and refuses calls that combine an off-grid design with combinatorial-grid `modules`."
                ),
            },
            {
                "file": "connector/src/core/graveyard.ts",
                "target_symbol": "ExactInput / checkExact / checkOffGridArmGuardrails",
                "before": "design?: 'A' | 'B' | 'X'",
                "after": "design?: PublishedDesignId (with NAMED_DESIGNS strictly preserved for A/B/X)",
                "behavior_note": (
                    "Keeps evaluateRules() and NAMED_DESIGNS 100% invariant for all 2,160 grid "
                    "stacks so tests/graveyard.contract.test.ts remains bit-identical, while "
                    "adding explicit off-grid arm lookup with zero grid-score fabrication."
                ),
            },
            {
                "file": "connector/src/server.ts",
                "target_symbol": "get_prelab_checks (new read-only tool)",
                "before": "not registered",
                "after": "Registers get_prelab_checks wired to connector/src/core/checks.ts over checks_v1_public_snapshot.json",
                "behavior_note": (
                    "Exposes identical snapshot_portable_sha256, projection_sha256, registry_sha256, "
                    "release_generation, counts, exclusions, and +0.00 pp odds isolation as /checks."
                ),
            },
        ],
    }
    spec["portable_payload_sha256"] = cs.canonical_sha256(spec)

    rendered = _render_canonical_json(spec)
    if HOST_USER_PATH_MARKER in rendered:
        raise RuntimeError("Host user path leakage detected in graveyard_12arm_selector_spec.json")
    c3_hits = [pat.pattern for pat in cs.C3_TEXT_LINT_PATTERNS if pat.search(rendered)]
    if c3_hits:
        raise RuntimeError(
            f"Rule C3 text-lint leakage detected in graveyard_12arm_selector_spec.json: {c3_hits}"
        )
    return spec


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build or verify (--check) the Stage 7 unified immutable /checks v1 public snapshot."
    )
    parser.add_argument("--openislet-root", type=Path, default=default_openislet_root())
    parser.add_argument("--website-root", type=Path, default=default_website_root())
    parser.add_argument("--stage1-snapshot", type=Path, default=DEFAULT_STAGE1_SNAPSHOT)
    parser.add_argument("--stage4-ledger", type=Path, default=DEFAULT_STAGE4_LEDGER)
    parser.add_argument("--stage5-report", type=Path, default=DEFAULT_STAGE5_REPORT)
    parser.add_argument("--stage6-report", type=Path, default=DEFAULT_STAGE6_REPORT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT_PATH)
    parser.add_argument(
        "--overlay-output",
        type=Path,
        default=DEFAULT_OVERLAY_SNAPSHOT_PATH,
        help="Optional byte-identical copy inside stage7_website_overlay/src/data/.",
    )
    parser.add_argument(
        "--graveyard-spec-output",
        type=Path,
        default=DEFAULT_GRAVEYARD_SPEC_PATH,
        help="Deterministic 12-arm graveyard selector patch specification path.",
    )
    parser.add_argument(
        "--no-overlay-sync",
        action="store_true",
        help="Do not write/check overlay snapshot or graveyard 12-arm selector spec.",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify byte-for-byte determinism against existing snapshot(s) without writing.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    refuse_forbidden_write(
        args.output,
        openislet_root=args.openislet_root,
        website_root=args.website_root,
    )
    if not args.no_overlay_sync:
        refuse_forbidden_write(
            args.overlay_output,
            openislet_root=args.openislet_root,
            website_root=args.website_root,
        )
        refuse_forbidden_write(
            args.graveyard_spec_output,
            openislet_root=args.openislet_root,
            website_root=args.website_root,
        )

    snapshot = build_stage7_public_snapshot(
        openislet_root=args.openislet_root,
        stage1_path=args.stage1_snapshot,
        stage4_path=args.stage4_ledger,
        stage5_path=args.stage5_report,
        stage6_path=args.stage6_report,
    )
    rendered_bytes = _render_canonical_json(snapshot).encode("utf-8")
    digest = _sha256_bytes(rendered_bytes)

    stage1_doc, _ = _read_json_strict(args.stage1_snapshot)
    graveyard_spec = build_graveyard_12arm_selector_spec(
        snapshot=snapshot,
        stage1=stage1_doc,
        website_root=args.website_root,
    )
    graveyard_spec_bytes = _render_canonical_json(graveyard_spec).encode("utf-8")

    artifacts: List[Tuple[Path, bytes]] = [(args.output, rendered_bytes)]
    if not args.no_overlay_sync:
        artifacts.append((args.overlay_output, rendered_bytes))
        artifacts.append((args.graveyard_spec_output, graveyard_spec_bytes))

    if args.check:
        for path, expected_bytes in artifacts:
            if not path.is_file():
                sys.stderr.write(f"FAIL: Missing Stage 7 artifact: {path}\n")
                return 1
            if path.read_bytes() != expected_bytes:
                sys.stderr.write(f"FAIL: Byte-for-byte drift detected in {path}\n")
                return 1
        sys.stdout.write(
            f"OK (--check): {len(artifacts)} Stage 7 artifact(s) match deterministic recomputation "
            f"({snapshot['claim_summary_counts']['total_claims']} claims, "
            f"projection_sha256={snapshot['projection']['projection_sha256'][:16]}, "
            f"file_sha256={digest[:16]})\n"
        )
        return 0

    for path, content_bytes in artifacts:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content_bytes)

    sys.stdout.write(
        f"WROTE Stage 7 artifacts (snapshot={len(rendered_bytes)} bytes, file_sha256={digest}, "
        f"portable_sha256={snapshot['portable_payload_sha256']}, "
        f"projection_sha256={snapshot['projection']['projection_sha256']}, "
        f"graveyard_spec_sha256={_sha256_bytes(graveyard_spec_bytes)}) -> "
        f"{', '.join(str(p) for p, _ in artifacts)}\n"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
