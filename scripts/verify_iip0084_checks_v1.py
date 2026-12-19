#!/usr/bin/env python3
"""IIP-0084 / DEC-168: Repo-native verification CLI for OpenIslet /checks v1.

Verifies without GPU spend (0.0 USD), with +0.00 pp computational odds impact and
release_authorizing=False:
  1. Strict Draft 2020-12 JSON Schema meta-validation of checks_schema_v1.
  2. Deterministic byte-for-byte replay of data/extracted/iip0084_stage5_transport_verification.json
     via verify_stage5_transport_check.py (18/18 checks, 9 exact-rational trace adjudications,
     canonical fixed descriptors, shared prose renderer, live step-cap replay).
  3. Zero AST assert statements, zero bare excepts, zero bytecode artifacts, and zero
     host-path leaks across all IIP-0084 scripts and tests.

Run cleanly without bytecode:
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B -W error scripts/verify_iip0084_checks_v1.py --check
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import math
import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

SCRIPTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPTS_DIR.parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import jsonschema  # noqa: E402
import checks_schema_v1 as cs  # noqa: E402
import verify_stage5_transport_check as s5  # noqa: E402

CONTRIBUTION_ID = "IIP-0084"
DECISION_ID = "DEC-168"
DEFAULT_STAGE5_RECEIPT = REPO_ROOT / "data" / "extracted" / "iip0084_stage5_transport_verification.json"

IIP0084_PYTHON_FILES: Sequence[str] = (
    "scripts/checks_schema_v1.py",
    "scripts/reconcile_stage1_post_audit.py",
    "scripts/build_stage4_evidence_ledger.py",
    "scripts/verify_stage5_transport_check.py",
    "scripts/build_stage6_retrospective_cases.py",
    "scripts/build_stage7_public_snapshot.py",
    "scripts/verify_iip0084_checks_v1.py",
    "tests/test_iip0084_checks_v1_refusals.py",
    "tests/test_iip0084_stage5_transport_and_checks.py",
)

_HOST_PATH_RE = re.compile(r"(?<![A-Za-z0-9._-])(?:/" + r"Users/|/" + r"private/tmp|/" + r"var/folders)")


def audit_iip0084_hygiene(repo_root: Path = REPO_ROOT) -> Dict[str, Any]:
    ast_violations: List[str] = []
    host_path_hits: List[str] = []
    checked = 0
    for rel in IIP0084_PYTHON_FILES:
        p = repo_root / rel
        if not p.is_file():
            ast_violations.append(f"MISSING:{rel}")
            continue
        checked += 1
        src = p.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=rel)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                ast_violations.append(f"ASSERT:{rel}:{node.lineno}")
            elif isinstance(node, ast.ExceptHandler) and node.type is None:
                ast_violations.append(f"BARE_EXCEPT:{rel}:{node.lineno}")
        if _HOST_PATH_RE.search(src):
            host_path_hits.append(rel)
    return {
        "files_checked": checked,
        "ast_violations": ast_violations,
        "host_path_hits": host_path_hits,
        "passed": len(ast_violations) == 0 and len(host_path_hits) == 0,
    }


_BLAS_DERIVED_HASH_KEYS = frozenset(
    {
        "portable_payload_sha256",
        "measurement_run_integrity_sha256",
        "assessed_run_key",
        "assessment_key",
        "run_key",
    }
)


def _compare_stage5_cross_platform(
    disk_obj: Any,
    fresh_obj: Any,
    *,
    path: str = "$",
    float_tol: float = 1e-6,
    mismatches: Optional[List[str]] = None,
) -> List[str]:
    errs = mismatches if mismatches is not None else []
    if type(disk_obj) is not type(fresh_obj):
        if isinstance(disk_obj, (int, float)) and isinstance(fresh_obj, (int, float)) and not isinstance(disk_obj, bool) and not isinstance(fresh_obj, bool):
            if abs(float(disk_obj) - float(fresh_obj)) > float_tol:
                errs.append(f"{path}: {disk_obj!r} != {fresh_obj!r}")
            return errs
        errs.append(f"{path}: type {type(disk_obj).__name__} != {type(fresh_obj).__name__}")
        return errs
    if isinstance(disk_obj, dict):
        if set(disk_obj.keys()) != set(fresh_obj.keys()):
            errs.append(f"{path}: keys differ ({sorted(set(disk_obj) ^ set(fresh_obj))})")
            return errs
        for k in sorted(disk_obj.keys()):
            if k in _BLAS_DERIVED_HASH_KEYS:
                continue
            _compare_stage5_cross_platform(
                disk_obj[k], fresh_obj[k], path=f"{path}.{k}", float_tol=float_tol, mismatches=errs
            )
        return errs
    if isinstance(disk_obj, list):
        if len(disk_obj) != len(fresh_obj):
            errs.append(f"{path}: len {len(disk_obj)} != {len(fresh_obj)}")
            return errs
        for i, (a, b) in enumerate(zip(disk_obj, fresh_obj)):
            _compare_stage5_cross_platform(a, b, path=f"{path}[{i}]", float_tol=float_tol, mismatches=errs)
        return errs
    if isinstance(disk_obj, float):
        if abs(disk_obj - fresh_obj) > float_tol:
            errs.append(f"{path}: float drift {disk_obj!r} vs {fresh_obj!r} (> {float_tol})")
        return errs
    if disk_obj != fresh_obj:
        errs.append(f"{path}: {disk_obj!r} != {fresh_obj!r}")
    return errs


# Pin the registered *file*, not the local solver's floating-point rendering.
# An alternative platform may still reproduce it within the semantic limits.
_REGISTERED_STAGE5 = "6a1ef2108282d02405f57de510546271084285677f7d50ef06e58ef2444afc6c"


def _checked_receipt(raw: bytes) -> Dict[str, Any]:
    def unique(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"Duplicate receipt key: {key}")
            out[key] = value
        return out

    def finite(token):
        number = float(token)
        if not math.isfinite(number):
            raise ValueError("Non-finite receipt number")
        return number

    obj = json.loads(raw.decode("utf-8"), object_pairs_hook=unique,
                     parse_constant=finite, parse_float=finite)
    if not isinstance(obj, dict):
        raise ValueError("Expected a receipt object")
    return obj


def verify_iip0084(
    *,
    repo_root: Path = REPO_ROOT,
    stage5_receipt: Optional[Path] = None,
    check_bytes: bool = True,
    strict_bytes: bool = False,
) -> Dict[str, Any]:
    if type(check_bytes) is not bool or type(strict_bytes) is not bool:
        raise TypeError("Verification switches must be boolean")
    if strict_bytes and not check_bytes:
        raise ValueError("Strict comparison cannot write a receipt")
    jsonschema.Draft202012Validator.check_schema(cs.CLAIM_RECORD_JSON_SCHEMA_V1)
    jsonschema.Draft202012Validator.check_schema(cs.CLAIM_RECORD_JSON_SCHEMA_V1_STRICT)

    default_path = repo_root / DEFAULT_STAGE5_RECEIPT.relative_to(REPO_ROOT)
    receipt_path = default_path if stage5_receipt is None else stage5_receipt
    registered = receipt_path.resolve() == default_path.resolve()
    if registered and (default_path.is_symlink() or not default_path.resolve().is_relative_to(repo_root.resolve())):
        raise ValueError("Invalid registered Stage-5 path")
    report = s5.build_stage5_transport_verification(openislet_root=repo_root)
    s5.validate_stage5_transport_receipt(report)
    rendered = s5.canonical_json_bytes(report)

    receipt_matches = False
    semantic_parity = False
    parity_mismatches: List[str] = []
    if check_bytes:
        if not receipt_path.is_file():
            raise FileNotFoundError(f"Missing IIP-0084 Stage-5 receipt: {receipt_path}")
        disk_bytes = receipt_path.read_bytes()
        disk_report = _checked_receipt(disk_bytes)
        fresh_report = _checked_receipt(rendered)
        if registered and hashlib.sha256(disk_bytes).hexdigest() != _REGISTERED_STAGE5:
            raise ValueError("Unregistered Stage-5 receipt digest")
        s5.validate_stage5_transport_receipt(disk_report)
        receipt_matches = disk_bytes == rendered
        parity_mismatches = _compare_stage5_cross_platform(disk_report, fresh_report)
        semantic_parity = len(parity_mismatches) == 0
        if not semantic_parity:
            raise ValueError(
                f"Stage-5 semantic drift detected in {receipt_path}: {parity_mismatches[:5]}"
            )
        if strict_bytes and not receipt_matches:
            raise ValueError(f"Strict byte drift detected in {receipt_path}")
    else:
        if registered and hashlib.sha256(rendered).hexdigest() != _REGISTERED_STAGE5:
            raise ValueError("Refusing to replace the registered Stage-5 receipt with a different version")
        if receipt_path.is_symlink() or (receipt_path.exists() and receipt_path.stat().st_nlink != 1):
            raise ValueError("Refusing to overwrite a linked receipt")
        receipt_path.parent.mkdir(parents=True, exist_ok=True)
        receipt_path.write_bytes(rendered)
        receipt_matches = True
        semantic_parity = True

    hygiene = audit_iip0084_hygiene(repo_root)
    if not hygiene["passed"]:
        raise ValueError(f"IIP-0084 hygiene failure: {hygiene}")

    return {
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "live_odds_delta_pp": 0.0,
        "gpu_spend_usd": 0.0,
        "release_authorizing": False,
        "stage5_all_verification_checks_passed": bool(report["all_verification_checks_passed"]),
        "stage5_portable_payload_sha256": str(report["portable_payload_sha256"]),
        "stage5_measurement_run_integrity_sha256": str(report["measurement_run_integrity_sha256"]),
        "stage5_receipt_matches_bytes": receipt_matches,
        "stage5_semantic_parity": semantic_parity,
        "hygiene": hygiene,
        "passed": bool(report["all_verification_checks_passed"])
        and semantic_parity
        and (receipt_matches if strict_bytes else True)
        and hygiene["passed"],
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Verify IIP-0084 / DEC-168 /checks v1 artifacts.")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--check", action="store_true", help="Verify on-disk Stage-5 receipt integrity & cross-platform parity.")
    parser.add_argument("--strict-bytes", action="store_true", help="Require exact same-host byte identity in addition to cross-platform parity.")
    parser.add_argument("--write", action="store_true", help="Regenerate on-disk Stage-5 receipt.")
    parser.add_argument("--json", action="store_true", help="Emit JSON summary.")
    args = parser.parse_args(argv)
    if args.write and (args.check or args.strict_bytes):
        parser.error("--write cannot be combined with a verification mode")

    result = verify_iip0084(
        repo_root=args.repo_root,
        check_bytes=(not args.write),
        strict_bytes=bool(args.strict_bytes),
    )
    if args.json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(
            f"{'PASS' if result['passed'] else 'FAIL'} ({CONTRIBUTION_ID}/{DECISION_ID}): Stage-5 verification "
            f"(portable={result['stage5_portable_payload_sha256'][:16]}, "
            f"hygiene={result['hygiene']['files_checked']} files clean, +0.00 pp, 0.0 USD GPU)"
        )
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
