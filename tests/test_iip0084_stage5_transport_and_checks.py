#!/usr/bin/env python3
"""Pytest / unittest CI regression suite for IIP-0084 (DEC-168): Stage-5 transport verification,
exact-rational DEC-134 curve bounds, fixed semantic descriptors, shared prose renderer,
and AST/bytecode/Rule-C3 hygiene.

Zero AST assert statements, zero bare except clauses, +0.00 pp odds impact, 0.0 USD GPU.
"""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import checks_schema_v1 as cs  # noqa: E402
import reconcile_stage1_post_audit as r1  # noqa: E402
import verify_iip0084_checks_v1 as v84  # noqa: E402
import verify_stage5_transport_check as s5  # noqa: E402


# Compare a fixed successor against the installed historical receipts. No
# reference value here is inferred from the files undergoing verification.
_LAYER4 = "scripts/run_layer4_tissue_and_metabolic_twin.py"
_HARVEST = "scripts/verify_iip0070_stage0_harvest.py"
_REGISTRY = "data/protocols/blueprint_spec_registry.json"
_SOURCES = {
    _LAYER4: "f8608c384bfddddd27c6dd3077899058eb80e889e6b79ac52ae69e8aa1b657d6",
    _HARVEST: "19add9f4f22fb4e760184d5ff2caf67c6cbd264148f3f42c0ac48d6ccfae1c34",
    _REGISTRY: "6706a2e56e71f0a949ed5026a04cbfcda9ff68f44a8a0e0a72cf210979e0c179",
    "scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py":
        "3c2508e60ebf3d60d61d6f769ad5781f9beecea550a8479860adeed3556e4f56",
}
_SOURCES_0085 = {
    **_SOURCES,
    _REGISTRY: "8c5cd23657c8d47db2910571afba3bb19c58db0fc045728f9ea7c32a325982b4",
}
_STAGE5_HISTORY = "3dbeb114ffca3ff14f7ff7f5d789b1bc41cfdfe867bfe91b2d873f81bd49655b"
_STAGE5_0085 = "1c300cf41921921f45ec5c34ce37f3c1789574a50ef873ff54411aaca3dc45de"
_STAGE5_SUCCESSOR = "07e07388c2f2db466f9de7f1fea966c6149b528aa82f4524e18613538f1a6968"
_HARVEST_HISTORY = "a1d5dc85039c1594425feeff85ba66f711ca6622954cfcf714570b51b9ec16bf"
_HARVEST_SUCCESSOR = "c593fa6694f66407b2f08664f9ccebc44de8c617b2325d370e506aeb3b160e81"


def _require_digest(data: bytes, expected: str) -> None:
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Unexpected evidence digest")


# Recover both original receipts byte for byte. These old hashes are
# historical fixtures only, never aliases for the installed verification path.
_HISTORICAL_SOURCES = {
    _HARVEST: "3e5b2e90552a448418158c06d99488a5845a4763b4fcc5f71907e3d6ef0176c6",
    _LAYER4: "67fa13aabc0c5af03b16bd52bc47306a0522cae7b21c13162f8d167a0a60c7f5",
    _REGISTRY: "ff42c4d3f68cf72b9fb611d8f1de92f2354d10869c041c49857abfd6717b3567",
}


def _stage5_reference(archived: bytes) -> bytes:
    prior = _stage5_rebind(archived, _STAGE5_HISTORY, _SOURCES_0085, _STAGE5_0085)
    return _stage5_rebind(prior, _STAGE5_0085, _SOURCES, _STAGE5_SUCCESSOR)


def _stage5_rebind(archived: bytes, before: str, sources: dict, after: str) -> bytes:
    """Keep all archived results. Rebind only source references and their derived keys."""
    _require_digest(archived, before)
    report = json.loads(archived)
    s5.validate_stage5_transport_receipt(report)
    claim = report["stage5_conditional_model_claim_record"]
    inputs = claim["inputs"]
    for key in (_LAYER4, _HARVEST):
        report["inspected_openislet_scripts_sha256"][key] = sources[key]
        inputs["raw_source_digests"][key] = sources[key]
    inputs["raw_source_digests"][_REGISTRY] = sources[_REGISTRY]
    inputs["reference_snapshots"]["blueprint_spec_registry_sha256"] = sources[_REGISTRY]

    result = _bind_measurement(report)
    _require_digest(result, after)
    return result


def _bind_measurement(report: dict) -> bytes:
    claim = report["stage5_conditional_model_claim_record"]
    inputs = claim["inputs"]
    measurement = s5.compute_stage5_measurement_run_integrity_sha256(report)
    report["measurement_run_integrity_sha256"] = measurement
    inputs["configuration"]["measurement_run_integrity_sha256"] = measurement
    run = cs.compute_run_key(claim["subject"], inputs)
    claim["run_key"] = run
    claim["evidence_payload"]["assessed_run_key"] = run
    claim["assessment_key"] = cs.compute_assessment_key(run, claim["claim_id"], claim["assessment_spec"])
    report["portable_payload_sha256"] = r1.canonical_payload_sha256(report)
    s5.validate_stage5_transport_receipt(report)
    return s5.canonical_json_bytes(report)


def _harvest_reference(archived: bytes) -> bytes:
    return _harvest_rebind(archived, _HARVEST_HISTORY, _SOURCES, _HARVEST_SUCCESSOR)


def _harvest_rebind(archived: bytes, before: str, sources: dict, after: str) -> bytes:
    """Only the verifier's identity changed within the portable payload."""
    _require_digest(archived, before)
    report = json.loads(archived)
    report["public_export_hygiene"]["deliverable_sha256s"]["verifier_script_sha256"] = sources[_HARVEST]
    report["portable_payload_sha256"] = r1.canonical_payload_sha256(report)
    result = s5.canonical_json_bytes(report)
    _require_digest(result, after)
    return result


class TestIIP0084Stage5AndHygiene(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.receipt_path = REPO_ROOT / "data" / "extracted" / "iip0084_stage5_transport_verification.json"
        cls.current = cls.receipt_path.read_bytes()
        cls.prior = _stage5_rebind(cls.current, _STAGE5_SUCCESSOR, _SOURCES_0085, _STAGE5_0085)
        cls.archived = _stage5_rebind(cls.prior, _STAGE5_0085, _HISTORICAL_SOURCES, _STAGE5_HISTORY)
        cls.report = json.loads(cls.current)
        cls.allowlist = list(cs.load_public_bundle_allowlist(REPO_ROOT))

    def test_verify_iip0084_end_to_end_and_hygiene(self) -> None:
        for rel, expected in _SOURCES.items():
            _require_digest((REPO_ROOT / rel).read_bytes(), expected)
        with tempfile.TemporaryDirectory() as folder:
            reference = Path(folder) / self.receipt_path.name
            reference.write_bytes(_stage5_reference(self.archived))
            self.assertEqual(reference.read_bytes(), self.current)
            # The archived file is pinned exactly. Its solver backend may differ.
            registered = v84.verify_iip0084(repo_root=REPO_ROOT)
            self.assertTrue(registered["passed"])
            local = Path(folder) / "local.json"
            subprocess.run(
                [sys.executable, "-B", str(REPO_ROOT / "scripts/verify_stage5_transport_check.py"),
                 "--output", str(local)], capture_output=True, text=True, check=True,
            )
            res = v84.verify_iip0084(
                repo_root=REPO_ROOT, stage5_receipt=local, check_bytes=True, strict_bytes=True
            )
            self.assertEqual(registered["stage5_receipt_matches_bytes"], local.read_bytes() == self.current)
            self.assertEqual(registered["stage5_portable_payload_sha256"], res["stage5_portable_payload_sha256"])
            alternate = json.loads(local.read_bytes())
            spectral = alternate["valid_domain_fvm_and_independent_crosschecks"][0]["independent_reference"]["spectral_exact_in_time"]
            spectral["ss_rel_mass_balance_error"] += 1e-16
            local.write_bytes(_bind_measurement(alternate))
            self.assertTrue(v84.verify_iip0084(stage5_receipt=local)["passed"])
            with self.assertRaisesRegex(ValueError, "Strict byte drift"):
                v84.verify_iip0084(stage5_receipt=local, strict_bytes=True)
        self.assertTrue(res["stage5_receipt_matches_bytes"])
        self.assertTrue(res["passed"])
        self.assertEqual(res["live_odds_delta_pp"], 0.0)
        self.assertEqual(res["gpu_spend_usd"], 0.0)
        self.assertFalse(res["release_authorizing"])
        self.assertTrue(res["stage5_all_verification_checks_passed"])
        self.assertTrue(res["stage5_semantic_parity"])
        self.assertTrue(res["hygiene"]["passed"])

    def test_archived_and_successor_digests_are_distinct_and_locked(self) -> None:
        old = self.archived
        successor = _stage5_reference(old)
        self.assertEqual(self.report["measurement_run_integrity_sha256"],
                         json.loads(self.prior)["measurement_run_integrity_sha256"])
        with self.assertRaisesRegex(ValueError, "Unexpected evidence digest"):
            _require_digest(self.prior, v84._REGISTERED_STAGE5)
        with self.assertRaisesRegex(ValueError, "Unexpected evidence digest"):
            _stage5_reference(old + b" ")
        with self.assertRaisesRegex(ValueError, "Unexpected evidence digest"):
            _stage5_reference(successor)
        forged = json.loads(successor)
        forged["inspected_openislet_scripts_sha256"][_LAYER4] = "0" * 64
        forged["portable_payload_sha256"] = r1.canonical_payload_sha256(forged)
        with self.assertRaises(ValueError):
            s5.validate_stage5_transport_receipt(forged)
        with self.assertRaisesRegex(ValueError, "Unexpected evidence digest"):
            _require_digest(s5.canonical_json_bytes(forged), _STAGE5_SUCCESSOR)

    def test_harvest_successor_and_three_independent_source_mutations(self) -> None:
        _require_digest((REPO_ROOT / _HARVEST).read_bytes(), _SOURCES[_HARVEST])
        import verify_iip0070_stage0_harvest as harvest

        installed = REPO_ROOT / "data/extracted/iip0070_stage0_testing_harvest_verification_v0.9.1.json"
        original = _harvest_rebind(installed.read_bytes(), _HARVEST_SUCCESSOR, _HISTORICAL_SOURCES, _HARVEST_HISTORY)
        expected = _harvest_reference(original)
        self.assertEqual(expected, installed.read_bytes())
        with self.assertRaisesRegex(RuntimeError, "Raw byte mismatch"):
            harvest.verify_raw_receipt_bytes(original, expected)
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            reference = base / installed.name
            reference.write_bytes(expected)
            flags = ["-B"] if sys.flags.optimize == 0 else ["-O", "-B"]
            replay = subprocess.run(
                [sys.executable, *flags, str(REPO_ROOT / _HARVEST), "--mode", "installed",
                 "--openislet-root", str(REPO_ROOT), "--receipt-path", str(reference), "--check"],
                check=True, capture_output=True, text=True,
            )
            result = json.loads(replay.stdout)
            self.assertTrue(result["raw_receipt_byte_match_checked"])
            self.assertEqual(result["receipt_sha256"], _HARVEST_SUCCESSOR)
            self.assertFalse(result["policy_and_tracer_tests"]["composite_release_runtime_delegate_executed"])
            self.assertEqual(len(harvest.PINNED_LIVE_OPENISLET_SCRIPT_SHA256), 3)
            for rel in harvest.PINNED_LIVE_OPENISLET_SCRIPT_SHA256:
                with self.subTest(source=rel):
                    _, trusted = harvest._read_verified_pinned_openislet_bytes(REPO_ROOT, rel)
                    target = base / rel
                    target.parent.mkdir(exist_ok=True)
                    target.write_bytes(trusted + b"\n")
                    with self.assertRaisesRegex(RuntimeError, "Pinned OpenIslet SHA-256 mismatch"):
                        harvest._read_verified_pinned_openislet_bytes(base, rel)
            with self.assertRaisesRegex(RuntimeError, "Pinned OpenIslet SHA-256 mismatch"):
                harvest.load_live_dec134_evaluator(base)

    def test_registered_receipts_replay_without_overrides(self) -> None:
        flags = ["-B"] if sys.flags.optimize == 0 else ["-O", "-B"]
        for program, options in (
            (_HARVEST, ["--mode", "installed", "--openislet-root", str(REPO_ROOT)]),
            ("scripts/verify_iip0084_checks_v1.py", ["--json"]),
        ):
            with self.subTest(program=program):
                proc = subprocess.run(
                    [sys.executable, *flags, str(REPO_ROOT / program), *options, "--check"],
                    check=True, capture_output=True, text=True, cwd=REPO_ROOT,
                )
                if program == _HARVEST:
                    self.assertEqual(json.loads(proc.stdout)["receipt_sha256"], _HARVEST_SUCCESSOR)
                elif "--json" in options:
                    result = json.loads(proc.stdout)
                    self.assertTrue(result["passed"])
                    self.assertTrue(result["stage5_semantic_parity"])
                    self.assertIs(result["release_authorizing"], False)
        # The low-level CLI is deliberately byte-only, including on the default path.
        cli = [sys.executable, *flags, str(REPO_ROOT / "scripts/verify_stage5_transport_check.py")]
        with tempfile.TemporaryDirectory() as folder:
            local = Path(folder) / "stage5.json"
            subprocess.run([*cli, "--output", str(local)], capture_output=True, check=True)
            for path in (None, local):
                options = [] if path is None else ["--output", str(path)]
                proc = subprocess.run([*cli, *options, "--check"], capture_output=True, text=True)
                if path is None and local.read_bytes() != self.current:
                    self.assertFalse(result["stage5_receipt_matches_bytes"])
                    self.assertEqual(proc.returncode, 1)
                    self.assertIn("Byte-for-byte drift", proc.stderr)
                else:
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self.assertIn("OK (--check)", proc.stdout)
            local.write_bytes(local.read_bytes() + b" ")
            proc = subprocess.run([*cli, "--output", str(local), "--check"], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 1)
            self.assertIn("Byte-for-byte drift", proc.stderr)
        self.assertEqual(self.current, self.receipt_path.read_bytes())

    def test_portable_replay_rejects_unrelated_drift_and_unbound_hashes(self) -> None:
        original = json.loads(self.current)
        self.assertEqual(len(list(v84._solver_residuals(original))), 8)
        altered = copy.deepcopy(original)
        altered["portable_payload_sha256"] = "0" * 64
        with self.assertRaises(ValueError):
            v84._compare_stage5_cross_platform(original, altered)
        altered = copy.deepcopy(original)
        direct = altered["heterogeneous_3d_direct_crosscheck"]["independent_direct_3d"]
        direct["d_matrix_cm2_s"] += 1e-12
        self.assertTrue(v84._compare_stage5_cross_platform(original, json.loads(_bind_measurement(altered))))
        for value in (-1e-16, original["threshold_contract"]["conservation_tol"]):
            with self.subTest(value=value), self.assertRaises(ValueError):
                altered = copy.deepcopy(original)
                next(v84._solver_residuals(altered))["ss_rel_mass_balance_error"] = value
                v84._compare_stage5_cross_platform(original, json.loads(_bind_measurement(altered)))

    def test_read_only_write_conflicts_and_ambiguous_json(self) -> None:
        with tempfile.TemporaryDirectory() as folder:
            for args in (["--check", "--write"], ["--write", "--strict-bytes"]):
                with self.assertRaises(SystemExit) as exc:
                    v84.main(["--repo-root", folder, *args])
                self.assertEqual(exc.exception.code, 2)
            self.assertEqual(list(Path(folder).iterdir()), [])
        for bad in (b'{"x":1,"x":1}', b'{"x":NaN}', b'{"x":1e999}', b'[]'):
            with self.assertRaises(ValueError):
                v84._checked_receipt(bad)
        with self.assertRaises(TypeError):
            v84.verify_iip0084(check_bytes=0)
        with self.assertRaises(ValueError):
            v84.verify_iip0084(check_bytes=False, strict_bytes=True)

    def test_stage5_exact_rational_boundary_3p713238_and_sticky_reassessment(self) -> None:
        # Exact boundary tie: 3.713238 must return unresolved on row 2 identically to fresh build
        re_tie = s5.reassess_stage5_transport_report(
            self.report, {"dec134_mean_transit_max_min": 3.713238}, public_allowlist=self.allowlist
        )
        self.assertEqual(
            re_tie["valid_domain_fvm_and_independent_crosschecks"][2]["checks_schema_full_trace_adjudication"][
                "finding"
            ],
            "unresolved",
        )
        # Fail -> restore pass preserves OPEN finding without duplication; LinkedDisposition clears cleanly
        r_fail = s5.reassess_stage5_transport_report(
            self.report, {"analytic_tol_min": 0.0001}, public_allowlist=self.allowlist
        )
        self.assertFalse(r_fail["all_verification_checks_passed"])
        self.assertEqual(r_fail["stage5_conditional_model_claim_record"]["state"]["finding"], "adverse_concern")
        r_pass_open = s5.reassess_stage5_transport_report(
            r_fail, {"analytic_tol_min": 0.005}, public_allowlist=self.allowlist
        )
        self.assertTrue(r_pass_open["all_verification_checks_passed"])
        open_items = [
            c
            for c in r_pass_open["stage5_conditional_model_claim_record"]["open_adverse_findings"]
            if c["status"] == "OPEN"
        ]
        self.assertEqual(len(open_items), 1)
        self.assertIn("EARLIER ADVERSE CONCERNS STILL OPEN", r_pass_open["stage5_conditional_model_claim_record"]["display_prose"])

    def test_stage5_rejects_swapped_prose_and_altered_fixed_descriptors(self) -> None:
        r_fail = s5.reassess_stage5_transport_report(
            self.report, {"analytic_tol_min": 0.0001}, public_allowlist=self.allowlist
        )
        # Swapping passing display_prose onto failing report must raise ValueError
        bad_prose = copy.deepcopy(r_fail)
        bad_prose["stage5_conditional_model_claim_record"]["display_prose"] = self.report[
            "stage5_conditional_model_claim_record"
        ]["display_prose"]
        bad_prose["portable_payload_sha256"] = r1.canonical_payload_sha256(bad_prose)
        with self.assertRaises(ValueError):
            s5.validate_stage5_transport_receipt(bad_prose)

        # Mutating unit or model_id must raise ValueError
        bad_unit = copy.deepcopy(self.report)
        bad_unit["stage5_conditional_model_claim_record"]["endpoint"]["unit"] = "seconds"
        bad_unit["portable_payload_sha256"] = r1.canonical_payload_sha256(bad_unit)
        with self.assertRaises(ValueError):
            s5.validate_stage5_transport_receipt(bad_unit)

        bad_model = copy.deepcopy(self.report)
        bad_model["stage5_conditional_model_claim_record"]["evidence_payload"]["model_id"] = "other-solver"
        bad_model["portable_payload_sha256"] = r1.canonical_payload_sha256(bad_model)
        with self.assertRaises(ValueError):
            s5.validate_stage5_transport_receipt(bad_model)


if __name__ == "__main__":
    unittest.main()
