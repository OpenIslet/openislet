#!/usr/bin/env python3
"""Pytest / unittest CI regression suite for IIP-0084 (DEC-168): Stage-5 transport verification,
exact-rational DEC-134 curve bounds, fixed semantic descriptors, shared prose renderer,
and AST/bytecode/Rule-C3 hygiene.

Zero AST assert statements, zero bare except clauses, +0.00 pp odds impact, 0.0 USD GPU.
"""

from __future__ import annotations

import copy
import json
import sys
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


class TestIIP0084Stage5AndHygiene(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.receipt_path = REPO_ROOT / "data" / "extracted" / "iip0084_stage5_transport_verification.json"
        cls.report = json.loads(cls.receipt_path.read_text(encoding="utf-8"))
        cls.allowlist = list(cs.load_public_bundle_allowlist(REPO_ROOT))

    def test_verify_iip0084_end_to_end_and_hygiene(self) -> None:
        res = v84.verify_iip0084(repo_root=REPO_ROOT, check_bytes=True)
        self.assertTrue(res["passed"])
        self.assertEqual(res["live_odds_delta_pp"], 0.0)
        self.assertEqual(res["gpu_spend_usd"], 0.0)
        self.assertFalse(res["release_authorizing"])
        self.assertTrue(res["stage5_all_verification_checks_passed"])
        self.assertTrue(res["stage5_receipt_matches_bytes"])
        self.assertTrue(res["hygiene"]["passed"])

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
