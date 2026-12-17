#!/usr/bin/env python3
"""Pytest / unittest CI regression suite for IIP-0085 (DEC-169 / GATE-COMP-6x6-OPEN):
Open80 Class-0 Six-Allele, Six-Route Conditional Research Frontier.

Zero `assert` statements (executes cleanly under `python3 -B -O -m pytest -p no:cacheprovider`).
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

import verify_iip0085_open80_class0_six_arm_research_frontier as v85


class TestIIP0085Open80Class0Frontier(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.receipt_path = v85.DEFAULT_RECEIPT
        cls.receipt = json.loads(cls.receipt_path.read_text(encoding="utf-8"))

    def test_gins_withheld_lead_both_couplings(self) -> None:
        import math

        r = self.receipt
        lead = "V4_Lead_A20_CLU"
        design = r["final_three_designs"][lead]
        routes = ["R3P-Open", "R2-Open", "R4-Open", "R5-VascBed-Open", "4A-OpenV3", "4B-iEOG-Open"]
        storage = r["portfolios"][lead]["d_route_q"]
        h4 = [float(v85.Q(storage.get(str(i), "0"))) for i in range(64)]
        regime = r["eligibility_aware_five_regime_comparison"][lead]["regime_1_gins_withheld_gy036_active"]
        for phi, expected in [(0.25, regime["phi_0p25_central"]), (0.50, regime)]:
            _, a, b, c, full, _ = v85.reconstruct_bridge_step_laws(
                r["base_channels_full_T0"], r["coupling_hyperparameters"], design["reductions"],
                True, design["sixth_arm_cfg"], phi, True, routes, h4, [routes]*6,
                r["authoritative_stage_home_map"]["W6_6route"],
            )
            first_two = [0.0]*32
            for i, p in enumerate(a):
                for j, q in enumerate(b):
                    first_two[i & j & 31] += p*q
            five = 100 * math.fsum(h4[1:]) * math.fsum(
                p*q for i, p in enumerate(first_two) for j, q in enumerate(c) if i & j)
            self.assertAlmostEqual(five, expected["modular_pct"], places=6)
            self.assertLess(five, full)
            if phi == 0.25:
                self.assertAlmostEqual(full, 82.914996, places=6)
                self.assertAlmostEqual(100*math.prod(1.0-h[0] for h in (a,b,c,h4)), 83.369623, places=6)

    def test_full_12_stage_verifier_passes(self) -> None:
        res = v85.run_verification(self.receipt_path, ROOT, verbose=False)
        self.assertEqual(res["contribution_id"], "IIP-0085")
        self.assertEqual(res["decision_id"], "DEC-169")
        self.assertEqual(res["gate_id"], "GATE-COMP-6x6-OPEN")
        self.assertEqual(res["stages_passed"], 12)
        self.assertEqual(res["fixed_k4_graphs_certified"], 82215)
        self.assertEqual(res["fixed_k4_exceptions_certified"], 24)
        self.assertEqual(res["stresses_verified"], 39)
        self.assertEqual(res["outages_verified"], 18)

    def test_epistemic_locks_and_published_baselines_unchanged(self) -> None:
        locks = self.receipt["epistemic_locks"]
        self.assertEqual(locks["live_wetlab_credit_pp"], 0.0)
        self.assertTrue(locks["published_open_active_baselines_unchanged"])
        self.assertAlmostEqual(locks["published_open_core_3arm_pct"], 63.71, places=2)
        self.assertAlmostEqual(locks["published_open_staged_5arm_central_pct"], 69.94, places=2)
        self.assertAlmostEqual(locks["published_open_staged_5arm_strict_pct"], 66.87, places=2)
        self.assertEqual(locks["active_gy036_gins_credit"], "HELD_PENDING_GATE_37_GINS")
        self.assertFalse(locks["fto_clearance_inferred"])
        self.assertFalse(locks["release_authorized"])
        self.assertTrue(locks["native_chr11p13_cd59_unedited_b0"])

    def test_stage_home_conflict_guard_refuses_literal_4a_at_w6(self) -> None:
        stage_map = self.receipt["authoritative_stage_home_map"]
        with self.assertRaises(v85.VerificationError):
            v85.resolve_authoritative_homes(stage_map, 6, True, "R5-VascBed-Open", {"home": "4A-OpenV3"})
        with self.assertRaises(v85.VerificationError):
            v85.resolve_authoritative_homes(stage_map, 5, True, "R5-VascBed-Open", {"home": "4A-OpenV3"})
        resolved_w6 = v85.resolve_authoritative_homes(stage_map, 6, True, "R5-VascBed-Open", {"initial_t5_home_default": "4A-OpenV3"})
        self.assertEqual(resolved_w6[5], "4B-iEOG-Open")

    def test_round4_counterexamples_and_sensitivities_below_80_where_proven(self) -> None:
        r4 = self.receipt["round4_audit_refinements"]
        for dname in ("V4_Lead_A20_CLU", "V4_A20Absent_Complement", "V4_MaxResilience_A20_MANF"):
            self.assertFalse(r4["literal_4a_w6_comparison"][dname]["clears_80"])
            self.assertFalse(r4["pairwise_constrained_six_home_counterexamples"][dname]["clears_80"])
            self.assertFalse(r4["fixed_five_deletion_arm6_home6_witnesses"][dname]["clears_80"])
            self.assertFalse(r4["gy043_live_80pct_onull_armz_h2_sensitivity"][dname]["clears_80_lock"])
            self.assertGreater(r4["h3_exponent_vs_literal_90pct_uplift"][dname]["exponent_0p90_share_of_absolute_uplift_pct"], 93.0)
            self.assertGreaterEqual(r4["h3_exponent_vs_literal_90pct_uplift"][dname]["literal_90pct_uplift_six_home_lock_pct"], 80.0)


if __name__ == "__main__":
    unittest.main()
