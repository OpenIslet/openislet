"""Check the Stage 6 cases and their Stage 7 cards in memory."""
import copy
import hashlib
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_stage6_retrospective_cases as cases
import build_stage7_public_snapshot as snapshot


class RetrospectiveCards(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        data = cases.build_stage6_retrospective_bundle(openislet_root=ROOT, stage1_snapshot_path=None)
        eligibility = snapshot.validate_stage6_case_consistency(data)
        cls.cases = data["worked_cases"]
        cls.records = {c["claim_record"]["claim_id"]: c["claim_record"] for c in cls.cases}
        cls.arms = dict(order_rank={}, product_id_to_arm={}, track2_v2_arm_id_to_arm={},
                        gate_to_applicable_arms={}, canonical_order=[])
        stage5 = json.loads((ROOT / "data/extracted/iip0084_stage5_transport_verification.json").read_text())
        cls.section = snapshot._extract_where_models_miss_and_retrospective(
            stage5, data, cls.records, cls.arms, "2026-12-12", eligibility
        )
        cls.cards = [entry["claim_card"] for entry in cls.section["retrospective_cases"]]

    def test_original_misses_unchanged_and_no_independent_win(self):
        misses = self.section["original_misses"]
        self.assertEqual(len(misses), 6)
        canonical = json.dumps(misses, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()
        # Full historical records including descriptions and public locators, in original order.
        self.assertEqual(hashlib.sha256(canonical).hexdigest(),
                         "252ed28f217e44d77f3df18f523f9504f06b5386d6698422ab0f7e658509833e")
        self.assertEqual(self.section["eligible_quantitative_replays"], 0)
        self.assertTrue(all(c["independent_win_permitted"] is False for c in self.cases))

    def test_endpoint_windows_and_invalid_values(self):
        beta, pec, vx = self.cards
        self.assertEqual(beta["context_horizon"], self.records[beta["claim_id"]]["context"]["in_situ_window"])
        self.assertEqual(pec["context_horizon"],
                         "Shapiro Cohort 2, sentinel explants at 3-12 months and meal-test C-peptide "
                         "at 6-24 months. Ramzy, single-site follow-up at 1 year.")
        self.assertEqual(vx["context_horizon"],
                         "Day 90 stimulated C-peptide endpoint. Sponsor disclosure on March 28, 2025. "
                         "Registry snapshot on 2026-10-09 (ACTIVE_NOT_RECRUITING).")
        for card in self.cards:
            self.assertTrue(card["context_horizon"].strip())
            for bad in ("", " \t\n", None, False):
                with self.subTest(card=card["claim_id"], bad=bad):
                    rec = copy.deepcopy(self.records[card["claim_id"]])
                    if "in_situ_window" in rec["context"]:
                        rec["context"]["in_situ_window"] = bad
                    else:
                        rec["evidence_payload"]["time_window"] = bad
                    with self.assertRaisesRegex(ValueError, "retrospective endpoint window"):
                        snapshot._build_claim_display_card(rec, primary_section=card["primary_section"],
                                                          arm_ctx=self.arms, as_of_date=card["as_of_date"])
        other = dict(self.records[pec["claim_id"]], claim_id="control")
        card = snapshot._build_claim_display_card(other, primary_section="control", arm_ctx=self.arms,
                                                  as_of_date=pec["as_of_date"])
        self.assertEqual(card["context_horizon"], "")

    def test_linkage_and_explant_denominator(self):
        pec = self.cases[1]
        claim = self.cards[1]["claim_statement"]
        for label in ("Shapiro et al. methods (PMID:35028608)", "Ramzy et al. trial registration (PMID:34861146)",
                      "NCT03163511", "MISS-S6-PECDIRECT-02", "Individual participant overlap is unverified",
                      "no duplicated credit"):
            self.assertIn(label, claim)
        self.assertNotRegex(claim, r"CEG|extracted JSON|archive/|\.json")
        self.assertIs(pec["participant_level_overlap_verified"], False)
        body = json.dumps(pec, ensure_ascii=False)
        self.assertNotRegex(body, r"60\s*%?\s*[-‐–−—]\s*74%|40%\s*(?:vs\.?|/)\s*26%\s*lumen|28-day differentiation")
        self.assertIn("28-day overall manufacturing process including differentiation", body)
        self.assertIn("40% of total cells in responder explants and 26% in nonresponder explants", body)
        self.assertIn("host fibroblast predominance qualitatively", body)

    def test_participant_counts_and_load_direction(self):
        body = json.dumps(self.cases[0], ensure_ascii=False)
        ledger = (ROOT / "docs/IIP-0084-CHECKS-V1-CLAIM-LEVEL-VERIFICATION-LEDGER.md").read_text()
        for text in (body, ledger, self.cards[0]["claim_statement"]):
            for phrase in ("glucose in 2/4 participants", "GPAIS in 3/4 participants", "Fig 3C",
                           "Fig 3D", "one slab per participant", "12 times as many islets",
                           "qualitatively similar"):
                self.assertIn(phrase, text)
            self.assertNotRegex(text, r"2/4 dismantled slabs|1/12th slab load")
        self.assertIn("per loaded islet is an inference", body)
        self.assertIn("per loaded islet is inferred", ledger)
