"""Exact size bounds and independent checks of conditional model disclosures."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path
import re
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import rank_islet1_stacks as model
import verify_iip0085_open80_class0_six_arm_research_frontier as frontier

BLUEPRINT = (ROOT / "ISLET-1-BLUEPRINT.md").read_text()


def rejection(m):
    """Exact one-sided 5% binomial rejection probability under the conditional null."""
    count = 0
    for successes in range(m, -1, -1):
        increment = comb(m, successes)
        if 20 * (count + increment) > 2**m:
            break
        count += increment
    return F(count, 2**m)


def certify_upper(coefficients, limit, depth=0):
    # The unconditional size is a Bernstein polynomial. Its coefficients bound
    # its range over the entire q interval. Subdivide exactly at the midpoint.
    if max(coefficients) < limit:
        return
    if depth >= 24:
        raise ArithmeticError("McNemar size upper bound could not be proved")
    left, right = [], []
    row = coefficients
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(a + b) / 2 for a, b in zip(row, row[1:])]
    certify_upper(left, limit, depth + 1)
    certify_upper(right[::-1], limit, depth + 1)


class ConditionalModelDisclosures(unittest.TestCase):
    def test_unconditional_size_for_each_fixed_sample(self):
        self.assertIn("3.67% worst-case unconditional one-sided McNemar null size at n = 24 (q = 0.96335), "
                      "and 3.33%–4.36% across fixed n = 24–29 (peaking at 4.36% for n = 28 at q = 1.0). "
                      "Here q is total discordance. Choosing n sequentially requires separate analysis.", BLUEPRINT)
        for n, expected in enumerate((3.6699, 3.4199, 3.7759, 3.3299, 4.3579, 3.4991), 24):
            with self.subTest(n=n):
                result = model.compute_mcnemar_nuisance_size_profile_iip_0028(n)
                self.assertEqual(result["global_worst_case_size_pct"], expected)
                q = F(str(result["argmax_total_discordance_q"]))
                self.assertTrue(0 <= q <= 1)
                if n in (24, 28):
                    self.assertEqual(q, F("0.96335") if n == 24 else 1)
                coeff = [rejection(m) for m in range(n + 1)]
                self.assertEqual(coeff[0], 0)
                self.assertEqual(round(100 * float(coeff[-1]), 4), result["size_at_total_discordance_q_1p0_pct"])
                value = sum(r * comb(n, m) * q**m * (1 - q)**(n - m) for m, r in enumerate(coeff))
                target, half_step = F(str(expected)) / 100, F(1, 2_000_000)
                self.assertGreater(max(coeff[0], coeff[-1], value), target - half_step)
                certify_upper(coeff, target + half_step)

    def test_conditional_harm_table(self):
        doc = model.build_bpr04_hip_disclosure(reference=1e-8, mosaic_high=1.0099e-6,
                                               mosaic_low=1.09e-8, p_meta=1e-6, f_retrieval=.99)
        scope = doc["bpr04_scenario_scope"]
        self.assertEqual(scope["conditional_component_u"], 0)
        self.assertIsNone(scope["omitted_branch_upper_bound"])
        self.assertIsNone(scope["population_wide_patient_harm_upper_bound"])
        self.assertIn("no per-person procedure guarantee", scope["interpretation"])
        self.assertIn("no per-person procedure guarantee", BLUEPRINT)
        post = doc["bpr04_post_retrieval_already_offsite_share_sensitivity"]
        self.assertEqual(len(post), 3)
        for name, n, resistance, escape in (
            ("baseline_8psc", "8", "reference", "1e-8"),
            ("mosaic_1pct_8psc", "8", "10,000×", "1.0099e-6"),
            ("mosaic_1pct_9p335psc", "9.335", "10,000×", "1.0099e-6"),
            ("mosaic_1pct_93p35psc_10000x", "93.35", "10,000×", "1.0099e-6"),
            ("mosaic_1pct_93p35psc_10x", "93.35", "10×", "1.09e-8"),
        ):
            with self.subTest(tier=name), localcontext() as ctx:
                ctx.prec = 60
                e = 1 - (-D(n) * D(escape)).exp()
                m = D("1e-6")
                pre = e + m - e * m
                expected = [pre]
                self.assertAlmostEqual(doc["bpr04_conditional_pre_retrieval"][name], float(pre), delta=5.01e-13)
                for pct in (0, 50, 100):
                    s = D(pct) / 100
                    p, q = e / 100, m * (s + (1 - s) / 100)
                    expected.append(p + q - p * q)
                    row = post[f"already_offsite_{pct}pct"]
                    self.assertEqual(row["s_already_offsite"], float(s))
                    self.assertAlmostEqual(row[f"{name}_post_99pct_retrieval"], float(expected[-1]), delta=5.01e-13)
                    result = model.compute_dose_level_tumor_harm_scenarios_bpr04(
                        n_psc=float(n), p_esc_per_psc=float(escape), s_already_offsite=float(s))
                    self.assertAlmostEqual(result["true_pre_retrieval_conditional_harm"], float(pre), delta=2e-16)
                    self.assertAlmostEqual(result["post_retrieval_conditional_harm"], float(expected[-1]), delta=2e-16)
                    self.assertIsNone(result["population_wide_post_retrieval_upper_bound"])
                    self.assertIsNone(result["population_wide_pre_retrieval_upper_bound"])
                row = next(line for line in BLUEPRINT.splitlines() if line.strip().startswith(f"| {n} | {resistance} |"))
                cells = re.findall(r"(\d\.\d{4}) \\times 10\^\{(-\d+)\}", row)
                self.assertEqual([D(f"{v}e{exp}") for v, exp in cells], [D(f"{x:.4e}") for x in expected])

    def test_frontier_proof_scope_and_retained_probability(self):
        receipt = json.loads(next((ROOT / "data/extracted").glob("iip0085_open80_*.json")).read_text())
        dossier = next((ROOT / "docs").glob("IIP-0085-*.md")).read_text()
        scope = receipt["verifier_precision_scope"]["exact_rational_verified_in_repo"]
        self.assertIn("h3_6_red_factor=0", scope[2])
        self.assertIn("independent modular and five-home scores only", scope[2])
        for text in (dossier, scope[1], scope[2]):
            self.assertNotIn("h3_6=0", text)
            self.assertRegex(text, r"full 6[x×]6 routing and whole-mask product pairs")
        for label in ("support-restricted bounds", "672 projected cells", "80.00% passes", "79.90% is a strict breach",
                      "2/39 deterministic stress cases", "stricter coupling (phi_inc = 0.50)", "39/39 matched cases"):
            self.assertIn(label, dossier)
        base = receipt["base_channels_full_T0"]
        for variant in receipt["final_three_designs"].values():
            reductions = variant["reductions"]
            cap = frontier.apply_reductions_f(base["c3_u"], reductions["c3_u"])
            zero, transfer, donor = [
                cap * frontier.apply_reductions_f(base["arm_h3"]["D-Open"], reductions["arm_h3"]["D-Open"], scale)
                for scale in (0, .90, 1)
            ]
            share = (transfer - zero) / (donor - zero)
            self.assertIn(f"{100 * zero:.6f}%", dossier)
            self.assertIn(f"{100 * share:.5f}%", dossier)
