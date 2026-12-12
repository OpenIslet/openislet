# SPDX-License-Identifier: Apache-2.0
"""Keep the shared IIP-0070 and IIP-0071 model inputs explicitly illustrative."""
import json
from pathlib import Path

from scripts import verify_iip0071_gate43_maturation_comparators as verifier

EXTRACTED = Path(__file__).resolve().parents[1] / "data" / "extracted"


def test_second_pulse_assumptions_match_harvest_disclosure():
    harvest = EXTRACTED / "iip0070_stage0_testing_harvest_verification_v0.9.1.json"
    source = json.loads(harvest.read_text(encoding="utf-8"))["biophysics_verification"]
    modeled = verifier.verify_biophysics_second_pulse()
    disclosure = modeled["model_input_provenance_disclosure"]
    for key in ("target1_constants_assumption_status", "target1_parameters",
                "moderate_and_high_reserve_assumptions", "pmid31068696_citation_scope"):
        assert disclosure[key] == source["model_input_provenance_disclosure"][key]
    assert modeled["applied_as_assay_acceptance_gate"] is False
    assert modeled["reference_parameters"]["target1_net2_over_net1"] == round(7.35 / 39, 6)
    assert modeled["si2_sweep_matrix"]["0.7800"]["tau_0m"] == round(1 + 39 * 0.78 / 6.64, 6)


def test_veres_citation_is_qualitative_only():
    record = verifier._canonical_section_c_summary()["records"]["31068696"]
    assert record["role"] == "Qualitative SC-islet differentiation and perifusion context only"
