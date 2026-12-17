#!/usr/bin/env python3
"""Focused regression suite for IIP-0046 (DEC-126):
FCMR (legacy FAIM3/TOSO) GY-025-held CRISPRa pre-screen comparator,
Locus-3 Multi-miR(IL1R1 + FAS) beta-cell proliferation safety gate,
and three Context-Evidence Graph v1 record repairs (M2831, M0116, M0032).
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

PROTECTED_ZERO_LIMS_TOUCH_SHA256 = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/ingest_wetlab_results.py": "e050593675170515382257ce379449db596c87cc06ffc26d31d128e127630cb1",
    "data/protocols/wetlab_endpoint_contract_v0.8.0.json": "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f",
    "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json": "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea",
    "data/constructs/islet1_locus3_multimir_modeb_comparators_v0.8.0.fasta": "22df54a27ef3f68b646b63dc036b11f5a66a9fcadb50378dfb8057e108c79ffa",
}
EXPECTED_PLAYBOOK_SEC4120_SHA256 = "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8"
# The earlier generated footer remains evidence for the archived side contracts.
HISTORICAL_EXPECTED_PLAYBOOK_FOOTER_SHA256 = "a7c7a27c7d6e28f22d0c131d61debcc627387c0720d0e75aa7d13a352041324c"
# Only the Layer 2 status and Layer 5 scope disclosures changed. §4.1.20 stays pinned separately.
EXPECTED_PLAYBOOK_FOOTER_SHA256 = "087422b5615ce7c767bbf9de69de3871eaa9a699619f78c33645d6bab53c708a"


def test_01_zero_lims_touch_and_playbook_invariance() -> None:
    for rel, exp_sha in PROTECTED_ZERO_LIMS_TOUCH_SHA256.items():
        p = ROOT / rel
        assert p.is_file(), f"Missing protected file: {rel}"
        assert hashlib.sha256(p.read_bytes()).hexdigest() == exp_sha, f"Protected file mutated: {rel}"

    pb = (ROOT / "docs/STAGE-0-EXECUTION-PLAYBOOK.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    import importlib.util
    v35_spec = importlib.util.spec_from_file_location("openislet_v35_46", ROOT / "scripts/verify_iip0035_d1b_auto_and_portfolio.py")
    assert v35_spec is not None and v35_spec.loader is not None
    v35 = importlib.util.module_from_spec(v35_spec)
    v35_spec.loader.exec_module(v35)
    pb_info = v35._verify_playbook_sec4120(ROOT, require_canonical_sha=True)
    assert pb_info["pb_sha"] == EXPECTED_PLAYBOOK_SEC4120_SHA256
    assert v35.HISTORICAL_EXPECTED_PLAYBOOK_LAYER_SCOPE_BODY_SHA256 == HISTORICAL_EXPECTED_PLAYBOOK_FOOTER_SHA256
    assert pb_info["footer_verified"] is True
    assert pb_info["canonical_sha_verified"] is True

    m_ft = re.search(
        r"(?m)^<!-- OPENISLET_CURRENT_LAYER_SCOPE -->\n(.*?)\n<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->[ \t]*$",
        pb,
        re.S,
    )
    assert m_ft is not None
    assert hashlib.sha256(m_ft.group(1).strip().encode("utf-8")).hexdigest() == EXPECTED_PLAYBOOK_FOOTER_SHA256


def test_02_ceg_v1_item3_m2831_polarity_and_fcmr_reclassification() -> None:
    ceg_path = ROOT / "data/extracted/context_evidence_graph_v1.json"
    assert ceg_path.stat().st_size < 25 * 1024 * 1024
    ceg = json.loads(ceg_path.read_text(encoding="utf-8"))

    # Exact entity counts stay invariant
    assert len(ceg["studies"]) == 1289
    assert len(ceg["arms"]) == 8023
    assert len(ceg["outcomes"]) == 14458
    assert len(ceg["edges"]) == 2632

    # Item 3: M2831:O4 (TOSO downregulation induced beta-cell apoptosis) flipped from inverted favorable -> unfavorable_or_toxic
    o4 = ceg["outcomes"]["M2831:O4"]
    assert o4["direction"] == "unfavorable_or_toxic"
    assert o4["quote_sha256"] == "41382c8c6eccfb90a637003d0292891709dca14155a7e22e450633ed8b1d0154"
    assert "IIP-0046" in o4["quantitative_summary"]

    # Companion proliferation outcomes re-checked: context_dependent_or_mixed (safety hazard in hPSC grafts)
    assert ceg["outcomes"]["M2831:O1"]["direction"] == "favorable_to_intervention"
    assert ceg["outcomes"]["M2831:O2"]["direction"] == "context_dependent_or_mixed"
    assert ceg["outcomes"]["M2831:O5"]["direction"] == "context_dependent_or_mixed"
    assert ceg["outcomes"]["M2831:O6"]["direction"] == "context_dependent_or_mixed"

    m2831_l1 = next(e for e in ceg["edges"] if e["edge_id"] == "M2831:L1")
    assert "FCMR" in m2831_l1["target_gate_or_module"]
    assert "25888699" in m2831_l1["claim_summary"] and "20042454" in m2831_l1["claim_summary"]


def test_03_ceg_v1_item4_m0116_fadd_fas_and_item5_m0032_leite_roster() -> None:
    ceg = json.loads((ROOT / "data/extracted/context_evidence_graph_v1.json").read_text(encoding="utf-8"))

    # Item 4: M0116:O2 & M0116:L1 carry BOTH FAS and FADD without trailing-hyphen drop
    o2 = ceg["outcomes"]["M0116:O2"]
    assert o2["direction"] == "favorable_to_intervention"
    assert "FAS" in o2["endpoint_name"] and "FADD" in o2["endpoint_name"]
    l1 = next(e for e in ceg["edges"] if e["edge_id"] == "M0116:L1")
    assert l1["relation"] == "supports"
    assert "O2" in l1["cited_outcome_ids"]
    assert "FAS" in l1["target_gate_or_module"] and "FADD " in l1["target_gate_or_module"]
    assert "FADD-dependent" not in l1["target_gate_or_module"]

    # Item 5: M0032:O3 (Leite 2020 Fig 1E FasR/CD95) symmetrically linked onto M0032:L3
    o3 = ceg["outcomes"]["M0032:O3"]
    assert o3["direction"] == "unfavorable_or_toxic"
    assert "M0032:L3" in o3.get("cited_by_edge_ids", [])
    l3 = next(e for e in ceg["edges"] if e["edge_id"] == "M0032:L3")
    assert "O3" in l3["cited_outcome_ids"]
    assert "M0032:O3" in l3["cited_outcome_tuples"]
    assert "FAS" in l3["target_gate_or_module"]


def test_04_decision_tree_proliferation_gate_fcmr_killswitch_and_id_hygiene() -> None:
    dt = json.loads((ROOT / "data/protocols/stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    blk = dt["fcmr_pre_screen_proliferation_and_ceg_fixes_iip_0046"]
    assert blk["decision_id"] == "DEC-126"
    assert blk["contribution_id"] == "IIP-0046"
    assert blk["live_odds_delta_pp"] == 0.0
    assert blk["gate_id_minted"] is None
    assert blk["graveyard_card_id_minted"] is None
    assert set(blk["sequential_ids_left_unused_for_later_waves"]) == {"GATE-32", "GY-032"}

    # Item 1: FCMR strictly held non-executable under GY-025 with Test 3 kill switch FIRST
    item1 = blk["item1_fcmr_non_executable_pre_screen_comparator"]
    assert item1["hgnc_symbol"] == "FCMR"
    assert item1["execution_status"] == "HELD_NON_EXECUTABLE_UNDER_GY_025"
    assert item1["dna_layer_fasta_deposited"] is False
    assert item1["aav6_donor_authorized"] is False
    steps = item1["single_plate_fail_closed_readout_order"]
    assert len(steps) == 3
    assert steps[0]["order"] == 1 and "KILL SWITCH" in steps[0]["name"] and "C3b/C5b-9" in steps[0]["assay"]
    assert steps[1]["order"] == 2 and "Ki-67" in steps[1]["assay"]
    assert steps[2]["order"] == 3 and "FADD-siRNA" in steps[2]["assay"]

    # Item 2: Proliferation safety gate routes to OQ-012 & GY-024, never credited as benefit
    item2 = blk["item2_locus3_fas_and_fcmr_beta_cell_proliferation_safety_gate"]
    assert item2["extends_gate_key"] == "locus3_multimir_modeb_challenger_gate_iip_0018"
    ref = item2["non_overridable_safety_referrals"]
    assert "299,573,228" in ref["oq012_clonogenic_bound"]
    assert "138.3 IU" in ref["gy024_stored_insulin_gate0s"]
    assert "NEVER" in ref["polarity_policy"]

    # Idea Graveyard stays at 31 total (GY-032 left unused for Wave 6)
    gy = json.loads((ROOT / "data/graveyard/idea_graveyard_v0.5.json").read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 26


def test_05_playbook_blueprint_and_decisions_log_sync() -> None:
    pb = (ROOT / "docs/STAGE-0-EXECUTION-PLAYBOOK.md").read_text(encoding="utf-8")
    bp = (ROOT / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8")
    texts = [pb, bp]
    dl_path = ROOT / "docs/PROJECT-DECISIONS-LOG.md"
    if dl_path.is_file():
        texts.append(dl_path.read_text(encoding="utf-8"))
    for txt in texts:
        assert "IIP-0046" in txt and "DEC-126" in txt
        assert "FCMR" in txt and "25888699" in txt and "20042454" in txt
        assert "Ki-67" in txt and "299,573,228" in txt and "138.3 IU" in txt
