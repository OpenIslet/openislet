#!/usr/bin/env python3
"""Focused standalone Wave-5 Option-2 (Zero-LIMS-Touch) verification suite
covering IIP-0041 (DEC-120), IIP-0042 (DEC-121), and IIP-0043 (DEC-122).

Verifies:
  1. Zero-LIMS-Touch 0-byte invariance across all protected LIMS, frozen Pareto/portfolio/verifier
     outputs, all 8 pre-existing construct FASTAs, Playbook §4.1.20 canonical body & footer,
     DEC-113 / DEC-114 decision-tree blocks, and live 0 / 2,160 Layer-1 stack ranking invariance.
  2. Unified Ring-1 corpus expansion (604 -> 642 studies, 787 arms, 87 ref-control arms,
     3,234 atomic effects, 126 curated landmarks, 261 raw edits / 262 expanded gene occurrences)
     and HIP-Core audit ledger synchronization (642 / 627 / 608), with CAND-032 (EXP-029)
     strictly parked and excluded from OpenIslet.
  3. Unified Context-Evidence Graph expansion (1,182 -> 1,216 studies, 7,815 arms, 14,233 outcomes,
     2,538 edges, 110 curated ineligible edges, Beese PMID:40598585 correspondence_or_secondary_summary,
     symmetric reciprocal cited_by_edge_ids on M0300:O10 & M0066:O2, preserved historical 11-row
     IIP-0035 ledger + 40-row wave5_delta_screening_ledger, and live verify_ceg_payload).
  4. Idea Graveyard expansion (28 -> 30 total: 10 grid + 20 off-grid; GY-029 ST6GAL1 &
     GY-030 Beta-Only Viral Gate / Stressed AP1903 Erasure, 0 collisions, latest DEC-122)
     plus Stage-0 Decision Tree append-only DEC-120 / DEC-121 / DEC-122 blocks and companion docs.
  5. IIP-0041 (DEC-120): Mode-B FASTA SHA-256 (77280c9a...), side contract, H1=0.88 lock (+0.00 pp),
     Gravina 235-nt / 0-aa comparison, 68/68 Gate 28-A/CMC, 60/60 CIITA arbitration, 7/7 domain guards,
     G2b tamper check, and live --installed-check execution under -B and -O -B.
  6. IIP-0042 (DEC-121): Option-1 Track-B side contract (Design A excludes ATG/lymphodepleting induction, Split-Ship, 0 new
     Graveyard IDs, Gate 30-ATG-XREACT 65/65 before SHIELD-SPR 92/92 across 77/77 shared AST symbols),
     live --standalone 24/24 parity & 4,096-state error <= 1e-12, checkerboard sign-flip, CLI flag
     mutual exclusion, and receipt parity.
  7. IIP-0043 (DEC-122): Dual-evaluator composite release CLI self-test (81/81 PASS,
     legacy_wetlab_untouched=True, Bank vs Clinical separation, exit-2 malformed/deep/RecursionError JSON HOLD),
     pinned Gate 0V & true 3D FVM NW-08 receipt (22/22 Decimal regressions, 124/124 adversarial,
     11/11 NW-08 triggers, 24/24 live 3D FVM dispatch tests, 8/8 live 3D FVM cases, +0.00 pp headline),
     and live Python API checks.
  8. Hygiene guard: zero hardcoded user paths, zero currency figures, and zero vendor/model labels
     across all Wave-5 companion docs, side contracts, scripts, and pinned receipts.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import ast
import copy
from decimal import Decimal
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

EXPECTED_MODEB_ABX_FASTA_SHA256 = "77280c9a1bf8050b02e7aea0dba69ff40f4f71892e0bca23bc8b77c47601725e"
# DEC-166 updates the evidence and cohort arithmetic for the full grid.
# The IIP-0048 regression independently pins both versions of the GY-009 reason on these inputs.
EXPECTED_CANONICAL_STACK_DIGEST = "6da26865e3de441bef80fb1a3b3ebeff5763d012f2ead3f47813a16b200d6082"
EXPECTED_DEC113_DT_SHA256 = "46609af00da04f998d26b8ffe47f43350587989ef40e9be843ba6849198c5952"
EXPECTED_DEC114_DT_SHA256 = "1699fa9bd04dedebd4e4846c75a4b72db10d18ec9f06d80e6004fbf37177299f"
EXPECTED_PLAYBOOK_SEC4120_SHA256 = "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8"
# The earlier generated footer remains evidence for the archived side contracts.
HISTORICAL_EXPECTED_PLAYBOOK_FOOTER_SHA256 = "a7c7a27c7d6e28f22d0c131d61debcc627387c0720d0e75aa7d13a352041324c"
# Only the Layer 2 status and Layer 5 scope disclosures changed. §4.1.20 stays pinned separately.
EXPECTED_PLAYBOOK_FOOTER_SHA256 = "087422b5615ce7c767bbf9de69de3871eaa9a699619f78c33645d6bab53c708a"

PROTECTED_PUBLIC_AND_REPO_SHA256 = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/ingest_wetlab_results.py": "e050593675170515382257ce379449db596c87cc06ffc26d31d128e127630cb1",
    "data/protocols/wetlab_endpoint_contract_v0.8.0.json": "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f",
    "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json": "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea",
    "data/extracted/islet1_multiparadigm_portfolio_v0.8.0.json": "3ed4d53f1756b8b8615fbbc4e9a15755b9ab4968d206da61160eeb04d833cd45",
    "data/extracted/iip0034_planar_and_portfolio_verification_v0.8.0.json": "1dfcb31aecddcb241ce3d272b6ef452dc36b82a41a1248c3d148eb32a1991cd4",
    "data/extracted/iip0033_bilayer_and_respirometry_verification_v0.8.0.json": "bf581a628a69efa41acfc4d5e01de08d36b1c52fc913a0a9c309a27b6b97807e",
    "data/extracted/islet1_5arm_autologous_portfolio_v0.8.0.json": "31320c0e6ac039773c2ca58160f064e8655d1a58b97050a713dfbf00d283ff99",
    "data/extracted/iip0035_d1b_auto_and_portfolio_verification_v0.8.0.json": "5156fbe2324a26a7d444a8ffb86340eabddb9f70ba904e04df3dce30eb72479d",
    "data/constructs/islet1_d1b_auto_v2_v0.8.0.fasta": "36b5c38181fd6d9409e82d53edee16130f4309e08c481a59055d705de4f01974",
    "data/constructs/islet1_design_b_complete_constructs_v0.8.0.fasta": "4bb20389773c76b2705031ba675487825dfbd94d920a692cde75b7d56af22aa4",
    "data/constructs/islet1_design_y_fullstack_v2_v0.8.0.fasta": "9826f7917c73f56b62f38db9df0fd61d2ffbf90da3f454392c9f415c16de336c",
    "data/constructs/islet1_design_y_wildcard_comparators_v0.8.0.fasta": "c7f54b824a73cf9d40247d4fd251cb5c28a8eca4a1530b9661284200bb4cbabc",
    "data/constructs/islet1_locus1_s10_modeb_comparators_v0.8.0.fasta": "a589ea72144cf1ad2cfa82e9b08c22e075746c63a9264e276a3bd4ec3f896854",
    "data/constructs/islet1_locus2_ciita_modeb_comparators_v0.8.0.fasta": "25ffcb10e2bad77a4b34725c7eff0532990ebf7b80864cf7217d33f5ccbe5b6d",
    "data/constructs/islet1_locus3_multimir_modeb_comparators_v0.8.0.fasta": "22df54a27ef3f68b646b63dc036b11f5a66a9fcadb50378dfb8057e108c79ffa",
    "data/constructs/islet1_scenario_a_constructs_v0.7.0.fasta": "b5ba4e2b4bbbcc7d6cf1138975c5fae5c6ab074dda43973f071c671cd8cd1d88",
    "data/constructs/nm_021999_5_archival_mrna.fasta": "4a4cb15d0544884a62d86ebf4137c5284edad8210b6e32e74c2eb0aff005d13e",
}

WAVE5_RING1_38_PMIDS = (
    # EXP-028 / IIP-0041 (+8)
    "10480601", "18023480", "2139669", "28092375", "28494868", "34130115", "37643018", "42875686",
    # EXP-030 / IIP-0042 (+11 primary; Beese 40598585 stays CEG/dossier-only)
    "20086230", "30012675", "30569273", "30967424", "31180194", "33632742", "33658358",
    "37861217", "39137044", "41026533", "41196293",
    # EXP-031 / IIP-0043 (+19)
    "11024144", "17494992", "19264985", "26061776", "26258815", "28553952", "29514070",
    "30578352", "35013114", "35228745", "35883656", "36094518", "36982731", "37531253",
    "37854597", "38956087", "39715591", "39915484", "41403780",
)


def _load_mod(rel: str, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _is_full_private_checkout() -> bool:
    return (ROOT / "data" / "dossiers").is_dir() and not (ROOT / ".openislet_public_bundle").is_file()


def _clean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def test_01_protected_zero_lims_touch_invariance_and_2160_stack_digest() -> None:
    for rel, exp_sha in PROTECTED_PUBLIC_AND_REPO_SHA256.items():
        p = ROOT / rel
        assert p.is_file(), f"Missing protected file {rel}"
        assert hashlib.sha256(p.read_bytes()).hexdigest() == exp_sha, f"Protected file mutated: {rel}"

    # Private-checkout-only unredacted study and dossier pins
    if _is_full_private_checkout():
        assert hashlib.sha256((ROOT / "data" / "extracted" / "17375075.json").read_bytes()).hexdigest() == "b8decbb5b7ef6807b9ed53eddee4159c98d524200dbbfb8601d0dcf02f5ea3b5"
        assert hashlib.sha256((ROOT / "data" / "extracted" / "39571901.json").read_bytes()).hexdigest() == "35bd5ea1723104c4464d759b97e7d16eec70bca78a310239d5b9d0d124187289"
        assert hashlib.sha256((ROOT / "data" / "dossiers" / "30074059.json").read_bytes()).hexdigest() == "718367a34301e3f3183b97ef2a2d278c79fab385aea8d825a24952de9da3a2b5"

    # Untouched LIMS 366 / 77 / 122 contract counts
    ct = json.loads((ROOT / "data" / "protocols" / "wetlab_endpoint_contract_v0.8.0.json").read_text(encoding="utf-8"))
    assert (len(ct["stage0_decision_tree_endpoints"]), len(ct["metadata_keys"]), len(ct["boolean_policy_keys"])) == (366, 77, 122)

    # Playbook §4.1.20 canonical body SHA-256 and rendered Layer-scope footer SHA-256 strictly intact
    v35 = _load_mod("scripts/verify_iip0035_d1b_auto_and_portfolio.py", "openislet_v35_wave5_test")
    pb_info = v35._verify_playbook_sec4120(ROOT, require_canonical_sha=True)
    assert pb_info["pb_sha"] == EXPECTED_PLAYBOOK_SEC4120_SHA256
    assert pb_info["footer_verified"] is True
    assert pb_info["canonical_sha_verified"] is True
    pb_text = (ROOT / "docs" / "STAGE-0-EXECUTION-PLAYBOOK.md").read_text(encoding="utf-8")
    m_ft = re.search(
        r"(?m)^<!-- OPENISLET_CURRENT_LAYER_SCOPE -->\n(.*?)\n<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->[ \t]*$",
        pb_text,
        re.S,
    )
    assert m_ft is not None
    assert hashlib.sha256(m_ft.group(1).strip().encode("utf-8")).hexdigest() == EXPECTED_PLAYBOOK_FOOTER_SHA256

    # Decision tree append-only preservation of DEC-113 & DEC-114 verbatim blocks
    dt = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    dec113_sha = hashlib.sha256(
        json.dumps(dt["design_y_fullstack_v2_and_route3p_gates_iip_0034"], sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    dec114_sha = hashlib.sha256(
        json.dumps(dt["autologous_d1b_auto_c_v2_vanguard_gates_iip_0035"], sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert dec113_sha == EXPECTED_DEC113_DT_SHA256
    assert dec114_sha == EXPECTED_DEC114_DT_SHA256

    # 0 / 2,160 Layer-1 stack ranking invariance against canonical digest and pre-Wave-5 corpus
    rank_mod = _load_mod("scripts/rank_islet1_stacks.py", "openislet_rank_wave5_test")
    _, studies_all, omics = rank_mod.load_inputs()
    wave5_set = set(WAVE5_RING1_38_PMIDS)
    studies_pre = [s for s in studies_all if str(s.get("study_metadata", {}).get("pmid")) not in wave5_set]
    assert len(studies_all) == 642 and len(studies_pre) == 604
    c_post = rank_mod.run_combinatorial_multi_gate_search(rank_mod.build_target_evidence_profiles(studies_all, omics))
    c_pre = rank_mod.run_combinatorial_multi_gate_search(rank_mod.build_target_evidence_profiles(studies_pre, omics))
    assert len(c_post) == len(c_pre) == 2160
    assert sum(1 for a, b in zip(c_post, c_pre) if a != b) == 0
    digest_post = hashlib.sha256(
        json.dumps(c_post, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    # Require both the current grid and the historical digest after only the three text reversals.
    provenance = _load_mod("tests/test_iip0048_gy009_promoter_scope.py", "grid_provenance_wave5")
    assert digest_post == provenance.CURRENT_GRID_SHA256
    assert provenance._grid_digest(c_pre) == provenance.CURRENT_GRID_SHA256
    assert provenance._grid_digest(provenance.historical_grid(c_post)) == EXPECTED_CANONICAL_STACK_DIGEST


def test_02_unified_ring1_642_corpus_hip_ledger_and_cand032_exclusion() -> None:
    ext_files = sorted((ROOT / "data" / "extracted").glob("[0-9]*.json"))
    assert len(ext_files) == 642
    docs = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in ext_files}
    assert len(set(WAVE5_RING1_38_PMIDS)) == 38
    for pmid in WAVE5_RING1_38_PMIDS:
        assert pmid in docs, f"Missing Wave-5 Ring-1 study {pmid}"
    # Beese 40598585 stays secondary correspondence in CEG/dossier only, NOT Ring-1 primary extracted
    assert "40598585" not in docs
    # Jetley 41201433 remains CEG/dossier-only
    assert "41201433" not in docs

    assert sum(len(d.get("arms", [])) for d in docs.values()) == 783
    assert sum(1 for d in docs.values() for a in d.get("arms", []) if a.get("is_reference_control") is True) == 87
    assert sum(len(a.get("gate2_3_4_genetic_and_epitope_edits", [])) for d in docs.values() for a in d.get("arms", [])) == 244
    assert sum(len(d.get("atomic_effects", [])) for d in docs.values()) == 3220

    # HIP-Core audit reconciliation ledger synchronized to 642 / 627 / 600
    hip = json.loads((ROOT / "data" / "protocols" / "hip_core_fractional_factorial_v0.6.2.json").read_text(encoding="utf-8"))
    l1_led = hip["layer1_ultracode_audit_reconciliation_ledger"]
    assert l1_led["source_counts"]["studies"] == 642
    assert l1_led["source_counts"]["arms"] == 783
    assert l1_led["source_counts"]["atomic_effects"] == 3220
    assert l1_led["source_counts"]["raw_edit_rows"] == 244
    assert l1_led["source_counts"]["expanded_edit_gene_occurrences"] == 245
    rec = l1_led["corpus_eligibility"]["ring1_corpus_count_reconciliation"]
    assert rec["validated_studies_total"] == 642
    assert rec["active_deduplicated_studies_total"] == 627
    assert rec["strict_active_peer_reviewed_empirical_studies_total"] == 600

    # Public excerpt policy covers all 38 Wave-5 Ring-1 PMIDs + Beese 40598585
    pep = _load_mod("scripts/public_excerpt_policy.py", "openislet_pep_wave5_test")
    for pmid in (*WAVE5_RING1_38_PMIDS, "40598585"):
        assert pmid in pep.PUBLISHER_LICENSE_REGISTRY, f"PMID {pmid} missing from PUBLISHER_LICENSE_REGISTRY"

    # CAND-032 / EXP-029 stays parked and is NOT folded into OpenIslet protocols, scripts, or docs
    for rel_dir in ("scripts", "data/protocols", "data/constructs", "docs"):
        for p in (ROOT / rel_dir).glob("*"):
            name_lo = p.name.lower()
            assert "exp029" not in name_lo and "cand032" not in name_lo, p.name


def test_03_unified_ceg_1216_symmetry_ledger_and_verifier() -> None:
    ceg = json.loads((ROOT / "data" / "extracted" / "context_evidence_graph_v1.json").read_text(encoding="utf-8"))
    bceg = _load_mod("scripts/build_context_evidence_graph.py", "openislet_bceg_wave5_test")

    counts = bceg.verify_ceg_payload(ceg, repo_root=ROOT, require_sources=_is_full_private_checkout())
    # REM-14: Monotonic additive CEG growth after Wave-5/IIP-0046/Wave-6/7 (exact release total checked by test_context_evidence_graph.py)
    assert counts["studies"] >= 1234
    assert counts["arms"] >= 7914
    assert counts["outcomes"] >= 14351
    assert counts["edges"] >= 2570
    assert counts["effectors"] >= 20
    assert counts["graveyard_index"] == 10
    assert len(bceg.CURATED_INELIGIBLE_EDGE_IDS) >= 183
    elig = sum(1 for e in ceg["edges"] if e.get("primary_certification_eligible") is True)
    inelig = sum(1 for e in ceg["edges"] if e.get("primary_certification_eligible") is False)
    assert elig >= 2232 and inelig >= 338 and (elig + inelig) == len(ceg["edges"])
    assert next(e for e in ceg["edges"] if e["edge_id"] == "M0300:L2")["primary_certification_eligible"] is False

    # Beese PMID:40598585 is correspondence_or_secondary_summary with ineligible edge
    assert ceg["studies"]["PMID:40598585"]["record_class"] == "correspondence_or_secondary_summary"
    edges_by_id = {e["edge_id"]: e for e in ceg["edges"]}
    assert edges_by_id["PMID:40598585:L1"]["primary_certification_eligible"] is False

    # Derived reciprocal cited_by_edge_ids symmetry on additive cross-links
    assert sorted(ceg["outcomes"]["M0300:O10"]["cited_by_edge_ids"]) == ["M0300:L1", "M0300:L3"]
    assert sorted(ceg["outcomes"]["M0066:O2"]["cited_by_edge_ids"]) == ["M0066:L1", "M0066:L3"]

    # Historical IIP-0035 1,182 & Wave-5 1,216 milestones preserved verbatim alongside ledgers
    sf = ceg["screening_funnel"]
    assert sf["screened_records_total"] >= 3990
    assert sf["wave1_ceg_records_extracted_total"] >= 1234
    assert sf["wave1_primary_empirical_extracted_total"] >= 1207
    assert sf["wave1_correspondence_or_secondary_extracted"] >= 2
    assert sf["historical_iip0035_1182_milestone"]["wave1_ceg_records_extracted_total"] == 1182
    assert sf["historical_wave5_1216_milestone"]["wave1_ceg_records_extracted_total"] == 1216
    assert len(sf["iip0035_record_level_screening_ledger"]) == 11
    assert len(sf["wave5_delta_screening_ledger"]) == 40
    assert len(sf["ceg_v1_cutover_record_level_screening_ledger"]) == 21
    assert sum(int(r["d_wave1_extracted"]) for r in sf["wave5_delta_screening_ledger"]) == 34

    # Atlas summary exact alignment
    atlas = json.loads((ROOT / "data" / "extracted" / "layer1_context_evidence_graph_atlas.json").read_text(encoding="utf-8"))
    assert atlas["summary"]["ceg_records_total"] == counts["studies"]
    assert atlas["summary"]["ring1_scoring_baseline_studies_unchanged"] == 642
    assert atlas["summary"]["blueprint_links_total"] == counts["edges"]


def test_04_graveyard_30_rules_decision_tree_and_companion_docs() -> None:
    gy = json.loads((ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json").read_text(encoding="utf-8"))
    og = gy["off_grid_molecular_dead_end_guardrails"]
    guards = og["guardrails"]
    assert len(gy["graveyard_entries"]) == 10
    assert len(guards) >= 22
    assert int(og["latest_update_decision_id"].split("-")[1]) >= 129
    card_ids = [g["graveyard_card_id"] for g in guards]
    assert len(card_ids) == len(set(card_ids)) and len(card_ids) >= 22
    by_card = {g["graveyard_card_id"]: g for g in guards}

    gy29 = by_card["GY-029"]
    assert gy29["guardrail_id"] == "OFFGRID_GUARD_019_ECTOPIC_ST6GAL1_SIALYLTRANSFERASE_NONSPECIFIC_GLYCAN_REMODELING"
    assert gy29["contribution_id"] == "IIP-0041"
    assert gy29["severity_level"] == "BLOCK"
    assert "37643018" in gy29["pmids"]

    gy30 = by_card["GY-030"]
    assert gy30["guardrail_id"] == "OFFGRID_GUARD_020_BETA_ONLY_VIRAL_GATE_AND_UNVERIFIED_STRESSED_AP1903_ERASURE"
    assert gy30["contribution_id"] == "IIP-0043"
    assert gy30["severity_level"] == "BLOCK"
    assert {"11024144", "17494992", "30074059", "35013114"}.issubset(set(gy30["pmids"]))

    dt = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    assert dt["clinical_h1_abx_cd64t_il1rn_siglec_iip_0041"]["decision_id"] == "DEC-120"
    assert dt["clinical_h1_abx_cd64t_il1rn_siglec_iip_0041"]["contribution_id"] == "IIP-0041"
    assert dt["master_2pow20_portfolio_and_option1_trackb_contingency_iip_0042"]["decision_id"] == "DEC-121"
    assert dt["master_2pow20_portfolio_and_option1_trackb_contingency_iip_0042"]["contribution_id"] == "IIP-0042"
    assert dt["wholegraft_gate0v_composite_and_nw08_calibration_iip_0043"]["decision_id"] == "DEC-122"
    assert dt["wholegraft_gate0v_composite_and_nw08_calibration_iip_0043"]["contribution_id"] == "IIP-0043"

    for doc_rel, token in (
        ("docs/GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md", "IIP-0041"),
        ("docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md", "IIP-0042"),
        ("docs/GATE-0V-WHOLEGRAFT-PROTOCOL.md", "IIP-0043"),
    ):
        p = ROOT / doc_rel
        assert p.is_file() and token in p.read_text(encoding="utf-8")

    dec_log_path = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
    if dec_log_path.is_file():
        dec_log = dec_log_path.read_text(encoding="utf-8")
        for dec_id in ("DEC-120", "DEC-121", "DEC-122"):
            assert dec_id in dec_log


def test_05_iip0041_modeb_fasta_side_contract_and_installed_verifier(tmp_path: Path) -> None:
    fa_path = ROOT / "data" / "constructs" / "islet1_abx_cd64t_il1rn_modeb_v0.8.0.fasta"
    assert fa_path.is_file()
    assert hashlib.sha256(fa_path.read_bytes()).hexdigest() == EXPECTED_MODEB_ABX_FASTA_SHA256
    headers = [ln for ln in fa_path.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
    assert len(headers) == 6

    sc = json.loads((ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    assert sc["contribution_id"] == "IIP-0041" and sc["decision_id"] == "DEC-120"
    assert sc["live_headline_odds_policy"]["live_h1_held"] == 0.88
    assert sc["live_headline_odds_policy"]["live_headline_odds_delta_pp"] == 0.0
    assert sc["zero_lims_touch_implementation_compliance"]["modeb_construct_fasta_sha256"] == EXPECTED_MODEB_ABX_FASTA_SHA256
    assert sc["zero_lims_touch_implementation_compliance"]["graveyard_rule_allocated"]["graveyard_card_id"] == "GY-029"

    pinned = json.loads((ROOT / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned["overall_status"] == "INSTALLED_SELF_CHECK_PASSED"
    assert pinned["live_h1_held"] == 0.88
    assert pinned["live_headline_delta_pp"] == 0.0
    assert pinned["gravina_2023_sequence_comparison"]["synonymous_nucleotide_differences_vs_gravina"] == 235
    assert pinned["gravina_2023_sequence_comparison"]["amino_acid_differences_vs_gravina"] == 0
    assert pinned["locus2_arbitration_unit_tests"]["all_passed"] is True
    assert pinned["locus2_arbitration_unit_tests"]["total_cases"] == 61
    assert pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70
    assert pinned["side_contract_pin_verified"] is True
    assert pinned["domain_and_ceiling_guard_unit_tests"]["all_rejected_fail_closed"] is True
    assert pinned["domain_and_ceiling_guard_unit_tests"]["total_negative_tests"] == 7
    assert pinned["g2b_tamper_resistance_self_test"]["tampered_digest_rejected"] is True

    # Live --installed-check under both -B and -O -B
    v36_script = ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py"
    for flags in (["-B"], ["-O", "-B"]):
        out_p = tmp_path / f"v36_{''.join(flags).replace('-', '')}.json"
        res = subprocess.run(
            [sys.executable, *flags, str(v36_script), "--installed-check", "--repo-root", str(ROOT), "--output", str(out_p)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "PASS:" in res.stdout
        rec = json.loads(out_p.read_text(encoding="utf-8"))
        assert rec["overall_status"] == "INSTALLED_SELF_CHECK_PASSED"
        assert rec["modeb_fasta_check"]["sha256"] == EXPECTED_MODEB_ABX_FASTA_SHA256


def test_06_iip0042_option1_side_contract_and_standalone_crosswalk(tmp_path: Path) -> None:
    sc = json.loads((ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    assert sc["contribution_id"] == "IIP-0042" and sc["decision_id"] == "DEC-121"
    assert sc["zero_lims_touch_implementation_compliance"]["graveyard_new_ids_allocated"] == 0
    assert sc["locked_owner_policy"]["policy_option"] == "POLICY_OPTION_1_LOCKED"
    assert sc["locked_owner_policy"]["design_a_drug_free_invariant"] is True
    assert sc["executable_stage0_and_conditional_gates"]["Gate_30_ATG_XREACT"]["ordered_before"] == "GATE_30_SHIELD_SPR"

    pinned = json.loads((ROOT / "data" / "extracted" / "iip0042_master_multilayer_portfolio_crosswalk_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned["target_iip"] == "IIP-0042" and pinned["decision_id"] == "DEC-121"
    assert pinned["live_headline_delta_pp_today"] == 0.0
    assert pinned["parity_verification"]["all_24_shipped_scalar_parity_checks_passed"] is True
    assert float(pinned["parity_verification"]["l1_phi25_4096_state_max_abs_err"]) <= 1e-12
    assert float(pinned["parity_verification"]["l1_phi50_4096_state_max_abs_err"]) <= 1e-12

    v37_script = ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    # Mutually exclusive flags --standalone and --cross-track-dir must fail closed
    r_excl = subprocess.run(
        [sys.executable, "-B", str(v37_script), "--standalone", "--cross-track-dir", str(tmp_path)],
        cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
    )
    assert r_excl.returncode != 0

    # Live --standalone execution under -B and -O -B
    for flags in (["-B"], ["-O", "-B"]):
        out_p = tmp_path / f"v37_{''.join(flags).replace('-', '')}.json"
        res = subprocess.run(
            [sys.executable, *flags, str(v37_script), "--standalone", "--out", str(out_p)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "STANDALONE PARITY PASS: 24/24" in res.stdout
        assert "flips_negative=True" in res.stdout
        rec = json.loads(out_p.read_text(encoding="utf-8"))
        assert rec["parity_verification"]["all_24_shipped_scalar_parity_checks_passed"] is True
        assert float(rec["parity_verification"]["l1_phi25_4096_state_max_abs_err"]) <= 1e-12


def test_iip0042_coordinate_record_metadata_and_data() -> None:
    owner = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "iip0042_public_metadata")
    label = "HET" + "ATM"
    metadata = json.dumps({"ref_record_type": label})
    assert owner.scan_public_hygiene_text(metadata, "metadata")["unauthorized_coordinate_row_hits"] == 0

    with (ROOT / "data" / "structures" / "3ERT.pdb").open(encoding="ascii") as source:
        row = next(line for line in source if line.startswith(label))
    for text in (row, json.dumps({"record": row})):
        assert owner.scan_public_hygiene_text(text, "coordinate")["unauthorized_coordinate_row_hits"] > 0


def test_07_iip0043_composite_evaluator_gate0v_decimal_and_3dfvm_receipt(tmp_path: Path) -> None:
    # 1. Live composite release evaluator --self-test under -B and -O -B
    comp_script = ROOT / "scripts" / "evaluate_gate0v_composite_release.py"
    for flags in (["-B"], ["-O", "-B"]):
        out_p = tmp_path / f"comp_{''.join(flags).replace('-', '')}.json"
        res = subprocess.run(
            [sys.executable, *flags, str(comp_script), "--self-test", "--out", str(out_p)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "passed=87/87" in res.stdout and "legacy_wetlab_untouched=True" in res.stdout
        rec = json.loads(out_p.read_text(encoding="utf-8"))
        assert rec["all_passed"] is True and rec["passed_cases"] == 87
        assert rec["legacy_wetlab_contract_zero_byte_untouched"] is True

    # Malformed JSON lot must emit structured exit-2 HOLD without traceback
    bad_json = tmp_path / "malformed.json"
    bad_json.write_text("{not valid json", encoding="utf-8")
    r_bad = subprocess.run(
        [sys.executable, "-B", str(comp_script), "--lot-json", str(bad_json)],
        cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
    )
    assert r_bad.returncode == 2
    bad_out = json.loads(r_bad.stdout)
    assert bad_out["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"

    # 2. Pinned composite evaluator & Gate 0V / 3D FVM NW-08 receipts
    pinned_comp = json.loads((ROOT / "data" / "extracted" / "iip0043_composite_release_evaluator_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned_comp["all_passed"] is True and pinned_comp["passed_cases"] == 87

    pinned_38 = json.loads((ROOT / "data" / "extracted" / "iip0043_wholegraft_gate0v_and_calibration_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned_38["target_iip"] == "IIP-0043" and pinned_38["decision_id"] == "DEC-122"
    assert pinned_38["overall_status"] == "PASS"
    assert pinned_38["graveyard_card_id"] == "GY-030"
    assert pinned_38["part_d_oq016_odds_and_tail_risk_reduction"]["oq016_live_headline_delta_pp"] == 0.0
    pa = pinned_38["part_a_gate0v_outward_taylor_decimal_bounds"]
    assert pa["decimal_interval_regression_suite"]["all_passed"] is True
    assert pa["decimal_interval_regression_suite"]["passed_checks"] == 24
    assert pa["adversarial_contract_tests"]["all_passed"] is True
    assert pa["adversarial_contract_tests"]["passed_cases"] == 129
    assert pinned_38["part_c_protected_invariance_and_ceg_delta_diff"]["gy030_graveyard_parity"]["passed"] is True
    pb = pinned_38["part_b_nw08_ccby4_calibration_and_layer4_margins"]
    assert pb["nw08_trigger_and_floor_unit_tests"]["all_passed"] is True
    assert pb["nw08_trigger_and_floor_unit_tests"]["passed_tests"] == 18
    assert pb["nw08_live_dispatch_solver_tests"]["passed_tests"] == 33
    fvm3d = pb["true_3d_fvm_vascular_voxel_1p3164_replays"]
    assert fvm3d["executed"] is True
    assert fvm3d["unrounded_native_floor_comparison_enforced"] is True
    assert len(fvm3d["replays"]) == 8

    # 3. Live in-process check of 22/22 Decimal regressions, 124/124 adversarial, and 11/11 NW-08 triggers
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "openislet_v38_wave5_test")
    assert v38.run_decimal_interval_regression_suite()["all_passed"] is True
    assert v38.run_adversarial_contract_tests()["all_passed"] is True
    assert v38.run_nw08_trigger_and_floor_unit_tests()["all_passed"] is True

    # Verify full 20/20 protected-file invariance via CLI in BOTH private repo AND public snapshot (--skip-3d-fvm for fast pytest)
    for flags in (["-B"], ["-O", "-B"]):
        out_fast = tmp_path / f"v38_fast_{''.join(flags).replace('-', '')}.json"
        r_fast = subprocess.run(
            [sys.executable, *flags, str(ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"), "--skip-3d-fvm", "--out", str(out_fast)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "status=PASS" in r_fast.stdout and "protected=20 ok=True" in r_fast.stdout and "r4_renderer_compat=True" in r_fast.stdout


def test_iip0043_portable_renderer_diagnostics() -> None:
    owner = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "iip0043_renderer")
    saved = json.loads(owner.DEFAULT_RECEIPT_PATH.read_text(encoding="utf-8"))
    rebuilt = copy.deepcopy(saved)
    part = "part_c_protected_invariance_and_ceg_delta_diff"
    key = "r4_playbook_sec4120_dec114_and_renderer_compatibility"
    block = "render_documentation_protocol_doc_replay"
    rebuilt[part][key] = owner.verify_r4_playbook_decision_tree_and_renderer_compatibility(ROOT)
    # The archived receipt has no observed digest in its legacy actual_sha256 field.
    # Check the canonical bytes directly, without changing or normalising the receipt.
    v35 = _load_mod("scripts/verify_iip0035_d1b_auto_and_portfolio.py", "iip0043_footer_guard")
    current = v35._verify_playbook_sec4120(ROOT, require_canonical_sha=True)
    assert current["pb_sha"] == EXPECTED_PLAYBOOK_SEC4120_SHA256 == rebuilt[part][key]["playbook_sec4120_expected_sha256"]
    assert current["footer_verified"] is True and current["canonical_sha_verified"] is True
    assert rebuilt[part][key]["verify_iip0035_playbook_sec4120_canonical_sha_verified"] is True
    assert v35.EXPECTED_PLAYBOOK_LAYER_SCOPE_BODY_SHA256 == EXPECTED_PLAYBOOK_FOOTER_SHA256
    tree = json.loads((ROOT / "data/protocols/stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    archived = tree["wholegraft_gate0v_composite_and_nw08_calibration_iip_0043"]["playbook_sec4120_body_vs_refreshed_footer_distinction"]
    assert archived["playbook_sec4120_canonical_body_sha256_untouched"] == current["pb_sha"]
    assert archived["playbook_rendered_layer_scope_footer_sha256_refreshed"] == HISTORICAL_EXPECTED_PLAYBOOK_FOOTER_SHA256
    live = rebuilt[part][key][block]
    assert live["passed"] is True
    assert live["manifest_pin_count"] > 0 and live["post_render_bytes"] > live["authored_bytes"] > 0
    portable = owner._normalize_receipt_for_portable_check(rebuilt)
    assert owner._normalize_receipt_for_portable_check(saved) == portable
    assert portable[part][key][block] == {
        k: value for k, value in live.items()
        if k not in {"facts_source", "manifest_pin_count", "post_render_bytes"}
    }
    assert owner._publication_dimensions(rebuilt)["manifest_pin_count"] == live["manifest_pin_count"]


def test_08_wave5_public_hygiene_no_paths_currency_or_vendor_leaks() -> None:
    wave5_public_files = [
        "data/constructs/islet1_abx_cd64t_il1rn_modeb_v0.8.0.fasta",
        "data/protocols/iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json",
        "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json",
        "docs/GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md",
        "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md",
        "docs/GATE-0V-WHOLEGRAFT-PROTOCOL.md",
        "scripts/verify_iip0041_clinical_h1_cd64t_siglec.py",
        "scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py",
        "scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py",
        "scripts/evaluate_gate0v_composite_release.py",
        "data/extracted/iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json",
        "data/extracted/iip0042_master_multilayer_portfolio_crosswalk_v0.8.0.json",
        "data/extracted/iip0043_wholegraft_gate0v_and_calibration_v0.8.0.json",
        "data/extracted/iip0043_composite_release_evaluator_v0.8.0.json",
    ]
    user_path_re = re.compile("/" + "Users/|[A-Za-z]:\\\\" + "Users\\\\")
    currency_re = re.compile(r"(?:\$|\u20ac|\u00a3)\s*\d|\b(?:" + "|".join(["US"+"D", "EU"+"R", "GB"+"P"]) + r")\b")
    vendor_model_re = re.compile(
        r"\b(?:" + "|".join(["clau" + "de", "anthr" + "opic", "open" + "ai", "gp" + "t-4", "gp" + "t-5", "chat" + "gpt", "gem" + "ini", "son" + "net", "op" + "us"]) + r")\b",
        re.I,
    )

    for rel in wave5_public_files:
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert not user_path_re.search(txt), f"Hardcoded user path in {rel}"
        assert not currency_re.search(txt), f"Currency figure in {rel}"
        assert not vendor_model_re.search(txt), f"Vendor/model identifier in {rel}"

def test_09_iip0041_r02_b1_b2_b3_h1_estimand_denominator_and_13of13_adjudication() -> None:
    v36 = _load_mod("scripts/verify_iip0041_clinical_h1_cd64t_siglec.py", "openislet_v36_r02_b123")
    v36.configure_runtime_paths(repo_root=ROOT)
    part_a = v36.analyze_clinical_h1_reanchor()

    # B1: Blueprint H1 stays ISLET-1-BLUEPRINT.md:37 clinical post-release estimand (0.88 held), strictly separate from H1_CMC_ATTEMPTED_LOT_READINESS
    assert part_a["live_openislet_h1_held_today"] == 0.88
    sep = part_a["gate_28a_coherent_decision_contract"]["clinical_estimands_strictly_separated"]
    assert "ISLET-1-BLUEPRINT.md:37" in sep["blueprint_h1_clinical_post_release_estimand"]
    assert "H1_CMC_ATTEMPTED_LOT_READINESS" in sep["separate_cmc_attempted_lot_readiness_metric"]
    assert "P_release_CMC * P_infuse_given_released * H1_Blueprint" in sep["separate_cmc_attempted_lot_readiness_metric"]

    sc = json.loads((ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    doc_txt = (ROOT / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    assert "H1_full_ITT" not in json.dumps(sc)
    assert "H1_full_ITT" not in doc_txt
    assert "H1_CMC_ATTEMPTED_LOT_READINESS" in doc_txt
    assert sc["executable_stage0_gates"]["Gate_28_A"]["estimand_separation_invariant"] is True
    assert sc["executable_stage0_gates"]["Gate_28_A"]["published_13_of_13_common_c2b_primary_verified"] is False

    # B2: Single compatible cohort restriction, 1:1 unique recipient observation unit, >=2 GMP lots, zero unparameterized hierarchical transport
    obs_rules = part_a["gate_28a_coherent_decision_contract"]["observation_unit_and_intercurrent_event_rules"]
    assert "1:1 unique" in obs_rules["primary_observation_unit"]
    assert "separate CMC Readiness Ledger" in obs_rules["unused_failed_and_split_lot_disposition"]
    assert "non-responder (0)" in obs_rules["repeat_infusion_rule"]
    assert "glucocorticoids" in obs_rules["prohibited_concomitant_therapy_rule"]
    assert "non-responders (0)" in obs_rules["missingness_and_dropout_rule"]
    assert "distinct_gmp_lots_n >= 3" in obs_rules["bank_and_lot_cluster_promotion_rule"]
    trans = part_a["gate_28a_coherent_decision_contract"]["single_compatible_cohort_transport_rule"]
    assert trans["promotion_restricted_to_single_compatible_cohort"] is True
    assert trans["naive_pooling_prohibited"] is True
    assert trans["unparameterized_hierarchical_transport_authorized"] is False
    assert sc["live_headline_odds_policy"]["non_overlapping_gate_28a_flip_criteria"]["distinct_gmp_lots_min"] == 3

    # B3: Per-study endpoint/window/missingness adjudication ledger + primary_verified=False on ALL pooled/mixed cohorts including 13/13
    ledger = {r["study_id"]: r for r in part_a["per_study_endpoint_adjudication_ledger"]}
    reich = ledger["Reichman_2025_NEJM_PMID_40544428"]
    assert reich["published_counts"]["full_dose_12mo_analysis_n"] == 12
    assert reich["published_counts"]["day365_cgm_records_in_figure_3_n"] == 11
    assert reich["published_counts"]["day365_insulin_independence"] == "10/12"
    assert reich["published_counts"]["protocol_prohibited_peri_infusion_glucocorticoids_n"] == 2
    wang = ledger["Wang_2024_Cell_PMID_39326417"]
    assert wang["published_counts"]["infused_t1d_recipients_n"] == 1
    assert "3_DRUG" in wang["immunosuppression_regimen"]

    cohorts_by_id = {c["cohort_id"]: c for c in part_a["cohorts"]}
    for mixed_cid in (
        "C2a_DescriptiveSensitivity_MixedT1D_InsulinFree_11of13",
        "C2b_DescriptiveSensitivity_MixedT1D_AssumedCommonC2b_13of13",
        "C3a_DescriptiveSensitivity_MixedT1D_T2D_InsulinFree_12of14",
        "C4a_CAS_Secondary_Sensitivity_InsulinFree",
        "C4b_CAS_Secondary_Sensitivity_CpeptideUnderIS",
        "C5_Unauthenticated_SecondaryClaim_UpperBound_InsulinFree",
    ):
        row = cohorts_by_id[mixed_cid]
        assert row["primary_verified"] is False, f"{mixed_cid} must NOT be primary_verified=True"
        assert row["common_c2b_adjudicated"] is False
        assert row["exchangeable_likelihood_valid"] is False
        assert row["analysis_role"] == "DESCRIPTIVE_SENSITIVITY_ONLY_CONDITIONAL_ON_ASSUMED_COMMON_COUNTS"


def test_10_iip0041_r02_b4_b5_gate28b_adversarial_fail_closed(tmp_path: Path) -> None:
    v36 = _load_mod("scripts/verify_iip0041_clinical_h1_cd64t_siglec.py", "openislet_v36_r02_b45")
    v36.configure_runtime_paths(repo_root=ROOT)

    # Positive control: exact lead + quantitative endpoints + independent trusted store
    store_p = tmp_path / "r02_b45_trusted_store.json"
    base, _ = v36.build_valid_gate28b_reference_bundle(store_path=store_p, l2v3_broken=True)
    ok = v36.evaluate_ciita_locus2_arbitration(base, trusted_qualification_store=store_p)
    assert ok["status"] == "PASS_FULL_GY025_AND_GATE28B_PROMOTE"
    assert ok["full_promotion_authorized"] is True
    assert ok["bound_identity"]["construct_id"] == "ABX_L2_v2_CD64T_IL1RN"

    # Positive retain-incumbent case (l2v3_broken=False; closes arbitration without authorizing lead promotion)
    base_ret, _ = v36.build_valid_gate28b_reference_bundle(store_path=store_p, l2v3_broken=False)
    retain = v36.evaluate_ciita_locus2_arbitration(base_ret, trusted_qualification_store=store_p)
    assert retain["status"] == "PASS_FULL_GY025_AND_GATE28B_RETAIN_L2V3"
    assert retain["full_promotion_authorized"] is False
    assert retain["lead_promotion_authorized"] is False
    assert retain["arbitration_closed"] is True
    assert retain["incumbent_retained"] is True

    # --- B4: Wrong product / hold / control / track / missing identity / mismatched comparator ---
    b4_cases: list[tuple[str, dict[str, Any], str]] = []

    p = copy.deepcopy(base); p["construct_id"] = "ABX_L2_v2_CD64T_CFH_CD55_COMP"
    b4_cases.append(("tertiary_cfh_cd55", p, "HOLD_BLOCKED"))

    p = copy.deepcopy(base); p["construct_id"] = "ABX_L2_v2_CD64T_CD46WT_COMP"; p["cand034_cd46_tropic_addendum_cleared"] = True
    b4_cases.append(("archived_cd46_even_if_flag_true", p, "HOLD_BLOCKED"))

    p = copy.deepcopy(base); p["construct_id"] = "ABX_L2_v2_CTRL_CD64T_ONLY"
    b4_cases.append(("control_cd64t_full_id", p, "CONTROL_ATTRIBUTION_ONLY_NON_PROMOTABLE"))

    p = copy.deepcopy(base); p["construct_id"] = "CTRL_CD64T_ONLY"
    b4_cases.append(("control_cd64t_short_alias", p, "CONTROL_ATTRIBUTION_ONLY_NON_PROMOTABLE"))

    p = copy.deepcopy(base); p["construct_id"] = "ABX_L2_v2_CTRL_IL1RN_ONLY"
    b4_cases.append(("control_il1rn_only", p, "CONTROL_ATTRIBUTION_ONLY_NON_PROMOTABLE"))

    p = copy.deepcopy(base); p["construct_id"] = "CR1_SCR1_10_TM"
    b4_cases.append(("gy026_cr1_blocked", p, "FAIL_HARD_STOP"))

    p = copy.deepcopy(base); p.pop("construct_id")
    b4_cases.append(("missing_construct_id", p, "FAIL_HARD_STOP"))

    p = copy.deepcopy(base); p["construct_id"] = "UNREGISTERED_CONSTRUCT_X"
    b4_cases.append(("unregistered_construct_id", p, "FAIL_HARD_STOP"))

    p = copy.deepcopy(base); p["product_track"] = "AUTOLOGOUS_D1B_AUTO_C_V2"
    b4_cases.append(("non_core_track_autologous", p, "FAIL_HARD_STOP"))

    p = copy.deepcopy(base); p["product_track"] = "TRACK_2_B_PRIME_SCT"
    b4_cases.append(("track2_b_prime_sct", p, "FAIL_HARD_STOP"))

    p = copy.deepcopy(base); p.pop("product_track")
    b4_cases.append(("missing_product_track", p, "FAIL_HARD_STOP"))

    p = copy.deepcopy(base); p["chassis_id"] = "ISLET1_B"  # incompatible with L2_V3_CO_PRIMARY_CD200
    b4_cases.append(("mismatched_chassis_comparator", p, "FAIL_OR_PENDING"))

    p = copy.deepcopy(base); p.pop("lot_id")
    b4_cases.append(("missing_lot_id", p, "FAIL_OR_PENDING"))

    p = copy.deepcopy(base); p.pop("mcb_id")
    b4_cases.append(("missing_mcb_id", p, "FAIL_OR_PENDING"))

    for label, pl, exp_status in b4_cases:
        res = v36.evaluate_ciita_locus2_arbitration(pl)
        assert res["status"] == exp_status, f"B4 {label}: got {res['status']!r}, expected {exp_status!r}"
        assert res["full_promotion_authorized"] is False, f"B4 {label}: authorized promotion unexpectedly!"

    # --- B5: Physically inadmissible domains, omitted/fractional/bool counts, non-bool flags, missing quantitative endpoints ---
    b5_fail_cases: list[tuple[str, dict[str, Any]]] = []

    p = copy.deepcopy(base); p["copy1_monoallelic"]["intact_serum_cd16_adcc_u95_pct"] = -0.5
    b5_fail_cases.append(("negative_adcc_u95", p))

    p = copy.deepcopy(base); p["copy2_biallelic"]["igg_attributable_cd16_adcc_u95_pct"] = 105.0
    b5_fail_cases.append(("adcc_u95_gt_100", p))

    p = copy.deepcopy(base); p["classical_c4b2a_u95_pct"] = 102.0
    b5_fail_cases.append(("classical_c4b2a_gt_100", p))

    p = copy.deepcopy(base); p["iec_morphogenesis_t50_h"] = -2.0
    b5_fail_cases.append(("negative_iec_t50", p))

    p = copy.deepcopy(base); p["iec_morphogenesis_t50_h"] = 0.0
    b5_fail_cases.append(("zero_iec_t50", p))

    p = copy.deepcopy(base); p.pop("clones_screened_n")
    b5_fail_cases.append(("omitted_clones_screened_n", p))

    p = copy.deepcopy(base); p.pop("gmp_aav6_locus2_donor_families_n")
    b5_fail_cases.append(("omitted_donor_families_n", p))

    p = copy.deepcopy(base); p.pop("independent_t1d_sera_n")
    b5_fail_cases.append(("omitted_sera_n", p))

    p = copy.deepcopy(base); p["clones_screened_n"] = 96.9
    b5_fail_cases.append(("fractional_clones_96p9", p))

    p = copy.deepcopy(base); p["clones_screened_n"] = 48.0
    b5_fail_cases.append(("float_clones_48p0", p))

    p = copy.deepcopy(base); p["clones_screened_n"] = True
    b5_fail_cases.append(("bool_clones_true", p))

    p = copy.deepcopy(base); p["gmp_aav6_locus2_donor_families_n"] = True
    b5_fail_cases.append(("bool_donor_families_true", p))

    p = copy.deepcopy(base); p["l2v3_broken_by_t1d_sera_gt_5pct"] = "unknown"
    b5_fail_cases.append(("string_l2v3_broken_unknown", p))

    p = copy.deepcopy(base); p["fcr_gamma_coip_and_phospho_syk_negative"] = "true"
    b5_fail_cases.append(("string_fcr_gamma_true", p))

    p = copy.deepcopy(base); p["copy1_monoallelic"]["post_7day_10mgml_igg_preload_functional_pass"] = 1
    b5_fail_cases.append(("int_preload_flag_1", p))

    p = copy.deepcopy(base); p.pop("il1rn_to_il1b_molar_excess")
    b5_fail_cases.append(("missing_il1rn_molar_excess", p))

    p = copy.deepcopy(base); p.pop("il1rn_basal_leak_pct_of_induced")
    b5_fail_cases.append(("missing_il1rn_basal_leak", p))

    p = copy.deepcopy(base); p["il1rn_basal_leak_pct_of_induced"] = -1.0
    b5_fail_cases.append(("negative_il1rn_basal_leak", p))

    p = copy.deepcopy(base); p.pop("dynamic_gsis_retention_pct_of_ctrl")
    b5_fail_cases.append(("missing_dynamic_gsis", p))

    p = copy.deepcopy(base); p.pop("ap1903_icasp9_ablation_pct")
    b5_fail_cases.append(("missing_ap1903_ablation", p))

    p = copy.deepcopy(base); p["ap1903_icasp9_ablation_pct"] = 101.0
    b5_fail_cases.append(("ap1903_gt_100", p))

    # Mismatched lot_id and tampered digest on trusted store records
    bad_store_lot = tmp_path / "bad_lot_store.json"
    bad_lot_rec = v36.build_authenticated_upstream_record(
        gate_id="GATE_0V_WHOLEGRAFT",
        verdict="PASS_WHOLEGRAFT_GATE0V_AND_STRESS_AP1903",
        lot_id="LOT-OTHER-777",
        mcb_id=base["mcb_id"],
        construct_id=base["construct_id"],
        chassis_id=base["chassis_id"],
        evidence_summary={"check": "mismatched_lot"},
    )
    bad_lot_p = copy.deepcopy(base)
    bad_lot_p["upstream_record_refs"]["gate0v_record_sha256"] = bad_lot_rec["record_sha256"]
    v36.write_gate28b_trusted_qualification_store(bad_store_lot, upstream_records=[bad_lot_rec], paired_comparator_records=[])
    r_bl = v36.evaluate_ciita_locus2_arbitration(bad_lot_p, trusted_qualification_store=bad_store_lot)
    assert r_bl["status"] in ("FAIL_OR_PENDING", "COMPONENT_PASS_CIITA_ARBITRATION_ONLY_PENDING_FULL_GY025")
    assert r_bl["full_promotion_authorized"] is False

    for label, pl in b5_fail_cases:
        res = v36.evaluate_ciita_locus2_arbitration(pl, trusted_qualification_store=store_p)
        assert res["status"] == "FAIL_OR_PENDING", f"B5 {label}: got {res['status']!r}, expected FAIL_OR_PENDING"
        assert res["full_promotion_authorized"] is False, f"B5 {label}: authorized promotion unexpectedly!"

    # Summary-flag-only run (without trusted store) MUST remain capped at COMPONENT_PASS_CIITA_ARBITRATION_ONLY_PENDING_FULL_GY025
    res_sum = v36.evaluate_ciita_locus2_arbitration(copy.deepcopy(base), trusted_qualification_store=None)
    assert res_sum["status"] == "COMPONENT_PASS_CIITA_ARBITRATION_ONLY_PENDING_FULL_GY025"
    assert res_sum["full_promotion_authorized"] is False


def test_11_iip0041_r02_m1_m3_m4_design_criteria_required_fasta_portable_receipt_and_hygiene(tmp_path: Path) -> None:
    # M1: IL-1Ra thresholds explicitly labeled as prospective design criteria (not directly measured in Dror/Arend)
    sc = json.loads((ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    g28b = sc["executable_stage0_gates"]["Gate_28_B"]
    assert g28b["il1rn_threshold_classification"] == "PROSPECTIVE_OPENISLET_DESIGN_CRITERIA"
    assert "NOT directly measured in Dror 2017" in g28b["il1rn_threshold_provenance_note"]
    doc_txt = (ROOT / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    assert "prospective OpenIslet Gate 28-B quantitative acceptance criteria" in doc_txt
    assert "does NOT measure `CD274p` basal leak" in doc_txt

    # M3a: Portable --installed-check deterministic across -B and -O -B, decoupled from python_version and private XML cache
    v36_script = ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py"
    receipts = []
    for flags in (["-B"], ["-O", "-B"]):
        out_p = tmp_path / f"r02_{''.join(flags).replace('-', '')}.json"
        res = subprocess.run(
            [sys.executable, *flags, str(v36_script), "--installed-check", "--repo-root", str(ROOT), "--output", str(out_p)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "PASS:" in res.stdout
        raw_txt = out_p.read_text(encoding="utf-8")
        rec = json.loads(raw_txt)
        assert rec["overall_status"] == "INSTALLED_SELF_CHECK_PASSED"
        assert "python_version" not in rec
        assert rec["private_cache_attestation_included"] is False
        assert rec["gravina_2023_sequence_comparison"]["local_private_xml_cache_checked"] is False
        assert rec["gravina_2023_sequence_comparison"]["gravina_reference_origin"] == "embedded_curated_PMC10188358_942bp_cds"
        assert rec["modeb_fasta_check"]["required"] is True
        assert rec["modeb_fasta_check"]["verified"] is True
        assert rec["modeb_fasta_check"]["sha256"] == EXPECTED_MODEB_ABX_FASTA_SHA256
        assert rec["locus2_arbitration_unit_tests"]["total_cases"] == 61
        assert rec["locus2_arbitration_unit_tests"]["all_passed"] is True
        assert rec["published_13_of_13_primary_verified"] is False
        receipts.append((raw_txt, rec["portable_payload_sha256"]))
    assert receipts[0] == receipts[1], "Portable receipts differed between -B and -O -B!"

    # M3b: Missing Mode-B FASTA MUST cause --installed-check to fail closed (NOT optional!)
    mirror = tmp_path / "mirror_missing_modeb_fasta"
    shutil.copytree(ROOT / "scripts", mirror / "scripts")
    shutil.copytree(ROOT / "data" / "protocols", mirror / "data" / "protocols")
    (mirror / "data" / "constructs").mkdir(parents=True, exist_ok=True)
    shutil.copy2(
        ROOT / "data" / "constructs" / "islet1_d1b_auto_v2_v0.8.0.fasta",
        mirror / "data" / "constructs" / "islet1_d1b_auto_v2_v0.8.0.fasta",
    )
    # Intentionally omit data/constructs/islet1_abx_cd64t_il1rn_modeb_v0.8.0.fasta
    r_missing = subprocess.run(
        [sys.executable, "-B", str(v36_script), "--installed-check", "--repo-root", str(mirror)],
        cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
    )
    assert r_missing.returncode != 0
    assert "Missing REQUIRED Mode-B construct FASTA" in (r_missing.stderr + r_missing.stdout)

    # M4: Strict hygiene — zero user paths, zero currency, zero vendor/model names, zero review-model shorthand
    user_path_re = re.compile("/" + "Users/|[A-Za-z]:\\\\" + "Users\\\\")
    currency_re = re.compile(
        r"\$\s*\d|\b(?:" + "|".join(["US" + "D", "EU" + "R", "GB" + "P"]) + r")\b|[\u20ac\u00a3]"
    )
    shorthand_re = re.compile(
        r"\b(?:" + "|".join([
            "clau" + "de", "anthr" + "opic", "open" + "ai", "gp" + "t-4", "gp" + "t-5",
            "chat" + "gpt", "gem" + "ini", "son" + "net", "op" + "us",
            "as" + "tra", "s" + "ol", "ar" + "gon", "car" + "bon", "ws" + "4",
        ]) + r")\b",
        re.I,
    )
    for rel in (
        "scripts/verify_iip0041_clinical_h1_cd64t_siglec.py",
        "data/protocols/iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json",
        "docs/GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md",
    ):
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert not user_path_re.search(txt), f"Hardcoded user path in {rel}"
        assert not currency_re.search(txt), f"Currency string in {rel}"
        assert not shorthand_re.search(txt), f"Vendor or review-model shorthand in {rel}: {shorthand_re.search(txt).group(0)!r}"

def test_12_iip0042_r02_b1_default_pin_strict_json_decoder_and_b2_tos_quarantine(
    tmp_path: Path,
) -> None:
    """Proves IIP-0042 B1 (default canonical IIP-0035 SHA pin + duplicate-key/overflow rejection)
    and B2 (Gate 30-TOS-QUARANTINE full-inventory, Linux home-dir paths, EUR/GBP, coord rows, narrow footer).
    """
    from pathlib import Path as _P
    import importlib.util

    root = _P(__file__).resolve().parents[1]
    v37_path = root / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    spec = importlib.util.spec_from_file_location("openislet_v37_r02_b1b2", v37_path)
    assert spec is not None and spec.loader is not None
    v37 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(v37)

    # B1a: Strict JSON decoder rejects duplicate keys AND overflowing float hidden under duplicate key!
    with pytest.raises(ValueError):
        v37.load_strict_json_text('{"a": 1e400, "a": 1.0}', "dup_overflow_float")
    with pytest.raises(ValueError):
        v37.load_strict_json_text('{"k": 1, "k": 2}', "dup_key_only")
    with pytest.raises(ValueError):
        v37.load_strict_json_text('{"x": 1e309}', "overflow_float")
    with pytest.raises(ValueError):
        v37.load_strict_json_text('{"x": NaN}', "nan_const")

    # B1b: Default --standalone pins canonical IIP-0035 SHA-256 and REJECTS an altered finite metadata field!
    fake_repo = tmp_path / "altered_repo"
    fake_repo.mkdir(parents=True)
    os.symlink(root / "scripts", fake_repo / "scripts")
    (fake_repo / "data" / "extracted").mkdir(parents=True)
    fx_src = root / "data" / "extracted" / "islet1_5arm_autologous_portfolio_v0.8.0.json"
    fx_obj = json.loads(fx_src.read_text(encoding="utf-8"))
    fx_obj["r02_tamper_finite_metadata"] = "mutated_value"
    (fake_repo / "data" / "extracted" / "islet1_5arm_autologous_portfolio_v0.8.0.json").write_text(
        json.dumps(fx_obj, indent=2) + "\n", encoding="utf-8"
    )
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    for flags in (["-B"], ["-O", "-B"]):
        r_fail = subprocess.run(
            [
                sys.executable,
                *flags,
                str(v37_path),
                "--standalone",
                "--repo-root",
                str(fake_repo),
                "--out",
                str(tmp_path / "should_not_pass.json"),
            ],
            cwd=str(root),
            env=env,
            capture_output=True,
            text=True,
        )
        assert r_fail.returncode != 0, f"Default --standalone accepted altered fixture under {flags}"
        assert "Pinned SHA-256 mismatch" in (r_fail.stderr + r_fail.stdout)

    # B2: Gate 30-TOS-QUARANTINE negative probes (Linux home-dir paths, EUR/GBP, coordinate rows, narrow footer)
    neg = v37.run_gate30_tos_quarantine_negative_self_tests()
    assert neg["all_negative_probes_caught"] is True
    assert neg["url_home_control_clean"] is True
    assert neg["injected_footer_leak_caught"] is True

    # Full manifest inventory scan on real OpenIslet repo must pass cleanly!
    inv = v37.verify_gate30_tos_quarantine_full_inventory(root)
    assert inv["all_clean"] is True
    assert inv["public_manifest_files_scanned"] >= 800
    assert inv["authorized_pre_wave5_coordinate_files_verified_count"] == 17
    assert inv["authorized_iip0082_coordinate_files_verified_count"] == 6


def test_13_iip0042_r02_b3_trackb_ev_b4_worst_lot_xreact_b5_1jk8_and_b6_ceg(
    tmp_path: Path,
) -> None:
    """Proves IIP-0042 B3 (Track-B HOLD/owner-reauth EV = 0.0 active + 3 reset-alone rows NOT option1_eligible),
    B4 (worst-lot ATG 100%+70% FAIL, missing-lot/failed-control HOLD), B5 (1JK8 vs WT InsB:9-23 separation),
    and B6 (Beese moved to secondary_summary_citations + M0300:L2 primary_certification_eligible=False).
    """
    from pathlib import Path as _P
    import importlib.util

    root = _P(__file__).resolve().parents[1]
    v37_path = root / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    spec = importlib.util.spec_from_file_location("openislet_v37_r02_b3b6", v37_path)
    assert spec is not None and spec.loader is not None
    v37 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(v37)

    # B4: Executable Gate 30-ATG-XREACT decision table (100% Lot A + 70% Lot B -> FAIL; missing lot / bad control -> HOLD)
    xreact_st = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert xreact_st["all_passed"] is True
    assert xreact_st["cases"]["pooled_trap_lotA100_lotB70_fail"] == "FAIL"
    assert xreact_st["cases"]["missing_second_lot_hold"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert xreact_st["cases"]["failed_cd3_positive_control_hold"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert xreact_st["cases"]["unclassified_single_donor_outlier_hold"] == "HOLD_UNCLASSIFIED_DONOR_OUTLIER_REQUIRES_INVESTIGATION"
    assert xreact_st["cases"]["biological_fail_dominates_missing_lot"] == "FAIL"

    # B3: Live receipt Track-B EV = 0.0 active today, explicit p_owner_reauth=0 -> 0.0, and 3 reset-alone rows NOT option1_eligible
    rec = v37.run_all(root, standalone=True)
    assert rec["parity_verification"]["shipped_pinned_sha256_verified"] is True
    ev_blk = rec["policy_option1_trackb_eligibility_corrected_ev"]
    assert ev_blk["current_active_ev_pp"] == 0.0
    assert ev_blk["current_p_owner_reauth"] == 0.0
    assert ev_blk["current_p_hold_or_pending"] == 1.0
    assert ev_blk["scenario_ev_classification"] == "CONDITIONAL_SCENARIO_GIVEN_OWNER_REAUTH_AND_NO_HOLD"

    # Direct Track-B EV probe: owner withheld (p_owner_reauth=0) or all HOLD (p_hold_or_pending=1) -> strictly 0.0!
    ev_no_auth = v37.evaluate_trackb_policy_option1_ev(
        p_shield_fail=0.70, p_shield1_only=0.18, p_cocktail_pass=0.12, p_hold_or_pending=0.0,
        p_xreact_pass_given_fail=0.25, p_owner_reauth=0.0, d_fail_pp=2.5, d_s1_pp=1.2,
    )
    assert ev_no_auth["active_ev_pp"] == 0.0
    ev_all_hold = v37.evaluate_trackb_policy_option1_ev(
        p_shield_fail=0.0, p_shield1_only=0.0, p_cocktail_pass=0.0, p_hold_or_pending=1.0,
        p_xreact_pass_given_fail=0.25, p_owner_reauth=1.0, d_fail_pp=2.5, d_s1_pp=1.2,
    )
    assert ev_all_hold["active_ev_pp"] == 0.0

    # Verify the 3 reset-alone rows (and all Track-B rows) are NOT option1_eligible=true while pending!
    reset_alone_ids = {
        "L2C_EXP030_FINITE_RESET",
        "L2C_SENS_FINITE_RESET_CONSERVATIVE_C3_0P92",
        "L2C_AE_PENALIZED_FINITE_RESET",
    }
    for phi_key in ("phi_0p25_central", "phi_0p50_harsh_stress"):
        rows = rec["headline_live_eligible_scenarios_strict_no_r3b"][phi_key]
        by_id = {r["layer_id"]: r for r in rows}
        for rid in reset_alone_ids:
            assert by_id[rid]["option1_eligible"] is False
            assert by_id[rid]["scenario_activation_status"] == "PENDING_SHIELD_DISPOSITION_AND_OWNER_REAUTH"
        for r in rows:
            if "TRACK_B" in str(r.get("drug_status", "")):
                assert r["option1_eligible"] is False
                assert r["live_activated_today"] is False

    # B5: Separated 1JK8 (14-aa LVEALYLVCGERGG) vs WT InsB:9-23 (15-aa SHLVEALYLVCGERG) vs 6DFX (VEELYLVAGEEG)
    sc37_txt = (root / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (root / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    for blob in (sc37_txt, doc37_txt):
        assert "1jk8 native wt" not in blob.lower()
        assert "LVEALYLVCGERGG" in blob and "SHLVEALYLVCGERG" in blob and "VEELYLVAGEEG" in blob

    # B6: Beese 40598585 moved out of primary_citations into secondary_summary_citations in side contract & DEC-121
    sc37 = json.loads(sc37_txt)
    dec121_sc = sc37["stage0_decision_tree_v1_append_only_block"]["master_2pow20_portfolio_and_option1_trackb_contingency_iip_0042"]
    assert "PMID:40598585" not in dec121_sc["primary_citations"]
    assert "PMID:40598585" in dec121_sc["secondary_summary_citations"]

    dt = json.loads((root / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    dec121_dt = dt["master_2pow20_portfolio_and_option1_trackb_contingency_iip_0042"]
    assert "PMID:40598585" not in dec121_dt["primary_citations"]
    assert "PMID:40598585" in dec121_dt["secondary_summary_citations"]

    # B6: M0300:L2 in CURATED_INELIGIBLE_EDGE_IDS and primary_certification_eligible == False in CEG!
    bceg_spec = importlib.util.spec_from_file_location("openislet_bceg_r02_b6", root / "scripts" / "build_context_evidence_graph.py")
    assert bceg_spec is not None and bceg_spec.loader is not None
    bceg = importlib.util.module_from_spec(bceg_spec)
    bceg_spec.loader.exec_module(bceg)
    assert "M0300:L2" in bceg.CURATED_INELIGIBLE_EDGE_IDS

    ceg = json.loads((root / "data" / "extracted" / "context_evidence_graph_v1.json").read_text(encoding="utf-8"))
    edges_by_id = {e["edge_id"]: e for e in ceg["edges"]}
    assert edges_by_id["M0300:L2"]["primary_certification_eligible"] is False
    assert edges_by_id["M0300:L1"]["primary_certification_eligible"] is True

def test_14_iip0043_r02_b1_external_trusted_qualification_store_cli_and_api(tmp_path: Path) -> None:
    """B1: Self-attested prior approval MUST fail closed without --trusted-qualification-store;
    external store verification succeeds for registry JSON and directory stores and rejects mismatches."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r02_v38_b1")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r02_comp_b1")
    wc = _load_mod("scripts/wetlab_contract.py", "r02_wc_b1")

    pvid = "ISLET1_A4_ARM1B"
    mcb_id = "MCB-ISLET1-A-R02"
    bank_lot = "BANK-R02-001"
    clin_lot = "LOT-R02-001"

    # 1. Qualify MCB bank first
    leg_bank = comp.build_legacy_complete_stage0_observations(lot_id=bank_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_bank = v38.build_passing_reference_payload(
        lot_id=bank_lot, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT
    )
    bank_bundle = comp._make_composite_bundle(bank_lot, mcb_id, pvid, leg_bank, g0v_bank)
    bank_res = comp.evaluate_composite_clinical_release(
        bank_bundle, legacy_evaluator=wc.evaluate_stage0_decision_tree, gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903, openislet_root=ROOT
    )
    assert bank_res["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    bank_rec = bank_res["authenticated_bank_qualification_record"]
    assert bank_rec is not None

    # 2. Clinical surrogate lot embedding self-attested record WITHOUT external store -> HOLD_UNVERIFIED_EXTERNAL_APPROVAL_STORE (exit 2)
    leg_clin = comp.build_legacy_complete_stage0_observations(lot_id=clin_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_self = v38.build_passing_reference_payload(
        lot_id=clin_lot, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_record=bank_rec, openislet_root=ROOT,
    )
    self_bundle = comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_self, prior_bank_qual_record=bank_rec)
    lot_file = tmp_path / "self_attested_clin_lot.json"
    lot_file.write_text(json.dumps(self_bundle), encoding="utf-8")

    # CLI test on BOTH evaluate_gate0v_composite_release.py AND verify_iip0043 --evaluate-lot without store!
    r_no_store_comp = subprocess.run(
        [sys.executable, "-B", str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"), "--lot-json", str(lot_file)],
        cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
    )
    assert r_no_store_comp.returncode == 2
    out_ns = json.loads(r_no_store_comp.stdout)
    assert out_ns["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert "HOLD_UNVERIFIED_EXTERNAL_APPROVAL_STORE" in out_ns["holds"]

    g0v_only_file = tmp_path / "self_attested_g0v.json"
    g0v_only_file.write_text(json.dumps(g0v_self), encoding="utf-8")
    r_no_store_v38 = subprocess.run(
        [sys.executable, "-B", str(ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"), "--evaluate-lot", str(g0v_only_file)],
        cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
    )
    assert r_no_store_v38.returncode == 2
    assert "HOLD_UNVERIFIED_EXTERNAL_APPROVAL_STORE" in json.loads(r_no_store_v38.stdout)["holds"]

    # 3. Persist bank approval into independent external store (both registry JSON & directory) -> CLI PASS exit 0!
    store_json = tmp_path / "qa_registry.json"
    store_dir = tmp_path / "qa_store_dir"
    v38.write_record_to_trusted_qualification_store(store_json, bank_rec, category="bank_qualifications", archived_payload=bank_bundle)
    v38.write_record_to_trusted_qualification_store(store_dir, bank_rec, category="bank_qualifications", archived_payload=bank_bundle)

    g0v_ref_only = v38.build_passing_reference_payload(
        lot_id=clin_lot, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=bank_rec["sha256"], openislet_root=ROOT,
    )
    ref_bundle = comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_ref_only)
    ref_file = tmp_path / "ref_only_clin_lot.json"
    ref_file.write_text(json.dumps(ref_bundle), encoding="utf-8")

    for store_arg in (store_json, store_dir):
        r_ok = subprocess.run(
            [
                sys.executable, "-O", "-B",
                str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"),
                "--lot-json", str(ref_file),
                "--trusted-qualification-store", str(store_arg),
            ],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        assert r_ok.returncode == 0
        out_ok = json.loads(r_ok.stdout)
        assert out_ok["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE"
        assert out_ok["gate0v_result_summary"]["verdict"] == "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE"
        assert out_ok["prior_qualification_authentication"]["archived_bank_payload_verified"] is True


def test_15_iip0043_r02_b2_canonical_product_lot_mcb_and_genotype_reconciliation() -> None:
    """B2: Canonical product resolution (islet1_product_definitions + IIP-0041 ABX side contract),
    preserved identifiers into wetlab_contract.py, rejection of unregistered/mismatched/conflicting IDs."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r02_v38_b2")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r02_comp_b2")
    wc = _load_mod("scripts/wetlab_contract.py", "r02_wc_b2")

    # Exact canonical lookup with ZERO substring inference
    assert v38.resolve_canonical_product_variant("ARM_1B", openislet_root=ROOT)["product_variant_id"] == "ISLET1_A4_ARM1B"
    assert v38.resolve_canonical_product_variant("ISLET1_DESIGN_A_LEAD", openislet_root=ROOT) is None
    assert v38._implied_ectopic_receptors_for_product("ABX_L2_v2_CD64T_CD46WT_COMP", openislet_root=ROOT) == {"CD46_WT"}
    assert v38._implied_ectopic_receptors_for_product("ABX_L2_v2_CD64T_CFH_CD55_COMP", openislet_root=ROOT) == {"CD55_FULL_LENGTH"}
    assert v38._implied_ectopic_receptors_for_product("ISLET1_Y_FULLSTACK_V2_CD55_CFH_COMPARATOR", openislet_root=ROOT) == {"CD55_FULL_LENGTH"}
    assert v38._implied_ectopic_receptors_for_product("ISLET1_B2_5LOCUS_BASE", openislet_root=ROOT) == set()

    # Unregistered product fails closed in composite wrapper
    leg_unreg = comp.build_legacy_complete_stage0_observations(lot_id="L1", mcb_id="M1", product_variant_id="ISLET1_UNREGISTERED_999")
    g0v_unreg = v38.build_passing_reference_payload(lot_id="L1", mcb_id="M1", product_variant_id="ISLET1_UNREGISTERED_999", openislet_root=ROOT)
    res_unreg = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle("L1", "M1", "ISLET1_UNREGISTERED_999", leg_unreg, g0v_unreg),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert res_unreg["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert any("UNREGISTERED_PRODUCT_VARIANT_ID" in h for h in res_unreg["holds"])

    # Staged execution_supported=False product (CD55/CFH comparator) is NOT laundered through wetlab_contract.py!
    pv_cfh = "ISLET1_Y_FULLSTACK_V2_CD55_CFH_COMPARATOR"
    leg_cfh = comp.build_legacy_complete_stage0_observations(lot_id="L2", mcb_id="M2", product_variant_id=pv_cfh)
    g0v_cfh = v38.build_passing_reference_payload(
        lot_id="L2", mcb_id="M2", product_variant_id=pv_cfh, ectopic_receptors=["CD55_FULL_LENGTH"], include_cd55_addendum=True, openislet_root=ROOT
    )
    res_cfh = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle("L2", "M2", pv_cfh, leg_cfh, g0v_cfh),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert res_cfh["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert res_cfh["legacy_result_summary"]["resolved_product_variant_id"] == pv_cfh
    assert res_cfh["legacy_result_summary"]["lot_release_readiness_tier"] == "RESEARCH_COMPARATOR_UNSUPPORTED_VARIANT_HOLD"
    assert res_cfh["gate0v_result_summary"]["verdict"] == "PASS_WHOLEGRAFT_BANK_QUALIFICATION"

    # TYK2_PE product declaring TYK2_WT genotype fails closed
    p_tyk2_bad = v38.build_passing_reference_payload(
        product_variant_id="ISLET1_A4_ARM1B_TYK2_PE", antiviral_genotype_stratum="TYK2_WT__IFIH1_WT_OR_A946T", openislet_root=ROOT
    )
    r_tyk2_bad = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_tyk2_bad, openislet_root=ROOT)
    assert r_tyk2_bad["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("GENOTYPE_CONFLICTS_WITH_CANONICAL_PRODUCT_DEFINITION" in h for h in r_tyk2_bad["holds"])


def test_16_iip0043_r02_b3_b4_b5_b6_statistical_coverage_panel_and_tier_adjudication(tmp_path: Path) -> None:
    """B3 (true U95 <= 0.15% boundary), B4 (<= 0.050 Bonferroni budgets), B5 (dual ddPCR targets,
    powered CD55 addendum, reconciled lineage ledger & unassigned readout), B6 (adverse data across
    abbreviated tiers, autologous genotype NI, tier-distinct PASS codes)."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r02_v38_b3456")

    # B3: Exact true Clopper-Pearson U95 <= 0.15% at n = 20,000 -> 20 PASS (0.145277%), 21 HOLD (0.151167%)
    p20 = v38.build_passing_reference_payload(openislet_root=ROOT)
    p20["gate0v_b_infectious_challenge"]["pathogens"]["cvb4_e2"]["day28_persistence_by_lineage"]["beta"]["uninfected_ctrl_fp_k"] = 20
    v38.reconcile_fixture_per_unit_counts(p20)
    r20 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p20), openislet_root=ROOT)
    assert r20["verdict"] == "PASS_WHOLEGRAFT_BANK_QUALIFICATION"
    assert abs(r20["pathogen_results"]["cvb4_e2"]["lineage_results"]["beta"]["uninfected_ctrl_fpr_u95_pct"] - 0.145277) < 1e-5

    p21 = copy.deepcopy(p20)
    p21["gate0v_b_infectious_challenge"]["pathogens"]["cvb4_e2"]["day28_persistence_by_lineage"]["beta"]["uninfected_ctrl_fp_k"] = 21
    v38.reconcile_fixture_per_unit_counts(p21)
    r21 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p21), openislet_root=ROOT)
    assert r21["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("UNINFECTED_CTRL_FPR_U95_EXCEEDS_0P15PCT" in h for h in r21["holds"])
    assert abs(r21["pathogen_results"]["cvb4_e2"]["lineage_results"]["beta"]["uninfected_ctrl_fpr_u95_pct"] - 0.151167) < 1e-5

    oq = v38.quantify_oq016_and_tail_risk_reduction(ROOT)
    row_5e4 = next(r for r in oq["twostage_fpr_clean_lot_pass_probability_audit"] if r["stage1_flow_fpr"] == 5e-4)
    assert row_5e4["true_u95_0p15pct_max_admissible_k"] == 20
    assert row_5e4["true_u95_0p15pct_complete_end_to_end_all15_p_pass_pct"] == 97.6508
    assert row_5e4["true_u95_0p10pct_max_admissible_k"] == 12
    assert row_5e4["true_u95_0p10pct_ctrl_cap_complete_all15_p_pass_pct"] == 3.0034

    # B4: Bonferroni union-bound budgets strictly <= 0.050 across EVERY estimand!
    r_ind = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38.build_passing_reference_payload(use_direct_infected_veh_survivor_mode=False, openislet_root=ROOT), openislet_root=ROOT)
    r_dir = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38.build_passing_reference_payload(use_direct_infected_veh_survivor_mode=True, openislet_root=ROOT), openislet_root=ROOT)
    per_ind = r_ind["stress_ap1903_regimes"]["active_or_persistent_cvb4_infection"]["lineages"]["pericyte"]
    per_dir = r_dir["stress_ap1903_regimes"]["active_or_persistent_cvb4_infection"]["lineages"]["pericyte"]
    assert Decimal(per_ind["bonferroni_alpha_budget_24h"]["union_bound_sum"]) == Decimal("0.050")
    assert Decimal(per_ind["bonferroni_alpha_budget_72h"]["union_bound_sum"]) == Decimal("0.050")
    assert Decimal(per_ind["estimand1_bonferroni_alpha_budget"]["union_bound_sum"]) <= Decimal("0.050")
    assert Decimal(per_ind["estimand2_bonferroni_alpha_budget"]["union_bound_sum"]) == Decimal("0.050")
    assert Decimal(per_dir["estimand2_bonferroni_alpha_budget"]["union_bound_sum"]) == Decimal("0.050")

    # B5: Missing HCMV UL55 target, underpowered CD55 addendum, lineage accounting mismatch, unassigned positive
    p_no_ul55 = v38.build_passing_reference_payload(openislet_root=ROOT)
    del p_no_ul55["gate0v_b_infectious_challenge"]["pathogens"]["hcmv"]["day28_latent_and_defective_genome_arm"]["ddpcr_targets"]["UL55"]
    assert v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_no_ul55), openislet_root=ROOT)["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"

    p_cd55_low = v38.build_passing_reference_payload(
        product_variant_id="ISLET1_Y_FULLSTACK_V2_CD55_CFH_COMPARATOR", ectopic_receptors=["CD55_FULL_LENGTH"], include_cd55_addendum=True, openislet_root=ROOT
    )
    p_cd55_low["cd55_tropic_echovirus_addendum"]["strain_results"]["echovirus_7"]["day28_persistence_by_lineage"]["beta"]["cells_screened_n"] = 250
    r_cd55_low = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_cd55_low), openislet_root=ROOT)
    assert r_cd55_low["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("CD55_UNDERPOWERED_ECHOVIRUS_DENOMINATOR" in h for h in r_cd55_low["holds"])

    p_bad_sum = v38.build_passing_reference_payload(openislet_root=ROOT)
    p_bad_sum["gate0v_b_infectious_challenge"]["pathogens"]["cvb4_e2"]["total_viable_cells_acquired_n"] = 99999
    r_bad_sum = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_bad_sum), openislet_root=ROOT)
    assert any("LINEAGE_ACCOUNTING_RECONCILIATION_MISMATCH" in h for h in r_bad_sum["holds"])

    # B6: Adverse supplemental data on abbreviated tier -> FAIL_HARD_STOP; autologous genotype NI enforced; tier-distinct PASS
    store_p = tmp_path / "store_b6.json"
    bank_b6 = v38.build_passing_reference_payload(
        lot_id="BANK-B6", mcb_id="MCB-ISLET1-A-001", product_variant_id="ISLET1_A4_ARM1B",
        qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT,
    )
    brec = v38.build_authenticated_bank_qualification_record(
        mcb_id="MCB-ISLET1-A-001", product_variant_id="ISLET1_A4_ARM1B", bank_lot_id="BANK-B6",
        bank_payload_sha256=bank_b6["payload_sha256"],
    )
    prec = v38.build_authenticated_process_qualification_record(
        product_variant_id="ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN", process_qual_id="PROC-B6"
    )
    v38.write_record_to_trusted_qualification_store(store_p, brec, category="bank_qualifications", archived_payload=bank_b6)
    v38.write_record_to_trusted_qualification_store(store_p, prec, category="process_qualifications")

    p_surr = v38.build_passing_reference_payload(
        product_variant_id="ISLET1_A4_ARM1B", qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=brec["sha256"], openislet_root=ROOT,
    )
    r_surr = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_surr, trusted_qualification_store=store_p, openislet_root=ROOT)
    assert r_surr["verdict"] == "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE"
    assert r_surr["tested_vs_inherited_scope"]["tested_current_lot_pathogens"] == ["cvb4_e2"]
    assert r_surr["tested_vs_inherited_scope"]["inherited_from_trusted_store_pathogens"] == ["cvb3", "hcmv"]

    p_surr_adv = copy.deepcopy(p_surr)
    p_surr_adv["gate0v_b_infectious_challenge"]["pathogens"]["hcmv"] = {"day28_latent_and_defective_genome_arm": {"reactivation_7d_outgrowth_pfu_ml": "1.5"}}
    r_surr_adv = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_surr_adv), trusted_qualification_store=store_p, openislet_root=ROOT)
    assert r_surr_adv["verdict"] == "FAIL_HARD_STOP"

    p_auto_ni = v38.build_passing_reference_payload(
        product_variant_id="ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN", qualification_tier="AUTOLOGOUS_D1B_PROCESS_QUAL",
        process_qualification_ref_sha256=prec["sha256"], antiviral_genotype_stratum="TYK2_P1104A_HET__IFIH1_WT", openislet_root=ROOT,
    )
    assert v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_auto_ni, trusted_qualification_store=store_p, openislet_root=ROOT)["verdict"] == "PASS_WHOLEGRAFT_AUTOLOGOUS_PROCESS_QUAL"
    p_auto_ni["genotype_noninferiority_by_pathogen"]["hcmv"]["edited_minus_wt_day14_log10_reduction_l95"] = "-0.85"
    assert v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_auto_ni), trusted_qualification_store=store_p, openislet_root=ROOT)["verdict"] == "FAIL_HARD_STOP"


def test_17_iip0043_r02_b7_live_3d_fvm_measured_ocr_dispatch_solver() -> None:
    """B7: Live execution of dispatch_and_solve_nw08_measured_ocr returning solved numeric face_min_mmhg & verdict."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r02_v38_b7")

    r_fail = v38.dispatch_and_solve_nw08_measured_ocr("R3P_30", 1.25, 0.04, openislet_root=ROOT, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_17_calibrated_seahorse_sigma")
    assert r_fail["trigger_dispatched"] is True
    assert r_fail["solver_executed"] is True
    assert isinstance(r_fail["face_min_mmhg_unrounded"], float) and r_fail["face_min_mmhg_unrounded"] < 15.0
    assert r_fail["adjudicated_verdict"] == "FAIL"

    r_rev = v38.dispatch_and_solve_nw08_measured_ocr("R3P_35_VPIO120", 1.28, 0.022, openislet_root=ROOT, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_17_calibrated_seahorse_sigma")
    assert r_rev["trigger_dispatched"] is True
    assert r_rev["solver_executed"] is True
    assert isinstance(r_rev["face_min_mmhg_unrounded"], float) and r_rev["face_min_mmhg_unrounded"] >= 15.0
    assert r_rev["adjudicated_verdict"] == "PASS"


def test_18_iip0043_r02_b8_public_bundle_and_portable_check_mode(tmp_path: Path) -> None:
    """B8: Public-bundle clean exit 0, portable --check across Python minor versions, and M2 15.0279 precision."""
    v38_script = ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"
    receipt_a = tmp_path / "r02_receipt_fast.json"

    for flags in (["-B"], ["-O", "-B"]):
        r = subprocess.run(
            [sys.executable, *flags, str(v38_script), "--skip-3d-fvm", "--out", str(receipt_a)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "status=PASS" in r.stdout and "protected=20 ok=True" in r.stdout

    # Mutate ONLY python_version in the written receipt and confirm portable --check still passes!
    doc = json.loads(receipt_a.read_text(encoding="utf-8"))
    doc["python_version"] = "3.99.0"
    receipt_a.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    r_chk = subprocess.run(
        [sys.executable, "-B", str(v38_script), "--skip-3d-fvm", "--check", "--out", str(receipt_a)],
        cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
    )
    assert "OK:" in r_chk.stdout and "status=PASS" in r_chk.stdout

    # M2: Verify 15.0279 mmHg precision (zero stale 15.0280 in verifier or companion protocol)
    assert "15.0280" not in (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "15.0280" not in v38_script.read_text(encoding="utf-8")
    assert "15.0279" in (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")


def test_19_iip0042_r03_b1_typed_xreact_donor_dose_stratum_endpoint_and_domain_guards() -> None:
    """IIP-0042 R03 B1: Typed donor-, dose-, stratum-, endpoint-, and control-complete Gate 30-ATG-XREACT.
    Rejects adversarial synthetic counterexample (anonymous arrays, missing donor_ids/doses, 101% CD3 control),
    duplicate donor IDs, missing doses, negative percentages, and missing/failing separate complement/iEC/GSIS fields.
    """
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r03_b1")

    st = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert st["all_passed"] is True
    assert st["total_cases"] >= 16
    assert st["cases"]["anonymous_101pct_counterexample_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["impossible_cd3_101pct_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["negative_percentage_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["duplicate_donor_id_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["missing_50ugml_dose_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["separate_c5b9_fail_caught"] == "FAIL"
    assert st["cases"]["separate_iec_viability_fail_caught"] == "FAIL"
    assert st["cases"]["missing_separate_c5b9_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    ctrl = v37.build_valid_xreact_controls()

    # adversarial synthetic counterexample: two named lots with 6 identical values per anonymous array,
    # no donor IDs or dose records, and an impossible 101% CD3 control -> MUST NOT PASS!
    adv_counterexample = {
        "controls": {
            "isotype_control_valid": True,
            "positive_control_cd3_lysis_pct": 101.0,
            "positive_control_cd47_valid": True,
            "fc_vs_fab_deconvolution_valid": True,
        },
        "lots": [
            {
                "lot_id": "LOT-A",
                "cd47_sirpa_retention_pct": [94.0] * 6,
                "cd64t_fc_displacement_pct": [8.0] * 6,
                "complement_lysis_pct_by_stratum": {s: [1.5] * 6 for s in v37._XREACT_REQUIRED_STRATA},
                "viability_gsis_retention_pct": [96.0] * 6,
                "gsis_si": [3.2] * 6,
            },
            {
                "lot_id": "LOT-B",
                "cd47_sirpa_retention_pct": [94.0] * 6,
                "cd64t_fc_displacement_pct": [8.0] * 6,
                "complement_lysis_pct_by_stratum": {s: [1.5] * 6 for s in v37._XREACT_REQUIRED_STRATA},
                "viability_gsis_retention_pct": [96.0] * 6,
                "gsis_si": [3.2] * 6,
            },
        ],
    }
    res_adv = v37.evaluate_gate30_atg_xreact(adv_counterexample)
    assert res_adv["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # Missing separate iec_viability_pct -> HOLD_INVALID_OR_INCOMPLETE_ASSAY
    lot_no_iec = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_no_iec["observations"]:
        rec.pop("iec_viability_pct", None)
    assert v37.evaluate_gate30_atg_xreact(
        {"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_no_iec]}
    )["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # Missing separate gsis_si -> HOLD_INVALID_OR_INCOMPLETE_ASSAY
    lot_no_gsis = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_no_gsis["observations"]:
        rec.pop("gsis_si", None)
    assert v37.evaluate_gate30_atg_xreact(
        {"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_no_gsis]}
    )["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # Bool passed as percentage -> HOLD_INVALID_OR_INCOMPLETE_ASSAY
    bad_bool_ctrl = copy.deepcopy(ctrl)
    bad_bool_ctrl["cd3_pos_ctrl_pct"] = True
    assert v37.evaluate_gate30_atg_xreact(
        {"controls": bad_bool_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), v37.build_valid_xreact_lot("LOT-B")]}
    )["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # Missing matched normal rabbit IgG dose 50.0 -> HOLD_INVALID_OR_INCOMPLETE_ASSAY
    bad_iso_ctrl = copy.deepcopy(ctrl)
    bad_iso_ctrl["normal_rabbit_igg_isotype_matched_doses_ug_ml"] = [0.0, 1.0, 5.0, 15.0]
    assert v37.evaluate_gate30_atg_xreact(
        {"controls": bad_iso_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), v37.build_valid_xreact_lot("LOT-B")]}
    )["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"


def test_20_iip0042_r03_b2_manifest_list_missing_file_dec_sha_pin_and_json_coord_scan(tmp_path: Path) -> None:
    """IIP-0042 R03 B2 + IIP-0043 B4: Real manifest.json list/dict parsing, fail-closed missing manifest/DEC
    enforcement, SHA-256-pinned 17 pre-Wave-5 structures, full 23-file Wave-5 + DEC-120..118 strict scan,
    and decoded JSON coordinate-row scanning.
    """
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r03_b2")

    # 1. Baseline full scan on repo passes cleanly with real manifest_json / public_bundle_manifest_json source
    inv = v37.verify_gate30_tos_quarantine_full_inventory(ROOT)
    assert inv["all_clean"] is True
    assert inv["inventory_source"] in ("manifest_json", "public_bundle_manifest_json")
    assert inv["authorized_pre_wave5_coordinate_files_verified_count"] == 17
    assert inv["authorized_pre_wave5_coordinate_sha256_verified"] is True
    assert inv["wave5_4class_files_scanned_count"] == 23
    assert len(inv["decision_tree_blocks_scanned"]) == 4

    def _make_overlay_repo(name: str) -> Path:
        """Create a lightweight symlinked mirror of ROOT so individual files can be mutated cleanly."""
        dst = tmp_path / name
        dst.mkdir(parents=True, exist_ok=True)
        for child in ROOT.iterdir():
            if child.name in (".git", ".openislet_public_bundle"):
                continue
            if child.is_dir():
                (dst / child.name).symlink_to(child)
            else:
                (dst / child.name).symlink_to(child)
        return dst

    def _materialize_parent_dir(repo_dir: Path, rel_file: str) -> Path:
        parts = Path(rel_file).parts
        cur = repo_dir
        for part in parts[:-1]:
            nxt = cur / part
            if nxt.is_symlink():
                real_src = nxt.resolve()
                nxt.unlink()
                nxt.mkdir()
                for c in real_src.iterdir():
                    (nxt / c.name).symlink_to(c)
            cur = nxt
        target = cur / parts[-1]
        if target.is_symlink():
            real_f = target.resolve()
            target.unlink()
            shutil.copy2(real_f, target)
        return target

    # 2. Public export bundle manifest with public_export_file_inventory:
    #    (a) Missing .openislet_public_bundle marker MUST FAIL CLOSED with invalid-public-marker (R10 B4)!
    r_pub_nomark = _make_overlay_repo("pub_list_manifest_nomark")
    mf_path_nm = _materialize_parent_dir(r_pub_nomark, "manifest.json")
    mf_obj = json.loads(mf_path_nm.read_text(encoding="utf-8"))
    if "public_export_file_inventory" not in mf_obj:
        import fnmatch as _fnm
        spec = mf_obj["public_redistribution_allowlist_spec"]
        inc = spec["public_package_included_paths"]
        exc = spec["local_research_cache_excluded_from_public_bundle"]
        pub_list = sorted(
            rel for rel in mf_obj["artifacts"]
            if not any(_fnm.fnmatch(rel, p) for p in exc) and any(_fnm.fnmatch(rel, p) for p in inc)
        )
        mf_obj["public_export_file_inventory"] = pub_list
    else:
        pub_list = list(mf_obj["public_export_file_inventory"])
    mf_path_nm.write_text(json.dumps(mf_obj), encoding="utf-8")
    with pytest.raises(RuntimeError, match="invalid-public-marker"):
        v37.verify_gate30_tos_quarantine_full_inventory(r_pub_nomark)

    #    (b) Clean regular-file public bundle WITH .openislet_public_bundle passes, and deleting ONLY marker fails closed!
    r_pub = tmp_path / "pub_list_manifest_regular"
    r_pub.mkdir(parents=True, exist_ok=True)
    for rel in pub_list:
        dst_f = r_pub / rel
        dst_f.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / rel, dst_f)
    (r_pub / "manifest.json").write_text(json.dumps(mf_obj), encoding="utf-8")
    (r_pub / ".openislet_public_bundle").write_bytes(b"openislet_public_bundle_v0.8.0\n")
    inv_pub = v37.verify_gate30_tos_quarantine_full_inventory(r_pub)
    assert inv_pub["all_clean"] is True
    assert inv_pub["inventory_source"] == "public_bundle_manifest_json"
    assert inv_pub["manifest_scan_mode"] == "PUBLIC_EXPORT_BUNDLE_MANIFEST"
    assert inv_pub["exact_public_disk_membership_verified"] is True
    assert inv_pub["public_manifest_files_scanned"] >= 800
    (r_pub / ".openislet_public_bundle").unlink()
    with pytest.raises(RuntimeError, match="invalid-public-marker"):
        v37.verify_gate30_tos_quarantine_full_inventory(r_pub)

    # 3. Synthetic currency figure inside tests/test_iip0041_iip0042_iip0043_wave5_suite.py -> MUST FAIL CLOSED!
    r_curr = _make_overlay_repo("curr_in_wave5_test")
    t_file = _materialize_parent_dir(r_curr, "tests/test_iip0041_iip0042_iip0043_wave5_suite.py")
    t_file.write_text(t_file.read_text(encoding="utf-8") + "\n# budget $" + "125000 leak\n", encoding="utf-8")
    with pytest.raises(RuntimeError):
        v37.verify_gate30_tos_quarantine_full_inventory(r_curr)

    # 4. Absent manifest-declared public artifact (with valid marker) -> MUST FAIL CLOSED with FileNotFoundError!
    r_abs = _make_overlay_repo("absent_manifest_file")
    mf_abs = _materialize_parent_dir(r_abs, "manifest.json")
    mf_abs_obj = json.loads(mf_abs.read_text(encoding="utf-8"))
    mf_abs_obj["public_export_file_inventory"] = ["docs/NON_EXISTENT_MANIFEST_ENTRY_R03.md"]
    mf_abs.write_text(json.dumps(mf_abs_obj), encoding="utf-8")
    (r_abs / ".openislet_public_bundle").write_bytes(b"openislet_public_bundle_v0.8.0\n")
    with pytest.raises(FileNotFoundError):
        v37.verify_gate30_tos_quarantine_full_inventory(r_abs)

    # 5. Missing DEC-123 key from stage0_decision_tree_v1.json -> MUST FAIL CLOSED!
    r_dec = _make_overlay_repo("missing_dec123")
    dt_p = _materialize_parent_dir(r_dec, "data/protocols/stage0_decision_tree_v1.json")
    dt_o = json.loads(dt_p.read_text(encoding="utf-8"))
    dt_o.pop("foundry_v1_3_cleanroom_biologics_registration_iip_0044")
    dt_p.write_text(json.dumps(dt_o), encoding="utf-8")
    with pytest.raises(RuntimeError):
        v37.verify_gate30_tos_quarantine_full_inventory(r_dec)

    # 6. Spoofed bytes at pre-Wave-5 structure path data/structures/1EFX.pdb -> MUST FAIL CLOSED on SHA-256 pin!
    r_spoof = _make_overlay_repo("spoofed_1efx_sha")
    s_p = _materialize_parent_dir(r_spoof, "data/structures/1EFX.pdb")
    s_p.write_text("REMARK SPOOFED STRUCTURE PAYLOAD\n", encoding="utf-8")
    with pytest.raises(RuntimeError):
        v37.verify_gate30_tos_quarantine_full_inventory(r_spoof)

    # 7. Coordinate row hidden inside a JSON string in a manifest-listed JSON file -> MUST FAIL CLOSED!
    r_jcoord = _make_overlay_repo("json_coord_leak")
    jc_p = _materialize_parent_dir(r_jcoord, "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json")
    jc_o = json.loads(jc_p.read_text(encoding="utf-8"))
    jc_o["synthetic_coord_probe"] = "AT" + "OM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N"
    jc_p.write_text(json.dumps(jc_o), encoding="utf-8")
    with pytest.raises(RuntimeError):
        v37.verify_gate30_tos_quarantine_full_inventory(r_jcoord)


def test_21_iip0043_r03_b1_supplemental_stress_arms_fail_closed_across_tiers(tmp_path: Path) -> None:
    """R03-B1: Submitted supplemental stress arms in LOT_RELEASE_SURROGATE and
    AUTOLOGOUS_D1B_PROCESS_QUAL NEVER skip survivors > n_eff, bad calibration, or missing/failed
    counts/escape checks, and are consistently enforced across both direct Gate 0V and composite release."""
    root = ROOT
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r03_v38_b1")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r03_comp_b1")
    wc = _load_mod("scripts/wetlab_contract.py", "r03_wc_b1")

    store_p = tmp_path / "r03_b1_store.json"
    bank_r03_b1 = v38.build_passing_reference_payload(
        lot_id="BANK-R03-B1",
        mcb_id="MCB-ISLET1-A-001",
        product_variant_id="ISLET1_A4_ARM1B",
        qualification_tier="BANK_QUALIFICATION",
        openislet_root=root,
    )
    bank_rec = v38.build_authenticated_bank_qualification_record(
        mcb_id="MCB-ISLET1-A-001",
        product_variant_id="ISLET1_A4_ARM1B",
        bank_lot_id="BANK-R03-B1",
        bank_payload_sha256=bank_r03_b1["payload_sha256"],
    )
    proc_rec = v38.build_authenticated_process_qualification_record(
        product_variant_id="ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN",
        process_qual_id="PROC-R03-B1",
    )
    v38.write_record_to_trusted_qualification_store(store_p, bank_rec, category="bank_qualifications", archived_payload=bank_r03_b1)
    v38.write_record_to_trusted_qualification_store(store_p, proc_rec, category="process_qualifications")

    p_bank_ref = v38.build_passing_reference_payload(openislet_root=root)
    p_surr = v38.build_passing_reference_payload(
        lot_id="LOT-R03-B1-SURR",
        mcb_id="MCB-ISLET1-A-001",
        product_variant_id="ISLET1_A4_ARM1B",
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=bank_rec["sha256"],
        openislet_root=root,
    )
    p_auto = v38.build_passing_reference_payload(
        lot_id="LOT-R03-B1-AUTO",
        mcb_id="MCB-ISLET1-D1-001",
        product_variant_id="ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN",
        qualification_tier="AUTOLOGOUS_D1B_PROCESS_QUAL",
        process_qualification_ref_sha256=proc_rec["sha256"],
        openislet_root=root,
    )

    # 1. LOT_RELEASE_SURROGATE: valid raw 24-h survivors > n_eff_24h -> FAIL_HARD_STOP (direct + composite!)
    p_gt24 = copy.deepcopy(p_surr)
    arm24 = copy.deepcopy(p_bank_ref["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["beta"])
    arm24["ap1903_24h_viable_survivors_k"] = 7000  # valid <= 10,000 input, exceeds n_eff (~5,285)!
    p_gt24["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"] = {"beta": arm24}
    v38.reconcile_fixture_per_unit_counts(p_gt24)
    r_gt24 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_gt24), trusted_qualification_store=store_p, openislet_root=root)
    assert r_gt24["verdict"] == "FAIL_HARD_STOP"
    assert any("SUPPLEMENTAL_AP1903_24H_KILL_BELOW_99P9PCT_ER_STRESS_TG_OR_TM_BETA" in s for s in r_gt24["hard_stops"])

    leg_surr = comp.build_legacy_complete_stage0_observations(
        lot_id="LOT-R03-B1-SURR", mcb_id="MCB-ISLET1-A-001", product_variant_id="ISLET1_A4_ARM1B"
    )
    comp_gt24 = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle("LOT-R03-B1-SURR", "MCB-ISLET1-A-001", "ISLET1_A4_ARM1B", leg_surr, p_gt24),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_p,
        openislet_root=root,
    )
    assert comp_gt24["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE"

    # 2. LOT_RELEASE_SURROGATE: valid raw 72-h survivors > n_eff_72h -> FAIL_HARD_STOP!
    p_gt72 = copy.deepcopy(p_surr)
    arm72 = copy.deepcopy(p_bank_ref["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["alpha"])
    arm72["ap1903_72h_viable_survivors_k"] = 70000
    p_gt72["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"] = {"alpha": arm72}
    v38.reconcile_fixture_per_unit_counts(p_gt72)
    r_gt72 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_gt72), trusted_qualification_store=store_p, openislet_root=root)
    assert r_gt72["verdict"] == "FAIL_HARD_STOP"
    assert any("SUPPLEMENTAL_AP1903_72H_PK_KILL_BELOW_4LOG10_ER_STRESS_TG_OR_TM_ALPHA" in s for s in r_gt72["hard_stops"])

    # 3. LOT_RELEASE_SURROGATE: supplemental infected arm with bad dual spike calibration (eta < 0.80) -> HOLD!
    p_bad_cal = copy.deepcopy(p_surr)
    arm_cal = copy.deepcopy(p_bank_ref["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["pericyte"])
    arm_cal["fragile_infected_spike_detected_k"] = 10
    p_bad_cal["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"] = {"pericyte": arm_cal}
    r_bad_cal = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_bad_cal), trusted_qualification_store=store_p, openislet_root=root)
    assert r_bad_cal["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("SUPPLEMENTAL_CALIBRANT_BELOW_0P80" in h for h in r_bad_cal["holds"])

    # 4. LOT_RELEASE_SURROGATE: supplemental arm with missing raw counts or low vehicle survival -> HOLD!
    p_low_veh = copy.deepcopy(p_surr)
    arm_veh = copy.deepcopy(p_bank_ref["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["delta"])
    arm_veh["veh_24h_viable_n"] = 50  # 5% < 10% floor
    p_low_veh["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"] = {"delta": arm_veh}
    v38.reconcile_fixture_per_unit_counts(p_low_veh)
    r_low_veh = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_low_veh), trusted_qualification_store=store_p, openislet_root=root)
    assert r_low_veh["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("SUPPLEMENTAL_24H_VEHICLE_SURVIVAL_L975_BELOW_0P10" in h for h in r_low_veh["holds"])

    # 5. AUTOLOGOUS_D1B_PROCESS_QUAL: supplemental infected arm with survivors > n_eff -> FAIL_HARD_STOP!
    p_auto_gt = copy.deepcopy(p_auto)
    arm_auto_gt = copy.deepcopy(p_bank_ref["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"])
    arm_auto_gt["ap1903_24h_viable_survivors_k"] = 7000
    p_auto_gt["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"] = {"beta": arm_auto_gt}
    v38.reconcile_fixture_per_unit_counts(p_auto_gt)
    r_auto_gt = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_auto_gt), trusted_qualification_store=store_p, openislet_root=root)
    assert r_auto_gt["verdict"] == "FAIL_HARD_STOP"
    assert any("SUPPLEMENTAL_AP1903_24H_KILL_BELOW_99P9PCT" in s for s in r_auto_gt["hard_stops"])

    # 6. AUTOLOGOUS_D1B_PROCESS_QUAL: supplemental infected arm with underpowered Estimand 2 -> HOLD!
    p_auto_e2 = copy.deepcopy(p_auto)
    arm_auto_e2 = copy.deepcopy(p_bank_ref["gate0v_kill_stress_ap1903"]["active_or_persistent_hcmv_infection"]["pericyte"])
    arm_auto_e2["pretreat_viral_pos_k"] = 5
    arm_auto_e2["pretreat_scored_n"] = 1000
    arm_auto_e2["pretreat_infected_veh_survivor_n"] = 2
    p_auto_e2["gate0v_kill_stress_ap1903"]["active_or_persistent_hcmv_infection"] = {"pericyte": arm_auto_e2}
    r_auto_e2 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_auto_e2), trusted_qualification_store=store_p, openislet_root=root)
    assert r_auto_e2["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("SUPPLEMENTAL_ESTIMAND2_CONDITIONAL_INFECTED_TOO_SMALL" in h for h in r_auto_e2["holds"])

    # 7. Clean, complete, passing supplemental arm in LOT_RELEASE_SURROGATE still passes cleanly!
    p_clean_sup = copy.deepcopy(p_surr)
    p_clean_sup["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"] = {
        "beta": copy.deepcopy(p_bank_ref["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["beta"])
    }
    r_clean_sup = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_clean_sup), trusted_qualification_store=store_p, openislet_root=root)
    assert r_clean_sup["verdict"] == "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE"


def test_22_iip0043_r03_b2_nw08_boundary_pressure_override_native_baseline_and_isolation() -> None:
    """R03-B2: dispatch_and_solve_nw08_measured_ocr carries caller p_bed_mmhg override into BOTH
    the preliminary screen and live 3D FVM solver, uses true native float64 baselines, rejects
    stale mismatched baselines, and isolates concurrent in-process solves."""
    root = ROOT
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r03_v38_b2")

    # 1. R3P_35 nominal (35 mmHg) passes > 19.5 mmHg; overriding p_bed_mmhg=30.0 solves 3D FVM at 30 mmHg,
    #    matches R3P_30 to machine precision (< 1e-12 mmHg), and flips PASS -> FAIL!
    d_30_ref = v38.dispatch_and_solve_nw08_measured_ocr("R3P_30", 1.25, 0.04, openislet_root=root, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma")
    d_35_nom = v38.dispatch_and_solve_nw08_measured_ocr("R3P_35", 1.25, 0.04, openislet_root=root, always_solve_3d=True, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma")
    d_35_ov30 = v38.dispatch_and_solve_nw08_measured_ocr("R3P_35", 1.25, 0.04, openislet_root=root, p_bed_mmhg=30.0, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma")

    assert d_35_nom["adjudicated_verdict"] == "PASS" and d_35_nom["face_min_mmhg_unrounded"] > 19.5
    assert d_35_ov30["p_bed_override_applied"] is True
    assert d_35_ov30["effective_p_bed_mmhg"] == 30.0
    assert d_35_ov30["solver_p_bed_mmhg_verified"] == 30.0
    assert d_35_ov30["baseline_source"] == "native_3d_fvm_unrounded_float64"
    assert abs(d_35_ov30["baseline_min_face_unrounded_mmhg"] - 15.2152) > 1e-6  # truly unrounded float64, not 4-dp display!
    assert abs(d_35_ov30["baseline_min_face_unrounded_mmhg"] - d_30_ref["baseline_min_face_unrounded_mmhg"]) < 1e-12
    assert abs(d_35_ov30["face_min_mmhg_unrounded"] - d_30_ref["face_min_mmhg_unrounded"]) < 1e-12
    assert d_35_ov30["adjudicated_verdict"] == "FAIL"

    # 2. R2_DZ40 lowered boundary pressure override (40 -> 30 mmHg) flips PASS -> FAIL and rejects stale 40-mmHg baseline
    d_r2_nom = v38.dispatch_and_solve_nw08_measured_ocr("R2_DZ40", 1.25, 0.04, openislet_root=root, always_solve_3d=True, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma")
    d_r2_ov30 = v38.dispatch_and_solve_nw08_measured_ocr("R2_DZ40", 1.25, 0.04, openislet_root=root, p_bed_mmhg=30.0, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma")
    assert d_r2_nom["adjudicated_verdict"] == "PASS" and d_r2_nom["face_min_mmhg_unrounded"] > 23.0
    assert d_r2_ov30["solver_p_bed_mmhg_verified"] == 30.0
    assert d_r2_ov30["adjudicated_verdict"] == "FAIL" and d_r2_ov30["face_min_mmhg_unrounded"] < 15.0
    with pytest.raises(ValueError):
        v38.dispatch_and_solve_nw08_measured_ocr(
            "R2_DZ40", 1.25, 0.04, openislet_root=root, p_bed_mmhg=30.0, baseline_min_face_mmhg=24.0468, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma"
        )

    # 3. Concurrent in-process dispatch isolation (no callback leak across threads)
    with ThreadPoolExecutor(max_workers=2) as pool:
        f_a = pool.submit(
            v38.dispatch_and_solve_nw08_measured_ocr, "R3P_35", 1.25, 0.04, openislet_root=root, p_bed_mmhg=35.0, always_solve_3d=True, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma"
        )
        f_b = pool.submit(
            v38.dispatch_and_solve_nw08_measured_ocr, "R3P_35", 1.25, 0.04, openislet_root=root, p_bed_mmhg=30.0, always_solve_3d=True, ocr_uncertainty_model="KNOWN_SIGMA_NORMAL", ocr_uncertainty_provenance="test_22_calibrated_seahorse_sigma"
        )
        r_a, r_b = f_a.result(), f_b.result()
    assert abs(r_a["face_min_mmhg_unrounded"] - d_35_nom["face_min_mmhg_unrounded"]) < 1e-12
    assert abs(r_b["face_min_mmhg_unrounded"] - d_35_ov30["face_min_mmhg_unrounded"]) < 1e-12


def test_23_iip0043_r03_b3_gy030_parity_and_m1_m2_m3_scope_disclosures(tmp_path: Path) -> None:
    """R03-B3 + M1-M3: Programmatic GY-030 Graveyard parity (tier-specific PASS statuses + U95 <= 0.15%),
    scoped 97.6508% screening/control pass model (M1), independent trust-store administration prerequisite (M2),
    and Gate 0V-Geno supplied summaries vs raw-count recomputed bounds (M3)."""
    root = ROOT
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r03_v38_b3m")

    # B3: Live GY-030 parity passes cleanly
    live_par = v38.verify_gy030_graveyard_parity(root)
    assert live_par["passed"] is True
    assert live_par["missing_tier_pass_statuses"] == []
    assert live_par["obsolete_generic_pass_absent"] is True
    assert live_par["exact_neg_ctrl_u95_0p15pct_bound_present"] is True
    assert live_par["stale_0p10pct_control_bound_absent"] is True

    # B3 negative control: stale 0.10% or obsolete generic PASS in GY-030 fails parity check!
    fake_repo = tmp_path / "stale_gy030_repo"
    (fake_repo / "data" / "graveyard").mkdir(parents=True)
    gy_doc = json.loads((root / "data" / "graveyard" / "idea_graveyard_v0.5.json").read_text(encoding="utf-8"))
    for g in gy_doc["off_grid_molecular_dead_end_guardrails"]["guardrails"]:
        if g.get("graveyard_card_id") == "GY-030":
            g["cheapest_falsification_assay"] = "PASS_WHOLEGRAFT_GATE0V_AND_STRESS_AP1903 <= 0.10% UCL"
    (fake_repo / "data" / "graveyard" / "idea_graveyard_v0.5.json").write_text(json.dumps(gy_doc), encoding="utf-8")
    stale_par = v38.verify_gy030_graveyard_parity(fake_repo)
    assert stale_par["passed"] is False
    assert stale_par["obsolete_generic_pass_absent"] is False
    assert stale_par["stale_0p10pct_control_bound_absent"] is False

    # M1, M2, M3 disclosures present across companion protocol and verifier outputs
    proto_txt = (root / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "modeled two-stage screening/control clean-lot pass probability" in proto_txt
    assert "independent Quality Assurance (QA) operator administration" in proto_txt
    assert "caller-supplied assay interval and replicate summaries" in proto_txt

    oq = v38.quantify_oq016_and_tail_risk_reduction(root)
    row_5e4 = next(r for r in oq["twostage_fpr_clean_lot_pass_probability_audit"] if r["stage1_flow_fpr"] == 5e-4)
    assert "Modeled two-stage screening/control clean-lot pass probability" in row_5e4["modeled_screening_and_control_pass_probability_scope"]

    g0v_res = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38.build_passing_reference_payload(openislet_root=root), openislet_root=root)
    prov = g0v_res["numerical_evidence_provenance_scope"]
    assert "Gate 0V-Geno" in prov["supplied_assay_interval_and_replicate_summaries"]
    assert "Gate 0V-Kill" in prov["raw_count_recomputed_decimal_clopper_pearson_bounds"]


def _load_v36_r04(mod_name: str = "openislet_v36_r04_test") -> Any:
    mod = _load_mod("scripts/verify_iip0041_clinical_h1_cd64t_siglec.py", mod_name)
    mod.configure_runtime_paths(repo_root=ROOT)
    return mod


def test_24_iip0041_r04_b1_cmc_attempted_lot_readiness_infusion_split_and_multilot() -> None:
    """B1: Joint readiness includes P_infuse_given_released (0.80 * 0.50 * 0.88 = 0.352, NOT 0.704),
    separate P_release_CMC yield, separated projected vs measured readiness, split-lot dose weighting,
    and multi-lot / rescue course accounting with explicit recipient_outcomes."""
    v36 = _load_v36_r04("openislet_v36_r04_b1")
    part_a = v36.analyze_clinical_h1_reanchor()
    sep = part_a["gate_28a_coherent_decision_contract"]["clinical_estimands_strictly_separated"]
    assert "P_release_CMC * P_infuse_given_released * H1_Blueprint" in sep["separate_cmc_attempted_lot_readiness_metric"]
    assert "0.352" in sep["separate_cmc_attempted_lot_readiness_metric"]
    assert "P_release_CMC = N_released_lots / N_attempted_lots" in sep["release_only_cmc_yield_metric"]

    # Worked 10-lot example: 2 failed release, 4 released-uninfused, 4 released-infused -> 0.80 * 0.50 * 0.88 = 0.352
    ledger = (
        [
            {"lot_id": f"F-{i}", "mcb_id": "MCB-1", "lot_type": "SINGLE_RECIPIENT", "disposition": "FAILED_RELEASE",
             "planned_doses_n": 1, "infused_doses_n": 0, "c2b_responder_doses_n": 0, "recipient_ids": [], "recipient_outcomes": {}}
            for i in range(2)
        ]
        + [
            {"lot_id": f"U-{i}", "mcb_id": "MCB-1", "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_UNINFUSED",
             "planned_doses_n": 1, "infused_doses_n": 0, "c2b_responder_doses_n": 0, "recipient_ids": [], "recipient_outcomes": {}}
            for i in range(4)
        ]
        + [
            {"lot_id": f"I-{i}", "mcb_id": "MCB-1", "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "c2b_responder_doses_n": 1, "recipient_ids": [f"R-{i}"],
             "recipient_outcomes": {f"R-{i}": 1}}
            for i in range(4)
        ]
    )
    res = v36.evaluate_cmc_attempted_lot_readiness(ledger, h1_blueprint_override=0.88)
    assert abs(res["release_only_cmc_yield"] - 0.80) < 1e-9
    assert abs(res["p_infuse_given_released"] - 0.50) < 1e-9
    assert abs(res["projected_cmc_attempted_lot_readiness"] - 0.352) < 1e-9
    assert abs(res["h1_cmc_attempted_lot_readiness"] - 0.352) < 1e-9
    assert abs(res["measured_weighted_cmc_readiness"] - 0.40) < 1e-9
    assert abs(res["diagnostic_omitted_infusion_product"] - 0.704) < 1e-9
    assert res["uninfused_released_lots_n"] == 4
    assert res["unique_clinical_recipients_n"] == 4

    # Split lot (4 planned, 3 infused, 1 uninfused aliquot, 3 responders)
    split_res = v36.evaluate_cmc_attempted_lot_readiness([
        {"lot_id": "SPL-1", "mcb_id": "MCB-1", "lot_type": "SPLIT_LOT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 4, "infused_doses_n": 3, "c2b_responder_doses_n": 3, "recipient_ids": ["RS1", "RS2", "RS3"],
         "recipient_outcomes": {"RS1": 1, "RS2": 1, "RS3": 1}}
    ])
    assert abs(split_res["p_release_cmc"] - 1.0) < 1e-9
    assert abs(split_res["p_infuse_given_released"] - 0.75) < 1e-9
    assert abs(split_res["projected_cmc_attempted_lot_readiness"] - 0.66) < 1e-9
    assert abs(split_res["measured_weighted_cmc_readiness"] - 0.75) < 1e-9
    assert split_res["unique_clinical_recipients_n"] == 3

    # Multi-lot prespecified course (2 lots -> 1 unique clinical recipient, zero double-counting)
    ml_res = v36.evaluate_cmc_attempted_lot_readiness([
        {"lot_id": "ML-1", "mcb_id": "MCB-1", "lot_type": "MULTI_LOT_COURSE_PRIMARY", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "c2b_responder_doses_n": 1, "recipient_ids": ["RML1"],
         "recipient_outcomes": {"RML1": 1}, "course_id": "C-1", "primary_lot_id": "ML-1", "course_lot_ids": ["ML-1", "ML-2"]},
        {"lot_id": "ML-2", "mcb_id": "MCB-1", "lot_type": "MULTI_LOT_COURSE_CONSTITUENT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "c2b_responder_doses_n": 1, "recipient_ids": ["RML1"],
         "recipient_outcomes": {"RML1": 1}, "course_id": "C-1", "primary_lot_id": "ML-1", "course_lot_ids": ["ML-1", "ML-2"]},
    ])
    assert ml_res["attempted_lots_n"] == 2
    assert abs(ml_res["infused_lot_equivalents"] - 1.0) < 1e-9
    assert abs(ml_res["p_infuse_given_released"] - 0.50) < 1e-9
    assert ml_res["unique_clinical_recipients_n"] == 1
    assert abs(ml_res["lot_weighted_primary_successes"] - 1.0) < 1e-9
    assert abs(ml_res["measured_weighted_cmc_readiness"] - 0.50) < 1e-9
    assert abs(ml_res["projected_cmc_attempted_lot_readiness"] - 0.44) < 1e-9

    # Rescue repeat lot forces initial primary outcome to 0
    resc_res = v36.evaluate_cmc_attempted_lot_readiness([
        {"lot_id": "INIT-1", "mcb_id": "MCB-1", "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "c2b_responder_doses_n": 0, "recipient_ids": ["RR1"],
         "recipient_outcomes": {"RR1": 0}},
        {"lot_id": "RESC-1", "mcb_id": "MCB-1", "lot_type": "RESCUE_REPEAT_LOT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "c2b_responder_doses_n": 1, "recipient_ids": ["RR1"],
         "recipient_outcomes": {"RR1": 1}, "rescued_recipient_id": "RR1", "rescued_primary_lot_id": "INIT-1"},
    ])
    assert resc_res["unique_clinical_recipients_n"] == 1
    assert resc_res["clinical_primary_responders_n"] == 0
    assert abs(resc_res["lot_weighted_primary_successes"] - 0.0) < 1e-9
    assert abs(resc_res["measured_weighted_cmc_readiness"] - 0.0) < 1e-9


# Synthetic positive control only. No clinical default.
_SYNTHETIC_H1 = {
    "hba1c_pct": 6.4, "tir_70_180_pct": 80.0, "adjudicated_level3_she_count": 0,
    "followup_days": 365, "stimulated_c_peptide_ng_ml": 1.0, "stimulated_c_peptide_cutoff_ng_ml": 0.1,
}


def test_25_iip0041_r04_b2_gate28a_bank_lot_clustering_and_unified_intercurrent_adjudication(tmp_path: Path) -> None:
    """B2: Skewed 20+1 or single-bank 21/21 cohorts FAIL closed; prohibited glucocorticoids = 0 in primary estimand;
    well-replicated multi-bank multi-lot 30/30 cohort promotes cleanly."""
    v36 = _load_v36_r04("openislet_v36_r04_b2")

    def _mk_cohort(recs: list[dict[str, Any]], **overrides: Any) -> dict[str, Any]:
        return v36.build_valid_gate28a_cohort_payload(recs, **overrides)

    # 1. Clustered 21/21 (20 from Lot 1 + 1 from Lot 2, single bank) MUST fail to promote!
    #    With verified external store, nested-cluster DEFF drops n_eff < 15.0; without store, n_eff is None (R07-B1).
    skewed_21 = [
        {"recipient_id": f"S-{i:02d}", "lot_id": "LOT-1" if i <= 20 else "LOT-2", "mcb_id": "MCB-1",
         "followup_months": 12.0, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for i in range(1, 22)
    ]
    skew_store = tmp_path / "test25_skew_store.json"
    p_skew, _ = v36.build_valid_gate28a_reference_bundle(skew_store, skewed_21, cohort_id="COHORT-TEST25-SKEW-21")
    r_skew = v36.evaluate_gate28a_h1_promotion(p_skew, trusted_clinical_store=skew_store)
    assert r_skew["promotion_authorized"] is False
    assert r_skew["status"] == "HOLD_H1_AT_88PCT"
    assert r_skew["n_eff"] is not None and r_skew["n_eff"] < 15.0
    r_skew_nostore = v36.evaluate_gate28a_h1_promotion(_mk_cohort(skewed_21))
    assert r_skew_nostore["promotion_authorized"] is False and r_skew_nostore["n_eff"] is None

    # 2. Single-bank 21/21 even across 3 balanced lots MUST fail to promote!
    sb_21 = [
        {"recipient_id": f"B-{i:02d}", "lot_id": f"LOT-{(i - 1) // 7 + 1}", "mcb_id": "MCB-SINGLE",
         "followup_months": 12.0, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for i in range(1, 22)
    ]
    sb_store = tmp_path / "test25_sb_store.json"
    p_sb, _ = v36.build_valid_gate28a_reference_bundle(sb_store, sb_21, cohort_id="COHORT-TEST25-SB-21")
    r_sb = v36.evaluate_gate28a_h1_promotion(p_sb, trusted_clinical_store=sb_store)
    assert r_sb["promotion_authorized"] is False
    assert r_sb["distinct_mcb_n"] == 1

    # 3. Well-replicated 45/45 across 15 lots (3 each) and 5 MCBs (9 each) clears moderate ICC & promotes with trusted_clinical_store!
    robust_45 = [
        {"recipient_id": f"G-{i:02d}", "lot_id": f"LOT-{(i - 1) // 3 + 1}", "mcb_id": f"MCB-{(i - 1) // 9 + 1}",
         "followup_months": 12.0, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for i in range(1, 46)
    ]
    good_30 = [
        {"recipient_id": f"G-{i:02d}", "lot_id": f"LOT-{(i - 1) // 5 + 1}", "mcb_id": f"MCB-{(i - 1) // 10 + 1}",
         "followup_months": 12.0, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for i in range(1, 31)
    ]
    store_p = tmp_path / "test25_gate28a_trusted_store.json"
    p_ok, _ = v36.build_valid_gate28a_reference_bundle(store_p, robust_45, cohort_id="COHORT-TEST25-ROBUST-45")
    r_ok = v36.evaluate_gate28a_h1_promotion(p_ok, trusted_clinical_store=store_p)
    assert r_ok["promotion_authorized"] is True
    assert r_ok["status"] == "PROMOTE_H1_88_TO_90"
    assert r_ok["external_clinical_store_verified"] is True
    assert r_ok["n_eff"] > 21.0

    # 4. Prohibited peri-infusion systemic glucocorticoid recipient in same 30-cohort counts as 0 and FAILS to promote!
    ster_30 = copy.deepcopy(good_30)
    ster_30[0]["intercurrent_event"] = "PROHIBITED_PERI_INFUSION_GLUCOCORTICOIDS"
    r_ster = v36.evaluate_gate28a_h1_promotion(_mk_cohort(ster_30))
    assert r_ster["promotion_authorized"] is False
    assert r_ster["k"] == 29
    assert r_ster["secondary_steroid_exposed_c2b_count_excluded_from_primary"] == 1

    # 5. Incompatible site/product fails closed
    r_incompat = v36.evaluate_gate28a_h1_promotion(_mk_cohort(good_30, product_class="AUTOLOGOUS_CIPSC"))
    assert r_incompat["promotion_authorized"] is False


def test_26_iip0041_r04_b3_b4_m4_gate28b_trusted_store_policy_pin_literal_ids_and_mfi_reconciliation(tmp_path: Path) -> None:
    """B3 + B4 + M4: Independent trusted qualification store, quantitative paired comparator,
    runtime side-contract SHA-256 pin enforcement, strictly literal IDs, linked Day-90 MFI retention,
    and retain-incumbent flag separation."""
    v36 = _load_v36_r04("openislet_v36_r04_b34m4")

    store_json = tmp_path / "trusted_store.json"
    store_dir = tmp_path / "trusted_store_dir"
    base_promote, recs = v36.build_valid_gate28b_reference_bundle(store_path=store_json, l2v3_broken=True)
    base_retain, _ = v36.build_valid_gate28b_reference_bundle(store_path=store_json, l2v3_broken=False)
    v36.write_gate28b_trusted_qualification_store(
        store_dir,
        upstream_records=[recs["gate0v_record"], recs["rule_s11_record"], recs["gy025_tier6b_record"]],
        paired_comparator_records=[recs["paired_comparator_record"]],
    )

    # Positive control (JSON store & directory store)
    ok_json = v36.evaluate_ciita_locus2_arbitration(base_promote, trusted_qualification_store=store_json)
    assert ok_json["status"] == "PASS_FULL_GY025_AND_GATE28B_PROMOTE"
    assert ok_json["full_promotion_authorized"] is True
    assert ok_json["lead_promotion_authorized"] is True
    assert ok_json["arbitration_closed"] is True
    assert ok_json["incumbent_retained"] is False
    assert ok_json["policy_pin_verified"] is True

    ok_dir = v36.evaluate_ciita_locus2_arbitration(base_promote, trusted_qualification_store=store_dir)
    assert ok_dir["status"] == "PASS_FULL_GY025_AND_GATE28B_PROMOTE"
    assert ok_dir["lead_promotion_authorized"] is True

    # M4: Retain-incumbent sets full_promotion_authorized=False & lead_promotion_authorized=False!
    ret = v36.evaluate_ciita_locus2_arbitration(base_retain, trusted_qualification_store=store_json)
    assert ret["status"] == "PASS_FULL_GY025_AND_GATE28B_RETAIN_L2V3"
    assert ret["full_promotion_authorized"] is False
    assert ret["lead_promotion_authorized"] is False
    assert ret["arbitration_closed"] is True
    assert ret["incumbent_retained"] is True

    # B3a: Self-attested inline records WITHOUT trusted store NEVER authorize promotion!
    inline_only = copy.deepcopy(base_promote)
    inline_only["upstream_qualification_records"] = {
        "gate0v_record": recs["gate0v_record"],
        "rule_s11_record": recs["rule_s11_record"],
        "gy025_tier6b_record": recs["gy025_tier6b_record"],
    }
    inline_only["paired_comparator_record"] = recs["paired_comparator_record"]
    r_inline = v36.evaluate_ciita_locus2_arbitration(inline_only, trusted_qualification_store=None)
    assert r_inline["status"] == "COMPONENT_PASS_CIITA_ARBITRATION_ONLY_PENDING_FULL_GY025"
    assert r_inline["full_promotion_authorized"] is False
    assert r_inline["lead_promotion_authorized"] is False
    assert r_inline["bound_identity"]["self_attested_inline_records_rejected"] is True

    # B3b: Caller boolean contradicting quantitative trusted comparator fails closed!
    contra = copy.deepcopy(base_retain)
    contra["l2v3_broken_by_t1d_sera_gt_5pct"] = True
    r_contra = v36.evaluate_ciita_locus2_arbitration(contra, trusted_qualification_store=store_json)
    assert r_contra["status"] == "FAIL_OR_PENDING"
    assert r_contra["full_promotion_authorized"] is False

    # B3c: build_authenticated_upstream_record requires non-empty evidence_summary
    with pytest.raises(ValueError):
        v36.build_authenticated_upstream_record(
            gate_id="GATE_0V_WHOLEGRAFT",
            verdict="PASS_WHOLEGRAFT_GATE0V_AND_STRESS_AP1903",
            lot_id="LOT-1",
            mcb_id="MCB-1",
            construct_id="ABX_L2_v2_CD64T_IL1RN",
            chassis_id="ISLET1_A",
            evidence_summary={},
        )

    # B4a: Mutated alternate side contract emits NON_AUTHORIZING_UNPINNED_POLICY_DIAGNOSTIC (NEVER authorizes!)
    sc_path = ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    sc_mut = json.loads(sc_path.read_text(encoding="utf-8"))
    sc_mut["executable_stage0_gates"]["Gate_28_B"]["promotion_eligible_construct_ids"].append("TAMPERED_CONSTRUCT")
    alt_sc = tmp_path / "mutated_policy.json"
    alt_sc.write_text(json.dumps(sc_mut, indent=2) + "\n", encoding="utf-8")
    r_unpinned = v36.evaluate_ciita_locus2_arbitration(
        base_promote,
        side_contract_path=alt_sc,
        trusted_qualification_store=store_json,
    )
    assert r_unpinned["status"] == "NON_AUTHORIZING_UNPINNED_POLICY_DIAGNOSTIC"
    assert r_unpinned["policy_pin_verified"] is False
    assert r_unpinned["full_promotion_authorized"] is False
    assert r_unpinned["lead_promotion_authorized"] is False

    # B4b: Strict JSON decoder rejects duplicate keys, NaN, and overflowing float
    with pytest.raises(ValueError):
        v36.load_strict_json_text('{"a": 1, "a": 2}', "dup")
    with pytest.raises(ValueError):
        v36.load_strict_json_text('{"x": NaN}', "nan")
    with pytest.raises(ValueError):
        v36.load_strict_json_text('{"x": 1e400}', "overflow")

    # M4a: Whitespace-padded identifiers fail closed (zero silent stripping!)
    ws_cid = copy.deepcopy(base_promote)
    ws_cid["construct_id"] = " ABX_L2_v2_CD64T_IL1RN"
    r_ws1 = v36.evaluate_ciita_locus2_arbitration(ws_cid, trusted_qualification_store=store_json)
    assert r_ws1["status"] == "FAIL_HARD_STOP" and r_ws1["full_promotion_authorized"] is False

    ws_track = copy.deepcopy(base_promote)
    ws_track["product_track"] = "CORE_ABX "
    r_ws2 = v36.evaluate_ciita_locus2_arbitration(ws_track, trusted_qualification_store=store_json)
    assert r_ws2["status"] == "FAIL_HARD_STOP" and r_ws2["full_promotion_authorized"] is False

    # M4b: Missing raw t0_mfi or contradictory day90_mfi_retention fails closed!
    no_mfi = copy.deepcopy(base_promote)
    no_mfi["copy2_biallelic"].pop("day90_mfi")
    r_nomfi = v36.evaluate_ciita_locus2_arbitration(no_mfi, trusted_qualification_store=store_json)
    assert r_nomfi["status"] == "FAIL_OR_PENDING"

    bad_ret = copy.deepcopy(base_promote)
    bad_ret["copy1_monoallelic"]["day90_mfi_retention_pct_vs_t0"] = 98.0  # contradicts 6100/7200 = 84.72%
    r_badret = v36.evaluate_ciita_locus2_arbitration(bad_ret, trusted_qualification_store=store_json)
    assert r_badret["status"] == "FAIL_OR_PENDING"


def test_27_iip0041_r04_b5_m1_m2_m3_reichman_assemblies_siglec_playbook_and_determinism(tmp_path: Path) -> None:
    """B5 (Reichman n=14 >=12-mo analyzed population + IS-related cryptococcal death), M1 (4W4O/4X4M biological
    assemblies), M2 (28-C0/C1 prespecified scope + C0 schema), M3 (Playbook §4.1.20 body vs footer),
    0 ast.Assert nodes, strict hygiene, and byte-identical -B vs -O -B --installed-check."""
    v36 = _load_v36_r04("openislet_v36_r04_b5_m123")
    part_a = v36.analyze_clinical_h1_reanchor()
    reich = next(r for r in part_a["per_study_endpoint_adjudication_ledger"] if r["study_id"] == "Reichman_2025_NEJM_PMID_40544428")

    # B5: Reichman denominator & product-vs-regimen death attribution
    assert reich["published_counts"]["analyzed_ge12mo_followup_population_n"] == 14
    assert ">= 12 months" in reich["analyzed_population_definition"]
    attrib = reich["published_counts"]["trial_deaths_product_vs_regimen_attribution"]
    assert "RELATED to the chronic immunosuppressive" in attrib["death_1_cryptococcal_meningitis"]
    assert "UNRELATED to zimislecel" in attrib["death_1_cryptococcal_meningitis"]
    assert "neurocognitive disease" in attrib["death_2_preexisting_neurocognitive_disease"]
    assert "all-dosed" not in json.dumps(reich).lower()
    assert "2 unrelated" not in json.dumps(reich).lower()

    sc_path = ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    doc_path = ROOT / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md"
    v36_path = ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py"

    assert hashlib.sha256(sc_path.read_bytes()).hexdigest() == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
    sc = json.loads(sc_path.read_text(encoding="utf-8"))
    doc_txt = doc_path.read_text(encoding="utf-8")

    # B5 in protocol & side contract
    assert "related to the chronic immunosuppressive" in doc_txt.lower()
    assert "2 unrelated" not in doc_txt.lower()
    assert "14/14` all-dosed" not in doc_txt.lower()

    # M1: Biological assembly scope for 4W4O and 4X4M
    grav = sc["modeb_core_abx_ciita_exon5_suite"]["gravina_2023_cds_provenance"]
    assert grav["pdb_4w4o_4x4m_contact_scope"] == "COGNATE_DEPOSITED_BIOLOGICAL_ASSEMBLIES_ONLY"
    assert grav["pdb_4w4o_biological_assembly_ids"] == ["1"]
    assert grav["pdb_4x4m_biological_assembly_ids"] == ["1", "2"]
    assert "4.225" in grav["pdb_4x4m_asymmetric_unit_non_cognate_note"]
    assert "Biological Assembly `1`" in doc_txt and "Biological Assembly `2`" in doc_txt and "4.225" in doc_txt

    # M2: Gate 28-C0/C1 prespecified criteria & linked C0 schema
    assert sc["executable_stage0_gates"]["Gate_28_C0"]["operational_verifier_enforcement_status"] == "PRESPECIFIED_RESEARCH_CRITERIA_NOT_YET_WIRED_TO_LIMS_OR_RUNTIME_VERIFIER"
    c0_schema = sc["executable_stage0_gates"]["Gate_28_C1"]["required_linked_c0_provenance_schema_for_future_c1_execution"]
    for req_k in ("c0_record_sha256", "enzyme_lot_ids", "washout_loq_value_and_units", "washout_determination_protocol_id"):
        assert req_k in c0_schema

    # M3: Playbook §4.1.20 body preserved vs rendered footer refreshed
    assert "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8" in doc_txt
    assert "a7c7a27c7d6e28f22d0c131d61debcc627387c0720d0e75aa7d13a352041324c" in doc_txt
    assert "canonical body & footer" not in doc_txt

    # Zero ast.Assert nodes in verifier!
    tree = ast.parse(v36_path.read_text(encoding="utf-8"))
    asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert asserts == [], f"Found ast.Assert nodes in verifier at lines: {asserts}"

    # Strict Gate-30 hygiene check on all 3 owned files
    user_path_re = re.compile("/" + "Users/|/" + "home/|[A-Za-z]:\\\\" + "Users\\\\")
    currency_re = re.compile(r"\$\s*\d|\b(?:" + "|".join(["US" + "D", "EU" + "R", "GB" + "P"]) + r")\b|[\u20ac\u00a3]")
    shorthand_re = re.compile(
        r"\b(?:" + "|".join([
            "clau" + "de", "anthr" + "opic", "open" + "ai", "gp" + "t-4", "gp" + "t-5",
            "chat" + "gpt", "gem" + "ini", "son" + "net", "op" + "us",
            "as" + "tra", "s" + "ol", "ar" + "gon", "car" + "bon", "ws" + "4",
        ]) + r")\b",
        re.I,
    )
    for p in (v36_path, sc_path, doc_path):
        txt = p.read_text(encoding="utf-8")
        assert not user_path_re.search(txt), f"Hardcoded user path in {p.name}"
        assert not currency_re.search(txt), f"Currency string in {p.name}"
        assert not shorthand_re.search(txt), f"Vendor/shorthand string in {p.name}"

    # Byte-identical --installed-check under -B and -O -B!
    raw_bytes_runs = []
    for flags in (["-B"], ["-O", "-B"]):
        out_p = tmp_path / f"r04_check_{''.join(flags).replace('-', '')}.json"
        res = subprocess.run(
            [sys.executable, *flags, str(v36_path), "--installed-check", "--repo-root", str(ROOT), "--output", str(out_p)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "PASS:" in res.stdout
        assert "PinOK=True" in res.stdout
        raw_b = out_p.read_bytes()
        raw_bytes_runs.append(raw_b)
        rec = json.loads(raw_b.decode("utf-8"))
        assert rec["overall_status"] == "INSTALLED_SELF_CHECK_PASSED"
        assert rec["remediation_stage"] == "R13"
        assert rec["side_contract_pin_verified"] is True
        assert rec["side_contract_sha256"] == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
        assert rec["modeb_fasta_check"]["sha256"] == EXPECTED_MODEB_ABX_FASTA_SHA256
        assert rec["gate_28a_and_cmc_unit_tests"]["all_passed"] is True
        assert rec["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70
        assert rec["locus2_arbitration_unit_tests"]["all_passed"] is True
        assert rec["locus2_arbitration_unit_tests"]["total_cases"] == 61
    assert raw_bytes_runs[0] == raw_bytes_runs[1], "Installed check output differed between -B and -O -B!"


def test_28_iip0042_r04_b1_b2_xreact_crossed_panel_auc_and_linked_fab_reconciliation() -> None:
    """IIP-0042 R04 B1 & B2: Crossed paired-donor continuity across all 4 strata x 5 doses,
    per-donor trapezoidal dose-response AUC (0..50 & 1..15 ug/mL) vs matched normal rabbit IgG,
    and lot-/donor-linked F(ab')2 deconvolution biological adjudication & summary reconciliation.
    """
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r04_b1b2")

    st = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert st["all_passed"] is True
    assert st["total_cases"] >= 21
    assert st["cases"]["disconnected_donor_panel_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["missing_matched_rabbit_igg_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["adverse_0_to_50_auc_vs_igg_fail"] == "FAIL"
    assert st["cases"]["unbound_100pct_fab_summary_discrepancy_rejected"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert st["cases"]["direct_fab2_deconvolution_biological_fail"] == "FAIL"

    ctrl = v37.build_valid_xreact_controls()

    # B1a: Synthetic 2-lot fixture with 6 completely different donor IDs in every (stratum, dose) cell -> FAIL CLOSED!
    lot_a_dis = v37.build_valid_xreact_lot("LOT-A")
    lot_b_dis = v37.build_valid_xreact_lot("LOT-B")
    for lot_obj in (lot_a_dis, lot_b_dis):
        for rec in lot_obj["observations"]:
            new_id = f"{rec['donor_id']}__{rec['stratum']}_{int(rec['dose_ug_ml'])}"
            rec["donor_id"] = new_id
            rec["fab2_deconvolution"]["donor_id"] = new_id
    r_dis = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a_dis, lot_b_dis]})
    assert r_dis["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_dis["per_lot_verdicts"]["LOT-A"]["paired_donor_panel_continuity"]["crossed_panel_exact_match"] is False

    # B1b: Missing matched_rabbit_igg comparator -> FAIL CLOSED!
    lot_no_igg = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_no_igg["observations"]:
        rec.pop("matched_rabbit_igg", None)
    r_no_igg = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_no_igg]})
    assert r_no_igg["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # B1c: 50 ug/mL C3d spike driving 0..50 ug/mL trapezoidal AUC breach while {1,5,15} passes -> FAIL!
    lot_auc = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_auc["observations"]:
        if rec["dose_ug_ml"] == 50.0:
            rec["c3d_pct"] = 25.0
            rec["fab2_deconvolution"]["intact_igg_c3d_pct"] = 25.0
            rec["fab2_deconvolution"]["fab2_c3d_pct"] = 25.0
    r_auc = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_auc]})
    assert r_auc["verdict"] == "FAIL"

    # B2a: Unbound 100% Fab summary maxima alongside benign endpoint records -> HOLD_INVALID_OR_INCOMPLETE_ASSAY!
    ctrl_100 = copy.deepcopy(ctrl)
    ctrl_100["fab2_vs_intact_igg_deconvolution"]["direct_fab_c3d_max_pct"] = 100.0
    ctrl_100["fab2_vs_intact_igg_deconvolution"]["direct_fab_c5b9_max_pct"] = 100.0
    ctrl_100["fab2_vs_intact_igg_deconvolution"]["direct_fab_lysis_max_pct"] = 100.0
    r_fab100 = v37.evaluate_gate30_atg_xreact({"controls": ctrl_100, "lots": [v37.build_valid_xreact_lot("LOT-A"), v37.build_valid_xreact_lot("LOT-B")]})
    assert r_fab100["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_fab100["linked_fab2_deconvolution_reconciled"] is False

    # B2b: Mismatched lot_id link inside fab2_deconvolution -> HOLD_INVALID_OR_INCOMPLETE_ASSAY!
    lot_bad_link = v37.build_valid_xreact_lot("LOT-B")
    lot_bad_link["observations"][0]["fab2_deconvolution"]["lot_id"] = "WRONG-LOT"
    r_link = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_bad_link]})
    assert r_link["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"


def test_29_iip0042_r04_b3_b4_and_m1_to_m3_shield_mirror_quarantine_and_labels(tmp_path: Path) -> None:
    """IIP-0042 R04 B3 (mirrored typed SHIELD-SPR), B4 (authenticated complete quarantine & 17/17 structures),
    and M1-M3 (exact 23 distinct Wave-5 files, L1_LIVE_5ARM_WU4 at phi=0.50, 3-incumbent-arm docstring).
    """
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r04_b3b4")

    # B3: Mirrored typed Gate 30-SHIELD-SPR adjudicator in verify_iip0042
    st_spr = v37.run_gate30_shield_spr_decision_table_self_tests()
    assert st_spr["all_passed"] is True
    assert st_spr["total_cases"] >= 16
    assert st_spr["cases"]["clean_pass_neff_60"] == "PASS"
    assert st_spr["cases"]["scalar_only_summary_rejected_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_spr["cases"]["dq22_hip11_650_800nm_returns_fail"] == "FAIL"
    assert st_spr["cases"]["neff_58_returns_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_spr["cases"]["neff_59_returns_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_spr["cases"]["inconsistent_0pct_with_l95_2pct_returns_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_spr["cases"]["nonzero_1pct_u95_gt_5pct_returns_hold_u95_exceeds_5pct"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
    assert st_spr["cases"]["nonzero_1pct_u95_le_5pct_returns_hold_nonzero"] == "HOLD_OBSERVED_NONZERO_CYTOTOXICITY"

    # B4: Sterile 1-file / 0-structure public_export_file_inventory fixture MUST FAIL CLOSED!
    sterile_repo = tmp_path / "sterile_1file_quarantine"
    sterile_repo.mkdir(parents=True, exist_ok=True)
    for child in ROOT.iterdir():
        if child.name == ".git":
            continue
        if child.name == "manifest.json":
            continue
        (sterile_repo / child.name).symlink_to(child)
    mf_orig = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    mf_sterile = copy.deepcopy(mf_orig)
    mf_sterile["public_export_file_inventory"] = ["README.md"]
    (sterile_repo / "manifest.json").write_text(json.dumps(mf_sterile), encoding="utf-8")
    with pytest.raises(RuntimeError):
        v37.verify_gate30_tos_quarantine_full_inventory(sterile_repo)

    # B4b: Manifest with 16/17 structures (omitting 1EFX.pdb from both artifacts and inventory) MUST FAIL CLOSED!
    missing_struct_repo = tmp_path / "missing_1_structure"
    missing_struct_repo.mkdir(parents=True, exist_ok=True)
    for child in ROOT.iterdir():
        if child.name in (".git", "manifest.json"):
            continue
        (missing_struct_repo / child.name).symlink_to(child)
    mf_16 = copy.deepcopy(mf_orig)
    if isinstance(mf_16.get("artifacts"), dict):
        mf_16["artifacts"].pop("data/structures/1EFX.pdb", None)
    if isinstance(mf_16.get("public_export_file_inventory"), list):
        mf_16["public_export_file_inventory"] = [p for p in mf_16["public_export_file_inventory"] if p != "data/structures/1EFX.pdb"]
    (missing_struct_repo / "manifest.json").write_text(json.dumps(mf_16), encoding="utf-8")
    with pytest.raises(RuntimeError):
        v37.verify_gate30_tos_quarantine_full_inventory(missing_struct_repo)

    # M1: Real repo quarantine reports exact 23 distinct Wave-5 files & 17/17 structures
    inv = v37.verify_gate30_tos_quarantine_full_inventory(ROOT)
    assert inv["all_clean"] is True
    assert inv["declared_manifest_sha256_and_disk_membership_verified"] is True
    assert inv["exact_public_disk_membership_verified"] is True
    assert inv["authorized_pre_wave5_coordinate_files_expected_count"] == 17
    assert inv["authorized_pre_wave5_coordinate_files_verified_count"] == 17
    assert inv["authorized_pre_wave5_coordinate_sha256_verified"] is True
    assert inv["wave5_4class_files_scanned_count"] == 23
    assert inv["wave5_extra_texts_scanned_count"] == 0

    # M3: phi=0.25 uses L1_LIVE_5ARM_WU3 and phi=0.50 uses L1_LIVE_5ARM_WU4
    rec = v37.run_all(ROOT, standalone=True)
    ids_25 = [r["layer_id"] for r in rec["headline_live_eligible_scenarios_strict_no_r3b"]["phi_0p25_central"]]
    ids_50 = [r["layer_id"] for r in rec["headline_live_eligible_scenarios_strict_no_r3b"]["phi_0p50_harsh_stress"]]
    assert ids_25[0] == "L1_LIVE_5ARM_WU3"
    assert ids_50[0] == "L1_LIVE_5ARM_WU4"
    assert rec["gate30_shield_spr_decision_table_self_tests"]["all_passed"] is True


def test_30_iip0043_r04_b1_product_family_to_tier_allowlist_direct_composite_and_cli(
    tmp_path: Path,
) -> None:
    """R04-B1: Enforce canonical product-family-to-qualification-tier allowlist across direct Gate 0V,
    composite API, external QA store resolvers, and CLI (-B and -O -B).
    Allogeneic ISLET1_A4_ARM1B on AUTOLOGOUS_D1B_PROCESS_QUAL with a matching external QA record
    MUST fail closed (HOLD_INAPPLICABLE_QUALIFICATION_TIER_FOR_PRODUCT_FAMILY, exit 2).
    Autologous ISLET1_D1_AUTO_* on BANK_QUALIFICATION or LOT_RELEASE_SURROGATE MUST fail closed.
    """
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r04_v38_b1")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r04_comp_b1")
    wc = _load_mod("scripts/wetlab_contract.py", "r04_wc_b1")

    store_p = tmp_path / "r04_b1_qa_store.json"
    pvid_allo = "ISLET1_A4_ARM1B"
    pvid_d1a = "ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN"

    # Write a synthetically matching external QA process-qual record for ALLOGENEIC ISLET1_A4_ARM1B
    bad_allo_proc = v38.build_authenticated_process_qualification_record(
        product_variant_id=pvid_allo,
        process_qual_id="PROCQUAL-MISAPPLIED-ARM1B",
    )
    v38.write_record_to_trusted_qualification_store(store_p, bad_allo_proc, category="process_qualifications")

    # 1. Direct Gate 0V rejects ISLET1_A4_ARM1B on AUTOLOGOUS_D1B_PROCESS_QUAL even with matching QA record
    g0v_allo_auto = v38.build_passing_reference_payload(
        lot_id="LOT-R04-B1-ALLO",
        mcb_id="MCB-ISLET1-A-001",
        product_variant_id=pvid_allo,
        qualification_tier="AUTOLOGOUS_D1B_PROCESS_QUAL",
        process_qualification_ref_sha256=bad_allo_proc["sha256"],
        openislet_root=ROOT,
    )
    res_g0v = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
        g0v_allo_auto, trusted_qualification_store=store_p, openislet_root=ROOT
    )
    assert res_g0v["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_INAPPLICABLE_QUALIFICATION_TIER_FOR_PRODUCT_FAMILY" in res_g0v["holds"]
    assert res_g0v["lot_binding"]["qualification_tier_allowed_for_product_family"] is False

    # 2. Composite release API + CLI (-B and -O -B) rejects with HOLD_COMPOSITE_RELEASE (exit 2)
    leg_allo = comp.build_legacy_complete_stage0_observations(
        lot_id="LOT-R04-B1-ALLO", mcb_id="MCB-ISLET1-A-001", product_variant_id=pvid_allo
    )
    bundle_allo_auto = comp._make_composite_bundle(
        "LOT-R04-B1-ALLO", "MCB-ISLET1-A-001", pvid_allo, leg_allo, g0v_allo_auto
    )
    res_comp = comp.evaluate_composite_clinical_release(
        bundle_allo_auto,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_p,
        openislet_root=ROOT,
    )
    assert res_comp["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert res_comp["legacy_result_summary"]["legacy_evaluator_passed"] is True
    assert res_comp["gate0v_result_summary"]["gate0v_evaluator_passed"] is False
    assert "HOLD_INAPPLICABLE_QUALIFICATION_TIER_FOR_PRODUCT_FAMILY" in res_comp["holds"]

    lot_file = tmp_path / "allo_on_auto_bundle.json"
    lot_file.write_text(json.dumps(bundle_allo_auto), encoding="utf-8")
    for flags in (["-B"], ["-O", "-B"]):
        r_cli = subprocess.run(
            [
                sys.executable,
                *flags,
                str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"),
                "--lot-json",
                str(lot_file),
                "--trusted-qualification-store",
                str(store_p),
            ],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
        )
        assert r_cli.returncode == 2
        cli_doc = json.loads(r_cli.stdout)
        assert cli_doc["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
        assert "HOLD_INAPPLICABLE_QUALIFICATION_TIER_FOR_PRODUCT_FAMILY" in cli_doc["holds"]

    # 3. Autologous D1b submitted on BANK_QUALIFICATION or LOT_RELEASE_SURROGATE MUST fail closed!
    for bad_tier in ("BANK_QUALIFICATION", "LOT_RELEASE_SURROGATE"):
        g0v_d1b_bad = v38.build_passing_reference_payload(
            lot_id=f"LOT-D1B-{bad_tier}",
            mcb_id="MCB-D1B-001",
            product_variant_id=pvid_d1a,
            qualification_tier=bad_tier,
            openislet_root=ROOT,
        )
        r_d1b_bad = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
            g0v_d1b_bad, trusted_qualification_store=store_p, openislet_root=ROOT
        )
        assert r_d1b_bad["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
        assert "HOLD_INAPPLICABLE_QUALIFICATION_TIER_FOR_PRODUCT_FAMILY" in r_d1b_bad["holds"]

    # 4. Positive control: Autologous D1b on its canonical AUTOLOGOUS_D1B_PROCESS_QUAL tier PASSES Gate 0V!
    good_d1b_proc = v38.build_authenticated_process_qualification_record(
        product_variant_id=pvid_d1a,
        process_qual_id="PROCQUAL-D1B-L1A-VALID",
    )
    v38.write_record_to_trusted_qualification_store(store_p, good_d1b_proc, category="process_qualifications")
    g0v_d1b_ok = v38.build_passing_reference_payload(
        lot_id="LOT-D1B-OK",
        mcb_id="MCB-D1B-001",
        product_variant_id=pvid_d1a,
        qualification_tier="AUTOLOGOUS_D1B_PROCESS_QUAL",
        process_qualification_ref_sha256=good_d1b_proc["sha256"],
        openislet_root=ROOT,
    )
    r_d1b_ok = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
        g0v_d1b_ok, trusted_qualification_store=store_p, openislet_root=ROOT
    )
    assert r_d1b_ok["verdict"] == "PASS_WHOLEGRAFT_AUTOLOGOUS_PROCESS_QUAL"


def test_31_iip0043_r04_b2_mandatory_bank_genotype_stratum_binding_record_archive_and_lot(
    tmp_path: Path,
) -> None:
    """R04-B2: Replicate the exact Round-03 counterexample (external QA bank record omitting
    antiviral_genotype_stratum + archived WT bank bundle used for protective-LOF current lot)
    and prove strict fail-closed HOLD in BOTH direct Gate 0V and composite release (-B and -O -B)."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r04_v38_b2")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r04_comp_b2")
    wc = _load_mod("scripts/wetlab_contract.py", "r04_wc_b2")

    pvid = "ISLET1_A4_ARM1B"
    mcb_id = "MCB-ISLET1-A-R04B2"
    bank_lot = "BANK-R04B2-WT"
    clin_lot = "LOT-R04B2-LOF"

    # Build legitimate WT BANK_QUALIFICATION composite bundle and archive it
    leg_bank = comp.build_legacy_complete_stage0_observations(lot_id=bank_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_bank = v38.build_passing_reference_payload(
        lot_id=bank_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="BANK_QUALIFICATION",
        antiviral_genotype_stratum="TYK2_WT__IFIH1_WT_OR_A946T",
        openislet_root=ROOT,
    )
    bank_bundle = comp._make_composite_bundle(bank_lot, mcb_id, pvid, leg_bank, g0v_bank)
    bank_res = comp.evaluate_composite_clinical_release(
        bank_bundle,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert bank_res["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    valid_wt_rec = bank_res["authenticated_bank_qualification_record"]
    assert valid_wt_rec["antiviral_genotype_stratum"] == "TYK2_WT__IFIH1_WT_OR_A946T"

    # Exact Round-03 counterexample: omit antiviral_genotype_stratum from external QA bank record!
    store_p = tmp_path / "r04_b2_store.json"
    nogeno_rec = copy.deepcopy(valid_wt_rec)
    nogeno_rec.pop("antiviral_genotype_stratum", None)
    nogeno_rec["sha256"] = comp.compute_qualification_record_sha256(nogeno_rec)
    v38.write_record_to_trusted_qualification_store(
        store_p, nogeno_rec, category="bank_qualifications", archived_payload=bank_bundle
    )

    # Current surrogate lot declares TYK2_WT__IFIH1_PROTECTIVE_LOF
    leg_clin = comp.build_legacy_complete_stage0_observations(lot_id=clin_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_lof = v38.build_passing_reference_payload(
        lot_id=clin_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=nogeno_rec["sha256"],
        antiviral_genotype_stratum="TYK2_WT__IFIH1_PROTECTIVE_LOF",
        openislet_root=ROOT,
    )
    r_direct = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
        g0v_lof, trusted_qualification_store=store_p, openislet_root=ROOT
    )
    assert r_direct["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_UNVERIFIED_OR_MISMATCHED_BANK_GENOTYPE_STRATUM" in r_direct["holds"]

    lof_bundle = comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_lof)
    r_comp = comp.evaluate_composite_clinical_release(
        lof_bundle,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_p,
        openislet_root=ROOT,
    )
    assert r_comp["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert "HOLD_UNVERIFIED_OR_MISMATCHED_BANK_GENOTYPE_STRATUM" in r_comp["holds"]

    lof_file = tmp_path / "r04_b2_lof_bundle.json"
    lof_file.write_text(json.dumps(lof_bundle), encoding="utf-8")
    for flags in (["-B"], ["-O", "-B"]):
        r_cli = subprocess.run(
            [
                sys.executable,
                *flags,
                str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"),
                "--lot-json",
                str(lof_file),
                "--trusted-qualification-store",
                str(store_p),
            ],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
        )
        assert r_cli.returncode == 2
        assert "HOLD_UNVERIFIED_OR_MISMATCHED_BANK_GENOTYPE_STRATUM" in json.loads(r_cli.stdout)["holds"]

    # Also prove bank record declaring LOF contradicting archived WT payload fails closed!
    contra_rec = copy.deepcopy(valid_wt_rec)
    contra_rec["antiviral_genotype_stratum"] = "TYK2_WT__IFIH1_PROTECTIVE_LOF"
    contra_rec["sha256"] = comp.compute_qualification_record_sha256(contra_rec)
    v38.write_record_to_trusted_qualification_store(
        store_p, contra_rec, category="bank_qualifications", archived_payload=bank_bundle
    )
    g0v_lof_c = v38.build_passing_reference_payload(
        lot_id=clin_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=contra_rec["sha256"],
        antiviral_genotype_stratum="TYK2_WT__IFIH1_PROTECTIVE_LOF",
        openislet_root=ROOT,
    )
    r_contra = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_lof_c),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_p,
        openislet_root=ROOT,
    )
    assert r_contra["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert "HOLD_UNVERIFIED_OR_MISMATCHED_BANK_GENOTYPE_STRATUM" in r_contra["holds"]

    # Positive control: consistent WT across bank record, archived bundle, and current surrogate lot PASSES!
    v38.write_record_to_trusted_qualification_store(
        store_p, valid_wt_rec, category="bank_qualifications", archived_payload=bank_bundle
    )
    g0v_wt_ok = v38.build_passing_reference_payload(
        lot_id="LOT-R04B2-WT-OK",
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=valid_wt_rec["sha256"],
        antiviral_genotype_stratum="TYK2_WT__IFIH1_WT_OR_A946T",
        openislet_root=ROOT,
    )
    leg_wt_ok = comp.build_legacy_complete_stage0_observations(
        lot_id="LOT-R04B2-WT-OK", mcb_id=mcb_id, product_variant_id=pvid
    )
    r_ok = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle("LOT-R04B2-WT-OK", mcb_id, pvid, leg_wt_ok, g0v_wt_ok),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_p,
        openislet_root=ROOT,
    )
    assert r_ok["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE"


def test_32_iip0043_r04_b3_extra_lineage_key_rejection_and_hard_stop_under_control_hold() -> None:
    """R04-B3: Extra non-canonical lineage keys in required stress regimes or pathogen tables NEVER get
    silently discarded (HOLD if clean; FAIL_HARD_STOP if adverse), and conclusive kill failure under a
    poorly surviving vehicle control ALWAYS preserves FAIL_HARD_STOP in both direct and composite paths."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r04_v38_b3")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r04_comp_b3")
    wc = _load_mod("scripts/wetlab_contract.py", "r04_wc_b3")

    pvid = "ISLET1_A4_ARM1B"
    mcb_id = "MCB-ISLET1-A-R04B3"
    lot_id = "BANK-R04B3-001"
    leg = comp.build_legacy_complete_stage0_observations(lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid)

    # 1. Extra non-canonical lineage key in required stress regime with CLEAN counts -> HOLD!
    g0v_extra_clean = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, openislet_root=ROOT
    )
    g0v_extra_clean["gate0v_kill_stress_ap1903"]["hypoxia_1pct_plus_cytokines"]["noncanonical_ductal"] = copy.deepcopy(
        g0v_extra_clean["gate0v_kill_stress_ap1903"]["hypoxia_1pct_plus_cytokines"]["beta"]
    )
    v38._seal(g0v_extra_clean)
    r_ec = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_extra_clean, openislet_root=ROOT)
    assert r_ec["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("HOLD_UNRECOGNIZED_LINEAGE_KEY" in h for h in r_ec["holds"])

    # 2. Extra non-canonical lineage key in required stress regime with ADVERSE raw counts -> FAIL_HARD_STOP!
    g0v_extra_adv = copy.deepcopy(g0v_extra_clean)
    g0v_extra_adv["gate0v_kill_stress_ap1903"]["hypoxia_1pct_plus_cytokines"]["noncanonical_ductal"]["ap1903_24h_viable_survivors_k"] = 7000
    v38.reconcile_fixture_per_unit_counts(g0v_extra_adv)
    v38._seal(g0v_extra_adv)
    r_ea = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_extra_adv, openislet_root=ROOT)
    assert r_ea["verdict"] == "FAIL_HARD_STOP"
    assert any("NONCANONICAL_DUCTAL" in s for s in r_ea["hard_stops"])

    c_ea = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle(lot_id, mcb_id, pvid, leg, g0v_extra_adv),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert c_ea["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE"

    # 3. Zero-killing arm paired with low vehicle survival (veh_24h_viable_n=50, ap1903_24h_viable_survivors_k=10000) -> FAIL_HARD_STOP!
    g0v_zk_lowveh = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, openislet_root=ROOT
    )
    g0v_zk_lowveh["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["alpha"]["veh_24h_viable_n"] = 50
    g0v_zk_lowveh["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["alpha"]["ap1903_24h_viable_survivors_k"] = 10000
    v38.reconcile_fixture_per_unit_counts(g0v_zk_lowveh)
    v38._seal(g0v_zk_lowveh)
    r_zk = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_zk_lowveh, openislet_root=ROOT)
    assert r_zk["verdict"] == "FAIL_HARD_STOP"
    assert any("AP1903_24H_KILL_BELOW_99P9PCT_ER_STRESS_TG_OR_TM_ALPHA" in s for s in r_zk["hard_stops"])
    assert any("24H_VEHICLE_SURVIVAL_L975_BELOW_0P10_ER_STRESS_TG_OR_TM_ALPHA" in h for h in r_zk["holds"])

    c_zk = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle(lot_id, mcb_id, pvid, leg, g0v_zk_lowveh),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert c_zk["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE"

    # 4. Same check at 72 h: low 72-h vehicle survival + zero 72-h killing -> FAIL_HARD_STOP!
    g0v_zk72 = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, openislet_root=ROOT
    )
    g0v_zk72["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["delta"]["veh_72h_viable_n"] = 40
    g0v_zk72["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["delta"]["ap1903_72h_viable_survivors_k"] = 100000
    v38.reconcile_fixture_per_unit_counts(g0v_zk72)
    v38._seal(g0v_zk72)
    r_zk72 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_zk72, openislet_root=ROOT)
    assert r_zk72["verdict"] == "FAIL_HARD_STOP"
    assert any("AP1903_72H_PK_KILL_BELOW_4LOG10_ER_STRESS_TG_OR_TM_DELTA" in s for s in r_zk72["hard_stops"])


def test_33_iip0043_r04_b4_cd55_per_strain_per_lineage_attributable_addendum() -> None:
    """R04-B4: CD55 addendum MUST require separate attributable strain_results blocks for BOTH
    echovirus_7 and echovirus_11 across ALL 5 graft lineages with individual exact-Decimal U <= 5e-4,
    rejecting legacy aggregate-only blocks and missing strains fail-closed."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r04_v38_b4")
    pv_cfh = "ISLET1_Y_FULLSTACK_V2_CD55_CFH_COMPARATOR"

    # 1. Passing reference CD55 payload verifies 2 strains x 5 lineages = 10 attributable bounds
    p_ok = v38.build_passing_reference_payload(
        product_variant_id=pv_cfh,
        ectopic_receptors=["CD55_FULL_LENGTH"],
        include_cd55_addendum=True,
        openislet_root=ROOT,
    )
    r_ok = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_ok, openislet_root=ROOT)
    assert r_ok["verdict"] == "PASS_WHOLEGRAFT_BANK_QUALIFICATION"
    sr = r_ok["cd55_addendum_results"]["strain_results"]
    assert set(sr.keys()) == {"echovirus_7", "echovirus_11"}
    for sid in ("echovirus_7", "echovirus_11"):
        assert sr[sid]["passed"] is True
        assert set(sr[sid]["lineage_results"].keys()) == set(v38.GRAFT_LINEAGES)
        for lin in v38.GRAFT_LINEAGES:
            assert sr[sid]["lineage_results"][lin]["passed"] is True
            assert sr[sid]["lineage_results"][lin]["u_cd55_upper_80d"] is not None

    # 2. Legacy aggregate-only block (no per-strain strain_results) -> HOLD!
    p_agg = copy.deepcopy(p_ok)
    p_agg["cd55_tropic_echovirus_addendum"] = {
        "echovirus_strain_panel": ["echovirus_7", "echovirus_11"],
        "echovirus_titer_72h_log10_pfu_u95": "1.35",
        "echovirus_day14_log10_reduction_l95": "3.80",
        "echovirus_day28_supernatant_pfu_ml": "0",
        "echovirus_day28_assay_volume_ml": "2.0",
        "echovirus_day28_lod_pfu_ml": "0.5",
        "echovirus_persistence_confirmed_k": 0,
        "echovirus_cells_screened_per_lineage_min_n": 16000,
        "protocol_evidence_sha256": v38._valid_digest("legacy_agg_only"),
    }
    r_agg = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_agg), openislet_root=ROOT)
    assert r_agg["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_GATE0V_CD55_MISSING_PER_STRAIN_RESULTS_AGGREGATE_ONLY_REJECTED" in r_agg["holds"]

    # 3. Missing echovirus_11 strain block -> HOLD!
    p_no11 = copy.deepcopy(p_ok)
    del p_no11["cd55_tropic_echovirus_addendum"]["strain_results"]["echovirus_11"]
    r_no11 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_no11), openislet_root=ROOT)
    assert r_no11["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_GATE0V_CD55_MISSING_STRAIN_BLOCK_ECHOVIRUS_11" in r_no11["holds"]

    # 4. Single lineage underpowered in echovirus_11 -> HOLD!
    p_low = copy.deepcopy(p_ok)
    p_low["cd55_tropic_echovirus_addendum"]["strain_results"]["echovirus_11"]["day28_persistence_by_lineage"]["pericyte"]["cells_screened_n"] = 500
    r_low = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_low), openislet_root=ROOT)
    assert r_low["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_GATE0V_CD55_UNDERPOWERED_ECHOVIRUS_DENOMINATOR_ECHOVIRUS_11_PERICYTE" in r_low["holds"]

    # 5. Confirmed persistence k=1 on echovirus_11 pericyte -> FAIL_HARD_STOP!
    p_k1 = copy.deepcopy(p_ok)
    p_k1["cd55_tropic_echovirus_addendum"]["strain_results"]["echovirus_11"]["day28_persistence_by_lineage"]["pericyte"]["confirmed_k"] = 1
    r_k1 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_k1), openislet_root=ROOT)
    assert r_k1["verdict"] == "FAIL_HARD_STOP"
    assert "FAIL_HARD_STOP_CD55_ECHOVIRUS_PERSISTENCE_DETECTED_ECHOVIRUS_11_PERICYTE_K_1" in r_k1["hard_stops"]


def test_34_iip0043_r04_b5_nw08_default_pressure_baseline_quantile_and_m1_m2_m3() -> None:
    """R04-B5 + M1-M3: Unconditional native baseline verification on default bed pressure (rejecting
    stale 25.0 mmHg baseline on R1_390_stress), strict conservative one-sided confidence quantile
    enforcement (z >= 1.6448536269514722), scoped M1 clean-lot fields, and M2/M3 protocol clarity."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r04_v38_b5m")

    # 1. R04-B5: Stale 25.0 mmHg baseline at DEFAULT bed pressure on R1_390_stress -> raises ValueError!
    with pytest.raises(ValueError, match="inconsistent with native 3D FVM baseline"):
        v38.dispatch_and_solve_nw08_measured_ocr(
            "R1_390_stress",
            1.44804,
            0.0,
            openislet_root=ROOT,
            baseline_min_face_mmhg=25.0,
        )

    # 2. R04-B5: Default bed pressure without stale baseline computes native ~15.261956 and FAILS < 15.0 mmHg!
    d_fail = v38.dispatch_and_solve_nw08_measured_ocr("R1_390_stress", 1.44804, 0.0, openislet_root=ROOT)
    assert d_fail["p_bed_override_applied"] is False
    assert d_fail["trigger_dispatched"] is True
    assert d_fail["solver_executed"] is True
    assert abs(d_fail["baseline_min_face_unrounded_mmhg"] - 15.261956) < 0.001
    assert d_fail["face_min_mmhg_unrounded"] < 15.0
    assert d_fail["adjudicated_verdict"] == "FAIL"

    # 3. R04-B5: Negative, zero, and sub-95% z quantiles rejected fail-closed in BOTH trigger & dispatch!
    for bad_z in (-1.6448536269514729, 0.0, 1.6448, 1.6448536269514722):
        with pytest.raises(ValueError, match="conservative one-sided"):
            v38.evaluate_nw08_measured_ocr_trigger(
                "R1_390_stress",
                1.44804,
                0.15,
                baseline_min_face_mmhg=15.261956,
                baseline_vasc_ocr_mult=1.2067,
                p_bed_mmhg=35.0,
                z_one_sided_95=bad_z,
            )
        with pytest.raises(ValueError, match="conservative one-sided"):
            v38.dispatch_and_solve_nw08_measured_ocr(
                "R1_390_stress",
                1.44804,
                0.15,
                openislet_root=ROOT,
                z_one_sided_95=bad_z,
            )

    # 4. R04-M1: Scoped primary machine-readable clean-lot fields & explicit deprecated legacy aliases
    oq = v38.quantify_oq016_and_tail_risk_reduction(ROOT)
    row_5e4 = next(r for r in oq["twostage_fpr_clean_lot_pass_probability_audit"] if r["stage1_flow_fpr"] == 5e-4)
    assert row_5e4["modeled_two_stage_screening_control_15panel_pass_pct"] == 97.6508
    assert row_5e4["modeled_two_stage_screening_control_15panel_pass_pct_at_u95_0p10pct"] == 3.0034
    assert "Modeled two-stage screening/control clean-lot pass probability" in row_5e4["modeled_two_stage_screening_control_scope"]
    assert row_5e4["deprecated_legacy_field_aliases"]["status"].startswith("DEPRECATED_BACKWARD_COMPAT_ALIASES")

    # 5. R04-M2 & M3: Companion protocol accurately distinguishes Playbook §4.1.20 body vs refreshed footer and cites 23 strict files + 4 blocks
    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8" in proto_txt
    assert "a7c7a27c7d6e28f22d0c131d61debcc627387c0720d0e75aa7d13a352041324c" in proto_txt
    assert "`23` distinct strict Wave-5 files plus `4` named decision-tree blocks" in proto_txt


def test_35_iip0041_r05_b1_b2_cmc_reconciliation_order_invariance_and_gate28a_lot_bank_hierarchy() -> None:
    """IIP-0041 R05 B1 & B2: Pooled-course reconciliation, order-independent explicit split-lot outcomes,
    orphan rescue rejection, separated projected vs measured readiness, conflicting lot->MCB/WCB rejection
    BEFORE DEFF/n_eff, mandatory lot_to_mcb_manifest, and cohort-bound attestations."""
    v36 = _load_v36_r04("openislet_v36_r05_b1b2")

    with pytest.raises(ValueError):
        v36.evaluate_cmc_attempted_lot_readiness([
            {"lot_id": "LP-1", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_PRIMARY", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
             "pooled_course_id": "PC-1", "pooled_lot_count": 2, "primary_lot_id": "LP-1", "pooled_course_lot_ids": ["LP-1", "LP-2"]},
        ])
    with pytest.raises(ValueError):
        v36.evaluate_cmc_attempted_lot_readiness([
            {"lot_id": "LP-1", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_PRIMARY", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
             "course_id": "PC-2", "primary_lot_id": "LP-1", "course_lot_ids": ["LP-1", "LP-2"]},
            {"lot_id": "LP-2", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_CONSTITUENT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
             "course_id": "PC-2", "primary_lot_id": "LP-2", "course_lot_ids": ["LP-1", "LP-2"]},
        ])

    with pytest.raises(ValueError):
        v36.evaluate_cmc_attempted_lot_readiness([
            {"lot_id": "SP-POS", "mcb_id": "M1", "lot_type": "SPLIT_LOT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 2, "infused_doses_n": 2, "c2b_responder_doses_n": 1, "recipient_ids": ["R1", "R2"]},
        ])
    with pytest.raises(ValueError):
        v36.evaluate_cmc_attempted_lot_readiness([
            {"lot_id": "ORPH-1", "mcb_id": "M1", "lot_type": "RESCUE_REPEAT_LOT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"RG": 1},
             "rescued_recipient_id": "RG", "rescued_primary_lot_id": "MISSING-INIT"},
        ])

    sp_fwd = {"lot_id": "SP-INV", "mcb_id": "M1", "lot_type": "SPLIT_LOT", "disposition": "RELEASED_INFUSED",
              "planned_doses_n": 2, "infused_doses_n": 2, "recipient_ids": ["RA", "RB"], "recipient_outcomes": {"RA": 1, "RB": 0}}
    sp_rev = {"lot_id": "SP-INV", "mcb_id": "M1", "lot_type": "SPLIT_LOT", "disposition": "RELEASED_INFUSED",
              "planned_doses_n": 2, "infused_doses_n": 2, "recipient_ids": ["RB", "RA"], "recipient_outcomes": {"RB": 0, "RA": 1}}
    resc_b = {"lot_id": "RESC-B", "mcb_id": "M1", "lot_type": "RESCUE_REPEAT_LOT", "disposition": "RELEASED_INFUSED",
              "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"RB": 1},
              "rescued_recipient_id": "RB", "rescued_primary_lot_id": "SP-INV"}
    r1 = v36.evaluate_cmc_attempted_lot_readiness([sp_fwd, resc_b])
    r2 = v36.evaluate_cmc_attempted_lot_readiness([sp_rev, resc_b])
    r3 = v36.evaluate_cmc_attempted_lot_readiness([resc_b, sp_rev])
    assert r1 == r2 == r3
    assert r1["clinical_primary_responders_n"] == 1
    assert abs(r1["measured_weighted_cmc_readiness"] - 0.25) < 1e-9
    assert abs(r1["projected_cmc_attempted_lot_readiness"] - 0.44) < 1e-9

    conflicting_30 = [
        {"recipient_id": f"CM-{i:02d}", "lot_id": f"LOT-{(i - 1) // 5 + 1}", "mcb_id": f"MCB-{(i - 1) % 3 + 1}",
         "followup_months": 12.0, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for i in range(1, 31)
    ]
    r_conf = v36.evaluate_gate28a_h1_promotion(
        v36.build_valid_gate28a_cohort_payload(
            conflicting_30, cohort_id="COHORT-CONF-30", lot_to_mcb_manifest={f"LOT-{j}": "MCB-1" for j in range(1, 7)}
        )
    )
    assert r_conf["promotion_authorized"] is False
    assert r_conf["status"] == "HOLD_H1_AT_88PCT"
    assert r_conf["lot_bank_hierarchy_valid"] is False
    assert r_conf["deff"] is None and r_conf["n_eff"] is None

    good_30 = [
        {"recipient_id": f"G-{i:02d}", "lot_id": f"LOT-{(i - 1) // 5 + 1}", "mcb_id": f"MCB-{(i - 1) // 10 + 1}",
         "followup_months": 12.0, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for i in range(1, 31)
    ]
    bare = {
        "cohort_id": "COHORT-BARE", **v36.GATE_28A_COMPATIBILITY_TARGET, "includes_reichman": False,
        "primary_peer_reviewed_full_text_verified": True, "parallel_cmc_readiness_ledger_disclosed": True,
        "lot_to_mcb_manifest": {f"LOT-{j}": f"MCB-{(j - 1) // 2 + 1}" for j in range(1, 7)}, "recipients": good_30,
    }
    assert v36.evaluate_gate28a_h1_promotion(bare)["promotion_authorized"] is False


def test_36_iip0041_r05_b3_b4_b5_m1_to_m3_head_to_head_3state_incumbent_and_context_free_mfi(tmp_path: Path) -> None:
    """IIP-0041 R05 B3 (head-to-head panel + candidate reconciliation), B4 (3-state incumbent adjudication:
    straddling [9%, 11%] -> HOLD_INCUMBENT_COMPARATOR_UNRESOLVED), B5 (exact Fraction Day-90 MFI 74.999/100
    rejected identically under prec=4 and prec=28), and M1-M3 documentation/contract attributions."""
    import decimal as _dec

    v36 = _load_v36_r04("openislet_v36_r05_b345")
    store_p = tmp_path / "r05_store.json"
    p_ok, _ = v36.build_valid_gate28b_reference_bundle(store_path=store_p, l2v3_broken=True)
    assert v36.evaluate_ciita_locus2_arbitration(p_ok, trusted_qualification_store=store_p)["status"] == "PASS_FULL_GY025_AND_GATE28B_PROMOTE"

    p_run = copy.deepcopy(p_ok); p_run["paired_assay_run_id"] = "PAIRED-UNMATCHED-999"
    assert v36.evaluate_ciita_locus2_arbitration(p_run, trusted_qualification_store=store_p)["full_promotion_authorized"] is False

    p_cand = copy.deepcopy(p_ok); p_cand["copy1_monoallelic"]["intact_serum_cd16_adcc_u95_pct"] = 3.9
    assert v36.evaluate_ciita_locus2_arbitration(p_cand, trusted_qualification_store=store_p)["full_promotion_authorized"] is False

    p_strad, _ = v36.build_valid_gate28b_reference_bundle(
        store_path=store_p, incumbent_state="INCUMBENT_UNRESOLVED_STRADDLING_CAP", paired_assay_run_id="PAIRED-STRAD-R05"
    )
    r_strad = v36.evaluate_ciita_locus2_arbitration(p_strad, trusted_qualification_store=store_p)
    assert r_strad["status"] == "HOLD_INCUMBENT_COMPARATOR_UNRESOLVED"
    assert r_strad["full_promotion_authorized"] is False
    assert r_strad["lead_promotion_authorized"] is False
    assert r_strad["incumbent_retained"] is False
    assert r_strad["incumbent_adjudication_state"] == "INCUMBENT_UNRESOLVED_STRADDLING_CAP"

    p_low = copy.deepcopy(p_ok)
    p_low["copy1_monoallelic"]["t0_mfi"] = _dec.Decimal("100")
    p_low["copy1_monoallelic"]["day90_mfi"] = _dec.Decimal("74.999")
    p_low["copy1_monoallelic"].pop("day90_mfi_retention_pct_vs_t0", None)
    orig_prec = _dec.getcontext().prec
    try:
        _dec.getcontext().prec = 4
        r_p4 = v36.evaluate_ciita_locus2_arbitration(p_low, trusted_qualification_store=store_p)
        _dec.getcontext().prec = 28
        r_p28 = v36.evaluate_ciita_locus2_arbitration(p_low, trusted_qualification_store=store_p)
    finally:
        _dec.getcontext().prec = orig_prec
    assert r_p4["status"] == r_p28["status"] == "FAIL_OR_PENDING"
    assert r_p4["full_promotion_authorized"] is False and r_p28["full_promotion_authorized"] is False

    sc_txt = (ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc_txt = (ROOT / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    assert "operationalizes" in sc_txt and "operationalizes" in doc_txt
    assert "external store provenance" in sc_txt.lower() and "external store provenance" in doc_txt.lower()
    assert "governs catalase" in sc_txt.lower() and "governs catalase" in doc_txt.lower()


def test_37_iip0042_r05_b1_to_b5_and_m1_to_m3_final_closure(tmp_path: Path) -> None:
    """IIP-0042 Round-05 Final Closure: B1 per-artifact manifest SHA-256 & exact public disk membership,
    B2 + M1 paired matched-IgG GSIS & CD64t displacement enforcement + within-lot crossed panel policy,
    B3 + B4 + M2 mirrored 30/30 SHIELD-SPR (HLA-DQ eligibility, GY-018 deff==1.0, SEC-MALS >=95%, optional 1JK8,
    two-sided CI validation, >1e300 float ValueError, df=21 boundary), and B5 + M3 CEG locators & PETITE-T1D."""
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r05_closure")

    inv = v37.verify_gate30_tos_quarantine_full_inventory(ROOT)
    assert inv["all_clean"] is True
    assert inv["declared_manifest_sha256_and_disk_membership_verified"] is True
    assert inv["exact_public_disk_membership_verified"] is True
    assert inv["manifest_sha256_digests_verified_count"] == inv["public_manifest_files_scanned"]
    assert "external release verification" in inv["inventory_trust_boundary_note"].lower()

    tamper_sha = tmp_path / "tamper_readme_sha"
    tamper_sha.mkdir()
    mf_t = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    if "public_export_file_inventory" in mf_t:
        # In sealed public-bundle mode, materialize a valid regular-file public bundle (incl. marker)
        # so Gate 30 passes the marker guard and reaches the intended SHA-256 digest mismatch check.
        pub_inv = mf_t["public_export_file_inventory"]
        pub_files = pub_inv.get("files", []) if isinstance(pub_inv, dict) else list(pub_inv)
        for rel in pub_files:
            src_f = ROOT / rel
            dst_f = tamper_sha / rel
            dst_f.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src_f, dst_f)
        marker_src = ROOT / ".openislet_public_bundle"
        if marker_src.is_file():
            shutil.copy2(marker_src, tamper_sha / ".openislet_public_bundle")
        # Separate negative check: omitting the public marker fails closed on invalid-public-marker
        tamper_marker = tmp_path / "tamper_missing_marker"
        shutil.copytree(tamper_sha, tamper_marker)
        (tamper_marker / ".openislet_public_bundle").unlink()
        (tamper_marker / "manifest.json").write_text(json.dumps(mf_t), encoding="utf-8")
        with pytest.raises(RuntimeError, match="invalid-public-marker"):
            v37.verify_gate30_tos_quarantine_full_inventory(tamper_marker)
    else:
        for child in ROOT.iterdir():
            if child.name in (".git", "manifest.json", ".openislet_public_bundle"):
                continue
            (tamper_sha / child.name).symlink_to(child)
    mf_t["artifacts"]["README.md"]["sha256"] = "0" * 64
    (tamper_sha / "manifest.json").write_text(json.dumps(mf_t), encoding="utf-8")
    with pytest.raises(RuntimeError, match="SHA-256/bytes mismatch"):
        v37.verify_gate30_tos_quarantine_full_inventory(tamper_sha)

    st_x = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert st_x["all_passed"] is True and st_x["total_cases"] == 74
    ctrl = v37.build_valid_xreact_controls()

    lot_igg_gsis0 = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_igg_gsis0["observations"]:
        if "gsis_si" in rec.get("matched_rabbit_igg", {}):
            rec["matched_rabbit_igg"]["gsis_si"] = 0.0
    r_gsis0 = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_igg_gsis0]})
    assert r_gsis0["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    lot_igg_disp100 = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_igg_disp100["observations"]:
        if "cd64t_displacement_pct" in rec.get("matched_rabbit_igg", {}):
            rec["matched_rabbit_igg"]["cd64t_displacement_pct"] = 100.0
    r_disp100 = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_igg_disp100]})
    assert r_disp100["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    st_s = v37.run_gate30_shield_spr_decision_table_self_tests()
    assert st_s["all_passed"] is True and st_s["total_cases"] == 104
    assert st_s["cases"]["optional_1jk8_omitted_passes"] == "PASS"
    assert st_s["cases"]["monomer_1pct_with_qc_passed_true_rejected_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_s["cases"]["nonqualifying_donor_hla_dq6_rejected_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_s["cases"]["gy018_clustered_deff_gt_1_rejected_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_s["cases"]["overstated_u95_99pct_on_0_of_60_rejected_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert st_s["cases"]["df21_22donor_student_t_nonauthorizing_and_clopper_pearson_verified"] is True

    ceg = json.loads((ROOT / "data" / "extracted" / "context_evidence_graph_v1.json").read_text(encoding="utf-8"))
    o39 = ceg["outcomes"]["PMID:39137044:O1"]
    l39 = next(e for e in ceg["edges"] if e.get("edge_id") == "PMID:39137044:L1")
    o41p = ceg["outcomes"]["PMID:41196293:O1"]
    assert o39.get("quote_sha256") is None
    assert o39["source_pin"]["source_type"] == "fulltext_results_and_fig1"
    assert o39["source_pin"]["pmcid"] == "PMC11405034"
    assert "no diagnosed stage 3 t1d" in json.dumps(o39).lower()
    assert "no diagnosed stage 3 t1d" in json.dumps(l39).lower()
    assert "diabetes-free" not in json.dumps(o39).lower()
    assert "diabetes-free" not in json.dumps(l39).lower()
    assert "diabetes-free" not in json.dumps(o41p).lower()
    o41 = ceg["outcomes"]["PMID:41026533:O2"]
    assert "nct_id" not in o41["source_pin"]
    assert o41["source_pin"]["pmcid"] == "PMC12646666"
    o_pet = ceg["outcomes"]["PMID:41196293:O1"]
    assert "4 total SAEs" in o_pet["endpoint_name"] and "2/23 participants" in o_pet["endpoint_name"]


def test_38_iip0043_r05_b1_mandatory_archived_bank_payload_both_store_layouts(
    tmp_path: Path,
) -> None:
    """R05-B1: LOT_RELEASE_SURROGATE & composite clinical release MANDATE a valid verified
    JSON-object archived BANK_QUALIFICATION payload in BOTH external store layouts (embedded
    dict registry JSON AND file-backed directory store). Absent (None/missing) and non-object
    (list/str/int/null) archived payloads MUST fail closed with
    HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD, archived_bank_payload_verified=False,
    and composite CLI exit code 2."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r05_v38_b1")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r05_comp_b1")
    wc = _load_mod("scripts/wetlab_contract.py", "r05_wc_b1")

    pvid = "ISLET1_A4_ARM1B"
    mcb_id = "MCB-ISLET1-A-R05B1"
    bank_lot = "BANK-R05B1-001"
    clin_lot = "LOT-R05B1-CLIN-001"

    leg_bank = comp.build_legacy_complete_stage0_observations(lot_id=bank_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_bank = v38.build_passing_reference_payload(
        lot_id=bank_lot, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT
    )
    bank_bundle = comp._make_composite_bundle(bank_lot, mcb_id, pvid, leg_bank, g0v_bank)
    bank_res = comp.evaluate_composite_clinical_release(
        bank_bundle,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert bank_res["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    bank_rec = bank_res["authenticated_bank_qualification_record"]
    assert bank_rec is not None

    leg_clin = comp.build_legacy_complete_stage0_observations(lot_id=clin_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_clin = v38.build_passing_reference_payload(
        lot_id=clin_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=bank_rec["sha256"],
        openislet_root=ROOT,
    )
    clin_bundle = comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_clin)
    clin_file = tmp_path / "clin_bundle_r05.json"
    clin_file.write_text(json.dumps(clin_bundle), encoding="utf-8")

    reg_ok = tmp_path / "store_ok.json"
    dir_ok = tmp_path / "store_ok_dir"
    v38.write_record_to_trusted_qualification_store(reg_ok, bank_rec, category="bank_qualifications", archived_payload=bank_bundle)
    v38.write_record_to_trusted_qualification_store(dir_ok, bank_rec, category="bank_qualifications", archived_payload=bank_bundle)
    for st in (reg_ok, dir_ok):
        r_g0v = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_clin, trusted_qualification_store=st, openislet_root=ROOT)
        assert r_g0v["verdict"] == "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE"
        assert r_g0v["lot_binding"]["prior_qualification_authentication"]["archived_bank_payload_verified"] is True
        r_comp, rc_comp = comp.evaluate_composite_lot_file(
            clin_file,
            legacy_evaluator=wc.evaluate_stage0_decision_tree,
            gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
            trusted_qualification_store=st,
            openislet_root=ROOT,
        )
        assert rc_comp == 0
        assert r_comp["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE"
        assert r_comp["prior_qualification_authentication"]["archived_bank_payload_verified"] is True

    reg_abs = tmp_path / "store_absent.json"
    dir_abs = tmp_path / "store_absent_dir"
    v38.write_record_to_trusted_qualification_store(reg_abs, bank_rec, category="bank_qualifications", archived_payload=None)
    v38.write_record_to_trusted_qualification_store(dir_abs, bank_rec, category="bank_qualifications", archived_payload=None)
    for st in (reg_abs, dir_abs):
        r_g0v = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_clin, trusted_qualification_store=st, openislet_root=ROOT)
        assert r_g0v["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
        assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in r_g0v["holds"]
        assert r_g0v["lot_binding"]["prior_qualification_authentication"]["archived_bank_payload_verified"] is False
        for flags in (["-B"], ["-O", "-B"]):
            r_cli = subprocess.run(
                [
                    sys.executable,
                    *flags,
                    str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"),
                    "--lot-json",
                    str(clin_file),
                    "--trusted-qualification-store",
                    str(st),
                ],
                cwd=str(ROOT),
                env=_clean_env(),
                capture_output=True,
                text=True,
            )
            assert r_cli.returncode == 2
            doc = json.loads(r_cli.stdout)
            assert doc["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
            assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in doc["holds"]
            assert doc["prior_qualification_authentication"]["archived_bank_payload_verified"] is False

    for tag, bad_val in (("null", None), ("list", ["not", "an", "object"]), ("str", "invalid"), ("int", 123)):
        reg_bad = tmp_path / f"store_nonobj_{tag}.json"
        reg_bad.write_text(
            json.dumps({
                "schema_version": v38.TRUSTED_STORE_SCHEMA_VERSION,
                "store_authority_id": "OPENISLET_QA_RELEASE_BOARD_V1",
                "bank_qualifications": {bank_rec["sha256"]: bank_rec},
                "process_qualifications": {},
                "archived_payloads": {bank_rec["bank_payload_sha256"]: bad_val},
            }),
            encoding="utf-8",
        )
        dir_bad = tmp_path / f"store_dir_nonobj_{tag}"
        v38.write_record_to_trusted_qualification_store(dir_bad, bank_rec, category="bank_qualifications", archived_payload=None)
        (dir_bad / "archived_payloads").mkdir(parents=True, exist_ok=True)
        (dir_bad / "archived_payloads" / f"{bank_rec['bank_payload_sha256']}.json").write_text(
            json.dumps(bad_val), encoding="utf-8"
        )
        for st in (reg_bad, dir_bad):
            r_g0v = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_clin, trusted_qualification_store=st, openislet_root=ROOT)
            assert r_g0v["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
            assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in r_g0v["holds"]
            assert r_g0v["lot_binding"]["prior_qualification_authentication"]["archived_bank_payload_verified"] is False
            r_c, rc_c = comp.evaluate_composite_lot_file(
                clin_file,
                legacy_evaluator=wc.evaluate_stage0_decision_tree,
                gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
                trusted_qualification_store=st,
                openislet_root=ROOT,
            )
            assert rc_c == 2
            assert r_c["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
            assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in r_c["holds"]
            assert r_c["prior_qualification_authentication"]["archived_bank_payload_verified"] is False


def test_39_iip0043_r05_b2_nw08_immutable_canonical_15mmhg_floor_and_m1_eight_crosslinks_ledger() -> None:
    """R05-B2 + R05-M1: Canonical 15.0 mmHg floor is immutable on passes_15mmhg_floor_unrounded and
    adjudicated_verdict across all NW-08 live dispatches (even at diagnostic floor_mmhg=14.0), and
    all 8 attributed CEG-DELTA V3.3 cross-link edges are verified verbatim in receipt & protocol doc."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r05_v38_b2m1")
    assert v38.CANONICAL_NW08_PO2_FLOOR_MMHG == 15.0

    for route_id, expected_min_lo, expected_min_hi in (
        ("R3P_30", 14.90, 14.91),
        ("R1_350_stress", 14.84, 14.85),
    ):
        d15 = v38.dispatch_and_solve_nw08_measured_ocr(
            route_id, 1.3164, 0.0, openislet_root=ROOT, floor_mmhg=15.0, always_solve_3d=True
        )
        d14_forced = v38.dispatch_and_solve_nw08_measured_ocr(
            route_id, 1.3164, 0.0, openislet_root=ROOT, floor_mmhg=14.0, always_solve_3d=True
        )
        d14_unforced = v38.dispatch_and_solve_nw08_measured_ocr(
            route_id, 1.3164, 0.0, openislet_root=ROOT, floor_mmhg=14.0, always_solve_3d=False
        )
        for res in (d15, d14_forced, d14_unforced):
            assert res["solver_executed"] is True
            assert expected_min_lo < res["face_min_mmhg_unrounded"] < expected_min_hi
            assert res["canonical_floor_mmhg"] == 15.0
            assert res["floor_mmhg"] == 15.0
            assert res["passes_15mmhg_floor_unrounded"] is False
            assert res["adjudicated_verdict"] == "FAIL"
        assert abs(d14_forced["face_min_mmhg_unrounded"] - d15["face_min_mmhg_unrounded"]) < 1e-12
        assert abs(d14_unforced["face_min_mmhg_unrounded"] - d15["face_min_mmhg_unrounded"]) < 1e-12
        assert d15["diagnostic_custom_floor_mmhg"] == 15.0
        assert d15["diagnostic_passes_custom_floor"] is False
        assert d14_forced["diagnostic_custom_floor_mmhg"] == 14.0
        assert d14_forced["diagnostic_passes_custom_floor"] is True
        assert d14_unforced["diagnostic_passes_custom_floor"] is True

    pinned_38 = json.loads((ROOT / "data" / "extracted" / "iip0043_wholegraft_gate0v_and_calibration_v0.8.0.json").read_text(encoding="utf-8"))
    ledger = pinned_38["part_c_protected_invariance_and_ceg_delta_diff"]["ceg_delta_v33_eight_crosslinks_ledger"]
    expected_eids = ["M0085:L4", "M0630:L4", "M0458:L3", "M0184:L4", "M0066:L3", "R1_0287:L4", "R1_0099:L3", "R1_0095:L4"]
    assert ledger["expected_crosslinks_count"] == 8
    assert ledger["verified_crosslinks_count"] == 8
    assert ledger["all_eight_crosslinks_verified"] is True
    assert [r["edge_id"] for r in ledger["edges"]] == expected_eids
    for row in ledger["edges"]:
        assert row["exists_verbatim_in_ceg_v1"] is True
        assert row["prior_edges_verified_in_ceg_v1"] is True
        assert row["reciprocal_cited_by_edge_ids_verified"] is True
        assert row["primary_certification_eligible"] is False

    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in proto_txt
    assert "CANONICAL_NW08_PO2_FLOOR_MMHG = 15.0" in proto_txt
    for eid in expected_eids:
        assert eid in proto_txt


def test_40_iip0041_r06_final_closure_cmc_collision_trusted_clinical_store_ancestry_and_decimal_traps(
    tmp_path: Path,
) -> None:
    """IIP-0041 R06 Final Closure:
    - B1: Typed course identity rejects lot_id == course_id collision in all orders; reordered equivalent
          pooled_course_lot_ids vs course_lot_ids sets succeed cleanly (duplicates rejected).
    - B2: Independent external trusted_clinical_store (JSON + directory) required for Gate 28-A promotion;
          full canonical cohort digest binds compatibility/overlap/ICC/manifests/CMC hash/recipients;
          raw PARALLEL_CMC_READINESS_LEDGER bytes verified & reconciled against clinical recipients.
    - B3: Zero unverified ancestry fallback: missing/invalid MCB manifest or unmanifested/mismatched WCB
          immediately returns lot_bank_hierarchy_valid=False and null deff/n_eff/k_eff.
    - B4: Clean display Decimal context immune to Inexact/Rounded/Subnormal/Clamped/Underflow traps on
          non-terminating Gate 28-B MFI ratios (80/99 PASS and 74/99 FAIL).
    - M1/M2: Split-lot vs pooled multi-lot eligibility & nominal 21/21 vs continuous n_eff ~= 20.854345."""
    import decimal as _dec

    v36 = _load_v36_r04("openislet_v36_r06_closure")

    for bad_ledger in (
        [
            {"lot_id": "COLLIDE-1", "mcb_id": "M1", "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 0}},
            {"lot_id": "ML-1", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_PRIMARY", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
             "course_id": "COLLIDE-1", "primary_lot_id": "ML-1", "course_lot_ids": ["ML-1", "ML-2"]},
            {"lot_id": "ML-2", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_CONSTITUENT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
             "course_id": "COLLIDE-1", "primary_lot_id": "ML-1", "course_lot_ids": ["ML-1", "ML-2"]},
        ],
        [
            {"lot_id": "A-ML-1", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_PRIMARY", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
             "course_id": "Z-COLLIDE", "primary_lot_id": "A-ML-1", "course_lot_ids": ["A-ML-1", "A-ML-2"]},
            {"lot_id": "A-ML-2", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_CONSTITUENT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
             "course_id": "Z-COLLIDE", "primary_lot_id": "A-ML-1", "course_lot_ids": ["A-ML-1", "A-ML-2"]},
            {"lot_id": "Z-COLLIDE", "mcb_id": "M1", "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_INFUSED",
             "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 0}},
        ],
    ):
        with pytest.raises(ValueError):
            v36.evaluate_cmc_attempted_lot_readiness(bad_ledger)

    r_reord = v36.evaluate_cmc_attempted_lot_readiness([
        {"lot_id": "L1", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_PRIMARY", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
         "course_id": "C-REORD", "primary_lot_id": "L1",
         "pooled_course_lot_ids": ["L1", "L2"], "course_lot_ids": ["L2", "L1"]},
        {"lot_id": "L2", "mcb_id": "M1", "lot_type": "MULTI_LOT_COURSE_CONSTITUENT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"R1": 1},
         "course_id": "C-REORD", "primary_lot_id": "L1",
         "pooled_course_lot_ids": ["L2", "L1"], "course_lot_ids": ["L1", "L2"]},
    ])
    assert r_reord["unique_clinical_recipients_n"] == 1
    assert abs(r_reord["measured_weighted_cmc_readiness"] - 0.5) < 1e-9

    robust_45 = [
        {"recipient_id": f"G-{i:02d}", "lot_id": f"LOT-{(i - 1) // 3 + 1}", "mcb_id": f"MCB-{(i - 1) // 9 + 1}",
         "followup_months": 12.0, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for i in range(1, 46)
    ]
    cstore_json = tmp_path / "gate28a_store.json"
    cstore_dir = tmp_path / "gate28a_store_dir"
    p_ok, recs = v36.build_valid_gate28a_reference_bundle(cstore_json, robust_45, cohort_id="COHORT-R06-OK")
    r_ok = v36.evaluate_gate28a_h1_promotion(p_ok, trusted_clinical_store=cstore_json)
    assert r_ok["promotion_authorized"] is True and r_ok["status"] == "PROMOTE_H1_88_TO_90"
    assert r_ok["external_clinical_store_verified"] is True and r_ok["parallel_cmc_ledger_verified"] is True

    v36.write_gate28a_trusted_clinical_store(
        cstore_dir,
        prespecification_attestations=[recs["prespecification_attestation"]],
        source_verification_attestations=[recs["source_verification_attestation"]],
        verified_lot_to_bank_manifests=[recs["verified_lot_to_bank_manifest"]],
        parallel_cmc_readiness_ledgers=[recs["parallel_cmc_readiness_ledger_bytes"]],
    )
    assert v36.evaluate_gate28a_h1_promotion(p_ok, trusted_clinical_store=cstore_dir)["promotion_authorized"] is True

    p_inline = v36.build_valid_gate28a_cohort_payload(robust_45, cohort_id="COHORT-R06-INLINE")
    r_in = v36.evaluate_gate28a_h1_promotion(p_inline, trusted_clinical_store=None)
    assert r_in["promotion_authorized"] is False and r_in["external_clinical_store_verified"] is False

    for mk, mv in (("dose_regimen", "HALF_DOSE"), ("includes_reichman", True), ("rho_lot", 0.06), ("rho_bank", 0.03)):
        pm = copy.deepcopy(p_ok)
        pm[mk] = mv
        rm = v36.evaluate_gate28a_h1_promotion(pm, trusted_clinical_store=cstore_json)
        assert rm["promotion_authorized"] is False and rm["external_clinical_store_verified"] is False

    p_noman = copy.deepcopy(p_ok)
    p_noman.pop("lot_to_mcb_manifest")
    r_nm = v36.evaluate_gate28a_h1_promotion(p_noman, trusted_clinical_store=cstore_json)
    assert r_nm["promotion_authorized"] is False and r_nm["lot_bank_hierarchy_valid"] is False
    assert r_nm["deff"] is None and r_nm["n_eff"] is None and r_nm["k_eff"] is None

    wcb_45 = copy.deepcopy(robust_45)
    for rec in wcb_45:
        rec["wcb_id"] = "WCB-" + rec["lot_id"]
    p_wcb, _ = v36.build_valid_gate28a_reference_bundle(cstore_json, wcb_45, cohort_id="COHORT-R06-WCB")
    assert v36.evaluate_gate28a_h1_promotion(p_wcb, trusted_clinical_store=cstore_json)["promotion_authorized"] is True
    p_wcb_miss = copy.deepcopy(p_wcb)
    p_wcb_miss.pop("lot_to_wcb_manifest")
    r_wm = v36.evaluate_gate28a_h1_promotion(p_wcb_miss, trusted_clinical_store=cstore_json)
    assert r_wm["promotion_authorized"] is False and r_wm["lot_bank_hierarchy_valid"] is False
    assert r_wm["deff"] is None and r_wm["n_eff"] is None

    qstore = tmp_path / "gate28b_trap_store.json"
    pb, _ = v36.build_valid_gate28b_reference_bundle(qstore, l2v3_broken=True)
    p80 = copy.deepcopy(pb)
    p80["copy1_monoallelic"]["t0_mfi"] = 99
    p80["copy1_monoallelic"]["day90_mfi"] = 80
    p80["copy1_monoallelic"].pop("day90_mfi_retention_pct_vs_t0", None)
    p74 = copy.deepcopy(pb)
    p74["copy1_monoallelic"]["t0_mfi"] = 99
    p74["copy1_monoallelic"]["day90_mfi"] = 74
    p74["copy1_monoallelic"].pop("day90_mfi_retention_pct_vs_t0", None)
    with _dec.localcontext() as ctx:
        for sig in (_dec.Inexact, _dec.Rounded, _dec.Subnormal, _dec.Clamped, _dec.Underflow):
            ctx.traps[sig] = True
        r80 = v36.evaluate_ciita_locus2_arbitration(p80, trusted_qualification_store=qstore)
        r74 = v36.evaluate_ciita_locus2_arbitration(p74, trusted_qualification_store=qstore)
    assert r80["status"] == "PASS_FULL_GY025_AND_GATE28B_PROMOTE" and r80["full_promotion_authorized"] is True
    assert r74["status"] == "FAIL_OR_PENDING" and r74["full_promotion_authorized"] is False

    sc = json.loads((ROOT / "data/protocols/iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    doc = (ROOT / "docs/GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    assert sc["remediation_round"] == "R13"
    assert sc["executable_stage0_gates"]["Gate_28_A"]["continuous_all_success_uniform_n_eff_transition"] == 20.854345
    assert "nominal integer lower bound" in doc and "20.854345" in doc and "multi-membership cluster model" in doc


def test_41_iip0042_r06_final_closure() -> None:
    """Round-06 Final Closure for IIP-0042 B1-B4 and M1-M3."""
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r06_suite_mod")

    base_s = v37.build_valid_shield_spr_observation()
    c_empty = copy.deepcopy(base_s)
    c_empty["expression_batches"] = [{"batch_id": f"E{i}", "construct_ids": [], "qc_passed": True} for i in (1, 2, 3)]
    eids = ["E1", "E2", "E3"]
    for k in ("on_target_analytes", "off_target_controls", "comp2_comparators_screened", "tcell_blockade_and_apc_cytotoxicity_donors"):
        for row in c_empty[k]:
            row["expression_batch_ids"] = list(eids)
    c_empty["register_qc_records"]["expression_batch_ids"] = list(eids)
    c_empty["register_qc_records"]["crystal_ref_1jk8_14aa"]["expression_batch_ids"] = list(eids)
    c_empty["sec_mals_dls_monomer_coformulation"]["expression_batch_ids"] = list(eids)
    assert v37.evaluate_gate30_shield_spr(c_empty)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    c_wrong = copy.deepcopy(base_s)
    c_wrong["expression_batches"].append({"batch_id": "UNREL_1", "construct_ids": ["Unrelated_Only"], "qc_passed": True})
    for row in c_wrong["on_target_analytes"]:
        if row["analyte_id"] == "HLA-DQ2.5 + HIP11":
            row["expression_batch_ids"] = ["UNREL_1"]
    assert v37.evaluate_gate30_shield_spr(c_wrong)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    lot_a = v37.build_valid_xreact_lot("ATG_LOT_A")
    lot_b = v37.build_valid_xreact_lot("ATG_LOT_B")
    ctrl = v37.build_valid_xreact_controls()
    assert v37.evaluate_gate30_atg_xreact({"lots": [lot_a, lot_b], "controls": ctrl})["verdict"] == "PASS"
    lot_b_miss = copy.deepcopy(lot_b); lot_b_miss.pop("lot_positive_controls")
    assert v37.evaluate_gate30_atg_xreact({"lots": [lot_a, lot_b_miss], "controls": ctrl})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    lot_b_low = copy.deepcopy(lot_b); lot_b_low["lot_positive_controls"]["cd3_pos_ctrl_pct"] = 50.0
    assert v37.evaluate_gate30_atg_xreact({"lots": [lot_a, lot_b_low], "controls": ctrl})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    lot_b_cd47 = copy.deepcopy(lot_b)
    lot_b_cd47["observations"][0]["matched_rabbit_igg"]["cd47_sirpa_retention_pct"] = 1.0
    assert v37.evaluate_gate30_atg_xreact({"lots": [lot_a, lot_b_cd47], "controls": ctrl})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    lot_b_c3d = copy.deepcopy(lot_b)
    lot_b_c3d["observations"][0]["matched_rabbit_igg"]["c3d_pct"] = 20.0
    assert v37.evaluate_gate30_atg_xreact({"lots": [lot_a, lot_b_c3d], "controls": ctrl})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    c_tiny = copy.deepcopy(base_s)
    c_tiny["tcell_blockade_and_apc_cytotoxicity_donors"][0]["design_effect_deff"] = 1.0000000000005
    assert v37.evaluate_gate30_shield_spr(c_tiny)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    c_d11 = v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(15, 0, 0))
    c_d11["tcell_blockade_and_apc_cytotoxicity_donors"][0]["design_effect_deff"] = 1.1
    assert v37.evaluate_gate30_shield_spr(c_d11)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert v37.evaluate_gate30_shield_spr(v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(7, 0, 0)))["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
    assert v37.evaluate_gate30_shield_spr(v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(9, 0, 0)))["verdict"] == "FAIL"

    c_null = copy.deepcopy(base_s)
    c_null["register_qc_records"]["crystal_ref_1jk8_14aa"] = None
    assert v37.evaluate_gate30_shield_spr(c_null)["verdict"] == "PASS"

    with pytest.raises(ValueError):
        v37.load_strict_json_text('{"x": 1.00000000000000001e300}', "r06_dec")

    ceg = json.loads((ROOT / "data" / "extracted" / "context_evidence_graph_v1.json").read_text(encoding="utf-8"))
    assert "Figures 2 and 3" in ceg["outcomes"]["PMID:41026533:O2"]["source_pin"]["section"]
    assert "proving 64% eventual breakthrough" not in ceg["outcomes"]["PMID:39137044:O1"]["quantitative_summary"]
    assert "28/44 [63.6%] progressed" in ceg["outcomes"]["PMID:39137044:O1"]["quantitative_summary"]


def test_42_iip0043_r06_b1_b2_b3_direct_denominator_component_ratio_and_straddling_hold(
    tmp_path: Path,
) -> None:
    """R06-B1, B2, B3: Direct infected-vehicle denominator required for release PASS; exact
    component-probability Bonferroni ratio bound at veh=51/100, treated=0/90402 vs 0/90404;
    3-state straddling-interval HOLD (1/5,000) vs conclusive FAIL_HARD_STOP (30/5,000) under
    concurrent vehicle-control HOLD."""
    from decimal import Decimal

    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r06_v38_b123")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r06_comp_b123")
    wc = _load_mod("scripts/wetlab_contract.py", "r06_wc_b123")

    p_ind = v38.build_passing_reference_payload(
        lot_id="BANK-R06-B1-IND",
        mcb_id="MCB-ISLET1-A-R06B1",
        product_variant_id="ISLET1_A4_ARM1B",
        qualification_tier="BANK_QUALIFICATION",
        use_direct_infected_veh_survivor_mode=False,
        openislet_root=ROOT,
    )
    r_ind = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_ind, openislet_root=ROOT)
    assert r_ind["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_INDIRECT_CONDITIONAL_ESCAPE_UNSUPPORTED_FOR_RELEASE" in r_ind["holds"]
    arm_det = r_ind["stress_ap1903_regimes"]["active_or_persistent_cvb4_infection"]["lineages"]["beta"]
    assert arm_det["infected_cell_escape_mode"] == "CONDITIONAL_INDIRECT_DIAGNOSTIC_ONLY_UNVERIFIED_SURVIVAL_INEQUALITY"
    assert arm_det["estimand2_release_authorizing_eligible"] is False

    leg_ind = comp.build_legacy_complete_stage0_observations(
        lot_id="BANK-R06-B1-IND", mcb_id="MCB-ISLET1-A-R06B1", product_variant_id="ISLET1_A4_ARM1B"
    )
    c_ind = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle("BANK-R06-B1-IND", "MCB-ISLET1-A-R06B1", "ISLET1_A4_ARM1B", leg_ind, p_ind),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert c_ind["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert "HOLD_INDIRECT_CONDITIONAL_ESCAPE_UNSUPPORTED_FOR_RELEASE" in c_ind["holds"]

    p_ind_adv = copy.deepcopy(p_ind)
    cvb_beta = p_ind_adv["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]
    cvb_beta["post_ap1903_viable_survivors_total_n"] = 1
    cvb_beta["survivors_scored_n"] = 1
    cvb_beta["post_ap1903_viable_viral_pos_k"] = 1
    r_ind_adv = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_ind_adv), openislet_root=ROOT)
    assert r_ind_adv["verdict"] == "FAIL_HARD_STOP"

    b_90402 = v38.exact_paired_vehicle_ratio_bounds(
        0, 90402, 51, 100, alpha_treated=Decimal("0.025"), alpha_veh=Decimal("0.025"), prec=80
    )
    b_90404 = v38.exact_paired_vehicle_ratio_bounds(
        0, 90404, 51, 100, alpha_treated=Decimal("0.025"), alpha_veh=Decimal("0.025"), prec=80
    )
    assert b_90402["u_ratio_dec"] > Decimal("0.0001")
    assert b_90404["u_ratio_dec"] <= Decimal("0.0001")

    p_bank_ref = v38.build_passing_reference_payload(openislet_root=ROOT)
    p_b2_hold = copy.deepcopy(p_bank_ref)
    a_b2 = p_b2_hold["gate0v_kill_stress_ap1903"]["normoxia_baseline"]["beta"]
    a_b2["veh_72h_input_n"], a_b2["veh_72h_viable_n"] = 100, 51
    a_b2["ap1903_72h_input_n"], a_b2["ap1903_72h_viable_survivors_k"] = 90402, 0
    v38.reconcile_fixture_per_unit_counts(p_b2_hold)
    r_b2_hold = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_b2_hold), openislet_root=ROOT)
    assert r_b2_hold["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    p_b2_pass = copy.deepcopy(p_b2_hold)
    p_b2_pass["gate0v_kill_stress_ap1903"]["normoxia_baseline"]["beta"]["ap1903_72h_input_n"] = 90404
    v38.reconcile_fixture_per_unit_counts(p_b2_pass)
    r_b2_pass = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_b2_pass), openislet_root=ROOT)
    assert r_b2_pass["verdict"] == "PASS_WHOLEGRAFT_BANK_QUALIFICATION"

    p_b3_straddle = copy.deepcopy(p_bank_ref)
    a_b3 = p_b3_straddle["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["alpha"]
    a_b3["veh_24h_viable_n"], a_b3["veh_24h_input_n"] = 50, 1000
    a_b3["ap1903_24h_input_n"], a_b3["ap1903_24h_viable_survivors_k"] = 5000, 1
    v38.reconcile_fixture_per_unit_counts(p_b3_straddle)
    r_b3_s = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_b3_straddle), openislet_root=ROOT)
    assert r_b3_s["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD" in r_b3_s["holds"]
    assert (
        r_b3_s["stress_ap1903_regimes"]["er_stress_tg_or_tm"]["lineages"]["alpha"]["ideal_sveh_24h_adjudication"]
        == "INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD"
    )
    p_b3_fail = copy.deepcopy(p_b3_straddle)
    p_b3_fail["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["alpha"]["ap1903_24h_viable_survivors_k"] = 30
    v38.reconcile_fixture_per_unit_counts(p_b3_fail)
    r_b3_f = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_b3_fail), openislet_root=ROOT)
    assert r_b3_f["verdict"] == "FAIL_HARD_STOP"


def test_43_iip0043_r06_b4_archived_bank_live_revalidation_and_m1_m2_m3(
    tmp_path: Path,
) -> None:
    """R06-B4 + M1-M3: Archived bank payloads require full canonical structure, verified
    internal payload_sha256, 100% nested identity reconciliation, and live re-evaluation
    returning PASS_WHOLEGRAFT_BANK_QUALIFICATION across BOTH store layouts; CD55 assurance
    level and autologous process-qualification verdict allowlist enforced."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r06_v38_b4m")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r06_comp_b4m")
    wc = _load_mod("scripts/wetlab_contract.py", "r06_wc_b4m")

    pvid, mcb, blot, clot = "ISLET1_A4_ARM1B", "MCB-ISLET1-A-R06B4", "BANK-R06B4-001", "LOT-R06B4-CLIN-001"
    leg_b = comp.build_legacy_complete_stage0_observations(lot_id=blot, mcb_id=mcb, product_variant_id=pvid)
    g0v_b = v38.build_passing_reference_payload(
        lot_id=blot, mcb_id=mcb, product_variant_id=pvid, qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT
    )
    bank_bun = comp._make_composite_bundle(blot, mcb, pvid, leg_b, g0v_b)
    leg_c = comp.build_legacy_complete_stage0_observations(lot_id=clot, mcb_id=mcb, product_variant_id=pvid)

    def _assert_rejected_both_layouts(tag: str, bad_arch: dict, payload_sha: str) -> None:
        brec = v38.build_authenticated_bank_qualification_record(
            mcb_id=mcb,
            product_variant_id=pvid,
            bank_lot_id=blot,
            bank_payload_sha256=payload_sha,
            antiviral_genotype_stratum=g0v_b["antiviral_genotype_stratum"],
        )
        g0v_c = v38.build_passing_reference_payload(
            lot_id=clot,
            mcb_id=mcb,
            product_variant_id=pvid,
            qualification_tier="LOT_RELEASE_SURROGATE",
            bridged_mcb_qualification_sha256=brec["sha256"],
            openislet_root=ROOT,
        )
        cbun = comp._make_composite_bundle(clot, mcb, pvid, leg_c, g0v_c)
        cfile = tmp_path / f"clin_{tag}.json"
        cfile.write_text(json.dumps(cbun), encoding="utf-8")
        reg_p, dir_p = tmp_path / f"reg_{tag}.json", tmp_path / f"dir_{tag}"
        v38.write_record_to_trusted_qualification_store(reg_p, brec, category="bank_qualifications", archived_payload=bad_arch)
        v38.write_record_to_trusted_qualification_store(dir_p, brec, category="bank_qualifications", archived_payload=bad_arch)
        for st in (reg_p, dir_p):
            rg = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_c, trusted_qualification_store=st, openislet_root=ROOT)
            assert rg["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
            assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in rg["holds"]
            rc_out, rc_code = comp.evaluate_composite_lot_file(
                cfile,
                legacy_evaluator=wc.evaluate_stage0_decision_tree,
                gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
                trusted_qualification_store=st,
                openislet_root=ROOT,
            )
            assert rc_code == 2 and rc_out["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
            assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in rc_out["holds"]

    stub = {
        "lot_id": blot,
        "mcb_id": mcb,
        "product_variant_id": pvid,
        "qualification_tier": "BANK_QUALIFICATION",
        "antiviral_genotype_stratum": g0v_b["antiviral_genotype_stratum"],
    }
    _assert_rejected_both_layouts("stub", stub, v38.compute_canonical_lot_sha256(stub))

    bad_dig = copy.deepcopy(g0v_b)
    bad_dig["payload_sha256"] = "0" * 64
    _assert_rejected_both_layouts("digest", bad_dig, v38.compute_canonical_lot_sha256(bad_dig))

    bad_nest = copy.deepcopy(bank_bun)
    bad_nest["gate0v_wholegraft_payload"]["mcb_id"] = "MCB-OTHER-999"
    bad_nest["gate0v_wholegraft_payload"] = v38._seal(bad_nest["gate0v_wholegraft_payload"])
    _assert_rejected_both_layouts("nested", bad_nest, v38.compute_canonical_lot_sha256(bad_nest))

    bad_fail = copy.deepcopy(g0v_b)
    bad_fail["gate0v_b_infectious_challenge"]["pathogens"]["cvb4_e2"]["day28_supernatant_infectious_pfu_ml"] = "1.0"
    bad_fail = v38._seal(bad_fail)
    _assert_rejected_both_layouts("failing", bad_fail, bad_fail["payload_sha256"])

    p_cd55 = v38.build_passing_reference_payload(
        lot_id="BANK-R06-M2",
        mcb_id="MCB-ISLET1-A-R06M2",
        product_variant_id="ISLET1_A4_ARM1B",
        qualification_tier="BANK_QUALIFICATION",
        ectopic_receptors=["CD55_FULL_LENGTH"],
        include_cd55_addendum=True,
        openislet_root=ROOT,
    )
    r_cd55 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_cd55, openislet_root=ROOT)
    assert r_cd55["verdict"] == "PASS_WHOLEGRAFT_BANK_QUALIFICATION"
    cd55_det = r_cd55["cd55_addendum_results"]
    assert cd55_det["detection_efficiency_assurance_level"] == "CONDITIONAL_ON_ASSUMED_MINIMUM_ETA_PENDING_LINKED_CALIBRANT_EVIDENCE"
    for st_name in ("echovirus_7", "echovirus_11"):
        assert (
            cd55_det["strain_results"][st_name]["detection_efficiency_assurance_level"]
            == "CONDITIONAL_ON_ASSUMED_MINIMUM_ETA_PENDING_LINKED_CALIBRANT_EVIDENCE"
        )

    proc_ok = v38.build_authenticated_process_qualification_record(
        product_variant_id="ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN",
        process_qual_id="PROC-R06-M3-OK",
    )
    assert proc_ok["underlying_gate0v_verdict"] == "PASS_WHOLEGRAFT_AUTOLOGOUS_PROCESS_QUAL"

    bad_proc = v38.build_authenticated_process_qualification_record(
        product_variant_id="ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN",
        process_qual_id="PROC-R06-M3-BAD",
        underlying_gate0v_verdict="PASS_WHOLEGRAFT_BANK_QUALIFICATION",
    )
    st_m3 = tmp_path / "store_m3.json"
    v38.write_record_to_trusted_qualification_store(st_m3, bad_proc, category="process_qualifications")
    p_m3 = v38.build_passing_reference_payload(
        lot_id="LOT-R06-M3",
        mcb_id="MCB-ISLET1-D1-R06M3",
        product_variant_id="ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN",
        qualification_tier="AUTOLOGOUS_D1B_PROCESS_QUAL",
        process_qualification_ref_sha256=bad_proc["sha256"],
        openislet_root=ROOT,
    )
    r_m3 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_m3, trusted_qualification_store=st_m3, openislet_root=ROOT)
    assert r_m3["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_UNVERIFIED_EXTERNAL_APPROVAL_STORE" in r_m3["holds"]

    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "pending physical confirmation" in proto_txt and "Gate 5" in proto_txt
    assert "CONDITIONAL_ON_ASSUMED_MINIMUM_ETA_PENDING_LINKED_CALIBRANT_EVIDENCE" in proto_txt


def _resolve_repo_root() -> Path:
    if "ROOT" in globals() and isinstance(globals()["ROOT"], Path):
        return globals()["ROOT"]
    env_root = os.environ.get("OPENISLET_ROOT")
    if env_root:
        return Path(env_root).resolve()
    cwd = Path.cwd().resolve()
    if (cwd / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py").is_file():
        return cwd
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py").is_file():
            return parent
    raise FileNotFoundError("Could not locate OpenIslet repository root; set OPENISLET_ROOT or run from repo root.")


def _load_v36_r07(mod_name: str = "openislet_v36_r07_closure") -> Any:
    if "_load_v36_r04" in globals():
        return globals()["_load_v36_r04"](mod_name)
    root = _resolve_repo_root()
    script_path = root / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py"
    spec = importlib.util.spec_from_file_location(mod_name, script_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Failed to load module spec from {script_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.configure_runtime_paths(repo_root=root)
    return mod


def test_44_r07_iip0041_closure(tmp_path: Path) -> None:
    """IIP-0041 R07 Final Closure (B1, B2, B3, M1, M2):
    - B1: Absent trusted_clinical_store on a balanced 60-recipient fixture MUST NOT certify hierarchy
          or emit non-null DEFF/n_eff/k_eff; returns lot_bank_hierarchy_valid=False,
          lot_to_mcb_manifest_verified=False, lot_to_wcb_manifest_verified=False,
          deff=n_eff=k_eff=None, promotion_authorized=False.
    - B2: Bidirectional rescue-infusion reconciliation between clinical cohort and raw CMC ledger on
          a fixed 59/60 clinical cohort with 1 rescue: matching 16-lot CMC ledger (92.1875%) promotes,
          while identical 15-lot CMC ledger omitting the rescue lot (98.3333%) fails closed with
          CLINICAL_RESCUE_OMITTED_FROM_CMC_LEDGER and parallel_cmc_ledger_verified=False.
    - B3: Reject contradictory embedded vs top-level WCB manifest aliases BEFORE merging (in BOTH
          external VERIFIED_LOT_TO_BANK_MANIFEST and cohort payload) AND enforce unique WCB-to-MCB
          parentage (rejecting one literal WCB assigned to 3 distinct MCBs fail-closed).
    - M1: Consistent distinction between sole promotion-eligible lead ABX_L2_v2_CD64T_IL1RN and the
          two included non-promotable single-cargo attribution controls.
    - M2: Explicit DIAGNOSTIC_UNWEIGHTED_RECIPIENT_RATE_PRODUCT_ONLY scope on empirical_product_readiness
          and authoritative_attempted_lot_metric == measured_weighted_cmc_readiness."""
    def _check(cond: bool, msg: str) -> None:
        if not cond:
            raise AssertionError(msg)

    root = _resolve_repo_root()
    v36 = _load_v36_r07("openislet_v36_r07_closure")
    cstore = tmp_path / "r07_gate28a_store.json"

    # B1: Balanced 60-recipient fixture (15 split lots x 4 recipients across 3 MCBs)
    bal_60 = [
        {
            "recipient_id": f"R07-B60-{i:02d}",
            "lot_id": f"LOT60-{(i - 1) // 4 + 1:02d}",
            "mcb_id": f"MCB60-{(i - 1) // 20 + 1}",
            "followup_months": 12.0,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
        }
        for i in range(1, 61)
    ]
    p_bal60, _ = v36.build_valid_gate28a_reference_bundle(cstore, bal_60, cohort_id="COHORT-R07-T44-BAL60")
    r_nostore = v36.evaluate_gate28a_h1_promotion(p_bal60, trusted_clinical_store=None)
    _check(r_nostore["status"] == "HOLD_H1_AT_88PCT", f"B1 status: {r_nostore}")
    _check(r_nostore["promotion_authorized"] is False, f"B1 promo: {r_nostore}")
    _check(r_nostore["lot_bank_hierarchy_valid"] is False, f"B1 hierarchy: {r_nostore}")
    _check(r_nostore["lot_to_mcb_manifest_verified"] is False, f"B1 mcb: {r_nostore}")
    _check(r_nostore["lot_to_wcb_manifest_verified"] is False, f"B1 wcb: {r_nostore}")
    _check(r_nostore["deff"] is None, f"B1 deff: {r_nostore}")
    _check(r_nostore["n_eff"] is None, f"B1 n_eff: {r_nostore}")
    _check(r_nostore["k_eff"] is None, f"B1 k_eff: {r_nostore}")

    r_store = v36.evaluate_gate28a_h1_promotion(p_bal60, trusted_clinical_store=cstore)
    _check(r_store["status"] == "PROMOTE_H1_88_TO_90", f"B1 store status: {r_store}")
    _check(r_store["promotion_authorized"] is True, f"B1 store promo: {r_store}")
    _check(r_store["lot_bank_hierarchy_valid"] is True, f"B1 store hierarchy: {r_store}")
    _check(r_store["lot_to_mcb_manifest_verified"] is True, f"B1 store mcb: {r_store}")
    _check(abs(r_store["deff"] - 1.53) < 1e-6, f"B1 store deff: {r_store}")
    _check(abs(r_store["n_eff"] - 39.215686) < 1e-5, f"B1 store n_eff: {r_store}")
    _check(abs(r_store["k_eff"] - 39.215686) < 1e-5, f"B1 store k_eff: {r_store}")

    # B2: Fixed 59/60 clinical cohort (5 MCBs so 59/60 clears moderate ICC) with 1 rescue —
    # matching 16-lot CMC (92.1875%) vs omitted 15-lot CMC (98.3333%) vs R11 unindexed rescue rejection
    bal_60_5mcb = [
        {**r, "mcb_id": f"MCB60-{(int(r['lot_id'].split('-')[1]) - 1) // 3 + 1}"}
        for r in bal_60
    ]
    mcb60_map = {f"LOT60-{j:02d}": f"MCB60-{(j - 1) // 3 + 1}" for j in range(1, 16)}
    for variant_tag, extra_fields in (
        ("ie_only", {}),
        ("ie_plus_flag_and_lot", {"rescue_infusion_occurred": True, "rescue_lot_id": "RESCUE-LOT60-01-EXPLICIT"}),
    ):
        resc_59of60 = copy.deepcopy(bal_60_5mcb)
        resc_59of60[0]["intercurrent_event"] = "RESCUE_REPEAT_INFUSION"
        resc_59of60[0].update(extra_fields)

        cmc_16 = v36._derive_reconciling_cmc_lot_ledger_from_recipients(resc_59of60, mcb60_map)
        cmc_15 = [row for row in cmc_16 if row["lot_type"] != "RESCUE_REPEAT_LOT"]
        _check(len(cmc_16) == 16 and len(cmc_15) == 15, f"B2 ledger lens: {len(cmc_16)}/{len(cmc_15)}")

        p_16, _ = v36.build_valid_gate28a_reference_bundle(
            cstore, resc_59of60, cohort_id=f"COHORT-R07-T44-RESC16-{variant_tag}", parallel_cmc_lot_ledger=cmc_16
        )
        r_16 = v36.evaluate_gate28a_h1_promotion(p_16, trusted_clinical_store=cstore)
        if variant_tag == "ie_only":
            # R11 B2 strict narrowing: omitting explicit rescue_lot_id on a clinical rescue fails closed!
            _check(r_16["parallel_cmc_ledger_verified"] is False, f"B2 ie_only must fail closed: {r_16}")
            _check(r_16["promotion_authorized"] is False, f"B2 ie_only promo: {r_16}")
            _check(
                any("CLINICAL_RESCUE_MISSING_EXPLICIT_LOT_ID" in fr for fr in r_16["failure_reasons"]),
                f"B2 ie_only reason: {r_16['failure_reasons']}",
            )
        else:
            _check(r_16["parallel_cmc_ledger_verified"] is True, f"B2 16-lot verified ({variant_tag}): {r_16}")
            _check(r_16["promotion_authorized"] is True, f"B2 16-lot promo ({variant_tag}): {r_16}")
            _check(r_16["status"] == "PROMOTE_H1_88_TO_90", f"B2 16-lot status ({variant_tag}): {r_16}")
            _check(r_16["k"] == 59 and r_16["n"] == 60, f"B2 16-lot k/n: {r_16}")
            _check(r_16["parallel_cmc_readiness_summary"]["attempted_lots_n"] == 16, f"B2 16-lot n: {r_16}")
            _check(
                abs(r_16["parallel_cmc_readiness_summary"]["measured_weighted_cmc_readiness_pct"] - 92.1875) < 1e-4,
                f"B2 16-lot pct: {r_16}",
            )

        p_15, _ = v36.build_valid_gate28a_reference_bundle(
            cstore, resc_59of60, cohort_id=f"COHORT-R07-T44-RESC15-{variant_tag}", parallel_cmc_lot_ledger=cmc_15
        )
        r_15 = v36.evaluate_gate28a_h1_promotion(p_15, trusted_clinical_store=cstore)
        _check(r_15["parallel_cmc_ledger_verified"] is False, f"B2 15-lot must fail ({variant_tag}): {r_15}")
        _check(r_15["promotion_authorized"] is False, f"B2 15-lot promo ({variant_tag}): {r_15}")
        _check(r_15["status"] == "HOLD_H1_AT_88PCT", f"B2 15-lot status ({variant_tag}): {r_15}")
        _check(r_15["parallel_cmc_readiness_summary"]["attempted_lots_n"] == 15, f"B2 15-lot n: {r_15}")
        _check(
            abs(r_15["parallel_cmc_readiness_summary"]["measured_weighted_cmc_readiness_pct"] - 98.3333) < 1e-4,
            f"B2 15-lot pct: {r_15}",
        )
        _check(
            any("CLINICAL_RESCUE_OMITTED_FROM_CMC_LEDGER" in fr for fr in r_15["failure_reasons"]),
            f"B2 15-lot reason: {r_15['failure_reasons']}",
        )

    # B2 explicit rescue_lot_id mismatch also fails closed
    resc_rlid = copy.deepcopy(bal_60_5mcb)
    resc_rlid[0]["intercurrent_event"] = "RESCUE_REPEAT_INFUSION"
    resc_rlid[0]["rescue_lot_id"] = "RESCUE-EXPECTED-001"
    cmc_wrong_rlid = v36._derive_reconciling_cmc_lot_ledger_from_recipients(resc_rlid, mcb60_map)
    for row in cmc_wrong_rlid:
        if row["lot_type"] == "RESCUE_REPEAT_LOT":
            row["lot_id"] = "RESCUE-DIFFERENT-999"
    p_wrlid, _ = v36.build_valid_gate28a_reference_bundle(
        cstore, resc_rlid, cohort_id="COHORT-R07-T44-WRLID", parallel_cmc_lot_ledger=cmc_wrong_rlid
    )
    r_wrlid = v36.evaluate_gate28a_h1_promotion(p_wrlid, trusted_clinical_store=cstore)
    _check(r_wrlid["parallel_cmc_ledger_verified"] is False, f"B2 wrong rescue_lot_id: {r_wrlid}")
    _check(r_wrlid["promotion_authorized"] is False, f"B2 wrong rescue_lot_id promo: {r_wrlid}")
    _check(
        any("CLINICAL_RESCUE_LOT_ID_MISMATCH_IN_CMC_LEDGER" in fr for fr in r_wrlid["failure_reasons"]),
        f"B2 wrong rescue_lot_id reason: {r_wrlid['failure_reasons']}",
    )

    # B3a: Contradictory embedded vs top-level WCB aliases rejected BEFORE merging (store & payload)
    good_30 = [
        {
            "recipient_id": f"G30-{i:02d}",
            "lot_id": f"LOT-{(i - 1) // 5 + 1}",
            "mcb_id": f"MCB-{(i - 1) // 10 + 1}",
            "wcb_id": f"WCB-FOR-LOT-{(i - 1) // 5 + 1}",
            "followup_months": 12.0,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
        }
        for i in range(1, 31)
    ]
    p_wcb_base, _ = v36.build_valid_gate28a_reference_bundle(cstore, good_30, cohort_id="COHORT-R07-T44-WCB-ALIAS")
    bad_alias_mrec = {
        "record_type": "VERIFIED_LOT_TO_BANK_MANIFEST",
        "cohort_id": "COHORT-R07-T44-WCB-ALIAS",
        "manifest_source_id": "QA-MANIFEST-CONFLICT-T44",
        "issuer_authority_id": "OPENISLET_CLINICAL_ADJUDICATION_BOARD_V1",
        "lot_to_mcb_manifest": {
            f"LOT-{j}": {
                "mcb_id": f"MCB-{(j - 1) // 2 + 1}",
                "wcb_id": "WCB-EMBEDDED-ALT" if j == 1 else f"WCB-FOR-LOT-{j}",
            }
            for j in range(1, 7)
        },
        "lot_to_wcb_manifest": {f"LOT-{j}": f"WCB-FOR-LOT-{j}" for j in range(1, 7)},
    }
    bad_alias_mrec["record_sha256"] = v36.compute_gate28a_record_sha256(bad_alias_mrec)
    v36.write_gate28a_trusted_clinical_store(
        cstore,
        verified_lot_to_bank_manifests=[bad_alias_mrec],
        store_authority_id="OPENISLET_CLINICAL_ADJUDICATION_BOARD_V1",
    )
    p_alias_store = copy.deepcopy(p_wcb_base)
    p_alias_store["clinical_store_refs"]["verified_lot_to_bank_manifest_sha256"] = bad_alias_mrec["record_sha256"]
    r_alias_store = v36.evaluate_gate28a_h1_promotion(p_alias_store, trusted_clinical_store=cstore)

    p_alias_payload = copy.deepcopy(p_wcb_base)
    p_alias_payload["lot_to_mcb_manifest"] = copy.deepcopy(bad_alias_mrec["lot_to_mcb_manifest"])
    r_alias_payload = v36.evaluate_gate28a_h1_promotion(p_alias_payload, trusted_clinical_store=cstore)

    for lbl_al, res_al in (("store", r_alias_store), ("payload", r_alias_payload)):
        _check(res_al["lot_to_wcb_manifest_verified"] is False, f"B3a {lbl_al} wcb: {res_al}")
        _check(res_al["lot_bank_hierarchy_valid"] is False, f"B3a {lbl_al} hierarchy: {res_al}")
        _check(res_al["lot_to_mcb_manifest_verified"] is False, f"B3a {lbl_al} mcb: {res_al}")
        _check(res_al["deff"] is None and res_al["n_eff"] is None and res_al["k_eff"] is None, f"B3a {lbl_al} deff: {res_al}")
        _check(res_al["promotion_authorized"] is False, f"B3a {lbl_al} promo: {res_al}")
        _check(
            any("CONFLICTING_WCB_MANIFEST_ALIAS" in fr for fr in res_al["failure_reasons"]),
            f"B3a {lbl_al} reason: {res_al['failure_reasons']}",
        )

    # B3b: One literal WCB assigned to 3 distinct MCBs MUST fail closed (unique WCB-to-MCB parentage)
    shared_30 = copy.deepcopy(good_30)
    for rec in shared_30:
        rec["wcb_id"] = "WCB-ONE-FOR-ALL-3MCBS"
    mcb30 = {f"LOT-{j}": f"MCB-{(j - 1) // 2 + 1}" for j in range(1, 7)}
    shared_wcb_map = {f"LOT-{j}": "WCB-ONE-FOR-ALL-3MCBS" for j in range(1, 7)}
    cmc_sh_b, cmc_sh_sha = v36.build_gate28a_parallel_cmc_ledger_bytes(
        cohort_id="COHORT-R07-T44-3MCBS",
        lot_ledger=v36._derive_reconciling_cmc_lot_ledger_from_recipients(shared_30, mcb30),
        issuer_authority_id="OPENISLET_CLINICAL_ADJUDICATION_BOARD_V1",
    )
    p_3mcb = {
        "cohort_id": "COHORT-R07-T44-3MCBS",
        **v36.GATE_28A_COMPATIBILITY_TARGET,
        "includes_reichman": False,
        "rho_lot": v36.GATE_28A_RHO_LOT_MIN,
        "rho_bank": v36.GATE_28A_RHO_BANK_MIN,
        "primary_peer_reviewed_full_text_verified": True,
        "parallel_cmc_readiness_ledger_disclosed": True,
        "parallel_cmc_readiness_ledger_sha256": cmc_sh_sha,
        "lot_to_mcb_manifest": mcb30,
        "lot_to_wcb_manifest": shared_wcb_map,
        "recipients": shared_30,
    }
    canon_3mcb = v36.compute_gate28a_cohort_canonical_sha256(p_3mcb)
    ps_3mcb = v36.build_gate28a_prespecification_attestation(cohort_id="COHORT-R07-T44-3MCBS", cohort_canonical_sha256=canon_3mcb)
    sv_3mcb = v36.build_gate28a_source_verification_attestation(
        cohort_id="COHORT-R07-T44-3MCBS", cohort_canonical_sha256=canon_3mcb, parallel_cmc_readiness_ledger_sha256=cmc_sh_sha
    )
    mrec_3mcb = {
        "record_type": "VERIFIED_LOT_TO_BANK_MANIFEST",
        "cohort_id": "COHORT-R07-T44-3MCBS",
        "manifest_source_id": "QA-MANIFEST-3MCBS-T44",
        "issuer_authority_id": "OPENISLET_CLINICAL_ADJUDICATION_BOARD_V1",
        "lot_to_mcb_manifest": mcb30,
        "lot_to_wcb_manifest": shared_wcb_map,
    }
    mrec_3mcb["record_sha256"] = v36.compute_gate28a_record_sha256(mrec_3mcb)
    v36.write_gate28a_trusted_clinical_store(
        cstore,
        prespecification_attestations=[ps_3mcb],
        source_verification_attestations=[sv_3mcb],
        verified_lot_to_bank_manifests=[mrec_3mcb],
        parallel_cmc_readiness_ledgers=[cmc_sh_b],
        store_authority_id="OPENISLET_CLINICAL_ADJUDICATION_BOARD_V1",
    )
    p_3mcb["clinical_store_refs"] = {
        "prespecification_attestation_sha256": ps_3mcb["record_sha256"],
        "source_verification_attestation_sha256": sv_3mcb["record_sha256"],
        "verified_lot_to_bank_manifest_sha256": mrec_3mcb["record_sha256"],
        "parallel_cmc_readiness_ledger_sha256": cmc_sh_sha,
    }
    r_3mcb = v36.evaluate_gate28a_h1_promotion(p_3mcb, trusted_clinical_store=cstore)
    _check(r_3mcb["lot_to_wcb_manifest_verified"] is False, f"B3b wcb: {r_3mcb}")
    _check(r_3mcb["lot_bank_hierarchy_valid"] is False, f"B3b hierarchy: {r_3mcb}")
    _check(r_3mcb["lot_to_mcb_manifest_verified"] is False, f"B3b mcb: {r_3mcb}")
    _check(r_3mcb["deff"] is None and r_3mcb["n_eff"] is None and r_3mcb["k_eff"] is None, f"B3b deff: {r_3mcb}")
    _check(r_3mcb["promotion_authorized"] is False, f"B3b promo: {r_3mcb}")
    _check(
        any("NON_UNIQUE_WCB_PARENTAGE" in fr for fr in r_3mcb["failure_reasons"]),
        f"B3b reason: {r_3mcb['failure_reasons']}",
    )

    # M2: Unequal split-lot CMC diagnostic vs authoritative measured_weighted_cmc_readiness
    cmc_ueq = v36.evaluate_cmc_attempted_lot_readiness([
        {
            "lot_id": "UEQ-L1", "mcb_id": "M1", "lot_type": "SPLIT_LOT", "disposition": "RELEASED_INFUSED",
            "planned_doses_n": 2, "infused_doses_n": 2, "c2b_responder_doses_n": 2,
            "recipient_ids": ["U1", "U2"], "recipient_outcomes": {"U1": 1, "U2": 1},
        },
        {
            "lot_id": "UEQ-L2", "mcb_id": "M2", "lot_type": "SPLIT_LOT", "disposition": "RELEASED_INFUSED",
            "planned_doses_n": 10, "infused_doses_n": 1, "c2b_responder_doses_n": 0,
            "recipient_ids": ["U3"], "recipient_outcomes": {"U3": 0},
        },
    ])
    _check(abs(cmc_ueq["measured_weighted_cmc_readiness"] - 0.50) < 1e-9, f"M2 measured: {cmc_ueq}")
    _check(abs(cmc_ueq["empirical_product_readiness"] - (11.0 / 30.0)) < 1e-6, f"M2 empirical: {cmc_ueq}")
    _check(
        cmc_ueq["empirical_product_readiness_scope"] == "DIAGNOSTIC_UNWEIGHTED_RECIPIENT_RATE_PRODUCT_ONLY",
        f"M2 scope: {cmc_ueq}",
    )
    _check(
        cmc_ueq["authoritative_attempted_lot_metric"] == "measured_weighted_cmc_readiness",
        f"M2 authoritative: {cmc_ueq}",
    )

    # M1 & M2 & R07 pins across side contract, protocol doc, and verification receipt
    sc_path = root / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    sc_sha = hashlib.sha256(sc_path.read_bytes()).hexdigest()
    sc = json.loads(sc_path.read_text(encoding="utf-8"))
    doc = (root / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    pinned = json.loads(
        (root / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8")
    )

    _check(sc["remediation_round"] == "R13", f"side_contract round: {sc['remediation_round']}")
    _check(sc_sha == v36.PINNED_SIDE_CONTRACT_SHA256, f"side_contract sha mismatch: {sc_sha}")
    suite = sc["modeb_core_abx_ciita_exon5_suite"]
    _check(suite["promotion_eligible_lead_donor"] == "ABX_L2_v2_CD64T_IL1RN", f"M1 lead: {suite}")
    _check(
        suite["included_non_promotable_single_cargo_controls"]
        == ["ABX_L2_v2_CTRL_CD64T_ONLY", "ABX_L2_v2_CTRL_IL1RN_ONLY"],
        f"M1 controls: {suite}",
    )
    g28a_sc = sc["executable_stage0_gates"]["Gate_28_A"]
    _check(g28a_sc["authoritative_attempted_lot_metric"] == "measured_weighted_cmc_readiness", "M2 sc auth")
    _check(
        g28a_sc["empirical_product_readiness_scope"] == "DIAGNOSTIC_UNWEIGHTED_RECIPIENT_RATE_PRODUCT_ONLY",
        "M2 sc scope",
    )
    _check(g28a_sc["absent_external_store_nullifies_hierarchy_and_cluster_outputs"] is True, "B1 sc flag")
    _check(g28a_sc["bidirectional_rescue_cmc_reconciliation_required"] is True, "B2 sc flag")
    _check(g28a_sc["contradictory_wcb_manifest_aliases_rejected_before_merge"] is True, "B3 alias sc flag")
    _check(g28a_sc["unique_wcb_to_mcb_parentage_required"] is True, "B3 parentage sc flag")

    _check("CLINICAL_RESCUE_OMITTED_FROM_CMC_LEDGER" in doc, "doc B2 missing")
    _check("CONFLICTING_WCB_MANIFEST_ALIAS" in doc, "doc B3a missing")
    _check("NON_UNIQUE_WCB_PARENTAGE" in doc, "doc B3b missing")
    _check("DIAGNOSTIC_UNWEIGHTED_RECIPIENT_RATE_PRODUCT_ONLY" in doc, "doc M2 missing")
    _check("sole promotion-eligible therapeutic lead candidate" in doc, "doc M1 missing")

    _check(pinned["remediation_stage"] == "R13", f"pinned stage: {pinned['remediation_stage']}")
    _check(pinned["side_contract_sha256"] == sc_sha, "pinned sc sha mismatch")
    _check(pinned["side_contract_pin_verified"] is True, "pinned sc pin flag")
    _check(pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70, f"pinned g28a: {pinned['gate_28a_and_cmc_unit_tests']['total_cases']}")
    _check(pinned["locus2_arbitration_unit_tests"]["total_cases"] == 61, f"pinned arb: {pinned['locus2_arbitration_unit_tests']['total_cases']}")
    _check(pinned["domain_and_ceiling_guard_unit_tests"]["total_negative_tests"] == 7, "pinned domain")


def test_45_r07_iip0042_closure() -> None:
    """Round-07 Final Closure for IIP-0042 (Shared B1-B3 + XREACT B4-B6 + M1-M4)."""
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r07_suite_mod")
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r07_suite_mod")

    # 1. Self-test totals: XREACT 60/60, SHIELD-SPR 84/84 identically synchronized with verify_iip0044
    st_x = v37.run_gate30_atg_xreact_decision_table_self_tests()
    st_s37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st_s39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st_x["all_passed"] is True and st_x["total_cases"] == 74
    assert st_s37["all_passed"] is True and st_s37["total_cases"] == 104
    assert st_s37 == st_s39

    # 2. Shared B1: Invalid/unregistered SPR rows emit HOLD_INVALID (NOT bio FAIL); separate valid row still yields FAIL
    base_s = v37.build_valid_shield_spr_observation()
    c_bad_batch = copy.deepcopy(base_s)
    c_bad_batch["on_target_analytes"][0]["expression_batch_ids"] = ["UNDECLARED_BATCH_X"]
    c_bad_batch["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
    c_bad_batch["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
    assert v37.evaluate_gate30_shield_spr(c_bad_batch)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    c_rep1 = copy.deepcopy(base_s)
    c_rep1["on_target_analytes"][0]["replicates_n"] = 1
    c_rep1["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
    c_rep1["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
    assert v37.evaluate_gate30_shield_spr(c_rep1)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    c_unreg = copy.deepcopy(base_s)
    c_unreg["on_target_analytes"].append(
        {
            "analyte_id": "HLA-DQ9 + UNREGISTERED_ANALYTE",
            "replicates_n": 3,
            "expression_batch_ids": ["BATCH_ECOLI_01", "BATCH_ECOLI_02", "BATCH_ECOLI_03"],
            "ic50_l95_nm": 650.0,
            "ic50_u95_nm": 800.0,
            "selectivity_l95_fold": 95.0,
            "selectivity_u95_fold": 160.0,
        }
    )
    assert v37.evaluate_gate30_shield_spr(c_unreg)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    c_inv_plus_valid = copy.deepcopy(c_bad_batch)
    for row in c_inv_plus_valid["on_target_analytes"]:
        if row["analyte_id"] == "HLA-DQ2.2 + HIP11":
            row["ic50_l95_nm"] = 650.0
            row["ic50_u95_nm"] = 800.0
    assert v37.evaluate_gate30_shield_spr(c_inv_plus_valid)["verdict"] == "FAIL"

    # 3. Shared B2: Raw JSON exact Decimal preservation for design_effect_deff == 1.0 under -B and -O -B
    raw_s = json.dumps(base_s)
    raw_hi = raw_s.replace('"design_effect_deff": 1.0', '"design_effect_deff": 1.00000000000000001', 1)
    raw_lo = raw_s.replace('"design_effect_deff": 1.0', '"design_effect_deff": 0.99999999999999999', 1)
    raw_int = raw_s.replace('"design_effect_deff": 1.0', '"design_effect_deff": 1')
    assert v37.evaluate_gate30_shield_spr(v37.load_strict_json_text(raw_hi, "b2_hi"))["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert v37.evaluate_gate30_shield_spr(v37.load_strict_json_text(raw_lo, "b2_lo"))["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert v37.evaluate_gate30_shield_spr(v37.load_strict_json_text(raw_s, "b2_1p0"))["verdict"] == "PASS"
    assert v37.evaluate_gate30_shield_spr(v37.load_strict_json_text(raw_int, "b2_int"))["verdict"] == "PASS"

    # 4. Shared B3: Correlated batch shock [4, 4, 4]/60 holds cleanly (cohort Student-t is non-authorizing diagnostic only!)
    r_444 = v37.evaluate_gate30_shield_spr(v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(4, 4, 4)))
    assert r_444["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
    assert r_444["derived_summary"]["cohort_t_lower_authorizing"] is False
    assert r_444["derived_summary"]["cytotoxicity_estimand"] == "TESTED_DONOR_FAMILY_GLOBAL_NULL_MAX_P_I_LE_5PCT"
    assert abs(r_444["derived_summary"]["per_donor_bonferroni_alpha_one_sided"] - (0.05 / 3.0)) <= 1e-9

    # 5. XREACT B4: plate_or_run_id coverage linking lot_positive_controls to EVERY observation and fab2_deconvolution row
    ctrl = v37.build_valid_xreact_controls()
    lot_a = v37.build_valid_xreact_lot("LOT-A")
    lot_b = v37.build_valid_xreact_lot("LOT-B")
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a, lot_b]})["verdict"] == "PASS"

    lot_b_wrong_run = copy.deepcopy(lot_b)
    lot_b_wrong_run["lot_positive_controls"]["plate_or_run_id"] = "RUN-LOT-A-01"
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a, lot_b_wrong_run]})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    lot_b_multi = copy.deepcopy(lot_b)
    for idx_r, rec in enumerate(lot_b_multi["observations"]):
        rtag = "RUN-LOT-B-P1" if idx_r % 2 == 0 else "RUN-LOT-B-P2"
        rec["plate_or_run_id"] = rtag
        rec["fab2_deconvolution"]["plate_or_run_id"] = rtag
    lot_b_multi["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN-LOT-B-P1", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN-LOT-B-P2", "cd3_pos_ctrl_pct": 93.5, "b6h12_pos_ctrl_pct": 94.5},
    ]
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a, lot_b_multi]})["verdict"] == "PASS"
    lot_b_multi_miss = copy.deepcopy(lot_b_multi)
    lot_b_multi_miss["lot_positive_controls"] = [lot_b_multi_miss["lot_positive_controls"][0]]
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a, lot_b_multi_miss]})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # 6. XREACT B5: Compromised matched IgG (equal 20% C3d in ATG & IgG) -> HOLD_INVALID (NOT bio FAIL);
    #    separate control-valid biological FAIL -> FAIL!
    lot_b_eq20 = copy.deepcopy(lot_b)
    for rec in lot_b_eq20["observations"]:
        rec["c3d_pct"] = 20.0
        rec["matched_rabbit_igg"]["c3d_pct"] = 20.0
        rec["fab2_deconvolution"]["intact_igg_c3d_pct"] = 20.0
        rec["fab2_deconvolution"]["fab2_c3d_pct"] = 20.0
    ctrl_eq20 = copy.deepcopy(ctrl)
    ctrl_eq20["fab2_vs_intact_igg_deconvolution"]["direct_fab_c3d_max_pct"] = 20.0
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl_eq20, "lots": [lot_a, lot_b_eq20]})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    lot_a_fail = v37.build_valid_xreact_lot("LOT-A", c3d_values=[20.0] * 6)
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl_eq20, "lots": [lot_a_fail, lot_b_eq20]})["verdict"] == "FAIL"

    # 7. XREACT B6: Direct hla_e_binding_retention_pct + matched-IgG baseline >= 80%
    lot_b_no_hlae = copy.deepcopy(lot_b)
    for rec in lot_b_no_hlae["observations"]:
        rec.pop("hla_e_binding_retention_pct", None)
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a, lot_b_no_hlae]})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    lot_b_hlae0 = v37.build_valid_xreact_lot("LOT-B", hla_e_values=[0.0] * 6)
    for rec in lot_b_hlae0["observations"]:
        rec["matched_rabbit_igg"]["hla_e_binding_retention_pct"] = 100.0
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a, lot_b_hlae0]})["verdict"] == "FAIL"

    lot_b_igg_hlae50 = v37.build_valid_xreact_lot("LOT-B", hla_e_values=[0.0] * 6)
    for rec in lot_b_igg_hlae50["observations"]:
        rec["matched_rabbit_igg"]["hla_e_binding_retention_pct"] = 50.0
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [lot_a, lot_b_igg_hlae50]})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # 8. Minor notes M2 (branch-specific owner_reauth override), M3 (--repo-root .), M4 (+2.5372 pp docstring)
    ev_shared = v37.evaluate_trackb_policy_option1_ev(
        p_shield_fail=0.3,
        p_shield1_only=0.2,
        p_cocktail_pass=0.5,
        p_hold_or_pending=0.0,
        p_xreact_pass_given_fail=0.8,
        p_owner_reauth=0.5,
        d_fail_pp=1.0,
        d_s1_pp=0.5,
    )
    ev_branch = v37.evaluate_trackb_policy_option1_ev(
        p_shield_fail=0.3,
        p_shield1_only=0.2,
        p_cocktail_pass=0.5,
        p_hold_or_pending=0.0,
        p_xreact_pass_given_fail=0.8,
        p_owner_reauth=0.5,
        p_owner_reauth_given_fail=1.0,
        p_owner_reauth_given_s1=0.0,
        d_fail_pp=1.0,
        d_s1_pp=0.5,
    )
    assert abs(ev_shared["active_ev_exact_pp"] - (0.3 * 0.8 * 0.5 * 1.0 + 0.2 * 0.8 * 0.5 * 0.5)) <= 1e-12
    assert abs(ev_branch["active_ev_exact_pp"] - (0.3 * 0.8 * 1.0 * 1.0 + 0.2 * 0.8 * 0.0 * 0.5)) <= 1e-12
    assert "conditional" in ev_shared["owner_reauth_assumption_note"].lower()

    v37_src = (ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py").read_text(encoding="utf-8")
    assert "+2.5372 pp" in v37_src and "+2.5373 pp" not in v37_src
    doc37_src = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert "--standalone --repo-root ." in doc37_src


def test_46_r07_iip0043_closure(tmp_path: Path) -> None:
    """Round-07 Final Closure for IIP-0043 (B1, B2, M1, M2):
    - B1: Composite clinical release REQUIRES a complete composite bank archive passing BOTH live
      Gate-0V replay (`archived_bank_payload_live_g0v_revalidation_passed == True`) AND live legacy
      wetlab_contract replay (`archived_bank_payload_live_legacy_revalidation_passed == True`) across
      BOTH store layouts (embedded-dict registry JSON and file-backed directory store) and BOTH
      Python interpreter modes (`-B` and `-O -B`). Plain standalone whole-graft-only bank archives
      and composite archives with failing legacy observations are rejected (exit 2), while standalone
      verify_iip0043 (`legacy_evaluator=None`) strictly retains standalone archive support.
    - B2: Stressed-switch Gate 0V-Kill strictly enforces published SAME_72H_ALIQUOT count
      reconciliation (`n_in == a72_n` and `surv_n == a72_k`). Any non-same-aliquot mode (including
      PAIRED_HIGH_INPUT_ALIQUOT with mismatched counts and a syntactically valid 64-hex digest) fails
      closed with HOLD_NON_SAME_ALIQUOT_UNVERIFIED_COUNT_RECONCILIATION (exit 2, NEVER PASS) while
      preserving FAIL_HARD_STOP on adverse escape bounds.
    - M1: Zero-event straddling intervals under concurrent vehicle-control HOLD (0/1,000 at 24 h and
      72 h giving L_ideal=0 <= cap < U_ideal=0.00368208) explicitly emit
      INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD and
      HOLD_INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD.
    - M2: Direct-mode exact-interval fields and docs carry the accurate sampling-model qualifier
      DIRECT_EXACT_BINOMIAL_RATIO_WITHOUT_INDIRECT_SURVIVAL_INEQUALITY_CONDITIONAL_ON_REPRESENTATIVE_PAIRED_ALIQUOTS
      with zero assumption-free wording."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r07_v38_closure")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r07_comp_closure")
    wc = _load_mod("scripts/wetlab_contract.py", "r07_wc_closure")

    pvid = "ISLET1_A4_ARM1B"
    mcb_id = "MCB-ISLET1-A-R07"
    bank_lot = "BANK-R07-001"
    clin_lot = "LOT-R07-CLIN-001"

    # Build legitimate composite bank bundle AND plain standalone whole-graft-only bank archive
    leg_bank = comp.build_legacy_complete_stage0_observations(lot_id=bank_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_bank = v38.build_passing_reference_payload(
        lot_id=bank_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="BANK_QUALIFICATION",
        openislet_root=ROOT,
    )
    comp_bank_bundle = comp._make_composite_bundle(bank_lot, mcb_id, pvid, leg_bank, g0v_bank)
    comp_bank_res = comp.evaluate_composite_clinical_release(
        comp_bank_bundle,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert comp_bank_res["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    comp_bank_rec = comp_bank_res["authenticated_bank_qualification_record"]
    assert comp_bank_rec is not None

    plain_bank_rec = copy.deepcopy(comp_bank_rec)
    plain_bank_rec["bank_payload_sha256"] = g0v_bank["payload_sha256"]
    plain_bank_rec["sha256"] = comp.compute_qualification_record_sha256(plain_bank_rec)

    leg_clin = comp.build_legacy_complete_stage0_observations(lot_id=clin_lot, mcb_id=mcb_id, product_variant_id=pvid)

    # ------------------------------------------------------------------
    # B1 (1): Plain standalone whole-graft-only bank archive -> REJECTED by composite release (both layouts, -B and -O -B)
    #         AND ACCEPTED by standalone verify_iip0043 (legacy_evaluator=None) across both layouts!
    # ------------------------------------------------------------------
    g0v_clin_plain = v38.build_passing_reference_payload(
        lot_id=clin_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=plain_bank_rec["sha256"],
        openislet_root=ROOT,
    )
    clin_plain_file = tmp_path / "r07_clin_plain.json"
    clin_plain_file.write_text(
        json.dumps(comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_clin_plain)),
        encoding="utf-8",
    )
    reg_plain = tmp_path / "r07_store_plain.json"
    dir_plain = tmp_path / "r07_store_plain_dir"
    v38.write_record_to_trusted_qualification_store(reg_plain, plain_bank_rec, category="bank_qualifications", archived_payload=g0v_bank)
    v38.write_record_to_trusted_qualification_store(dir_plain, plain_bank_rec, category="bank_qualifications", archived_payload=g0v_bank)

    for st_pl in (reg_plain, dir_plain):
        # Standalone verify_iip0043 (legacy_evaluator=None) preserves standalone boundary
        r_standalone = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
            g0v_clin_plain, trusted_qualification_store=st_pl, openislet_root=ROOT
        )
        assert r_standalone["verdict"] == "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE"
        sa_auth = r_standalone["lot_binding"]["prior_qualification_authentication"]
        assert sa_auth["archived_bank_payload_verified"] is True
        assert sa_auth["archived_bank_payload_live_g0v_revalidation_passed"] is True
        assert sa_auth["archived_bank_payload_live_legacy_revalidation_passed"] is None

        # Composite release CLI (-B and -O -B) MUST reject plain whole-graft-only archive!
        for flags in (["-B"], ["-O", "-B"]):
            r_cli = subprocess.run(
                [
                    sys.executable,
                    *flags,
                    str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"),
                    "--lot-json",
                    str(clin_plain_file),
                    "--trusted-qualification-store",
                    str(st_pl),
                ],
                cwd=str(ROOT),
                env=_clean_env(),
                capture_output=True,
                text=True,
            )
            assert r_cli.returncode == 2
            doc = json.loads(r_cli.stdout)
            assert doc["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
            assert "HOLD_MISSING_ARCHIVED_LEGACY_PAYLOAD_FOR_COMPOSITE_RELEASE" in doc["holds"]
            assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in doc["holds"]
            assert "HOLD_UNVERIFIED_EXTERNAL_APPROVAL_STORE" in doc["holds"]
            pqa = doc["prior_qualification_authentication"]
            assert pqa["archived_bank_payload_verified"] is False
            assert pqa["archived_bank_payload_live_g0v_revalidation_passed"] is True
            assert pqa["archived_bank_payload_live_legacy_revalidation_passed"] is False

    # ------------------------------------------------------------------
    # B1 (2): Composite archive with FAILING archived legacy observations -> REJECTED (exit 2) across both layouts!
    # ------------------------------------------------------------------
    leg_bank_bad = copy.deepcopy(leg_bank)
    leg_bank_bad["obs_icasp9_log10_kill"] = 1.0
    bad_leg_bundle = comp._make_composite_bundle(bank_lot, mcb_id, pvid, leg_bank_bad, g0v_bank)
    bad_leg_rec = copy.deepcopy(comp_bank_rec)
    bad_leg_rec["bank_payload_sha256"] = bad_leg_bundle["payload_sha256"]
    bad_leg_rec["sha256"] = comp.compute_qualification_record_sha256(bad_leg_rec)
    g0v_clin_badleg = v38.build_passing_reference_payload(
        lot_id=clin_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=bad_leg_rec["sha256"],
        openislet_root=ROOT,
    )
    clin_badleg_file = tmp_path / "r07_clin_badleg.json"
    clin_badleg_file.write_text(
        json.dumps(comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_clin_badleg)),
        encoding="utf-8",
    )
    reg_badleg = tmp_path / "r07_store_badleg.json"
    dir_badleg = tmp_path / "r07_store_badleg_dir"
    v38.write_record_to_trusted_qualification_store(reg_badleg, bad_leg_rec, category="bank_qualifications", archived_payload=bad_leg_bundle)
    v38.write_record_to_trusted_qualification_store(dir_badleg, bad_leg_rec, category="bank_qualifications", archived_payload=bad_leg_bundle)

    for st_bl in (reg_badleg, dir_badleg):
        r_bl, rc_bl = comp.evaluate_composite_lot_file(
            clin_badleg_file,
            legacy_evaluator=wc.evaluate_stage0_decision_tree,
            gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
            trusted_qualification_store=st_bl,
            openislet_root=ROOT,
        )
        assert rc_bl == 2
        assert r_bl["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
        assert r_bl["prior_qualification_authentication"]["archived_bank_payload_verified"] is False
        assert r_bl["prior_qualification_authentication"]["archived_bank_payload_live_legacy_revalidation_passed"] is False
        assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in r_bl["holds"]

    # ------------------------------------------------------------------
    # B1 (3): Complete passing dual-replay composite archive -> ACCEPTED (exit 0) across both layouts & modes!
    # ------------------------------------------------------------------
    g0v_clin_ok = v38.build_passing_reference_payload(
        lot_id=clin_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=comp_bank_rec["sha256"],
        openislet_root=ROOT,
    )
    clin_ok_file = tmp_path / "r07_clin_ok.json"
    clin_ok_file.write_text(
        json.dumps(comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_clin_ok)),
        encoding="utf-8",
    )
    reg_ok = tmp_path / "r07_store_ok.json"
    dir_ok = tmp_path / "r07_store_ok_dir"
    v38.write_record_to_trusted_qualification_store(reg_ok, comp_bank_rec, category="bank_qualifications", archived_payload=comp_bank_bundle)
    v38.write_record_to_trusted_qualification_store(dir_ok, comp_bank_rec, category="bank_qualifications", archived_payload=comp_bank_bundle)

    for st_ok in (reg_ok, dir_ok):
        for flags in (["-B"], ["-O", "-B"]):
            r_ok_cli = subprocess.run(
                [
                    sys.executable,
                    *flags,
                    str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"),
                    "--lot-json",
                    str(clin_ok_file),
                    "--trusted-qualification-store",
                    str(st_ok),
                ],
                cwd=str(ROOT),
                env=_clean_env(),
                capture_output=True,
                text=True,
            )
            assert r_ok_cli.returncode == 0
            doc_ok = json.loads(r_ok_cli.stdout)
            assert doc_ok["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE"
            pqa_ok = doc_ok["prior_qualification_authentication"]
            assert pqa_ok["archived_bank_payload_verified"] is True
            assert pqa_ok["archived_bank_payload_live_g0v_revalidation_passed"] is True
            assert pqa_ok["archived_bank_payload_live_legacy_revalidation_passed"] is True

    # ------------------------------------------------------------------
    # B2: Strict SAME_72H_ALIQUOT reconciliation (close PAIRED_HIGH_INPUT_ALIQUOT bypass)
    # ------------------------------------------------------------------
    r_alq_pass = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_bank, openislet_root=ROOT)
    assert r_alq_pass["verdict"] == "PASS_WHOLEGRAFT_BANK_QUALIFICATION"
    assert (
        r_alq_pass["stress_ap1903_regimes"]["active_or_persistent_cvb4_infection"]["lineages"]["beta"][
            "aliquot_count_reconciliation_verified"
        ]
        is True
    )

    p_same_mm = copy.deepcopy(g0v_bank)
    p_same_mm["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]["pre_ap1903_lineage_input_cells_n"] += 100
    r_same_mm = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_same_mm), openislet_root=ROOT)
    assert r_same_mm["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert any("ALIQUOT_SURVIVOR_COUNT_MISMATCH" in h for h in r_same_mm["holds"])

    p_paired_hi = copy.deepcopy(g0v_bank)
    arm_phi = p_paired_hi["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]
    arm_phi["infected_surveillance_aliquot_linkage_mode"] = "PAIRED_HIGH_INPUT_ALIQUOT"
    arm_phi["paired_aliquot_linkage_evidence_sha256"] = v38._valid_digest("r07_b2_pytest_paired_digest")
    arm_phi["ap1903_72h_input_n"] = 100000
    arm_phi["ap1903_72h_viable_survivors_k"] = 0
    arm_phi["pre_ap1903_lineage_input_cells_n"] = 5_141_940
    arm_phi["post_ap1903_viable_survivors_total_n"] = 2
    arm_phi["survivors_scored_n"] = 2
    v38._seal(p_paired_hi)
    r_paired_hi = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_paired_hi, openislet_root=ROOT)
    assert r_paired_hi["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_NON_SAME_ALIQUOT_UNVERIFIED_COUNT_RECONCILIATION" in r_paired_hi["holds"]

    c_paired_hi = comp.evaluate_composite_clinical_release(
        comp._make_composite_bundle(bank_lot, mcb_id, pvid, leg_bank, p_paired_hi),
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert c_paired_hi["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert "HOLD_NON_SAME_ALIQUOT_UNVERIFIED_COUNT_RECONCILIATION" in c_paired_hi["holds"]

    # Adverse escape in PAIRED_HIGH_INPUT_ALIQUOT STILL preserves FAIL_HARD_STOP!
    p_paired_adv = copy.deepcopy(p_paired_hi)
    p_paired_adv["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]["pre_ap1903_lineage_input_cells_n"] = 20000
    p_paired_adv["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]["post_ap1903_viable_survivors_total_n"] = 20
    p_paired_adv["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]["survivors_scored_n"] = 20
    v38.reconcile_fixture_per_unit_counts(p_paired_adv)
    r_paired_adv = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_paired_adv), openislet_root=ROOT)
    assert r_paired_adv["verdict"] == "FAIL_HARD_STOP"

    # ------------------------------------------------------------------
    # M1: Zero-event 0/1,000 straddling control-HOLD disposition at 24 h AND 72 h
    # ------------------------------------------------------------------
    p_z24 = copy.deepcopy(g0v_bank)
    a24 = p_z24["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["alpha"]
    a24["veh_24h_viable_n"], a24["veh_24h_input_n"] = 50, 1000
    a24["ap1903_24h_input_n"], a24["ap1903_24h_viable_survivors_k"] = 1000, 0
    v38.reconcile_fixture_per_unit_counts(p_z24)
    r_z24 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_z24), openislet_root=ROOT)
    assert r_z24["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD" in r_z24["holds"]
    d24 = r_z24["stress_ap1903_regimes"]["er_stress_tg_or_tm"]["lineages"]["alpha"]
    assert d24["ideal_sveh_24h_adjudication"] == "INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD"
    assert d24["recomputed_l_surv_24h_ideal_sveh_lower"] == "0"
    assert abs(float(d24["recomputed_u_surv_24h_ideal_sveh_upper"]) - 0.00368208) < 1e-6

    p_z72 = copy.deepcopy(g0v_bank)
    a72 = p_z72["gate0v_kill_stress_ap1903"]["er_stress_tg_or_tm"]["delta"]
    a72["veh_72h_viable_n"], a72["veh_72h_input_n"] = 40, 1000
    a72["ap1903_72h_input_n"], a72["ap1903_72h_viable_survivors_k"] = 1000, 0
    v38.reconcile_fixture_per_unit_counts(p_z72)
    r_z72 = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(p_z72), openislet_root=ROOT)
    assert r_z72["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
    assert "HOLD_INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD" in r_z72["holds"]
    d72 = r_z72["stress_ap1903_regimes"]["er_stress_tg_or_tm"]["lineages"]["delta"]
    assert d72["ideal_sveh_72h_adjudication"] == "INDETERMINATE_INTERVAL_STRADDLING_CAP_UNDER_CONTROL_HOLD"
    assert d72["recomputed_l_surv_72h_ideal_sveh_lower"] == "0"
    assert abs(float(d72["recomputed_u_surv_72h_ideal_sveh_upper"]) - 0.00368208) < 1e-6

    # ------------------------------------------------------------------
    # M2: Direct-mode exact-interval sampling-model qualifier (zero assumption-free wording!)
    # ------------------------------------------------------------------
    exp_qual = (
        "DIRECT_EXACT_BINOMIAL_RATIO_WITHOUT_INDIRECT_SURVIVAL_INEQUALITY_CONDITIONAL_ON_REPRESENTATIVE_PAIRED_ALIQUOTS"
    )
    cvb_per = r_alq_pass["stress_ap1903_regimes"]["active_or_persistent_cvb4_infection"]["lineages"]["pericyte"]
    assert cvb_per["estimand2_denominator_mode"] == exp_qual
    assert cvb_per["estimand2_sampling_model_qualifier"] == exp_qual
    assert "assumption_free" not in json.dumps(cvb_per).lower()
    assert "assumption-free" not in json.dumps(cvb_per).lower()
    assert "representative paired aliquots" in cvb_per["estimand2_identifiability_assumption"].lower()

    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "HOLD_MISSING_ARCHIVED_LEGACY_PAYLOAD_FOR_COMPOSITE_RELEASE" in proto_txt
    assert "HOLD_NON_SAME_ALIQUOT_UNVERIFIED_COUNT_RECONCILIATION" in proto_txt
    assert exp_qual in proto_txt
    assert "assumption-free" not in proto_txt.lower()
    assert "assumption_free" not in proto_txt.lower()


def test_47_r08_iip0041_closure(tmp_path: Path) -> None:
    """IIP-0041 R08 Final Closure (B1, B2, M1, M2):
    - B1: Alternate manifest alias (`lot_to_bank_manifest`) canonical digest binding + unified
          hierarchy and global WCB-to-MCB parentage validation across BOTH cohort payloads and
          external VERIFIED_LOT_TO_BANK_MANIFEST records (rejecting overlapping conflicts,
          widening/extra alias claims, unrecognized extra manifest aliases, and combined W0 -> {M0, M1}
          parentage violations with changed cohort_canonical_sha256, lot_bank_hierarchy_valid=False,
          lot_to_wcb_manifest_verified=False, and null deff/n_eff/k_eff).
    - B2: All-disposition raw PARALLEL_CMC_READINESS_LEDGER ancestry reconciliation against
          VERIFIED_LOT_TO_BANK_MANIFEST and unified WCB-to-MCB parentage tree: clinically infused
          primary & rescue lots MUST present matching independent verified ancestry; non-infused
          rows (RELEASED_UNINFUSED, FAILED_RELEASE) are optional in the verified manifest but MUST NOT
          contradict lot_id -> mcb_id, lot_id -> wcb_id, or wcb_id -> mcb_id.
    - M1: Gate 28-B display formatting immune to float OverflowError on finite MFI inputs (rejecting
          ratios > 1000.0% fail-closed with OUT_OF_ASSAY_RANGE_MFI_RETENTION under all Decimal traps
          and tight caller Emax bounds, returning strict-JSON-serializable dicts).
    - M2: Course-equivalent weighted unit `infused_primary_course_equivalents_per_released_lot`
          surfaced consistently on `p_infuse_given_released` across verifier, side contract, protocol
          doc, and DEC-120."""
    import decimal as _dec

    def _check(cond: bool, msg: str) -> None:
        if not cond:
            raise AssertionError(msg)

    root = _resolve_repo_root()
    v36 = _load_v36_r07("openislet_v36_r08_closure")
    cstore = tmp_path / "r08_gate28a_store.json"

    # ------------------------------------------------------------------
    # B1: Balanced 60-recipient cohort (L00 -> W0 -> M0) + alternate alias attacks
    # ------------------------------------------------------------------
    bal60: list[dict[str, Any]] = []
    mcb_map: dict[str, str] = {}
    wcb_map: dict[str, str] = {"L00": "W0"}
    for g in range(15):
        lid = f"L{g:02d}"
        mid = f"M{g // 5}"
        mcb_map[lid] = mid
        for r in range(4):
            rec: dict[str, Any] = {
                "recipient_id": f"R08-{g:02d}-{r}",
                "lot_id": lid,
                "mcb_id": mid,
                "followup_months": 12.0,
                "met_c2b_criteria": True, **_SYNTHETIC_H1,
                "intercurrent_event": "NONE",
            }
            if g == 0:
                rec["wcb_id"] = "W0"
            bal60.append(rec)

    p_base, base_recs = v36.build_valid_gate28a_reference_bundle(
        cstore, bal60, cohort_id="COHORT-R08-T47-BASE", lot_to_mcb_manifest=mcb_map, lot_to_wcb_manifest=wcb_map
    )
    r_base = v36.evaluate_gate28a_h1_promotion(p_base, trusted_clinical_store=cstore)
    _check(r_base["status"] == "PROMOTE_H1_88_TO_90" and r_base["promotion_authorized"] is True, f"B1 base: {r_base}")
    _check(r_base["lot_bank_hierarchy_valid"] is True and r_base["lot_to_wcb_manifest_verified"] is True, f"B1 base hier: {r_base}")
    _check(abs(r_base["n_eff"] - 39.215686) < 1e-5, f"B1 base n_eff: {r_base}")

    # B1a: Adding L05 -> W0 -> M1 solely in cohort lot_to_bank_manifest changes canonical digest AND fails closed
    p_alias = copy.deepcopy(p_base)
    p_alias["lot_to_bank_manifest"] = {
        lid: ({"mcb_id": mid, "wcb_id": "W0"} if lid == "L05" else mid)
        for lid, mid in mcb_map.items()
    }
    r_alias = v36.evaluate_gate28a_h1_promotion(p_alias, trusted_clinical_store=cstore)
    _check(r_alias["cohort_canonical_sha256"] != r_base["cohort_canonical_sha256"], "B1a digest unchanged!")
    _check(r_alias["status"] == "HOLD_H1_AT_88PCT" and r_alias["promotion_authorized"] is False, f"B1a status: {r_alias}")
    _check(r_alias["lot_bank_hierarchy_valid"] is False and r_alias["lot_to_wcb_manifest_verified"] is False, f"B1a hier: {r_alias}")
    _check(r_alias["deff"] is None and r_alias["n_eff"] is None and r_alias["k_eff"] is None, f"B1a cluster stats: {r_alias}")
    _check(any("CONFLICTING_BANK_MANIFEST_ALIASES" in fr for fr in r_alias["failure_reasons"]), f"B1a alias code: {r_alias}")
    _check(any("NON_UNIQUE_WCB_PARENTAGE" in fr for fr in r_alias["failure_reasons"]), f"B1a parentage code: {r_alias}")

    # B1b: Same L05 -> W0 -> M1 hidden in external VERIFIED_LOT_TO_BANK_MANIFEST fails closed with null cluster stats
    bad_mrec = copy.deepcopy(base_recs["verified_lot_to_bank_manifest"])
    bad_mrec["lot_to_bank_manifest"] = copy.deepcopy(p_alias["lot_to_bank_manifest"])
    bad_mrec["record_sha256"] = v36.compute_gate28a_record_sha256(bad_mrec)
    v36.write_gate28a_trusted_clinical_store(
        cstore, verified_lot_to_bank_manifests=[bad_mrec], store_authority_id="OPENISLET_CLINICAL_ADJUDICATION_BOARD_V1"
    )
    p_store_alias = copy.deepcopy(p_base)
    p_store_alias["clinical_store_refs"]["verified_lot_to_bank_manifest_sha256"] = bad_mrec["record_sha256"]
    r_store_alias = v36.evaluate_gate28a_h1_promotion(p_store_alias, trusted_clinical_store=cstore)
    _check(r_store_alias["status"] == "HOLD_H1_AT_88PCT" and r_store_alias["promotion_authorized"] is False, f"B1b status: {r_store_alias}")
    _check(r_store_alias["lot_bank_hierarchy_valid"] is False and r_store_alias["lot_to_wcb_manifest_verified"] is False, f"B1b hier: {r_store_alias}")
    _check(r_store_alias["deff"] is None and r_store_alias["n_eff"] is None and r_store_alias["k_eff"] is None, f"B1b stats: {r_store_alias}")
    _check(any("NON_UNIQUE_WCB_PARENTAGE" in fr for fr in r_store_alias["failure_reasons"]), f"B1b reason: {r_store_alias}")

    # B1c: Post-attestation exact alias addition invalidates attestations via changed digest; freshly attested exact alias promotes!
    p_post_exact = copy.deepcopy(p_base)
    p_post_exact["lot_to_bank_manifest"] = copy.deepcopy(mcb_map)
    r_post_exact = v36.evaluate_gate28a_h1_promotion(p_post_exact, trusted_clinical_store=cstore)
    _check(r_post_exact["cohort_canonical_sha256"] != r_base["cohort_canonical_sha256"], "B1c post exact digest unchanged!")
    _check(r_post_exact["promotion_authorized"] is False and r_post_exact["prespecification_attestation_verified"] is False, f"B1c post: {r_post_exact}")

    p_fresh_exact, _ = v36.build_valid_gate28a_reference_bundle(
        cstore,
        bal60,
        cohort_id="COHORT-R08-T47-FRESH-ALIAS",
        lot_to_mcb_manifest=mcb_map,
        lot_to_wcb_manifest=wcb_map,
        lot_to_bank_manifest=copy.deepcopy(mcb_map),
    )
    r_fresh_exact = v36.evaluate_gate28a_h1_promotion(p_fresh_exact, trusted_clinical_store=cstore)
    _check(r_fresh_exact["status"] == "PROMOTE_H1_88_TO_90" and r_fresh_exact["promotion_authorized"] is True, f"B1c fresh: {r_fresh_exact}")

    # B1d: Unrecognized manifest alias key fails closed and changes digest
    p_unrec = copy.deepcopy(p_base)
    p_unrec["bank_manifest"] = copy.deepcopy(mcb_map)
    r_unrec = v36.evaluate_gate28a_h1_promotion(p_unrec, trusted_clinical_store=cstore)
    _check(r_unrec["cohort_canonical_sha256"] != r_base["cohort_canonical_sha256"], "B1d digest unchanged!")
    _check(r_unrec["lot_bank_hierarchy_valid"] is False and r_unrec["deff"] is None and r_unrec["promotion_authorized"] is False, f"B1d: {r_unrec}")
    _check(any("UNRECOGNIZED_BANK_MANIFEST_ALIAS" in fr for fr in r_unrec["failure_reasons"]), f"B1d reason: {r_unrec}")

    # ------------------------------------------------------------------
    # B2: All-disposition raw PARALLEL_CMC_READINESS_LEDGER ancestry reconciliation
    # (5 MCBs on 59/60 positive control so matched rescue clears moderate ICC)
    # ------------------------------------------------------------------
    resc60 = [
        {**r, "mcb_id": f"M{int(r['lot_id'][1:]) // 3}"}
        for r in copy.deepcopy(bal60)
    ]
    resc60[0]["intercurrent_event"] = "RESCUE_REPEAT_INFUSION"
    resc60[0]["rescue_infusion_occurred"] = True
    resc60[0]["rescue_lot_id"] = "L_RESC_01"
    mcb_map_5 = {f"L{lot:02d}": f"M{lot // 3}" for lot in range(15)}
    mcb_resc = dict(mcb_map_5, L_RESC_01="M0")
    cmc_resc_ok = v36._derive_reconciling_cmc_lot_ledger_from_recipients(resc60, mcb_resc, lot_to_wcb_manifest=wcb_map)

    # Positive control: rescue lot M0 matches verified manifest M0 -> PROMOTE
    p_resc_ok, _ = v36.build_valid_gate28a_reference_bundle(
        cstore, resc60, cohort_id="COHORT-R08-T47-RESC-OK", lot_to_mcb_manifest=mcb_resc, lot_to_wcb_manifest=wcb_map, parallel_cmc_lot_ledger=cmc_resc_ok
    )
    r_resc_ok = v36.evaluate_gate28a_h1_promotion(p_resc_ok, trusted_clinical_store=cstore)
    _check(r_resc_ok["status"] == "PROMOTE_H1_88_TO_90" and r_resc_ok["parallel_cmc_ledger_verified"] is True, f"B2 rescue ok: {r_resc_ok}")

    # Conflict: rescue lot M0 in verified manifest vs M1 in raw CMC -> HOLD + null cluster stats
    cmc_resc_bad = copy.deepcopy(cmc_resc_ok)
    for row in cmc_resc_bad:
        if row["lot_id"] == "L_RESC_01":
            row["mcb_id"] = "M1"
    p_resc_bad, _ = v36.build_valid_gate28a_reference_bundle(
        cstore, resc60, cohort_id="COHORT-R08-T47-RESC-BAD", lot_to_mcb_manifest=mcb_resc, lot_to_wcb_manifest=wcb_map, parallel_cmc_lot_ledger=cmc_resc_bad
    )
    r_resc_bad = v36.evaluate_gate28a_h1_promotion(p_resc_bad, trusted_clinical_store=cstore)
    _check(r_resc_bad["status"] == "HOLD_H1_AT_88PCT" and r_resc_bad["promotion_authorized"] is False, f"B2 rescue bad: {r_resc_bad}")
    _check(r_resc_bad["parallel_cmc_ledger_verified"] is False and r_resc_bad["lot_bank_hierarchy_valid"] is False, f"B2 rescue bad flags: {r_resc_bad}")
    _check(r_resc_bad["deff"] is None and r_resc_bad["n_eff"] is None and r_resc_bad["k_eff"] is None, f"B2 rescue bad stats: {r_resc_bad}")
    _check(any("CMC_ROW_ANCESTRY_CONFLICTS_WITH_VERIFIED_MANIFEST" in fr for fr in r_resc_bad["failure_reasons"]), f"B2 rescue bad reason: {r_resc_bad}")

    # Missing: rescue lot omitted from VERIFIED_LOT_TO_BANK_MANIFEST -> HOLD + null cluster stats
    p_resc_miss, _ = v36.build_valid_gate28a_reference_bundle(
        cstore, resc60, cohort_id="COHORT-R08-T47-RESC-MISS", lot_to_mcb_manifest=mcb_map_5, lot_to_wcb_manifest=wcb_map, parallel_cmc_lot_ledger=cmc_resc_ok
    )
    r_resc_miss = v36.evaluate_gate28a_h1_promotion(p_resc_miss, trusted_clinical_store=cstore)
    _check(r_resc_miss["status"] == "HOLD_H1_AT_88PCT" and r_resc_miss["parallel_cmc_ledger_verified"] is False, f"B2 rescue miss: {r_resc_miss}")
    _check(r_resc_miss["lot_bank_hierarchy_valid"] is False and r_resc_miss["deff"] is None, f"B2 rescue miss hier: {r_resc_miss}")
    _check(any("CMC_INFUSED_LOT_MISSING_FROM_VERIFIED_MANIFEST" in fr for fr in r_resc_miss["failure_reasons"]), f"B2 rescue miss reason: {r_resc_miss}")

    # Non-infused RELEASED_UNINFUSED & FAILED_RELEASE rows: consistent absent from manifest promotes; conflicting MCB or WCB tree fails closed!
    cmc_noninf_ok = v36._derive_reconciling_cmc_lot_ledger_from_recipients(bal60, mcb_map) + [
        {"lot_id": "L_UNINF_OK", "mcb_id": "M0", "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_UNINFUSED", "planned_doses_n": 1, "infused_doses_n": 0, "c2b_responder_doses_n": 0, "recipient_ids": [], "recipient_outcomes": {}},
        {"lot_id": "L_FAIL_OK", "mcb_id": "M1", "lot_type": "SINGLE_RECIPIENT", "disposition": "FAILED_RELEASE", "planned_doses_n": 1, "infused_doses_n": 0, "c2b_responder_doses_n": 0, "recipient_ids": [], "recipient_outcomes": {}},
    ]
    p_noninf_ok, _ = v36.build_valid_gate28a_reference_bundle(
        cstore, bal60, cohort_id="COHORT-R08-T47-NONINF-OK", lot_to_mcb_manifest=mcb_map, lot_to_wcb_manifest=wcb_map, parallel_cmc_lot_ledger=cmc_noninf_ok
    )
    r_noninf_ok = v36.evaluate_gate28a_h1_promotion(p_noninf_ok, trusted_clinical_store=cstore)
    _check(r_noninf_ok["status"] == "PROMOTE_H1_88_TO_90" and r_noninf_ok["parallel_cmc_ledger_verified"] is True, f"B2 noninf ok: {r_noninf_ok}")

    for disp_lbl, bad_lid, bad_disp in (("uninfused", "L_UNINF_01", "RELEASED_UNINFUSED"), ("failed", "L_FAIL_01", "FAILED_RELEASE")):
        mcb_ov = dict(mcb_map, **{bad_lid: "M0"})
        cmc_ov = v36._derive_reconciling_cmc_lot_ledger_from_recipients(bal60, mcb_ov) + [
            {"lot_id": bad_lid, "mcb_id": "M1", "lot_type": "SINGLE_RECIPIENT", "disposition": bad_disp, "planned_doses_n": 1, "infused_doses_n": 0, "c2b_responder_doses_n": 0, "recipient_ids": [], "recipient_outcomes": {}},
        ]
        p_ov, _ = v36.build_valid_gate28a_reference_bundle(
            cstore, bal60, cohort_id=f"COHORT-R08-T47-{disp_lbl.upper()}-CONF", lot_to_mcb_manifest=mcb_ov, lot_to_wcb_manifest=wcb_map, parallel_cmc_lot_ledger=cmc_ov
        )
        r_ov = v36.evaluate_gate28a_h1_promotion(p_ov, trusted_clinical_store=cstore)
        _check(r_ov["status"] == "HOLD_H1_AT_88PCT" and r_ov["parallel_cmc_ledger_verified"] is False, f"B2 {disp_lbl}: {r_ov}")
        _check(r_ov["lot_bank_hierarchy_valid"] is False and r_ov["deff"] is None, f"B2 {disp_lbl} hier: {r_ov}")
        _check(any("CMC_ROW_ANCESTRY_CONFLICTS_WITH_VERIFIED_MANIFEST" in fr for fr in r_ov["failure_reasons"]), f"B2 {disp_lbl} reason: {r_ov}")

    cmc_wcb_bad = v36._derive_reconciling_cmc_lot_ledger_from_recipients(bal60, mcb_map) + [
        {"lot_id": "L_UNINF_WCB", "mcb_id": "M1", "wcb_id": "W0", "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_UNINFUSED", "planned_doses_n": 1, "infused_doses_n": 0, "c2b_responder_doses_n": 0, "recipient_ids": [], "recipient_outcomes": {}},
    ]
    p_wcb_bad, _ = v36.build_valid_gate28a_reference_bundle(
        cstore, bal60, cohort_id="COHORT-R08-T47-WCB-TREE-BAD", lot_to_mcb_manifest=mcb_map, lot_to_wcb_manifest=wcb_map, parallel_cmc_lot_ledger=cmc_wcb_bad
    )
    r_wcb_bad = v36.evaluate_gate28a_h1_promotion(p_wcb_bad, trusted_clinical_store=cstore)
    _check(r_wcb_bad["status"] == "HOLD_H1_AT_88PCT" and r_wcb_bad["parallel_cmc_ledger_verified"] is False and r_wcb_bad["deff"] is None, f"B2 wcb tree: {r_wcb_bad}")
    _check(any("NON_UNIQUE_WCB_PARENTAGE" in fr for fr in r_wcb_bad["failure_reasons"]), f"B2 wcb tree reason: {r_wcb_bad}")

    # ------------------------------------------------------------------
    # M1: Gate 28-B overflow-immune MFI display formatting on extreme finite inputs
    # ------------------------------------------------------------------
    qstore = tmp_path / "r08_gate28b_qstore.json"
    p_28b, _ = v36.build_valid_gate28b_reference_bundle(store_path=qstore, l2v3_broken=True)
    for lbl_m1, t0v, d90v in (("decimal_1e402", Decimal("1e-200"), Decimal("1e200")), ("float_1e402", 1e-200, 1e200)):
        p_ext = copy.deepcopy(p_28b)
        p_ext["copy1_monoallelic"]["t0_mfi"] = t0v
        p_ext["copy1_monoallelic"]["day90_mfi"] = d90v
        p_ext["copy1_monoallelic"].pop("day90_mfi_retention_pct_vs_t0", None)
        with _dec.localcontext() as ctx:
            ctx.prec = 4
            ctx.Emax = 5
            ctx.Emin = -5
            for sig in (_dec.Inexact, _dec.Rounded, _dec.Subnormal, _dec.Clamped, _dec.Underflow):
                ctx.traps[sig] = True
            r_ext = v36.evaluate_ciita_locus2_arbitration(p_ext, trusted_qualification_store=qstore)
        _check(r_ext["status"] == "FAIL_OR_PENDING" and r_ext["full_promotion_authorized"] is False, f"M1 {lbl_m1}: {r_ext}")
        _check(r_ext["bound_identity"]["derived_day90_mfi_retention_pct"]["copy1_monoallelic"] is None, f"M1 {lbl_m1} derived: {r_ext}")
        _check(any("OUT_OF_ASSAY_RANGE_MFI_RETENTION" in r for r in r_ext["reasons"]), f"M1 {lbl_m1} reason: {r_ext}")
        v36.load_strict_json_text(json.dumps(r_ext), f"r08_m1_{lbl_m1}")

    # ------------------------------------------------------------------
    # M2 & R08 pins across CMC output, side contract, protocol doc, and pinned receipt
    # ------------------------------------------------------------------
    cmc_pool = v36.evaluate_cmc_attempted_lot_readiness([
        {"lot_id": "P-1", "mcb_id": "M0", "lot_type": "MULTI_LOT_COURSE_PRIMARY", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"RP1": 1},
         "course_id": "CP-1", "primary_lot_id": "P-1", "course_lot_ids": ["P-1", "P-2"]},
        {"lot_id": "P-2", "mcb_id": "M0", "lot_type": "MULTI_LOT_COURSE_CONSTITUENT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "recipient_outcomes": {"RP1": 1},
         "course_id": "CP-1", "primary_lot_id": "P-1", "course_lot_ids": ["P-1", "P-2"]},
    ])
    _check(cmc_pool["p_infuse_given_released"] == 0.5, f"M2 pool rate: {cmc_pool}")
    _check(cmc_pool["p_infuse_given_released_unit"] == "infused_primary_course_equivalents_per_released_lot", f"M2 unit: {cmc_pool}")

    sc_path = root / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    sc_sha = hashlib.sha256(sc_path.read_bytes()).hexdigest()
    sc = json.loads(sc_path.read_text(encoding="utf-8"))
    doc = (root / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    pinned = json.loads(
        (root / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8")
    )

    _check(sc["remediation_round"] == "R13", f"R11 sc round: {sc['remediation_round']}")
    _check(sc_sha == v36.PINNED_SIDE_CONTRACT_SHA256, f"R08 sc sha mismatch: {sc_sha}")
    _check(sc["executable_stage0_gates"]["Gate_28_A"]["p_infuse_given_released_unit"] == "infused_primary_course_equivalents_per_released_lot", "M2 sc unit")
    _check(sc["executable_stage0_gates"]["Gate_28_A"]["alternate_manifest_aliases_canonicalized_in_digest_and_unified_validator"] is True, "B1 sc flag")
    _check(sc["executable_stage0_gates"]["Gate_28_A"]["raw_cmc_ancestry_reconciled_across_all_dispositions"] is True, "B2 sc flag")
    _check(sc["executable_stage0_gates"]["Gate_28_B"]["display_formatting_overflow_immune"] is True, "M1 sc flag")

    _check("CONFLICTING_BANK_MANIFEST_ALIASES" in doc, "doc B1 missing")
    _check("CMC_ROW_ANCESTRY_CONFLICTS_WITH_VERIFIED_MANIFEST" in doc, "doc B2a missing")
    _check("CMC_INFUSED_LOT_MISSING_FROM_VERIFIED_MANIFEST" in doc, "doc B2b missing")
    _check("OUT_OF_ASSAY_RANGE_MFI_RETENTION" in doc, "doc M1 missing")
    _check("infused primary-course equivalents per released lot" in doc, "doc M2 missing")

    _check(pinned["remediation_stage"] == "R13", f"R11 pinned stage: {pinned['remediation_stage']}")
    _check(pinned["side_contract_sha256"] == sc_sha, "R08 pinned sc sha mismatch")
    _check(pinned["side_contract_pin_verified"] is True, "R08 pinned sc pin flag")
    _check(pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70, f"R11 pinned g28a: {pinned['gate_28a_and_cmc_unit_tests']['total_cases']}")
    _check(pinned["locus2_arbitration_unit_tests"]["total_cases"] == 61, f"R08 pinned arb: {pinned['locus2_arbitration_unit_tests']['total_cases']}")
    _check(pinned["domain_and_ceiling_guard_unit_tests"]["total_negative_tests"] == 7, "R08 pinned domain")


def test_48_r08_iip0042_closure() -> None:
    """Round-08 Co-Aligned Final Closure for IIP-0042 / DEC-121:
    - XREACT B1: Contradictory same-run positive controls invalidate conflicted (lot_id, plate_or_run_id)
      BEFORE biological adjudication in BOTH orders ([pass, zero-CD3] and [zero-CD3, pass] -> HOLD_INVALID);
      separate valid failing run/lot preserves fail-first biological FAIL; duplicate observation rows order-independent.
    - XREACT B2: Global controls.normal_rabbit_igg_isotype_valid=False invalidates inheriting rows so they emit
      HOLD_INVALID_OR_INCOMPLETE_ASSAY (NEVER bio FAIL), unless a lot/row explicitly supplies valid independent
      matched-IgG provenance (independent_matched_igg_isotype_valid=True + non-empty independent_matched_igg_isotype_lot_id).
    - Shared SHIELD B3/B4/B5: Order-independent two-pass canonical key uniqueness across all 5 lists,
      fixed/pre-exclusion multiplicity denominator N_alpha_family (6-donor & 10-donor corrupt-U95 & planned_t1d_donor_family_n
      counterexamples + genuine 9/60 FAIL), mandatory typed T1D donor eligibility (HEALTHY_CONTROL_* rejected even with
      forged booleans; ineligible 15/60 excluded from bio FAIL without shrinking N_alpha_family).
    - Markdown parity & M1/M2 wording: v37 rejects '< 3' post-noun batch reversal ('as low as two') and reversed en-dash
      1JK8 crystal conflation; primary strategy (Track A) / first adjudicated gate (XREACT) / 11 primary publication records.
    """
    import ast as _ast
    import copy
    import json
    import subprocess
    import sys

    v37 = _load_mod(
        ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py",
        "v37_r08_closure",
    )
    v39 = _load_mod(
        ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py",
        "v39_r08_closure",
    )

    # 1. Self-test counts: 46 XREACT + 60 SHIELD (synchronized identically with v39)
    st_x = v37.run_gate30_atg_xreact_decision_table_self_tests()
    st_s37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st_s39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st_x["all_passed"] is True and st_x["total_cases"] == 74
    assert st_s37 == st_s39 and st_s37["all_passed"] is True and st_s37["total_cases"] == 104

    # 2. XREACT B1: Sol exact contradictory same-run positive controls in BOTH orders -> HOLD_INVALID!
    valid_ctrl = v37.build_valid_xreact_controls()
    lot_b_adv = v37.build_valid_xreact_lot("LOT-B", c3d_values=[20.0] * 6)
    pass_ctrl_b = dict(lot_b_adv["lot_positive_controls"])
    zero_ctrl_b = dict(pass_ctrl_b, cd3_pos_ctrl_pct=0.0)

    lot_b_pf = copy.deepcopy(lot_b_adv)
    lot_b_pf["lot_positive_controls"] = [pass_ctrl_b, zero_ctrl_b]
    lot_b_fp = copy.deepcopy(lot_b_adv)
    lot_b_fp["lot_positive_controls"] = [zero_ctrl_b, pass_ctrl_b]

    r_b1_pf = v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_pf]})
    r_b1_fp = v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_fp]})
    assert r_b1_pf["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_b1_fp["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_b1_pf["per_lot_verdicts"]["LOT-B"]["covered_positive_control_run_ids"] == []
    assert r_b1_fp["per_lot_verdicts"]["LOT-B"]["covered_positive_control_run_ids"] == []
    assert r_b1_pf["per_lot_verdicts"]["LOT-B"]["conflicted_or_invalid_positive_control_run_ids"] == [pass_ctrl_b["plate_or_run_id"]]
    # Separate valid failing lot still dominates via fail-first FAIL!
    r_b1_sep = v37.evaluate_gate30_atg_xreact({
        "controls": valid_ctrl,
        "lots": [v37.build_valid_xreact_lot("LOT-A", c3d_values=[20.0] * 6), lot_b_pf],
    })
    assert r_b1_sep["verdict"] == "FAIL"

    # 3. XREACT B2: Sol exact global normal_rabbit_igg_isotype_valid=False -> HOLD_INVALID unless independent provenance!
    ctrl_igg_false = dict(valid_ctrl, normal_rabbit_igg_isotype_valid=False)
    r_b2_hold = v37.evaluate_gate30_atg_xreact({
        "controls": ctrl_igg_false,
        "lots": [v37.build_valid_xreact_lot("LOT-A"), copy.deepcopy(lot_b_adv)],
    })
    assert r_b2_hold["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_b2_hold["global_matched_igg_isotype_valid"] is False

    lot_b_ind_ok = copy.deepcopy(lot_b_adv)
    lot_b_ind_ok["independent_matched_igg_isotype_valid"] = True
    lot_b_ind_ok["independent_matched_igg_isotype_lot_id"] = "IND-RABBIT-IGG-LOT-B-R08"
    lot_b_ind_ok["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control(
            "LOT-B",
            lot_b_ind_ok["lot_positive_controls"]["plate_or_run_id"],
            "IND-RABBIT-IGG-LOT-B-R08",
        )
    ]
    r_b2_fail = v37.evaluate_gate30_atg_xreact({
        "controls": ctrl_igg_false,
        "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_ind_ok],
    })
    assert r_b2_fail["verdict"] == "FAIL"

    lot_b_ind_missing_id = copy.deepcopy(lot_b_adv)
    lot_b_ind_missing_id["independent_matched_igg_isotype_valid"] = True
    r_b2_incomplete = v37.evaluate_gate30_atg_xreact({
        "controls": ctrl_igg_false,
        "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_ind_missing_id],
    })
    assert r_b2_incomplete["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # 4. Shared SHIELD B3, B4, B5 direct probes on v37
    base_s = v37.build_valid_shield_spr_observation()
    adv_dq25 = copy.deepcopy(base_s["on_target_analytes"][0])
    adv_dq25["ic50_l95_nm"] = 650.0
    adv_dq25["ic50_u95_nm"] = 800.0
    c_dup_pf = copy.deepcopy(base_s)
    c_dup_pf["on_target_analytes"].append(copy.deepcopy(adv_dq25))
    c_dup_fp = copy.deepcopy(base_s)
    c_dup_fp["on_target_analytes"].insert(0, copy.deepcopy(adv_dq25))
    assert v37.evaluate_gate30_shield_spr(c_dup_pf)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert v37.evaluate_gate30_shield_spr(c_dup_fp)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    c6 = v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0, 0, 0, 0))
    for d in c6["tcell_blockade_and_apc_cytotoxicity_donors"][3:]:
        d["apc_cytotoxicity_u95_pct"] = 99.0
    r6 = v37.evaluate_gate30_shield_spr(c6)
    assert r6["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert r6["derived_summary"]["bonferroni_family_denominator_n"] == 6
    assert abs(r6["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 4.860846) <= 1e-4

    c10 = v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0, 0, 0, 0, 0, 0, 0, 0))
    for d in c10["tcell_blockade_and_apc_cytotoxicity_donors"][3:]:
        d["apc_cytotoxicity_u95_pct"] = 99.0
    r10 = v37.evaluate_gate30_shield_spr(c10)
    assert r10["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert r10["derived_summary"]["bonferroni_family_denominator_n"] == 10
    assert abs(r10["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 4.453243) <= 1e-4

    c_hc = copy.deepcopy(base_s)
    for i_h, d in enumerate(c_hc["tcell_blockade_and_apc_cytotoxicity_donors"], start=1):
        d["donor_id"] = f"HEALTHY_CONTROL_{i_h}"
        d["t1d_diagnosis_confirmed"] = False
        d["donor_clinical_cohort"] = "HEALTHY_CONTROL"
    assert v37.evaluate_gate30_shield_spr(c_hc)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # 5. v37 GATE-30 Markdown alignment parity + M1/M2 wording checks
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    sc37 = json.loads((ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    assert v37.verify_gate30_protocol_markdown_alignment(doc37_txt)["no_lt3_batch_contradiction"] is True
    idx_23 = doc37_txt.index("### 2.3")
    for bad_line in (
        "For each component, the number of linked passing expression batches may be as low as two.",
        "The 15-residue wild-type insulin B:9\u201323 peptide was crystallized in PDB 1JK8.",
    ):
        bad_doc = doc37_txt[:idx_23] + "- " + bad_line + "\n\n" + doc37_txt[idx_23:]
        caught = False
        try:
            v37.verify_gate30_protocol_markdown_alignment(bad_doc)
        except RuntimeError:
            caught = True
        assert caught, f"v37 failed to reject GATE-30 prose contradiction: {bad_line}"

    assert "primary strategy" in sc37["locked_owner_policy"]["primary_track_a_sequence"].lower()
    assert "first adjudicated gate" in sc37["locked_owner_policy"]["primary_track_a_sequence"].lower()
    assert sc37["locked_owner_policy"]["ring1_evidence_increment_summary"]["primary_publication_records_added"] == 11

    # 6. Subprocess verification under BOTH -B and -O -B (zero bare assert statements inside subprocess!)
    probe_src = (
        "import importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "sp = importlib.util.spec_from_file_location('v37', root / 'scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py')\n"
        "v37 = importlib.util.module_from_spec(sp); sp.loader.exec_module(v37)\n"
        "sx = v37.run_gate30_atg_xreact_decision_table_self_tests()\n"
        "ss = v37.run_gate30_shield_spr_decision_table_self_tests()\n"
        "if not (sx['all_passed'] is True and sx['total_cases'] == 74):\n"
        "    raise RuntimeError(f'XREACT self-test count mismatch: {sx}')\n"
        "if not (ss['all_passed'] is True and ss['total_cases'] == 104):\n"
        "    raise RuntimeError(f'SHIELD self-test count mismatch: {ss}')\n"
        "print('R08_V37_OK')\n"
    )
    assert sum(1 for n in _ast.walk(_ast.parse(probe_src)) if isinstance(n, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", probe_src],
            cwd=str(ROOT),
            env={**__import__("os").environ, "PYTHONDONTWRITEBYTECODE": "1"},
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R08_V37_OK" in proc.stdout


def test_49_r08_iip0043_closure(tmp_path: Path) -> None:
    """Round-08 Final Closure for IIP-0043 (B1, B2, M1):
    - B1: Direct composite bank envelope validation and archived composite bank envelope validation
      are 100% aligned through the shared `validate_canonical_composite_envelope` validator and live
      composite bank replay across BOTH store layouts (`registry.json` and directory store) and
      BOTH Python interpreter modes (`-B` and `-O -B`). Both archived counterexamples — conflicting
      `qualification_tier="BANK_QUALIFICATION"` with `operational_tier="LOT_RELEASE_SURROGATE"`, and
      alias-only `product_variant` missing canonical top-level `product_variant_id` — plus flipped
      top-level `qualification_tier`, nested `gate0v_wholegraft_payload.operational_tier`, and
      standalone plain whole-graft archives with conflicting `operational_tier` / alias-only MUST
      fail closed (exit 2) identically to direct submission with `HOLD_ARCHIVED_BANK_ENVELOPE_MISMATCH`
      and `archived_bank_payload_live_revalidation_passed=False`.
    - B2: `NW-08` (`dispatch_and_solve_nw08_measured_ocr`) NEVER emits a release `PASS` below the
      canonical `15.0 mmHg` oxygen floor — including both near-floor and elevated-baseline Route-2
      overrides (`R2_DZ40` at `p_bed=32.0`, `base=2.0`, `meas=2.099752752324571`, `SE=0` ->
      `14.9897536 mmHg < 15.0 -> FAIL`, and default `p_bed=40.0`, `base=5.0`, `meas=10.0`, `SE=0` ->
      `13.1032141 mmHg < 15.0 -> FAIL`) — agreeing 100% with forced native 3D FVM solves
      (`always_solve_3d=True`) while retaining the provably monotone zero-increase canonical fast-path.
    - M1: Exact outward-Decimal paired ratio bounds (`u_ratio` and `l_ratio`) are explicitly labeled
      as separate directional (one-sided) confidence statements at `1 - (alpha_treated + alpha_veh)`
      each (`DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM`) across helper output, live
      Gate 0V-Kill budgets, pinned receipt, protocol doc, and `DEC-122`."""
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "r08_v38_closure")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "r08_comp_closure")
    wc = _load_mod("scripts/wetlab_contract.py", "r08_wc_closure")

    pvid = "ISLET1_A4_ARM1B"
    mcb_id = "MCB-ISLET1-A-R08"
    bank_lot = "BANK-R08-001"
    clin_lot = "LOT-R08-CLIN-001"

    # ------------------------------------------------------------------
    # B1: Direct vs Archived Composite Bank Envelope Parity (BOTH layouts, -B and -O -B)
    # ------------------------------------------------------------------
    leg_bank = comp.build_legacy_complete_stage0_observations(lot_id=bank_lot, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_bank = v38.build_passing_reference_payload(
        lot_id=bank_lot,
        mcb_id=mcb_id,
        product_variant_id=pvid,
        qualification_tier="BANK_QUALIFICATION",
        openislet_root=ROOT,
    )
    base_bank_bundle = comp._make_composite_bundle(bank_lot, mcb_id, pvid, leg_bank, g0v_bank)
    base_bank_res = comp.evaluate_composite_clinical_release(
        base_bank_bundle,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert base_bank_res["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    base_bank_rec = base_bank_res["authenticated_bank_qualification_record"]
    assert base_bank_rec is not None

    leg_clin = comp.build_legacy_complete_stage0_observations(lot_id=clin_lot, mcb_id=mcb_id, product_variant_id=pvid)

    def _mut_nested_g0v_op(doc: dict[str, Any]) -> None:
        doc["gate0v_wholegraft_payload"]["operational_tier"] = "LOT_RELEASE_SURROGATE"
        doc["gate0v_wholegraft_payload"]["payload_sha256"] = v38.compute_canonical_lot_sha256(
            doc["gate0v_wholegraft_payload"]
        )

    parity_cases = (
        (
            "conflicting_archived_tier_fields",
            lambda d: d.update(qualification_tier="BANK_QUALIFICATION", operational_tier="LOT_RELEASE_SURROGATE"),
            "HOLD_COMPOSITE_OPERATIONAL_TIER_MISMATCH",
        ),
        (
            "missing_required_archived_product_variant_id",
            lambda d: d.__setitem__("product_variant", d.pop("product_variant_id")),
            "HOLD_COMPOSITE_MISSING_TOP_PRODUCT_VARIANT_ID",
        ),
        (
            "conflicting_top_qualification_tier",
            lambda d: d.update(qualification_tier="LOT_RELEASE_SURROGATE", operational_tier="BANK_QUALIFICATION"),
            "HOLD_COMPOSITE_OPERATIONAL_TIER_MISMATCH",
        ),
        (
            "conflicting_nested_gate0v_operational_tier",
            _mut_nested_g0v_op,
            "HOLD_COMPOSITE_OPERATIONAL_TIER_MISMATCH",
        ),
    )

    for case_tag, mut_fn, expected_hold in parity_cases:
        arch = copy.deepcopy(base_bank_bundle)
        mut_fn(arch)
        arch["payload_sha256"] = comp.compute_composite_payload_sha256(arch)
        direct_res = comp.evaluate_composite_clinical_release(
            arch,
            legacy_evaluator=wc.evaluate_stage0_decision_tree,
            gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
            openislet_root=ROOT,
        )
        assert direct_res["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
        assert expected_hold in direct_res["holds"]

        brec = copy.deepcopy(base_bank_rec)
        brec["bank_payload_sha256"] = arch["payload_sha256"]
        brec["sha256"] = comp.compute_qualification_record_sha256(brec)
        g0v_clin = v38.build_passing_reference_payload(
            lot_id=clin_lot,
            mcb_id=mcb_id,
            product_variant_id=pvid,
            qualification_tier="LOT_RELEASE_SURROGATE",
            bridged_mcb_qualification_sha256=brec["sha256"],
            openislet_root=ROOT,
        )
        clin_file = tmp_path / f"r08_{case_tag}_clin.json"
        clin_file.write_text(
            json.dumps(comp._make_composite_bundle(clin_lot, mcb_id, pvid, leg_clin, g0v_clin)),
            encoding="utf-8",
        )
        reg_st = tmp_path / f"r08_{case_tag}_registry.json"
        dir_st = tmp_path / f"r08_{case_tag}_directory"
        v38.write_record_to_trusted_qualification_store(reg_st, brec, category="bank_qualifications", archived_payload=arch)
        v38.write_record_to_trusted_qualification_store(dir_st, brec, category="bank_qualifications", archived_payload=arch)

        for st in (reg_st, dir_st):
            # Standalone verify_iip0043 MUST also reject invalid archived composite envelope
            r_sa = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
                g0v_clin, trusted_qualification_store=st, openislet_root=ROOT
            )
            assert r_sa["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
            assert "HOLD_ARCHIVED_BANK_ENVELOPE_MISMATCH" in r_sa["holds"]
            assert expected_hold in r_sa["holds"]
            sa_pqa = r_sa["lot_binding"]["prior_qualification_authentication"]
            assert sa_pqa["archived_bank_payload_verified"] is False
            assert sa_pqa["archived_bank_payload_live_revalidation_passed"] is False
            assert sa_pqa["archived_bank_payload_live_g0v_revalidation_passed"] is False

            # Composite CLI under BOTH -B and -O -B MUST reject with exit 2 and all replay flags False
            for flags in (["-B"], ["-O", "-B"]):
                r_cli = subprocess.run(
                    [
                        sys.executable,
                        *flags,
                        str(ROOT / "scripts" / "evaluate_gate0v_composite_release.py"),
                        "--lot-json",
                        str(clin_file),
                        "--trusted-qualification-store",
                        str(st),
                    ],
                    cwd=str(ROOT),
                    env=_clean_env(),
                    capture_output=True,
                    text=True,
                )
                assert r_cli.returncode == 2
                doc = json.loads(r_cli.stdout)
                assert doc["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
                assert expected_hold in doc["holds"]
                assert "HOLD_ARCHIVED_BANK_ENVELOPE_MISMATCH" in doc["holds"]
                assert "HOLD_MISSING_OR_INVALID_ARCHIVED_BANK_PAYLOAD" in doc["holds"]
                pqa = doc["prior_qualification_authentication"]
                assert pqa["archived_bank_payload_verified"] is False
                assert pqa["archived_bank_payload_live_revalidation_passed"] is False
                assert pqa["archived_bank_payload_live_g0v_revalidation_passed"] is False
                assert pqa["archived_bank_payload_live_legacy_revalidation_passed"] is False
                assert pqa["archived_bank_payload_live_composite_revalidation_passed"] is False

    # Standalone plain whole-graft archive with conflicting operational_tier or alias-only -> held!
    for plain_tag, plain_mut, plain_tok in (
        ("plain_conflict_tier", lambda p: p.__setitem__("operational_tier", "LOT_RELEASE_SURROGATE"), "HOLD_GATE0V_OPERATIONAL_TIER_MISMATCH"),
        ("plain_alias_only", lambda p: p.__setitem__("product_variant", p.pop("product_variant_id")), "HOLD_GATE0V_MISSING_CANONICAL_PRODUCT_VARIANT_ID"),
    ):
        p_bad = copy.deepcopy(g0v_bank)
        plain_mut(p_bad)
        p_bad["payload_sha256"] = v38.compute_canonical_lot_sha256(p_bad)
        r_direct_p = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(p_bad, openislet_root=ROOT)
        assert r_direct_p["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
        assert plain_tok in r_direct_p["holds"]
        brec_p = copy.deepcopy(base_bank_rec)
        brec_p["bank_payload_sha256"] = p_bad["payload_sha256"]
        brec_p["sha256"] = comp.compute_qualification_record_sha256(brec_p)
        st_p = tmp_path / f"r08_{plain_tag}.json"
        v38.write_record_to_trusted_qualification_store(st_p, brec_p, category="bank_qualifications", archived_payload=p_bad)
        g0v_c_p = v38.build_passing_reference_payload(
            lot_id=clin_lot,
            mcb_id=mcb_id,
            product_variant_id=pvid,
            qualification_tier="LOT_RELEASE_SURROGATE",
            bridged_mcb_qualification_sha256=brec_p["sha256"],
            openislet_root=ROOT,
        )
        r_arch_p = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
            g0v_c_p, trusted_qualification_store=st_p, openislet_root=ROOT
        )
        assert r_arch_p["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
        assert "HOLD_ARCHIVED_BANK_ENVELOPE_MISMATCH" in r_arch_p["holds"]
        assert plain_tok in r_arch_p["holds"]
        assert r_arch_p["lot_binding"]["prior_qualification_authentication"]["archived_bank_payload_live_revalidation_passed"] is False

    # ------------------------------------------------------------------
    # B2: NW-08 NEVER emits release PASS below 15.0 mmHg (exact agreement with forced 3D FVM!)
    # ------------------------------------------------------------------
    nw08_fail_counterexamples = (
        ("R2_DZ40", 2.0, 2.099752752324571, 32.0, 14.989753580420347),
        ("R2_DZ40", 1.9, 2.1000589749543033, 32.0, 14.98938157758008),
        ("R2_DZ40", 5.0, 10.0, None, 13.103214114018572),
    )
    for route_id, base_mult, meas_mult, p_bed, exp_face in nw08_fail_counterexamples:
        opts = {"openislet_root": ROOT, "baseline_vasc_ocr_mult": base_mult, "p_bed_mmhg": p_bed}
        d_def = v38.dispatch_and_solve_nw08_measured_ocr(route_id, meas_mult, 0.0, **opts)
        d_frc = v38.dispatch_and_solve_nw08_measured_ocr(route_id, meas_mult, 0.0, always_solve_3d=True, **opts)
        assert d_def["solver_executed"] is True
        assert d_def["trigger_dispatched"] is True
        exp_v = "HOLD" if exp_face > 14.75 else "FAIL"
        assert d_def["adjudicated_verdict"] == exp_v
        assert d_frc["adjudicated_verdict"] == exp_v
        assert d_def["passes_15mmhg_floor_unrounded"] is False
        assert d_def["face_min_mmhg_unrounded"] < 15.0
        assert abs(d_def["face_min_mmhg_unrounded"] - d_frc["face_min_mmhg_unrounded"]) < 1e-12
        assert abs(d_def["face_min_mmhg_unrounded"] - exp_face) < 1e-4

    # Monotone zero-increase canonical baseline fast-path agrees 100% with forced 3D FVM (PASS)
    d_mono_def = v38.dispatch_and_solve_nw08_measured_ocr("R2_DZ40", 1.097, 0.0, openislet_root=ROOT)
    d_mono_frc = v38.dispatch_and_solve_nw08_measured_ocr("R2_DZ40", 1.097, 0.0, openislet_root=ROOT, always_solve_3d=True)
    assert d_mono_def["within_provably_monotone_no_increase_domain"] is True
    assert d_mono_def["solver_executed"] is False
    assert d_mono_def["adjudicated_verdict"] == "PASS"
    assert d_mono_frc["adjudicated_verdict"] == "PASS"

    # ------------------------------------------------------------------
    # M1: Separate directional one-sided confidence labeling across helper, receipt, protocol, DEC-122
    # ------------------------------------------------------------------
    rb = v38.exact_paired_vehicle_ratio_bounds(
        0, 90404, 51, 100, alpha_treated=Decimal("0.025"), alpha_veh=Decimal("0.025"), prec=80
    )
    assert rb["confidence_statement_type"] == "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM"
    assert rb["directional_one_sided_confidence_lower_bound"] == "0.950"
    assert rb["simultaneous_two_sided_at_unsplit_alpha_claimed"] is False

    r_bank_g0v = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(g0v_bank, openislet_root=ROOT)
    arm_beta = r_bank_g0v["stress_ap1903_regimes"]["normoxia_baseline"]["lineages"]["beta"]
    assert arm_beta["bonferroni_alpha_budget_24h"]["confidence_statement_type"] == "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM"
    assert arm_beta["bonferroni_alpha_budget_72h"]["confidence_statement_type"] == "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM"

    pinned_38 = json.loads((ROOT / "data" / "extracted" / "iip0043_wholegraft_gate0v_and_calibration_v0.8.0.json").read_text(encoding="utf-8"))
    budgets = pinned_38["part_a_gate0v_outward_taylor_decimal_bounds"]["gate0v_kill_dual_estimand_sizing"]["bonferroni_per_estimand_alpha_budgets"]
    assert budgets["confidence_statement_type"] == "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM"
    assert budgets["paired_24h_ratio"]["confidence_statement_type"] == "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM"
    assert budgets["paired_72h_ratio"]["confidence_statement_type"] == "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM"

    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM" in proto_txt
    assert "HOLD_ARCHIVED_BANK_ENVELOPE_MISMATCH" in proto_txt
    assert "provably monotone zero-increase far-from-floor canonical baseline domain" in proto_txt

    dt_doc = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    dec122 = dt_doc["wholegraft_gate0v_composite_and_nw08_calibration_iip_0043"]
    assert dec122["gate0v_kill_bonferroni_per_estimand_alpha_budgets"]["confidence_statement_type"] == (
        "DIRECTIONAL_ONE_SIDED_SEPARATE_AT_1_MINUS_ALPHA_SUM"
    )
    assert "HOLD_ARCHIVED_BANK_ENVELOPE_MISMATCH" in dec122["mandatory_archived_bank_payload_rule"]
    assert "provably monotone zero-increase canonical baseline domain" in dec122["nw08_live_3dfvm_dispatch_contract"]


def test_50_r09_iip0041_closure(tmp_path: Path) -> None:
    """Round-09 Final Closure for IIP-0041 (DEC-120):
    - B1: Typed CMCAncestryValidationError propagation + unconditional raw-CMC ancestry auditing
      + strict duplicate-key/non-finite JSON decoding guarantee that raw-CMC ancestry conflicts
      detected during initial ledger validation (WCB reuse across infused + failed-release lots,
      canonical MCB vs recognized MCB alias conflicts on released-uninfused rows, duplicate JSON keys)
      return parallel_cmc_ledger_verified=False, lot_bank_hierarchy_valid=False, both manifest flags
      False, and deff=n_eff=k_eff=None under both -B and -O -B while preserving the 60-recipient
      positive control and ordinary non-ancestry clinical HOLD outputs.
    - M3: Separate variance-component ICC shares enforce 0 <= rho_lot, 0 <= rho_bank,
      rho_lot + rho_bank <= 1.0 (INVALID_ICC_SUM_EXCEEDS_ONE -> null cluster outputs)."""
    import copy as _copy
    import hashlib as _hashlib

    v36 = _load_mod(ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py", "r09_v36_closure")
    empty_inv = tmp_path / "empty-inv"
    empty_inv.mkdir(parents=True, exist_ok=True)
    v36.configure_runtime_paths(repo_root=ROOT, inv_root=empty_inv)

    recipients = [
        {
            "recipient_id": f"R{lot:02d}-{person}",
            "lot_id": f"L{lot:02d}",
            "mcb_id": f"M{lot // 5}",
            "followup_months": 12,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
            **({"wcb_id": "W0"} if lot == 0 else {}),
        }
        for lot in range(15)
        for person in range(4)
    ]
    mcb = {r["lot_id"]: r["mcb_id"] for r in recipients}
    wcb = {"L00": "W0"}
    base_rows = v36._derive_reconciling_cmc_lot_ledger_from_recipients(recipients, mcb)
    for row in base_rows:
        if row["lot_id"] == "L00":
            row["wcb_id"] = "W0"

    # 1. Positive control still promotes cleanly
    ctrl_store = tmp_path / "ctrl.json"
    ctrl_cohort, _ = v36.build_valid_gate28a_reference_bundle(
        ctrl_store, recipients, cohort_id="R09-CTRL",
        lot_to_mcb_manifest=mcb, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=base_rows,
    )
    ctrl_out = v36.evaluate_gate28a_h1_promotion(ctrl_cohort, trusted_clinical_store=ctrl_store)
    assert ctrl_out["status"] == "PROMOTE_H1_88_TO_90"
    assert ctrl_out["promotion_authorized"] is True
    assert ctrl_out["lot_bank_hierarchy_valid"] is True
    assert ctrl_out["lot_to_mcb_manifest_verified"] is True
    assert ctrl_out["lot_to_wcb_manifest_verified"] is True
    assert ctrl_out["parallel_cmc_ledger_verified"] is True
    assert abs(ctrl_out["deff"] - 1.53) < 1e-6
    assert abs(ctrl_out["n_eff"] - 39.215686) < 1e-5
    assert abs(ctrl_out["k_eff"] - 39.215686) < 1e-5

    # 2. WCB reuse across infused L00 + failed-release F01 fails closed with null cluster outputs
    wcb_rows = _copy.deepcopy(base_rows) + [{
        "lot_id": "F01", "mcb_id": "M1", "wcb_id": "W0",
        "lot_type": "SINGLE_RECIPIENT", "disposition": "FAILED_RELEASE",
        "planned_doses_n": 1, "infused_doses_n": 0,
    }]
    wcb_store = tmp_path / "wcb_conflict.json"
    wcb_cohort, _ = v36.build_valid_gate28a_reference_bundle(
        wcb_store, recipients, cohort_id="R09-WCB-CONFLICT",
        lot_to_mcb_manifest=mcb, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=wcb_rows,
    )
    wcb_out = v36.evaluate_gate28a_h1_promotion(wcb_cohort, trusted_clinical_store=wcb_store)
    assert wcb_out["status"] == "HOLD_H1_AT_88PCT"
    assert wcb_out["promotion_authorized"] is False
    assert wcb_out["parallel_cmc_ledger_verified"] is False
    assert wcb_out["lot_bank_hierarchy_valid"] is False
    assert wcb_out["lot_to_mcb_manifest_verified"] is False
    assert wcb_out["lot_to_wcb_manifest_verified"] is False
    assert wcb_out["deff"] is None and wcb_out["n_eff"] is None and wcb_out["k_eff"] is None

    # 3. Canonical MCB vs recognized MCB alias conflict on released-uninfused U01 fails closed
    alias_rows = _copy.deepcopy(base_rows) + [{
        "lot_id": "U01", "mcb_id": "M1", "master_cell_bank_id": "M0",
        "lot_type": "SINGLE_RECIPIENT", "disposition": "RELEASED_UNINFUSED",
        "planned_doses_n": 1, "infused_doses_n": 0,
    }]
    alias_store = tmp_path / "alias_conflict.json"
    alias_cohort, _ = v36.build_valid_gate28a_reference_bundle(
        alias_store, recipients, cohort_id="R09-ALIAS-CONFLICT",
        lot_to_mcb_manifest={**mcb, "U01": "M0"}, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=alias_rows,
    )
    alias_out = v36.evaluate_gate28a_h1_promotion(alias_cohort, trusted_clinical_store=alias_store)
    assert alias_out["status"] == "HOLD_H1_AT_88PCT"
    assert alias_out["promotion_authorized"] is False
    assert alias_out["parallel_cmc_ledger_verified"] is False
    assert alias_out["lot_bank_hierarchy_valid"] is False
    assert alias_out["lot_to_mcb_manifest_verified"] is False
    assert alias_out["lot_to_wcb_manifest_verified"] is False
    assert alias_out["deff"] is None and alias_out["n_eff"] is None and alias_out["k_eff"] is None

    # 4. Ordinary 54/60 clinical HOLD preserves valid hierarchy & cluster outputs
    hold_recs = _copy.deepcopy(recipients)
    for idx in range(6):
        hold_recs[idx * 10].update(met_c2b_criteria=False, hba1c_pct=8.0)
    hold_rows = v36._derive_reconciling_cmc_lot_ledger_from_recipients(hold_recs, mcb)
    for row in hold_rows:
        if row["lot_id"] == "L00":
            row["wcb_id"] = "W0"
    hold_store = tmp_path / "ord_hold.json"
    hold_cohort, _ = v36.build_valid_gate28a_reference_bundle(
        hold_store, hold_recs, cohort_id="R09-ORD-HOLD",
        lot_to_mcb_manifest=mcb, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=hold_rows,
    )
    hold_out = v36.evaluate_gate28a_h1_promotion(hold_cohort, trusted_clinical_store=hold_store)
    assert hold_out["status"] == "HOLD_H1_AT_88PCT"
    assert hold_out["promotion_authorized"] is False
    assert hold_out["lot_bank_hierarchy_valid"] is True
    assert hold_out["parallel_cmc_ledger_verified"] is True
    assert abs(hold_out["deff"] - 1.53) < 1e-6
    assert abs(hold_out["k_eff"] - 35.294118) < 1e-5

    # 5. ICC sum > 1.0 fails closed with null cluster outputs
    icc_store = tmp_path / "icc_over.json"
    icc_cohort, _ = v36.build_valid_gate28a_reference_bundle(
        icc_store, recipients, cohort_id="R09-ICC-OVER",
        lot_to_mcb_manifest=mcb, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=base_rows,
        rho_lot=0.7, rho_bank=0.5,
    )
    icc_out = v36.evaluate_gate28a_h1_promotion(icc_cohort, trusted_clinical_store=icc_store)
    assert icc_out["status"] == "HOLD_H1_AT_88PCT"
    assert icc_out["deff"] is None and icc_out["n_eff"] is None and icc_out["k_eff"] is None
    assert any("INVALID_ICC_SUM_EXCEEDS_ONE" in fr for fr in icc_out["failure_reasons"])

    # 6. Pin R09 side contract & receipt parity
    sc_path = ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    sc_sha = _hashlib.sha256(sc_path.read_bytes()).hexdigest()
    sc = json.loads(sc_path.read_text(encoding="utf-8"))
    pinned = json.loads((ROOT / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8"))
    assert sc["remediation_round"] == "R13"
    assert sc_sha == v36.PINNED_SIDE_CONTRACT_SHA256 == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
    assert pinned["remediation_stage"] == "R13"
    assert pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70
    assert pinned["locus2_arbitration_unit_tests"]["total_cases"] == 61
    assert pinned["domain_and_ceiling_guard_unit_tests"]["total_negative_tests"] == 7


def test_51_r09_iip0043_closure(tmp_path: Path) -> None:
    """Round-09 Final Closure for IIP-0043 (DEC-122):
    - B1: Single strict RFC-8259 JSON decoder rejects duplicate keys and NaN/Infinity across all
      direct composite, standalone CLI, NW-08 CLI, registry, record, and archive intake boundaries
      with structured HOLD (exit 2).
    - B2: Unclamped [0, +infinity) vehicle-normalized survival ratio confidence bounds guarantee
      0 <= L <= point <= U (including 90% vs 70% [1.20793, 1.36889], u_ratio_clamped_to_unity=False).
    - B3: Exact zero-deadband IEEE-754 float64 canonical equality ensures every 1-ULP nextafter
      override on p_bed_mmhg / baseline_vasc_ocr_mult / measured_ocr and sub-ULP positive SE
      executes native 3D FVM (solver_executed=True).
    - M1/M2: Explicit operator CLI paths (--dispatch-nw08-ocr and --nw08-ocr-json) and precise
      Chehadeh PMID:11024144 attribution."""
    import math as _math

    v38 = _load_mod(ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py", "r09_v38_closure")
    comp_script = ROOT / "scripts" / "evaluate_gate0v_composite_release.py"
    v38_script = ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"

    # B1: Strict JSON duplicate-key & NaN rejection on composite, standalone, and NW-08 CLIs
    dup_file = tmp_path / "dup.json"
    dup_file.write_text('{"qualification_tier": "BANK_QUALIFICATION", "qualification_tier": "LOT_RELEASE_SURROGATE"}', encoding="utf-8")
    nan_file = tmp_path / "nan.json"
    nan_file.write_text('{"route_id": "R2_DZ40", "measured_ocr": NaN, "uncertainty_se": 0.0}', encoding="utf-8")

    for flags in (["-B"], ["-O", "-B"]):
        r_comp = subprocess.run([sys.executable, *flags, str(comp_script), "--lot-json", str(dup_file)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        assert r_comp.returncode == 2
        out_c = json.loads(r_comp.stdout)
        assert out_c["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
        assert any("DUPLICATE_JSON_KEY" in h for h in out_c["holds"])

        r_lot = subprocess.run([sys.executable, *flags, str(v38_script), "--evaluate-lot", str(dup_file)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        assert r_lot.returncode == 2
        out_l = json.loads(r_lot.stdout)
        assert any("DUPLICATE_JSON_KEY" in h for h in out_l.get("holds", []))

        r_nw_nan = subprocess.run([sys.executable, *flags, str(v38_script), "--dispatch-nw08-ocr", str(nan_file)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        assert r_nw_nan.returncode == 2
        out_n = json.loads(r_nw_nan.stdout)
        assert out_n["adjudicated_verdict"] == "HOLD"

    # B2: Unclamped vehicle-normalized ratio bounds (90% vs 70%, deff=1)
    rb = v38.exact_paired_vehicle_ratio_bounds(
        900, 1000, 700, 1000, alpha_treated=Decimal("0.025"), alpha_veh=Decimal("0.025"), prec=80
    )
    assert rb["estimand_domain"] == "[0, +infinity)"
    assert rb["u_ratio_clamped_to_unity"] is False
    assert rb["bounds_ordered_l_le_u"] is True
    assert rb["u_ratio_dec"] == rb["u_ratio_unclamped_dec"]
    assert Decimal("1.207") < rb["l_ratio_dec"] < Decimal(900) / Decimal(700) < rb["u_ratio_dec"] < Decimal("1.370")

    rb_inf = v38.exact_paired_vehicle_ratio_bounds(
        10, 100, 0, 100, alpha_treated=Decimal("0.025"), alpha_veh=Decimal("0.025"), prec=80
    )
    assert rb_inf["u_ratio_dec"] == Decimal("Infinity")

    # B3: Zero-deadband exact 1-ULP nextafter overrides execute native 3D FVM
    for kwargs in (
        {"p_bed_mmhg": _math.nextafter(40.0, 0.0), "measured_ocr": 1.097, "uncertainty_se": 0.0},
        {"p_bed_mmhg": _math.nextafter(40.0, _math.inf), "measured_ocr": 1.097, "uncertainty_se": 0.0},
        {"baseline_vasc_ocr_mult": _math.nextafter(1.097, _math.inf), "measured_ocr": 1.097, "uncertainty_se": 0.0},
        {"baseline_vasc_ocr_mult": _math.nextafter(1.097, 0.0), "measured_ocr": 1.097, "uncertainty_se": 0.0},
        {"measured_ocr": _math.nextafter(1.097, _math.inf), "uncertainty_se": 0.0},
        {"measured_ocr": 1.097, "uncertainty_se": 1e-20, "ocr_uncertainty_model": "KNOWN_SIGMA_NORMAL", "ocr_uncertainty_provenance": "test_51_sub_ulp_se_known_sigma"},
    ):
        res = v38.dispatch_and_solve_nw08_measured_ocr("R2_DZ40", openislet_root=ROOT, **kwargs)
        assert res["solver_executed"] is True, f"expected solver_executed=True for {kwargs}, got {res}"
        assert res["face_min_mmhg_unrounded"] is not None

    # M1/M2: CLI --dispatch-nw08-ocr PASS & protocol attribution
    ok_nw = tmp_path / "nw_ok.json"
    ok_nw.write_text(json.dumps({"route_id": "R2_DZ40", "measured_ocr": 1.097, "uncertainty_se": 0.0}), encoding="utf-8")
    r_ok = subprocess.run([sys.executable, "-B", str(v38_script), "--dispatch-nw08-ocr", str(ok_nw)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
    assert r_ok.returncode == 0
    assert json.loads(r_ok.stdout)["adjudicated_verdict"] == "PASS"

    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "--dispatch-nw08-ocr" in proto_txt and "--nw08-ocr-json" in proto_txt
    assert "whole-islet" in proto_txt.lower()


def test_52_r09_iip0042_final_closure() -> None:
    """Round-09 Final Closure for IIP-0042 (XREACT Blocker 1, Shared SHIELD Blockers 2 & 3 + M1, NCT Blocker 4)."""
    v37 = _load_mod(ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r09_suite")
    v39 = _load_mod(ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r09_suite")

    assert v37.run_gate30_atg_xreact_decision_table_self_tests()["total_cases"] == 74
    assert v37.run_gate30_shield_spr_decision_table_self_tests()["total_cases"] == 104
    assert v37.run_gate30_shield_spr_decision_table_self_tests() == v39.run_gate30_shield_spr_decision_table_self_tests()
    assert v37.run_iip0042_nct_mapping_self_tests()["all_passed"] is True

    # Blocker 1: padded whitespace ID & conflicting lot/obs independent matched-IgG IDs -> HOLD_INVALID_OR_INCOMPLETE_ASSAY
    ctrl_false = dict(v37.build_valid_xreact_controls(), normal_rabbit_igg_isotype_valid=False)
    lot_pad = v37.build_valid_xreact_lot("LOT-B", c3d_values=[20.0] * 6)
    lot_pad["independent_matched_igg_isotype_valid"] = True
    lot_pad["independent_matched_igg_isotype_lot_id"] = "  IGG-LOT-1  "
    lot_pad["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control("LOT-B", lot_pad["lot_positive_controls"]["plate_or_run_id"], "IGG-LOT-1")
    ]
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl_false, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_pad]})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    lot_conf = v37.build_valid_xreact_lot("LOT-B", c3d_values=[20.0] * 6)
    lot_conf["independent_matched_igg_isotype_valid"] = True
    lot_conf["independent_matched_igg_isotype_lot_id"] = "IGG-LOT-A"
    lot_conf["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control("LOT-B", lot_conf["lot_positive_controls"]["plate_or_run_id"], "IGG-LOT-A")
    ]
    for ob in lot_conf["observations"]:
        ob["independent_matched_igg_isotype_valid"] = True
        ob["independent_matched_igg_isotype_lot_id"] = "IGG-LOT-B"
    assert v37.evaluate_gate30_atg_xreact({"controls": ctrl_false, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_conf]})["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    # Blocker 2 & 3: unrostered [8,0,0]/60 -> HOLD_INVALID; N=3 [80,80,80] -> HOLD; N=9 9/9 -> PASS
    assert v37.evaluate_gate30_shield_spr(v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0), include_preregistered_roster=False))["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert v37.evaluate_gate30_shield_spr(v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0, 0, 0), donor_suppressions=(80.0, 80.0, 80.0)))["verdict"] == "HOLD"
    assert v37.evaluate_gate30_shield_spr(v37.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,) * 9, donor_suppressions=(80.0,) * 9))["verdict"] == "PASS"

    # Blocker 4: Live NCT mapping verified across side contract, GATE-30 protocol, Ring-1 extracted files & DEC-121
    sc37 = json.loads((ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    md37 = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    dt = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    nct_audit = v37.verify_iip0042_published_trial_cohort_nct_mapping(
        sc37,
        md37,
        openislet_root=ROOT,
        decision_tree_entry=dt["master_2pow20_portfolio_and_option1_trackb_contingency_iip_0042"],
    )
    assert nct_audit["nct_cohort_mapping_verified"] is True


def test_53_r10_iip0041_closure(tmp_path: Path) -> None:
    """Round-10 Final Closure for IIP-0041 (DEC-120):
    - B1: Exact bidirectional rescue-event identity and cardinality reconciliation (0, 1, explicit 2 via
      rescue_lot_ids, rejecting extra CMC rescue lot RB or duplicate RA).
    - B2: Dedicated Pass-0 unconditional raw clinical ancestry extraction independent of missing
      follow-up, duplicate clinical recipients, or unrelated CMC shape errors (clearing all 4 flags
      and deff/n_eff/k_eff=None while preserving ordinary 54/60 hold with valid ancestry).
    - M1/M2: Explicit infused CMC wcb_id attestation required when manifest declares WCB, plus full
      Reichman cryptococcal meningitis clinical context."""
    import copy as _copy
    import hashlib as _hashlib

    v36 = _load_mod(ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py", "r10_v36_closure")
    empty_inv = tmp_path / "empty-inv"
    empty_inv.mkdir(parents=True, exist_ok=True)
    v36.configure_runtime_paths(repo_root=ROOT, inv_root=empty_inv)

    recipients = [
        {
            "recipient_id": f"R{lot:02d}-{person}",
            "lot_id": f"L{lot:02d}",
            "mcb_id": f"M{lot // 5}",
            "followup_months": 12,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
            **({"wcb_id": "W0"} if lot == 0 else {}),
        }
        for lot in range(15)
        for person in range(4)
    ]
    mcb = {r["lot_id"]: r["mcb_id"] for r in recipients}
    wcb = {"L00": "W0"}
    base_rows = v36._derive_reconciling_cmc_lot_ledger_from_recipients(recipients, mcb, lot_to_wcb_manifest=wcb)

    # B1: Extra CMC rescue lot RB (clinical names only RA, CMC has RA + RB) -> HOLD
    rec_1r = _copy.deepcopy(recipients)
    rec_1r[0]["intercurrent_event"] = "RESCUE_REPEAT_INFUSION"
    rec_1r[0]["rescue_lot_id"] = "RA"
    rec_1r[0].update(met_c2b_criteria=False, hba1c_pct=8.0)
    base_1r = [r for r in v36._derive_reconciling_cmc_lot_ledger_from_recipients(rec_1r, mcb, lot_to_wcb_manifest=wcb) if r.get("lot_type") != "RESCUE_REPEAT_LOT"]
    rows_extra = _copy.deepcopy(base_1r) + [
        {"lot_id": "RA", "mcb_id": "M0", "lot_type": "RESCUE_REPEAT_LOT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "rescued_recipient_id": "R00-0", "rescued_primary_lot_id": "L00",
         "recipient_outcomes": {"R00-0": True}},
        {"lot_id": "RB", "mcb_id": "M1", "lot_type": "RESCUE_REPEAT_LOT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "rescued_recipient_id": "R00-0", "rescued_primary_lot_id": "L00",
         "recipient_outcomes": {"R00-0": True}},
    ]
    st_extra = tmp_path / "extra_rescue.json"
    coh_extra, _ = v36.build_valid_gate28a_reference_bundle(
        st_extra, rec_1r, cohort_id="R10-EXTRA-RESCUE",
        lot_to_mcb_manifest={**mcb, "RA": "M0", "RB": "M1"}, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=rows_extra,
    )
    out_extra = v36.evaluate_gate28a_h1_promotion(coh_extra, trusted_clinical_store=st_extra)
    assert out_extra["status"] == "HOLD_H1_AT_88PCT"
    assert out_extra["promotion_authorized"] is False
    assert out_extra["parallel_cmc_ledger_verified"] is False

    # Reconciled 2 rescues via explicit rescue_lot_ids=["RA", "RB"] on 5 MCBs -> PROMOTE
    rec_2r = [
        {**r, "mcb_id": f"M{int(r['lot_id'][1:]) // 3}"}
        for r in _copy.deepcopy(recipients)
    ]
    rec_2r[0]["intercurrent_event"] = "RESCUE_REPEAT_INFUSION"
    rec_2r[0]["rescue_lot_ids"] = ["RA", "RB"]
    rec_2r[0].update(met_c2b_criteria=False, hba1c_pct=8.0)
    mcb_5 = {f"L{lot:02d}": f"M{lot // 3}" for lot in range(15)}
    base_2r_5 = [
        r for r in v36._derive_reconciling_cmc_lot_ledger_from_recipients(rec_2r, mcb_5, lot_to_wcb_manifest=wcb)
        if r.get("lot_type") != "RESCUE_REPEAT_LOT"
    ]
    rows_extra_5 = _copy.deepcopy(base_2r_5) + [
        {"lot_id": "RA", "mcb_id": "M0", "lot_type": "RESCUE_REPEAT_LOT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "rescued_recipient_id": "R00-0", "rescued_primary_lot_id": "L00",
         "recipient_outcomes": {"R00-0": True}},
        {"lot_id": "RB", "mcb_id": "M1", "lot_type": "RESCUE_REPEAT_LOT", "disposition": "RELEASED_INFUSED",
         "planned_doses_n": 1, "infused_doses_n": 1, "rescued_recipient_id": "R00-0", "rescued_primary_lot_id": "L00",
         "recipient_outcomes": {"R00-0": True}},
    ]
    st_2r = tmp_path / "two_reconciled.json"
    coh_2r, _ = v36.build_valid_gate28a_reference_bundle(
        st_2r, rec_2r, cohort_id="R10-TWO-RECONCILED",
        lot_to_mcb_manifest={**mcb_5, "RA": "M0", "RB": "M1"}, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=rows_extra_5,
    )
    out_2r = v36.evaluate_gate28a_h1_promotion(coh_2r, trusted_clinical_store=st_2r)
    assert out_2r["status"] == "PROMOTE_H1_88_TO_90"
    assert out_2r["promotion_authorized"] is True
    assert out_2r["parallel_cmc_ledger_verified"] is True

    # B2: Cross-MCB recipient swap masked by missing followup_months -> ALL 4 flags False & null cluster outputs
    rec_swap = _copy.deepcopy(recipients)
    rec_swap[0]["followup_months"] = None
    rec_swap[20]["followup_months"] = None
    rows_swap = _copy.deepcopy(base_rows)
    for row in rows_swap:
        if row["lot_id"] == "L00":
            ro = dict(row["recipient_outcomes"])
            ro["R05-0"] = ro.pop("R00-0")
            row["recipient_outcomes"] = ro
        elif row["lot_id"] == "L05":
            ro = dict(row["recipient_outcomes"])
            ro["R00-0"] = ro.pop("R05-0")
            row["recipient_outcomes"] = ro
    st_swap = tmp_path / "swap_missing_fu.json"
    coh_swap, _ = v36.build_valid_gate28a_reference_bundle(
        st_swap, rec_swap, cohort_id="R10-SWAP-FU",
        lot_to_mcb_manifest=mcb, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=rows_swap,
    )
    out_swap = v36.evaluate_gate28a_h1_promotion(coh_swap, trusted_clinical_store=st_swap)
    assert out_swap["status"] == "HOLD_H1_AT_88PCT"
    assert out_swap["parallel_cmc_ledger_verified"] is False
    assert out_swap["lot_bank_hierarchy_valid"] is False
    assert out_swap["lot_to_mcb_manifest_verified"] is False
    assert out_swap["lot_to_wcb_manifest_verified"] is False
    assert out_swap["deff"] is None and out_swap["n_eff"] is None and out_swap["k_eff"] is None

    # B2b: Duplicate clinical recipient with conflicting bank -> ALL 4 flags False & null cluster outputs
    rec_dup = _copy.deepcopy(recipients) + [dict(recipients[0], mcb_id="M9")]
    st_dup = tmp_path / "dup_bank.json"
    coh_dup, _ = v36.build_valid_gate28a_reference_bundle(
        st_dup, rec_dup, cohort_id="R10-DUP-BANK",
        lot_to_mcb_manifest=mcb, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=base_rows,
    )
    out_dup = v36.evaluate_gate28a_h1_promotion(coh_dup, trusted_clinical_store=st_dup)
    assert out_dup["status"] == "HOLD_H1_AT_88PCT"
    assert out_dup["parallel_cmc_ledger_verified"] is False
    assert out_dup["lot_bank_hierarchy_valid"] is False
    assert out_dup["lot_to_mcb_manifest_verified"] is False
    assert out_dup["lot_to_wcb_manifest_verified"] is False
    assert out_dup["deff"] is None and out_dup["n_eff"] is None and out_dup["k_eff"] is None

    # M1: Omitting wcb_id on infused L00 CMC row when manifest declares L00->W0 -> HOLD + all 4 flags False
    rows_nowcb = _copy.deepcopy(base_rows)
    for row in rows_nowcb:
        if row["lot_id"] == "L00":
            row.pop("wcb_id", None)
    st_nowcb = tmp_path / "missing_wcb.json"
    coh_nowcb, _ = v36.build_valid_gate28a_reference_bundle(
        st_nowcb, recipients, cohort_id="R10-MISSING-WCB",
        lot_to_mcb_manifest=mcb, lot_to_wcb_manifest=wcb, parallel_cmc_lot_ledger=rows_nowcb,
    )
    out_nowcb = v36.evaluate_gate28a_h1_promotion(coh_nowcb, trusted_clinical_store=st_nowcb)
    assert out_nowcb["status"] == "HOLD_H1_AT_88PCT"
    assert out_nowcb["parallel_cmc_ledger_verified"] is False
    assert out_nowcb["lot_bank_hierarchy_valid"] is False
    assert out_nowcb["lot_to_wcb_manifest_verified"] is False
    assert out_nowcb["deff"] is None and out_nowcb["n_eff"] is None and out_nowcb["k_eff"] is None

    # Pins & M2 Reichman context
    sc_path = ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    assert _hashlib.sha256(sc_path.read_bytes()).hexdigest() == v36.PINNED_SIDE_CONTRACT_SHA256 == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
    pinned = json.loads((ROOT / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned["remediation_stage"] == "R13"
    assert pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70
    assert "skull-base injury" in (ROOT / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")


def test_54_r10_iip0042_closure(tmp_path: Path) -> None:
    """Round-10 Co-Aligned Final Closure for IIP-0042 (DEC-121) & IIP-0044 (DEC-123):
    - 75/75 shared SHIELD-SPR + Decimal JSON AST symbol identity, 0 ast.Assert nodes
    - 56/56 XREACT + 80/80 SHIELD-SPR parity across v37 & v39
    - B1 (0037-B3): XREACT linked primary-vs-fab2 intact-IgG conflict quarantine
    - B2 (0037-B4): Symmetric .openislet_public_bundle marker enforcement
    - B3 (0039-B1): Raw-set pre-dedup roster integrity (duplicated T1D_DONOR_99 stays flagged)
    - B4 (0037-B2): 100%-measured full-roster cytotoxicity PASS (0 exclusions; N_roster Bonferroni FAIL preserved)
    - B5A (0037-B1 & 0039-B2): Union-Find cluster-conservative batch/run suppression + donor_sampling_and_independence_design
    - B5B (0039-B3): Typed contradiction-guarded GY-018 independence justification
    - B6 (0039-B4): Unified fail-first precedence & derived_summary['failure_domain']
    - B7 (0039-B5): Physical suppression domain [-1000.0, 100.0]% & overflow-immune Student-t diagnostic
    - M1-M3: External custody disclosure, WT15 sequence+reagent-lot linkage, TN-10 'no diagnosed stage 3 T1D' wording.
    """
    import ast as _ast
    import math as _math

    v37_path = ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    v39_path = ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py"
    v37 = _load_mod(v37_path, "openislet_v37_r10_suite")
    v39 = _load_mod(v39_path, "openislet_v39_r10_suite")

    # 0. 75/75 shared AST symbols & 0 ast.Assert
    def _extract(p: Path) -> tuple[dict[str, str], int]:
        src = p.read_text(encoding="utf-8")
        tree = _ast.parse(src)
        n_asserts = sum(1 for n in _ast.walk(tree) if isinstance(n, _ast.Assert))
        out: dict[str, str] = {}
        for node in tree.body:
            name = None
            if isinstance(node, _ast.FunctionDef):
                name = node.name
            elif isinstance(node, _ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], _ast.Name):
                name = node.targets[0].id
            elif isinstance(node, _ast.AnnAssign) and isinstance(node.target, _ast.Name):
                name = node.target.id
            if name and (
                name.startswith(("_shield", "_SHIELD", "_clopper"))
                or name in {
                    "build_valid_shield_spr_observation",
                    "evaluate_gate30_shield_spr",
                    "run_gate30_shield_spr_decision_table_self_tests",
                    "_EXACT_DECIMAL_PRESERVED_JSON_KEYS",
                    "_parse_strict_finite_float",
                    "_parse_strict_finite_int",
                    "_coerce_non_dict_decimals_to_float",
                }
            ):
                seg = _ast.get_source_segment(src, node)
                assert seg is not None
                out[name] = seg
        return out, n_asserts

    s37, a37 = _extract(v37_path)
    s39, a39 = _extract(v39_path)
    assert a37 == 0 and a39 == 0
    assert len(s37) == 77 and s37 == s39

    # 1. Self-tests: 56/56 XREACT + 80/80 SHIELD-SPR parity
    st_x = v37.run_gate30_atg_xreact_decision_table_self_tests()
    st_s37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st_s39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st_x["all_passed"] is True and st_x["total_cases"] == 74
    assert st_s37 == st_s39 and st_s37["all_passed"] is True and st_s37["total_cases"] == 104

    # 2. B1 (0037-B3): XREACT linked-endpoint conflict quarantine
    xr_conf = {
        "lots": [v37.build_valid_xreact_lot("LOT_A"), v37.build_valid_xreact_lot("LOT_B")],
        "controls": v37.build_valid_xreact_controls(),
    }
    for obs in xr_conf["lots"][0]["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null" and abs(float(obs["dose_ug_ml"]) - 15.0) <= 1e-9:
            obs["c3d_pct"] = 20.0
    r_conf = v37.evaluate_gate30_atg_xreact(xr_conf)
    assert r_conf["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_conf["linked_endpoint_conflict_quarantine_enforced"] is True

    xr_cons = copy.deepcopy(xr_conf)
    for obs in xr_cons["lots"][0]["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null" and abs(float(obs["dose_ug_ml"]) - 15.0) <= 1e-9:
            obs["fab2_deconvolution"]["intact_igg_c3d_pct"] = 20.0
    assert v37.evaluate_gate30_atg_xreact(xr_cons)["verdict"] == "FAIL"

    # 3-7 & M1-M2 identically on v37 and v39
    for mod in (v37, v39):
        ev = mod.evaluate_gate30_shield_spr

        # B3 (0039-B1): Duplicated unrostered donor T1D_DONOR_99 stays in unrostered_submitted_donor_ids
        c18 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(18,) + (0,) * 8)
        extra_d = copy.deepcopy(c18["tcell_blockade_and_apc_cytotoxicity_donors"][-1])
        extra_d["donor_id"] = "T1D_DONOR_99"
        extra_d["t1d_prequalification_ref"] = "PREQUAL_T1D_DONOR_99"
        c18["tcell_blockade_and_apc_cytotoxicity_donors"].extend([copy.deepcopy(extra_d), copy.deepcopy(extra_d)])
        r_dup_unr = ev(c18)
        assert r_dup_unr["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_dup_unr["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert "T1D_DONOR_99" in r_dup_unr["derived_summary"]["unrostered_submitted_donor_ids"]

        # B4 (0037-B2): 13 valid 0/60 + 1 exclusion -> HOLD; 9/60 + 1 exclusion at N=14 -> FAIL
        excl1 = [{"donor_id": "T1D_DONOR_14", "pre_assay_exclusion_reason": "Pre-assay viability QC failure", "outcome_blind_exclusion_attested": True}]
        r13 = ev(mod.build_valid_shield_spr_observation(
            n_eff_per_donor=60, donor_k_obs=(0,) * 13, donor_suppressions=(84.0,) * 13,
            roster_donor_ids=[f"T1D_DONOR_{i:02d}" for i in range(1, 15)], excluded_donor_records=excl1,
        ))
        assert r13["verdict"] == "HOLD" and r13["derived_summary"]["cytotoxicity_full_roster_u95_pct"] is None
        r13_f = ev(mod.build_valid_shield_spr_observation(
            n_eff_per_donor=60, donor_k_obs=(9,) + (0,) * 12, donor_suppressions=(84.0,) * 13,
            roster_donor_ids=[f"T1D_DONOR_{i:02d}" for i in range(1, 15)], excluded_donor_records=excl1,
        ))
        assert r13_f["verdict"] == "FAIL" and r13_f["derived_summary"]["bonferroni_family_denominator_n"] == 14

        # B5A: Cluster-conservative suppression over batch/run clusters
        r3b = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, shared_expression_batches_n=3))
        assert r3b["verdict"] == "HOLD" and r3b["derived_summary"]["suppression_batch_clusters_n"] == 3
        r1r = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, shared_assay_runs_n=1))
        assert r1r["verdict"] == "HOLD" and r1r["derived_summary"]["suppression_run_clusters_n"] == 1

        # B5B: Contradictory GY-018 justification rejected
        c_gy = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_gy["tcell_blockade_and_apc_cytotoxicity_donors"][0]["gy018_independence_justification"]["independent_experimental_unit"] = (
            "Single shared well with technical reads and no clustering controls"
        )
        assert ev(c_gy)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B6: Unified precedence & failure_domain
        c_nr_spr = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, include_preregistered_roster=False)
        c_nr_spr["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_nr_spr["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_nr_spr = ev(c_nr_spr)
        assert r_nr_spr["verdict"] == "FAIL"
        assert r_nr_spr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"

        # B7: Physical suppression domain [-1000.0, 100.0]% & overflow-immune Student-t
        r_neg = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(-1e200,) + (85.0,) * 8))
        assert r_neg["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert all(_math.isfinite(x) for x in mod._shield_student_t_ci_pct([-1e200, 85.0, 85.0]))

        # M1 & M2: External custody & WT15 reagent lot linkage
        r_ok = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60))
        assert r_ok["verdict"] == "PASS" and r_ok["derived_summary"]["external_preregistration_custody_required"] is True
        c_wt = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        for row in c_wt["on_target_analytes"]:
            if row["analyte_id"] == "HLA-DQ8 + native WT InsB:9-23":
                row["peptide_reagent_lot_id"] = "WT15_WRONG_LOT"
        assert ev(c_wt)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # M3: TN-10 stage 3 T1D endpoint wording in GATE-30 protocol & IIP-0042 side contract
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    sc37_txt = (ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    assert "no diagnosed stage 3 T1D" in doc37_txt
    assert "no diagnosed stage 3 T1D" in sc37_txt


def test_55_r10_iip0043_closure(tmp_path: Path) -> None:
    """Round-10 Final Closure for IIP-0043 (DEC-122):
    - B1: Coupled --nw08-ocr-json cryptographic & route binding (matched PASS exit 0, matched FAIL exit 3,
      route swap R1_350_stress -> R2_DZ40 HOLD exit 2, stale lot hash HOLD exit 2, missing lot planned route
      HOLD exit 2, external nw08_ocr_records store verification, and standalone --dispatch-nw08-ocr exit 0).
    - B2: Schema-invalid types (qualification_tier: list/dict) and out-of-float64-range numerics (10**400,
      -10**400, 1e500, 1e308+1e308, list route_id) -> structured JSON HOLD exit 2 under -B and -O -B with 0 tracebacks.
    - B3: Outward-consistent effective numerator counts k_eff_lower=floor(k*n_eff/n), k_eff_upper=ceil(k*n_eff/n)
      guarantee 0 <= L <= point <= U unconditionally across Sol's exact counterexample (200/299 vs 500/500,
      deff=100, alpha=0.49/0.025) and randomized admitted-domain sweep.
    - M1/M2: Fast-path unset candidate face + physical-floor conditionality disclosures and indirect/contextual
      NW-08 cross-link labeling for PMID:41403780 and PMID:38956087."""
    import random as _random

    v38_path = ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"
    comp_path = ROOT / "scripts" / "evaluate_gate0v_composite_release.py"
    wc_path = ROOT / "scripts" / "wetlab_contract.py"
    v38 = _load_mod(v38_path, "r10_v38_suite_mod")
    comp = _load_mod(comp_path, "r10_comp_suite_mod")
    wc = _load_mod(wc_path, "r10_wc_suite_mod")

    def _run_cli(script: Path, flags: list[str], *args: object) -> tuple[int, dict, str]:
        proc = subprocess.run(
            [sys.executable, *flags, str(script), *map(str, args)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        return proc.returncode, json.loads(proc.stdout), proc.stderr.strip()

    # B1: Coupled --nw08-ocr-json cryptographic & route binding
    pvid, mcb_id, bank_id, lot_id = "ISLET1_A4_ARM1B", "MCB-R10-S55-001", "BANK-R10-S55-001", "LOT-R10-S55-001"
    ev_sha = v38._valid_digest("r10_s55_respirometry_evidence_v1")

    leg_b = comp.build_legacy_complete_stage0_observations(lot_id=bank_id, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_b = v38.build_passing_reference_payload(
        lot_id=bank_id, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT
    )
    bank = comp._make_composite_bundle(bank_id, mcb_id, pvid, leg_b, g0v_b)
    qual_b = comp.evaluate_composite_clinical_release(
        bank, legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903, openislet_root=ROOT,
    )
    bank_rec = qual_b["authenticated_bank_qualification_record"]
    store_json = tmp_path / "qa_store.json"
    v38.write_record_to_trusted_qualification_store(store_json, bank_rec, category="bank_qualifications", archived_payload=bank)

    leg_l = comp.build_legacy_complete_stage0_observations(lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_l = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=bank_rec["sha256"], openislet_root=ROOT,
    )
    lot_r1 = comp._make_composite_bundle(lot_id, mcb_id, pvid, leg_l, g0v_l, nw08_route_id="R1_350_stress", nw08_measurement_evidence_sha256=ev_sha)
    lot_r2 = comp._make_composite_bundle(lot_id, mcb_id, pvid, leg_l, g0v_l, nw08_route_id="R2_DZ40", nw08_measurement_evidence_sha256=ev_sha)
    lot_nr = comp._make_composite_bundle(lot_id, mcb_id, pvid, leg_l, g0v_l)

    def _w(name: str, obj: object) -> Path:
        p = tmp_path / name
        p.write_text(json.dumps(obj), encoding="utf-8")
        return p

    f_r1, f_r2, f_nr = _w("lot_r1.json", lot_r1), _w("lot_r2.json", lot_r2), _w("lot_nr.json", lot_nr)
    f_ocr_r2 = _w("ocr_r2.json", v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, route_id="R2_DZ40",
        lot_payload_sha256=lot_r2["payload_sha256"], measured_ocr=1.3164, uncertainty_se=0.0,
        measurement_record_id="OCR-R2-OK", measurement_evidence_sha256=ev_sha, measurement_timestamp_utc="2026-11-29T00:00:00Z",
    ))
    rc, out, err = _run_cli(comp_path, ["-B"], "--repo-root", ROOT, "--lot-json", f_r2, "--trusted-qualification-store", store_json, "--nw08-ocr-json", f_ocr_r2)
    assert rc == 0 and out["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE" and out["nw08_measured_ocr_dispatch_result"]["lot_binding_verified"] is True

    f_ocr_r1 = _w("ocr_r1.json", v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, route_id="R1_350_stress",
        lot_payload_sha256=lot_r1["payload_sha256"], measured_ocr=1.3164, uncertainty_se=0.0,
        measurement_record_id="OCR-R1-FAIL", measurement_evidence_sha256=ev_sha, measurement_timestamp_utc="2026-11-29T00:00:00Z",
    ))
    rc, out, _ = _run_cli(comp_path, ["-B"], "--repo-root", ROOT, "--lot-json", f_r1, "--trusted-qualification-store", store_json, "--nw08-ocr-json", f_ocr_r1)
    assert rc == 3 and out["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE"

    f_ocr_swap = _w("ocr_swap.json", v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, route_id="R2_DZ40",
        lot_payload_sha256=lot_r1["payload_sha256"], measured_ocr=1.3164, uncertainty_se=0.0,
        measurement_record_id="OCR-SWAP", measurement_evidence_sha256=ev_sha, measurement_timestamp_utc="2026-11-29T00:00:00Z",
    ))
    rc, out, _ = _run_cli(comp_path, ["-B"], "--repo-root", ROOT, "--lot-json", f_r1, "--trusted-qualification-store", store_json, "--nw08-ocr-json", f_ocr_swap)
    assert rc == 2 and "HOLD_NW08_COUPLED_ROUTE_ID_MISMATCH" in out["holds"] and out["nw08_measured_ocr_dispatch_result"]["solver_executed"] is False

    f_ocr_stale = _w("ocr_stale.json", v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, route_id="R2_DZ40",
        lot_payload_sha256=v38._valid_digest("old"), measured_ocr=1.097, uncertainty_se=0.0,
        measurement_record_id="OCR-STALE", measurement_evidence_sha256=ev_sha, measurement_timestamp_utc="2026-11-29T00:00:00Z",
    ))
    rc, out, _ = _run_cli(comp_path, ["-B"], "--repo-root", ROOT, "--lot-json", f_r2, "--trusted-qualification-store", store_json, "--nw08-ocr-json", f_ocr_stale)
    assert rc == 2 and "HOLD_NW08_COUPLED_STALE_OR_MISMATCHED_LOT_PAYLOAD_SHA256" in out["holds"]

    f_ocr_nr = _w("ocr_nr.json", v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, route_id="R2_DZ40",
        lot_payload_sha256=lot_nr["payload_sha256"], measured_ocr=1.097, uncertainty_se=0.0,
        measurement_record_id="OCR-NR", measurement_evidence_sha256=ev_sha, measurement_timestamp_utc="2026-11-29T00:00:00Z",
    ))
    rc, out, _ = _run_cli(comp_path, ["-B"], "--repo-root", ROOT, "--lot-json", f_nr, "--trusted-qualification-store", store_json, "--nw08-ocr-json", f_ocr_nr)
    assert rc == 2 and "HOLD_NW08_COUPLED_LOT_MISSING_PLANNED_ROUTE" in out["holds"]

    # B2: Schema-invalid types & out-of-float64-range integers -> structured HOLD exit 2 in -B and -O -B
    f_bad_tier = _w("bad_tier.json", {"qualification_tier": ["BANK_QUALIFICATION"]})
    f_huge_ocr = tmp_path / "huge_ocr.json"
    f_huge_ocr.write_text(f'{{"route_id": "R2_DZ40", "measured_ocr": {10**400}, "uncertainty_se": 0}}', encoding="utf-8")
    f_inf_flt = tmp_path / "inf_flt.json"
    f_inf_flt.write_text('{"route_id": "R2_DZ40", "measured_ocr": 1e500, "uncertainty_se": 0}', encoding="utf-8")
    for flags in (["-B"], ["-O", "-B"]):
        rc1, o1, e1 = _run_cli(v38_path, flags, "--repo-root", ROOT, "--evaluate-lot", f_bad_tier)
        assert rc1 == 2 and o1["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED" and not e1
        rc2, o2, e2 = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_bad_tier)
        assert rc2 == 2 and o2["composite_verdict"] == "HOLD_COMPOSITE_RELEASE" and not e2
        for hf in (f_huge_ocr, f_inf_flt):
            rc3, o3, e3 = _run_cli(v38_path, flags, "--repo-root", ROOT, "--dispatch-nw08-ocr", hf)
            assert rc3 == 2 and o3["adjudicated_verdict"] == "HOLD" and not e3
            rc4, o4, e4 = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_r2, "--trusted-qualification-store", store_json, "--nw08-ocr-json", hf)
            assert rc4 == 2 and o4["composite_verdict"] == "HOLD_COMPOSITE_RELEASE" and not e4

    # B3: Unconditional 0 <= L <= point <= U on Sol's counterexample & randomized sweep
    rb_sol = v38.exact_paired_vehicle_ratio_bounds(
        200, 299, 500, 500, alpha_treated=Decimal("0.49"), alpha_veh=Decimal("0.025"), deff=Decimal("100"), prec=80
    )
    pt_sol = Decimal(200) / Decimal(299)
    assert Decimal(0) <= rb_sol["l_ratio_dec"] <= pt_sol <= rb_sol["u_ratio_dec"]
    assert rb_sol["k_treated_eff_lower"] == 1 and rb_sol["k_treated_eff_upper"] == 2
    assert rb_sol["bounds_ordered_l_le_point_le_u"] is True
    rng = _random.Random(20261129)
    for _ in range(150):
        nt = rng.choice([1, 2, 5, 29, 299, 1000])
        kt = rng.randint(0, nt)
        nv = rng.choice([1, 2, 17, 100, 500])
        kv = rng.randint(0, nv)
        dff = Decimal(rng.choice(["1", "1.7", "3.5", "10", "100", "500"]))
        at = Decimal(rng.choice(["0.005", "0.025", "0.25", "0.49", "0.5"]))
        av = Decimal(rng.choice([x for x in ("0.005", "0.025", "0.25", "0.49", "0.5") if Decimal(x) + at < Decimal(1)]))
        rr = v38.exact_paired_vehicle_ratio_bounds(kt, nt, kv, nv, alpha_treated=at, alpha_veh=av, deff=dff, prec=40)
        assert rr["bounds_ordered_l_le_u"] is True
        if rr["empirical_ratio_point_estimate_dec"] is None:
            assert rr["bounds_ordered_l_le_point_le_u"] is None
        else:
            assert rr["bounds_ordered_l_le_point_le_u"] is True
            assert Decimal(0) <= rr["l_ratio_dec"] <= rr["empirical_ratio_point_estimate_dec"] <= rr["u_ratio_dec"]

    # M1 & M2 disclosures in protocol doc
    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "face_min_mmhg_unrounded = None" in proto_txt
    assert "conditional on actual graft geometry" in proto_txt
    assert "PMID:41403780" in proto_txt and "PMID:38956087" in proto_txt and "indirect to `NW-08`" in proto_txt


def test_56_r11_iip0041_closure(tmp_path: Path) -> None:
    """Round-11 Final Closure for IIP-0041 (DEC-120):
    - B1: Deterministic ITT non-response with omitted endpoint/FU reconciles strictly against CMC (rejects CMC=1).
    - B2: Duplicate clinical rescue rows (RA,RB) vs (RB,RA) are order-independent False in both orders; explicit rescue_lot_id required.
    - B3: Prespecified 3-scenario icc_sensitivity_report & 4-state icc_sensitivity_review_status enforced (HARD HOLD on moderate fail).
    - M1/M2/M3: wwPDB label_asym_id 4X4M asm2 L+M=24 glycan inventory, early n==0 explicit False flags, semantic canonicalization, and 11/11 B4 quote sync."""
    import copy as _copy
    import hashlib as _hashlib

    v36 = _load_mod(ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py", "r11_v36_closure")
    empty_inv = tmp_path / "empty-inv"
    empty_inv.mkdir(parents=True, exist_ok=True)
    v36.configure_runtime_paths(repo_root=ROOT, inv_root=empty_inv)
    store = tmp_path / "r11_store.json"

    plain60 = [
        {"recipient_id": f"R{lot:02d}-{rep}", "lot_id": f"L{lot:02d}", "mcb_id": f"M{lot // 5}",
         "followup_months": 12, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
        for lot in range(15) for rep in range(4)
    ]
    bmap = {r["lot_id"]: r["mcb_id"] for r in plain60}
    cmc_plain = v36._derive_reconciling_cmc_lot_ledger_from_recipients(plain60, bmap)

    # B1: MISSING_PRIMARY_ENDPOINT_OR_LTFU omitting endpoint & follow-up rejects CMC=1 and matches CMC=0
    b1 = _copy.deepcopy(plain60)
    b1[0]["intercurrent_event"] = "MISSING_PRIMARY_ENDPOINT_OR_LTFU"
    b1[0].pop("met_c2b_criteria")
    b1[0].pop("followup_months")
    p_b1_bad, _ = v36.build_valid_gate28a_reference_bundle(store, b1, cohort_id="T56-B1-BAD", lot_to_mcb_manifest=bmap, parallel_cmc_lot_ledger=cmc_plain)
    r_b1_bad = v36.evaluate_gate28a_h1_promotion(p_b1_bad, trusted_clinical_store=store)
    assert r_b1_bad["parallel_cmc_ledger_verified"] is False and any("CMC_OUTCOME_MISMATCH" in f for f in r_b1_bad["failure_reasons"])
    cmc_b1_ok = _copy.deepcopy(cmc_plain)
    cmc_b1_ok[0]["recipient_outcomes"]["R00-0"] = 0
    cmc_b1_ok[0]["c2b_responder_doses_n"] = 3
    p_b1_ok, _ = v36.build_valid_gate28a_reference_bundle(store, b1, cohort_id="T56-B1-OK", lot_to_mcb_manifest=bmap, parallel_cmc_lot_ledger=cmc_b1_ok)
    assert v36.evaluate_gate28a_h1_promotion(p_b1_ok, trusted_clinical_store=store)["parallel_cmc_ledger_verified"] is True

    # B2: Duplicate rescue rows (RA,RB) vs (RB,RA) order-independent False + unindexed rescue rejected
    resc_1 = _copy.deepcopy(plain60)
    resc_1[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RA")
    cmc_ra = v36._derive_reconciling_cmc_lot_ledger_from_recipients(resc_1, bmap)
    d_ab = _copy.deepcopy(plain60)
    d_ab[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RA")
    d_ab.append({**plain60[0], "intercurrent_event": "RESCUE_REPEAT_INFUSION", "rescue_lot_id": "RB"})
    d_ba = _copy.deepcopy(plain60)
    d_ba[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RB")
    d_ba.append({**plain60[0], "intercurrent_event": "RESCUE_REPEAT_INFUSION", "rescue_lot_id": "RA"})
    p_ab, _ = v36.build_valid_gate28a_reference_bundle(store, d_ab, cohort_id="T56-B2-DUP", lot_to_mcb_manifest={**bmap, "RA": "M0", "RB": "M0"}, parallel_cmc_lot_ledger=cmc_ra)
    p_ba, _ = v36.build_valid_gate28a_reference_bundle(store, d_ba, cohort_id="T56-B2-DUP", lot_to_mcb_manifest={**bmap, "RA": "M0", "RB": "M0"}, parallel_cmc_lot_ledger=cmc_ra)
    r_ab = v36.evaluate_gate28a_h1_promotion(p_ab, trusted_clinical_store=store)
    r_ba = v36.evaluate_gate28a_h1_promotion(p_ba, trusted_clinical_store=store)
    assert r_ab == r_ba and r_ab["parallel_cmc_ledger_verified"] is False
    unidx = _copy.deepcopy(plain60)
    unidx[0]["intercurrent_event"] = "RESCUE_REPEAT_INFUSION"
    p_unidx, _ = v36.build_valid_gate28a_reference_bundle(store, unidx, cohort_id="T56-B2-UNIDX", lot_to_mcb_manifest={**bmap, "RA": "M0"}, parallel_cmc_lot_ledger=cmc_ra)
    r_unidx = v36.evaluate_gate28a_h1_promotion(p_unidx, trusted_clinical_store=store)
    assert r_unidx["parallel_cmc_ledger_verified"] is False and any("CLINICAL_RESCUE_MISSING_EXPLICIT_LOT_ID" in f for f in r_unidx["failure_reasons"])

    # B3: 3-scenario ICC sensitivity report + moderate-ICC hard hold + boundary-sensitive disclosure
    p_bal, _ = v36.build_valid_gate28a_reference_bundle(store, plain60, cohort_id="T56-B3-BAL", lot_to_mcb_manifest=bmap, parallel_cmc_lot_ledger=cmc_plain)
    r_bal = v36.evaluate_gate28a_h1_promotion(p_bal, trusted_clinical_store=store)
    assert r_bal["icc_sensitivity_report_attached"] is True and r_bal["boundary_sensitive_under_high_icc"] is True
    assert r_bal["icc_sensitivity_review_status"] == "BOUNDARY_SENSITIVE_DISCLOSED_CLEARS_PRIMARY_AND_MODERATE"
    g30 = [{"recipient_id": f"G-{i:02d}", "lot_id": f"LOT-{(i - 1) // 5 + 1}", "mcb_id": f"MCB-{(i - 1) // 10 + 1}", "followup_months": 12, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"} for i in range(1, 31)]
    p_g30, _ = v36.build_valid_gate28a_reference_bundle(store, g30, cohort_id="T56-B3-MODHOLD")
    r_g30 = v36.evaluate_gate28a_h1_promotion(p_g30, trusted_clinical_store=store)
    assert r_g30["promotion_authorized"] is False and r_g30["icc_sensitivity_review_status"] == "HOLD_FAILS_MODERATE_ICC_SENSITIVITY"

    # M2: Early n==0 rejection explicit False flags
    r_m2 = v36.evaluate_gate28a_h1_promotion({"cohort_id": "T56-M2", **v36.GATE_28A_COMPATIBILITY_TARGET, "includes_reichman": False, "recipients": [{"recipient_id": "X1", "lot_id": "L00", "followup_months": 12, "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}]}, trusted_clinical_store=store)
    assert r_m2["lot_bank_hierarchy_valid"] is False and r_m2["lot_to_mcb_manifest_verified"] is False
    assert r_m2["lot_to_wcb_manifest_verified"] is False and r_m2["parallel_cmc_ledger_verified"] is False
    assert r_m2["icc_sensitivity_report_attached"] is False

    # Pins + B4 11-quote sync check
    sc_path = ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    assert _hashlib.sha256(sc_path.read_bytes()).hexdigest() == v36.PINNED_SIDE_CONTRACT_SHA256 == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
    pinned = json.loads((ROOT / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned["remediation_stage"] == "R13" and pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70
    script_txt = (ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py").read_text(encoding="utf-8")
    for pm in ("10480601", "18023480", "2139669", "28494868", "34130115"):
        for eff in json.loads((ROOT / f"data/extracted/{pm}.json").read_text(encoding="utf-8"))["atomic_effects"]:
            assert f'"quote": {json.dumps(eff["verbatim_evidence_quote"])}' in script_txt


def test_57_r11_iip0042_coaligned_narrowing_closure() -> None:
    """Round-11 IIP-0042 + shared SHIELD narrowing regression checks (B1/B2/B3/B4/M1)."""
    root = Path(__file__).resolve().parents[1]
    v37 = _load_mod(root / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r11_w5")
    v39 = _load_mod(root / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r11_w5")

    assert v37.run_gate30_atg_xreact_decision_table_self_tests()["total_cases"] == 74
    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["all_passed"] is True and st37["total_cases"] == 104

    # 0037-B1 / 0039-B1: Stratified 8:1 (9/9) and 20:1 (20/21) and 1:20 (1/21) -> HOLD; SPR & cyto FAIL preserved
    for mod in (v37, v39):
        for sup, kobs in (((80.0,) * 9, (0,) * 9), ((80.0,) * 20 + (0.0,), (0,) * 21), ((80.0,) + (10.0,) * 20, (0,) * 21)):
            r = mod.evaluate_gate30_shield_spr(
                mod.build_valid_shield_spr_observation(
                    n_eff_per_donor=60,
                    donor_suppressions=sup,
                    donor_k_obs=kobs,
                    sampling_design_class="STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT",
                )
            )
            assert r["verdict"] == "HOLD"
            assert r["derived_summary"]["suppression_inference_authorized_by_sampling_design"] is False
            assert any("STRATIFIED_COHORT_REQUIRES_TARGET_WEIGHTED_SUPPRESSION_ESTIMATOR" in rs for rs in r["reasons"])
        r_cyto = mod.evaluate_gate30_shield_spr(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_k_obs=(18,) + (0,) * 8,
                sampling_design_class="STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT",
            )
        )
        assert r_cyto["verdict"] == "FAIL"

    # 0037-B2: Cross-run linked Fab without independent IgG on fab_run -> HOLD_INVALID
    ctrl_bad = v37.build_valid_xreact_controls()
    ctrl_bad["normal_rabbit_igg_isotype_valid"] = False
    ctrl_bad["fab2_vs_intact_igg_deconvolution"]["direct_fab_c3d_max_pct"] = 20.0
    lot_b = v37.build_valid_xreact_lot("LOT-B")
    lot_b["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    lot_b["independent_matched_igg_isotype_valid"] = True
    lot_b["independent_matched_igg_isotype_lot_id"] = "IND-IGG-LOT-B"
    lot_b["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control("LOT-B", "RUN_LOT-B_PLATE_01", "IND-IGG-LOT-B")
    ]
    for obs in lot_b["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
        if obs["stratum"] == "sc_islet_cd64t_null" and obs["dose_ug_ml"] > 0.0:
            obs["fab2_deconvolution"]["fab2_c3d_pct"] = 20.0
    r_b2 = v37.evaluate_gate30_atg_xreact({"controls": ctrl_bad, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b]})
    assert r_b2["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY" and not any(rs.startswith("[FAIL]") for rs in r_b2["reasons"])

    # 0037-B3: Invalid 0 ug/mL vehicle + 4.9% positive exposures -> HOLD_INVALID
    ctrl_ok = v37.build_valid_xreact_controls()
    lot_v = v37.build_valid_xreact_lot("LOT-B")
    for obs in lot_v["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null":
            val = 100.0 if obs["dose_ug_ml"] == 0.0 else 4.9
            obs["c3d_pct"] = val
            obs["fab2_deconvolution"]["intact_igg_c3d_pct"] = val
            obs["matched_rabbit_igg"]["c3d_pct"] = 0.4
    r_b3 = v37.evaluate_gate30_atg_xreact({"controls": ctrl_ok, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_v]})
    assert r_b3["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY" and not any(rs.startswith("[FAIL]") for rs in r_b3["reasons"])


def test_58_r11_iip0043_closure(tmp_path: Path) -> None:
    """Round-11 Final Closure for IIP-0043 (DEC-122):
    - B1: Mandatory fail-closed enforcement of require_trusted_nw08_ocr_record=True (4-state
      acceptance matrix across Python API & CLI in -B/-O -B, biological FAIL preservation, strict
      bool validation, and uncoupled standalone --evaluate-lot HOLD_NW08_REQUIRED_OCR_RECORD_MISSING).
    - B2: Standalone unbound --dispatch-nw08-ocr emits release_authorizing=False recursively in -B & -O -B.
    - B3: Narrow Gate 0V-Kill exact Clopper-Pearson directional confidence strictly to deff==1.0
      (Sol exchangeable binary mixture N=1000, k=0, deff=2.0161290322580645 -> HOLD_CLUSTERED_DEFF_GT_1_REQUIRES_CLUSTER_LEVEL_INFERENCE).
    - B4: MAX_JSON_NESTING_DEPTH=64 + injected parser RecursionError mapped to structured exit-2 HOLD across all 3 CLI intake paths + trusted store.
    - M1: Zero-denominator boundary conventions (0/0 -> point=None, bounds_ordered_l_le_point_le_u=None; k>0/0 -> +Infinity)."""
    v38_path = ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"
    comp_path = ROOT / "scripts" / "evaluate_gate0v_composite_release.py"
    wc_path = ROOT / "scripts" / "wetlab_contract.py"
    v38 = _load_mod(v38_path, "r11_v38_suite_mod")
    comp = _load_mod(comp_path, "r11_comp_suite_mod")
    wc = _load_mod(wc_path, "r11_wc_suite_mod")

    def _run_cli(script: Path, flags: list[str], *args: object) -> tuple[int, dict, str]:
        proc = subprocess.run(
            [sys.executable, *flags, str(script), *map(str, args)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        assert not proc.stderr.strip(), f"Unexpected stderr: {proc.stderr}"
        return proc.returncode, json.loads(proc.stdout), proc.stderr.strip()

    def _has_release_auth_true(obj: object) -> bool:
        stack = [obj]
        while stack:
            cur = stack.pop()
            if isinstance(cur, dict):
                if cur.get("release_authorizing") is True:
                    return True
                stack.extend(v for v in cur.values() if isinstance(v, (dict, list)))
            elif isinstance(cur, list):
                stack.extend(v for v in cur if isinstance(v, (dict, list)))
        return False

    def _w(name: str, obj: object) -> Path:
        p = tmp_path / name
        p.write_text(json.dumps(obj, sort_keys=True), encoding="utf-8")
        return p

    # Build verified MCB bank + QA stores
    pvid, mcb_id, bank_id, lot_id = "ISLET1_A4_ARM1B", "MCB-R11-S58-001", "BANK-R11-S58-001", "LOT-R11-S58-001"
    ev_sha = v38._valid_digest("r11_s58_respirometry_v1")
    leg_b = comp.build_legacy_complete_stage0_observations(lot_id=bank_id, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_b = v38.build_passing_reference_payload(
        lot_id=bank_id, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT
    )
    bank = comp._make_composite_bundle(bank_id, mcb_id, pvid, leg_b, g0v_b)
    qual_b = comp.evaluate_composite_clinical_release(
        bank, legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903, openislet_root=ROOT,
    )
    assert qual_b["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    assert qual_b["release_authorizing"] is False and qual_b["bank_qualification_authorized"] is True
    bank_rec = qual_b["authenticated_bank_qualification_record"]

    store_no_ocr = tmp_path / "qa_store_no_ocr.json"
    v38.write_record_to_trusted_qualification_store(store_no_ocr, bank_rec, category="bank_qualifications", archived_payload=bank)

    leg_l = comp.build_legacy_complete_stage0_observations(lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid)
    g0v_l = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=bank_rec["sha256"], openislet_root=ROOT,
    )
    lot_r2_req = comp._make_composite_bundle(
        lot_id, mcb_id, pvid, leg_l, g0v_l,
        nw08_route_id="R2_DZ40", nw08_measurement_evidence_sha256=ev_sha, require_trusted_nw08_ocr_record=True,
    )
    lot_r1_req = comp._make_composite_bundle(
        lot_id, mcb_id, pvid, leg_l, g0v_l,
        nw08_route_id="R1_350_stress", nw08_measurement_evidence_sha256=ev_sha, require_trusted_nw08_ocr_record=True,
    )
    ocr_r2_pass = v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, route_id="R2_DZ40",
        lot_payload_sha256=lot_r2_req["payload_sha256"], measured_ocr=1.097, uncertainty_se=0.0,
        measurement_record_id="OCR-S58-R2-OK", measurement_evidence_sha256=ev_sha, measurement_timestamp_utc="2026-11-29T00:00:00Z",
    )
    ocr_r1_fail = v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb_id, product_variant_id=pvid, route_id="R1_350_stress",
        lot_payload_sha256=lot_r1_req["payload_sha256"], measured_ocr=1.3164, uncertainty_se=0.0,
        measurement_record_id="OCR-S58-R1-FAIL", measurement_evidence_sha256=ev_sha, measurement_timestamp_utc="2026-11-29T00:00:00Z",
    )
    store_with_ocr = tmp_path / "qa_store_with_ocr.json"
    v38.write_record_to_trusted_qualification_store(store_with_ocr, bank_rec, category="bank_qualifications", archived_payload=bank)
    v38.write_record_to_trusted_qualification_store(store_with_ocr, ocr_r2_pass, category="nw08_ocr_records")
    v38.write_record_to_trusted_qualification_store(store_with_ocr, ocr_r1_fail, category="nw08_ocr_records")

    f_r2_req, f_r1_req = _w("lot_r2_req.json", lot_r2_req), _w("lot_r1_req.json", lot_r1_req)
    f_ocr_r2, f_ocr_r1 = _w("ocr_r2.json", ocr_r2_pass), _w("ocr_r1.json", ocr_r1_fail)

    # B1: 4-state release acceptance matrix (Python API + CLI -B & -O -B) + bio FAIL preservation + strict bool
    s1_api = comp.evaluate_composite_clinical_release(
        lot_r2_req, legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_with_ocr, openislet_root=ROOT,
    )
    assert s1_api["composite_verdict"] == "HOLD_NW08_REQUIRED_OCR_RECORD_MISSING" and s1_api["release_authorizing"] is False
    s2_api = comp.evaluate_composite_clinical_release(
        lot_r2_req, legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_no_ocr, openislet_root=ROOT, nw08_ocr_record=ocr_r2_pass,
    )
    assert s2_api["composite_verdict"] == "HOLD_COMPOSITE_RELEASE" and s2_api["release_authorizing"] is False
    s3_api = comp.evaluate_composite_clinical_release(
        lot_r1_req, legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_with_ocr, openislet_root=ROOT, nw08_ocr_record=ocr_r1_fail,
    )
    assert s3_api["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE" and s3_api["release_authorizing"] is False
    s4_api = comp.evaluate_composite_clinical_release(
        lot_r2_req, legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=store_with_ocr, openislet_root=ROOT, nw08_ocr_record=ocr_r2_pass,
    )
    assert s4_api["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE" and s4_api["release_authorizing"] is False and s4_api["simulated_clinical_pass"] is True


    # Exercise the native producer's actual PASS and HOLD shapes, with no adapter
    # fixture translating lot_binding first. Both remain physically incomplete.
    master = _load_mod(ROOT / "scripts/verify_stage0_master_gate_topology.py", "r11_shadow_master")
    topology = json.loads((ROOT / master.TOPOLOGY_REL).read_text())
    for native in (s1_api, s4_api):
        adapted = master.adapt_gate_envelope(native, topology)
        assert adapted["product_id"] == native["lot_binding"]["canonical_product_variant_id"] == pvid
        assert adapted["bank_id"] == native["lot_binding"]["mcb_id"] == mcb_id
        assert native["physical_qualification_complete"] is False
        assert native["release_authorizing"] is False
        assert any("PHYSICAL_QUALIFICATION_INCOMPLETE_BLOCKED" in v for v in adapted["scope_violations"])
        for field, conflicting in (("product_id", "CONFLICT-PROD"),
                                   ("supplied_product_variant_id", "WAVE6_ARM_A"),
                                   ("product_variant_id", "UNKNOWN-ALIAS")):
            bad = master.adapt_gate_envelope({**native, field: conflicting}, topology)
            assert any("PRODUCT_" in reason for reason in bad["scope_violations"])
        # ARM_1B and Wave 6 arm A identify distinct canonical products.
        with pytest.raises(ValueError, match="Native product"):
            comp.emit_gate0v_modeled_receipt_v2_round5(
                native, arm_id="A", lot_id=lot_id, bank_id=mcb_id,
                construct_manifest_sha256=comp.hashlib.sha256(b"synthetic").hexdigest(), openislet_root=ROOT,
            )

    g0v_bf = copy.deepcopy(g0v_l)
    g0v_bf["cxadr_ko_present"] = True
    g0v_bf["payload_sha256"] = v38.compute_canonical_lot_sha256(g0v_bf)
    f_bf_req = _w("lot_bf_req.json", comp._make_composite_bundle(
        lot_id, mcb_id, pvid, leg_l, g0v_bf, nw08_route_id="R2_DZ40", require_trusted_nw08_ocr_record=True
    ))
    bad_rt = copy.deepcopy(lot_r2_req)
    bad_rt["require_trusted_nw08_ocr_record"] = "true"
    bad_rt["payload_sha256"] = comp.compute_composite_payload_sha256(bad_rt)
    f_bad_rt = _w("bad_rt.json", bad_rt)

    # B2: Standalone unbound --dispatch-nw08-ocr -> release_authorizing=False recursively
    f_sa_ocr = _w("sa_ocr.json", {"route_id": "R2_DZ40", "measured_ocr": 1.097, "uncertainty_se": 0.0})

    # B4: Depth > 64 & monkeypatched RecursionError across all 3 CLI intake paths + trusted store
    f_deep = tmp_path / "deep_70.json"
    f_deep.write_text('{"a":' * 70 + "1" + "}" * 70, encoding="utf-8")
    f_empty = tmp_path / "empty.json"
    f_empty.write_text("{}", encoding="utf-8")

    for flags in (["-B"], ["-O", "-B"]):
        rc1, o1, _ = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_r2_req, "--trusted-qualification-store", store_with_ocr)
        assert rc1 == 2 and o1["composite_verdict"] == "HOLD_NW08_REQUIRED_OCR_RECORD_MISSING" and o1["release_authorizing"] is False
        rc2, o2, _ = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_r2_req, "--trusted-qualification-store", store_no_ocr, "--nw08-ocr-json", f_ocr_r2)
        assert rc2 == 2 and o2["composite_verdict"] == "HOLD_COMPOSITE_RELEASE" and o2["release_authorizing"] is False
        rc3, o3, _ = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_r1_req, "--trusted-qualification-store", store_with_ocr, "--nw08-ocr-json", f_ocr_r1)
        assert rc3 == 3 and o3["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE" and o3["release_authorizing"] is False
        rc4, o4, _ = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_r2_req, "--trusted-qualification-store", store_with_ocr, "--nw08-ocr-json", f_ocr_r2)
        assert rc4 == 0 and o4["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE" and o4["release_authorizing"] is False and o4["simulated_clinical_pass"] is True
        rcbf, obf, _ = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_bf_req, "--trusted-qualification-store", store_with_ocr)
        assert rcbf == 3 and obf["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE" and obf["release_authorizing"] is False and "HOLD_NW08_REQUIRED_OCR_RECORD_MISSING" in obf["holds"]
        rcnb, onb, _ = _run_cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_bad_rt, "--trusted-qualification-store", store_with_ocr)
        assert rcnb == 2 and onb["release_authorizing"] is False and "HOLD_NW08_COUPLED_INVALID_REQUIRE_TRUSTED_OCR_FLAG" in onb["holds"]

        rc_sa, o_sa, _ = _run_cli(v38_path, flags, "--repo-root", ROOT, "--dispatch-nw08-ocr", f_sa_ocr)
        assert rc_sa == 0 and o_sa["binding_mode"] == "STANDALONE_UNBOUND_DIAGNOSTIC_ONLY" and o_sa["lot_binding_verified"] is False
        assert o_sa["release_authorizing"] is False and o_sa["solver_cleared_oxygen_floor_diagnostic"] is True and not _has_release_auth_true(o_sa)

        for script, cli_args in (
            (v38_path, ("--repo-root", ROOT, "--evaluate-lot", f_deep)),
            (v38_path, ("--repo-root", ROOT, "--dispatch-nw08-ocr", f_deep)),
            (comp_path, ("--repo-root", ROOT, "--lot-json", f_deep)),
            (comp_path, ("--repo-root", ROOT, "--lot-json", f_r2_req, "--trusted-qualification-store", f_deep)),
        ):
            rc_d, o_d, _ = _run_cli(script, flags, *cli_args)
            assert rc_d == 2 and o_d["release_authorizing"] is False and any("JSON_DEPTH_OR_RECURSION_LIMIT_EXCEEDED" in h for h in o_d["holds"])

        mp_code = (
            f"import json, importlib.util; from pathlib import Path\n"
            f"def _l(n,p): s=importlib.util.spec_from_file_location(n,str(p)); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m\n"
            f"v38=_l('v',{str(v38_path)!r}); comp=_l('c',{str(comp_path)!r}); ep=Path({str(f_empty)!r})\n"
            f"def _b(*a,**k): raise RecursionError('injected')\n"
            f"json.loads=v38.json.loads=comp.json.loads=_b\n"
            f"r1,c1=v38.evaluate_wholegraft_gate0v_lot_file(ep,openislet_root=Path({str(ROOT)!r}))\n"
            f"r2,c2=v38.evaluate_nw08_measured_ocr_file(ep,openislet_root=Path({str(ROOT)!r}))\n"
            f"r3,c3=comp.evaluate_composite_lot_file(ep,legacy_evaluator=None,gate0v_evaluator=None,openislet_root=Path({str(ROOT)!r}))\n"
            f"assert c1==2 and c2==2 and c3==2 and r1['release_authorizing'] is False and r2['release_authorizing'] is False and r3['release_authorizing'] is False\n"
        )
        proc_mp = subprocess.run([sys.executable, *flags, "-c", mp_code], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        assert proc_mp.returncode == 0, f"RecursionError monkeypatch failed: {proc_mp.stderr}"

    # B3: Sol exchangeable binary count mixture counterexample (N=1000, k=0, deff=2.0161290322580645)
    sol_deff = Decimal("2.0161290322580645")
    sol_u = v38.exact_component_probability_ratio_upper(0, 1000, Decimal("0.025"), (Decimal("1.0"),), deff=sol_deff, prec=80)
    assert sol_u["n_treated_eff"] == 496 and sol_u["exact_directional_confidence_certified"] is False
    assert sol_u["adjudication_disposition"] == "HOLD_CLUSTERED_DEFF_GT_1_REQUIRES_CLUSTER_LEVEL_INFERENCE"
    g0v_sol = copy.deepcopy(g0v_b)
    g0v_sol["clustering_and_independence_spec"]["clustering_design_effect_deff"] = "2.0161290322580645"
    r_sol = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(v38._seal(g0v_sol), openislet_root=ROOT)
    assert r_sol["verdict"] == "HOLD_CLUSTERED_DEFF_GT_1_REQUIRES_CLUSTER_LEVEL_INFERENCE"
    assert r_sol["exact_directional_confidence_certified"] is False and r_sol["release_authorizing"] is False

    # M1: Zero-denominator boundary conventions (0/0 vs k>0/0)
    z00 = v38.exact_paired_vehicle_ratio_bounds(0, 100, 0, 100, prec=60)
    z50 = v38.exact_paired_vehicle_ratio_bounds(5, 100, 0, 100, prec=60)
    assert z00["empirical_ratio_point_estimate_dec"] is None and z00["bounds_ordered_l_le_point_le_u"] is None and z00["bounds_ordered_l_le_u"] is True
    assert z50["empirical_ratio_point_estimate_dec"] == Decimal("Infinity") and z50["bounds_ordered_l_le_point_le_u"] is True
    proto_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "bounds_ordered_l_le_point_le_u = None" in proto_txt and "HOLD_CLUSTERED_DEFF_GT_1_REQUIRES_CLUSTER_LEVEL_INFERENCE" in proto_txt and "HOLD_NW08_REQUIRED_OCR_RECORD_MISSING" in proto_txt and "MAX_JSON_NESTING_DEPTH = 64" in proto_txt


def test_59_r12_iip0041_closure(tmp_path: Path) -> None:
    """Round-12 Final Closure for IIP-0041 (DEC-120):
    - B1: Top-level control flags (`primary_peer_reviewed_full_text_verified`,
      `parallel_cmc_readiness_ledger_disclosed`) injectively bound in `cohort_canonical_sha256`
      and reconciled against SOURCE_VERIFICATION_ATTESTATION (deleting/toggling fails closed).
    - B2: Equivalent recipient `working_cell_bank_id` <-> `wcb_id` normalized before hashing
      so unchanged stored attestations verify cleanly while conflicts alter digest and fail closed.
    - B3: Contradictory duplicate clinical rescue identities (`RA -> M0/WR-A`, `RB -> M1/WR-B`)
      route unconditionally through full fail-closed ancestry nullification identically in both row orders.
    - M1/M2: Explicit rescue fields strictly narrowed to `rescue_lot_id` / `rescue_lot_ids`
      (rejecting `rescue_repeat_lot_id` / `rescue_repeat_lot_ids`) and accurate Gate 28-C scope wording."""
    import copy as _copy
    import hashlib as _hashlib

    v36 = _load_mod(ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py", "r12_v36_closure")
    empty_inv = tmp_path / "empty-inv"
    empty_inv.mkdir(parents=True, exist_ok=True)
    v36.configure_runtime_paths(repo_root=ROOT, inv_root=empty_inv)
    store = tmp_path / "r12_store.json"

    recs120 = [
        {
            "recipient_id": f"R{lot:02d}-{rep}",
            "lot_id": f"L{lot:02d}",
            "mcb_id": f"M{lot // 3}",
            "followup_months": 12,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
        }
        for lot in range(30)
        for rep in range(4)
    ]
    mcb120 = {f"L{lot:02d}": f"M{lot // 3}" for lot in range(30)}

    # B1: Both False -> HOLD; deleting both or toggling False->True changes digest & invalidates attestations
    p_false, _ = v36.build_valid_gate28a_reference_bundle(
        store,
        recs120,
        cohort_id="T59-B1-FALSE",
        primary_peer_reviewed_full_text_verified=False,
        parallel_cmc_readiness_ledger_disclosed=False,
    )
    r_false = v36.evaluate_gate28a_h1_promotion(p_false, trusted_clinical_store=store)
    assert r_false["status"] == "HOLD_H1_AT_88PCT" and r_false["promotion_authorized"] is False
    assert r_false["source_verification_attestation_verified"] is False
    p_del = _copy.deepcopy(p_false)
    p_del.pop("primary_peer_reviewed_full_text_verified")
    p_del.pop("parallel_cmc_readiness_ledger_disclosed")
    r_del = v36.evaluate_gate28a_h1_promotion(p_del, trusted_clinical_store=store)
    assert r_del["cohort_canonical_sha256"] != r_false["cohort_canonical_sha256"]
    assert r_del["promotion_authorized"] is False and r_del["prespecification_attestation_verified"] is False
    assert r_del["source_verification_attestation_verified"] is False

    # B2: Equivalent recipient working_cell_bank_id <-> wcb_id preserves digest & passes unchanged attestations
    wcb_recs = _copy.deepcopy(recs120)
    for r in wcb_recs:
        if r["lot_id"] == "L00":
            r["wcb_id"] = "W0"
    p_wcb, _ = v36.build_valid_gate28a_reference_bundle(store, wcb_recs, cohort_id="T59-B2-WCB")
    r_wcb = v36.evaluate_gate28a_h1_promotion(p_wcb, trusted_clinical_store=store)
    assert r_wcb["promotion_authorized"] is True
    p_swap = _copy.deepcopy(p_wcb)
    for r in p_swap["recipients"]:
        if "wcb_id" in r:
            r["working_cell_bank_id"] = r.pop("wcb_id")
    r_swap = v36.evaluate_gate28a_h1_promotion(p_swap, trusted_clinical_store=store)
    assert r_swap["cohort_canonical_sha256"] == r_wcb["cohort_canonical_sha256"]
    assert r_swap["promotion_authorized"] is True and r_swap["prespecification_attestation_verified"] is True
    p_both = _copy.deepcopy(p_wcb)
    for r in p_both["recipients"]:
        if "wcb_id" in r:
            r["working_cell_bank_id"] = r["wcb_id"]
    r_both = v36.evaluate_gate28a_h1_promotion(p_both, trusted_clinical_store=store)
    assert r_both["cohort_canonical_sha256"] == r_wcb["cohort_canonical_sha256"] and r_both["promotion_authorized"] is True
    p_conf = _copy.deepcopy(p_wcb)
    p_conf["recipients"][0]["working_cell_bank_id"] = "W_OTHER"
    r_conf = v36.evaluate_gate28a_h1_promotion(p_conf, trusted_clinical_store=store)
    assert r_conf["cohort_canonical_sha256"] != r_wcb["cohort_canonical_sha256"]
    assert r_conf["promotion_authorized"] is False and r_conf["lot_bank_hierarchy_valid"] is False

    # B3: Contradictory duplicate rescue identities (RA->M0/WR-A vs RB->M1/WR-B) nullify ancestry in both orders
    resc_mcb = {**mcb120, "RA": "M0", "RB": "M1"}
    resc_wcb = {"RA": "WR-A", "RB": "WR-B"}
    ra_only = _copy.deepcopy(recs120)
    ra_only[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RA")
    cmc_ra = v36._derive_reconciling_cmc_lot_ledger_from_recipients(ra_only, resc_mcb, lot_to_wcb_manifest=resc_wcb)
    dup_ab = _copy.deepcopy(recs120)
    dup_ab[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RA")
    dup_ab.append({**recs120[0], "intercurrent_event": "RESCUE_REPEAT_INFUSION", "rescue_lot_id": "RB"})
    dup_ba = _copy.deepcopy(recs120)
    dup_ba[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RB")
    dup_ba.append({**recs120[0], "intercurrent_event": "RESCUE_REPEAT_INFUSION", "rescue_lot_id": "RA"})
    p_ab, _ = v36.build_valid_gate28a_reference_bundle(
        store, dup_ab, cohort_id="T59-B3-DUP",
        lot_to_mcb_manifest=resc_mcb, lot_to_wcb_manifest=resc_wcb, parallel_cmc_lot_ledger=cmc_ra,
    )
    p_ba, _ = v36.build_valid_gate28a_reference_bundle(
        store, dup_ba, cohort_id="T59-B3-DUP",
        lot_to_mcb_manifest=resc_mcb, lot_to_wcb_manifest=resc_wcb, parallel_cmc_lot_ledger=cmc_ra,
    )
    r_ab = v36.evaluate_gate28a_h1_promotion(p_ab, trusted_clinical_store=store)
    r_ba = v36.evaluate_gate28a_h1_promotion(p_ba, trusted_clinical_store=store)
    assert r_ab == r_ba
    assert r_ab["status"] == "HOLD_H1_AT_88PCT" and r_ab["promotion_authorized"] is False
    assert r_ab["parallel_cmc_ledger_verified"] is False and r_ab["lot_bank_hierarchy_valid"] is False
    assert r_ab["lot_to_mcb_manifest_verified"] is False and r_ab["lot_to_wcb_manifest_verified"] is False
    assert r_ab["deff"] is None and r_ab["n_eff"] is None and r_ab["k_eff"] is None
    assert r_ab["icc_sensitivity_report_attached"] is False and r_ab["icc_sensitivity_report"] is None

    # M1: Undocumented rescue_repeat_lot_id / rescue_repeat_lot_ids fail closed
    cmc_ra_plain = v36._derive_reconciling_cmc_lot_ledger_from_recipients(ra_only, {**mcb120, "RA": "M0"})
    for bad_key, bad_val in (("rescue_repeat_lot_id", "RA"), ("rescue_repeat_lot_ids", ["RA"])):
        r_bad_in = _copy.deepcopy(recs120)
        r_bad_in[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", **{bad_key: bad_val})
        p_bad, _ = v36.build_valid_gate28a_reference_bundle(
            store, r_bad_in, cohort_id=f"T59-M1-{bad_key}",
            lot_to_mcb_manifest={**mcb120, "RA": "M0"}, parallel_cmc_lot_ledger=cmc_ra_plain,
        )
        out_bad = v36.evaluate_gate28a_h1_promotion(p_bad, trusted_clinical_store=store)
        assert out_bad["parallel_cmc_ledger_verified"] is False and out_bad["promotion_authorized"] is False
        assert any("CLINICAL_RESCUE_MISSING_EXPLICIT_LOT_ID" in f for f in out_bad["failure_reasons"])
        assert any("UNRECOGNIZED_CLINICAL_RESCUE_LOT_ALIAS" in f for f in out_bad["failure_reasons"])

    # M2 + R12 pins
    sc_path = ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    assert _hashlib.sha256(sc_path.read_bytes()).hexdigest() == v36.PINNED_SIDE_CONTRACT_SHA256 == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
    pinned = json.loads((ROOT / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned["remediation_stage"] == "R13" and pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70
    assert "Gate 28-A/CMC and Gate 28-B unit suites (Gate 28-C0/C1 remain prespecified research criteria outside the installed runtime evaluator)" in pinned["portable_receipt_scope_note"]


def test_60_r12_iip0042_closure() -> None:
    """Round-12 Final Closure for IIP-0042 + shared SHIELD (0039-B1, 0037-B1..B4, M1/M2)."""
    v37 = _load_mod(ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r12_w5")
    v39 = _load_mod(ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r12_w5")

    assert v37.run_gate30_atg_xreact_decision_table_self_tests()["total_cases"] == 74
    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["all_passed"] is True and st37["total_cases"] == 104

    # Shared 0039-B1 (WT15 QC before bio FAIL), 0037-B2 (14-donor bridge topology), 0037-B3 (strict allowlist), 0039-M1
    for mod in (v37, v39):
        base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_wt = copy.deepcopy(base)
        c_wt["on_target_analytes"][3]["ic50_l95_nm"] = 650.0
        c_wt["on_target_analytes"][3]["ic50_u95_nm"] = 800.0
        c_wt["on_target_analytes"][3]["peptide_reagent_lot_id"] = "WT15_WRONG_LOT"
        r_wt = mod.evaluate_gate30_shield_spr(c_wt)
        assert r_wt["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and not any(x.startswith("[FAIL]") for x in r_wt["reasons"])

        c_b14 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,) * 14, donor_suppressions=(20.0,) * 14)
        c_b14["tcell_blockade_and_apc_cytotoxicity_donors"][13]["expression_batch_ids"] = [f"BATCH_ECOLI_{i:02d}" for i in range(1, 15)]
        c_b14["tcell_blockade_and_apc_cytotoxicity_donors"][13]["apc_cytotoxicity_l95_pct"] = 2.0
        r_b14 = mod.evaluate_gate30_shield_spr(c_b14)
        assert r_b14["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_b14["derived_summary"]["suppression_independent_joint_clusters_n"] == 1
        assert not any(x.startswith("[FAIL]") for x in r_b14["reasons"])

        c_gy = copy.deepcopy(base)
        c_gy["tcell_blockade_and_apc_cytotoxicity_donors"][0]["gy018_independence_justification"]["independent_experimental_unit"] = (
            "four microscopy fields within each replicate well"
        )
        assert mod.evaluate_gate30_shield_spr(c_gy)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        r_neg = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(-5.0,) * 9))
        assert r_neg["derived_summary"]["suppression_l95_t_diagnostic_only_pct"] == -5.0
        assert r_neg["derived_summary"]["suppression_u95_t_diagnostic_only_pct"] == -5.0

    # 0037-B1 (0.0 ug/mL vehicle pos-ctrl failure quarantines HLA-E 50%) & 0037-B4 (unconditional cross-run Fab IgG)
    ctrl_ok = v37.build_valid_xreact_controls()
    lot_v = v37.build_valid_xreact_lot("LOT-B")
    lot_v["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_VEH_FAIL", "cd3_pos_ctrl_pct": 40.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    for obs in lot_v["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null":
            if obs["dose_ug_ml"] == 0.0:
                obs["plate_or_run_id"] = "RUN_LOT-B_VEH_FAIL"
                obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_VEH_FAIL"
            elif obs["dose_ug_ml"] in (1.0, 5.0, 15.0):
                obs["hla_e_binding_retention_pct"] = 50.0
    r_v = v37.evaluate_gate30_atg_xreact({"controls": ctrl_ok, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_v]})
    assert r_v["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY" and not any(x.startswith("[FAIL]") for x in r_v["reasons"])

    lot_x = v37.build_valid_xreact_lot("LOT-B")
    lot_x["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    for obs in lot_x["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
    r_xh = v37.evaluate_gate30_atg_xreact({"controls": ctrl_ok, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_x]})
    assert r_xh["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"

    sc37 = json.loads((ROOT / "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text("utf-8"))
    assert v37.CANONICAL_TRACKB_ELIGIBILITY_RULE == sc37["locked_owner_policy"]["trackb_eligibility_rule"]


def test_61_r12_iip0043_closure(tmp_path: Path) -> None:
    """Round-12 IIP-0043 final closure:
    - 0038-B1: Missing/invalid clustering_and_independence_spec NEVER defaults deff=1.0
      (deff=None, exact_directional_confidence_certified=False recursively, HOLD exit 2,
      preserving deterministic biological FAIL_HARD_STOP); independent_biological_units_n >= 6
      (6 -> 3 fails closed); reconciled per_unit_counts required for multi-well assays
      (CONDITIONAL_ON_EXTERNALLY_VALIDATED_WITHIN_WELL_INDEPENDENCE_DEFF_EQ_1) vs single-cell
      unit-matched (EXACT_INDEPENDENT_BINOMIAL_BONFERRONI_DEFF_EQ_1_UNIT_MATCHED).
    - 0038-B2: Exact-Decimal boundary JSON decoding rejects nonzero float64 underflow
      (-1e-400, 1e-400 -> NONZERO_FLOAT_UNDERFLOW_REJECTED) and signed negative zero
      (-0.0, "-0.0" -> INVALID_NEGATIVE_OR_SIGNED_ZERO_BOUNDARY_VALUE) across standalone
      --dispatch-nw08-ocr and coupled --nw08-ocr-json; JSON number 1.00000000000000001
      matches JSON string "1.00000000000000001" identically across --evaluate-lot & --lot-json.
    - 0038-M1 & 0038-M3: 48.58% reference design fraction & conditional modeled release scope.
    """
    import ast as _ast
    import copy as _copy
    from decimal import Decimal as _Decimal

    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "openislet_v38_r12_test")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "openislet_comp_r12_test")
    v38_path = ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"
    comp_path = ROOT / "scripts" / "evaluate_gate0v_composite_release.py"

    # Zero ast.Assert nodes in BOTH scripts
    for sp in (v38_path, comp_path):
        assert sum(1 for n in _ast.walk(_ast.parse(sp.read_text(encoding="utf-8"))) if isinstance(n, _ast.Assert)) == 0

    # Protocol & receipt M1 / M3 scope checks
    doc_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    assert "reference design fraction of `48.58%`" in doc_txt
    assert "Conditional Modeled Release Scope" in doc_txt
    assert "CONDITIONAL_ON_EXTERNALLY_VALIDATED_WITHIN_WELL_INDEPENDENCE_DEFF_EQ_1" in doc_txt
    assert "NONZERO_FLOAT_UNDERFLOW_REJECTED" in doc_txt

    pinned_38 = json.loads(
        (ROOT / "data" / "extracted" / "iip0043_wholegraft_gate0v_and_calibration_v0.8.0.json").read_text(encoding="utf-8")
    )
    assert pinned_38["schema_version"] == "0.8.0-exp031-r17-v20"
    assert pinned_38["graft_5lineage_composition"]["composition_scope"] == "reference_design_fraction_lot_composition_unmeasured"
    assert pinned_38["part_a_gate0v_outward_taylor_decimal_bounds"]["adversarial_contract_tests"]["passed_cases"] == 129
    assert pinned_38["part_b_nw08_ccby4_calibration_and_layer4_margins"]["nw08_live_dispatch_solver_tests"]["passed_tests"] == 33

    pinned_comp = json.loads(
        (ROOT / "data" / "extracted" / "iip0043_composite_release_evaluator_v0.8.0.json").read_text(encoding="utf-8")
    )
    assert pinned_comp["schema_version"] == "0.8.0-exp031-composite-release-v16-r17"
    assert pinned_comp["passed_cases"] == 87 and pinned_comp["all_passed"] is True

    # Real file-based CLI checks in BOTH -B and -O -B
    pv = "ISLET1_A4_ARM1B"
    lot_b, lot_c, mcb = "R12-TEST-BANK-1", "R12-TEST-CLIN-1", "MCB-R12-TEST"
    ev_sha = v38._valid_digest("test_61_r12_ev")

    g0v_bank = v38.build_passing_reference_payload(
        lot_id=lot_b, mcb_id=mcb, product_variant_id=pv, qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT
    )
    leg_bank = comp.build_legacy_complete_stage0_observations(lot_id=lot_b, mcb_id=mcb, product_variant_id=pv)
    bank_bundle = comp._make_composite_bundle(lot_b, mcb, pv, leg_bank, g0v_bank)
    bank_rec = v38.build_authenticated_bank_qualification_record(
        mcb_id=mcb, product_variant_id=pv, bank_lot_id=lot_b, bank_payload_sha256=bank_bundle["payload_sha256"]
    )
    store_p = tmp_path / "trusted_store_r12.json"
    v38.write_record_to_trusted_qualification_store(
        store_p, bank_rec, category="bank_qualifications", archived_payload=bank_bundle
    )

    g0v_clin = v38.build_passing_reference_payload(
        lot_id=lot_c, mcb_id=mcb, product_variant_id=pv,
        qualification_tier="LOT_RELEASE_SURROGATE", bridged_mcb_qualification_sha256=bank_rec["sha256"],
        openislet_root=ROOT,
    )
    leg_clin = comp.build_legacy_complete_stage0_observations(lot_id=lot_c, mcb_id=mcb, product_variant_id=pv)
    clin_bundle = comp._make_composite_bundle(
        lot_c, mcb, pv, leg_clin, g0v_clin, nw08_route_id="R2_DZ40", nw08_measurement_evidence_sha256=ev_sha
    )
    f_clin = tmp_path / "clin_r12.json"
    f_clin.write_text(json.dumps(clin_bundle, sort_keys=True), encoding="utf-8")

    # B1 probes: missing spec, 6 -> 3, mutated partition, missing spec + cxadr hard-stop
    g0v_miss = _copy.deepcopy(g0v_bank)
    g0v_miss.pop("clustering_and_independence_spec", None)
    v38._seal(g0v_miss)
    f_miss = tmp_path / "b1_miss.json"
    f_miss.write_text(json.dumps(g0v_miss, sort_keys=True), encoding="utf-8")

    g0v_u3 = _copy.deepcopy(g0v_bank)
    g0v_u3["clustering_and_independence_spec"]["independent_biological_units_n"] = 3
    v38._seal(g0v_u3)
    f_u3 = tmp_path / "b1_u3.json"
    f_u3.write_text(json.dumps(g0v_u3, sort_keys=True), encoding="utf-8")

    g0v_mut = _copy.deepcopy(g0v_bank)
    g0v_mut["gate0v_kill_stress_ap1903"]["normoxia_baseline"]["beta"]["per_unit_counts"]["ap1903_24h"][0]["n"] += 1
    v38._seal(g0v_mut)
    f_mut = tmp_path / "b1_mut.json"
    f_mut.write_text(json.dumps(g0v_mut, sort_keys=True), encoding="utf-8")

    g0v_cx = _copy.deepcopy(g0v_miss)
    g0v_cx["cxadr_ko_present"] = True
    v38._seal(g0v_cx)
    f_cx = tmp_path / "b1_miss_cx.json"
    f_cx.write_text(json.dumps(g0v_cx, sort_keys=True), encoding="utf-8")

    # B2 probes: OCR -1e-400 and -0.0; deff 1.00000000000000001 JSON number vs JSON string
    f_sa_uf = tmp_path / "ocr_sa_uf.json"
    f_sa_uf.write_text('{"route_id": "R2_DZ40", "measured_ocr": 1.097, "uncertainty_se": -1e-400}', encoding="utf-8")
    f_sa_sz = tmp_path / "ocr_sa_sz.json"
    f_sa_sz.write_text('{"route_id": "R2_DZ40", "measured_ocr": 1.097, "uncertainty_se": -0.0}', encoding="utf-8")

    ocr_ok = v38.build_bound_nw08_ocr_record(
        lot_id=lot_c, mcb_id=mcb, product_variant_id=pv, route_id="R2_DZ40",
        lot_payload_sha256=clin_bundle["payload_sha256"], measured_ocr=1.097, uncertainty_se=0.0,
        measurement_record_id="OCR-R12-TEST-1", measurement_evidence_sha256=ev_sha,
        measurement_timestamp_utc="2026-11-29T01:00:00Z",
    )
    f_cp_uf = tmp_path / "ocr_cp_uf.json"
    f_cp_uf.write_text(
        json.dumps(ocr_ok, sort_keys=True).replace('"uncertainty_se": 0.0', '"uncertainty_se": -1e-400'),
        encoding="utf-8",
    )

    g0v_d_str = _copy.deepcopy(g0v_bank)
    g0v_d_str["clustering_and_independence_spec"]["clustering_design_effect_deff"] = "1.00000000000000001"
    v38._seal(g0v_d_str)
    f_d_str = tmp_path / "deff_str.json"
    f_d_str.write_text(json.dumps(g0v_d_str, sort_keys=True), encoding="utf-8")

    g0v_d_num = _copy.deepcopy(g0v_bank)
    g0v_d_num["clustering_and_independence_spec"]["clustering_design_effect_deff"] = _Decimal("1.00000000000000001")
    v38._seal(g0v_d_num)
    f_d_num = tmp_path / "deff_num.json"
    f_d_num.write_text(v38._canonical_json_dumps(g0v_d_num), encoding="utf-8")
    f_d_num_comp = tmp_path / "deff_num_comp.json"
    f_d_num_comp.write_text(
        v38._canonical_json_dumps(comp._make_composite_bundle(lot_b, mcb, pv, leg_bank, g0v_d_num)),
        encoding="utf-8",
    )

    for flags in (["-B"], ["-O", "-B"]):
        r_m = subprocess.run([sys.executable, *flags, str(v38_path), "--evaluate-lot", str(f_miss)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        jm = json.loads(r_m.stdout)
        assert r_m.returncode == 2 and jm["clustering_design_effect_deff"] is None and jm["exact_directional_confidence_certified"] is False
        assert jm["confidence_scope"] == "UNCERTIFIED_MISSING_OR_INVALID_SAMPLING_SPEC" and jm["release_authorizing"] is False

        r_u = subprocess.run([sys.executable, *flags, str(v38_path), "--evaluate-lot", str(f_u3)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        ju = json.loads(r_u.stdout)
        assert r_u.returncode == 2 and "HOLD_INSUFFICIENT_INDEPENDENT_BIOLOGICAL_UNITS" in ju["holds"] and ju["exact_directional_confidence_certified"] is False

        r_p = subprocess.run([sys.executable, *flags, str(v38_path), "--evaluate-lot", str(f_mut)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        jp = json.loads(r_p.stdout)
        assert r_p.returncode == 2 and "HOLD_SAMPLING_UNIT_PARTITION_MISMATCH_OR_INSUFFICIENT_UNITS" in jp["holds"] and jp["exact_directional_confidence_certified"] is False

        r_c = subprocess.run([sys.executable, *flags, str(v38_path), "--evaluate-lot", str(f_cx)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        jc = json.loads(r_c.stdout)
        assert r_c.returncode == 3 and jc["verdict"] == "FAIL_HARD_STOP" and jc["exact_directional_confidence_certified"] is False

        for fp, tok in ((f_sa_uf, "NONZERO_FLOAT_UNDERFLOW_REJECTED"), (f_sa_sz, "INVALID_NEGATIVE_OR_SIGNED_ZERO_BOUNDARY_VALUE")):
            ro = subprocess.run([sys.executable, *flags, str(v38_path), "--dispatch-nw08-ocr", str(fp)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
            jo = json.loads(ro.stdout)
            assert ro.returncode == 2 and jo["adjudicated_verdict"] == "HOLD" and jo["release_authorizing"] is False and jo["solver_executed"] is False
            assert any(tok in h for h in jo["holds"])

        rco = subprocess.run(
            [sys.executable, *flags, str(comp_path), "--lot-json", str(f_clin), "--trusted-qualification-store", str(store_p), "--nw08-ocr-json", str(f_cp_uf)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        jco = json.loads(rco.stdout)
        assert rco.returncode == 2 and jco["composite_verdict"] == "HOLD_COMPOSITE_RELEASE" and jco["release_authorizing"] is False
        assert any("NONZERO_FLOAT_UNDERFLOW_REJECTED" in h for h in jco["holds"])

        rds = subprocess.run([sys.executable, *flags, str(v38_path), "--evaluate-lot", str(f_d_str)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        rdn = subprocess.run([sys.executable, *flags, str(v38_path), "--evaluate-lot", str(f_d_num)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        jds, jdn = json.loads(rds.stdout), json.loads(rdn.stdout)
        assert rds.returncode == 2 and rdn.returncode == 2
        assert jds["verdict"] == jdn["verdict"] == "HOLD_CLUSTERED_DEFF_GT_1_REQUIRES_CLUSTER_LEVEL_INFERENCE"
        assert jds["exact_directional_confidence_certified"] is False and jdn["exact_directional_confidence_certified"] is False

        rcn = subprocess.run([sys.executable, *flags, str(comp_path), "--lot-json", str(f_d_num_comp)], cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True)
        jcn = json.loads(rcn.stdout)
        assert rcn.returncode == 2 and jcn["composite_verdict"] == "HOLD_CLUSTERED_DEFF_GT_1_REQUIRES_CLUSTER_LEVEL_INFERENCE"
        assert jcn["release_authorizing"] is False and (jcn.get("gate0v_result_summary") or {}).get("exact_directional_confidence_certified") is False


def test_62_r13_iip0041_closure(tmp_path: Path) -> None:
    """Round-13 Final Closure for IIP-0041 (DEC-120):
    - B1: Single-row clinical-vs-CMC rescue identity/lineage contradiction (RA -> M0/WR-A vs
      CMC RB -> M1/WR-B), omitted CMC rescue row, AND compound substitution + unrelated
      malformed split-lot planned_doses_n run unconditionally BEFORE ordinary CMC validation
      can short-circuit them, emitting rescue-identity diagnostics and routing through full
      fail-closed ancestry nullification identically across row orders, while matching RA promotes.
    - M1: Undocumented *rescue*lot* alias keys (e.g., rescue_repeat_lot_id: null) rejected BY
      KEY PRESENCE even when value is None/null/empty or intercurrent_event == 'NONE'.
    - M2: Accurate embedded-reference provenance wording for Gravina 942-bp CDS comparison."""
    import copy as _copy
    import hashlib as _hashlib

    v36 = _load_mod(ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py", "r13_v36_closure")
    empty_inv = tmp_path / "empty-inv"
    empty_inv.mkdir(parents=True, exist_ok=True)
    v36.configure_runtime_paths(repo_root=ROOT, inv_root=empty_inv)
    store = tmp_path / "r13_store.json"

    recs120 = [
        {
            "recipient_id": f"R{lot:02d}-{rep}",
            "lot_id": f"L{lot:02d}",
            "mcb_id": f"M{lot // 3}",
            "followup_months": 12,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
        }
        for lot in range(30)
        for rep in range(4)
    ]
    mcb_base = {f"L{lot:02d}": f"M{lot // 3}" for lot in range(30)}
    mcb_full = {**mcb_base, "RA": "M0", "RB": "M1"}
    wcb_full = {"RA": "WR-A", "RB": "WR-B"}

    clin_ra = _copy.deepcopy(recs120)
    clin_ra[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RA")
    clin_ra_rev = list(reversed(_copy.deepcopy(clin_ra)))

    cmc_ra = v36._derive_reconciling_cmc_lot_ledger_from_recipients(
        clin_ra, mcb_full, lot_to_wcb_manifest=wcb_full
    )
    cmc_rb = _copy.deepcopy(cmc_ra)
    for row in cmc_rb:
        if row.get("lot_type") == "RESCUE_REPEAT_LOT":
            row["lot_id"] = "RB"
            row["mcb_id"] = "M1"
            row["wcb_id"] = "WR-B"
    cmc_omit = [row for row in cmc_ra if row.get("lot_type") != "RESCUE_REPEAT_LOT"]

    # B1 positive control: matching RA promotes with verified ancestry & ICC outputs
    p_match, _ = v36.build_valid_gate28a_reference_bundle(
        store, clin_ra, cohort_id="T62-B1-MATCH-RA",
        lot_to_mcb_manifest=mcb_full, lot_to_wcb_manifest=wcb_full, parallel_cmc_lot_ledger=cmc_ra,
    )
    r_match = v36.evaluate_gate28a_h1_promotion(p_match, trusted_clinical_store=store)
    assert r_match["status"] == "PROMOTE_H1_88_TO_90" and r_match["promotion_authorized"] is True
    assert r_match["parallel_cmc_ledger_verified"] is True and r_match["lot_bank_hierarchy_valid"] is True
    assert r_match["lot_to_mcb_manifest_verified"] is True and r_match["lot_to_wcb_manifest_verified"] is True
    assert r_match["icc_sensitivity_report_attached"] is True and r_match["deff"] is not None

    # B1 clean substitution (RA vs RB) — order-independent full fail-closed ancestry nullification
    p_sub_fwd, _ = v36.build_valid_gate28a_reference_bundle(
        store, clin_ra, cohort_id="T62-B1-SUB-RA-RB",
        lot_to_mcb_manifest=mcb_full, lot_to_wcb_manifest=wcb_full, parallel_cmc_lot_ledger=cmc_rb,
    )
    p_sub_rev, _ = v36.build_valid_gate28a_reference_bundle(
        store, clin_ra_rev, cohort_id="T62-B1-SUB-RA-RB",
        lot_to_mcb_manifest=mcb_full, lot_to_wcb_manifest=wcb_full, parallel_cmc_lot_ledger=cmc_rb,
    )
    r_sub_fwd = v36.evaluate_gate28a_h1_promotion(p_sub_fwd, trusted_clinical_store=store)
    r_sub_rev = v36.evaluate_gate28a_h1_promotion(p_sub_rev, trusted_clinical_store=store)
    assert r_sub_fwd == r_sub_rev
    for r_chk in (r_sub_fwd,):
        assert r_chk["status"] == "HOLD_H1_AT_88PCT" and r_chk["promotion_authorized"] is False
        assert r_chk["parallel_cmc_ledger_verified"] is False and r_chk["lot_bank_hierarchy_valid"] is False
        assert r_chk["lot_to_mcb_manifest_verified"] is False and r_chk["lot_to_wcb_manifest_verified"] is False
        assert r_chk["deff"] is None and r_chk["n_eff"] is None and r_chk["k_eff"] is None
        assert r_chk["icc_sensitivity_report_attached"] is False and r_chk["icc_sensitivity_report"] is None
        assert any("CLINICAL_RESCUE_LOT_ID_MISMATCH_IN_CMC_LEDGER" in f for f in r_chk["failure_reasons"])
        assert any("CMC_EXTRA_RESCUE_LOT_OMITTED_FROM_CLINICAL_COHORT" in f for f in r_chk["failure_reasons"])
        assert any("CLINICAL_CMC_RESCUE_IDENTITY_CONFLICT" in f for f in r_chk["failure_reasons"])

    # B1 omitted CMC rescue row -> full fail-closed ancestry nullification
    p_omit, _ = v36.build_valid_gate28a_reference_bundle(
        store, clin_ra, cohort_id="T62-B1-OMIT-CMC",
        lot_to_mcb_manifest=mcb_full, lot_to_wcb_manifest=wcb_full, parallel_cmc_lot_ledger=cmc_omit,
    )
    r_omit = v36.evaluate_gate28a_h1_promotion(p_omit, trusted_clinical_store=store)
    assert r_omit["status"] == "HOLD_H1_AT_88PCT" and r_omit["promotion_authorized"] is False
    assert r_omit["parallel_cmc_ledger_verified"] is False and r_omit["lot_bank_hierarchy_valid"] is False
    assert r_omit["lot_to_mcb_manifest_verified"] is False and r_omit["lot_to_wcb_manifest_verified"] is False
    assert r_omit["deff"] is None and r_omit["n_eff"] is None and r_omit["k_eff"] is None
    assert r_omit["icc_sensitivity_report_attached"] is False and r_omit["icc_sensitivity_report"] is None
    assert any("CLINICAL_RESCUE_OMITTED_FROM_CMC_LEDGER" in f for f in r_omit["failure_reasons"])
    assert any("CLINICAL_CMC_RESCUE_IDENTITY_CONFLICT" in f for f in r_omit["failure_reasons"])

    # B1 compound case: RA vs RB + unrelated malformed split-lot planned_doses_n (both row orders)
    cmc_comp_fwd = _copy.deepcopy(cmc_rb)
    for row in cmc_comp_fwd:
        if row.get("lot_id") == "L01":
            row["planned_doses_n"] = 1
    cmc_comp_rev = list(reversed(_copy.deepcopy(cmc_comp_fwd)))
    p_cf, _ = v36.build_valid_gate28a_reference_bundle(
        store, clin_ra, cohort_id="T62-B1-COMP-FWD",
        lot_to_mcb_manifest=mcb_full, lot_to_wcb_manifest=wcb_full, parallel_cmc_lot_ledger=cmc_comp_fwd,
    )
    p_cr, _ = v36.build_valid_gate28a_reference_bundle(
        store, clin_ra_rev, cohort_id="T62-B1-COMP-REV",
        lot_to_mcb_manifest=mcb_full, lot_to_wcb_manifest=wcb_full, parallel_cmc_lot_ledger=cmc_comp_rev,
    )
    r_cf = v36.evaluate_gate28a_h1_promotion(p_cf, trusted_clinical_store=store)
    r_cr = v36.evaluate_gate28a_h1_promotion(p_cr, trusted_clinical_store=store)
    assert r_cf["failure_reasons"] == r_cr["failure_reasons"]
    for r_c in (r_cf, r_cr):
        assert r_c["status"] == "HOLD_H1_AT_88PCT" and r_c["promotion_authorized"] is False
        assert r_c["parallel_cmc_ledger_verified"] is False and r_c["lot_bank_hierarchy_valid"] is False
        assert r_c["lot_to_mcb_manifest_verified"] is False and r_c["lot_to_wcb_manifest_verified"] is False
        assert r_c["deff"] is None and r_c["n_eff"] is None and r_c["k_eff"] is None
        assert r_c["icc_sensitivity_report_attached"] is False and r_c["icc_sensitivity_report"] is None
        assert any("CLINICAL_RESCUE_LOT_ID_MISMATCH_IN_CMC_LEDGER" in f for f in r_c["failure_reasons"])
        assert any("CMC_EXTRA_RESCUE_LOT_OMITTED_FROM_CLINICAL_COHORT" in f for f in r_c["failure_reasons"])
        assert any("CLINICAL_CMC_RESCUE_IDENTITY_CONFLICT" in f for f in r_c["failure_reasons"])
        assert any("failed evaluate_cmc_attempted_lot_readiness" in f for f in r_c["failure_reasons"])

    # M1: Null/empty undocumented *rescue*lot* alias keys rejected BY PRESENCE even on NONE recipients
    for idx_m1, (bad_k, bad_v) in enumerate((
        ("rescue_repeat_lot_id", None),
        ("rescue_repeat_lot_ids", None),
        ("rescue_repeat_lot_id", ""),
        ("rescue_repeat_lot_ids", []),
    )):
        rec_null = _copy.deepcopy(recs120)
        rec_null[0][bad_k] = bad_v
        p_null, _ = v36.build_valid_gate28a_reference_bundle(store, rec_null, cohort_id=f"T62-M1-{idx_m1}")
        r_null = v36.evaluate_gate28a_h1_promotion(p_null, trusted_clinical_store=store)
        assert r_null["status"] == "HOLD_H1_AT_88PCT" and r_null["promotion_authorized"] is False
        assert r_null["parallel_cmc_ledger_verified"] is False
        assert any("UNRECOGNIZED_CLINICAL_RESCUE_LOT_ALIAS" in f for f in r_null["failure_reasons"])

    # M2 + R13 pins
    sc_path = ROOT / "data" / "protocols" / "iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json"
    assert _hashlib.sha256(sc_path.read_bytes()).hexdigest() == v36.PINNED_SIDE_CONTRACT_SHA256 == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
    pinned = json.loads((ROOT / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json").read_text(encoding="utf-8"))
    assert pinned["remediation_stage"] == "R13" and pinned["gate_28a_and_cmc_unit_tests"]["total_cases"] == 70
    assert "embedded-reference comparison" in pinned["portable_receipt_scope_note"].lower()
    assert "76300c42" in pinned["portable_receipt_scope_note"]
    assert "outside the public snapshot" in pinned["portable_receipt_scope_note"]
    assert "embedded-reference comparison" in pinned["gravina_2023_sequence_comparison"]["note"].lower()
    assert "outside the public snapshot" in pinned["gravina_2023_sequence_comparison"]["note"]
    doc_txt = (ROOT / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    assert "embedded-reference comparison" in doc_txt.lower() and "outside the public snapshot" in doc_txt


def test_63_r13_iip0042_closure() -> None:
    """Round-13 Co-Aligned Subtractive Closure for IIP-0042 + shared SHIELD (0037-B1/B2/B3, 0039-B1/B2, M1-M3)."""
    v37 = _load_mod(ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r13_w5")
    v39 = _load_mod(ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r13_w5")

    assert v37.run_gate30_atg_xreact_decision_table_self_tests()["total_cases"] == 74
    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["all_passed"] is True and st37["total_cases"] == 104

    # Shared 0039-B1 / 0037-B2 (HIP11 parent-batch + WT15 off-target lot), 0039-B2/0037-M1 (physicochemical hold), 0037-B3 (trackb trigger), 0039-M1/M2
    for mod in (v37, v39):
        base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        r_p = mod.evaluate_gate30_shield_spr(base)
        assert r_p["verdict"] == "PASS"
        assert r_p["derived_summary"]["physicochemical_out_of_spec_disposition"] == "HOLD_INVALID_OR_MISSING_INPUT_UNQUALIFIED_MATERIAL"
        assert r_p["derived_summary"]["suppression_responder_u95_scope"] == "DESCRIPTIVE_DIAGNOSTIC_ONLY_NO_MARGINAL_UPPER_COVERAGE_GUARANTEE"
        assert r_p["derived_summary"]["fwer_bound_scope"] == "FIXED_ROSTER_DONOR_CYTOTOXICITY_FAMILY_ONLY_NOT_UNION_WITH_SPR_OR_SUPPRESSION"
        assert r_p["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        c_hip = copy.deepcopy(base)
        c_hip["register_qc_records"]["expression_batch_ids"] = ["UNDECLARED_COMP2_BATCH_99"]
        c_hip["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_hip["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_hip = mod.evaluate_gate30_shield_spr(c_hip)
        assert r_hip["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and not any(x.startswith("[FAIL]") for x in r_hip["reasons"])

        c_ot = copy.deepcopy(base)
        for row in c_ot["off_target_controls"]:
            if row["analyte_id"] == "HLA-DQ8-trans + WT InsB:9-23":
                row["selectivity_l95_fold"] = 2.0
                row["selectivity_u95_fold"] = 5.0
                row["peptide_reagent_lot_id"] = "REAGENT_WT15_WRONG_OT99"
        r_ot = mod.evaluate_gate30_shield_spr(c_ot)
        assert r_ot["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and not any(x.startswith("[FAIL]") for x in r_ot["reasons"])

        c_oos = copy.deepcopy(base)
        c_oos["sec_mals_dls_monomer_coformulation"]["comp2_monomer_pct"] = 92.0
        c_oos["sec_mals_dls_monomer_coformulation"]["comp2_t006_alone_monomer_qc_passed"] = False
        r_oos = mod.evaluate_gate30_shield_spr(c_oos)
        assert r_oos["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and r_oos["derived_summary"]["failure_domain"] is None
        assert any("PHYSICOCHEMICAL_OUT_OF_SPEC_MATERIAL_UNQUALIFIED_HOLD" in x for x in r_oos["reasons"])

        c_c2 = copy.deepcopy(base)
        c_c2["on_target_analytes"][3]["ic50_l95_nm"] = 650.0
        c_c2["on_target_analytes"][3]["ic50_u95_nm"] = 800.0
        r_c2 = mod.evaluate_gate30_shield_spr(c_c2)
        assert r_c2["verdict"] == "FAIL" and r_c2["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_c2["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_SHIELD1_ONLY_COMP2_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )

    # 0037-B1: Cross-run Fab unconditionally withheld even with independent_matched_igg_controls metadata
    ctrl_ok = v37.build_valid_xreact_controls()
    lot_xr = v37.build_valid_xreact_lot("LOT-B")
    lot_xr["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    lot_xr["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control("LOT-B", "RUN_LOT-B_FAB_02", "IND-IGG-FAB-02")
    ]
    for obs in lot_xr["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
        obs["fab2_deconvolution"]["independent_matched_igg_isotype_valid"] = True
        obs["fab2_deconvolution"]["independent_matched_igg_isotype_lot_id"] = "IND-IGG-FAB-02"
        if obs["stratum"] == "sc_islet_cd64t_null" and obs["dose_ug_ml"] > 0.0:
            obs["fab2_deconvolution"]["fab2_c3d_pct"] = 25.0
    r_xr = v37.evaluate_gate30_atg_xreact({"controls": ctrl_ok, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_xr]})
    assert r_xr["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(x.startswith("[FAIL]") for x in r_xr["reasons"])
    assert any("CROSS_RUN_FAB_DECONVOLUTION_UNSUPPORTED_REQUIRES_SAME_RUN_PAIRED_CONTROL" in x for x in r_xr["reasons"])


def test_64_r13_iip0043_closure(tmp_path: Path) -> None:
    """Round-13 closure for IIP-0043 (DEC-122): 0038-B1..B4 and 0038-M1/M2."""
    expected_scope = "CONDITIONAL_ON_MODELED_ASSUMPTIONS_PENDING_PHYSICAL_QUALIFICATION"
    v38_path = ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"
    comp_path = ROOT / "scripts" / "evaluate_gate0v_composite_release.py"
    v38 = _load_mod("scripts/verify_iip0043_wholegraft_gate0v_and_calibration.py", "openislet_v38_r13_test")
    comp = _load_mod("scripts/evaluate_gate0v_composite_release.py", "openislet_comp_r13_test")
    wc = _load_mod("scripts/wetlab_contract.py", "openislet_wc_r13_test")

    # 0. Zero ast.Assert nodes, protocol doc clauses, and R13 receipt pins
    for sp in (v38_path, comp_path):
        assert sum(1 for n in ast.walk(ast.parse(sp.read_text(encoding="utf-8"))) if isinstance(n, ast.Assert)) == 0

    doc_txt = (ROOT / "docs" / "GATE-0V-WHOLEGRAFT-PROTOCOL.md").read_text(encoding="utf-8")
    for token in (
        "HARD_STOP_ADVERSE_PER_UNIT_POST_AP1903_VIRAL_ESCAPE",
        "HOLD_UNEXPECTED_PER_UNIT_COUNTS_IN_SINGLE_CELL_MODE",
        "HOLD_SAMPLING_UNIT_SUBSET_OR_ID_CONTRADICTION",
        "HOLD_NW08_REQUIRED_OCR_NOT_PERMITTED_ON_BANK_QUALIFICATION",
        expected_scope,
        "submitted_clustering_design_effect_deff_unvalidated",
    ):
        assert token in doc_txt, f"Missing protocol token: {token}"

    pinned_38 = json.loads(
        (ROOT / "data" / "extracted" / "iip0043_wholegraft_gate0v_and_calibration_v0.8.0.json").read_text(encoding="utf-8")
    )
    assert pinned_38["schema_version"] == "0.8.0-exp031-r17-v20"
    assert pinned_38["part_a_gate0v_outward_taylor_decimal_bounds"]["adversarial_contract_tests"]["passed_cases"] == 129
    assert pinned_38["part_b_nw08_ccby4_calibration_and_layer4_margins"]["nw08_live_dispatch_solver_tests"]["passed_tests"] == 33

    pinned_comp = json.loads(
        (ROOT / "data" / "extracted" / "iip0043_composite_release_evaluator_v0.8.0.json").read_text(encoding="utf-8")
    )
    assert pinned_comp["schema_version"] == "0.8.0-exp031-composite-release-v16-r17"
    assert pinned_comp["passed_cases"] == 87 and pinned_comp["all_passed"] is True

    # Build clean reference fixtures
    pv = "ISLET1_A4_ARM1B"
    mcb, bank_id, lot_id = "MCB-R13-T64", "BANK-R13-T64", "LOT-R13-T64"
    ev_sha = v38._valid_digest("test_64_r13_ocr_evidence")

    g0v_bank = v38.build_passing_reference_payload(
        lot_id=bank_id, mcb_id=mcb, product_variant_id=pv, qualification_tier="BANK_QUALIFICATION", openislet_root=ROOT
    )
    leg_bank = comp.build_legacy_complete_stage0_observations(lot_id=bank_id, mcb_id=mcb, product_variant_id=pv)
    bank_bundle = comp._make_composite_bundle(bank_id, mcb, pv, leg_bank, g0v_bank)
    bank_api = comp.evaluate_composite_clinical_release(
        bank_bundle,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert bank_api["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    assert bank_api["qualification_scope"] == expected_scope and bank_api["physical_qualification_complete"] is False
    bank_rec = bank_api["authenticated_bank_qualification_record"]

    # Autologous API tier qualification_scope check (0038-B4)
    auto_pv = "ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN"
    auto_proc = v38.build_authenticated_process_qualification_record(
        process_qual_id="APQ-R13-T64", product_variant_id=auto_pv
    )
    auto_store = tmp_path / "qa_auto_r13.json"
    v38.write_record_to_trusted_qualification_store(auto_store, auto_proc, category="process_qualifications")
    g0v_auto = v38.build_passing_reference_payload(
        lot_id="LOT-AUTO-R13-T64", mcb_id="AUTOLOGOUS_NONE", product_variant_id=auto_pv,
        qualification_tier="AUTOLOGOUS_D1B_PROCESS_QUAL",
        process_qualification_ref_sha256=auto_proc["sha256"], openislet_root=ROOT,
    )
    auto_api = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(
        g0v_auto, trusted_qualification_store=auto_store, openislet_root=ROOT
    )
    assert auto_api["verdict"] == "PASS_WHOLEGRAFT_AUTOLOGOUS_PROCESS_QUAL"
    assert auto_api["qualification_scope"] == expected_scope and auto_api["physical_qualification_complete"] is False

    # Clean OCR-backed clinical lot + BOTH external store layouts
    leg_lot = comp.build_legacy_complete_stage0_observations(lot_id=lot_id, mcb_id=mcb, product_variant_id=pv)
    g0v_clin = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb, product_variant_id=pv,
        qualification_tier="LOT_RELEASE_SURROGATE", bridged_mcb_qualification_sha256=bank_rec["sha256"],
        openislet_root=ROOT,
    )
    lot_clin = comp._make_composite_bundle(
        lot_id, mcb, pv, leg_lot, g0v_clin,
        nw08_route_id="R2_DZ40", nw08_measurement_evidence_sha256=ev_sha, require_trusted_nw08_ocr_record=True,
    )
    ocr_clin = v38.build_bound_nw08_ocr_record(
        lot_id=lot_id, mcb_id=mcb, product_variant_id=pv, route_id="R2_DZ40",
        lot_payload_sha256=lot_clin["payload_sha256"], measured_ocr=1.097, uncertainty_se=0.0,
        measurement_record_id="OCR-R13-T64-CLIN", measurement_evidence_sha256=ev_sha,
        measurement_timestamp_utc="2026-11-29T00:00:00Z",
    )

    store_reg = tmp_path / "qa_r13_reg.json"
    store_dir = tmp_path / "qa_r13_dir"
    for st in (store_reg, store_dir):
        v38.write_record_to_trusted_qualification_store(st, bank_rec, category="bank_qualifications", archived_payload=bank_bundle)
        v38.write_record_to_trusted_qualification_store(st, ocr_clin, category="nw08_ocr_records")

    # 0038-B1 fixtures: single-cell adverse supplemental per_unit_counts, single-cell clean per_unit_counts, multi-well malformed+adverse
    g0v_sc = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb, product_variant_id=pv,
        qualification_tier="LOT_RELEASE_SURROGATE", bridged_mcb_qualification_sha256=bank_rec["sha256"],
        independent_biological_units_n=6_000_000,
        independent_sampling_unit_class="INDEPENDENT_SINGLE_CELL_OR_LIMITING_DILUTION_UNIT",
        openislet_root=ROOT,
    )
    g0v_sc_adv = copy.deepcopy(g0v_sc)
    supp_arm = copy.deepcopy(g0v_bank["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"])
    supp_arm["beta"]["per_unit_counts"]["infected_viral_pos_72h"][0]["k"] = 1
    g0v_sc_adv["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"] = supp_arm
    v38._seal(g0v_sc_adv)
    lot_sc_adv = comp._make_composite_bundle(lot_id, mcb, pv, leg_lot, g0v_sc_adv)

    g0v_sc_clean = copy.deepcopy(g0v_sc)
    g0v_sc_clean["gate0v_kill_stress_ap1903"]["normoxia_baseline"]["beta"]["per_unit_counts"] = copy.deepcopy(
        g0v_bank["gate0v_kill_stress_ap1903"]["normoxia_baseline"]["beta"]["per_unit_counts"]
    )
    v38._seal(g0v_sc_clean)
    lot_sc_clean = comp._make_composite_bundle(lot_id, mcb, pv, leg_lot, g0v_sc_clean)

    g0v_mw_mal_adv = copy.deepcopy(g0v_clin)
    supp_mal = copy.deepcopy(g0v_bank["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"])
    supp_mal["beta"]["per_unit_counts"]["infected_viral_pos_72h"][0]["unit_id"] = ""
    supp_mal["beta"]["per_unit_counts"]["infected_viral_pos_72h"][1]["k"] = 1
    g0v_mw_mal_adv["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"] = supp_mal
    v38._seal(g0v_mw_mal_adv)
    lot_mw_mal_adv = comp._make_composite_bundle(lot_id, mcb, pv, leg_lot, g0v_mw_mal_adv)

    # 0038-B2 fixtures: same-well 125 > 90 subset contradiction & unit-ID mismatch
    g0v_b2_sub = copy.deepcopy(g0v_bank)
    div_rows = g0v_b2_sub["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]["per_unit_counts"]["direct_infected_veh_72h"]
    div_rows[0]["k"] = 125
    for idx in range(1, len(div_rows)):
        div_rows[idx]["k"] = 0
    v38._seal(g0v_b2_sub)
    bank_b2_sub = comp._make_composite_bundle(bank_id, mcb, pv, leg_bank, g0v_b2_sub)

    g0v_b2_uid = copy.deepcopy(g0v_bank)
    g0v_b2_uid["gate0v_kill_stress_ap1903"]["active_or_persistent_cvb4_infection"]["beta"]["per_unit_counts"]["direct_infected_veh_72h"][-1]["unit_id"] = "WELL-99"
    v38._seal(g0v_b2_uid)

    # 0038-B3 fixtures: bank with require_trusted_nw08_ocr_record=True + QA-registered bank OCR sidecar
    bank_req_ocr = comp._make_composite_bundle(
        bank_id, mcb, pv, leg_bank, g0v_bank,
        nw08_route_id="R2_DZ40", nw08_measurement_evidence_sha256=ev_sha, require_trusted_nw08_ocr_record=True,
    )
    bank_ocr_sc = v38.build_bound_nw08_ocr_record(
        lot_id=bank_id, mcb_id=mcb, product_variant_id=pv, route_id="R2_DZ40",
        lot_payload_sha256=bank_req_ocr["payload_sha256"], measured_ocr=1.097, uncertainty_se=0.0,
        measurement_record_id="OCR-R13-T64-BANK", measurement_evidence_sha256=ev_sha,
        measurement_timestamp_utc="2026-11-29T00:00:00Z",
    )
    forged_brec = v38.build_authenticated_bank_qualification_record(
        mcb_id=mcb, product_variant_id=pv, bank_lot_id=bank_id,
        bank_payload_sha256=bank_req_ocr["payload_sha256"],
        verdict="PASS_COMPOSITE_BANK_QUALIFICATION", operational_tier="BANK_QUALIFICATION",
    )
    g0v_dep_b3 = v38.build_passing_reference_payload(
        lot_id=lot_id, mcb_id=mcb, product_variant_id=pv,
        qualification_tier="LOT_RELEASE_SURROGATE", bridged_mcb_qualification_sha256=forged_brec["sha256"],
        openislet_root=ROOT,
    )
    dep_lot_b3 = comp._make_composite_bundle(lot_id, mcb, pv, leg_lot, g0v_dep_b3)
    store_b3_reg = tmp_path / "qa_r13_b3_reg.json"
    store_b3_dir = tmp_path / "qa_r13_b3_dir"
    for stb in (store_b3_reg, store_b3_dir):
        v38.write_record_to_trusted_qualification_store(stb, forged_brec, category="bank_qualifications", archived_payload=bank_req_ocr)
        v38.write_record_to_trusted_qualification_store(stb, bank_ocr_sc, category="nw08_ocr_records")

    # 0038-M1 & 0038-M2 fixtures
    f_ocr_n0i = tmp_path / "ocr_n0_int.json"
    f_ocr_n0i.write_text('{"route_id": "R2_DZ40", "measured_ocr": 1.097, "uncertainty_se": -0}', encoding="utf-8")
    f_ocr_n0s = tmp_path / "ocr_n0_str.json"
    f_ocr_n0s.write_text('{"route_id": "R2_DZ40", "measured_ocr": 1.097, "uncertainty_se": "-0"}', encoding="utf-8")
    f_ocr_ok = tmp_path / "ocr_ok.json"
    f_ocr_ok.write_text('{"route_id": "R2_DZ40", "measured_ocr": 1.097, "uncertainty_se": 0}', encoding="utf-8")
    f_lot_n0i = tmp_path / "lot_n0_int.json"
    f_lot_n0i.write_text('{"qualification_tier": "BANK_QUALIFICATION", "probe": -0}', encoding="utf-8")

    g0v_m2_u3 = copy.deepcopy(g0v_bank)
    g0v_m2_u3["clustering_and_independence_spec"]["independent_biological_units_n"] = 3
    g0v_m2_u3["clustering_and_independence_spec"]["clustering_design_effect_deff"] = "2.0"
    v38._seal(g0v_m2_u3)
    g0v_m2_miss = copy.deepcopy(g0v_bank)
    g0v_m2_miss["gate0v_b_infectious_challenge"]["pathogens"]["cvb4_e2"]["day28_persistence_by_lineage"]["beta"].pop("per_unit_counts", None)
    v38._seal(g0v_m2_miss)

    def _w(name: str, obj: object) -> Path:
        p = tmp_path / name
        p.write_text(json.dumps(obj, sort_keys=True), encoding="utf-8")
        return p

    f_bank_g0v = _w("g0v_bank.json", g0v_bank)
    f_bank_comp = _w("comp_bank.json", bank_bundle)
    f_lot_clin = _w("lot_clin.json", lot_clin)
    f_ocr_clin = _w("ocr_clin.json", ocr_clin)
    f_lot_sc_adv = _w("lot_sc_adv.json", lot_sc_adv)
    f_lot_sc_clean = _w("lot_sc_clean.json", lot_sc_clean)
    f_lot_mw_mal_adv = _w("lot_mw_mal_adv.json", lot_mw_mal_adv)
    f_g0v_b2_sub = _w("g0v_b2_sub.json", g0v_b2_sub)
    f_bank_b2_sub = _w("bank_b2_sub.json", bank_b2_sub)
    f_g0v_b2_uid = _w("g0v_b2_uid.json", g0v_b2_uid)
    f_bank_req_ocr = _w("bank_req_ocr.json", bank_req_ocr)
    f_bank_ocr_sc = _w("bank_ocr_sc.json", bank_ocr_sc)
    f_dep_lot_b3 = _w("dep_lot_b3.json", dep_lot_b3)
    f_g0v_m2_u3 = _w("g0v_m2_u3.json", g0v_m2_u3)
    f_g0v_m2_miss = _w("g0v_m2_miss.json", g0v_m2_miss)

    def _cli(script: Path, flags: list[str], *args: object) -> tuple[int, dict]:
        r = subprocess.run(
            [sys.executable, *flags, str(script), *map(str, args)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        assert not r.stderr.strip(), f"Unexpected stderr: {r.stderr}"
        return r.returncode, json.loads(r.stdout)

    for flags in (["-B"], ["-O", "-B"]):
        rc_bg, o_bg = _cli(v38_path, flags, "--repo-root", ROOT, "--evaluate-lot", f_bank_g0v)
        assert rc_bg == 0 and o_bg["verdict"] == "PASS_WHOLEGRAFT_BANK_QUALIFICATION"
        assert o_bg["qualification_scope"] == expected_scope and o_bg["physical_qualification_complete"] is False

        rc_bc, o_bc = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_bank_comp)
        assert rc_bc == 0 and o_bc["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
        assert o_bc["qualification_scope"] == expected_scope and o_bc["physical_qualification_complete"] is False

        for st_clean, st_b3 in ((store_reg, store_b3_reg), (store_dir, store_b3_dir)):
            rc_cl, o_cl = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_lot_clin, "--trusted-qualification-store", st_clean, "--nw08-ocr-json", f_ocr_clin)
            assert rc_cl == 0 and o_cl["composite_verdict"] == "PASS_COMPOSITE_CLINICAL_RELEASE" and o_cl["release_authorizing"] is False and o_cl["simulated_clinical_pass"] is True
            assert o_cl["qualification_scope"] == expected_scope and o_cl["physical_qualification_complete"] is False
            assert (o_cl.get("gate0v_result_summary") or {}).get("qualification_scope") == expected_scope
            assert (o_cl.get("gate0v_result_summary") or {}).get("physical_qualification_complete") is False

            # 0038-B1
            rc_sca, o_sca = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_lot_sc_adv, "--trusted-qualification-store", st_clean)
            assert rc_sca == 3 and o_sca["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE" and o_sca["release_authorizing"] is False
            assert "HARD_STOP_ADVERSE_PER_UNIT_POST_AP1903_VIRAL_ESCAPE" in o_sca["hard_stops"]

            rc_scu, o_scu = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_lot_sc_clean, "--trusted-qualification-store", st_clean)
            assert rc_scu == 2 and o_scu["composite_verdict"] == "HOLD_COMPOSITE_RELEASE" and o_scu["release_authorizing"] is False
            assert "HOLD_UNEXPECTED_PER_UNIT_COUNTS_IN_SINGLE_CELL_MODE" in o_scu["holds"]

            rc_mwa, o_mwa = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_lot_mw_mal_adv, "--trusted-qualification-store", st_clean)
            assert rc_mwa == 3 and o_mwa["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE" and o_mwa["release_authorizing"] is False
            assert "HARD_STOP_ADVERSE_PER_UNIT_POST_AP1903_VIRAL_ESCAPE" in o_mwa["hard_stops"]

            # 0038-B3
            rc_b3d, o_b3d = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_bank_req_ocr, "--trusted-qualification-store", st_b3, "--nw08-ocr-json", f_bank_ocr_sc)
            assert rc_b3d == 2 and o_b3d["composite_verdict"] == "HOLD_NW08_REQUIRED_OCR_NOT_PERMITTED_ON_BANK_QUALIFICATION"
            assert o_b3d["release_authorizing"] is False and o_b3d["bank_qualification_authorized"] is False
            assert (o_b3d.get("nw08_measured_ocr_dispatch_result") or {}).get("solver_executed") is False

            rc_b3a, o_b3a = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_dep_lot_b3, "--trusted-qualification-store", st_b3)
            assert rc_b3a == 2 and o_b3a["release_authorizing"] is False
            assert "HOLD_ARCHIVED_BANK_ENVELOPE_MISMATCH" in o_b3a["holds"]
            assert "HOLD_NW08_REQUIRED_OCR_NOT_PERMITTED_ON_BANK_QUALIFICATION" in o_b3a["holds"]
            assert (o_b3a.get("prior_qualification_authentication") or {}).get("archived_bank_payload_live_revalidation_passed") is False

        # 0038-B2
        rc_b2g, o_b2g = _cli(v38_path, flags, "--repo-root", ROOT, "--evaluate-lot", f_g0v_b2_sub)
        assert rc_b2g == 2 and o_b2g["verdict"] == "HOLD_INCOMPLETE_OR_UNDERPOWERED"
        assert o_b2g["exact_directional_confidence_certified"] is False and o_b2g["clustering_design_effect_deff"] is None
        assert "HOLD_SAMPLING_UNIT_SUBSET_OR_ID_CONTRADICTION" in o_b2g["holds"]
        assert o_b2g["sampling_unit_basis"]["estimand_partitions_reconciled"] < o_b2g["sampling_unit_basis"]["estimand_partitions_checked"]

        rc_b2c, o_b2c = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_bank_b2_sub)
        assert rc_b2c == 2 and o_b2c["composite_verdict"] == "HOLD_COMPOSITE_RELEASE" and o_b2c["bank_qualification_authorized"] is False
        assert "HOLD_SAMPLING_UNIT_SUBSET_OR_ID_CONTRADICTION" in o_b2c["holds"]

        rc_b2u, o_b2u = _cli(v38_path, flags, "--repo-root", ROOT, "--evaluate-lot", f_g0v_b2_uid)
        assert rc_b2u == 2 and "HOLD_SAMPLING_UNIT_SUBSET_OR_ID_CONTRADICTION" in o_b2u["holds"]

        # 0038-M1
        rc_ni, o_ni = _cli(v38_path, flags, "--repo-root", ROOT, "--dispatch-nw08-ocr", f_ocr_n0i)
        rc_ns, o_ns = _cli(v38_path, flags, "--repo-root", ROOT, "--dispatch-nw08-ocr", f_ocr_n0s)
        rc_ok, o_ok = _cli(v38_path, flags, "--repo-root", ROOT, "--dispatch-nw08-ocr", f_ocr_ok)
        rc_ln, o_ln = _cli(v38_path, flags, "--repo-root", ROOT, "--evaluate-lot", f_lot_n0i)
        rc_cn, o_cn = _cli(comp_path, flags, "--repo-root", ROOT, "--lot-json", f_lot_n0i)
        assert rc_ni == 2 and o_ni["solver_executed"] is False and "INVALID_NEGATIVE_OR_SIGNED_ZERO_BOUNDARY_VALUE" in o_ni["holds"]
        assert rc_ns == 2 and o_ns["solver_executed"] is False and "INVALID_NEGATIVE_OR_SIGNED_ZERO_BOUNDARY_VALUE" in o_ns["holds"]
        assert rc_ok == 0 and o_ok["qualification_scope"] == expected_scope and o_ok["physical_qualification_complete"] is False
        assert rc_ln == 2 and "INVALID_NEGATIVE_OR_SIGNED_ZERO_BOUNDARY_VALUE" in o_ln["holds"]
        assert rc_cn == 2 and "INVALID_NEGATIVE_OR_SIGNED_ZERO_BOUNDARY_VALUE" in o_cn["holds"]

        # 0038-M2
        rc_m2a, o_m2a = _cli(v38_path, flags, "--repo-root", ROOT, "--evaluate-lot", f_g0v_m2_u3)
        rc_m2b, o_m2b = _cli(v38_path, flags, "--repo-root", ROOT, "--evaluate-lot", f_g0v_m2_miss)
        assert rc_m2a == 2 and o_m2a["clustering_design_effect_deff"] is None and o_m2a["submitted_clustering_design_effect_deff_unvalidated"] == "2.0"
        assert rc_m2b == 2 and o_m2b["clustering_design_effect_deff"] is None and o_m2b["submitted_clustering_design_effect_deff_unvalidated"] == "1.0"


# =============================================================================
# Round-14 Closure Tests: IIP-0041 (folded from test_iip0041_clinical_h1_cd64t_siglec.py)
# =============================================================================
_R14_36_VERIFIER_PATH = ROOT / "scripts" / "verify_iip0041_clinical_h1_cd64t_siglec.py"
_R14_36_RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0041_clinical_h1_cd64t_siglec_verification_v0.8.0.json"
_R14_36_GATE28_DOC_PATH = ROOT / "docs" / "GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md"

_R14_36_CHECK_FIELDS = (
    "status",
    "promotion_authorized",
    "external_clinical_store_verified",
    "parallel_cmc_ledger_verified",
    "lot_bank_hierarchy_valid",
    "lot_to_mcb_manifest_verified",
    "lot_to_wcb_manifest_verified",
    "icc_sensitivity_report_attached",
    "icc_sensitivity_report",
    "deff",
    "n_eff",
    "k_eff",
    "failure_reasons",
)


def _r14_36_clean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _r14_36_load_verifier(tmp_path: Path, mod_name: str = "iip0041_verifier_regtest") -> Any:
    spec = importlib.util.spec_from_file_location(mod_name, _R14_36_VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    empty_inv = tmp_path / "empty_inv"
    empty_inv.mkdir(parents=True, exist_ok=True)
    mod.configure_runtime_paths(repo_root=ROOT, inv_root=empty_inv)
    return mod


def _r14_36_build_120_rescue_fixture(
    verifier: Any,
    *,
    rescue_lot_id: str = "RA",
) -> tuple[list[dict[str, Any]], dict[str, str], dict[str, str], list[dict[str, Any]]]:
    recipients = [
        {
            "recipient_id": f"R{lot:02d}-{index}",
            "lot_id": f"L{lot:02d}",
            "mcb_id": f"M{lot // 3}",
            "followup_months": 12,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
        }
        for lot in range(30)
        for index in range(4)
    ]
    recipients[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id=rescue_lot_id)
    mcb = {**{f"L{lot:02d}": f"M{lot // 3}" for lot in range(30)}, rescue_lot_id: "M0"}
    wcb = {rescue_lot_id: f"W-{rescue_lot_id}"}
    ledger = verifier._derive_reconciling_cmc_lot_ledger_from_recipients(
        recipients, mcb, lot_to_wcb_manifest=wcb
    )
    return recipients, mcb, wcb, ledger


def _r14_36_eval_both_orders(
    verifier: Any,
    tmp_path: Path,
    case_id: str,
    recipients: list[dict[str, Any]],
    mcb: dict[str, str],
    wcb: dict[str, str] | None,
    ledger: list[dict[str, Any]],
) -> tuple[dict[str, Any], dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for order in ("forward", "reverse"):
        store = tmp_path / f"{case_id}-{order}.json"
        cohort, _ = verifier.build_valid_gate28a_reference_bundle(
            store,
            recipients if order == "forward" else recipients[::-1],
            cohort_id=f"REGTEST-{case_id}",
            lot_to_mcb_manifest=mcb,
            lot_to_wcb_manifest=wcb,
            parallel_cmc_lot_ledger=ledger if order == "forward" else ledger[::-1],
        )
        res = verifier.evaluate_gate28a_h1_promotion(cohort, trusted_clinical_store=store)
        out[order] = {f: res.get(f) for f in _R14_36_CHECK_FIELDS}
    return out["forward"], out["reverse"]


def _r14_36_assert_full_ancestry_nullified(res: dict[str, Any]) -> None:
    assert res["status"] == "HOLD_H1_AT_88PCT"
    assert res["promotion_authorized"] is False
    assert res["external_clinical_store_verified"] is False
    assert res["parallel_cmc_ledger_verified"] is False
    assert res["lot_bank_hierarchy_valid"] is False
    assert res["lot_to_mcb_manifest_verified"] is False
    assert res["lot_to_wcb_manifest_verified"] is False
    assert res["icc_sensitivity_report_attached"] is False
    assert res["icc_sensitivity_report"] is None
    assert res["deff"] is None
    assert res["n_eff"] is None
    assert res["k_eff"] is None


def test_65_r14_36_matching_rescue_control_promotes_identically_in_both_orders(tmp_path: Path) -> None:
    v36 = _r14_36_load_verifier(tmp_path, "iip0041_reg_t01")
    recipients, mcb, wcb, ledger = _r14_36_build_120_rescue_fixture(v36)
    fwd, rev = _r14_36_eval_both_orders(v36, tmp_path, "matching", recipients, mcb, wcb, ledger)
    assert fwd == rev
    assert fwd["status"] == "PROMOTE_H1_88_TO_90"
    assert fwd["promotion_authorized"] is True
    assert fwd["external_clinical_store_verified"] is True
    assert fwd["parallel_cmc_ledger_verified"] is True
    assert fwd["lot_bank_hierarchy_valid"] is True
    assert fwd["lot_to_mcb_manifest_verified"] is True
    assert fwd["lot_to_wcb_manifest_verified"] is True
    assert fwd["icc_sensitivity_report_attached"] is True
    assert fwd["deff"] == 1.37
    assert fwd["n_eff"] == 87.591241
    assert fwd["k_eff"] == 86.861314
    assert fwd["failure_reasons"] == []


def test_66_r14_36_missing_or_invalid_rescued_primary_lot_id_nullifies_ancestry_both_orders(tmp_path: Path) -> None:
    v36 = _r14_36_load_verifier(tmp_path, "iip0041_reg_t02")
    recipients, mcb, wcb, baseline = _r14_36_build_120_rescue_fixture(v36)

    for tag, bad_val, include_shape_err in (
        ("popped", "__POP__", False),
        ("popped-shape", "__POP__", True),
        ("none-shape", None, True),
        ("empty-str", "", False),
        ("whitespace-padded", " L00", True),
        ("non-string-int", 123, False),
    ):
        ledger = copy.deepcopy(baseline)
        rescue = next(row for row in ledger if row["lot_type"] == "RESCUE_REPEAT_LOT")
        if bad_val == "__POP__":
            rescue.pop("rescued_primary_lot_id")
        else:
            rescue["rescued_primary_lot_id"] = bad_val
        if include_shape_err:
            next(row for row in ledger if row["lot_id"] == "L01")["planned_doses_n"] = 1

        fwd, rev = _r14_36_eval_both_orders(v36, tmp_path, f"missing-prim-{tag}", recipients, mcb, wcb, ledger)
        assert fwd == rev
        _r14_36_assert_full_ancestry_nullified(fwd)
        assert any("CMC_RESCUE_LINKAGE_MISSING_OR_INVALID" in fr for fr in fwd["failure_reasons"])
        if include_shape_err:
            assert any("Lot 'L01'" in fr for fr in fwd["failure_reasons"])


def test_67_r14_36_contradictory_rescue_recipient_outcome_bindings_nullify_ancestry_both_orders(tmp_path: Path) -> None:
    v36 = _r14_36_load_verifier(tmp_path, "iip0041_reg_t03")
    recipients, mcb, wcb, baseline = _r14_36_build_120_rescue_fixture(v36)

    def _mut_both_rids_and_outcomes(rescue: dict[str, Any]) -> None:
        rescue["recipient_ids"] = ["R00-1"]
        rescue["recipient_outcomes"] = {"R00-1": rescue["recipient_outcomes"]["R00-0"]}

    def _mut_outcomes_only(rescue: dict[str, Any]) -> None:
        rescue["recipient_outcomes"] = {"R00-1": 1}

    def _mut_rids_only(rescue: dict[str, Any]) -> None:
        rescue["recipient_ids"] = ["R00-1"]

    def _mut_extra_recipient(rescue: dict[str, Any]) -> None:
        rescue["recipient_ids"] = ["R00-0", "R00-1"]
        rescue["recipient_outcomes"] = {"R00-0": 1, "R00-1": 1}

    def _mut_recipient_records(rescue: dict[str, Any]) -> None:
        rescue.pop("recipient_outcomes", None)
        rescue["recipient_ids"] = ["R00-1"]
        rescue["recipient_records"] = [{"recipient_id": "R00-1", "c2b_responder": 1}]

    def _mut_missing_explicit_outcomes(rescue: dict[str, Any]) -> None:
        rescue.pop("recipient_outcomes", None)
        rescue.pop("recipient_records", None)

    for tag, mutator, include_shape_err in (
        ("conflicting-keys", _mut_both_rids_and_outcomes, False),
        ("conflicting-keys-shape", _mut_both_rids_and_outcomes, True),
        ("outcomes-only-shape", _mut_outcomes_only, True),
        ("rids-only-shape", _mut_rids_only, True),
        ("extra-recipient-shape", _mut_extra_recipient, True),
        ("recipient-records-shape", _mut_recipient_records, True),
        ("missing-outcomes-shape", _mut_missing_explicit_outcomes, True),
    ):
        ledger = copy.deepcopy(baseline)
        rescue = next(row for row in ledger if row["lot_type"] == "RESCUE_REPEAT_LOT")
        mutator(rescue)
        if include_shape_err:
            next(row for row in ledger if row["lot_id"] == "L01")["planned_doses_n"] = 1

        fwd, rev = _r14_36_eval_both_orders(v36, tmp_path, f"bind-{tag}", recipients, mcb, wcb, ledger)
        assert fwd == rev
        _r14_36_assert_full_ancestry_nullified(fwd)
        assert any("CMC_RESCUE_RECIPIENT_BINDING_CONFLICT" in fr for fr in fwd["failure_reasons"])
        if include_shape_err:
            assert any("Lot 'L01'" in fr for fr in fwd["failure_reasons"])


def test_68_r14_36_rescue_lot_id_sorting_before_malformed_split_lot_and_orphan_primary_lot(tmp_path: Path) -> None:
    v36 = _r14_36_load_verifier(tmp_path, "iip0041_reg_t04")
    # Rescue lot ID "A-RA" sorts lexically BEFORE "L01"
    recipients, mcb, wcb, baseline = _r14_36_build_120_rescue_fixture(v36, rescue_lot_id="A-RA")

    # Conflicting recipient keys + unrelated L01 shape error
    ledger_bind = copy.deepcopy(baseline)
    resc_b = next(row for row in ledger_bind if row["lot_type"] == "RESCUE_REPEAT_LOT")
    resc_b["recipient_ids"] = ["R00-1"]
    resc_b["recipient_outcomes"] = {"R00-1": 1}
    next(row for row in ledger_bind if row["lot_id"] == "L01")["planned_doses_n"] = 1
    fwd_b, rev_b = _r14_36_eval_both_orders(v36, tmp_path, "ara-bind-shape", recipients, mcb, wcb, ledger_bind)
    assert fwd_b == rev_b
    _r14_36_assert_full_ancestry_nullified(fwd_b)
    assert any("CMC_RESCUE_RECIPIENT_BINDING_CONFLICT" in fr for fr in fwd_b["failure_reasons"])

    # Missing rescued_primary_lot_id + unrelated L01 shape error
    ledger_mp = copy.deepcopy(baseline)
    resc_mp = next(row for row in ledger_mp if row["lot_type"] == "RESCUE_REPEAT_LOT")
    resc_mp.pop("rescued_primary_lot_id")
    next(row for row in ledger_mp if row["lot_id"] == "L01")["planned_doses_n"] = 1
    fwd_mp, rev_mp = _r14_36_eval_both_orders(v36, tmp_path, "ara-missing-prim-shape", recipients, mcb, wcb, ledger_mp)
    assert fwd_mp == rev_mp
    _r14_36_assert_full_ancestry_nullified(fwd_mp)
    assert any("CMC_RESCUE_LINKAGE_MISSING_OR_INVALID" in fr for fr in fwd_mp["failure_reasons"])

    # Orphan primary lot (R00-0 dropped from L00) + unrelated L01 shape error
    ledger_orph = copy.deepcopy(baseline)
    l00 = next(row for row in ledger_orph if row["lot_id"] == "L00")
    l00["recipient_ids"] = [r for r in l00["recipient_ids"] if r != "R00-0"]
    l00["recipient_outcomes"].pop("R00-0")
    l00["infused_doses_n"] = len(l00["recipient_outcomes"])
    l00["c2b_responder_doses_n"] = sum(l00["recipient_outcomes"].values())
    next(row for row in ledger_orph if row["lot_id"] == "L01")["planned_doses_n"] = 1
    fwd_o, rev_o = _r14_36_eval_both_orders(v36, tmp_path, "ara-orphan-prim-shape", recipients, mcb, wcb, ledger_orph)
    assert fwd_o == rev_o
    _r14_36_assert_full_ancestry_nullified(fwd_o)
    assert any("CMC_ORPHAN_RESCUE_PRIMARY_LOT" in fr for fr in fwd_o["failure_reasons"])


def test_69_r14_36_non_infused_rescue_lot_validation_positive_and_negative(tmp_path: Path) -> None:
    v36 = _r14_36_load_verifier(tmp_path, "iip0041_reg_t05")
    recipients = [
        {
            "recipient_id": f"R{lot:02d}-{index}",
            "lot_id": f"L{lot:02d}",
            "mcb_id": f"M{lot // 3}",
            "followup_months": 12,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
        }
        for lot in range(30)
        for index in range(4)
    ]
    mcb = {f"L{lot:02d}": f"M{lot // 3}" for lot in range(30)}
    base_ledger = v36._derive_reconciling_cmc_lot_ledger_from_recipients(recipients, mcb)

    # Valid FAILED_RELEASE rescue lot -> no false positive, promotes identically in both orders
    valid_failed = copy.deepcopy(base_ledger) + [{
        "lot_id": "RFAIL-1",
        "mcb_id": "M0",
        "lot_type": "RESCUE_REPEAT_LOT",
        "disposition": "FAILED_RELEASE",
        "planned_doses_n": 1,
        "infused_doses_n": 0,
        "rescued_recipient_id": "R00-0",
        "rescued_primary_lot_id": "L00",
        "recipient_outcomes": {},
    }]
    fwd_ok, rev_ok = _r14_36_eval_both_orders(v36, tmp_path, "failed-resc-ok", recipients, mcb, None, valid_failed)
    assert fwd_ok == rev_ok
    assert fwd_ok["status"] == "PROMOTE_H1_88_TO_90"
    assert fwd_ok["promotion_authorized"] is True

    # Invalid FAILED_RELEASE rescue lot missing rescued_primary_lot_id -> nullifies ancestry
    bad_failed_mp = copy.deepcopy(valid_failed)
    bad_failed_mp[-1].pop("rescued_primary_lot_id")
    fwd_mp, rev_mp = _r14_36_eval_both_orders(v36, tmp_path, "failed-resc-mp", recipients, mcb, None, bad_failed_mp)
    assert fwd_mp == rev_mp
    _r14_36_assert_full_ancestry_nullified(fwd_mp)
    assert any("CMC_RESCUE_LINKAGE_MISSING_OR_INVALID" in fr for fr in fwd_mp["failure_reasons"])

    # Invalid FAILED_RELEASE rescue lot carrying non-empty recipient_outcomes -> nullifies ancestry
    bad_failed_out = copy.deepcopy(valid_failed)
    bad_failed_out[-1]["recipient_outcomes"] = {"R00-1": 1}
    fwd_bo, rev_bo = _r14_36_eval_both_orders(v36, tmp_path, "failed-resc-out", recipients, mcb, None, bad_failed_out)
    assert fwd_bo == rev_bo
    _r14_36_assert_full_ancestry_nullified(fwd_bo)
    assert any("CMC_RESCUE_RECIPIENT_BINDING_CONFLICT" in fr for fr in fwd_bo["failure_reasons"])


def test_70_r14_36_full_matrix_byte_identical_across_normal_and_optimized_python_modes(tmp_path: Path) -> None:
    matrix_script = tmp_path / "run_matrix.py"
    matrix_script.write_text(
        """
import copy, json, sys
from pathlib import Path

root = Path(sys.argv[1])
work = Path(sys.argv[2])
sys.path.insert(0, str(root))
from scripts import verify_iip0041_clinical_h1_cd64t_siglec as verifier

verifier.configure_runtime_paths(repo_root=root, inv_root=work)
_SYNTHETIC_H1 = verifier._SYNTHETIC_H1
recipients = [
    {"recipient_id": f"R{lot:02d}-{index}", "lot_id": f"L{lot:02d}",
     "mcb_id": f"M{lot // 3}", "followup_months": 12,
     "met_c2b_criteria": True, **_SYNTHETIC_H1, "intercurrent_event": "NONE"}
    for lot in range(30) for index in range(4)
]
recipients[0].update(intercurrent_event="RESCUE_REPEAT_INFUSION", rescue_lot_id="RA")
mcb = {**{f"L{lot:02d}": f"M{lot // 3}" for lot in range(30)}, "RA": "M0"}
wcb = {"RA": "W-RA"}
baseline = verifier._derive_reconciling_cmc_lot_ledger_from_recipients(recipients, mcb, lot_to_wcb_manifest=wcb)
fields = (
    "status", "promotion_authorized", "external_clinical_store_verified",
    "parallel_cmc_ledger_verified", "lot_bank_hierarchy_valid",
    "lot_to_mcb_manifest_verified", "lot_to_wcb_manifest_verified",
    "icc_sensitivity_report_attached", "deff", "n_eff", "k_eff", "failure_reasons",
)
results = {}
for case in (
    "matching",
    "missing-primary-lot",
    "missing-primary-lot-with-unrelated-shape-error",
    "conflicting-recipient-keys",
    "conflicting-recipient-keys-with-unrelated-shape-error",
):
    results[case] = {}
    ledger = copy.deepcopy(baseline)
    rescue = next(row for row in ledger if row["lot_type"] == "RESCUE_REPEAT_LOT")
    if case.startswith("missing-primary-lot"):
        rescue.pop("rescued_primary_lot_id")
    if case.startswith("conflicting-recipient-keys"):
        rescue["recipient_ids"] = ["R00-1"]
        rescue["recipient_outcomes"] = {"R00-1": rescue["recipient_outcomes"]["R00-0"]}
    if case.endswith("shape-error"):
        next(row for row in ledger if row["lot_id"] == "L01")["planned_doses_n"] = 1
    for order in ("forward", "reverse"):
        store = work / f"{case}-{order}.json"
        cohort, _ = verifier.build_valid_gate28a_reference_bundle(
            store,
            recipients if order == "forward" else recipients[::-1],
            cohort_id=f"MATRIX-{case}",
            lot_to_mcb_manifest=mcb,
            lot_to_wcb_manifest=wcb,
            parallel_cmc_lot_ledger=ledger if order == "forward" else ledger[::-1],
        )
        res = verifier.evaluate_gate28a_h1_promotion(cohort, trusted_clinical_store=store)
        results[case][order] = {f: res.get(f) for f in fields}
print(json.dumps(results, indent=2))
""".lstrip(),
        encoding="utf-8",
    )

    outputs: dict[str, str] = {}
    for mode_tag, flags in (("normal", ["-B"]), ("optimized", ["-O", "-B"])):
        work_dir = tmp_path / f"work_{mode_tag}"
        work_dir.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(
            [sys.executable, *flags, str(matrix_script), str(ROOT), str(work_dir)],
            cwd=str(ROOT),
            env=_r14_36_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        outputs[mode_tag] = proc.stdout

    assert outputs["normal"] == outputs["optimized"]
    parsed = json.loads(outputs["normal"])

    assert parsed["matching"]["forward"] == parsed["matching"]["reverse"]
    assert parsed["matching"]["forward"]["promotion_authorized"] is True

    for conflict_case in (
        "missing-primary-lot",
        "missing-primary-lot-with-unrelated-shape-error",
        "conflicting-recipient-keys",
        "conflicting-recipient-keys-with-unrelated-shape-error",
    ):
        fwd = parsed[conflict_case]["forward"]
        rev = parsed[conflict_case]["reverse"]
        assert fwd == rev
        assert fwd["status"] == "HOLD_H1_AT_88PCT"
        assert fwd["promotion_authorized"] is False
        assert fwd["external_clinical_store_verified"] is False
        assert fwd["parallel_cmc_ledger_verified"] is False
        assert fwd["lot_bank_hierarchy_valid"] is False
        assert fwd["lot_to_mcb_manifest_verified"] is False
        assert fwd["lot_to_wcb_manifest_verified"] is False
        assert fwd["icc_sensitivity_report_attached"] is False
        assert fwd["deff"] is None and fwd["n_eff"] is None and fwd["k_eff"] is None
        expected_tok = (
            "CMC_RESCUE_LINKAGE_MISSING_OR_INVALID"
            if conflict_case.startswith("missing-primary-lot")
            else "CMC_RESCUE_RECIPIENT_BINDING_CONFLICT"
        )
        assert any(expected_tok in fr for fr in fwd["failure_reasons"])


def test_71_r14_36_receipt_byte_parity_zero_asserts_and_minor_wording_closures(tmp_path: Path) -> None:
    shipped_bytes = _R14_36_RECEIPT_PATH.read_bytes()
    shipped_sha = hashlib.sha256(shipped_bytes).hexdigest()

    for tag, flags in (("B", ["-B"]), ("OB", ["-O", "-B"])):
        out_p = tmp_path / f"receipt_{tag}.json"
        proc = subprocess.run(
            [
                sys.executable,
                *flags,
                str(_R14_36_VERIFIER_PATH),
                "--repo-root",
                str(ROOT),
                "--check",
                "--output",
                str(out_p),
            ],
            cwd=str(ROOT),
            env=_r14_36_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "PASS:" in proc.stdout
        assert out_p.read_bytes() == shipped_bytes
        assert hashlib.sha256(out_p.read_bytes()).hexdigest() == shipped_sha

    # Zero Python assert AST nodes in verifier
    tree = ast.parse(_R14_36_VERIFIER_PATH.read_text(encoding="utf-8"))
    assert [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)] == []

    # Minor note closures: weighted unit consistency + Gravina public Methods citation
    verifier_txt = _R14_36_VERIFIER_PATH.read_text(encoding="utf-8")
    doc_txt = _R14_36_GATE28_DOC_PATH.read_text(encoding="utf-8")
    receipt = json.loads(shipped_bytes.decode("utf-8"))

    assert "joint attempted-lot-to-response probability" not in verifier_txt
    assert "joint attempted-lot-to-response probability" not in doc_txt
    assert "projected successful primary-course equivalents per attempted lot" in verifier_txt
    assert "projected successful primary-course equivalents per attempted lot" in doc_txt

    assert receipt["gate_28a_rescue_linkage_and_recipient_binding_prevalidated"] is True
    assert "public Methods [PMC10188358]" in receipt["portable_receipt_scope_note"]
    assert "embedded-reference comparison" in receipt["portable_receipt_scope_note"].lower()
    assert "outside the public snapshot" in receipt["portable_receipt_scope_note"]
    assert "public Methods [PMC10188358]" in receipt["gravina_2023_sequence_comparison"]["note"]
    assert "public Methods [`PMC10188358`]" in doc_txt


# =============================================================================
# Round-14 Closure Tests: IIP-0043 (folded from test_iip0043_wholegraft_gate0v_and_calibration.py)
# =============================================================================
import threading
_R14_38_V38_PATH = ROOT / "scripts" / "verify_iip0043_wholegraft_gate0v_and_calibration.py"
_R14_38_COMP_PATH = ROOT / "scripts" / "evaluate_gate0v_composite_release.py"
_R14_38_WC_PATH = ROOT / "scripts" / "wetlab_contract.py"
_R14_38_RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0043_wholegraft_gate0v_and_calibration_v0.8.0.json"
def _r14_38_load_mod(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def _r14_38_build_coupled_clinical_fixture(tmp_path: Path, v38, comp, wc, *, route_id: str):
    pv = "ISLET1_A4_ARM1B"
    mcb, bank_id, lot_id = "MCB-R14-TEST", "BANK-R14-TEST", f"LOT-R14-{route_id}"
    ev_sha = v38._valid_digest(f"r14_pytest_ev_{route_id}")

    g0v_bank = v38.build_passing_reference_payload(
        lot_id=bank_id,
        mcb_id=mcb,
        product_variant_id=pv,
        qualification_tier="BANK_QUALIFICATION",
        openislet_root=ROOT,
    )
    leg_bank = comp.build_legacy_complete_stage0_observations(
        lot_id=bank_id, mcb_id=mcb, product_variant_id=pv
    )
    bank_bundle = comp._make_composite_bundle(bank_id, mcb, pv, leg_bank, g0v_bank)
    bank_res = comp.evaluate_composite_clinical_release(
        bank_bundle,
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        openislet_root=ROOT,
    )
    assert bank_res["composite_verdict"] == "PASS_COMPOSITE_BANK_QUALIFICATION"
    bank_rec = bank_res["authenticated_bank_qualification_record"]

    store_p = tmp_path / f"trusted_store_{route_id}.json"
    v38.write_record_to_trusted_qualification_store(
        store_p, bank_rec, category="bank_qualifications", archived_payload=bank_bundle
    )

    g0v_clin = v38.build_passing_reference_payload(
        lot_id=lot_id,
        mcb_id=mcb,
        product_variant_id=pv,
        qualification_tier="LOT_RELEASE_SURROGATE",
        bridged_mcb_qualification_sha256=bank_rec["sha256"],
        openislet_root=ROOT,
    )
    leg_clin = comp.build_legacy_complete_stage0_observations(
        lot_id=lot_id, mcb_id=mcb, product_variant_id=pv
    )
    clin_bundle = comp._make_composite_bundle(
        lot_id,
        mcb,
        pv,
        leg_clin,
        g0v_clin,
        nw08_route_id=route_id,
        nw08_measurement_evidence_sha256=ev_sha,
        nw08_measurement_not_before_utc="2026-11-28T00:00:00Z",
    )
    clin_file = tmp_path / f"clin_lot_{route_id}.json"
    clin_file.write_text(json.dumps(clin_bundle, sort_keys=True), encoding="utf-8")
    return {
        "pv": pv,
        "mcb": mcb,
        "lot_id": lot_id,
        "ev_sha": ev_sha,
        "store_p": store_p,
        "clin_bundle": clin_bundle,
        "clin_file": clin_file,
    }


def test_72_r14_38_zero_ast_asserts_and_public_hygiene() -> None:
    """Both IIP-0043 evaluator scripts contain zero ast.Assert nodes and pass public hygiene."""
    for sp in (_R14_38_V38_PATH, _R14_38_COMP_PATH):
        tree = ast.parse(sp.read_text(encoding="utf-8"))
        assert sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0

    user_path_re = re.compile("/" + "Users/|[A-Za-z]:\\\\" + "Users\\\\")
    currency_re = re.compile(r"(?:\$|\u20ac|\u00a3)\s*\d|\b(?:" + "|".join(["US" + "D", "EU" + "R", "GB" + "P"]) + r")\b")
    vendor_re = re.compile(
        r"\b(?:" + "|".join(["clau" + "de", "anthr" + "opic", "open" + "ai", "gp" + "t-4", "gp" + "t-5", "chat" + "gpt", "gem" + "ini", "son" + "net", "op" + "us"]) + r")\b",
        re.I,
    )
    for fp in (_R14_38_V38_PATH, _R14_38_COMP_PATH, _R14_38_RECEIPT_PATH):
        txt = fp.read_text(encoding="utf-8")
        assert not user_path_re.search(txt), f"Hardcoded user path in {fp.name}"
        assert not currency_re.search(txt), f"Currency leak in {fp.name}"
        assert not vendor_re.search(txt), f"Vendor model leak in {fp.name}"


def test_73_r14_38_blocker1_mesh_convergence_reversals_route_to_hold(tmp_path: Path) -> None:
    """
    Blocker #1: Both observed Round-13 mesh-resolution reversals (R1_390_stress @ 1.3164, bed=35
    AND R2_DZ40 @ 2.099752752324571, bed=32) plus near-floor R1_350_stress baseline MUST route
    to unresolved HOLD (exit 2, HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR) across API,
    standalone CLI (-B and -O -B), and coupled composite release, while mesh-converged PASS/FAIL
    cases remain decisive.
    """
    v38 = _r14_38_load_mod(_R14_38_V38_PATH, "test_r14_b1_v38")
    comp = _r14_38_load_mod(_R14_38_COMP_PATH, "test_r14_b1_comp")
    wc = _r14_38_load_mod(_R14_38_WC_PATH, "test_r14_b1_wc")

    # Reversal #1: R1_390_stress @ 1.3164, bed=35 -> 80:15.0741, 96:14.9753, 112:15.0638 -> HOLD
    r1_api = v38.dispatch_and_solve_nw08_measured_ocr(
        "R1_390_stress", 1.3164, 0.0, openislet_root=ROOT, force_mesh_convergence_check=True
    )
    assert r1_api["adjudicated_verdict"] == "HOLD"
    assert r1_api["passes_15mmhg_floor_unrounded"] is False
    assert r1_api["release_authorizing"] is False
    assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in r1_api["holds"]
    mc1 = r1_api["mesh_convergence_verification"]
    assert mc1["executed"] is True
    assert mc1["convergence_regime"] == "OSCILLATORY_ASME_VV20_HALF_RANGE"
    assert mc1["straddles_canonical_15mmhg_floor"] is True
    assert [g["grid"] for g in mc1["grid_ladder"]] == [[80, 80, 78], [96, 96, 94], [112, 112, 109]]
    mins1 = [g["face_min_mmhg_unrounded"] for g in mc1["grid_ladder"]]
    assert abs(mins1[0] - 15.07408598) < 1e-5
    assert abs(mins1[1] - 14.97527023) < 1e-5
    assert abs(mins1[2] - 15.06382415) < 1e-5
    assert mc1["conservative_po2_lower_bound_mmhg"] < 15.0 <= mc1["conservative_po2_upper_bound_mmhg"]
    # Also confirm default (non-forced) mode routes identically to HOLD!
    r1_default = v38.dispatch_and_solve_nw08_measured_ocr("R1_390_stress", 1.3164, 0.0, openislet_root=ROOT)
    assert r1_default["adjudicated_verdict"] == "HOLD"
    assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in r1_default["holds"]

    # Reversal #2: R2_DZ40 @ 2.099752752324571, bed=32, base=2.0 -> 48:14.9898, 72:15.0237, 96:15.1380 -> HOLD
    r2_api = v38.dispatch_and_solve_nw08_measured_ocr(
        "R2_DZ40", 2.099752752324571, 0.0, openislet_root=ROOT, baseline_vasc_ocr_mult=2.0, p_bed_mmhg=32.0,
        force_mesh_convergence_check=True,
    )
    assert r2_api["adjudicated_verdict"] == "HOLD"
    assert r2_api["passes_15mmhg_floor_unrounded"] is False
    assert r2_api["release_authorizing"] is False
    assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in r2_api["holds"]
    mc2 = r2_api["mesh_convergence_verification"]
    assert mc2["executed"] is True
    assert mc2["straddles_canonical_15mmhg_floor"] is True
    assert [g["grid"] for g in mc2["grid_ladder"]] == [[48, 48, 28], [72, 72, 42], [96, 96, 56]]
    mins2 = [g["face_min_mmhg_unrounded"] for g in mc2["grid_ladder"]]
    assert abs(mins2[0] - 14.98975358) < 1e-5
    assert abs(mins2[1] - 15.02371692) < 1e-5
    assert abs(mins2[2] - 15.13803340) < 1e-5
    r2_default = v38.dispatch_and_solve_nw08_measured_ocr(
        "R2_DZ40", 2.099752752324571, 0.0, openislet_root=ROOT, baseline_vasc_ocr_mult=2.0, p_bed_mmhg=32.0
    )
    assert r2_default["adjudicated_verdict"] == "HOLD"
    assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in r2_default["holds"]

    # Monotone fast-path guard: near-floor R1_350_stress baseline (15.0394 coarse -> 14.8640 med) MUST HOLD
    r350_base = v38.dispatch_and_solve_nw08_measured_ocr("R1_350_stress", 1.2067, 0.0, openislet_root=ROOT)
    assert r350_base["solver_executed"] is True
    assert r350_base["adjudicated_verdict"] == "HOLD"
    assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in r350_base["holds"]

    # Mesh-converged PASS (R3P_35_VPIO120 @ 1.3164) and decisive FAIL (R3P_30 @ 1.3164)
    vpio_res = v38.dispatch_and_solve_nw08_measured_ocr("R3P_35_VPIO120", 1.3164, 0.0, openislet_root=ROOT)
    assert vpio_res["adjudicated_verdict"] == "PASS"
    assert vpio_res["mesh_convergence_verification"]["executed"] is True
    assert vpio_res["mesh_convergence_verification"]["conservative_po2_lower_bound_mmhg"] >= 15.0

    r3p30_res = v38.dispatch_and_solve_nw08_measured_ocr("R3P_30", 1.3164, 0.0, openislet_root=ROOT)
    assert r3p30_res["adjudicated_verdict"] == "FAIL"
    assert r3p30_res["mesh_convergence_verification"]["executed"] is True
    assert r3p30_res["mesh_convergence_verification"]["conservative_po2_upper_bound_mmhg"] < 15.0

    # Coupled composite release & CLI (-B and -O -B) enforce HOLD (exit 2) on BOTH reversals!
    fix_r1 = _r14_38_build_coupled_clinical_fixture(tmp_path, v38, comp, wc, route_id="R1_390_stress")
    ocr_r1 = v38.build_bound_nw08_ocr_record(
        lot_id=fix_r1["lot_id"],
        mcb_id=fix_r1["mcb"],
        product_variant_id=fix_r1["pv"],
        route_id="R1_390_stress",
        lot_payload_sha256=fix_r1["clin_bundle"]["payload_sha256"],
        measured_ocr=1.3164,
        uncertainty_se=0.0,
        measurement_record_id="OCR-PYTEST-B1-R1",
        measurement_evidence_sha256=fix_r1["ev_sha"],
        measurement_timestamp_utc="2026-11-29T01:00:00Z",
    )
    ocr_r1_f = tmp_path / "ocr_b1_r1.json"
    ocr_r1_f.write_text(json.dumps(ocr_r1, sort_keys=True), encoding="utf-8")

    fix_r2 = _r14_38_build_coupled_clinical_fixture(tmp_path, v38, comp, wc, route_id="R2_DZ40")
    ocr_r2 = v38.build_bound_nw08_ocr_record(
        lot_id=fix_r2["lot_id"],
        mcb_id=fix_r2["mcb"],
        product_variant_id=fix_r2["pv"],
        route_id="R2_DZ40",
        lot_payload_sha256=fix_r2["clin_bundle"]["payload_sha256"],
        measured_ocr=2.099752752324571,
        uncertainty_se=0.0,
        baseline_vasc_ocr_mult=2.0,
        p_bed_mmhg=32.0,
        measurement_record_id="OCR-PYTEST-B1-R2",
        measurement_evidence_sha256=fix_r2["ev_sha"],
        measurement_timestamp_utc="2026-11-29T01:00:00Z",
    )
    ocr_r2_f = tmp_path / "ocr_b1_r2.json"
    ocr_r2_f.write_text(json.dumps(ocr_r2, sort_keys=True), encoding="utf-8")

    for flags in (["-B"], ["-O", "-B"]):
        p_sa = subprocess.run(
            [sys.executable, *flags, str(_R14_38_V38_PATH), "--repo-root", str(ROOT), "--dispatch-nw08-ocr", str(ocr_r2_f)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        assert p_sa.returncode == 2
        sa_doc = json.loads(p_sa.stdout)
        assert sa_doc["adjudicated_verdict"] == "HOLD"
        assert sa_doc["release_authorizing"] is False
        assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in sa_doc["holds"]

        p_cp = subprocess.run(
            [
                sys.executable, *flags, str(_R14_38_COMP_PATH),
                "--repo-root", str(ROOT),
                "--lot-json", str(fix_r2["clin_file"]),
                "--trusted-qualification-store", str(fix_r2["store_p"]),
                "--nw08-ocr-json", str(ocr_r2_f),
            ],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        assert p_cp.returncode == 2
        cp_doc = json.loads(p_cp.stdout)
        assert cp_doc["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
        assert cp_doc["release_authorizing"] is False
        assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in cp_doc["holds"]

    cp_r1_res, cp_r1_rc = comp.evaluate_composite_lot_file(
        fix_r1["clin_file"],
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=fix_r1["store_p"],
        openislet_root=ROOT,
        nw08_ocr_json_path=ocr_r1_f,
    )
    assert cp_r1_rc == 2
    assert cp_r1_res["composite_verdict"] == "HOLD_COMPOSITE_RELEASE"
    assert cp_r1_res["release_authorizing"] is False
    assert "HOLD_NW08_MESH_CONVERGENCE_STRADDLES_15MMHG_FLOOR" in cp_r1_res["holds"]


def test_74_r14_38_blocker2_small_sample_student_t_ocr_inference_and_provenance(tmp_path: Path) -> None:
    """
    Blocker #2: Exact Student-t inference for small-sample OCR (n=6 -> df=5, t_{0.95, 5}=2.0150484,
    normal-z coverage 91.9540%), Sol's OCR=1.25 / SE=0.06 / n=6 flips to FAIL (14.9808... < 15.0 mmHg),
    undeclared bare positive SE is rejected fail-closed across API/CLI/composite, KNOWN_SIGMA_NORMAL
    requires provenance and forbids sample df, and INDEPENDENT_JUSTIFIED_UPPER_BOUND is validated.
    """
    v38 = _r14_38_load_mod(_R14_38_V38_PATH, "test_r14_b2_v38")
    comp = _r14_38_load_mod(_R14_38_COMP_PATH, "test_r14_b2_comp")
    wc = _r14_38_load_mod(_R14_38_WC_PATH, "test_r14_b2_wc")

    # 1. Exact stdlib Student-t quantiles & coverage
    t5 = v38.exact_student_t_one_sided_95(5)
    assert abs(t5 - 2.015048373333021) < 1e-11
    cov5 = v38.exact_student_t_cdf(v38.MIN_NW08_CONSERVATIVE_Z_ONE_SIDED_95, 5)
    assert abs(cov5 - 0.9195401268717253) < 1e-9

    # 2. Bare undeclared positive SE rejected in Python API & record intake
    with pytest.raises(ValueError, match="HOLD_NW08_OCR_MISSING_UNCERTAINTY_MODEL_OR_DF"):
        v38.dispatch_and_solve_nw08_measured_ocr("R1_390_stress", 1.25, 0.06, openislet_root=ROOT)

    bare_res, bare_rc = v38.evaluate_nw08_measured_ocr_record(
        {"route_id": "R1_390_stress", "measured_ocr": 1.25, "uncertainty_se": 0.06},
        openislet_root=ROOT,
    )
    assert bare_rc == 2
    assert bare_res["adjudicated_verdict"] == "HOLD"
    assert bare_res["solver_executed"] is False
    assert "HOLD_NW08_OCR_MISSING_UNCERTAINTY_MODEL_OR_DF" in bare_res["holds"]

    # Bare SE + z_one_sided_95 without declared model ALSO rejected in record intake!
    bare_z_res, bare_z_rc = v38.evaluate_nw08_measured_ocr_record(
        {
            "route_id": "R1_390_stress",
            "measured_ocr": 1.25,
            "uncertainty_se": 0.06,
            "z_one_sided_95": v38.MIN_NW08_CONSERVATIVE_Z_ONE_SIDED_95,
        },
        openislet_root=ROOT,
    )
    assert bare_z_rc == 2
    assert "HOLD_NW08_OCR_MISSING_UNCERTAINTY_MODEL_OR_DF" in bare_z_res["holds"]

    # 3. Exact Sol case: OCR=1.25, SE=0.06, n=6 (df=5) -> FAIL (14.98082429... < 15.0 mmHg)
    t6_api = v38.dispatch_and_solve_nw08_measured_ocr(
        "R1_390_stress",
        1.25,
        0.06,
        openislet_root=ROOT,
        ocr_uncertainty_model="STUDENT_T_ESTIMATED_SE",
        ocr_replicates_n=6,
    )
    assert t6_api["adjudicated_verdict"] == "FAIL"
    assert t6_api["ocr_uncertainty_model"] == "STUDENT_T_ESTIMATED_SE"
    assert t6_api["ocr_replicates_n"] == 6
    assert t6_api["ocr_degrees_of_freedom"] == 5
    assert abs(t6_api["applied_one_sided_95_multiplier"] - 2.0150484) < 1e-6
    assert abs(t6_api["normal_z_repeated_sampling_coverage_at_df"] - 0.91954) < 1e-5
    assert abs(t6_api["solved_at_vascular_ocr_u95"] - 1.370903) <= 1e-6
    assert abs(t6_api["face_min_mmhg_unrounded"] - 14.98082429) < 1e-5
    assert t6_api["passes_15mmhg_floor_unrounded"] is False
    assert t6_api["mesh_convergence_verification"]["conservative_po2_upper_bound_mmhg"] < 15.0

    # 4. Model validation negative controls (undercutting t_{0.95, 5}, missing provenance, df with known sigma, bad df)
    bad_records = [
        (
            {
                "route_id": "R1_390_stress", "measured_ocr": 1.25, "uncertainty_se": 0.06,
                "ocr_uncertainty_model": "STUDENT_T_ESTIMATED_SE", "ocr_replicates_n": 6,
                "z_one_sided_95": v38.MIN_NW08_CONSERVATIVE_Z_ONE_SIDED_95,
            },
            "HOLD_NW08_OCR_MULTIPLIER_BELOW_STUDENT_T_CRITICAL",
        ),
        (
            {
                "route_id": "R1_390_stress", "measured_ocr": 1.25, "uncertainty_se": 0.06,
                "ocr_uncertainty_model": "KNOWN_SIGMA_NORMAL",
            },
            "HOLD_NW08_OCR_KNOWN_SIGMA_REQUIRES_PROVENANCE",
        ),
        (
            {
                "route_id": "R1_390_stress", "measured_ocr": 1.25, "uncertainty_se": 0.06,
                "ocr_uncertainty_model": "KNOWN_SIGMA_NORMAL",
                "ocr_uncertainty_provenance": "TBD",
            },
            "HOLD_NW08_OCR_INVALID_UNCERTAINTY_PROVENANCE",
        ),
        (
            {
                "route_id": "R1_390_stress", "measured_ocr": 1.25, "uncertainty_se": 0.06,
                "ocr_uncertainty_model": "KNOWN_SIGMA_NORMAL",
                "ocr_uncertainty_provenance": "cal_sigma_v1",
                "ocr_degrees_of_freedom": 5,
            },
            "HOLD_NW08_OCR_KNOWN_SIGMA_FORBIDS_SAMPLE_DF",
        ),
        (
            {
                "route_id": "R1_390_stress", "measured_ocr": 1.25, "uncertainty_se": 0.06,
                "ocr_uncertainty_model": "STUDENT_T_ESTIMATED_SE",
                "ocr_replicates_n": 6, "ocr_degrees_of_freedom": 20,
            },
            "HOLD_NW08_OCR_INCONSISTENT_REPLICATES_AND_DF",
        ),
        (
            {
                "route_id": "R1_390_stress", "measured_ocr": 1.25, "uncertainty_se": 0.06,
                "ocr_uncertainty_model": "INDEPENDENT_JUSTIFIED_UPPER_BOUND",
                "ocr_replicates_n": 6, "measured_ocr_u95_override": 1.348691,
                "ocr_uncertainty_provenance": "under_conservative_bound",
            },
            "HOLD_NW08_OCR_INDEPENDENT_UPPER_BOUND_UNDERCUTS_MODEL",
        ),
    ]
    for rec, exp_tok in bad_records:
        res_bad, rc_bad = v38.evaluate_nw08_measured_ocr_record(rec, openislet_root=ROOT)
        assert rc_bad == 2 and res_bad["adjudicated_verdict"] == "HOLD"
        assert exp_tok in res_bad["holds"], f"Expected {exp_tok} in {res_bad['holds']}"

    # 5. Independently justified upper bound & coupled composite CLI (-B and -O -B)
    fix_r1 = _r14_38_build_coupled_clinical_fixture(tmp_path, v38, comp, wc, route_id="R1_390_stress")
    ocr_t6 = v38.build_bound_nw08_ocr_record(
        lot_id=fix_r1["lot_id"],
        mcb_id=fix_r1["mcb"],
        product_variant_id=fix_r1["pv"],
        route_id="R1_390_stress",
        lot_payload_sha256=fix_r1["clin_bundle"]["payload_sha256"],
        measured_ocr=1.25,
        uncertainty_se=0.06,
        ocr_uncertainty_model="STUDENT_T_ESTIMATED_SE",
        ocr_replicates_n=6,
        measurement_record_id="OCR-PYTEST-B2-T6",
        measurement_evidence_sha256=fix_r1["ev_sha"],
        measurement_timestamp_utc="2026-11-29T01:00:00Z",
    )
    ocr_indep = v38.build_bound_nw08_ocr_record(
        lot_id=fix_r1["lot_id"],
        mcb_id=fix_r1["mcb"],
        product_variant_id=fix_r1["pv"],
        route_id="R1_390_stress",
        lot_payload_sha256=fix_r1["clin_bundle"]["payload_sha256"],
        measured_ocr=1.25,
        uncertainty_se=0.06,
        ocr_uncertainty_model="INDEPENDENT_JUSTIFIED_UPPER_BOUND",
        ocr_replicates_n=6,
        measured_ocr_u95_override=1.370903,
        ocr_uncertainty_provenance="independent_student_t_df5_upper_95_bound_v1",
        measurement_record_id="OCR-PYTEST-B2-INDEP",
        measurement_evidence_sha256=fix_r1["ev_sha"],
        measurement_timestamp_utc="2026-11-29T01:00:00Z",
    )
    # Tampering ocr_replicates_n breaks ocr_record_sha256!
    tampered = dict(ocr_t6, ocr_replicates_n=600)
    tamp_res, tamp_rc = v38.evaluate_nw08_measured_ocr_record(tampered, openislet_root=ROOT)
    assert tamp_rc == 2 and "HOLD_NW08_OCR_RECORD_SHA256_MISMATCH" in tamp_res["holds"]

    ocr_t6_f = tmp_path / "ocr_b2_t6.json"
    ocr_t6_f.write_text(json.dumps(ocr_t6, sort_keys=True), encoding="utf-8")
    ocr_indep_f = tmp_path / "ocr_b2_indep.json"
    ocr_indep_f.write_text(json.dumps(ocr_indep, sort_keys=True), encoding="utf-8")

    for flags in (["-B"], ["-O", "-B"]):
        p_t6 = subprocess.run(
            [
                sys.executable, *flags, str(_R14_38_COMP_PATH),
                "--repo-root", str(ROOT),
                "--lot-json", str(fix_r1["clin_file"]),
                "--trusted-qualification-store", str(fix_r1["store_p"]),
                "--nw08-ocr-json", str(ocr_t6_f),
            ],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True,
        )
        assert p_t6.returncode == 3
        doc_t6 = json.loads(p_t6.stdout)
        assert doc_t6["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE"
        assert "FAIL_HARD_STOP_NW08_3D_FVM_BELOW_15MMHG_FLOOR" in doc_t6["hard_stops"]

    indep_cp, indep_rc = comp.evaluate_composite_lot_file(
        fix_r1["clin_file"],
        legacy_evaluator=wc.evaluate_stage0_decision_tree,
        gate0v_evaluator=v38.evaluate_wholegraft_gate0v_and_stress_ap1903,
        trusted_qualification_store=fix_r1["store_p"],
        openislet_root=ROOT,
        nw08_ocr_json_path=ocr_indep_f,
    )
    assert indep_rc == 3
    assert indep_cp["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE"


def test_75_r14_38_blocker3_concurrent_direct_wrapper_and_isolated_copies(tmp_path: Path) -> None:
    """
    Blocker #3: Concurrent barrier-synchronized execution across BOTH public entry points
    (direct verify_iip0043 AND wrapper evaluate_gate0v_composite_release, plus a distinct
    exec_module copy of verify_iip0043) shares one process-wide lock + Layer-4 callback-owner
    lock, produces 0 errors, matches serial face minima bit-for-bit, and restores callbacks.
    """
    scripts_str = str(ROOT / "scripts")
    added = False
    if scripts_str not in sys.path:
        sys.path.insert(0, scripts_str)
        added = True
    try:
        import evaluate_gate0v_composite_release as wrapper  # noqa: E402
        import run_layer4_tissue_and_metabolic_twin as l4  # noqa: E402
        import verify_iip0043_wholegraft_gate0v_and_calibration as direct  # noqa: E402

        wrapped = wrapper._get_v38_module()
        iso_copy = _r14_38_load_mod(_R14_38_V38_PATH, "test_r14_b3_distinct_exec_copy")
        wc = _r14_38_load_mod(_R14_38_WC_PATH, "test_r14_b3_wc")

        assert direct._FVM_SOLVER_LOCK is wrapped._FVM_SOLVER_LOCK
        assert direct._FVM_SOLVER_LOCK is iso_copy._FVM_SOLVER_LOCK
        assert iso_copy is not direct

        original_cbs = (l4._solve_3d_oxygen_strict_iip_0019, l4._compute_exact_fv_interface_stats_iip_0019)

        def _solve(mod, route: str, ocr: float, bed: float):
            r = mod.dispatch_and_solve_nw08_measured_ocr(route, ocr, 0.0, openislet_root=ROOT, p_bed_mmhg=bed)
            return (route, r["face_min_mmhg_unrounded"], r["adjudicated_verdict"])

        serial_ref = [
            _solve(direct, "R3P_35", 1.3164, 35.0),
            _solve(wrapped, "R3P_30", 1.3164, 30.0),
            _solve(iso_copy, "R3P_35", 1.3164, 35.0),
        ]
        assert serial_ref[0][2] == "PASS" and abs(serial_ref[0][1] - 19.812117775413416) < 1e-12
        assert serial_ref[1][2] == "FAIL" and abs(serial_ref[1][1] - 14.906233358064961) < 1e-12

        # 6 barrier-synchronized concurrent runs across direct + wrapped + distinct exec copy
        for _ in range(6):
            barrier = threading.Barrier(3)

            def _worker(mod, route: str, ocr: float, bed: float):
                barrier.wait(timeout=10)
                return _solve(mod, route, ocr, bed)

            with ThreadPoolExecutor(max_workers=3) as pool:
                f1 = pool.submit(_worker, direct, "R3P_35", 1.3164, 35.0)
                f2 = pool.submit(_worker, wrapped, "R3P_30", 1.3164, 30.0)
                f3 = pool.submit(_worker, iso_copy, "R3P_35", 1.3164, 35.0)
                got = [f1.result(), f2.result(), f3.result()]
            assert got == serial_ref
            assert original_cbs == (l4._solve_3d_oxygen_strict_iip_0019, l4._compute_exact_fv_interface_stats_iip_0019)

        # Also run full composite wrapper concurrently with direct verify_iip0043!
        fix_r3p = _r14_38_build_coupled_clinical_fixture(tmp_path, direct, wrapper, wc, route_id="R3P_30")
        ocr_r3p30 = direct.build_bound_nw08_ocr_record(
            lot_id=fix_r3p["lot_id"],
            mcb_id=fix_r3p["mcb"],
            product_variant_id=fix_r3p["pv"],
            route_id="R3P_30",
            lot_payload_sha256=fix_r3p["clin_bundle"]["payload_sha256"],
            measured_ocr=1.3164,
            uncertainty_se=0.0,
            measurement_record_id="OCR-PYTEST-B3-COMP",
            measurement_evidence_sha256=fix_r3p["ev_sha"],
            measurement_timestamp_utc="2026-11-29T01:00:00Z",
        )
        barrier2 = threading.Barrier(2)

        def _direct_task():
            barrier2.wait(timeout=10)
            return direct.dispatch_and_solve_nw08_measured_ocr(
                "R3P_35", 1.3164, 0.0, openislet_root=ROOT, p_bed_mmhg=35.0
            )

        def _composite_task():
            barrier2.wait(timeout=10)
            return wrapper.evaluate_composite_clinical_release(
                fix_r3p["clin_bundle"],
                legacy_evaluator=wc.evaluate_stage0_decision_tree,
                gate0v_evaluator=wrapped.evaluate_wholegraft_gate0v_and_stress_ap1903,
                trusted_qualification_store=fix_r3p["store_p"],
                openislet_root=ROOT,
                nw08_ocr_record=ocr_r3p30,
            )

        with ThreadPoolExecutor(max_workers=2) as pool2:
            fd = pool2.submit(_direct_task)
            fc = pool2.submit(_composite_task)
            res_d, res_c = fd.result(), fc.result()

        assert res_d["adjudicated_verdict"] == "PASS"
        assert abs(res_d["face_min_mmhg_unrounded"] - 19.812117775413416) < 1e-12
        assert res_c["composite_verdict"] == "FAIL_HARD_STOP_COMPOSITE_RELEASE"
        assert abs(res_c["nw08_measured_ocr_dispatch_result"]["face_min_mmhg_unrounded"] - 14.906233358064961) < 1e-12
        assert original_cbs == (l4._solve_3d_oxygen_strict_iip_0019, l4._compute_exact_fv_interface_stats_iip_0019)
    finally:
        if added and scripts_str in sys.path:
            sys.path.remove(scripts_str)


def test_76_r14_38_minor_notes_statistical_assumptions_and_clonogenic_scope() -> None:
    """Minor Notes #1 & #2: Probability-model assumptions and acute vs clonogenic scope disclosed."""
    v38 = _r14_38_load_mod(_R14_38_V38_PATH, "test_r14_minor_v38")
    ref_payload = v38.build_passing_reference_payload(openislet_root=ROOT)
    g0v_res = v38.evaluate_wholegraft_gate0v_and_stress_ap1903(ref_payload, openislet_root=ROOT)
    assump = g0v_res["sampling_unit_basis"]["probability_model_assumptions"]
    assert "common event probability" in assump
    assert "unequal / heterogeneous unit event probabilities" in assump
    assert "Blueprint Gate 5" in assump and "clonogenic" in assump

    pinned = json.loads(_R14_38_RECEIPT_PATH.read_text(encoding="utf-8"))
    cov_txt = pinned["part_a_gate0v_outward_taylor_decimal_bounds"]["gate0v_kill_dual_estimand_sizing"][
        "bonferroni_per_estimand_alpha_budgets"
    ]["coverage_scope_disclosure"]
    assert "unequal per-unit event probabilities" in cov_txt
    assert "Blueprint Gate 5" in cov_txt and "clonogenic" in cov_txt


def test_77_r14_38_pinned_receipt_and_fast_verifier_normal_and_optimized(tmp_path: Path) -> None:
    """Pinned receipt matches R14 schema & counts, and verifier runs cleanly under -B and -O -B."""
    pinned = json.loads(_R14_38_RECEIPT_PATH.read_text(encoding="utf-8"))
    assert pinned["schema_version"] == "0.8.0-exp031-r17-v20"
    assert pinned["overall_status"] == "PASS"
    pb = pinned["part_b_nw08_ccby4_calibration_and_layer4_margins"]
    assert pb["nw08_trigger_and_floor_unit_tests"]["all_passed"] is True
    assert pb["nw08_trigger_and_floor_unit_tests"]["passed_tests"] == 18
    assert pb["nw08_live_dispatch_solver_tests"]["all_passed"] is True
    assert pb["nw08_live_dispatch_solver_tests"]["passed_tests"] == 33
    assert pb["nw08_r14_numerical_and_statistical_policy"]["student_t_one_sided_95_df5_n6"] == 2.0150484

    for flags in (["-B"], ["-O", "-B"]):
        out_fast = tmp_path / f"v38_fast_{''.join(flags).replace('-', '')}.json"
        r = subprocess.run(
            [sys.executable, *flags, str(_R14_38_V38_PATH), "--skip-3d-fvm", "--out", str(out_fast)],
            cwd=str(ROOT), env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "status=PASS" in r.stdout
        assert "nw08_trig=18/18" in r.stdout
        assert "protected=20 ok=True" in r.stdout


def test_78_r15_iip0041_uninfused_or_failed_primary_lot_nullification(tmp_path: Path) -> None:
    """
    Round-15 & Round-16 Closure for IIP-0041 (Sol Blocker #1 + Minor Notes #1 & #2):
    - Pass-0 clinical primary-lot claims contradicting raw CMC RELEASED_UNINFUSED, FAILED_RELEASE,
      missing/non-infused disposition, or omitted primary lot route unconditionally through full
      ancestry nullification BEFORE shape validation (alone AND combined with unrelated L29
      planned_doses_n=0), identically across forward/reverse row orders and -B / -O -B modes,
      while keeping the matching 30-recipient positive control promoting cleanly and ordinary
      non-ancestry HOLD preserving verified hierarchy and cluster outputs.
    - R16 Blocker #1: Contradictory duplicate clinical recipients (P00/L00 with missing follow-up +
      P00/L01 with valid L01 bank IDs) NEVER suppress the raw CMC primary-lot disposition audit
      (on one primary lot OR on both primary lots with FAILED_RELEASE / RELEASED_UNINFUSED +
      L29 planned_doses_n=0); BOTH CONFLICTING_DUPLICATE_RECIPIENT_ANCESTRY and
      CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT are collected identically across BOTH recipient
      orders AND BOTH CMC orders under -B and -O -B.
    - R16 Minor #1: clopper_pearson_95_ci_pct exposes machine-readable clopper_pearson_95_ci_scope
      labeling its unadjusted nominal IID scope beside the interval.
    - R16 Minor #2: Portable installed receipt retains remediation_stage == "R13" while exposing
      explicit receipt_revision == "R16" and receipt_content_stage ==
      "R16_DUPLICATE_RECIPIENT_AND_CMC_DISPOSITION_CLOSURE" alongside Gate-28 protocol disclosures.
    """
    matrix_script = tmp_path / "run_r15_dispositions.py"
    matrix_script.write_text(
        """
import copy, json, sys
from pathlib import Path

root = Path(sys.argv[1])
work = Path(sys.argv[2])
sys.path.insert(0, str(root))
from scripts import verify_iip0041_clinical_h1_cd64t_siglec as audit

audit.configure_runtime_paths(repo_root=root, inv_root=work)
_SYNTHETIC_H1 = audit._SYNTHETIC_H1
recipients = [
    {
        "recipient_id": f"P{index:02d}",
        "lot_id": f"L{index:02d}",
        "mcb_id": f"M{index // 3:02d}",
        "wcb_id": f"W{index:02d}",
        "followup_months": 12,
        "met_c2b_criteria": True, **_SYNTHETIC_H1,
        "intercurrent_event": "NONE",
    }
    for index in range(30)
]
mcb = {row["lot_id"]: row["mcb_id"] for row in recipients}
wcb = {row["lot_id"]: row["wcb_id"] for row in recipients}
baseline = audit._derive_reconciling_cmc_lot_ledger_from_recipients(
    recipients, mcb, lot_to_wcb_manifest=wcb
)
fields = (
    "status", "promotion_authorized", "external_clinical_store_verified",
    "lot_bank_hierarchy_valid", "lot_to_mcb_manifest_verified",
    "lot_to_wcb_manifest_verified", "parallel_cmc_ledger_verified",
    "icc_sensitivity_report_attached", "icc_sensitivity_report",
    "n", "k", "deff", "n_eff", "k_eff",
    "clopper_pearson_95_ci_pct", "clopper_pearson_95_ci_scope",
    "failure_reasons",
)
observations = {}
for variant in (
    "matching",
    "ordinary_non_ancestry_shape_hold",
    "uninfused",
    "failed",
    "uninfused_with_shape_error",
    "failed_with_shape_error",
    "missing_disp_with_shape_error",
    "missing_lot_with_shape_error",
    "dup_missing_fu_l00_failed_with_shape",
    "dup_missing_fu_l00_uninfused_with_shape",
    "dup_missing_fu_l01_failed_with_shape",
    "dup_missing_fu_both_failed_uninfused_with_shape",
    "dup_missing_fu_both_uninfused_failed_with_shape",
):
    recips = copy.deepcopy(recipients)
    ledger = copy.deepcopy(baseline)
    if variant == "ordinary_non_ancestry_shape_hold":
        ledger[-1]["planned_doses_n"] = 0
    elif variant in ("uninfused", "uninfused_with_shape_error"):
        ledger[0].update(
            disposition="RELEASED_UNINFUSED",
            infused_doses_n=0,
            recipient_ids=[],
            recipient_outcomes={},
            c2b_responder_doses_n=0,
        )
    elif variant in ("failed", "failed_with_shape_error"):
        ledger[0].update(
            disposition="FAILED_RELEASE",
            infused_doses_n=0,
            recipient_ids=[],
            recipient_outcomes={},
            c2b_responder_doses_n=0,
        )
    elif variant == "missing_disp_with_shape_error":
        # Put invalid disposition=None on L29 (sorts AFTER L00) while L00 triggers planned_doses_n=0 FIRST!
        ledger[-1].update(
            disposition=None,
            infused_doses_n=0,
            recipient_ids=[],
            recipient_outcomes={},
            c2b_responder_doses_n=0,
        )
        ledger[0]["planned_doses_n"] = 0
    elif variant == "missing_lot_with_shape_error":
        ledger = ledger[1:]
    elif variant.startswith("dup_missing_fu_"):
        # Sol R15/R16 exact counterexample: P00/L00 has missing follow-up, add contradictory P00/L01 with valid L01 bank IDs,
        # combine with FAILED_RELEASE / RELEASED_UNINFUSED on one or both primary lots AND unrelated L29 planned_doses_n=0!
        recips[0]["followup_months"] = None
        recips.append({
            "recipient_id": "P00",
            "lot_id": "L01",
            "mcb_id": mcb["L01"],
            "wcb_id": wcb["L01"],
            "followup_months": 12,
            "met_c2b_criteria": True, **_SYNTHETIC_H1,
            "intercurrent_event": "NONE",
        })
        if variant == "dup_missing_fu_l00_failed_with_shape":
            ledger[0].update(disposition="FAILED_RELEASE", infused_doses_n=0, recipient_ids=[], recipient_outcomes={}, c2b_responder_doses_n=0)
        elif variant == "dup_missing_fu_l00_uninfused_with_shape":
            ledger[0].update(disposition="RELEASED_UNINFUSED", infused_doses_n=0, recipient_ids=[], recipient_outcomes={}, c2b_responder_doses_n=0)
        elif variant == "dup_missing_fu_l01_failed_with_shape":
            ledger[1].update(disposition="FAILED_RELEASE", infused_doses_n=0, recipient_ids=[], recipient_outcomes={}, c2b_responder_doses_n=0)
        elif variant == "dup_missing_fu_both_failed_uninfused_with_shape":
            ledger[0].update(disposition="FAILED_RELEASE", infused_doses_n=0, recipient_ids=[], recipient_outcomes={}, c2b_responder_doses_n=0)
            ledger[1].update(disposition="RELEASED_UNINFUSED", infused_doses_n=0, recipient_ids=[], recipient_outcomes={}, c2b_responder_doses_n=0)
        elif variant == "dup_missing_fu_both_uninfused_failed_with_shape":
            ledger[0].update(disposition="RELEASED_UNINFUSED", infused_doses_n=0, recipient_ids=[], recipient_outcomes={}, c2b_responder_doses_n=0)
            ledger[1].update(disposition="FAILED_RELEASE", infused_doses_n=0, recipient_ids=[], recipient_outcomes={}, c2b_responder_doses_n=0)
        ledger[-1]["planned_doses_n"] = 0
    if variant.endswith("_with_shape_error") and variant != "missing_disp_with_shape_error":
        ledger[-1]["planned_doses_n"] = 0

    by_order = []
    for rev_rec in (False, True):
        for rev_cmc in (False, True):
            store = work / f"r16-{variant}-{int(rev_rec)}-{int(rev_cmc)}.json"
            cohort, _ = audit.build_valid_gate28a_reference_bundle(
                store,
                list(reversed(recips)) if rev_rec else recips,
                cohort_id=f"R16-DISP-{variant}",
                lot_to_mcb_manifest=mcb,
                lot_to_wcb_manifest=wcb,
                parallel_cmc_lot_ledger=list(reversed(ledger)) if rev_cmc else ledger,
            )
            res = audit.evaluate_gate28a_h1_promotion(cohort, trusted_clinical_store=store)
            by_order.append({fk: res.get(fk) for fk in fields})
    if any(item != by_order[0] for item in by_order[1:]):
        raise RuntimeError(f"4-order dependence for {variant}: {by_order}")
    observations[variant] = by_order[0]
print(json.dumps(observations, indent=2))
""".lstrip(),
        encoding="utf-8",
    )

    outputs: dict[str, str] = {}
    for mode_tag, flags in (("normal", ["-B"]), ("optimized", ["-O", "-B"])):
        work_dir = tmp_path / f"r15_work_{mode_tag}"
        work_dir.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(
            [sys.executable, *flags, str(matrix_script), str(ROOT), str(work_dir)],
            cwd=str(ROOT),
            env=_r14_36_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        outputs[mode_tag] = proc.stdout

    assert outputs["normal"] == outputs["optimized"]
    obs = json.loads(outputs["normal"])

    # Positive control promotes cleanly and labels BOTH cluster-adjusted probabilities AND raw binomial CI scope
    ctrl = obs["matching"]
    assert ctrl["status"] == "PROMOTE_H1_88_TO_90"
    assert ctrl["promotion_authorized"] is True
    assert ctrl["external_clinical_store_verified"] is True
    assert ctrl["lot_bank_hierarchy_valid"] is True
    assert ctrl["lot_to_mcb_manifest_verified"] is True
    assert ctrl["lot_to_wcb_manifest_verified"] is True
    assert ctrl["parallel_cmc_ledger_verified"] is True
    assert ctrl["icc_sensitivity_report_attached"] is True
    assert ctrl["deff"] == 1.04
    assert ctrl["n_eff"] == 28.846154
    assert ctrl["k_eff"] == 28.846154
    assert ctrl["clopper_pearson_95_ci_scope"] == "NOMINAL_IID_UNADJUSTED_RECIPIENT_COUNTS_ONLY_NOT_CLUSTER_ADJUSTED"
    assert ctrl["failure_reasons"] == []
    assert "DECISION_MODEL_QUANTITIES" in ctrl["icc_sensitivity_report"]["probability_interpretation"]
    assert "independent ICC calibration" in ctrl["icc_sensitivity_report"]["calibration_scope_note"]

    # Ordinary non-ancestry HOLD (only L29 shape error) preserves verified hierarchy, cluster outputs, and CI scope
    ord_hold = obs["ordinary_non_ancestry_shape_hold"]
    assert ord_hold["status"] == "HOLD_H1_AT_88PCT"
    assert ord_hold["promotion_authorized"] is False
    assert ord_hold["lot_bank_hierarchy_valid"] is True
    assert ord_hold["lot_to_mcb_manifest_verified"] is True
    assert ord_hold["lot_to_wcb_manifest_verified"] is True
    assert ord_hold["parallel_cmc_ledger_verified"] is False
    assert ord_hold["icc_sensitivity_report_attached"] is True
    assert ord_hold["deff"] == 1.04
    assert ord_hold["n_eff"] == 28.846154
    assert ord_hold["k_eff"] == 28.846154
    assert ord_hold["clopper_pearson_95_ci_scope"] == "NOMINAL_IID_UNADJUSTED_RECIPIENT_COUNTS_ONLY_NOT_CLUSTER_ADJUSTED"
    assert any("Lot 'L29'" in fr for fr in ord_hold["failure_reasons"])

    # Every discrepant disposition/missing-lot variant (alone and + L29 shape error) nullifies ancestry completely
    expected_tokens = {
        "uninfused": ("CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT", "RELEASED_UNINFUSED"),
        "failed": ("CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT", "FAILED_RELEASE"),
        "uninfused_with_shape_error": ("CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT", "RELEASED_UNINFUSED"),
        "failed_with_shape_error": ("CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT", "FAILED_RELEASE"),
        "missing_disp_with_shape_error": ("CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT", "None"),
        "missing_lot_with_shape_error": ("CLINICAL_PRIMARY_LOT_MISSING_FROM_CMC_LEDGER", "L00"),
    }
    for var_name, (tok_code, tok_detail) in expected_tokens.items():
        res_v = obs[var_name]
        _r14_36_assert_full_ancestry_nullified(res_v)
        assert any(tok_code in fr and tok_detail in fr for fr in res_v["failure_reasons"]), (
            f"{var_name} missing ({tok_code}, {tok_detail}): {res_v['failure_reasons']}"
        )
        if var_name == "missing_disp_with_shape_error":
            assert any("Lot 'L00'" in fr for fr in res_v["failure_reasons"]), (
                f"{var_name} missing L00 shape error: {res_v['failure_reasons']}"
            )
        elif var_name.endswith("_with_shape_error"):
            assert any("Lot 'L29'" in fr for fr in res_v["failure_reasons"]), (
                f"{var_name} missing L29 shape error: {res_v['failure_reasons']}"
            )

    # R16 factorial matrix: contradictory duplicate recipient + missing follow-up + FAILED_RELEASE/RELEASED_UNINFUSED
    # (on one OR both primary lots) + L29 planned_doses_n=0 collects BOTH contradiction classes in all 4 orderings & -B/-O -B!
    r16_dup_expectations = {
        "dup_missing_fu_l00_failed_with_shape": [("L00", "FAILED_RELEASE")],
        "dup_missing_fu_l00_uninfused_with_shape": [("L00", "RELEASED_UNINFUSED")],
        "dup_missing_fu_l01_failed_with_shape": [("L01", "FAILED_RELEASE")],
        "dup_missing_fu_both_failed_uninfused_with_shape": [("L00", "FAILED_RELEASE"), ("L01", "RELEASED_UNINFUSED")],
        "dup_missing_fu_both_uninfused_failed_with_shape": [("L00", "RELEASED_UNINFUSED"), ("L01", "FAILED_RELEASE")],
    }
    for var_dup, lot_disp_pairs in r16_dup_expectations.items():
        res_d = obs[var_dup]
        _r14_36_assert_full_ancestry_nullified(res_d)
        assert any("CONFLICTING_DUPLICATE_RECIPIENT_ANCESTRY" in fr for fr in res_d["failure_reasons"]), (
            f"{var_dup} missing CONFLICTING_DUPLICATE_RECIPIENT_ANCESTRY: {res_d['failure_reasons']}"
        )
        for lot_id_exp, disp_exp in lot_disp_pairs:
            assert any(
                "CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT" in fr
                and "'P00'" in fr
                and f"'{lot_id_exp}'" in fr
                and disp_exp in fr
                for fr in res_d["failure_reasons"]
            ), f"{var_dup} missing P00/{lot_id_exp}/{disp_exp} disposition conflict: {res_d['failure_reasons']}"
        assert any("Lot 'L29'" in fr for fr in res_d["failure_reasons"]), (
            f"{var_dup} missing L29 shape error: {res_d['failure_reasons']}"
        )

    # R15 & R16 Minor Notes disclosures in receipt & Gate-28 protocol doc
    receipt = json.loads(_R14_36_RECEIPT_PATH.read_text(encoding="utf-8"))
    doc_txt = _R14_36_GATE28_DOC_PATH.read_text(encoding="utf-8")
    assert receipt["remediation_stage"] == "R13"
    assert receipt["receipt_revision"] == "R17"
    assert receipt["receipt_content_stage"] == "R17_CMC_RAW_RESCUE_OUTCOME_AND_FRACTION_CLOSURE"
    assert receipt["gate_28a_primary_lot_cmc_disposition_prevalidated"] is True
    assert receipt["gate_28a_duplicate_recipient_primary_lot_cmc_disposition_audited"] is True
    assert receipt["gate_28a_clopper_pearson_95_ci_scope"] == "NOMINAL_IID_UNADJUSTED_RECIPIENT_COUNTS_ONLY_NOT_CLUSTER_ADJUSTED"
    assert "JSON-decoded float64 precision" in receipt["gate_28b_mfi_exact_fraction_precision_scope"]
    assert "prespecified decision-model quantities" in receipt["gate_28a_cluster_adjusted_beta_probability_scope"].lower()
    assert "independent" in receipt["gate_28a_cluster_adjusted_beta_probability_scope"].lower()
    assert "prespecified decision-model quantities" in receipt["uniform_prior_minimum_threshold_verification"]["threshold_modeling_note"].lower()
    assert "JSON-decoded float64 precision" in doc_txt
    assert "prespecified decision-model quantities" in doc_txt.lower()
    assert "CLINICAL_PRIMARY_LOT_CMC_DISPOSITION_CONFLICT" in doc_txt
    assert "CONFLICTING_DUPLICATE_RECIPIENT_ANCESTRY" in doc_txt
    assert "NOMINAL_IID_UNADJUSTED_RECIPIENT_COUNTS_ONLY_NOT_CLUSTER_ADJUSTED" in doc_txt
    assert "R17_CMC_RAW_RESCUE_OUTCOME_AND_FRACTION_CLOSURE" in doc_txt


def test_iip0041_red_team_bpr19_tar250_exceeds_tar180_rejected() -> None:
    v41 = _load_mod("scripts/verify_iip0041_clinical_h1_cd64t_siglec.py", "openislet_v41_bpr19_rt")
    with pytest.raises(ValueError, match="tar_gt250_pct"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-RT-001",
                    "tir_70_180_pct": 75.0,
                    "tbr_lt70_pct": 1.0,
                    "tbr_lt54_pct": 0.2,
                    "tar_gt180_pct": 5.0,
                    "tar_gt250_pct": 10.0,
                    "hba1c_pct": 6.2,
                    "cgm_coverage_pct": 92.0,
                    "stimulated_c_peptide_positive": True,
                    "adjudicated_level3_she_count": 0,
                    "followup_days": 365.0,
                }
            ]
        )

    # HIGH-02: Invalid CGM physical fractions raise ValueError UNCONDITIONALLY even when incomplete_sensor_followup=True
    with pytest.raises(ValueError, match="tbr_lt54_pct"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-H02-A",
                    "tir_70_180_pct": 70.0,
                    "tbr_lt70_pct": 1.0,
                    "tbr_lt54_pct": 5.0,
                    "tar_gt180_pct": 10.0,
                    "tar_gt250_pct": 2.0,
                    "cgm_coverage_pct": 20.0,  # incomplete sensor follow-up!
                    "adjudicated_level3_she_count": 0,
                }
            ]
        )
    with pytest.raises(ValueError, match="tar_gt250_pct"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-H02-B",
                    "tir_70_180_pct": 70.0,
                    "tbr_lt70_pct": 1.0,
                    "tbr_lt54_pct": 0.2,
                    "tar_gt180_pct": 3.0,
                    "tar_gt250_pct": 8.0,
                    "cgm_coverage_pct": 10.0,
                    "adjudicated_level3_she_count": 0,
                }
            ]
        )
    with pytest.raises(ValueError, match="exceed 100.0%"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-H02-C",
                    "tir_70_180_pct": 80.0,
                    "tbr_lt70_pct": 15.0,
                    "tbr_lt54_pct": 1.0,
                    "tar_gt180_pct": 20.0,
                    "tar_gt250_pct": 2.0,
                    "cgm_coverage_pct": 95.0,
                    "adjudicated_level3_she_count": 0,
                }
            ]
        )

    # S2-MEDIUM-02: Under-summed 3-band partition (e.g. 81%) raises ValueError
    with pytest.raises(ValueError, match="3-band partition"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-S2M02-UNDER",
                    "tir_70_180_pct": 75.0,
                    "tbr_lt70_pct": 1.0,
                    "tbr_lt54_pct": 0.2,
                    "tar_gt180_pct": 5.0,
                    "tar_gt250_pct": 1.0,
                    "cgm_coverage_pct": 95.0,
                    "adjudicated_level3_she_count": 0,
                }
            ]
        )

    # S2-MEDIUM-02: Invalid raw fractions validated BEFORE cgm_readings_mg_dL_weights overwrites them
    with pytest.raises(ValueError, match="tbr_lt54_pct"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-S2M02-OVERWRITE",
                    "tir_70_180_pct": 76.0,
                    "tbr_lt70_pct": 1.0,
                    "tbr_lt54_pct": 5.0,
                    "tar_gt180_pct": 23.0,
                    "tar_gt250_pct": 0.0,
                    "cgm_readings_mg_dL_weights": [(130.0, 0.76), (190.0, 0.24)],
                    "cgm_coverage_pct": 100.0,
                    "adjudicated_level3_she_count": 0,
                }
            ]
        )

    # S2-MEDIUM-02: Explicit raw summary conflicting with cgm_readings_mg_dL_weights raises ValueError
    with pytest.raises(ValueError, match="conflicts with cgm_readings_mg_dL_weights"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-S2M02-CONFLICT",
                    "tir_70_180_pct": 90.0,
                    "tbr_lt70_pct": 0.0,
                    "tbr_lt54_pct": 0.0,
                    "tar_gt180_pct": 10.0,
                    "tar_gt250_pct": 0.0,
                    "cgm_readings_mg_dL_weights": [(130.0, 0.76), (50.0, 0.08), (260.0, 0.16)],
                    "cgm_coverage_pct": 100.0,
                    "adjudicated_level3_she_count": 0,
                }
            ]
        )

    # S3-MEDIUM-04: Tightened 0.10% tolerance AND zero silent clinical-threshold flipping on cgm_readings_mg_dL_weights
    # (a) > 0.10% discrepancy away from threshold raises ValueError
    with pytest.raises(ValueError, match="> 0.10% tolerance"):
        v41.evaluate_h1_glycemic_safety_companion_bpr19(
            [
                {
                    "recipient_id": "REC-S3M04-TOL",
                    "tir_70_180_pct": 80.2,
                    "tbr_lt70_pct": 0.0,
                    "tbr_lt54_pct": 0.0,
                    "tar_gt180_pct": 19.8,
                    "tar_gt250_pct": 0.0,
                    "cgm_readings_mg_dL_weights": [(130.0, 0.80), (190.0, 0.20)],
                    "cgm_coverage_pct": 100.0,
                    "adjudicated_level3_she_count": 0,
                }
            ]
        )

    # (b) <= 0.10% discrepancy crossing ANY clinical threshold (TIR>70, TBR<70>=4, TBR<54>=1, TAR>250>=5) raises ValueError
    threshold_flip_cases = [
        # TIR crosses > 70.0 (70.04 vs 69.98)
        {"tir_70_180_pct": 70.04, "tbr_lt70_pct": 0.0, "tbr_lt54_pct": 0.0, "tar_gt180_pct": 29.96, "tar_gt250_pct": 0.0,
         "cgm_readings_mg_dL_weights": [(130.0, 0.6998), (190.0, 0.3002)]},
        # TBR < 70 crosses >= 4.0 (3.96 vs 4.02)
        {"tir_70_180_pct": 80.04, "tbr_lt70_pct": 3.96, "tbr_lt54_pct": 0.0, "tar_gt180_pct": 16.0, "tar_gt250_pct": 0.0,
         "cgm_readings_mg_dL_weights": [(130.0, 0.7998), (65.0, 0.0402), (190.0, 0.16)]},
        # TBR < 54 crosses >= 1.0 (0.96 vs 1.02)
        {"tir_70_180_pct": 80.04, "tbr_lt70_pct": 2.0, "tbr_lt54_pct": 0.96, "tar_gt180_pct": 17.96, "tar_gt250_pct": 0.0,
         "cgm_readings_mg_dL_weights": [(130.0, 0.8002), (65.0, 0.0098), (50.0, 0.0102), (190.0, 0.1798)]},
        # TAR > 250 crosses >= 5.0 (4.96 vs 5.02)
        {"tir_70_180_pct": 80.0, "tbr_lt70_pct": 0.0, "tbr_lt54_pct": 0.0, "tar_gt180_pct": 20.0, "tar_gt250_pct": 4.96,
         "cgm_readings_mg_dL_weights": [(130.0, 0.80), (200.0, 0.1498), (260.0, 0.0502)]},
    ]
    for idx, case in enumerate(threshold_flip_cases):
        with pytest.raises(ValueError, match="opposite sides of clinical threshold"):
            v41.evaluate_h1_glycemic_safety_companion_bpr19(
                [
                    {
                        "recipient_id": f"REC-S3M04-FLIP-{idx}",
                        "hba1c_pct": 6.2,
                        "stimulated_c_peptide_positive": True,
                        "followup_days": 180.0,
                        "cgm_coverage_pct": 100.0,
                        "adjudicated_level3_she_count": 0,
                        **case,
                    }
                ]
            )
