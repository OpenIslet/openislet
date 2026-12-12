"""Deterministic verification tests for IIP-0048 / DEC-128 GY-009 promoter scope repair."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
BLUEPRINT_PATH = ROOT / "ISLET-1-BLUEPRINT.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
LAYER2_PATH = ROOT / "data" / "extracted" / "layer2_regulatory_and_perturbation_atlas.json"
RANKINGS_PATH = ROOT / "data" / "extracted" / "islet1_candidate_stack_rankings.json"
PARETO_PATH = ROOT / "data" / "extracted" / "islet1_combinatorial_pareto_and_ladder_v0.8.0.json"
SCENARIO_A_FASTA = ROOT / "data" / "constructs" / "islet1_scenario_a_constructs_v0.7.0.fasta"
S10_FASTA = ROOT / "data" / "constructs" / "islet1_locus1_s10_modeb_comparators_v0.8.0.fasta"
MANIFEST_PATH = ROOT / "manifest.json"


def _parse_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    hdr: str | None = None
    buf: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if hdr is not None:
                seqs[hdr] = "".join(buf).upper()
            hdr = line[1:].strip()
            buf = []
        else:
            buf.append(line.strip())
    if hdr is not None:
        seqs[hdr] = "".join(buf).upper()
    return seqs


def test_iip0048_materialized_b2m_constructs_use_internal_promoters_not_endogenous_b2m():
    scen = _parse_fasta(SCENARIO_A_FASTA)
    arm1a = next(v for k, v in scen.items() if "ARM1A" in k)
    arm1b = next(v for k, v in scen.items() if "ARM1B" in k)
    assert len(arm1a) == 4880
    assert len(arm1b) == 3974
    eef1a1_anti = arm1b[1259:1489]  # 1-based 1260..1489
    isre_sense = arm1b[1489:1637]   # 1-based 1490..1637
    assert len(eef1a1_anti) == 230
    assert len(isre_sense) == 148

    # All 20 Stage-0 S10 Mode-B comparators (including Embodiment A* 4,143 bp and Arm 1B 3,974 bp)
    # carry exact internal EEF1A1_core_promoter_230bp_antisense + Syn_5xISRE_minP_148bp_sense
    s10 = _parse_fasta(S10_FASTA)
    assert len(s10) == 20
    for hdr, seq in s10.items():
        assert eef1a1_anti in seq, f"Missing EEF1A1_anti in {hdr}"
        assert isre_sense in seq, f"Missing Syn_5xISRE_minP_sense in {hdr}"

    # Verify Layer 2 atlas records resting Arm 1B HLA-E = 11,682 (DEC-167 cleaned 120-link corpus) < 15,000 gate
    l2 = json.loads(LAYER2_PATH.read_text(encoding="utf-8"))
    l2_str = json.dumps(l2)
    assert '"resting_hlae_molecules_per_cell": 11682' in l2_str
    assert "IFN_INDUCIBLE_HLAE_RESTING_BELOW_15K_THRESHOLD" in l2_str


def test_iip0048_gy009_rescoped_while_preserving_immutable_machine_pins():
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 26

    gy9 = next(e for e in gy["graveyard_entries"] if e["graveyard_id"].startswith("GRAVEYARD_009_"))
    assert gy9["graveyard_id"] == "GRAVEYARD_009_RESTING_B2M_PROMOTER_HOUR0_INNATE_DENSITY_DEFICIT"
    assert gy9["severity_level"] == "WARN"
    assert gy9["evaluator_logit_delta"] == -0.2
    assert gy9["trigger_pattern"]["requires_any_module"] == ["ALLO_B2M_HLAE_CD47_SWAP_CIITA_KO"]
    assert gy9["supporting_pmids"] == [
        "37156915",
        "30778232",
        "31040209",
        "32444635",
        "18448674",
        "10428963",
        "37264229",
    ]

    blob = json.dumps(gy9)
    for required in [
        "IIP-0048",
        "DEC-128",
        "Syn_5xISRE_minP_148bp_sense",
        "EEF1A1_core_promoter_230bp",
        "11,772",
        "10,890",
        "253,279",
        "OQ-019",
        "5'-RACE",
        "436 bp",
        "NKG2C",
        "VMAPRTLFL",
        "Hu et al. 2024 [epub May 2023]",
        "X2=-1",
        "3,459-bp promoter-trapped Arm 1C",
    ]:
        assert required in blob, f"Missing {required!r} in rescoped GY-009"


def test_iip0048_python_evaluator_and_blueprint_sync_with_frozen_pareto_invariant():
    assert (
        hashlib.sha256(PARETO_PATH.read_bytes()).hexdigest()
        == "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea"
    )

    sys.path.insert(0, str(ROOT / "scripts"))
    import rank_islet1_stacks as r  # noqa: E402

    triggered = r.evaluate_graveyard_rules_for_stack(
        "ALLO_B2M_HLAE_CD47_SWAP_CIITA_KO",
        "AUTO_NONE",
        "CYTO_CXCL10_SWAP_PDL1_SERPINB9",
        "ER_NONE",
        "NICHE_TRIHORMONAL_120UM_MVF_CAO2",
        "SAF_AAVS1_CAG_ICASP9_BIALLELIC",
        0,
    )
    gy9 = next(t for t in triggered if t["graveyard_id"] == "GRAVEYARD_009_RESTING_B2M_PROMOTER_HOUR0_INNATE_DENSITY_DEFICIT")
    assert gy9["severity_level"] == "WARN"
    assert gy9["evaluator_logit_delta"] == -0.2
    assert "Syn_5xISRE_minP_148bp_sense" in gy9["reason"]
    assert "EEF1A1_core_promoter_230bp" in gy9["reason"]
    assert "resting (pre-IFN) Hour-0 QuantiBRITE" in gy9["reason"]
    assert "Hu 2024 [epub May 2023]" in gy9["reason"]

    # Rankings artifact synced with evaluator reason string (if present in private/full repo)
    if RANKINGS_PATH.exists():
        rk_txt = RANKINGS_PATH.read_text(encoding="utf-8")
        assert gy9["reason"] in rk_txt
        assert "Requires QuantiBRITE Hour-0 verification that resting endogenous B2M promoter" not in rk_txt

    bp_txt = BLUEPRINT_PATH.read_text(encoding="utf-8")
    assert "IIP-0048" in bp_txt
    assert "Syn_5xISRE_minP_148bp_sense" in bp_txt

    if DECISIONS_PATH.exists():
        dec_txt = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-128 —" in dec_txt
        assert "IIP-0048" in dec_txt

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    artifacts = manifest.get("tracked_artifacts", manifest.get("artifacts", {}))
    assert "tests/test_iip0048_gy009_promoter_scope.py" in artifacts


def test_iip0048_2160_stack_scores_and_penalties_bit_invariant_except_gy009_reason():
    sys.path.insert(0, str(ROOT / "scripts"))
    import rank_islet1_stacks as r  # noqa: E402

    _, studies, omics = r.load_inputs()
    stacks = r.run_combinatorial_multi_gate_search(r.build_target_evidence_profiles(studies, omics))
    assert len(stacks) == 2160
    new_digest = hashlib.sha256(
        json.dumps(stacks, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert new_digest == "6da26865e3de441bef80fb1a3b3ebeff5763d012f2ead3f47813a16b200d6082"

    old_reason = (
        "Requires QuantiBRITE Hour-0 verification that resting endogenous B2M promoter achieves "
        "inhibitory HLA-E and CD47 surface density on Stage 7 beta-cells and iECs "
        "(Han 2019 PMID:31040209; Hu 2023 PMID:37156915; Lin 2023 PMID:37264229)."
    )
    reverted = 0
    for stack in stacks:
        for hit in stack.get("triggered_graveyard_rules", []):
            if hit.get("graveyard_id") == "GRAVEYARD_009_RESTING_B2M_PROMOTER_HOUR0_INNATE_DENSITY_DEFICIT":
                hit["reason"] = old_reason
                reverted += 1
    assert reverted == 432
    reverted_digest = hashlib.sha256(
        json.dumps(stacks, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    # Same corrected inputs with the 432 former GY-009 reasons restored.
    assert reverted_digest == "8a1d05c4e1e4f7a4f7d1be72e85fe31035bed8b113aa72f5ad6285e2847503ff"
