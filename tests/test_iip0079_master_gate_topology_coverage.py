"""Permanent CI regression gate for IIP-0079 / DEC-161: Master Stage-0 Gate Topology bidirectional coverage.

Modelled on tests/test_iip0066_layer1_registry_declaration.py.
Prevents any Stage-0 companion gate protocol (standalone `docs/GATE-*.md` OR inline
`docs/IIP_*.md` `## N. GATE-*` protocol section) or any published Reference Track /
Open Track arm declared in `data/protocols/blueprint_spec_registry.json`,
`data/protocols/wave6_canonical_arm_manifest.json`, or `data/extracted/ws7_open80_receipt.json`
from slipping out of `data/protocols/stage0_master_gate_topology_v0.9.1.json`.

Also verifies strict non-release scope non-promotion, pre-lab held-verdict rejection,
bidirectional Track-1 <-> Track-2 firewalls, pre-G48-08 allogeneic R4-Open holds,
Kyoto/CiRA GATE-46 licence gating on Open-C, US-held OpenFokI-Het-v2/v3 rejection on GATE-49,
GY-041 / Thymoglobuline regimen enforcement on GATE-50, Zero-LIMS-Touch SHA pins,
manifest pinning, and DEC-161 provenance.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TOPO_PATH = ROOT / "data" / "protocols" / "stage0_master_gate_topology_v0.9.1.json"
REG_PATH = ROOT / "data" / "protocols" / "blueprint_spec_registry.json"
W6_PATH = ROOT / "data" / "protocols" / "wave6_canonical_arm_manifest.json"
WS7_PATH = ROOT / "data" / "extracted" / "ws7_open80_receipt.json"
R69_PATH = ROOT / "data" / "extracted" / "receipt_iip0069.json"
WS6_PATH = ROOT / "data" / "extracted" / "ws6_4a_openv3_results.json"
WAVE_PATH = ROOT / "data" / "extracted" / "receipt_iip0073_0076_wave.json"
MANIFEST_PATH = ROOT / "manifest.json"
DECISIONS_LOG = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"

EXPECTED_WETLAB_CONTRACT_SHA256 = "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2"
ARCHIVED_RANK_SCRIPT_SHA256 = "80503de41a3cb8dce6cb070feda0cd5c3e586fa44fcb997b20f3b99b8f25cf85"
EXPECTED_RANK_SCRIPT_SHA256 = "33da037ac21e7bc9db8755fa3a0e245878eba5974eb76477ab952b72aaa96124"

GATE_DOC_RE = re.compile(r"^(GATE-\d+[A-Z]?)-.+\.md$")
INLINE_IIP_GATE_RE = re.compile(r"^##\s+\d+\.\s+`?(GATE-\d+[A-Z]?)`?(?:\b|:|\s)", re.MULTILINE)
BROAD_GATE_HEADING_RE = re.compile(r"^#{1,4}\s+[^\n]*\b(GATE-\d+[A-Z]?)\b", re.MULTILINE)


def _load_topo_mod(name: str = "openislet_topo_iip0079"):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / "verify_stage0_master_gate_topology.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _discover_declared_companion_gates() -> tuple[dict[str, str], set[str]]:
    """Discover standalone docs/GATE-*.md, inline docs/IIP_*.md ## N. GATE-*, and broad heading gate declarations."""
    discovered: dict[str, str] = {}
    broad_heading_gates: set[str] = set()
    docs_dir = ROOT / "docs"
    for p in sorted(docs_dir.iterdir()):
        if not p.is_file() or p.suffix.lower() != ".md":
            continue
        up = p.name.upper()
        if up.startswith(("GATE-", "GATE_")):
            m = GATE_DOC_RE.match(p.name)
            assert m is not None, f"docs/GATE*.md filename does not match canonical GATE-<id>-*.md pattern: {p.name}"
            gid = m.group(1)
            rel = f"docs/{p.name}"
            assert gid not in discovered, f"Duplicate standalone gate doc for {gid}: {discovered[gid]} vs {rel}"
            discovered[gid] = rel
        if up.startswith(("IIP_", "IIP-")):
            txt = p.read_text(encoding="utf-8")
            for m in INLINE_IIP_GATE_RE.finditer(txt):
                gid = m.group(1)
                rel = f"docs/{p.name}"
                if gid in discovered:
                    assert discovered[gid] == rel, f"Conflicting doc paths for {gid}: {discovered[gid]} vs {rel}"
                else:
                    discovered[gid] = rel
        if up.startswith(("IIP", "DEC")) or p.name == "STAGE-0-EXECUTION-PLAYBOOK.md":
            txt = p.read_text(encoding="utf-8")
            for m in BROAD_GATE_HEADING_RE.finditer(txt):
                broad_heading_gates.add(m.group(1))
    return discovered, broad_heading_gates


def test_01_bidirectional_gate_doc_and_inline_iip_coverage() -> None:
    """Every docs/GATE-*.md, inline docs/IIP_*.md protocol, broad heading gate, and sub-gate MUST stay synced."""
    topo_mod = _load_topo_mod("openislet_topo_iip0079_t01")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    discovered, broad_heading_gates = _discover_declared_companion_gates()

    gates_by_id = {g["gate_id"]: g for g in topo["gates"]}
    companion_ids = {g["gate_id"] for g in topo["gates"] if g["gate_class"] == "STAGE0_COMPANION"}
    frozen_ids = {g["gate_id"] for g in topo["gates"] if g["gate_class"] == "FROZEN_CORE"}

    missing_from_topo = sorted(set(discovered.keys()) - companion_ids)
    extra_in_topo = sorted(companion_ids - set(discovered.keys()))
    unregistered_heading_gates = sorted(broad_heading_gates - set(gates_by_id.keys()))
    assert missing_from_topo == [], (
        f"Declared Stage-0 companion gates missing from stage0_master_gate_topology_v0.9.1.json: {missing_from_topo}"
    )
    assert extra_in_topo == [], (
        f"Registered STAGE0_COMPANION gates with no docs/GATE-*.md or inline IIP gate protocol: {extra_in_topo}"
    )
    assert unregistered_heading_gates == [], (
        f"Unregistered gate IDs found in docs headings (IIP*/DEC*/PLAYBOOK): {unregistered_heading_gates}"
    )
    assert frozen_ids == {"GATE-5", "GENOMIC-QC-GY006"}
    assert len(companion_ids) == 25
    assert len(gates_by_id) == 27

    json_subgates: dict[str, str] = {}
    for g in topo["gates"]:
        for sg in g.get("sub_gates", []):
            assert sg not in json_subgates, f"Duplicate sub_gate {sg}"
            json_subgates[sg] = g["gate_id"]
    assert json_subgates == topo_mod.CANONICAL_SUBGATE_TO_GATE

    for gid, expected_doc in sorted(discovered.items()):
        assert gates_by_id[gid]["doc_path"] == expected_doc, (
            f"{gid}: doc_path {gates_by_id[gid]['doc_path']!r} != discovered {expected_doc!r}"
        )

    for t2_gate in ("GATE-46", "GATE-47", "GATE-48", "GATE-49", "GATE-50", "GATE-52"):
        assert t2_gate in gates_by_id
        assert gates_by_id[t2_gate].get("track_scope") == "open_track"
        assert (ROOT / gates_by_id[t2_gate]["verifier_script"]).is_file()


def test_02_bidirectional_12_arm_coverage_against_spec_registry_and_wave6() -> None:
    """All 12 arms (6 Reference + 6 Open) from blueprint_spec_registry.json, wave6, and WS7 MUST be registered."""
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    reg = json.loads(REG_PATH.read_text(encoding="utf-8"))
    w6 = json.loads(W6_PATH.read_text(encoding="utf-8"))
    ws7 = json.loads(WS7_PATH.read_text(encoding="utf-8"))

    arm_matrix = topo["arm_applicability_matrix"]
    ref_blk = reg["design_catalog"]["reference_track"]
    open_blk = reg["design_catalog"]["open_track"]
    assert {k for k, v in ref_blk.items() if isinstance(v, list)} == {"core_3", "staged_3"}
    assert {k for k, v in open_blk.items() if isinstance(v, list)} == {"core_public_families", "track2_v2_staged_followons"}
    ref_entries = ref_blk["core_3"] + ref_blk["staged_3"]
    open_entries = open_blk["core_public_families"] + open_blk["track2_v2_staged_followons"]
    expected_ref_ids = [e["canonical_id"] for e in ref_entries]
    expected_open_ids = [e["canonical_id"] for e in open_entries]
    expected_all_ids = set(expected_ref_ids) | set(expected_open_ids)

    missing_arms = sorted(expected_all_ids - set(arm_matrix.keys()))
    extra_arms = sorted(set(arm_matrix.keys()) - expected_all_ids)
    assert missing_arms == [], f"Declared blueprint arms missing from topology arm_applicability_matrix: {missing_arms}"
    assert extra_arms == [], f"Unregistered extra arms in topology arm_applicability_matrix: {extra_arms}"
    assert len(arm_matrix) == 12
    assert set(w6["arms"].keys()) == set(expected_ref_ids)

    for entry in ref_entries:
        aid = entry["canonical_id"]
        spec = arm_matrix[aid]
        assert spec["track"] == "reference"
        assert spec["product_id"] == entry["product_id"] == w6["arms"][aid]["product_id"]
        assert spec["allowed_routes"] == entry["allowed_routes"] == w6["arms"][aid]["allowed_routes"]
        assert spec["home_route"] == entry["home_route"] == w6["arms"][aid]["home_route"]

    ws7_5arm = ws7["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"][
        "E3_Staged_5Arm_FollowOn_ZD"
    ]["arm_marginals"]
    assert set(ws7_5arm.keys()) == {e["track2_v2_arm_id"] for e in open_entries if e.get("track2_v2_arm_id") is not None}
    assert reg["source_sha256"]["data/protocols/stage0_master_gate_topology_v0.9.1.json"] == _sha256_file(TOPO_PATH)
    for entry in open_entries:
        aid = entry["canonical_id"]
        spec = arm_matrix[aid]
        assert spec["track"] == "open"
        assert spec["allowed_routes"] == entry["allowed_routes"], f"{aid}: allowed_routes mismatch"
        assert spec["home_route"] == entry["home_route"], f"{aid}: home_route mismatch"
        assert spec["tier"] == entry["tier"], f"{aid}: tier mismatch"
        t2_id = entry.get("track2_v2_arm_id")
        if t2_id is not None:
            assert spec["product_id"] == t2_id
            assert t2_id in ws7_5arm
            assert spec["allowed_routes"] == list(ws7_5arm[t2_id]["routes"])
            assert spec["home_route"] == str(ws7_5arm[t2_id]["home"])
        else:
            assert aid == "Open-M"
            assert spec["product_id"] == "ISLET1_OPEN_OHAPLO_V1"


def test_03_gates_46_to_50_adapter_scope_non_promotion_and_prelab_holds() -> None:
    """Gates 46-50 must adapt cleanly, forbid scope promotion/generic PASS, and reject live pre-lab held receipts."""
    topo_mod = _load_topo_mod("openislet_topo_iip0079_t03")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # Every Track-2 gate must remain strictly non-release-authorizing
    for gid in ("GATE-46", "GATE-47", "GATE-48", "GATE-49", "GATE-50"):
        declared_scope = topo_mod.DEFAULT_GATE_SCOPES[gid]
        assert declared_scope in topo_mod.NON_RELEASE_SCOPES
        assert declared_scope not in topo_mod.CLINICAL_RELEASE_SCOPES

        # Scope self-promotion to CLINICAL_LOT_RELEASE or release_authorizing=True must fail closed
        rec_promo = topo_mod._mk_gate_receipt(
            gid,
            "LOT-PROMO-01",
            "D-Open-v2",
            scope="CLINICAL_LOT_RELEASE",
            extra={"release_authorizing": True, "promotion_authorized": True},
        )
        ad_promo = topo_mod.adapt_gate_envelope(rec_promo, topo)
        assert any("SCOPE_PROMOTION_BLOCKED" in v for v in ad_promo["scope_violations"]), ad_promo["scope_violations"]
        assert any("PROMOTION_AUTHORIZED_BLOCKED" in v for v in ad_promo["scope_violations"]), ad_promo["scope_violations"]
        assert ad_promo["release_authorizing"] is False

        # Generic "PASS" or foreign-gate verdict must fail closed
        rec_generic = topo_mod._mk_gate_receipt(gid, "LOT-GEN-01", "D-Open-v2", extra={"decision": "PASS", "verdict": "PASS"})
        ad_generic = topo_mod.adapt_gate_envelope(rec_generic, topo)
        assert any("INVALID_OR_FOREIGN_PASSING_VERDICT" in v for v in ad_generic["scope_violations"]), ad_generic["scope_violations"]

        rec_foreign = topo_mod._mk_gate_receipt(
            gid, "LOT-FOR-01", "D-Open-v2", extra={"decision": "PASS_GATE_38", "verdict": "PASS_GATE_38"}
        )
        ad_foreign = topo_mod.adapt_gate_envelope(rec_foreign, topo)
        assert any("INVALID_OR_FOREIGN_PASSING_VERDICT" in v for v in ad_foreign["scope_violations"]), ad_foreign["scope_violations"]

    # Sub-gate mapping check across all 13 Track-2 sub-gates with valid per-arm products + cross-arm rejection (HIGH-01)
    expected_subgates = {
        "GATE-46-FTO": ("GATE-46", "D-Open-v2"),
        "GATE-46-DOPEN": ("GATE-46", "D-Open-v2"),
        "GATE-46-OHAPLO": ("GATE-46", "ISLET1_OPEN_OHAPLO_V1"),
        "GATE-46-CUFF-OPEN": ("GATE-46", "D-Open-v2"),
        "GATE-46-CRISPR-OPEN": ("GATE-46", "D-Open-v2"),
        "GATE-47-4A-OPENV3": ("GATE-47", "D-Open-v2"),
        "GATE-47-FTO-2026": ("GATE-47", "D-Open-v2"),
        "GATE-48-OSH-AAV6": ("GATE-48", "D-Open-v2"),
        "GATE-48-OPENSWITCH2": ("GATE-48", "D-Open-v2"),
        "GATE-49-OPENFOKI-HET": ("GATE-49", "D-Open-v2"),
        "GATE-49-ZFP-OFFTARGET": ("GATE-49", "D-Open-v2"),
        "GATE-50-FOUNDRY-PROTOCOL": ("GATE-50", "D-Open-v2"),
        "GATE-50-MELD-ATG-CONSENT": ("GATE-50", "D-Open-v2"),
    }
    for sub, (parent, valid_pid) in expected_subgates.items():
        rec_sub = topo_mod._mk_gate_receipt(parent, "LOT-SUB-01", valid_pid, gate_source=sub)
        rec_sub.pop("gate_id")
        ad_sub = topo_mod.adapt_gate_envelope(rec_sub, topo)
        assert ad_sub["gate_id"] == parent
        assert ad_sub["scope_violations"] == [], f"{sub}: {ad_sub['scope_violations']}"

    # Cross-arm GATE-46 sub-gate laundering MUST fail closed (HIGH-01)
    bad_ohaplo_on_dopen = topo_mod._mk_gate_receipt("GATE-46", "LOT-SUB-BAD1", "D-Open-v2", gate_source="GATE-46-OHAPLO")
    ad_bad_ohaplo = topo_mod.adapt_gate_envelope(bad_ohaplo_on_dopen, topo)
    assert any("GATE-46_SUBGATE_ARM_MISMATCH" in v for v in ad_bad_ohaplo["scope_violations"])
    bad_dopen_on_onull = topo_mod._mk_gate_receipt("GATE-46", "LOT-SUB-BAD2", "O-Null-v2", gate_source="GATE-46-DOPEN")
    ad_bad_dopen = topo_mod.adapt_gate_envelope(bad_dopen_on_onull, topo)
    assert any("GATE-46_SUBGATE_ARM_MISMATCH" in v for v in ad_bad_dopen["scope_violations"])

    # Pre-lab non-authorizing boolean flags & omitted bank_qualified on GATE-48/49 MUST fail closed (HIGH-05)
    for flag_k in ("cleared", "qualified", "qualification_authorized", "archive_verified", "live_ledger_authenticated"):
        rec_fl = topo_mod._mk_gate_receipt("GATE-46", "LOT-PRELAB-FL", "D-Open-v2", extra={flag_k: False})
        ad_fl = topo_mod.adapt_gate_envelope(rec_fl, topo)
        assert any("PRELAB_NON_AUTHORIZING_FLAG_FALSE" in v for v in ad_fl["scope_violations"]), f"{flag_k} bypassed!"
    for bq_gid in ("GATE-48", "GATE-49"):
        rec_nobq = topo_mod._mk_gate_receipt(bq_gid, "LOT-NOBQ", "D-Open-v2")
        rec_nobq.pop("bank_qualified")
        ad_nobq = topo_mod.adapt_gate_envelope(rec_nobq, topo)
        assert any(f"{bq_gid}_BANK_QUALIFIED_REQUIRED_TRUE" in v for v in ad_nobq["scope_violations"])

    # MEDIUM-01: Non-passing first decision key alongside passing verdict MUST NOT skip domain/stop-list firewalls
    rec_m01 = topo_mod._mk_gate_receipt(
        "GATE-46",
        "LOT-M01",
        "D-Open-v2",
        extra={
            "decision": "FAIL_HIDDEN",
            "verdict": "PASS_GATE_46_FTO_AND_POLYMER_CLEARANCE",
            "design_a_exposed": True,
            "hard_stops": ["STOP_HIDDEN"],
        },
    )
    ad_m01 = topo_mod.adapt_gate_envelope(rec_m01, topo)
    assert any("CONTRADICTORY_DECISION_FIELDS" in v for v in ad_m01["scope_violations"])
    assert any("GATE-46_DESIGN_A_FIREWALL_VIOLATION" in v for v in ad_m01["scope_violations"])
    assert any("CONTAINS_HARD_STOPS" in v for v in ad_m01["scope_violations"])

    # On-disk pre-lab Track-2 receipts MUST all be release_authorizing=False and NEVER pass a release bundle
    for receipt_path in (R69_PATH, WS7_PATH, WAVE_PATH):
        payload = json.loads(receipt_path.read_text(encoding="utf-8"))
        assert payload["release_authorizing"] is False
    ws6_payload = json.loads(WS6_PATH.read_text(encoding="utf-8"))
    ws6_lead = ws6_payload["geometry4_compact_and_winners"]["lead_spec_summary"]
    assert "HELD" in str(ws6_lead["aggregate_device_status"]).upper()
    assert ws6_lead["passes_assembled_stack_full_gate"] is False
    assert ws6_payload["geometry4_compact_and_winners"]["promoted_sole_buildable_lead"] is None

    # Pre-lab held verdicts MUST NOT pass
    held_verdicts = [
        ("GATE-46", "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING"),
        ("GATE-46", "STAGE0_POLYMER_PHYSICS_PRECHECK_NON_AUTHORIZING"),
        ("GATE-47", "CANDIDATE_LEAD_HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_05_PRESSURE_ENVELOPE"),
        ("GATE-48", "HELD_OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY"),
        ("GATE-49", "HELD_PENDING_STAGE0_RECOVERY_BACKGROUND_JOINT_COVERAGE_AND_ENDPOINT_QUALIFICATION"),
        ("GATE-50", "HOLD_UNEARNED_WAVE2_BIOLOGIC_GY041"),
    ]
    for gid, held_v in held_verdicts:
        rec_h = topo_mod._mk_gate_receipt(gid, "LOT-HELD-01", "D-Open-v2", extra={"decision": held_v, "verdict": held_v, "pass": False})
        ad_h = topo_mod.adapt_gate_envelope(rec_h, topo)
        assert ad_h["decision_passes"] is False, f"{gid} held verdict {held_v!r} must never pass"


def test_04_all_6_open_arms_shadow_bundles_and_bidirectional_firewalls() -> None:
    """All 6 Open Track arms evaluate cleanly in shadow mode while strictly enforcing Track-1/Track-2 & domain firewalls."""
    topo_mod = _load_topo_mod("openislet_topo_iip0079_t04")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    open_cases = [
        ("Open-S", "D-Open-v2", "R4-Open"),
        ("Open-S", "D-Open-v2", "4A-OpenV3"),
        ("Open-N", "O-Null-v2", "R2-Open"),
        ("Open-C", "X-Open-v2", "R3P-Open"),
        ("Open-M", "ISLET1_OPEN_OHAPLO_V1", "R3P-Open"),
        ("O-miR-Open", "O-miR-Open", "R2-Open"),
        ("O-miR-Open", "O-miR-Open", "4A-OpenV3"),
        ("Arm-Z-Open-EP", "Arm-Z-Open-EP", "4A-OpenV3"),
    ]
    for arm, pid, rt in open_cases:
        lot = f"LOT-OPEN-{arm}-{rt}"
        req = topo_mod.compute_required_gates(topo, arm_code=arm, route_id=rt)["required_gates"]
        g_recs = [topo_mod._mk_gate_receipt(g, lot, pid, route_id=rt) for g in req]
        # Verify passive routes do NOT fabricate 4A-OpenV3 hardware fields (CRITICAL-01)
        if rt != "4A-OpenV3":
            for r in g_recs:
                if r["gate_id"] == "GATE-47":
                    assert "g47_02_empirical_perifusion_passed" not in r
                    assert r["fto_2026_counsel_signed_off"] is True
        ev = topo_mod.evaluate_release_bundle(
            {"lot_id": lot, "arm_code": arm, "product_id": pid, "route_id": rt, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": g_recs},
            topo,
        )
        assert ev["shadow_bundle_consistent"] is True, f"{arm}/{rt} failed: {ev['hard_violations']} | {ev['hold_reasons']}"
        assert ev["release_authorizing"] is False
        assert ev["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
        assert ev["live_odds_delta_pp"] == 0.0

        # Order invariance
        ev_rev = topo_mod.evaluate_release_bundle(
            {"lot_id": lot, "arm_code": arm, "product_id": pid, "route_id": rt, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": list(reversed(g_recs))},
            topo,
        )
        assert ev_rev["bundle_evaluation_sha256"] == ev["bundle_evaluation_sha256"]

    # CRITICAL-01 & HIGH-03: GATE-47 passive vs 4A-OpenV3 route/sub-gate & status enforcement
    # (a) O-miR-Open on passive R2-Open MUST require GATE-47 (for GATE-47-FTO-2026) and accept GATE-47-FTO-2026
    req_omir_r2 = topo_mod.compute_required_gates(topo, arm_code="O-miR-Open", route_id="R2-Open")["required_gates"]
    assert "GATE-47" in req_omir_r2
    omir_fto_recs = [topo_mod._mk_gate_receipt(g, "LOT-OMIR-FTO", "O-miR-Open", route_id="R2-Open") for g in req_omir_r2 if g != "GATE-47"]
    omir_fto_recs.append(topo_mod._mk_gate_receipt("GATE-47", "LOT-OMIR-FTO", "O-miR-Open", gate_source="GATE-47-FTO-2026"))
    ev_omir_fto = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-OMIR-FTO", "arm_code": "O-miR-Open", "product_id": "O-miR-Open", "route_id": "R2-Open", "bank_id": "BANK-O-miR-Open", "gate_receipts": omir_fto_recs},
        topo,
    )
    assert ev_omir_fto["shadow_bundle_consistent"] is True, ev_omir_fto["hard_violations"]

    # (b) Passive route MUST reject GATE-47-4A-OPENV3 sub-gate
    req_s_r4 = topo_mod.compute_required_gates(topo, arm_code="Open-S", route_id="R4-Open")["required_gates"]
    s_passive_hw = [topo_mod._mk_gate_receipt(g, "LOT-S-PASHW", "D-Open-v2", route_id="R4-Open") for g in req_s_r4 if g != "GATE-47"]
    s_passive_hw.append(topo_mod._mk_gate_receipt("GATE-47", "LOT-S-PASHW", "D-Open-v2", gate_source="GATE-47-4A-OPENV3"))
    ev_passive_hw = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-S-PASHW", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_passive_hw},
        topo,
    )
    assert not ev_passive_hw["shadow_bundle_consistent"]
    assert any("GATE-47_4A_OPENV3_SUBGATE_FORBIDDEN_ON_PASSIVE_ROUTE" in v for v in ev_passive_hw["hard_violations"])

    # (c) 4A-OpenV3 MUST reject passive GATE-47 (omitted hardware), PENDING status, None lead, and single sub-gate alone;
    #     and MUST pass dual-slot (GATE-47-FTO-2026 + GATE-47-4A-OPENV3) order-invariantly
    req_s_4a = topo_mod.compute_required_gates(topo, arm_code="Open-S", route_id="4A-OpenV3")["required_gates"]
    s_4a_nohw = [topo_mod._mk_gate_receipt(g, "LOT-4A-NOHW", "D-Open-v2", route_id="R4-Open") for g in req_s_4a]
    ev_4a_nohw = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-4A-NOHW", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "4A-OpenV3", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_4a_nohw},
        topo,
    )
    assert not ev_4a_nohw["shadow_bundle_consistent"]
    assert any("GATE-47_G47_02_EMPIRICAL_PERIFUSION_NOT_PASSED" in v for v in ev_4a_nohw["hard_violations"])
    assert any("GATE-47_ASSEMBLED_STACK_FULL_GATE_NOT_PASSED" in v for v in ev_4a_nohw["hard_violations"])

    s_4a_pend = [topo_mod._mk_gate_receipt(g, "LOT-4A-PEND", "D-Open-v2", route_id="4A-OpenV3") for g in req_s_4a]
    for r in s_4a_pend:
        if r["gate_id"] == "GATE-47":
            r["aggregate_device_status"] = "PENDING_G47_02_EMPIRICAL_PERIFUSION_NON_AUTHORIZING"
            r["promoted_sole_buildable_lead"] = None
    ev_4a_pend = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-4A-PEND", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "4A-OpenV3", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_4a_pend},
        topo,
    )
    assert not ev_4a_pend["shadow_bundle_consistent"]
    assert any("GATE-47_AGGREGATE_DEVICE_STATUS_HELD_OR_INVALID" in v for v in ev_4a_pend["hard_violations"])
    assert any("GATE-47_PROMOTED_SOLE_BUILDABLE_LEAD_INVALID" in v for v in ev_4a_pend["hard_violations"])

    s_4a_fto_only = [topo_mod._mk_gate_receipt(g, "LOT-4A-FTOONLY", "D-Open-v2", route_id="4A-OpenV3") for g in req_s_4a if g != "GATE-47"]
    s_4a_fto_only.append(topo_mod._mk_gate_receipt("GATE-47", "LOT-4A-FTOONLY", "D-Open-v2", gate_source="GATE-47-FTO-2026"))
    ev_4a_fto_only = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-4A-FTOONLY", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "4A-OpenV3", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_4a_fto_only},
        topo,
    )
    assert not ev_4a_fto_only["shadow_bundle_consistent"]
    assert "MISSING_REQUIRED_GATE: GATE-47-4A-OPENV3" in ev_4a_fto_only["hold_reasons"]

    s_4a_dual = list(s_4a_fto_only) + [topo_mod._mk_gate_receipt("GATE-47", "LOT-4A-FTOONLY", "D-Open-v2", gate_source="GATE-47-4A-OPENV3")]
    ev_4a_dual_1 = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-4A-FTOONLY", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "4A-OpenV3", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_4a_dual},
        topo,
    )
    ev_4a_dual_2 = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-4A-FTOONLY", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "4A-OpenV3", "bank_id": "BANK-D-Open-v2", "gate_receipts": list(reversed(s_4a_dual))},
        topo,
    )
    assert ev_4a_dual_1["shadow_bundle_consistent"] is True
    assert ev_4a_dual_1["bundle_evaluation_sha256"] == ev_4a_dual_2["bundle_evaluation_sha256"]

    # CRITICAL-02: GATE-48 3-site unoccupied bypass, MHC-I+ DivGuard laundering, diploid_occupancy, dup list
    g48_unocc = topo_mod._mk_gate_receipt(
        "GATE-48",
        "LOT-G48-UNOCC",
        "O-Null-v2",
        extra={
            "diploid_occupancy": {
                "OSH-1a": "OSH1_Switch1",
                "OSH-1b": "OSH1_VTCN1",
                "OSH-2a": "OSH2_Switch2_C_Cterm",
                "OSH-2b": "unoccupied",
            }
        },
    )
    ad_g48_unocc = topo_mod.adapt_gate_envelope(g48_unocc, topo)
    assert any("GATE-48_3SITE_UNOCCUPIED_SITE_MARKER_BLOCKED" in v for v in ad_g48_unocc["scope_violations"])

    g48_divguard_mhci = topo_mod._mk_gate_receipt(
        "GATE-48",
        "LOT-G48-DIV",
        "D-Open-v2",
        extra={
            "occupied_sites": {
                "OSH-1a": "OSH1_Switch1",
                "OSH-1b": "OSH1_IL1RN",
                "OSH-2a": "OSH2_Switch2_C_Cterm",
                "OSH-2b": "OSH2_DivGuard_ONullOnly",
            }
        },
    )
    ad_g48_div = topo_mod.adapt_gate_envelope(g48_divguard_mhci, topo)
    assert any("GATE-48_NON_CANONICAL_DIPLOID_SITE_CONSTRUCT" in v for v in ad_g48_div["scope_violations"])

    g48_duplist = topo_mod._mk_gate_receipt(
        "GATE-48",
        "LOT-G48-DUP",
        "D-Open-v2",
        extra={"occupied_sites": ["OSH-1a", "OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"]},
    )
    ad_g48_dup = topo_mod.adapt_gate_envelope(g48_duplist, topo)
    assert any("GATE-48_OCCUPIED_SITES_INCOMPLETE_OR_INVALID" in v for v in ad_g48_dup["scope_violations"])

    g48_valid_onull = topo_mod._mk_gate_receipt(
        "GATE-48",
        "LOT-G48-OK",
        "O-Null-v2",
        extra={
            "diploid_occupancy": {
                "OSH-1a": "OSH1_Switch1",
                "OSH-1b": "OSH1_VTCN1",
                "OSH-2a": "OSH2_Switch2_D_Cterm_DEVDGGSP",
                "OSH-2b": "OSH2_DivGuard_ONullOnly",
            }
        },
    )
    assert topo_mod.adapt_gate_envelope(g48_valid_onull, topo)["scope_violations"] == []

    # HIGH-01: GATE-46 drug/fallback/BLK/ccl22_activated firewalls
    g46_smuggle = topo_mod._mk_gate_receipt(
        "GATE-46",
        "LOT-G46-SMUG",
        "D-Open-v2",
        extra={
            "small_molecule_drugs": ["deucravacitinib"],
            "contingency_fallback_gates": ["GATE-41"],
            "uses_bms_deucravacitinib": True,
            "uses_tmtd_alginate_spheres": True,
            "ccl22_activated": True,
        },
    )
    ad_g46_smug = topo_mod.adapt_gate_envelope(g46_smuggle, topo)
    assert any("GATE-46_SMALL_MOLECULE_DRUGS_FORBIDDEN" in v for v in ad_g46_smug["scope_violations"])
    assert any("GATE-46_DISALLOWED_CONTINGENCY_FALLBACK_GATES" in v for v in ad_g46_smug["scope_violations"])
    assert any("GATE-46_FORBIDDEN_BLOCKLIST_FLAG_USES_BMS_DEUCRAVACITINIB" in v for v in ad_g46_smug["scope_violations"])
    assert any("GATE-46_FORBIDDEN_BLOCKLIST_FLAG_USES_TMTD_ALGINATE_SPHERES" in v for v in ad_g46_smug["scope_violations"])
    assert any("GATE-46_CCL22_UNCLEARED_PENDING_COUNSEL" in v for v in ad_g46_smug["scope_violations"])

    # HIGH-04: GATE-49 conflicting FokI variant, CoDA ZFP chassis, integrating plasmid DNA
    g49_shadow = topo_mod._mk_gate_receipt(
        "GATE-49",
        "LOT-G49-SHAD",
        "D-Open-v2",
        extra={
            "openfoki_variant": "OpenFokI-Het-v2",
            "zfp_chassis_id": "CoDA_OPEN_6F_ZFP",
            "delivery_modality": "integrating_plasmid_dna",
        },
    )
    ad_g49_shad = topo_mod.adapt_gate_envelope(g49_shadow, topo)
    assert any("GATE-49_CONFLICTING_OR_FORBIDDEN_EDITOR_ALIAS" in v for v in ad_g49_shad["scope_violations"])
    assert any("GATE-49_ZFP_CHASSIS_NOT_MODULAR_6F_PRESELECTION" in v for v in ad_g49_shad["scope_violations"])
    assert any("GATE-49_DISALLOWED_DELIVERY_MODALITY" in v for v in ad_g49_shad["scope_violations"])

    # MEDIUM-03: Non-canonical casing of arm_code & route_id MUST fail closed
    with pytest.raises(ValueError, match="Non-canonical arm_code casing"):
        topo_mod.compute_required_gates(topo, arm_code="open-s", route_id="R4-Open")
    req_bad_rt_case = topo_mod.compute_required_gates(topo, arm_code="Open-S", route_id="r4-open")
    assert any("NON_CANONICAL_ROUTE_ID_CASING_REJECTED" in v for v in req_bad_rt_case["violations"])
    ev_bad_case = topo_mod.evaluate_release_bundle(
        {
            "lot_id": "LOT-BADCASE",
            "arm_code": "open-s",
            "product_id": "D-Open-v2",
            "route_id": "r4-open",
            "bank_id": "BANK-D-Open-v2", "gate_receipts": [topo_mod._mk_gate_receipt(g, "LOT-BADCASE", "D-Open-v2", route_id="R4-Open") for g in req_s_r4],
        },
        topo,
    )
    assert not ev_bad_case["shadow_bundle_consistent"]
    assert any("NON_CANONICAL_ARM_CODE_CASING_REJECTED" in v for v in ev_bad_case["hard_violations"])
    assert any("NON_CANONICAL_ROUTE_ID_CASING_REJECTED" in v for v in ev_bad_case["hard_violations"])

    # Track 2 v2 alias resolution (D-Open-v2 -> Open-S, O-Null-v2 -> Open-N, X-Open-v2 -> Open-C, O-Haplo -> Open-M)
    for alias, canon in [("D-Open-v2", "Open-S"), ("O-Null-v2", "Open-N"), ("X-Open-v2", "Open-C"), ("O-Haplo", "Open-M")]:
        req_alias = topo_mod.compute_required_gates(topo, arm_code=alias, route_id="R3P-Open")
        req_canon = topo_mod.compute_required_gates(topo, arm_code=canon, route_id="R3P-Open")
        assert req_alias["arm_code"] == canon
        assert req_alias["required_gates"] == req_canon["required_gates"]

    # Pre-G48-08 allogeneic R4-Open MUST be rejected on all 5 allogeneic Open Track arms
    for allo_arm, pid in [
        ("Open-N", "O-Null-v2"),
        ("Open-C", "X-Open-v2"),
        ("Open-M", "ISLET1_OPEN_OHAPLO_V1"),
        ("O-miR-Open", "O-miR-Open"),
        ("Arm-Z-Open-EP", "Arm-Z-Open-EP"),
    ]:
        req_r4 = topo_mod.compute_required_gates(topo, arm_code=allo_arm, route_id="R4-Open")
        assert any("ROUTE_NOT_ALLOWED_FOR_ARM" in v for v in req_r4["violations"]), f"{allo_arm} allowed R4-Open!"

    # Open-C (X-Open-v2) MUST reject GATE-46 without Kyoto/CiRA licence executed
    req_c = topo_mod.compute_required_gates(topo, arm_code="Open-C", route_id="R3P-Open")["required_gates"]
    recs_c_nolic = [topo_mod._mk_gate_receipt(g, "LOT-C-NOLIC", "X-Open-v2") for g in req_c]
    for r in recs_c_nolic:
        if r["gate_id"] == "GATE-46":
            r["kyoto_cira_licence_executed"] = False
    ev_c_nolic = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-C-NOLIC", "arm_code": "Open-C", "product_id": "X-Open-v2", "route_id": "R3P-Open", "bank_id": "BANK-X-Open-v2", "gate_receipts": recs_c_nolic},
        topo,
    )
    assert not ev_c_nolic["shadow_bundle_consistent"]
    assert any("KYOTO_CIRA_LICENCE" in v for v in ev_c_nolic["hard_violations"])

    # GATE-49 MUST reject US-held OpenFokI-Het-v2 / Het-v3
    req_s = topo_mod.compute_required_gates(topo, arm_code="Open-S", route_id="R4-Open")["required_gates"]
    recs_hetv2 = [topo_mod._mk_gate_receipt(g, "LOT-HETV2", "D-Open-v2") for g in req_s]
    for r in recs_hetv2:
        if r["gate_id"] == "GATE-49":
            r["governed_editor_id"] = "OpenFokI-Het-v2"
    ev_hetv2 = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-HETV2", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open", "bank_id": "BANK-D-Open-v2", "gate_receipts": recs_hetv2},
        topo,
    )
    assert not ev_hetv2["shadow_bundle_consistent"]
    assert any("GOVERNED_EDITOR_NOT_OPENFOKI_HET_V1" in v for v in ev_hetv2["hard_violations"])

    # GATE-50 MUST reject generic ATG (even when active=False), unearned pre-GATE-49 lift (even when g49_emp=True),
    # GY-041 biologics, and MELD-ATG without optional_module + GATE-30; and PASS when properly coupled (HIGH-02)
    recs_atg_bad = [topo_mod._mk_gate_receipt(g, "LOT-ATGBAD", "D-Open-v2", route_id="R4-Open") for g in req_s]
    for r in recs_atg_bad:
        if r["gate_id"] == "GATE-50":
            r["thymoglobuline_meld_atg_active"] = True
            r["regimen_id"] = "GENERIC_RABBIT_ATG_SUBSTITUTE"
            r["gate49_empirical_qualified"] = True
            r["pre_gate49_editor_lift_pp"] = 1.25
            r["claimed_biologics"] = ["SHIELD_v3_Fab"]
    ev_atg_bad = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-ATGBAD", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open", "bank_id": "BANK-D-Open-v2", "gate_receipts": recs_atg_bad},
        topo,
    )
    assert not ev_atg_bad["shadow_bundle_consistent"]
    assert any("GATE-50_THYMOGLOBULINE_REGIMEN_ID_INVALID" in v for v in ev_atg_bad["hard_violations"])
    assert any("GATE-50_PRE_GATE49_NONZERO_EDITOR_LIFT_BLOCKED" in v for v in ev_atg_bad["hard_violations"])
    assert any("GATE-50_GY041_BLOCKED_BIOLOGIC_REJECTED" in v for v in ev_atg_bad["hard_violations"])
    assert any("GATE-50_GATE30_ATG_XREACT_NOT_PASSED" in v for v in ev_atg_bad["hard_violations"])
    assert any("GATE-50_MELD_ATG_ACTIVE_WITHOUT_OPTIONAL_MODULE_MELD_ATG_THYMOGLOBULINE" in v for v in ev_atg_bad["hard_violations"])
    assert any("GATE-50_MELD_ATG_ACTIVE_MISSING_MANDATORY_GATE-30_ATG_XREACT" in v for v in ev_atg_bad["hard_violations"])

    ad_g50_gen_false = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-50",
            "LOT-G50-GENF",
            "D-Open-v2",
            extra={"thymoglobuline_meld_atg_active": False, "regimen_id": "GENERIC_RABBIT_ATG_BIOSIMILAR"},
        ),
        topo,
    )
    assert any("GATE-50_UNDECLARED_OR_GENERIC_REGIMEN_ID_BLOCKED" in v for v in ad_g50_gen_false["scope_violations"])

    # Stage-2 HIGH-02: GATE-47 omitted lead, held-substring lead, modeled QUALIFIED_* status, & PASS_GATE47_4A_OPENV3 without hardware
    s_4a_nolead = [topo_mod._mk_gate_receipt(g, "LOT-4A-NOLEAD", "D-Open-v2", route_id="4A-OpenV3") for g in req_s_4a]
    for r in s_4a_nolead:
        if r["gate_id"] == "GATE-47":
            r.pop("promoted_sole_buildable_lead", None)
    ev_4a_nolead = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-4A-NOLEAD", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "4A-OpenV3", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_4a_nolead},
        topo,
    )
    assert not ev_4a_nolead["shadow_bundle_consistent"]
    assert any("GATE-47_PROMOTED_SOLE_BUILDABLE_LEAD_INVALID" in v for v in ev_4a_nolead["hard_violations"])

    ad_47_held_lead = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-47",
            "LOT-47-HL",
            "D-Open-v2",
            route_id="4A-OpenV3",
            extra={
                "promoted_sole_buildable_lead": "CANDIDATE_WIN_A_POSG_HELD",
                "aggregate_device_status": "QUALIFIED_MODELED_ONLY_PRELAB",
            },
        ),
        topo,
    )
    assert any("GATE-47_PROMOTED_SOLE_BUILDABLE_LEAD_INVALID" in v for v in ad_47_held_lead["scope_violations"])
    assert any("GATE-47_AGGREGATE_DEVICE_STATUS_HELD_OR_INVALID" in v for v in ad_47_held_lead["scope_violations"])

    ad_47_verdict_nohw = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-47",
            "LOT-47-VNOHW",
            "D-Open-v2",
            route_id="R4-Open",
            extra={"decision": "PASS_GATE47_4A_OPENV3", "verdict": "PASS_GATE47_4A_OPENV3"},
        ),
        topo,
    )
    assert any("GATE-47_G47_02_EMPIRICAL_PERIFUSION_NOT_PASSED" in v for v in ad_47_verdict_nohw["scope_violations"])

    s_pas_v4a = [topo_mod._mk_gate_receipt(g, "LOT-PAS-V4A", "D-Open-v2", route_id="R4-Open") for g in req_s_r4 if g != "GATE-47"]
    s_pas_v4a.append(
        topo_mod._mk_gate_receipt(
            "GATE-47",
            "LOT-PAS-V4A",
            "D-Open-v2",
            route_id="4A-OpenV3",
            extra={"decision": "PASS_GATE47_4A_OPENV3", "verdict": "PASS_GATE47_4A_OPENV3"},
        )
    )
    ev_pas_v4a = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-PAS-V4A", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open", "bank_id": "BANK-D-Open-v2", "gate_receipts": s_pas_v4a},
        topo,
    )
    assert not ev_pas_v4a["shadow_bundle_consistent"]
    assert any("GATE-47_4A_OPENV3_VERDICT_FORBIDDEN_ON_PASSIVE_ROUTE" in v for v in ev_pas_v4a["hard_violations"])

    # Stage-2 MEDIUM-01: GATE-48 occupied_sites_count=3 & alias product_id="Open-S" diploid validation
    ad_48_cnt3 = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-48",
            "LOT-48-CNT3",
            "Open-S",
            extra={
                "occupied_sites_count": 3,
                "total_targeted_single_copy_insertions": 3,
                "diploid_occupancy": {
                    "OSH-1a": "GARBAGE",
                    "OSH-1b": "GARBAGE",
                    "OSH-2a": "GARBAGE",
                    "OSH-2b": "OSH2_DivGuard",
                },
            },
        ),
        topo,
    )
    assert any("GATE-48_INVALID_4SITE_COUNT" in v for v in ad_48_cnt3["scope_violations"])
    assert any("GATE-48_NON_CANONICAL_DIPLOID_SITE_CONSTRUCT" in v for v in ad_48_cnt3["scope_violations"])

    # Stage-2 MEDIUM-02: GATE-49 CoDA_6F_ZFP, CRISPR/SpCas9, & Q531R blocked in declared_constructs
    ad_49_s2 = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-49",
            "LOT-49-S2",
            "D-Open-v2",
            extra={"declared_constructs": ["CoDA_6F_ZFP", "SpCas9_HiFi", "OpenFokI_Q531R"]},
        ),
        topo,
    )
    assert sum("GATE-49_FORBIDDEN_US_HELD_OR_BLOCKED_CONSTRUCT" in v for v in ad_49_s2["scope_violations"]) == 3

    # Stage-2 HIGH-03: GATE-50 expanded GY-041 candidate/alias stems rejected
    ad_50_gy041 = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-50",
            "LOT-50-GY41",
            "D-Open-v2",
            extra={"claimed_biologics": ["SHIELD_Fab4", "t01_seq8_V2_LoopPack", "NOXA_KO", "CD64t_FcR", "E197Clamp_H_Y33R"]},
        ),
        topo,
    )
    assert sum("GATE-50_GY041_BLOCKED_BIOLOGIC_REJECTED" in v for v in ad_50_gy041["scope_violations"]) == 5

    # Stage-2 LOW-01: GATE-45 decision="FAIL_HIDDEN" + passing verdict still triggers quantitative checks
    ad_45_m01 = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-45",
            "LOT-45-M01",
            "ISLET1_DESIGN_B_V090",
            extra={
                "decision": "FAIL_HIDDEN",
                "verdict": "PASS_DEBRIS_RECALL_FULL_CREDIT",
                "unrelated_recall_preserved": False,
                "debris_recall_l95_suppressed_frac": 0.10,
            },
        ),
        topo,
    )
    assert any("GATE-45_UNRELATED_RECALL_NOT_PRESERVED" in v for v in ad_45_m01["scope_violations"])
    assert any("GATE-45_DEBRIS_RECALL_L95_BELOW_0P70_OR_INVALID" in v for v in ad_45_m01["scope_violations"])

    # A synthetic GATE-49 result cannot satisfy the GATE-50 empirical check.
    recs_s_g49_syn = [topo_mod._mk_gate_receipt(g, "LOT-G49-SYN", "D-Open-v2", route_id="R4-Open") for g in req_s]
    for r in recs_s_g49_syn:
        if r["gate_id"] == "GATE-49":
            r["evidence_tier"] = "SYNTHETIC_FIXTURE"
        elif r["gate_id"] == "GATE-50":
            r["gate49_empirical_qualified"] = True
    ev_g49_syn = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-G49-SYN", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open", "bank_id": "BANK-D-Open-v2", "gate_receipts": recs_s_g49_syn},
        topo,
    )
    assert not ev_g49_syn["shadow_bundle_consistent"]
    assert any("GATE-50_CLAIMS_GATE49_EMPIRICAL_QUALIFIED_WITHOUT_PASSING_GATE-49" in v for v in ev_g49_syn["hard_violations"])

    # Bidirectional Track-1 <-> Track-2 firewall:
    # (a) Reference Track Arm A rejects GATE-46..50
    req_a = topo_mod.compute_required_gates(topo, arm_code="A", route_id="R1")["required_gates"]
    for t2g in ("GATE-46", "GATE-47", "GATE-48", "GATE-49", "GATE-50"):
        recs_a = [topo_mod._mk_gate_receipt(g, "LOT-A-T2", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
        recs_a.append(topo_mod._mk_gate_receipt(t2g, "LOT-A-T2", "ISLET1_DESIGN_A_V080_REF"))
        ev_a = topo_mod.evaluate_release_bundle(
            {"lot_id": "LOT-A-T2", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_a},
            topo,
        )
        assert not ev_a["shadow_bundle_consistent"]
        assert any(f"FORBIDDEN_GATE_FOR_ARM_A: {t2g}" in v for v in ev_a["hard_violations"])

    # (b) Open Track Arm Open-N rejects Track-1 BMS Deucravacitinib (GATE-41), CD47 (GATE-51), GATE-33, GATE-35/36/42 (MEDIUM-04)
    req_n = topo_mod.compute_required_gates(topo, arm_code="Open-N", route_id="R2-Open")["required_gates"]
    for t1g in ("GATE-41", "GATE-51", "GATE-33", "GATE-35", "GATE-36", "GATE-42"):
        recs_n = [topo_mod._mk_gate_receipt(g, "LOT-N-T1", "O-Null-v2", route_id="R2-Open") for g in req_n]
        recs_n.append(topo_mod._mk_gate_receipt(t1g, "LOT-N-T1", "O-Null-v2"))
        ev_n = topo_mod.evaluate_release_bundle(
            {"lot_id": "LOT-N-T1", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": recs_n},
            topo,
        )
        assert not ev_n["shadow_bundle_consistent"]
        assert any(f"FORBIDDEN_GATE_FOR_ARM_Open-N: {t1g}" in v for v in ev_n["hard_violations"])

    # (c) Arm-Z-Open-EP omitting GATE-37 holds with MISSING_REQUIRED_GATE: GATE-37
    req_z = topo_mod.compute_required_gates(topo, arm_code="Arm-Z-Open-EP", route_id="4A-OpenV3")["required_gates"]
    assert "GATE-37" in req_z
    recs_z_no37 = [topo_mod._mk_gate_receipt(g, "LOT-Z-NO37", "Arm-Z-Open-EP") for g in req_z if g != "GATE-37"]
    ev_z_no37 = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-Z-NO37", "arm_code": "Arm-Z-Open-EP", "product_id": "Arm-Z-Open-EP", "route_id": "4A-OpenV3", "bank_id": "BANK-Arm-Z-Open-E", "gate_receipts": recs_z_no37},
        topo,
    )
    assert not ev_z_no37["shadow_bundle_consistent"]
    assert "MISSING_REQUIRED_GATE: GATE-37" in ev_z_no37["hold_reasons"]


def test_05_zero_lims_touch_manifest_pin_and_dec161_provenance() -> None:
    """Confirm Zero-LIMS-Touch SHA pins, registry sync, manifest pin, community provenance, and DEC-161 log."""
    assert _sha256_file(ROOT / "scripts" / "wetlab_contract.py") == EXPECTED_WETLAB_CONTRACT_SHA256
    # The historical ranker is evidenced by the unchanged contemporary replay.
    archive = ROOT / "data/extracted/iip0078_pw_base_scale_rank_invariance_v0.9.1.json"
    assert _sha256_file(archive) == "f0540c6bc0dd7290d5d2ee023828faffa1399dd7424bf7abf837560d6f31d590"
    assert json.loads(archive.read_bytes())["rank_islet1_stacks_sha256"] == ARCHIVED_RANK_SCRIPT_SHA256
    assert _sha256_file(ROOT / "scripts" / "rank_islet1_stacks.py") == EXPECTED_RANK_SCRIPT_SHA256

    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    reg = json.loads(REG_PATH.read_text(encoding="utf-8"))
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))

    assert reg["counts"]["stage0_shadow_topology_gates_count"] == 27
    assert reg["counts"]["stage0_shadow_topology_arms_count"] == 12
    assert "IIP-0079" in topo["community_iip_provenance_registry"]["merged_iips"]
    assert "tests/test_iip0079_master_gate_topology_coverage.py" in manifest.get("artifacts", {})

    # CRITICAL-03 guard: ISLET-1-BLUEPRINT.md must never be clobbered to `783` arms on the master topology line
    bp_path = ROOT / "ISLET-1-BLUEPRINT.md"
    if bp_path.exists():
        bp_text = bp_path.read_text(encoding="utf-8")
        assert "`27` total gates across `12` published arms" in bp_text
        assert "`27` total gates across `783` arms" not in bp_text

    # MEDIUM-02 guard: stage0_decision_tree_v1.json includes GATE-46..52 & DEC-161+
    dt_path = ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json"
    if dt_path.exists():
        dt = json.loads(dt_path.read_text(encoding="utf-8"))
        w67 = dt["stage0_wave6_wave7_and_master_gate_topology_v0_9_1_dec150"]
        dec_str = str(w67["latest_amendment_decision_id"])
        assert dec_str.startswith("DEC-") and int(dec_str.split("-")[1]) >= 161
        assert w67["total_registered_gates"] == 27
        assert w67["total_published_arms"] == 12
        for g_exp in ("GATE-46", "GATE-47", "GATE-48", "GATE-49", "GATE-50", "GATE-51", "GATE-52"):
            assert any(item.startswith(f"{g_exp} ") for item in w67["registered_companion_gates_wave6_to_postwave7"])

    if DECISIONS_LOG.exists():
        log_text = DECISIONS_LOG.read_text(encoding="utf-8")
        assert "## DEC-161 —" in log_text
        assert "IIP-0079" in log_text


def test_gate30_atg_xreact_parent_and_consent_binding() -> None:
    """Preserve the optional WS7 declaration check and bind the IIP-0042 subgate to consent."""
    topo_mod = _load_topo_mod("openislet_master_consent")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    req_s_atg = topo_mod.compute_required_gates(
        topo, arm_code="Open-S", route_id="R4-Open", optional_modules=["MELD_ATG_THYMOGLOBULINE"]
    )["required_gates"]
    assert "GATE-30" in req_s_atg
    recs_s_atg = [topo_mod._mk_gate_receipt(g, "LOT-S-ATGOK", "D-Open-v2", route_id="R4-Open") for g in req_s_atg]
    for r in recs_s_atg:
        if r["gate_id"] == "GATE-50":
            r["thymoglobuline_meld_atg_active"] = True
            r["regimen_id"] = topo_mod.TRACK2_THYMOGLOBULINE_CANONICAL_REGIMEN_ID
            r["declared_drug"] = "Thymoglobuline_rATG_1day_0p5mgkg_MELD_ATG_biosimilar_substitution_held"
            r["gate30_atg_xreact_passed"] = True
    bundle = {
        "lot_id": "LOT-S-ATGOK", "arm_code": "Open-S", "product_id": "D-Open-v2", "route_id": "R4-Open",
        "optional_modules": ["MELD_ATG_THYMOGLOBULINE"], "bank_id": "BANK-D-Open-v2", "gate_receipts": recs_s_atg,
    }
    flag_only = topo_mod.evaluate_release_bundle(bundle, topo)
    assert "GATE-30_MISSING_ATG_XREACT_RESULT" in flag_only["hard_violations"]

    # Bind both receipts to the complete, unchanged output of the owner's existing synthetic self-test.
    spec = importlib.util.spec_from_file_location(
        "iip0042_for_master", ROOT / "scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py",
    )
    assert spec and spec.loader
    owner = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = owner
    spec.loader.exec_module(owner)
    result = owner.evaluate_gate30_atg_xreact({
        "controls": owner.build_valid_xreact_controls(),
        "lots": [owner.build_valid_xreact_lot("LOT-A"), owner.build_valid_xreact_lot("LOT-B")],
    })
    canonical = json.dumps(result, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    component = topo_mod.adapt_gate30_atg_xreact(result)
    assert component["decision_passes"] is True and component["release_authorizing"] is False
    assert component["producer_output_sha256"] == digest
    with pytest.raises(ValueError, match="subgate evidence only"):
        topo_mod.adapt_gate_envelope(result, topo)

    parent = next(r for r in recs_s_atg if r["gate_id"] == "GATE-30")
    consent = next(r for r in recs_s_atg if r["gate_id"] == "GATE-50")
    parent.update(gate30_atg_xreact_result=result, gate30_atg_xreact_sha256=digest)
    consent["gate30_atg_xreact_sha256"] = digest
    ev_s_atg_ok = topo_mod.evaluate_release_bundle(bundle, topo)
    assert ev_s_atg_ok["shadow_bundle_consistent"] is True, ev_s_atg_ok["hard_violations"]
    assert ev_s_atg_ok["release_authorizing"] is False
    assert ev_s_atg_ok["per_gate_dispositions"]["GATE-30"]["gate30_atg_xreact"] == component
    consent["gate_source"] = "GATE-50-MELD-ATG-CONSENT"
    assert topo_mod.evaluate_release_bundle(bundle, topo)["shadow_bundle_consistent"] is True

    # Neither a different archive reference nor an incomplete result may back consent.
    consent["gate30_atg_xreact_sha256"] = parent["archive_sha256"]
    mismatch = topo_mod.evaluate_release_bundle(bundle, topo)
    assert "GATE-50_GATE30_ATG_XREACT_SHA256_MISMATCH" in mismatch["hard_violations"]
    consent["gate30_atg_xreact_sha256"] = digest
    parent["gate30_atg_xreact_sha256"] = parent["archive_sha256"]
    mismatch = topo_mod.evaluate_release_bundle(bundle, topo)
    assert "GATE-30_ATG_XREACT_RESULT_SHA256_MISMATCH" in mismatch["hard_violations"]
    for change in ({"controls_valid": False}, {"lots_evaluated": 1}, {"verdict": "HOLD"}):
        incomplete = {**result, **change}
        incomplete_sha = topo_mod.adapt_gate30_atg_xreact(incomplete)["producer_output_sha256"]
        parent.update(gate30_atg_xreact_result=incomplete, gate30_atg_xreact_sha256=incomplete_sha)
        consent["gate30_atg_xreact_sha256"] = incomplete_sha
        held = topo_mod.evaluate_release_bundle(bundle, topo)
        assert "GATE-30_ATG_XREACT_SUBGATE_NOT_PASSING" in held["hard_violations"]
        assert held["shadow_bundle_consistent"] is False
    assert json.loads(canonical) == result
