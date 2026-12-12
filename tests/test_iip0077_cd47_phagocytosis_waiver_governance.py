"""CI regression suite for IIP-0077 / DEC-159 / GATE-51:
Resting CD47 Soft-Cliff Waiver Governance & Non-Waivable Macrophage Phagocytosis.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "scripts" / "verify_iip0077_cd47_phagocytosis_waiver_governance.py"
CONTRACT_PATH = ROOT / "data" / "protocols" / "iip0077_cd47_phagocytosis_waiver_governance_side_contract_v0.9.1.json"
RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0077_cd47_phagocytosis_waiver_governance_verification_v0.9.1.json"
PROTOCOL_DOC = ROOT / "docs" / "GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md"
PLAYBOOK_DOC = ROOT / "docs" / "STAGE-0-EXECUTION-PLAYBOOK.md"
BLUEPRINT_DOC = ROOT / "ISLET-1-BLUEPRINT.md"
GRAVEYARD_JSON = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
MANIFEST_JSON = ROOT / "manifest.json"
DECISIONS_LOG = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"


def _load_mod():
    spec = importlib.util.spec_from_file_location("openislet_gate51_test_mod", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["openislet_gate51_test_mod"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_01_ast_pure_stdlib_and_zero_assert() -> None:
    tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"), filename=str(SCRIPT_PATH))
    asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert asserts == [], f"Found forbidden ast.Assert in {SCRIPT_PATH}: {len(asserts)}"
    allowed = {
        "__future__", "argparse", "copy", "hashlib", "importlib", "json", "math", "pathlib", "re", "sys", "typing"
    }
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] in allowed, f"Unexpected import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            assert (node.module or "").split(".")[0] in allowed, f"Unexpected from-import: {node.module}"


def test_02_deterministic_b_and_ob_cli_full_body_receipt_parity() -> None:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    r_b = subprocess.run([sys.executable, "-B", str(SCRIPT_PATH), "--check"], cwd=str(ROOT), env=env, capture_output=True, text=True)
    r_ob = subprocess.run([sys.executable, "-O", "-B", str(SCRIPT_PATH), "--check"], cwd=str(ROOT), env=env, capture_output=True, text=True)
    assert r_b.returncode == 0, r_b.stderr
    assert r_ob.returncode == 0, r_ob.stderr
    assert r_b.stdout == r_ob.stdout

    out = json.loads(r_b.stdout)
    assert out["all_self_tests_passed"] is True
    assert out["self_tests_total"] >= 28

    mod = _load_mod()
    live = mod.run_self_tests(ROOT)
    pinned = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    body = {k: v for k, v in pinned.items() if k != "receipt_sha256"}
    body_sha = hashlib.sha256(
        json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")
    ).hexdigest()
    assert body_sha == pinned["receipt_sha256"], "Pinned GATE-51 receipt body hash mismatch"
    assert pinned == live, "Pinned GATE-51 receipt diverges from live self-test output"
    parity_ok, _, parity_errs = mod._verify_side_contract_parity(ROOT)
    assert parity_ok is True, parity_errs


def test_03_live_reproduction_of_iip0077_bypasses_and_redteam_regressions() -> None:
    mod = _load_mod()

    def _eval_auth(obs_in: dict, *, trusted_waiver_ledger=None):
        return mod.evaluate_gate51_cd47_phagocytosis_waiver(
            obs_in,
            trusted_waiver_ledger=trusted_waiver_ledger,
            evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB",
            trusted_archive_attestation=mod._make_trusted_archive_attestation(obs_in),
            repo_root=ROOT,
        )

    # 0. R2-LATE-01: Omitting evidence_tier OR omitting archive provenance attestation fails closed
    obs_base = mod._baseline_passing_stage0_observations()
    res_missing_tier = mod.evaluate_gate51_cd47_phagocytosis_waiver(obs_base, repo_root=ROOT)
    assert res_missing_tier["passed"] is False and res_missing_tier["release_authorizing"] is False
    assert res_missing_tier["verdict"] == "HOLD_DEC159_MISSING_EVIDENCE_TIER"

    res_no_arc = mod.evaluate_gate51_cd47_phagocytosis_waiver(
        obs_base, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", repo_root=ROOT
    )
    assert res_no_arc["passed"] is False and res_no_arc["release_authorizing"] is False
    assert "HOLD_DEC159_UNVERIFIED_ARCHIVE_PROVENANCE_MISSING" in res_no_arc["hold_reasons"]

    # 1. Phagocytosis 10.0% bypasses frozen wetlab_contract.py on bare boolean, blocked by GATE-51
    obs_phago = mod._baseline_passing_stage0_observations()
    obs_phago.update({
        "obs_phagocytosis_index_pct": 10.0,
        "obs_phagocytosis_index_se": 0.05,
        "cd47_playbook_200k_and_5pct_phago_waiver_approved": True,
    })
    res_phago = _eval_auth(obs_phago)
    assert res_phago["legacy_contract_lot_release_readiness_tier"] == mod.LEGACY_READY_TIER
    assert res_phago["passed"] is False and res_phago["pass"] is False
    assert res_phago["release_authorizing"] is False
    assert any("PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in h for h in res_phago["hold_reasons"])

    # 2. Bare CD47 55,000 lower95 bypasses frozen contract on bare boolean, blocked by GATE-51
    obs_cd47 = mod._baseline_passing_stage0_observations()
    obs_cd47.update({
        "obs_cd47_hour0_molecules": 55000.0,
        "obs_cd47_hour0_molecules_se": 100.0,
        "cd47_playbook_200k_and_5pct_phago_waiver_approved": True,
    })
    res_cd47 = _eval_auth(obs_cd47)
    assert res_cd47["legacy_contract_lot_release_readiness_tier"] == mod.LEGACY_READY_TIER
    assert res_cd47["passed"] is False
    assert "HOLD_DEC159_WAIVER_BOUND_SCOPE_KEY_MISSING_OR_INVALID" in res_cd47["hold_reasons"]
    assert "HOLD_DEC159_INDEPENDENT_QP_APPROVER_ID_MISSING_OR_INVALID" in res_cd47["hold_reasons"]
    assert "HOLD_DEC159_WAIVER_REASON_CODE_NOT_ALLOWLISTED" in res_cd47["hold_reasons"]

    # 3. Fully governed resting CD47 soft-cliff waiver with external ledger clears GATE-51
    obs_ok, ledger_ok = mod._make_fully_governed_cd47_waiver_fixture(185000.0, 1000.0)
    res_ok = _eval_auth(obs_ok, trusted_waiver_ledger=ledger_ok)
    assert res_ok["passed"] is True and res_ok["pass"] is True, res_ok["hold_reasons"]
    assert res_ok["verdict"] == "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER"
    assert res_ok["release_authorizing"] is True
    assert res_ok["authority_scope"] == "COUPLED_WETLAB_CONTRACT_AND_GATE51_RELEASE"
    assert res_ok["evidence_tier"] == "AUTHENTICATED_ARCHIVED_WETLAB"
    assert len(res_ok["observation_sha256"]) == 64

    # 4. Post-QP primary CD47 tampering (195k -> 52k) blocked via waiver_record_sha256
    obs_tamp, ledger_tamp = mod._make_fully_governed_cd47_waiver_fixture(195000.0, 5000.0)
    obs_tamp["obs_cd47_hour0_molecules"] = 52000.0
    obs_tamp["obs_cd47_hour0_molecules_se"] = 100.0
    res_tamp = _eval_auth(obs_tamp, trusted_waiver_ledger=ledger_tamp)
    assert res_tamp["passed"] is False
    assert "HOLD_DEC159_WAIVER_RECORD_SHA256_MISMATCH_WITH_TRUSTED_LEDGER" in res_tamp["hold_reasons"]

    # 5. Companion NaN returns clean fail-closed dict (zero uncaught exception)
    obs_nan, ledger_nan = mod._make_fully_governed_cd47_waiver_fixture()
    obs_nan["cd47_waiver_repeat_phagocytosis_assay"]["donor_phagocytosis_pcts"] = [float("nan"), 3.0, 3.1, 2.9]
    res_nan = mod.evaluate_gate51_cd47_phagocytosis_waiver(
        obs_nan, trusted_waiver_ledger=ledger_nan, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", repo_root=ROOT
    )
    assert res_nan["passed"] is False and res_nan["exit_code"] == 2

    # 6. R2-LATE-05: Constant decimal triplets with IEEE-754 nonzero float variance residuals are caught
    for val in (0.1, 0.3, 0.7, 1.4):
        obs_const, ledger_const = mod._make_fully_governed_cd47_waiver_fixture()
        obs_const["cd47_waiver_repeat_phagocytosis_assay"]["donor_ids"] = ["HD-1", "HD-2", "HD-3"]
        obs_const["cd47_waiver_repeat_phagocytosis_assay"]["donor_phagocytosis_pcts"] = [val, val, val]
        ledger_const["approved_waivers"][0]["waiver_record_sha256"] = mod.compute_waiver_record_sha256(obs_const)
        res_const = _eval_auth(obs_const, trusted_waiver_ledger=ledger_const)
        assert res_const["passed"] is False, (val, res_const)
        assert any("REPEAT_PHAGOCYTOSIS_ZERO_INTERDONOR_VARIANCE" in h for h in res_const["hold_reasons"]), (val, res_const["hold_reasons"])


def test_04_normative_playbook_blueprint_gy018_and_manifest_pins() -> None:
    assert CONTRACT_PATH.is_file()
    assert PROTOCOL_DOC.is_file()
    pb_text = PLAYBOOK_DOC.read_text(encoding="utf-8")
    assert "GATE-51" in pb_text
    assert "cd47_playbook_200k_and_5pct_phago_waiver_approved" in pb_text
    assert "DEC-159" in pb_text

    bp_text = BLUEPRINT_DOC.read_text(encoding="utf-8")
    assert "GATE-51" in bp_text
    assert "IIP-0077" in bp_text

    gy = json.loads(GRAVEYARD_JSON.read_text(encoding="utf-8"))
    offgrid = gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    gy018 = next(g for g in offgrid if g.get("graveyard_card_id") == "GY-018")
    assert "IIP-0077" in gy018["summary"]
    assert "GATE-51" in gy018["summary"]

    mf = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    arts = mf.get("artifacts", {})
    for rel in (
        "data/protocols/iip0077_cd47_phagocytosis_waiver_governance_side_contract_v0.9.1.json",
        "data/extracted/iip0077_cd47_phagocytosis_waiver_governance_verification_v0.9.1.json",
        "docs/GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md",
        "scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py",
        "tests/test_iip0077_cd47_phagocytosis_waiver_governance.py",
    ):
        assert rel in arts, f"Missing manifest pin: {rel}"

    if DECISIONS_LOG.exists():
        log_text = DECISIONS_LOG.read_text(encoding="utf-8")
        assert "## DEC-159 —" in log_text
        assert "IIP-0077" in log_text
