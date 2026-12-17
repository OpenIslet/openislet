"""CI regression suite for IIP-0078 / DEC-160:
Interior Grid & Zero-Gap Continuous-Interval Verification of `pw_base_scale` Layer-1 Rank Invariance.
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
SCRIPT_PATH = ROOT / "scripts" / "verify_iip0078_pw_base_scale_rank_invariance.py"
RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0078_pw_base_scale_rank_invariance_v0.9.1.json"
DOC_FACTS_JSON = ROOT / "data" / "extracted" / "documentation_facts_v0.8.0.json"
BLUEPRINT_MD = ROOT / "ISLET-1-BLUEPRINT.md"
DERIVATIONS_MD = ROOT / "docs" / "ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md"
MANIFEST_JSON = ROOT / "manifest.json"
DECISIONS_LOG = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"


def test_01_ast_pure_stdlib_and_zero_assert() -> None:
    tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"), filename=str(SCRIPT_PATH))
    asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert asserts == [], f"Found forbidden ast.Assert in {SCRIPT_PATH}: {len(asserts)}"
    allowed = {
        "__future__", "argparse", "copy", "hashlib", "importlib", "json", "math", "pathlib", "sys", "typing"
    }
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] in allowed, f"Unexpected import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            assert (node.module or "").split(".")[0] in allowed, f"Unexpected from-import: {node.module}"


def test_02_live_replay_matches_pinned_receipt_and_is_ob_deterministic() -> None:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    r_b = subprocess.run([sys.executable, "-B", str(SCRIPT_PATH), "--check"], cwd=str(ROOT), env=env, capture_output=True, text=True)
    r_ob = subprocess.run([sys.executable, "-O", "-B", str(SCRIPT_PATH), "--check"], cwd=str(ROOT), env=env, capture_output=True, text=True)
    assert r_b.returncode == 0, r_b.stderr
    assert r_ob.returncode == 0, r_ob.stderr
    assert r_b.stdout == r_ob.stdout

    out = json.loads(r_b.stdout)
    assert out["all_checks_passed"] is True
    assert out["checks_passed"] == out["checks_total"] == 15
    pinned = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    body = {k: v for k, v in pinned.items() if k != "receipt_sha256"}
    body_sha = hashlib.sha256(
        json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")
    ).hexdigest()
    assert body_sha == pinned["receipt_sha256"], "Pinned IIP-0078 receipt body hash mismatch"
    # Independently reconstruct the successor, leaving every outcome fixed.
    assert hashlib.sha256(RECEIPT_PATH.read_bytes()).hexdigest() == "f0540c6bc0dd7290d5d2ee023828faffa1399dd7424bf7abf837560d6f31d590"
    assert body["rank_islet1_stacks_sha256"] == "80503de41a3cb8dce6cb070feda0cd5c3e586fa44fcb997b20f3b99b8f25cf85"
    body["rank_islet1_stacks_sha256"] = "33da037ac21e7bc9db8755fa3a0e245878eba5974eb76477ab952b72aaa96124"
    expected = dict(body, receipt_sha256=hashlib.sha256(
        json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()
    ).hexdigest())
    assert expected["receipt_sha256"] == out["receipt_sha256"]

    spec = importlib.util.spec_from_file_location("openislet_iip78_live_chk", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    live = mod.run_verification(ROOT)
    assert expected == live, "IIP-0078 changed beyond ranker provenance"

    assert pinned["scenario_a_rank1_at_every_grid_point"] is True
    assert pinned["first_pw_value_at_which_lead_changes"] is None
    assert pinned["declared_plausible_range_grid"]["interval_status"] == "DECLARED_PLAUSIBLE_RANGE"
    assert pinned["exploratory_replay_interval_grid"]["interval_status"] == "EXPLORATORY_REPLAY_NOT_DECLARED_PLAUSIBLE_RANGE"
    assert pinned["exploratory_replay_interval_grid"]["scenario_a_composite_at_low"] == 0.0293
    assert pinned["exploratory_replay_interval_grid"]["scenario_a_composite_at_high"] == 0.4453
    cp = pinned["continuous_interval_proof"]
    assert cp["declared_plausible_range_all_479_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True
    assert cp["exploratory_interval_all_479_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True
    assert cp["bridge_above_crit_to_0p02_all_479_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True
    assert cp["live_crossover_check_below_pw_crit_minus_1e5"]["flip_confirmed"] is True
    assert cp["live_crossover_check_above_pw_crit_plus_1e5"]["lead_confirmed"] is True


def test_03_documentation_facts_and_both_normative_docs_parity() -> None:
    facts = json.loads(DOC_FACTS_JSON.read_text(encoding="utf-8"))
    pw_oat = facts["layer1"]["sensitivity"]["engineering_priors_plausible_range_tornado_diagnostics"]["pw_base_scale"]
    pinned = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))

    assert pw_oat["scenario_a_rank1_at_every_grid_point"] is True
    assert pw_oat["first_pw_value_at_which_lead_changes"] is None
    assert pw_oat["declared_plausible_range_grid"] == pinned["declared_plausible_range_grid"]
    assert pw_oat["exploratory_replay_interval_grid"] == pinned["exploratory_replay_interval_grid"]
    assert pw_oat["exploratory_replay_interval_grid"]["interval_status"] == "EXPLORATORY_REPLAY_NOT_DECLARED_PLAUSIBLE_RANGE"
    assert pw_oat["continuous_interval_proof"] == pinned["continuous_interval_proof"]

    deriv_text = DERIVATIONS_MD.read_text(encoding="utf-8")
    bp_text = BLUEPRINT_MD.read_text(encoding="utf-8")
    for doc_name, txt in (("Derivations §2.1", deriv_text), ("Blueprint §3.1", bp_text)):
        for tok in (
            "[0.02, 0.20]",
            "0.0293",
            "0.4453",
            "#1 / 2,160",
            "scenario_a_rank1_at_every_grid_point = true",
            "exploratory replay interval",
            "DEC-160",
            "IIP-0078",
        ):
            assert tok in txt, f"Missing IIP-0078 token {tok!r} in {doc_name}"


def test_04_manifest_pin_and_dec160_provenance() -> None:
    mf = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    arts = mf.get("artifacts", {})
    for rel in (
        "scripts/verify_iip0078_pw_base_scale_rank_invariance.py",
        "data/extracted/iip0078_pw_base_scale_rank_invariance_v0.9.1.json",
        "tests/test_iip0078_pw_base_scale_rank_invariance.py",
    ):
        assert rel in arts, f"Missing manifest pin: {rel}"

    if DECISIONS_LOG.exists():
        log_text = DECISIONS_LOG.read_text(encoding="utf-8")
        assert "## DEC-160 —" in log_text
        assert "IIP-0078" in log_text
