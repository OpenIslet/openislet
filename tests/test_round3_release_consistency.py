"""Compatibility of installed receipts with current and public layouts."""
import importlib
import json
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(monkeypatch, prefix):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    name, = (ROOT / "scripts").glob(prefix + "_*.py")
    return importlib.import_module(name.stem)


@pytest.mark.parametrize("card,key", [
    ("GY-011", "cheapest_falsification_assay"),
    ("GY-038", "cheapest_falsification_assay"),
    ("GY-040", "cheapest_falsification_assay"),
    ("GY-044", "falsification_or_retirement_criteria"),
])
def test_registry_retains_era_specific_requirements(monkeypatch, card, key):
    old = load(monkeypatch, "verify_iip0070")
    current = load(monkeypatch, "verify_iip0072")
    gy = json.loads((ROOT / "data/graveyard/idea_graveyard_v0.5.json").read_bytes())
    guards = gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    cards = {r["graveyard_card_id"]: r for r in guards}
    assert len(gy["graveyard_entries"]) == 10
    assert set(cards) >= {f"GY-{i:03d}" for i in range(11, 45)}
    info = current.validate_gy040_from_objects(eff_mode="installed", live_gy=gy, sibling_gy040=None)
    assert len(info["required_common_keys"]) == 10
    del cards[card][key]
    with pytest.raises(RuntimeError, match="Missing graveyard fields"):
        old._evaluate_graveyard_layout_invariant("installed", gy, None, {}, "")
    with pytest.raises(RuntimeError, match="Missing graveyard fields"):
        current.validate_gy040_from_objects(eff_mode="installed", live_gy=gy, sibling_gy040=None)


def test_layout_environment_isolation(monkeypatch, tmp_path):
    current = load(monkeypatch, "verify_iip0072")
    env = {"OPENISLET_ROOT": "other", "OPENISLET_PHASE1_RECEIPT": "other/p1.json",
           "OPENISLET_PHASE1_SCRIPT": "other/p1.py"}
    base = tmp_path / "scripts"
    frozen = current.resolve_layout_paths("frozen", None, None, base_dir=base, env=env)
    assert all(frozen[k].parent == tmp_path / "shared"
               for k in ("live_graveyard", "phase1_receipt", "phase1_script"))
    inst = current.resolve_layout_paths("installed", None, None, base_dir=base, env=env)
    assert inst["live_graveyard"].parts[0] == "other"
    assert inst["phase1_receipt"] == Path("other/p1.json")
    assert inst["phase1_script"] == Path("other/p1.py")


def test_decision_excerpt_parity(monkeypatch):
    previous = load(monkeypatch, "verify_iip0069")
    current = load(monkeypatch, "verify_iip0070")
    log = ROOT / "docs/PROJECT-DECISIONS-LOG.md"
    first = ROOT / "docs/DEC_151_ENTRY.md"
    second = ROOT / "docs/DEC_152_ENTRY.md"
    public = (ROOT / ".openislet_public_bundle").is_file()
    path = previous.resolve_layout_paths("installed", ROOT)["dec_md"]
    assert path == (first if public else log)
    if public:
        assert not log.exists()
    else:
        assert previous._extract_dec151_text(log, "installed") == first.read_text()
        assert current.extract_dec152_canonical_slice(log.read_text()) == second.read_text()
    for i, page in enumerate((first, second), 151):
        assert page.read_text().startswith(f"## DEC-{i}")
        assert "\n## DEC-" not in page.read_text()
