"""Documentary invariants only. The calendar does not authorise any work."""
import ast
import json
import math
import re
from datetime import date, timedelta
from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
BP = (ROOT / "ISLET-1-BLUEPRINT.md").read_text()
DER = (DOCS / "ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md").read_text()


TIMELINE = "docs/OPENISLET-2026-2030-MASTER-TIMELINE.md"
DECISIONS = "docs/PROJECT-DECISIONS-LOG.md"
RANKINGS = "data/extracted/islet1_candidate_stack_rankings.json"


def public_omits(relative):
    """Only the release export may replace a private source with its manifest pin."""
    assert relative in (TIMELINE, DECISIONS, RANKINGS)
    marker = ROOT / ".openislet_public_bundle"
    manifest = json.loads((ROOT / "manifest.json").read_text())
    if not marker.exists():
        assert not marker.is_symlink() and "public_export_file_inventory" not in manifest
        return False
    assert not marker.is_symlink() and marker.read_bytes() == b"openislet_public_bundle_v0.8.0\n"
    inventory = manifest["public_export_file_inventory"]
    assert "ISLET-1-BLUEPRINT.md" in inventory and relative not in inventory
    assert relative in manifest["public_redistribution_allowlist_spec"]["local_research_cache_excluded_from_public_bundle"]
    pin = manifest["artifacts"][relative]
    assert re.fullmatch("[0-9a-f]{64}", pin["sha256"]) and pin["bytes"] > 0
    assert not (ROOT / relative).exists() and not (ROOT / relative).is_symlink()
    return True


def private_texts(relative):
    return () if public_omits(relative) else ((ROOT / relative).read_text(),)


def test_preclinical_dependencies():
    for text in (BP, DER, *private_texts(TIMELINE)):
        assert "No overlap is authorised here" in text
        assert all(window in text for window in ("M10–12", "M13–18", "M19–24"))
    for timeline in private_texts(TIMELINE):
        _check_private_diagram(timeline)
    _check_dates()


def _check_private_diagram(TL):
    block = TL.split("```mermaid")[1].split("```")[0]
    graph = TopologicalSorter()
    edges = set()
    for line in block.splitlines():
        if "-->" in line or "-.->" in line:
            nodes = re.split(r"\s+(?:-->|-\.->)(?:\|[^|]+\|)?\s+", line.strip())
            for start, end in zip(nodes, nodes[1:]):
                edges.add((start, end))
                graph.add(end, start)
    assert set(graph.static_order()) == {"M5p", "Q", *(f"M{i}" for i in range(1, 11))}
    assert edges == {
        ("M1", "M2"), ("M2", "M3"), ("M3", "M4"), ("M4", "M5"), ("M4", "M5p"),
        ("M4", "Q"), ("M5", "Q"), ("M5p", "Q"), ("Q", "M6"),
        ("M6", "M7"), ("M7", "M8"), ("M8", "M9"), ("M9", "M10"),
    }
    assert "qualified matching material and prior approval only" in block
    assert "all six through Day 60 and DSMB approval" in block
    assert "Defer M25–26 filing" in TL and "holds dependent activity" in TL


def _check_dates():
    deadline = date(2028, 4, 30)
    for duration, latest in [(122, 30), (129, 23)]:
        assert deadline - timedelta(days=duration) == date(2027, 12, latest)
        for timeline in private_texts(TIMELINE):
            assert f"{latest} Dec" in timeline
    assert date(2028, 1, 31) + timedelta(days=129) == date(2028, 6, 8) > deadline
    for timeline in private_texts(TIMELINE):
        assert "31 Jan 2028 ends 8 Jun" in timeline
    for start, durations, finishes in (
        ("2027-08-01", (112, 154), ("2027-11-21", "2028-01-02")),
        ("2027-11-01", (84, 112), ("2028-01-24", "2028-02-21")),
        ("2027-11-01", (122, 129), ("2028-03-02", "2028-03-09")),
        ("2028-02-01", (182,), ("2028-08-01",)),
        ("2028-04-30", (182,), ("2028-10-29",)),
        ("2028-05-02", (182,), ("2028-10-31",)),
    ):
        assert tuple((date.fromisoformat(start) + timedelta(days=d)).isoformat() for d in durations) == finishes


def test_interim_evidence_and_committed_days():
    for TL in private_texts(TIMELINE):
        assert all(t in TL for t in ("M16–18 advice package", "30 Apr 2028", "updated interim subset",
                                    "M20 meeting (June 2028)", "at least 50 donors", "31 Jul 2028 (M21)",
                                    "delayed final panel holds the filing"))
    window, release, end = (date(2029, m, 1) for m in (3, 4, 10))
    days = (end - window).days
    committed = (end - release).days
    review = (release - window).days
    assert (days, committed, days - committed - review) == (214, 183, 0)
    for TL in private_texts(TIMELINE):
        assert "214 calendar days" in TL and "183 days" in TL and "zero unallocated" in TL
        assert "6-Month Built-In" not in TL


def test_individual_endpoint_windows():
    assert date(2030, 2, 28) - timedelta(days=60) == date(2029, 12, 30)
    for TL in private_texts(TIMELINE):
        assert "30 Dec 2029" in TL and "first eligible point observation" in TL
    start, stop = date(2030, 7, 1), date(2030, 10, 31)
    assert [(d - date(2029, 10, 1)).days for d in (start, stop)] == [273, 395]
    implants = [date(2030, 3, 1) + timedelta(days=i) for i in range(92)]
    days = {d: [t + timedelta(days=d) for t in implants] for d in (28, 60, 75, 180)}
    assert sum(t > date(2030, 5, 31) for t in days[28]) == 28
    assert sum(t > stop for t in days[180]) == 27
    for d, bounds in {28: ("03-29", "06-28"), 60: ("04-30", "07-30"),
                      75: ("05-15", "08-14"), 180: ("08-28", "11-27")}.items():
        assert [t.strftime("%m-%d") for t in (min(days[d]), max(days[d]))] == list(bounds)
    assert all(max(start, lo) <= min(stop, hi) for lo, hi in zip(days[75], days[180]))
    for TL in private_texts(TIMELINE):
        assert all(t in TL for t in ("29 Mar–28 Jun", "30 Apr–30 Jul", "15 May–14 Aug", "28 Aug–27 Nov",
                                    "by 3 May", "by 4 May", "participant’s own implantation"))


def test_endpoint_models():
    def binomial(n):
        return -math.expm1(math.log(0.05) / n)

    for n, shown, count in ((6, 39.31, 2), (60, 4.88, 1)):
        assert shown - .01 < 100 * binomial(n) <= shown
        for TL in private_texts(TIMELINE):
            assert TL.count(f"<= {shown}%") == count
    floor = math.ceil(-math.log(.05) / 1e-8)
    assert floor == 299573228
    for n in range(floor - 3, floor + 1):
        assert (binomial(n) <= 1e-8) == (n >= 299573226)
        assert (-math.log(.05) / n <= 1e-8) == (n >= floor)
    for TL in private_texts(TIMELINE):
        assert TL.count(">= 299,573,228") == 2
        assert "2.995732 × 10^8" not in TL
    assert ">= 299,573,228" in DER and r"\ge 299{,}573{,}228" in DER
    assert "2.995732 × 10^8" not in DER


def test_chronic_area_and_nominal_capacity():
    requirement = Fraction(500000, 1500)
    assert 3 * 100 < requirement < 4 * 100
    assert math.ceil(requirement / 100) == 4
    for density, ratios in [(1500, [14.29, 20.0]), (2500, [23.81, 33.33])]:
        assert [float(round(requirement / Fraction(n, density), 2)) for n in (35000, 25000)] == ratios
    for text in (BP, *private_texts(TIMELINE)):
        for fragment in ("16.67–23.33", "14.29–20.0×", "23.81–33.33×", "2,500 to 1,500 IEQ/cm²",
                         "300 cm² (450,000 IEQ)", "400 cm² nominal (600,000 IEQ)", "supplied area"):
            assert fragment in text
        assert not re.search(r"3–4 [×x] 100 cm²|14\.3–20x` dose/area", text)


def test_human_evidence_and_intervention_scope():
    simp = next(DOCS.glob("IIP_0072_*.md")).read_text()
    for text in (simp, BP):
        for term in ("zero chronic systemic immunosuppression", "ongoing targeted subcutaneous Islet-SHIELD",
                     "No-InvVax", "Frozen Design A remains drug-free"):
            assert term in text
        assert not re.search(r"(?:primary|staged|policy-aligned) (?:drug-free simplified|zero-drug Stage-0)", text, re.I)
    assert "Primary Drug-Free Linear Zwitterionic Polymer Brush" in simp
    assert "NOT drug-free islet" in simp
    for text in (BP, (ROOT / "data/graveyard/idea_graveyard_v0.5.json").read_text(),
                 next((ROOT / "data/protocols").glob("iip0050_*.json")).read_text(),
                 *private_texts(DECISIONS)):
        assert "17 reactive T-cell lines or clones among 50 tested from 236 generated from 9 donors" in text
    assert "MHC-II to host CD4+ T cells" in BP and "M1 macrophages is hypothetical" in BP
    for text in (BP, (ROOT / "scripts/rank_islet1_stacks.py").read_text()):
        assert "659 unique unmatched 8–11mers across 22 entries" in text
        assert "205, 83, 243 and 121" in text
        assert "Variant-specific wet-lab HLA-C immunopeptidomics remains pending" in text
        assert "cleared against a 22-species" not in text
    for term in ("Ihry (2018)", "Haapaniemi (2018)", "RPE1", "Merkle (2017)", "Avery (2013)",
                 "Stage 0 trade-off remains unmeasured", "regional 3C interaction in three non-islet cell lines",
                 "mitophagy in mice", "null diabetes result", "Human DEXI causality remains unresolved",
                 "CLEC16A KO remains excluded as a policy decision"):
        assert term in BP


def test_window_b_cannot_inherit_window_a_provenance():
    source = (ROOT / "scripts/run_layer2_perturbation_and_regulatory_plane.py").read_text()
    assert "Window A A72T/C73A" in BP and "cHS4 A72T/C73A" not in BP
    assert 'atlas["window_b_identity"] = window_b_identity_hold(atlas)' in source
    tree = ast.parse(source)
    function = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "window_b_identity_hold")
    context = {"re": re, "Dict": dict, "Any": object}
    exec(compile(ast.Module([function], type_ignores=[]), "<document check>", "exec"), context)
    verify = context["window_b_identity_hold"]
    atlas = json.loads((ROOT / "data/extracted/layer2_regulatory_and_perturbation_atlas.json").read_text())
    section = atlas["stage0_two_strand_splice_census_and_challenger_manifest_iip_0015"]
    matrix = section["pam_seed_shielded_synthesis_ready_manifest"]["locus4_aavs1_pam_shielded_and_unconfounded_2x2_orientation_matrix"]
    assert "chr7:26191826-26192280" in matrix["factorial_design_rule"]
    assert verify(atlas)["reasons"] == ["MISSING_AUTHORITATIVE_FASTA_AND_DIGEST", "CONFLICTING_OR_MISSING_GRCH38_COORDINATES"]
    matrix["factorial_design_rule"] = matrix["factorial_design_rule"].replace("26191826-26192280", "26201456-26201908")
    assert verify(atlas) == {"status": "HOLD", "identity_verified": False, "reasons": ["MISSING_AUTHORITATIVE_FASTA_AND_DIGEST"]}
    assert verify({})["identity_verified"] is False
