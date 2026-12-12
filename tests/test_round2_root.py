"""Independent documentation arithmetic and authored-structure preservation controls."""
import copy
import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path
import pytest
ROOT=Path(__file__).resolve().parents[1]
MODULE=ROOT/'scripts/render_documentation.py'
spec=importlib.util.spec_from_file_location('round2_renderer',MODULE);render=importlib.util.module_from_spec(spec);spec.loader.exec_module(render)
def facts():return copy.deepcopy(json.loads((ROOT/'data/extracted/documentation_facts_v0.8.0.json').read_text()))
def required(ok,message):
    if not ok:raise AssertionError(message)

def test_named_score_columns_and_floor_follow_their_own_estimands():
    f=facts();a=f['layer1']['ranked_architectures'][0];a['composite_series_system_utility']=.4
    a['utility_pediatric_early_onset_t1d']['series_system_joint_survival_probability']=.2
    a['utility_pediatric_early_onset_t1d']['heuristic_conservative_floor_index']=.0123
    a['utility_pediatric_early_onset_t1d']['manufacturing_locus_penalty_factor']=.75
    a['utility_adult_onset_lada']['series_system_joint_survival_probability']=.8
    text='# Test\n| Profile | Grid Position | Architecture ID | Loci | Specification | Pediatric T1D Index | Adult LADA Index | Composite Index | Mfg Factor | Limiting Gate |\n|---|---|---|---|---|---|---|---|---|---|\n'
    text+='| Scenario A | #999 | '+a['architecture_id']+' | K4 | Authored dose 250 IU | **`0.9999`**<br>*(Floor: `0.9999`)* | **`0.8888`** | **`0.7777`** | `0.6666` | Other |\n'
    row=next(x for x in render.render_text(text,f,'ISLET-1-BLUEPRINT.md').splitlines() if a['architecture_id'] in x and x.startswith('|'))
    cells=row.split('|')
    required('0.2000' in cells[6] and '0.0123' in cells[6],'pediatric index or its floor assigned to wrong column')
    required('0.8000' in cells[7],'adult index assigned to wrong column')
    required('0.4000' in cells[8],'composite index assigned to wrong column')
    required('0.7500' in cells[9],'engineering discount assigned to wrong column')
    required('Authored dose 250 IU' in cells[5],'authored specification erased')

@pytest.mark.parametrize('row',[
    '| **`Complex 1`** | Target | 3CDG | 123 contacts; n=17 | 0.1234 A | Authored linker 27 residues |',
    '| **`Complex 2`** | Target | 2JJS | 456 contacts; n=19 | 0.5678 A | Authored linker 31 residues |',
    '| **Stage 0** | Assay | Batch n=17; GSIS >=3; cutoff 25,000 molecules |',
    '| **`GRAVEYARD_004`** | **WARN** | RNLS | poor dynamic GSIS; paired WT n=17; OCR dose=250 |',
    '| **Raw Corpus Manifest** | Authored count n=17 | Authored split 30/70 |',
    '| **Prior-Constant & Auxiliary** | Authored variance17 | Authored per-batch n=19 |',
])
def test_renderer_retains_authored_table_parameters_and_mermaid(row):
    diagram='```mermaid\nflowchart LR\n A[38-45 days] --> B[16-22 weeks]\n```'
    output=render.render_text('# Test\n'+row+'\n\n'+diagram+'\n',facts(),'ISLET-1-BLUEPRINT.md')
    for marker in ['n=17','n=19','0.1234 A','0.5678 A','27 residues','31 residues','GSIS >=3','25,000 molecules','dose=250','count n=17','split 30/70','variance17','per-batch n=19']:
        if marker in row:required(marker in output,'authored engineering parameter erased: '+marker)
    required(diagram in output,'authored Mermaid diagram changed')


def test_current_documentation_means_and_exempt_footer():
    current = facts()
    patient = current['layer5']['patient']
    details = patient['editing_complexity_and_manufacturing_sensitivity_audit_v80_009']
    expected = tuple(f"{details['conditional_on_release_qc_mean_' + name + '_survival_pct']:.4f}"
                     for name in ('personalized', 'standardized_plan_a'))
    required(render._analytic_means(patient) == expected, "precision must come from QC-conditional means")
    required(all(value + '%' in render.narratives(current)['layer5'] for value in expected), "summary dropped precision")
    sample = "Personalized analytic expectation is 11.12%, standardized Plan A analytic 12.34%"
    text = sample + "\n<!-- OPENISLET_CURRENT_LAYER_SCOPE -->\n" + sample + "\n<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->"
    new = render._refresh_exempt_scope(text, current)
    required(new.startswith(sample) and new.count(sample) == 1, "authored prose modified or generated scope stale")
    required(all(value + '%' in new for value in expected), "exempt footer differs from generated means")
    required(render._refresh_exempt_scope(new, current) == new, "footer update changed on repeat")
    details.clear()
    patient.update(global_analytic_expected_5yr_survival_personalized_compiled_pct=91.5,
                   global_analytic_expected_5yr_survival_standardized_plan_a_pct=81.02)
    required(render._analytic_means(patient) == ('91.50', '81.02'), "legacy fields gained precision")


def test_registry_summary_refresh_preserves_historical_totals():
    current = facts()
    spec = current['blueprint_spec_registry']
    spec['versioning'].update(draft_revision="v9.9.9-fixture", latest_iip="IIP-9999", latest_decision="DEC-999")
    spec['counts'].update(graveyard_total=99, graveyard_offgrid=89)
    for name, hits in [('ISLET-1-BLUEPRINT.md', 2), ('README.md', 2), ('CLAUDE.md', 1)]:
        path = ROOT / name
        if not path.exists():
            continue
        original = path.read_text().splitlines() + ["Dated milestone (2010): `31` Idea Graveyard rules"]
        refreshed = [render._current_summary(line, current, name) for line in original]
        required(sum("GY-099" in line for line in refreshed) == hits, "stale Graveyard total in " + name)
        required(refreshed[-1] == original[-1], "historical milestone overwritten")
        if name != 'CLAUDE.md':
            required(any("v9.9.9-fixture" in line and "DEC-999" in line for line in refreshed), "revision mismatch")
        required(all(render._current_summary(x, current, name) == x for x in refreshed), "summary drift on repeat")


def test_audit_guide_uses_full_and_active_counts():
    current = facts()
    current['corpus'].update(studies=631, quantitative_lrr_effects_count=17)
    current['layer1']['audit_ledger']['profile_counts']['candidate_target_profiles_with_typed_numeric_lrr'] = 3
    guide = "ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md"
    source = (ROOT/'docs'/guide).read_text()
    rendered = render.render_text(source, current, guide)
    row = next(s for s in rendered.splitlines() if '**Anonymous Read Access:**' in s)
    required(all(v in row for v in ('631 studies', '17 numeric LRR', '3 auxiliary non-stack')), "scope mismatch")
    required('extract all 589' not in rendered, "obsolete extraction target")


def test_readme_points_to_public_inventory():
    readme = (ROOT/'README.md').read_text()
    key = 'public_export_file_inventory'
    required(any(key in row and '](manifest.json)' in row for row in readme.splitlines()), "missing public inventory link")
    required(not re.search(r'[\d,]+`? public bundle artifacts', readme), "static public bundle size")
    if (ROOT/'.openislet_public_bundle').is_file():
        manifest = json.loads((ROOT/'manifest.json').read_text())
        required('README.md' in manifest[key], "public manifest lacks documented inventory")


def test_renderer_cli_strict_imports(tmp_path):
    root = tmp_path.resolve()
    (root/'data/raw').mkdir(parents=True)
    (root/'data/extracted').mkdir()
    (root/'data/raw/corpus_manifest_all_sources.jsonl').write_text('{"pmid":"1"}\n')
    subprocess.run([sys.executable, '-B', '-O', '-W', 'error', str(MODULE),
                    '--root', str(root), '--manifest-pin-count', '1'], cwd=root, check=True)
    generated = json.loads((root/'data/extracted/documentation_facts_v0.8.0.json').read_text())
    required(generated['discovery_manifest']['jsonl_rows'] == 1, "strict CLI publication failed")


def test_playbook_decision_index_and_contract_links():
    log = ROOT/'docs/PROJECT-DECISIONS-LOG.md'
    if not log.exists():
        pytest.skip("Private index is excluded from the public bundle")
    text = log.read_text()
    playbook = (ROOT/'docs/STAGE-0-EXECUTION-PLAYBOOK.md').read_text()
    for section, decision in [(7,99), (8,100), (9,101), (10,102), (18,112), (19,113)]:
        key = f"DEC-{decision:03d}"
        heading = f"4.1.{section}"
        required(any(line.startswith("## " + key + " ") and heading in line for line in text.splitlines()), key)
        required(any(line.startswith("#### " + heading + " ") and key in line for line in playbook.splitlines()), heading)
    for entry in (95,96):
        body = text.split(f"## DEC-{entry:03d} —", 1)[1].split("\n## ", 1)[0]
        contracts = re.findall(r"\]\((\.\./data/protocols/wetlab_[^()]+\.json)\)", body)
        required(contracts and all((log.parent/p).is_file() for p in contracts), "unresolved contract reference")
