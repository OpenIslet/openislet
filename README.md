<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset=".github/openislet-mark-dark.svg">
    <img src=".github/openislet-mark.svg" width="80" height="80" alt="OpenIslet">
  </picture>
</p>

<h1 align="center">OpenIslet blueprint</h1>

<p align="center">The open design for a personalised cure for type 1 diabetes: the evidence, the Idea Graveyard, and the checks that score every design.</p>

<p align="center"><a href="https://openislet.org">Website</a> · <a href="https://openislet.org/blueprint">Blueprint</a> · <a href="https://openislet.org/start">Take part</a> · <a href="https://github.com/openislet/website">Website repository</a></p>

**OpenIslet** (`https://openislet.org`) is an open-source research project using frontier AI and deterministic computational verification to design and stress-test **Islet-1**: a candidate blueprint for a stem-cell-derived 3D islet mini-organ (`SC-islet`) aimed at restoring endogenous insulin and counter-regulatory glucagon/somatostatin control in Type 1 Diabetes (`T1D`) without chronic systemic anti-rejection drugs.

> [!IMPORTANT]
> **What Islet-1 Is — and What It Is Not:**
> - **What it is:** A pre-registered, falsifiable 5-layer computational and preclinical research blueprint (`v0.8.0-iip0083`, through `IIP-0083`, latest decision `DEC-166`, baseline `v0.8.0` open draft, launched `2026-11-01`; Wave-6 staged upgrades `IIP-0055`–`IIP-0058` / `DEC-136`–`DEC-139`, Wave-7 CellGemma-Islet staged Stage-0 upgrades `IIP-0062`–`IIP-0065` / `DEC-143`–`DEC-146`, companion gates `GATE-44`–`GATE-45` / `DEC-148`–`DEC-149`, read-only shadow-mode Master Stage-0 Gate Topology `DEC-150`, and Mega-Wave `IIP-0069`–`IIP-0072` / `DEC-151`–`DEC-154` / `GATE-46` / `GY-038`–`GY-040` Booking-A fold-in through `2026-12-06`), backed by `642` extracted studies (`627` active deduplicated; `600` strict peer-reviewed empirical; `3,220` total extracted atomic effects) in the Layer-1 scoring corpus plus an expanded **`1,289`-record Type 1 Diabetes Context–Evidence Graph (`CEG`: `1,260` empirical primary studies + `11` trial registry protocols + `7` regulatory/guidance documents + `4` computational/modeling-primary records + `4` correspondence/secondary summaries + `3` superseded preprint duplicates; `8,023` experimental and control arms, `14,458` structured outcomes, and `2,632` blueprint links [`2,233` certification-eligible / `399` non-certifying] using the canonical 8-tier fidelity taxonomy. The historical screen of `4,015` candidates yielded `1,259` records. A separate supplement adds `30` descriptive clinical studies and no certification-eligible links)**, `44` machine-actionable Idea Graveyard rules (`10` grid + `34` off-grid, `GY-001`–`GY-044`), base-resolution construct sequences, 3D structural re-verifications, reaction-diffusion/metabolic simulations, Wave-6, Wave-7, companion & Mega-Wave Stage-0 protocols (`GATE-34`–`GATE-46`, `wetlab_endpoint_contract_v0.9.0.json`, `stage0_master_gate_topology_v0.9.1.json`, `Arm Z-EnSC`, optional `Route 4` omental bilayer + ex vivo rest, `Foundry v2.0`, `Islet-SORT v2.0`, optional non-Design-A local pirfenidone/deucravacitinib coating feasibility screens, `GY-032` Channel-c transient comparators, revocable `GY-037` guardrails, and exact `2^24` exposure-specific portfolio crosswalks), and a 36-run fractional-factorial wet-lab protocol (`1,835` pinned files [full-repo metadata entries]). Each public bundle lists its shipped files under `public_export_file_inventory` in [`manifest.json`](manifest.json).
> - **What it is not:** Islet-1 is **not** medical or clinical advice, **not** an approved or clinically tested therapy, and **not** an empirically fitted clinical survival forecast (`outward_rankings_frozen: false`). All Layer 1–5 outputs are prior-anchored scenario evaluations (`99.8785%` structural prior share of component variance sum — `97.00%` structural / `2.88%` covariance / `0.12%` empirical gene-signal of total variance — across `12,960` pooled pediatric gate logits [`2,160` designs × `6` pediatric gates], **not** composite-score variance; the 8-row edit-count table reports the best design at each exact edit count `K = 0..7`, with `K = 0..4` forming the 5-point non-dominated Pareto frontier and `K = 5..7` dominated by `K = 4`) awaiting Stage 0–4 physical wet-lab, preclinical, and clinical-grade manufacturing qualification prior to any Stage 5 human trial.

**Evidence review status.** All 134 Ring-1 study-classification disagreements identified during the DEC-166 audit have been independently adjudicated against their local source dossiers (`0` unadjudicated classification differences remaining in `CHK-02`), with `0.00000000` change on the 64-edit subset comparison vs the full 134-study release comparison (`288` exact feasible utility shifts up to `4.50e-6`, `3` four-decimal shifts, and `4` non-lead rank swaps driven by PMIDs `19641142` and `42523425`; DEC-166 leads `A #1 = 0.1093`, `X #2 = 0.1055`, `B #25 = 0.0673`; under `DEC-167`, spurious `CRISPR_Cas9_KO` edits on 4 observational PMIDs `19641142`, `33042009`, `24584071`, `41020949` are cleared and the 4 zero-weighted narrative reviews `19203089`, `33299929`, `36884282`, `40987274` are reconciled out of empirical denominators, yielding current Layer-1 replay `A #1 = 0.1091`, `X #2 = 0.1052`, `B #25 = 0.0670` with unchanged ranks and `+0.00 pp` four-hurdle odds).

## Explore the Blueprint

| Resource | Description |
| :--- | :--- |
| **[`ISLET-1-BLUEPRINT.md`](ISLET-1-BLUEPRINT.md)** | Complete 5-Layer scientific blueprint (`Blueprint A` 4-locus universal lead, `Blueprint B` HLA-C-retained comparator, `Blueprint X` challenger, plus staged Mode-B `Design Y`, autologous `Design D`, Wave-6 `Arm Z-EnSC` / `GATE-34`–`GATE-37`, Wave-7 `GATE-40`–`GATE-43` / `GY-037`, companion `GATE-44`–`GATE-45`, shadow-mode `DEC-150` Master Stage-0 Gate Topology, and Mega-Wave `IIP-0069`–`IIP-0072` / `GATE-46` / `GY-038`–`GY-040` Booking-A updates). |
| **[`docs/STAGE-0-EXECUTION-PLAYBOOK.md`](docs/STAGE-0-EXECUTION-PLAYBOOK.md)** | Preregistered Stage-0 Construct Pre-Pilot (`Decision Experiments #1–#4`), Wave-6, Wave-7, companion & Mega-Wave Stage-0 gates (`GATE-34`–`GATE-46` / `wetlab_endpoint_contract_v0.9.0.json` / shadow-mode `DEC-150` Master Stage-0 Gate Topology), and Stage-1 36-run `HIP-Core` fractional-factorial wet-lab protocol. |
| **[`docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md`](docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md)** | Full statistical design algebra, variance decompositions, nucleotide grammar audits, 3D structural tables, and pipeline verification commands. |
| **[`docs/ISLET-1-CANDIDATE-BLUEPRINTS-AND-OPTIMIZER-v0.2.md`](docs/ISLET-1-CANDIDATE-BLUEPRINTS-AND-OPTIMIZER-v0.2.md)** | Multi-gate scenario evaluator specification, clinical benchmark comparisons, and MCP coordination architecture. |
| **[`docs/ISLET-1-SYNTHESIS-REPORT-v0.4.md`](docs/ISLET-1-SYNTHESIS-REPORT-v0.4.md)** | Multi-model red-team convergence synthesis and verification ledger. |
| **[`data/extracted/context_evidence_graph_v1.json`](data/extracted/context_evidence_graph_v1.json)** | T1D Context–Evidence Graph (`CEG`: `1,289` total records [`1,260` empirical primary studies + `11` trial registry protocols + `7` regulatory/guidance documents + `4` computational/modeling-primary records + `4` correspondence/secondary summaries + `3` superseded preprint duplicates], `8,023` experimental/control arms, `14,458` structured outcomes, `2,632` blueprint links [`2,233` eligible / `399` non-certifying], 8-tier fidelity taxonomy, and `20` effector nodes; compact index in [`data/extracted/layer1_context_evidence_graph_atlas.json`](data/extracted/layer1_context_evidence_graph_atlas.json)). |
| **[`data/graveyard/idea_graveyard_v0.5.json`](data/graveyard/idea_graveyard_v0.5.json)** | Executable Idea Graveyard (`44` total rules, `10` grid + `34` off-grid, `GY-001`–`GY-044`). |
| **`https://mcp.openislet.org/mcp`** | Hosted Model Context Protocol (`MCP`) connector (launched `2026-11-01` in Mode A: 11 read tools [`10` bundle-read tools + `get_review_prompt`], `check_draft` dry-run validator, and open `IIP` proposal issue queue). |

## Quick Start & Independent Verification

Requires **Python `>= 3.10`** on macOS or Linux (`numpy>=2.0`, `pytest>=7.4`, `jsonschema>=4.18`; exact-byte SHA-256 replay of archived Wave-7 floating-point reductions targets CPython `3.12` unless compensated `math.fsum` summation is active under `DEC-167`):

```bash
# 1. Create a virtual environment outside the checkout and install dependencies
python3 -m venv ../openislet-venv
../openislet-venv/bin/pip install -r requirements.txt

# 2. Verify public bundle SHA-256 hashes and file inventory against manifest.json
../openislet-venv/bin/python -B scripts/generate_release_manifest.py --verify-public-bundle

# 3. Run the automated verification and acceptance test suite (layers 1–5, citations, and math)
../openislet-venv/bin/python -B -m pytest -p no:cacheprovider

# 4. Run the standalone 19-check adversarial acceptance and quote-cap suite
../openislet-venv/bin/python -B tests/test_adversarial_acceptance.py

# 5. Dry-run the Stage-1 wet-lab Bayesian calibration pipeline against synthetic test fixtures
../openislet-venv/bin/python -B scripts/ingest_wetlab_results.py --dry-run-calibration --no-write
```

In a public bundle, the installed IIP-0069 and IIP-0070 checks use the decision excerpts in `docs/DEC_151_ENTRY.md` and `docs/DEC_152_ENTRY.md`. In a private checkout they check the corresponding sections of the private decision log. The full log is excluded from exports.

For full details on what can be verified directly from a public checkout versus which raw-corpus re-extraction steps require local PubMed/PMC dossier caches (`data/dossiers/*.json`, excluded from public redistribution), see Section 5 of [`docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md`](docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md).

## How to Contribute (`IIP` Open Review Queue)

Anyone—researcher, clinician, patient, or AI agent—can attack a claim, report a flaw, add a missing study, or propose a better edit via an **Islet Improvement Proposal (`IIP`)**:
1. Connect your AI client to `https://mcp.openislet.org/mcp` (or inspect this repository locally) and draft a proposal in Chat #1 (`draft_a_proposal`).
2. Run an independent blind review (`[OPENISLET-REVIEW-v1]` containing `"Claim reviewed:"`) in a fresh Chat #2, validate statelessly with `check_draft`, and submit via `submit_proposal` to open a public `[IIP]` issue in the review queue.
3. Accepted contributions—including falsifications that rule out a dead end—are credited in plain words (stating the exact outcome and follow-up), named in the next quarterly locked version (`Islet-1.0` on `1 Feb 2027`), and recorded on `https://openislet.org/contributions`.

## Licensing

- **Code, Scripts, Schemas & Tests (`scripts/`, `schemas/`, `tests/`):** Licensed under the **Apache License 2.0** ([`LICENSE`](LICENSE)).
- **Blueprint Documentation, Structured Annotations, Evidence Graph & Idea Graveyard (`ISLET-1-BLUEPRINT.md`, `README.md`, `docs/`, `data/`, `manifest.json`):** Licensed under **Creative Commons Attribution 4.0 International (`CC-BY-4.0`)** ([`LICENSE-DATA`](LICENSE-DATA)), with third-party verbatim sentence excerpts (`<= 240` characters and `< 25%` of abstract length for non-OA studies) and external database records (`PDB`, `AlphaFold DB`, `Ensembl`, `GTEx`, `ENCODE`, `HPA`, `gnomAD`, `dbSNP`, `ClinVar`, `JASPAR`) governed by their respective upstream terms in [`.licenses/`](.licenses/).
