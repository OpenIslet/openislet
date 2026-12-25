<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset=".github/openislet-mark-dark.svg">
    <img src=".github/openislet-mark.svg" width="80" height="80" alt="OpenIslet">
  </picture>
</p>

<h1 align="center">OpenIslet</h1>

<p align="center"><strong>OpenIslet is an open-source project working towards a cure for type 1 diabetes (T1D). We use AI to compare studies and check designs for replacement insulin-producing cells. The designs still need laboratory testing.</strong></p>

<p align="center"><a href="https://openislet.org/blueprint">Explore the blueprint</a> · <a href="https://openislet.org/ceg/library.html">Check the evidence</a> · <a href="https://openislet.org/checks">Review model checks</a> · <a href="https://openislet.org/start">Suggest an improvement</a></p>

**Current figures for readers and AI assistants** · [Project facts and sources](https://openislet.org/facts) · [Plain text](https://openislet.org/llms.txt)

In the [25 December 2026 blueprint](https://openislet.org/blueprint#changelog), the library lists **10,671 sources**, the evidence graph covers **2,878 study and report records** and the ranking dataset contains **642 study records**. These collections overlap.

Our goal is for people with type 1 diabetes to live without insulin injections or pumps, without episodes of low blood sugar, and **without lifelong anti-rejection drugs**.

**Islet-1** is our blueprint for replacing the insulin-producing cells lost in type 1 diabetes. The idea is to grow small groups of cells called *islets* from stem cells — using **zero deceased organ donors** (universal off-the-shelf banks scale from one screened living volunteer stem-cell line in bioreactors). These islets would sense changes in blood sugar and release insulin when needed.

Two of the hardest questions are how to protect the new cells from the immune attack that caused the diabetes in the first place, and how to keep them supplied with oxygen while new blood vessels grow.

We organise **Open designs** into two pathways aiming to avoid commercial patent licences. The **Primary Open Pathway** assumes a short course of anti-rejection (immune-calming) drugs around the time of transplant, followed by planned complete withdrawal — no lifelong anti-rejection drugs. The **Zero-Drug Foundation** assumes no systemic anti-rejection drugs at any stage. We also publish **Reference designs** (Designs A, B, C, D, X, Y, and Z — now including **Design C**, formerly Open-C / X-Open, reclassified because it requires a Kyoto/CiRA licence) so anyone can compare every approach side by side.

**Where we are today**  
Islet-1 is still at the computer modelling stage (Stage 0). We use published studies, 3D simulations, and protein models to find weaknesses and strengthen the blueprint before laboratory testing.

The **Primary Open Pathway** model (`IIP-0087`) estimates that at least one combination of cells and delivery route clears all four hurdles in **92.68%** of scenarios with five designs. It counts Open-S, Open-N, Open-R, the provisional null-Z variant and Open-G, which is on hold. With the same assumptions but only the four designs **without Open-G**, the estimate is **92.37%**. Both estimates exclude Reference Design C, the regional fallback Open-M and academic backups.

The **Zero-Drug Foundation** (`IIP-0086`) uses the same four designs under different assumptions. The unchanged `IIP-0085` projection is **78.52%**, or **77.93%** on nine non-R5 pairings. Staged estimates range from **82.20% to 84.22%**. The earlier six-design zero-drug baseline remains **82.91%** (**80.98%** without held Open-G).

A separate model ranks 2,160 Reference combinations on paper — its score tells us their order and does not enter the four-hurdle calculation. These estimates show how designs compare under our assumptions; they are uncalibrated and cannot tell us whether a treatment will work in people.

## Explore the Blueprint

| Resource | Description |
| :--- | :--- |
| **[`ISLET-1-BLUEPRINT.md`](ISLET-1-BLUEPRINT.md)** | Complete 5-Layer scientific blueprint (`Blueprint A` 4-locus universal lead, `Blueprint B` HLA-C-retained comparator, `Blueprint X` challenger, plus staged Mode-B `Design Y`, autologous `Design D`, Wave-6 `Arm Z-EnSC` / `GATE-34`–`GATE-37`, Wave-7 `GATE-40`–`GATE-43` / `GY-037`, companion `GATE-44`–`GATE-45`, shadow-mode `DEC-150` Master Stage-0 Gate Topology, and Mega-Wave `IIP-0069`–`IIP-0072` / `GATE-46` / `GY-038`–`GY-040` Booking-A updates). |
| **[`docs/STAGE-0-EXECUTION-PLAYBOOK.md`](docs/STAGE-0-EXECUTION-PLAYBOOK.md)** | Preregistered Stage-0 Construct Pre-Pilot (`Decision Experiments #1–#4`), Wave-6, Wave-7, companion & Mega-Wave Stage-0 gates (`GATE-34`–`GATE-46` / `wetlab_endpoint_contract_v0.9.0.json` / shadow-mode `DEC-150` Master Stage-0 Gate Topology), and Stage-1 36-run `HIP-Core` fractional-factorial wet-lab protocol. |
| **[`docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md`](docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md)** | Full statistical design algebra, variance decompositions, nucleotide grammar audits, 3D structural tables, and pipeline verification commands. |
| **[`docs/ISLET-1-CANDIDATE-BLUEPRINTS-AND-OPTIMIZER-v0.2.md`](docs/ISLET-1-CANDIDATE-BLUEPRINTS-AND-OPTIMIZER-v0.2.md)** | Multi-gate scenario evaluator specification, clinical benchmark comparisons, and MCP coordination architecture. |
| **[`docs/ISLET-1-SYNTHESIS-REPORT-v0.4.md`](docs/ISLET-1-SYNTHESIS-REPORT-v0.4.md)** | Multi-model red-team convergence synthesis and verification ledger. |
| **[Search the evidence library](https://openislet.org/ceg/library.html)** | Search 10,671 bibliographic records by title, identifier or topic. Follow links to the original publications and check the scope of each finding. |
| **[Context–Evidence Graph](data/extracted/context_evidence_graph.json)** | The graph links 2,878 records to 9,612 study arms or report contexts, 18,776 outcome records and 4,221 evidence links. See the [paper](https://openislet.org/ceg/context-evidence-graph.pdf) and [reference implementation](https://github.com/openislet/ceg). |
| **[Computational input](data/extracted/context_evidence_graph_v1.json)** | Reproduce the [graph atlas](data/extracted/layer1_context_evidence_graph_atlas.json) with 1,289 records, 8,023 arms, 14,458 outcomes and 2,632 blueprint links. The other 1,589 reports in the full graph support literature review and carry no numerical weight in the rankings or odds. |
| **[`data/graveyard/idea_graveyard_v0.5.json`](data/graveyard/idea_graveyard_v0.5.json)** | Executable Idea Graveyard (`44` total rules, `10` grid + `34` off-grid, `GY-001`–`GY-044`). |
| **`https://mcp.openislet.org/mcp`** | The connector provides the `search_literature` tool for publications and descriptive findings, tools to inspect the computational evidence, the `check_draft` validator and the proposal queue. |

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
1. Start at [openislet.org/start](https://openislet.org/start) or connect your AI client to `https://mcp.openislet.org/mcp` (or inspect this repository locally) and draft a proposal in Chat #1 (`draft_a_proposal`).
2. Run an independent blind review (`[OPENISLET-REVIEW-v1]` containing `"Claim reviewed:"`) in a fresh Chat #2, check both files with `check_draft`, and remove any personal or medical details. Publish only with explicit consent to share both files (plus any attached lab results) publicly under `CC-BY-4.0` credited to your GitHub account: if signed in, `submit_proposal` opens the public `[IIP]` issue; otherwise it returns a private link to finish on the web form within 24 hours.
3. Accepted contributions—including falsifications that rule out a dead end—are credited in plain words (stating the exact outcome and follow-up), named in the next quarterly locked version (`Islet-1.0` on `1 Feb 2027`), and recorded on `https://openislet.org/contributions`.

## Licensing

- **Code, Scripts, Schemas & Tests (`scripts/`, `schemas/`, `tests/`):** Licensed under the **Apache License 2.0** ([`LICENSE`](LICENSE)).
- **Blueprint Documentation, Structured Annotations, Evidence Graph & Idea Graveyard (`ISLET-1-BLUEPRINT.md`, `README.md`, `docs/`, `data/`, `manifest.json`):** Licensed under **Creative Commons Attribution 4.0 International (`CC-BY-4.0`)** ([`LICENSE-DATA`](LICENSE-DATA)), with third-party verbatim sentence excerpts (`<= 240` characters and `< 25%` of abstract length for non-OA studies) and external database records (`PDB`, `AlphaFold DB`, `Ensembl`, `GTEx`, `ENCODE`, `HPA`, `gnomAD`, `dbSNP`, `ClinVar`, `JASPAR`) governed by their respective upstream terms in [`.licenses/`](.licenses/).

<details>
<summary>How the model estimates are calculated</summary>

- **Modular matching rule:** One cell design must pass the first three hurdles together (controlling blood sugar, avoiding rejection without chronic anti-rejection drugs, and withstanding recurrent autoimmunity), while a compatible delivery route can satisfy hurdle 4 under shared ceilings and shared-failure coupling.
- **Single-design assigned-route estimates:** In the earlier six-design zero-drug comparison (IIP-0085), individual designs paired with their assigned routes range from 49.55% to 57.71% (Open-S 57.71%, Open-N 55.29%, Open-C (now Reference Design C) 53.16%, Open-R 52.89%, Open-Z 49.87%, early concept Open-G 49.55%). The earlier five-design calculation gave about 36% to 42%.
- **Central vs stricter coupling and sensitivities:** At central shared-failure coupling (φ = 0.25, matching the six-design Reference comparison at 73.52% and earlier five-design Open baseline at 69.94%), the earlier six-design zero-drug model gives **82.91% modular** (81.67% assigned fixed routes; **80.98%** leaving out Open-G while keeping all six routes). At stricter coupling (φ = 0.50), it gives **81.40% modular** (80.12% assigned fixed routes; **79.51%** flexible / 77.63% fixed without Open-G; 80.42% whole-mask pairwise lower bound under full 6×6 routing; 79.31% feasible pairwise fixed-route counterexample; 78.44% lowest fixed-route stress case across variants). The zero-drug engraftment model excludes anti-rejection drugs and added non-insulin biologics while allowing temporary insulin support during an initial 90-day post-transplant taper. These six-design estimates assume all six routes are available, all 36 pairings are compatible, and lab and patent checks pass. Full 13-step comparison: [`docs/IIP-0085-OPEN80-CLASS0-SIX-ARM-RESEARCH-FRONTIER.md`](docs/IIP-0085-OPEN80-CLASS0-SIX-ARM-RESEARCH-FRONTIER.md).
- **Separate 2,160-design Reference ranking model:** `pw_base_scale = 0.08` scales engineering priors across fixed Reference stacks (A #1 = 0.1091, X #2 = 0.1053, B #25 = 0.0670); across the 12,960 pooled paediatric gate-logit evaluations, independently rounded variance shares are 97.01% structural, 2.88% twice covariance, and 0.12% empirical gene signal (summing to 100.01%). That ordinal score does not enter the four-hurdle odds. Earlier 3-Reference A/B/X (54.12% modular) uses zero additional residual coupling on hurdles 2–3. Our [checks ledger](https://openislet.org/checks) records 0/3 eligible out-of-sample retrospective replays and 0 registered prospective predictions so far.

</details>

<details>
<summary>Technical details for verification</summary>

> - **What it is:** The Islet-1 research blueprint (`v0.8.0-iip0093`, through `IIP-0093`, latest decision `DEC-176`, baseline `v0.8.0` open draft, launched 1 November 2026) includes `44` machine-actionable Idea Graveyard rules (`10` grid + `34` off-grid, `GY-001`–`GY-044`).

The full repository has `1,860` pinned files. For the files included in this public copy, see `public_export_file_inventory` in [the manifest](manifest.json).

For comparison with the reference designs, the current Layer-1 replay `A #1 = 0.1091`, `X #2 = 0.1052`, `B #25 = 0.0670` reports model scores, not clinical probabilities. See the [derivations and audit tables](docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md) for the calculations.

*Clarification (2026-12-18): the authoritative current Layer-1 ranking and `ISLET-1-BLUEPRINT.md` report `X #2 = 0.1053` (`A = 0.1091`, `X = 0.1053`, `B = 0.0670`). The historical `0.1052` line above is preserved verbatim for the pinned `IIP-0084` / `CONTRADICTION-02` verification record.*

</details>

[OpenIslet website](https://openislet.org) · [Website repository](https://github.com/OpenIslet/website)
