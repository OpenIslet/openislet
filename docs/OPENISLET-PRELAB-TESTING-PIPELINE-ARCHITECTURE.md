# OpenIslet Pre-Lab Testing & Odds-Simulation Pipeline Architecture

**License:** `CC BY 4.0` (project-authored documentation and architectural metadata; executable scripts in `OpenIslet` are `Apache-2.0`; third-party database notices are carried in `.licenses/*.txt`).  
**Pinned Baseline:** `v0.8.0-iip0083` (`DEC-167` post-audit working tree anchored on commit `4bc76375fcc65cc5aea5d6db11893df3bac349a0`; `data/protocols/blueprint_spec_registry.json` SHA-256 `2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79`).  
**Epistemic Boundary:** Computational models cannot prove that a cell therapy works or is safe in humans — only empirical wet-lab qualification (`Stage-0` and beyond) and clinical trials can. OpenIslet's pre-lab pipeline exists to systematically falsify broken specifications, expose physical and common-mode failure regimes, calibrate and filter specialist bio-AI sensors, subject every proposed change to zero-history rival-model blind review, model multi-hurdle portfolio odds transparently, and compress every remaining biological unknown into executable `Stage-0` wet-lab kill tests (`release_authorizing = False`).

---

## 1. High-Level Adaptive Feedback Loop

OpenIslet is built as an **adaptive, evolving, dynamic, and modular six-pillar loop** rather than a one-shot static model. Each pillar enforces explicit provenance, deterministic verification (`python3 -O -B` with zero reliance on `assert` statements), and permanent institutional failure memory so that mistakes caught by physics, literature audits, rival models, or bench assays become executable constraints across every subsequent revision.

```mermaid
flowchart LR
    P1["Pillar 1: Evidence & Idea Graveyard\nCEG (1,259 studies) | Ring-1 (642)\nIdea Graveyard (44 rules)"] --> P2["Pillar 2: 5-Layer Simulation Engine\nL1 Grid (2,160) | L2 DNA/Reg\nL3 3D Struct | L4 3D Physics | L5 Pop"]
    P3["Pillar 3: Adaptive Bio-AI Plug-In Layer\nCalibrate -> Promote, Quarantine (Rule C3),\nor Lock Out (CellGemma GATE-43)"] --> P2
    P2 --> P4["Pillar 4: Multi-Hurdle & Portfolio Odds\n4 Hurdles (H1-H4) | 10 Designs (12 Arms)\nExact 2^12 / 2^20 / 2^24 Solvers"]
    P4 --> P5["Pillar 5: Living MCP & Blind Review Loop\nPublic MCP | Rival-Model Blind Review\n83 Public IIPs | GitHub + Zenodo DOI"]
    P5 -->|"New failures -> new GY rules\nNew gaps -> new Stage-0 gates"| P1
    P5 -->|"Hardened specs & verifiers"| P2
    P4 --> P6["Pillar 6: Stage-0 Wet-Lab Bridge & /checks\n27 Gates (release_authorizing=False)\ningest_wetlab_results.py + /checks v1"]
    P6 -->|"Empirical bench data"| P1
```

---

## 2. Live Post-Audit Inventory Summary (`v0.8.0-iip0083`, `DEC-167`)

Every live count below is reconciled directly against public-bundle `data/protocols/blueprint_spec_registry.json`, `data/protocols/stage0_master_gate_topology_v0.9.1.json`, `data/graveyard/idea_graveyard_v0.5.json`, `data/extracted/documentation_facts_v0.8.0.json`, and `manifest.json`:

| Surface / Dimension | Pinned Post-Audit Count | Structural Breakdown & Non-Conflation Rule |
| :--- | :--- | :--- |
| **Published Designs vs. Topology Arms vs. Layer-1 Grid** | `10` published designs / `12` topology arms / `2,160` Layer-1 grid candidates | `10` published designs = `4` Open public families (`Open-S`, `Open-N`, `Open-C`, `Open-M`) + `6` Reference designs (`A`, `B`, `X` core; `Y`, `D`, `Z` staged). `12` topology arms add `2` conditional staged Open follow-ons (`O-miR-Open`, `Arm-Z-Open-EP`). The `2,160` Layer-1 grid (`480` feasible, `1,680` blocked) is a separate combinatorial search space and is never conflated with the `10` published designs or `12` topology arms. |
| **Allowed Arm–Route Pairs** | `30` allowed arm–route pairs | `12` Reference pairs (`A/B/X` on `R1`/`R2`; `Y/D/Z` on `R3P`/`R4`) + `18` Open pairs (`Open-S` on `4` routes `R3P-Open`, `R2-Open`, `R4-Open`, `4A-OpenV3`; `Open-N`, `Open-C`, `O-miR-Open`, `Arm-Z-Open-EP` on `3` routes each with allogeneic `R4-Open` held pre-`G48-08`; `Open-M` on `2` routes `R3P-Open`, `R2-Open`). |
| **Stage-0 Gates & Arm–Gate Matrix** | `27` registered gates / `324` arm–gate pairs (`12 x 27`) | `2` frozen core gates (`GATE-5`, `GENOMIC-QC-GY006`) + `25` Stage-0 companions (`GATE-0V`, `GATE-28`, `GATE-30`..`GATE-52`). Exclusive `324`-pair partition: `92` required base + `4` route-conditional-only + `3` route-conditional-and-optional-module + `37` optional-module-only + `1` `v0.9.0` candidate extra (`GATE-34` on Design A `v0.9.0` TBP candidate) + `142` explicitly forbidden (`43.83%`) + `45` unlisted (`unclassified_in_arm_record`, preserved explicitly). `0` overlap between required/conditional/optional and forbidden sets. |
| **Idea Graveyard (`GY-001`..`GY-044`)** | `44` rules (`28 BLOCK` / `16 WARN`) | `10` grid rules (`4 BLOCK` / `6 WARN`) + `34` off-grid guardrails (`24 BLOCK` / `10 WARN`; `schema_version: 0.6.0`). An exact match to a precautionary `WARN` rule remains `WARN` and is never promoted to `BLOCK` or biological ground truth. In `/checks` v1, all `44` rules are counted/inventoried; `4` active `WARN` rules (`GY-037`, `GY-042`, `GY-043`, `GY-044`) are displayed as public `governance_rule` claims; Stage-4 `P0-3` applies an evidence-scope check tied to `GY-006` (distinct from running the `GY-006` grid trigger on a particular design), while `P0-4` evaluates shared-node dependence referencing `GY-042` and `GY-044`; live MCP `check_against_graveyard` still evaluates only `A`/`B`/`X` (`10` grid rules) until post-review fold-in wires the `12`-arm off-grid selector spec. |
| **Ring-1 Multi-Tier Study Denominators** | `642` -> `628` -> `627` -> source-reported `618` / `600` (`616` / `598` excluding 2 flagged non-empirical records) | Source `documentation_facts_v0.8.0.json` reports `642` raw extracted -> `628` non-superseded (`-14` superseded preprints) -> `627` active deduplicated (`-1` citation-only) -> `618` source-labeled "active empirical" (`-9` reviews) -> `600` source-labeled "strict peer-reviewed empirical" (`-18` active preprints without in-corpus peer-reviewed twin). Two peer-reviewed records inside those source-reported `618`/`600` counts — `PMID:39266581` (`NON_EMPIRICAL_COMPUTATIONAL_SIMULATION`) and `PMID:39919147` (`NON_EMPIRICAL_COMPUTATIONAL_METHODOLOGY`) — carry non-empirical scope limits and zero empirical intervention weight; excluding only those two records yields `616` and `598` (conditional on the other exclusions, without asserting that every remaining record is proven empirical). Holds `783` arms, `87` reference control arms, `3,220` atomic effects, `244` raw edit entries / `245` expanded gene occurrences. **Strictly separate from CEG.** |
| **Context–Evidence Graph (`CEG`)** | `1,259` structured studies | Screened from `4,015` candidates (`3,339` advanced): `1,230` empirical primary studies + `29` non-empirical/protocol/regulatory/model/duplicate records (`11` trial protocols, `7` regulatory/guidance, `4` computational models, `4` correspondence/secondary, `3` superseded preprint duplicates), `7,975` arms, `14,397` outcomes, `2,602` blueprint links. |
| **Cryptographic Release Inventory** | `1,818` manifest artifacts / `1,036` public-bundle files | `manifest.json` pins `1,818` local-audit artifacts with SHA-256 digests (`0` mismatches); rights-reviewed public export ships `1,036` files (`1,035` allowlisted artifacts + `manifest.json` itself), strictly excluding local-only full-text caches (`data/dossiers/*.json`), unpinned raw trial caches, excluded combinatorial stack-table caches, and local-only maintainer notes. |

---

## 3. Pillar 1 — Dynamic Evidence & Idea Graveyard (Hard Negative Memory)

Every design claim is anchored in versioned, SHA-256-pinned primary literature and registries rather than ungrounded model recall. Every discovered failure mode becomes a machine-checkable rule so discarded mistakes cannot quietly re-enter the blueprint.

| Component | Canonical Files in `OpenIslet` | Architectural Role |
| :--- | :--- | :--- |
| **Corpus Harvest & Ring-1 Extraction** | `scripts/harvest_corpus.py`, `scripts/identify_and_stratify_corpus.py`, `scripts/extract_ring1_corpus.py`, `scripts/build_study_dossiers.py`, `data/extracted/<pmid>.json` | Extracts structured intervention/comparator arms, endpoints, polarity, and span provenance across the `642`-study Ring-1 tier waterfall (`642`/`628`/`627`/source-reported `618`/`600`, or `616`/`598` excluding flagged computational `PMID:39266581` & `PMID:39919147`), keeping local full-text dossiers (`646` total = `642` Ring-1 + `4` auxiliary) quarantined outside the `1,036`-file public bundle with SHA-256 pointers retained in `manifest.json`. |
| **Context–Evidence Graph (`CEG`)** | `scripts/build_context_evidence_graph.py`, `scripts/build_cross_study_graph.py`, `data/extracted/context_evidence_graph_v1.json` | Connects `1,259` T1D studies, `7,975` arms, `14,397` outcomes, `20` effector nodes, and `2,602` blueprint edges under a strict zero-verbatim-republishing public policy (`quote_sha256` digests + exact location pins). |
| **Idea Graveyard (`GY-001`..`GY-044`)** | `data/graveyard/idea_graveyard_v0.5.json` (`schema_version: 0.6.0`) | Encodes `44` hard negative and precautionary rules (`28 BLOCK`, `16 WARN`), including `GY-006` (chromosomal translocation risk), `GY-023` (IAPP amyloid longitudinal gating), `GY-027`/`GY-039` (macroencapsulation hypoxia/FBR cautions), `GY-037` (CellGemma research `WARN`), `GY-041` (Option-C NO-GO biologics block across `91` raw / `85` normalized strings), `GY-042` (shared `PGK1_300` promoter `WARN`), `GY-043` (cloak-free innate NK/macrophage `WARN`), and `GY-044` (dual-switch stress-kinase `WARN`). |
| **Genomic & Population Reference Baselines** | `data/omics/` (`34` gnomAD gene files across `37` JSON artifacts), `data/raw/layer2_genomic_and_jaspar_reference.json`, `data/raw/layer5_dbsnp_clinvar_reference.json`, `scripts/summarize_omics_baseline.py` | Provides versioned human allele frequencies, constraint metrics, TFBS motifs, and ClinVar/dbSNP references for Layers 2 and 5. |
| **Single-Source Registry & Manifest** | `data/protocols/blueprint_spec_registry.json`, `scripts/build_blueprint_spec_registry.py`, `manifest.json`, `scripts/generate_release_manifest.py` | Pins `13/13` core downstream artifacts inside `blueprint_spec_registry.json#source_sha256` (all matching live disk and `manifest.json`) and tracks all `1,818` local-audit repository files (`1,036` public-bundle files). |

---

## 4. Pillar 2 — The 5-Layer Computational Simulation & Verification Engine

Candidate architectures are interrogated across five orthogonal engineering planes, moving from combinatorial search down to exact DNA translations, 3D crystal geometry, transient 3D tissue transport, and cross-species/population translation:

| Layer | Core Modules & Inputs | What It Models & Falsifies |
| :--- | :--- | :--- |
| **Layer 1 — Combinatorial Stack Evaluator** | `scripts/rank_islet1_stacks.py`, `scripts/engineering_priors.py`, `scripts/verify_iip0078_pw_base_scale_rank_invariance.py` | Evaluates **`2,160`** candidate edit-plus-delivery combinations (`480` feasible, `1,680` blocked by grid graveyard rules) with continuous invariance proofs over parameter sensitivity intervals. Core-3 Layer-1 composite utilities (`A = 0.1091`, `X = 0.1053`, `B = 0.0670`) are relative engineering prioritization indices, never clinical probabilities. |
| **Layer 2 — Sequence, Regulatory & Genetic Plane** | `scripts/run_layer2_perturbation_and_regulatory_plane.py`, `data/constructs/` (`14` tracked FASTA files), `data/extracted/ws3_public_section9p1_metadata.json`, `scripts/verify_iip0055_*`, `verify_iip0073_0076_wave.py`, `verify_iip0080_*` | Performs deterministic DNA-to-protein translation verification, promoter/CpG duplication audits (`PGK1_300` carrying `38` CpGs across both Track 2 v2 switch loci), safe-harbor integration mapping, editor freedom-to-operate (`GATE-49`) locks, and sequence-digest integrity checks. Explicitly separates exact string/digest detection from unmeasured biological outcomes (splicing, rearrangements, diploid copy state). |
| **Layer 3 — 3D Structural & Binder Plane** | `scripts/run_layer3_structural_binder_plane.py`, `data/structures/` (`23` `.pdb`/`.cif` files; `15` experimental PDB + `2` AlphaFold + `4` immune-synapse complexes verified), `scripts/verify_iip0044_*`, `verify_iip0057_*`, `verify_iip0082_*` | Audits deterministic 3D geometry directly on public RCSB PDB coordinates (active-site distances, drug-binding pockets, Foundry biologics `Islet-SHIELD`/`Islet-SORT`/`Islet-GUARD`, switch phosphorylation geometry in `1QTN`, `2J30`, `1NW9`, `1JXQ`, `3ERT`, `5F1A`). Never promotes coordinate plausibility to functional efficacy or release clearance. |
| **Layer 4 — 3D Tissue & Metabolic Physics Twin** | `scripts/run_layer4_tissue_and_metabolic_twin.py`, `scripts/biophysics_phase1_checks.py`, `scripts/verify_iip0033_*`, `0045_*`, `0056_*`, `0067_*`, `0070_*`, `0072_*` | Models 3D finite-volume reaction–diffusion O2 transport (`10` PDE regimes), Krogh limits, core anoxia, H2O2/catalase peroxide burden, hydrated zwitterionic brush pore constriction, transient insulin shut-off (`compute_3d_fvm_insulin_shutoff_t50`), full washout tail sensitivity (including `evaluate_device_insulin_transit_shape_sensitivity_bpr15`, the `BPR-15` `4.338527 min` equal-half-time counterexample where `t90` spans `10.055–19.173 min` and reverses the modeled `3.50 mM` exercise-nadir decision), and tracer step-origin anti-rebasing enforcement (`_resolve_and_verify_tracer_step_origin`, `HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED`). |
| **Layer 5 — Patient Population & Cross-Species Compiler** | `scripts/run_layer5_personalized_patient_compiler.py`, `scripts/verify_iip0050_*`, `0068_*`, `0081_*`, `0083_*` | Simulates `10,000` virtual patients across human HLA-C/HLA-E coverage, CMV-serotyped NK populations, and autoimmune TCR/epitope strata, alongside `58`-protein human/mouse/canine ortholog alignments (`IIP-0083`) documenting `13` cross-species phospho-signaling translation traps. |

---

## 5. Pillar 3 — Adaptive, Modular Bio-AI Plug-In Layer (Calibrate -> Promote, Quarantine, or Lock Out)

OpenIslet treats specialist bio-AI foundation models as **swappable, untrusted modular sensors** governed by two non-negotiable gates: **(1) preregistered empirical calibration against real human-islet controls**, and **(2) `Rule C3` clean-room licensing isolation** preserving `OpenIslet`'s strictly commercial-usable `Apache-2.0` + `CC BY 4.0` distribution boundary.

1. **Empirical Model Calibration & Public Lockout (`CellGemma-e4b`, Apache-2.0):**
   - Evaluated via `scripts/verify_cellgemma_islet_v0_1.py` with locked receipt `data/extracted/cellgemma_islet_v0_1_receipt.json` (model commit `6212145e0131d3744171739ea5232afc6aaa7c76`).
   - Failed preregistered necessary conditions on **both** tracks: `Track 1` Pearson `r = 0.1266` (`D20276` beta CM) and `r = 0.0626833` (`6`-condition Flex beta) vs. `>= 0.25` required; `Track 2` `8`-target RQC aggregate `r = 0.142525` vs. `>= 0.15` required; executed `3` input pseudobulks x `1` draw = `3` samples vs. planned `5 x 3 = 15`; and `142/147` Step-0 runs hit the `4,096`-unit generation cap (`272/351` Phase-1 retained runs hit `3,072`).
   - **Disposition:** Publicly locked out under `GATE-43`; precautionary research warning `GY-037` retained; zero live odds credit (`+0.00 pp`); CellGemma column withheld from `/checks` v1 unless a separate future benchmark clears held-out study/donor controls against deployment-available linear baselines.
2. **Non-Commercial Quarantine (`Rule C3`):**
   - Non-commercial resources — including **AlphaFold Kinome (`CC BY-NC 4.0`, `.licenses/alphafold_kinome_LICENSE.txt`)** and **AlphaGenome 2** direct non-commercial API outputs (`IIP-0074`, `layer2_avi_predictions_available = false`) — stay strictly outside the open repository, build caches, intermediate exports, and public issue prose.
   - Any hypothesis surfaced outside the open repository enters OpenIslet only when independently reproduced from permitted open sources alone (locked blueprint DNA, public RCSB PDB structures, public UniProt orthologs, and peer-reviewed PubMed papers, as executed in `IIP-0082` and `IIP-0083`).
   - In `/checks` v1, `Rule C3` is enforced by recursive upstream provenance DAG inspection (including 3-color cycle detection, closed node grammar, and public-bundle `1,036`-file allowlist enforcement) plus license-allowlist verification — blocking export even if all restricted model names and numerical outputs are stripped — backed by secondary literal pattern checks.
3. **Honest Provenance for Private Structural Runs (`IIP-0074` WS5A):**
   - Prior `IIP-0074` WS5A structural runs (`Boltz-2 v2.2.1`, `OpenFold3-patched`, `Protenix-v1` homodimers for `Switch2_C_Cterm` and `Switch2_D_Cterm_DEVDGGSP`, plus a separate `5.0 ns` explicit-solvent `OpenMM` MD trajectory on the **apo `Switch2_C_Cterm` monomer only**, with no 4-OHT-bound homodimer MD) are archived explicitly as *reported, raw private runs unverified in the public verifier* (AST-verified `run_gate_w6(..., ws5a_results=None, ws5a_manifest=None)` at `scripts/verify_iip0073_0076_wave.py:13054-13060`, specifically lines `13057-13058`). They confer zero biological or `GATE-48` clearance.
4. **Plug-In Extensibility:**
   - Future open-weight virtual-cell, structural, or regulatory models plug into the exact same calibration and `Rule C3` provenance contract: no column or odds weight is conferred before held-out empirical validation, and superseded or failing tools are retired visibly without rewriting historical receipts.

---

## 6. Pillar 4 — Multi-Hurdle & Portfolio Odds Simulation Engine

Rather than burying assumptions inside a single opaque number, OpenIslet decomposes computational success odds across **four explicit biological and engineering hurdles** and **parallel independent design tracks**:

- **Four Hurdles:** `H1` (stem-cell-derived islet maturation and glucose-responsive function) x `H2` (durable allo-immune evasion without chronic systemic immunosuppression) x `H3` (autoimmune T1D recurrence resistance) x `H4` (long-term vascularization, oxygenation, and graft survival).
- **Transparent Computational Convention:** All headline odds are explicitly computational conditional probabilities assuming each staged design works as designed and passes its `Stage-0` wet-lab safety checks before clinical trials; they are not clinical cure probabilities.
- **Two Parallel Architecture Tracks (`10` Published Designs / `12` Topology Arms across `30` Allowed Arm–Route Pairs):**
  - **Open Track (provisional open-access architectures, subject to `GATE-46` legal FTO review):**
    - *Tier-1 locked core (3 arms):* `Open-S` (`D-Open-v2`, autologous hiPSC, `4` routes), `Open-N` (`O-Null-v2`, allogeneic fusion-free hiPSC, `3` routes, `R4-Open` held), `Open-C` (`X-Open-v2`, HLA-C-retained hiPSC, `3` routes, **explicitly held pending an executed Kyoto/CiRA licence agreement under `GATE-46`**).
    - *Regional volunteer haplobank fallback (1 arm):* `Open-M` (`ISLET1_OPEN_OHAPLO_V1`, `2` routes `R3P-Open`/`R2-Open`, `track2_v2_arm_id = null`, excluded from active Track 2 v2 core/5-arm headlines).
    - *Tier-2 conditional staged follow-ons (2 arms, not counted in the `10` published designs):* `O-miR-Open` (pending deferred `B2M-miR` + unfused `HLA-G1` donor) and `Arm-Z-Open-EP` (pending `GATE-37` EnSC bank-stage lock and `GATE-47` empirical `4A-OpenV3` qualification).
  - **Reference Track (6 published designs; may incorporate patented components):**
    - *Core 3:* Design `A` (`ISLET1_DESIGN_A_V080_REF`, frozen `v0.8.0` baseline; separate `ISLET1_DESIGN_A_V090_TBP_CANDIDATE`), Design `B` (`ISLET1_DESIGN_B_V090`), Design `X` (`ISLET1_DESIGN_X_V090`).
    - *Staged 3 (active Wave-6 megawave):* Design `Y` (`ISLET1_DESIGN_Y_V3`), Design `D` (`ISLET1_DESIGN_D1B_LEAN_K2`), Design `Z` (`ISLET1_ARM_Z_ENSC_V090`).
- **Exact Combinatorial Portfolio Solvers & Baseline Invariance:** `scripts/verify_iip0034_*`, `0035_*`, `0042_*`, `0058_*`, `0072_*`, `verify_phase1_megawave_2p24.py`, `verify_track2_v2_open80.py`, `verify_iip0080_*`, and `verify_iip0081_*` evaluate exact `2^12` / `2^20` / `2^24` / `2^(4n)` inclusion–exclusion portfolio probabilities across shared-mode correlation sweeps (`phi`), route availability, and adverse-event downsides. Strict zero-leakage isolation keeps the frozen Core-3 baseline (`54.1163%` modular / `50.7782%` locked) invariant whenever an IIP leaves `A/B/X` untouched, and enforces `+0.00 pp` on every pre-lab verification, warning, or audit record.

---

## 7. Pillar 5 — Living MCP, Open Governance & Rival-Model Blind Review Loop

OpenIslet stays self-correcting through open machine-readable access and multi-model adversarial review:

- **Public MCP & Open Starter Pack (`https://mcp.openislet.org/mcp`, `https://openislet.org/start`):** Serves the SHA-256-pinned blueprint, `1,259`-study CEG, `44` Idea Graveyard rules, and `21` open questions (`OQ-001`..`OQ-021`) to any scientist or frontier AI system. Currently in live `connector/src/server.ts`, `get_blueprint_overview` advertises all `12` topology arms while named `check_against_graveyard` accepts only `A`/`B`/`X` (`10` grid rules); `/checks` v1 specifies the exact `12`-arm off-grid lookup contract (`graveyard_12arm_selector_spec.json`, preserving the `10`-design vs. `12`-arm boundary) and stages the read-only `get_prelab_checks` core handler for post-review fold-in into live `connector/src/server.ts`.
- **Cold-Start Zero-History Blind Review (`83` Public IIPs `IIP-0001`..`IIP-0083`):** Every proposed Islet Improvement Proposal must pass automated template, citation, and quote-fingerprint checks, compile into deterministic zero-`assert` Python verifier code, survive an independent zero-history blind review (`[OPENISLET-REVIEW-v1]`) by a distinct frontier model family, and archive publicly on GitHub with an immutable Zenodo DOI.
- **Documented Live Self-Corrections:**
  - `IIP-0080` (`DEC-162`): Caught both Track 2 v2 whole-graft safety switches sharing the identical `300-bp` `PGK1_300` promoter (`38` CpGs) -> logged `GY-042` + paired-clone Day-60 `G48-02` silencing diagnostics (`+0.00 pp`).
  - `IIP-0081` (`DEC-163`): Caught cloak-free `Open-N` (`O-Null-v2`) and `Arm-Z-Open-EP` lacking a mandatory primary human NK and macrophage kill check -> added `GATE-52` (`GATE-46-ONULL`), `GY-043`, and `OQ-021` (`+0.00 pp`).
  - `IIP-0082` & `IIP-0083` (`DEC-164` / `DEC-165`): Verified candidate dual-switch stress-kinase sites from locked DNA/PDB coordinates and aligned `58` human/mouse/canine orthologs uncovering `13` cross-species phospho-signaling traps -> added `GY-044`, permanent `Rule C3` licensing boundary, and read-only Stage-0 checklists (`+0.00 pp`).
  - `DEC-167`: Completed Round-2 full blueprint audit remediation, locking `GATE-51`'s default `evidence_tier=None` fail-closed posture and non-waivable phagocytosis ceilings (`<= 5.0%`), deprecating `GATE-40` on Wave 6+ (`142` forbidden arm–gate pairs), and reconciling Ring-1 vs. CEG denominators.

---

## 8. Pillar 6 — Executable Bridge to Wet Lab (`27` Stage-0 Gates + `/checks` v1 Claim Ledger)

Pillars 1 through 5 converge on one operational objective: ensuring every wet-lab experiment and assay answers the highest-value falsifiable question cleanly.

- **`27` Executable Stage-0 Gates (`data/protocols/stage0_master_gate_topology_v0.9.1.json`, `stage0_decision_tree_v1.json`, `docs/STAGE-0-EXECUTION-PLAYBOOK.md`):**
  - Maps all `324` arm–gate pairs (`92` required base, `4` route-conditional-only, `3` route-conditional-and-optional-module, `37` optional-module-only, `1` `v0.9.0` extra, `142` forbidden, `45` unclassified-in-arm-record) in `READ_ONLY_SHADOW_MODE` (`release_authorizing = False`, `39/39` self-tests verified).
  - Empirical bench receipts enter strictly through `scripts/ingest_wetlab_results.py` and `scripts/wetlab_contract.py` (`ARCHIVE_AUTH_VERIFIED` custody required before any gate can leave shadow mode; `GATE-46`/`GATE-47` additionally require signed legal FTO opinions and empirical perifusion/pressure qualification).
- **Modular Claim-Level Verification Ledger (`/checks` v1 — Specified in `IIP-CHECKS-V1-CLAIM-LEVEL-VERIFICATION-LEDGER.md`):**
  - Formalizes pre-lab verification as an append-only ledger of typed, source-bound claims (`openislet_checks_claim_v1.0.0`) with separated **Run key**, **Assessment key**, and **`Rule C3` Publication Permission** (strictly enforcing the `1,036`-file public-bundle allowlist), **5 orthogonal display states**, **10 adversarial refusal/acceptance cases**, **4 zero-GPU P0 consistency checks** (whole-product consistency, cross-obligation feasibility intersection, genome-integrity scope honesty, safeguard common-failure graph ablation), **independent Stage-5 PDE/analytic transport verification**, and **3 audited retrospective cases** (`βAir`, `PEC-Direct`, `VX-264`) alongside an empty RFC 3161 prospective pre-commitment lane.
  - Compiles one immutable, rights-reviewed `28`-claim public snapshot (`openislet_checks_public_export_v1.0.0`, `+0.00 pp` odds isolation, `0` new Gate IDs) accompanied by a staged static `checks.astro` overlay and staged `connector/src/core/checks.ts` handler (`getPreLabChecks`); wiring `get_prelab_checks` and the `12`-arm `check_against_graveyard` lookup into live `connector/src/server.ts`, adding the snapshot to live `scripts/generate_release_manifest.py`, and deploying `openislet.org/checks` are explicitly deferred to post-review fold-in.
