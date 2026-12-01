# TNF-α + IFN-γ Intrinsic Mitochondrial Apoptosis Qualification Note (`IIP-0049` / `DEC-129` / `GY-032`)

**Status:** Accepted (`outcome:changed-blueprint`, **`IIP-0049`** / **`DEC-129`**, off-grid Idea Graveyard guardrail **`GY-032`** / `OFFGRID_GUARD_022_UNATTRIBUTED_TNFA_IFNG_STAT1_BIM_INTRINSIC_APOPTOSIS`; **`+0.00 percentage points`** live computational headline odds; Option-2 Zero-LIMS-Touch).
**Contributor:** Hayley (`@hsmosshs`, [Issue #49](https://github.com/openislet/openislet/issues/49)).
**Scope:** Applies across all five Islet-1 portfolio architectures (**Designs A, B, and X** plus staged Mode-B **Design Y** and **Design D**), with design-stratified upstream cytokine exposure and multi-lineage (`beta`, `alpha`, `delta`, `PLVAP+ iEC`, `pericyte`) Stage-0 attribution. Frozen Layer-1 scores (`2,160` stacks), frozen LIMS contracts (`scripts/wetlab_contract.py`, `scripts/ingest_wetlab_results.py`, `data/protocols/wetlab_endpoint_contract_v0.8.0.json` at `366 / 77 / 122`), `10` grid-firing Idea Graveyard rules, and all pre-existing construct FASTAs remain byte-invariant.

---

## Plain-English Summary

Even when transplanted stem-cell islet cells hide their classical HLA flags, host immune cells can pick up graft debris and release inflammatory alarm signals nearby (`GY-010`). Blueprint `v0.8.0` intentionally keeps two signal antennas switched on—**`STAT1`** (`GY-001`) and **`TNFRSF1A`** (`GY-016`)—because inflammation-triggered protection at *CXCL10* (`SERPINB9` and `PD-L1`) and *B2M* `Arm 1B` (`Syn_5xISRE_minP` driving `HLA-E`) depends on those signals, while existing bystander shields focus primarily on **IL-1β** (`IL1R1` knockdown or `IL1RN`) and **FasL** (`FAS` knockdown).

Published human-islet and beta-cell studies show that **TNF-α plus IFN-γ** can trigger cell self-destruction from the inside via a mitochondrial route (**`STAT1 → Bim [BCL2L11] / DP5 [HRK] / PUMA [BBC3] → cleaved caspase-9`**) without requiring IL-1β or FasL. Existing OpenIslet protections are **partial rather than zero**—intact `TNFAIP3/A20` (`GY-007`), `SERPINB9` inhibition of extrinsic `caspase-8/-10`, and upstream immune damping (`PD-L1`, plus `CD200`/`VTCN1`/`CD64t` in Designs Y/D and Wave-5 `Islet-SHIELD`) all reduce parts of the cascade—but the transcriptional `STAT1 → Bim/DP5/PUMA → caspase-9` arm is unguarded, unnamed in the prior `31` Idea Graveyard rules, and untested in isolation because Stage-0 cytokine killing assays pool `TNF-α` with `IL-1β` (or `TRAIL`).

`IIP-0049` (`DEC-129`) therefore registers off-grid Idea Graveyard precaution **`GY-032`** (`OFFGRID_GUARD_022`, `WARN`, `31 → 32` total rules, `21 → 22` off-grid guardrails) and adds a low-cost **two-stage decomposed cytokine-pair screen**—starting with a single Stage-1 plate comparing `IL-1β + IFN-γ` against isolated `TNF-α + IFN-γ` (`zero IL-1β`, `zero TRAIL`) in ALK5i-free Stage-7 SC-islets—before crediting `IL1R1`/`IL1RN`/`FAS` comparators with full bystander-cytokine coverage.

---

## 1. Primary Literature Synthesis & Explicit Epistemic Boundaries

1. **STAT1-mediated BH3-only (`Bim`/`DP5`/`PUMA`) mitochondrial apoptosis under `TNF-α + IFN-γ` without `IL-1β`:**
   - Barthson et al. 2011 (`PMID:21937453`, `PMC3234786`) showed in dispersed primary human islets that `TNF-α + IFN-γ` induces `DP5` (`HRK`), `PUMA` (`BBC3`), and `Bim` (`BCL2L11`), triggers `caspase-3` cleavage and apoptosis, and is substantially rescued by `Bim` silencing; in rat `INS-1E` beta cells, `TNF-α + IFN-γ` triggered mitochondrial cytochrome *c* release and cleavage of `caspases -9, -7, and -3` (Fig. 1C), and apoptosis was **not prevented by `IL-1ra`** whereas `IL-1β + IFN-γ` cell death was protected (Fig. 2C). *Species/dose boundary:* Fig. 1C (`caspase-9`) and Fig. 2C (`IL-1ra`) are rodent `INS-1E` data, and dispersed human-islet exposure used high sustained doses (`500 U/mL` human IFN-γ + `1,000 U/mL` murine TNF-α for `48 h`).
   - Kim et al. 2012 (`PMID:22916047`, `PMC3422709`) independently showed in dispersed primary human islet cells (`1,000 U/mL` IFN-γ + `10 ng/mL` TNF-α over 5 days) that `IFN-γ + TNF-α` synergistically induced apoptosis via `STAT1` / `IRF-1` while single cytokines did not and adding `IL-1β` had only a minor additional effect.
   - Moore et al. 2011 (`PMID:20980260`, `PMC3020778`) identified `STAT1` as a master regulator of pancreatic beta-cell apoptosis acting through `DP5` induction, and Santin et al. 2012 (`PMID:23152055`, `PMC3542594`) showed interferon-driven beta-cell mitochondrial death via `DP5`, `Bim`, and `PUMA`.
2. **Absence of an isolated `TNF-α + IFN-γ` arm in published human SC-beta cytokine studies:**
   - Dettmer et al. 2022 (`PMID:35122482`, `PMC8960637`) demonstrated rapid, NO-independent `caspase-3/7` activation via both extrinsic and intrinsic pathways in human SC-beta cells—which were more sensitive than non-insulin cells—but tested only a pooled triple cocktail (`IL-1β + TNF-α + IFN-γ`).
   - Demine et al. 2020 (`PMID:31900242`, `PMC6942385`, Ring-1) tested human iPSC-derived beta cells under `IL-1β + IFN-γ` and `IFN-α`, without an isolated `TNF-α + IFN-γ` arm.
3. **Why existing blueprint shields cover only part of the pathway (and why obvious downstream edits are fenced):**
   - **Extrinsic vs intrinsic `SERPINB9` split:** Kummer et al. 2007 (`PMID:17479112`) showed `SERPINB9` (`PI-9`) directly inhibits active apical `caspase-8` and `-10` (and can attenuate death-receptor / TNF extrinsic killing in tumor lines), while Cunningham & Shapiro 2007 (`PMID:17490628`, `PMC3655900`) showed high-level `PI-9` blocks perforin/granzyme and Fas killing but has **no effect on intrinsic mitochondrial (etoposide) apoptosis**. Thus `SERPINB9` does not cover `STAT1 → Bim/DP5/PUMA → cleaved caspase-9`.
   - **Intact brakes & design-stratified upstream exposure:** Blueprint rules already retain `TNFAIP3/A20` (`GY-007`), `CASP8`/`FADD` (`GY-012`), and `PD-L1` (`Locus 3`), and upstream cytokine production is further damped unevenly across the five designs—Core Designs `A`, `B`, and `X` carry fewer upstream dampers than staged `Design Y` (`CD200`, `VTCN1`, `CD64t`), `Design D` (`CD64t`, `CD46`, `VTCN1`), and Wave-5 `Islet-SHIELD` (indirect `HLA-DQ` blockade). Selective `TYK2` inhibition blocks `IFN-α` rather than `IFN-γ` signaling (`Dos Santos et al. 2023 PMID:37854597`, `PMC10579912`; note `deucravacitinib` is a small-molecule EndoC-βH1 comparator distinct from genetic `TYK2 P1104A` and still conferred partial protection against `IFN-γ + IL-1β`).
   - **Fenced downstream anti-apoptotic edits & narrow anti-TNF window:** `GY-001` locks `STAT1`/`JAK1` intact; `GY-016` locks `TNFRSF1A` intact; `GY-026` blocks `XIAP` overexpression because `XIAP BIR3` inhibits `caspase-9` / `iCasp9`; `GY-018`/`GY-019` guard `BCL2L1` (`20q11.21`). For exogenous TNF blockade, Brandhorst et al. 2021 (`PMID:33679137`, `PMC7926188`) showed a narrow human-islet etanercept window—`5 µg/mL` preserved normoxic integrity and improved survival/function under `2% O2` hypoxia, whereas `>= 10 µg/mL` impaired viability and GSIS—and any systemic/local anti-TNF drug violates `Design A`'s unconditional drug-free policy and risks blunting `CXCL10` induction once `IL1R1` is suppressed.

---

## 2. Full-Repository Audit Reconciliation (`v0.8.0`)

Auditing the full OpenIslet repository (including files outside the public starter pack) confirms that `Bim` (`BCL2L11`), `PUMA` (`BBC3`), and `DP5` (`HRK`) appear **`0` times** across `ISLET-1-BLUEPRINT.md`, `docs/STAGE-0-EXECUTION-PLAYBOOK.md`, `data/graveyard/idea_graveyard_v0.5.json`, `data/protocols/stage0_decision_tree_v1.json`, and `data/protocols/wetlab_endpoint_contract_v0.8.0.json`, and reveals four exact existing assay surfaces that must be distinguished from the new decomposed apoptosis attribution check:

1. **`stage0_decision_tree_v1.json:521` (`IIP-0018` / `DEC-096` `pre_aav6_2x2_transient_falsifier_and_transcriptome_rescue`):** Already mandates a pre-`AAV6` `2×2` transient `IL1R1 × FAS` knockdown falsifier across `IL-1β`, `mFasL` vs `SA-FasL`, and **`TNF-α + IFN-γ + TRAIL` bypass**. However, pooling `TRAIL` (an extrinsic `DR4/DR5 → caspase-8` agonist) with `TNF-α + IFN-γ` confounds extrinsic `caspase-8` killing with IL-1-independent intrinsic `STAT1 → Bim → caspase-9` killing and was not surfaced in `OQ-003`/`OQ-010`.
2. **`docs/STAGE-0-EXECUTION-PLAYBOOK.md` `Readout 4` (`L179–L182`):** Uses only the pooled triple cocktail (`50 U/mL IL-1β + 1,000 U/mL IFN-γ + 1,000 U/mL TNF-α`, `72 h`) reading bulk `Cleaved Caspase-3+ < 10.0%` + `CHOP` + `SERPINB9`, with no isolated `TNF-α + IFN-γ` arm and no `caspase-8` vs `caspase-9`/`Bim` split.
3. **`Gate 0E-ER` (`Playbook L229`) & `wetlab_endpoint_contract_v0.8.0.json` (`L342`, `L757`, `L1329`):** Already apply `IFN-γ + TNF-α` without `IL-1β`, but exclusively for `CXCL10` induction `t50`, `TYK2` shield plateau, `B2M-/-` orphan heavy-chain ERAD/UPR (`sXBP1`/`CHOP`/`proinsulin:insulin`), and `15 mmHg` translation rate—not apoptosis attribution or `IL1R1`/`IL1RN`/`FAS` bypass.
4. **`GY-016` (`IIP-0022`, `Playbook L296`):** Tests `TNF-α + BV6 + zVAD` **necroptosis** (`pMLKL`, `Cleaved Caspase-3`) separately on `C-peptide+ SC-beta` and `CDH5+ PLVAP+ iEC`—a caspase-inhibited necroptotic pathway distinct from caspase-dependent mitochondrial apoptosis.

---

## 3. Additive Two-Stage Stage-0 Qualification Screen (`GY-032` / `OFFGRID_GUARD_022`, Zero-LIMS-Touch)

To prevent unnecessary upfront assay bloat while resolving the gap cleanly inside existing Stage-0 `Readout 3` / `Readout 4` / `OQ-010` workflows (and preserving frozen LIMS contracts untouched):

- **Stage 1 Gatekeeper (1 plate, 1 differentiation batch, `24–48 h`, normoxia):**
  - **Cells:** ALK5i-free (`GY-024`) Stage-7 SC-islets on the Design A chassis (`ISLET1_A4_ARM1B`), paired with and without `IL1RN` (or `Multi-miR(IL1R1 + FAS)`).
  - **Arms:** (1) vehicle, (2) `IL-1β + IFN-γ` (positive internal control confirming `IL1RN`/`IL1R1`-KD efficacy), and (3) **isolated `TNF-α + IFN-γ` (`zero IL-1β`, `zero TRAIL`)**.
  - **Readout & Escalation Rule:** Viability and `caspase-3/7` on `INS+` beta cells. If `IL1RN`/`IL1R1`-KD rescues both cytokine arms or isolated `TNF-α + IFN-γ` remains near vehicle in edited SC-islets, log the negative result and do not escalate. If `IL1RN`/`IL1R1`-KD protects under `IL-1β + IFN-γ` while isolated `TNF-α + IFN-γ` still induces reproducible `INS+` cell death, escalate to Stage 2.
- **Stage 2 Decomposed Attribution Matrix (`n >= 3` independent differentiation blocks, triggered only if Stage 1 confirms the gap):**
  - **Comparators:** Design A `ISLET1_A4_ARM1B` chassis compared across `Multi-miR(IL1R1 + FAS)`, standalone `IL1R1`/`FAS` CBE stops, and Mode-B `CD64t + IL1RN` (and staged Design Y/D backgrounds when materialized).
  - **Conditions (`5 × 2`):** (1) vehicle, (2) `IFN-γ` alone, (3) **isolated `TNF-α + IFN-γ` (`zero IL-1β`, `zero TRAIL`)**, (4) `IL-1β + IFN-γ` (`± IL-1ra` positive control), and (5) pooled triple mix — each run at **both normoxia and modeled worst-face hypoxia (`~15 mmHg` / `2% O2`, matching Route-1 Hour `0–72` stress; `Wang et al. 2025 PMID:40404627`)**.
  - **Mandatory Attribution & Lineage Readouts:**
    1. **Mechanistic split:** Separated **cleaved `caspase-8`** (extrinsic, partially `SERPINB9`-sensitive) vs **`Bim` (`BCL2L11`) / `DP5` (`HRK`) / `PUMA` (`BBC3`) induction and cleaved `caspase-9`** (intrinsic mitochondrial) rather than bulk `caspase-3/7` or viability alone (deconfounding simultaneous `CXCL10` `SERPINB9`/`PD-L1` induction vs `Bim` transcription).
    2. **Kinetics & function:** `0 h` vs `24 h` `CXCL10`-driven `SERPINB9`/`PD-L1` output and post-washout dynamic two-pulse GSIS (`Readout 2`).
    3. **Multi-lineage scope (`Test 4`, `Test 2B`, `Test 5` / Hurdle 4; `GY-016` & `GY-030`):** Parallel scoring on `INS+` beta, alpha, delta, **`CDH5+ PLVAP+ iEC`**, and **pericytes** (`~14.3%` vascular mass) so vascular endothelial sensitivity does not silently propagate into Layer-4 `36/60-h` vascular timing bounds.
- **Strictly Held Future Contingency (Zero FASTA Minted Today):** If Stage 1 + Stage 2 confirm a rate-limiting IL-1-independent `STAT1 → Bim → caspase-9` bypass in edited human SC-islets, any future cell-intrinsic `BCL2L11` (`Bim`) knockdown comparator inside the existing `Multi-miR` architecture stays strictly held and non-executable today (zero sequence registered) and—although expected to act upstream of `AP1903`-dimerized `iCasp9`—must still clear `GY-026`'s matched `10 nM AP1903` bulk-kill non-inferiority parity, `OQ-012`'s `< 10^-8` clonogenic bound, and `GY-024`/`IIP-0046` unpooled `Ki-67`/`EdU` proliferation safety before promotion.

---

## 4. Computational Odds Disposition (`+0.00 pp`)

Live computational headline odds remain unchanged (**`+0.00 percentage points`** across Core 3-design `50.78%` locked / `54.12%` modular, 5-arm `60.64%` / `61.59%`, and Wave-5 `66.01%` / `66.57%` zero-drug and `66.65%` / `67.21%` with Track-B reset) because no human SC-islet measurement of isolated `TNF-α + IFN-γ` apoptosis yet exists. Transparently, Hurdle 3 prose in `src/data/success-probability.json` is updated alongside `GY-032` to name `TNF-α + IFN-γ` alongside `IL-1β` and `FasL` and flag that `IL1R1`/`IL1RN` protection is IL-1-axis-specific pending this decomposed Stage-0 screen.
