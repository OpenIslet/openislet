# SERPINB9 Redox Loop, Calcium Peroxide Exposure, and Safety-Switch Qualification Note (`IIP-0037` / `DEC-116`)

**Status:** Additive Stage-0 research qualification companion note (`v0.8.0` open draft)  
**Proposal Reference:** `IIP-0037` ([GitHub Issue #37](https://github.com/OpenIslet/openislet/issues/37)), credited to `giufra` (`@frafra013`)  
**Scope Lock:** Zero changes to frozen Stage-0 endpoint/LIMS contracts, frozen construct FASTA sequences (including `ARM6`), `Gate P05` peroxide ceilings (`2.5 / 5.0 µM`), canonical six-item Idea Graveyard rule `GY-026`, or live headline odds (`+0.00 percentage points`).

---

## Plain-English Summary

In Designs A and X — the two designs that use calcium peroxide (`CaO2`) oxygen-generating microbeads during the first 72 hours after implantation — our Stage-0 lab checks currently verify two things separately: that hydrogen peroxide (`H2O2`) near the islet cells stays below `2.5 µM` (`5.0 µM` upper ceiling), and that the `SERPINB9` protein inside the cells blocks the killer-cell toxin Granzyme B under normal resting conditions. What has not been directly tested yet is whether peroxide exposure at those graft levels weakens `SERPINB9`, or whether turning `SERPINB9` on during inflammation (including any redox-modified `SERPINB9` variant) interferes with the `AP1903` `iCasp9` safety switch.

Design B does not use `CaO2` microbeads (it relies on bead-free or peroxide-free oxygen routes), so the peroxide-to-`SERPINB9` link applies specifically to Route 1 in Designs A and X. Primary published biochemistry shows that oxidative loss of `SERPINB9` activity in cells starts at `80 µM H2O2` — `32` times higher than our `2.5 µM` engineering limit — and is chemically reversible. For that reason, we are keeping our current peroxide limits, our existing `ARM6` test construct, Idea Graveyard rule `GY-026`, frozen release contracts, and published success odds unchanged, while documenting two lightweight, additive research checks to close the qualification gap before any redox-modified `SERPINB9` variant is promoted.

---

## 1. Design Scope & Verified Sequence Architecture

1. **Strict Route 1 Scope (`Designs A` and `X` only):**
   - `CaO2`-based 72-hour oxygen microbeads belong strictly to Route 1 in **Designs A and X**. **Design B** uses bead-free Route 2 or peroxide-free Route 3P oxygen delivery and carries no `CaO2` source.
2. **UniProt `P50453` (`SPB9_HUMAN`, 376 aa) Reactive-Center Loop Coordinates:**
   - Residues `335–346` encode `335-CFVVAECCMESG-346`, with the scissile reactive bond at **`P1 = Glu340`** and **`P1' = Cys341`**, adjacent to **`P2' = Cys342`** (`P4' = Glu344`).
3. **Current Construct Inventory vs. Layer 2/3 Pre-Registration (`1 / 18` sequences):**
   - Across the `9` construct FASTA files in `data/constructs/`, `17` `SERPINB9`-bearing sequences encode wild-type `335-CFVVAECCMESG-346`, **`1` sequence (`1 / 18`)** encodes an intentional exploratory single **`C341S`** substitution (`ARM6_L3_V2_INTRON_DUPLEX_IL1R1_FAS_C341S_TCA_4398` in `data/constructs/islet1_locus3_multimir_modeb_comparators_v0.8.0.fasta`, translating `335-CFVVAESCMESG-346`), and **`0` sequences** currently materialize the double **`C341S/C342S`** substitution (`335-CFVVAESSMESG-346`).
   - Both Layer 2 (`data/extracted/layer2_regulatory_and_perturbation_atlas.json`) and Layer 3 (`data/extracted/layer3_structural_verification_atlas.json`) already document the `337-VVAECCMES-345` vicinal-disulfide mechanism (`Mangan et al. 2016 PMID:26670609`), pre-register `SERPINB9(C341S/C342S)` as a Stage-0 Gate 0C-kinetic oxidative-stress challenger, and explicitly classify single `C341S` (`TCA`) in `ARM6` as strictly exploratory pending direct `H2O2 + Granzyme B` kinetic and `HLA-C/DQ2/DQ8` peptide screening. This note synchronizes public documentation (`OQ-002`, `OQ-005`, `OQ-012`) with that existing Layer 2/3 scope without mutating `ARM6`.

---

## 2. Primary Full-Text Evidence Anchors

1. **`Mangan et al. 2016` (*J. Biol. Chem.* 291:3626–3638, `PMID:26670609`, `PMC4751400`; indexed in Context–Evidence Graph v1 as `CTX:M0452`):**
   - **Single vs. double RCL substitutions in synthetic peptides (Fig. 5A, `100 µM H2O2`, 10 min, 37 °C):** Mangan et al. explicitly tested four human RCL peptides — wild-type (`Cys341/Cys342`), single `P1' Ser` (`C341S`), single `P2' Ser` (`C342S`), and double `C341S/C342S`. Oxidation abolished Granzyme B cleavage of the wild-type peptide, whereas **both single substitutions (`C341S` and `C342S`) and the double mutant resisted oxidative inactivation**.
   - **Full-length recombinant protein (Figs. 5C & 6B, `500 µM H2O2`):** Dialysis of purified full-length recombinant human `SERPINB9` against `500 µM H2O2` compared wild-type against double `C341S/C342S` (`Sb9 SS`); single `C341S` was not evaluated in intact full-length protein or live cells, leaving open whether an unpaired `Cys342` thiol in full-length `C341S` can form mixed disulfides or S-glutathionylation under peroxide stress.
   - **Intact-cell dose-response & full chemical reversibility (Figs. 4A–B & 6C):** In intact Jurkat E6.1 cells (30 min exposure, Fig. 6C), uncomplexed wild-type `SERPINB9` first became detectable at **`80 µM H2O2`** (`32×` above OpenIslet's `2.5 µM` Tier-1 engineering limit, `16×` above the `5.0 µM` Tier-2 ceiling, and `110×` above the `0.725 µM` modeled bulk pouch maximum) and complex formation disappeared at `5,000 µM` (`5 mM`), whereas `Sb9 SS` (`C341S/C342S`) showed uncomplexed protein only from `1,250 µM` and retained complexes at `5 mM`. In intact human YT cells and mouse CTLs exposed to `500 µM H2O2` for 30 min (Figs. 4A–B), **lysis in `100 µM` DTT completely restored Granzyme B–`SERPINB9` complex formation**, demonstrating chemical reversibility.
2. **`Bird et al. 1998` (*Mol. Cell. Biol.* 18:6387–6398, `PMID:9774654`, `PMC109224`, Table 3):**
   - Assayed `9` of `10` then-known human caspases against recombinant `SERPINB9`: **caspase-4 was inhibited (`70%`)**, while caspases 1 (`30%`), 2 (`5%`), 3 (`10%`), 5 (`30%`), 6 (`10%`), 7 (`10%`), 8 (`10%`), and 10 (`35%`) were spared.
   - **Caspase-9 was not tested** in Bird et al. (1998). Although wild-type `SERPINB9` carries `P1 = Glu340` whereas caspase-9 prefers `P1 = Asp`, Bird et al. (1998) cannot be cited as direct proof of caspase-9 sparing; an induced-state `AP1903` check resolves this empirically.
3. **Layer 4 `2.5 / 5.0 µM H2O2` Engineering-Gate Provenance (`scripts/run_layer4_tissue_and_metabolic_twin.py`):**
   - OpenIslet's `Gate P05` chronic peroxide targets (`<= 2.5 µM` Tier-1 target, `<= 5.0 µM` Tier-2 ceiling) are conservative engineering gates grounded in beta-cell peroxide imaging (`Neal et al. 2016 PMID:27729543`, `< 50 µM` bolus non-lethal), low endogenous beta-cell catalase expression (`Lenzen et al. 1996 PMID:8720919`), stem-cell islet maturation/stress context (`Balboa et al. 2022 PMID:35241836`), early DAMP/HMGB1 islet loss (`Matsuoka et al. 2010 PMID:20124731`), and cytokine-induced autoantigen exosome release (`Cianciaruso et al. 2017 PMID:27872147`).
   - `Demine et al. 2020` (`PMID:31900242`) documents pro-inflammatory cytokine apoptosis and ER stress in human iPSC-derived beta cells and is **not** the source of the `2.5 / 5.0 µM` peroxide limits.

---

## 3. Additive Non-LIMS Stage-0 Verification Path

Before any redox-modified `SERPINB9` variant (`C341S` or `C341S/C342S`) is credited or promoted over wild-type `SERPINB9` in Route 1 (`Designs A` or `X`), execute the following two lightweight, additive research checks outside the frozen Stage-0 LIMS release contract:

1. **Check A — Cell-Free Recombinant `SERPINB9` Peroxide-Challenge Kinetics & DTT Reversibility:**
   - **Proteins compared (`3` variants):** Recombinant full-length human `SERPINB9` wild-type (`C341/C342`), single `C341S`, and double `C341S/C342S`. (A separate `C342S`-only genetic cell-line arm is declined because Mangan et al. 2016 Fig. 5A already evaluated single P1' and P2' Ser peptides and cell-free comparison of WT, `C341S`, and `C341S/C342S` directly bounds the intact-protein free-thiol hypothesis.)
   - **Peroxide ladder & reversibility control:** Measure Granzyme B second-order association rate (`k_ass`) and SDS-stable complex formation across **`0, 2.5, 20, and 100 µM H2O2`** (bridging OpenIslet's `2.5 µM` Tier-1 limit and `19.5 µM` uncoated edge-bead failure regime up to Mangan 2016's `80–100 µM` oxidation onset) plus a paired **`100 µM` DTT reversibility arm**.
   - **Interpretation rule:** If wild-type `SERPINB9` retains full `k_ass` and SDS-complex stoichiometry at `2.5 µM` and `20 µM H2O2`, no redox-loop modification is triggered for `Gate P05`-compliant Route 1 grafts; if `C341S` loses activity via mixed-disulfide trapping where `C341S/C342S` remains active, materialize `C341S/C342S` (`CFVVAESSMESG`) with matched `HLA-C/DQ2/DQ8` neo-peptide screening before any promotion.
2. **Check B — Resting vs. IFN-Induced `10 nM AP1903` `iCasp9` Bulk-Kill Parity Screen:**
   - **Assay scope:** Measure `10 nM AP1903` `iCasp9` bulk-kill efficiency (`obs_icasp9_log10_kill`) under both **resting** and **IFN-γ/cytokine-induced `CXCL10::SERPINB9`** conditions for wild-type `SERPINB9` and any promoted RCL redox variant (`C341S` or `C341S/C342S`) before crediting that variant.
   - **Strict separation from `OQ-012` MCB clonogenic release:** This induced-state parity screen operates strictly at bulk-kill assay scale and is **not** combined into a multi-arm factorial at `OQ-012`'s `< 1 × 10^-8` master-cell-bank clonogenic regrowth bound (`N_eff >= 299,573,228` effective trials per arm), which remains reserved for the locked final cell bank.

---

## 4. Confirmed Unchanged Frozen Artifacts (`DEC-116`)

- **Frozen Stage-0 LIMS & contract files (0-byte untouched):** `scripts/wetlab_contract.py`, `scripts/ingest_wetlab_results.py`, `data/protocols/wetlab_endpoint_contract_v0.8.0.json`, `data/protocols/islet1_product_definitions_v0.8.0.json`, and `data/protocols/stage0_decision_tree_v1.json`; all authored specifications in `docs/STAGE-0-EXECUTION-PLAYBOOK.md` (including §4.1.20) and `ISLET-1-BLUEPRINT.md` remain unchanged.
- **Constructs & peroxide limits (0-byte untouched):** `ARM6` (`islet1_locus3_multimir_modeb_comparators_v0.8.0.fasta`) and all `9` frozen construct FASTAs; `Gate P05` `2.5 µM` Tier-1 / `5.0 µM` Tier-2 peroxide limits.
- **Idea Graveyard & live odds (0-byte untouched):** Canonical six-item Idea Graveyard rule `GY-026` in `data/graveyard/idea_graveyard_v0.5.json` (`SERPINB9` is not added to `GY-026`'s block list; only public website explanatory prose is clarified); Layer-1 rankings (`0 / 2,160` stacks changed) and live headline odds (`+0.00 percentage points`).
