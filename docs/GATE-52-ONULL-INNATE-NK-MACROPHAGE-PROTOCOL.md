# Gate 52 Companion Protocol: Cloak-Free Class-I-Null Open-Arm Innate NK & Macrophage Clearance (`GATE-52` / `GATE-46-ONULL` · `IIP-0081` / `DEC-163` / `GY-043`)

<!-- OPENISLET_GENERATED_FACTS_START -->

**Current executable facts (generated from on-disk artifacts; physical gates pending).**

Current corpus: 642 studies, 627 active deduplicated, 618 active empirical, 600 strict peer-reviewed empirical; 3,220 effects, 783 arms, 87 reference controls, 244 edit entries and 245 expanded gene occurrences under the ranker expander. Direction/penalty labels are rule-based heuristics; 44 flagged penalties are not an independently adjudicated accuracy dataset.

Layer 1 evaluates 2,160 prior-anchored stacks (480 feasible, 48 code-defined top tier). Registry: 48 source terms / 46 net offsets / 39 auxiliary scalar leaves / 6 engineering priors / global structural logit scale pw_base_scale = 0.08 (range [0.05, 0.12]). Structural share of component variance is 99.8800% from unrounded latent logits. Current auxiliary non-stack utility-target profiles with typed numeric LRR evidence: 2 (0 evaluated Islet-1 stack targets with new typed numeric LRR changes; the shrinkage branch is checked separately against an actual HNF1A-KO source contrast when zero). Seeded direct and shared-parameter Monte Carlo are exploratory sensitivity simulations with finite-draw Wilson intervals and rank quantiles, not clinical probabilities or fitted posterior intervals. CHK-12 recomputes and compares the complete current replay.

HIP-Core executes all 36 coded rows, including all 11 repeat/bridge/lead rows, across 25 distinct genotypes. The quoted covariance/power applies to 108 independent run-nested clones or 75 shared-genotype clones; 61-clone power is UNEVALUATED with null SE/MDE. Current factor sums are [-10, -10, -6, -10, -6, -10]; +1 counts are [13, 13, 15, 13, 15, 13].

| Construct | Donor bp | Packaged bp, including 2 x 145-bp ITRs |
| :--- | ---: | ---: |
| `LOCUS1_ARM1A_TPT2A_BICISTRONIC` | 4880 | 5170 |
| `LOCUS1_ARM1B_2AFREE_BIDIRECTIONAL_R01` | 3974 | 4264 |
| `LOCUS3_CXCL10_SERPINB9_TPT2A_PDL1_R01` | 4090 | 4380 |
| `LOCUS4_AAVS1_CHS4_455BP_CBX3_A2UCOE_ICASP9_R17` | 3457 | 3747 |

Native EEF1A1 core: 230 bp, 19 CpG dinucleotides, 3 exact/RC donor occurrences; these are native CpG-containing promoter sequences.

Release manifest: `1,836` pinned files. Machine facts: `data/extracted/documentation_facts_v0.8.0.json`. Unified blueprint spec (`data/protocols/blueprint_spec_registry.json`, `v0.8.0-iip0083`): 10 published designs (4 Open Track: `Open-S`/`D-Open-v2`, `Open-N`/`O-Null-v2`, `Open-C`/`X-Open-v2`, `Open-M`/`O-Haplo` + 2 Track 2 v2 conditional staged follow-ons `O-miR-Open`, `Arm-Z-Open-EP`; 6 Reference Track: Core `A`/`B`/`X` + Staged `Y`/`D`/`Z`), 44 Idea Graveyard rules (`GY-001`–`GY-044`: 10 grid + 34 off-grid), 1,289 records in the computational CEG input, and 15 experimental PDB + 2 AlphaFold structures. These facts supersede stale numeric summaries in explicitly historical rationale sections. Outward rankings remain unfrozen (`outward_rankings_frozen: false`); no exact product has passed physical qualification.

<!-- OPENISLET_GENERATED_FACTS_END -->

> **Zero-LIMS-Touch & Frozen Track 2 v2 Preserving Companion Document** — installed at `docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md`.
> Leaves `scripts/wetlab_contract.py`, `scripts/rank_islet1_stacks.py`, `scripts/verify_track2_v2_open80.py`, `data/extracted/ws7_open80_receipt.json`, `data/extracted/ws3_public_section9p1_metadata.json`, `data/extracted/ws6_4a_openv3_results.json`, `scripts/verify_iip0069_open_track_fto.py`, `docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md`, and the canonical authored `§4.1.20` body of `docs/STAGE-0-EXECUTION-PLAYBOOK.md` **0-byte untouched**.

---

## 1. Scope, Verified Structural Gap & Governance Summary

1. **Structural Exposure on Cloak-Free Class-I-Null Open Arms (`Open-N` / `O-Null-v2` and `Arm-Z-Open-EP`):**
   - Among the three `tier1_locked_core` Open Track arms in `data/protocols/blueprint_spec_registry.json`, `Open-S` (`D-Open-v2`) is autologous with native self-HLA (`H2 = 92%`) and `Open-C` (`X-Open-v2`) retains functional `HLA-C` (`H2 = 82%`). **`Open-N` (`O-Null-v2`)** is the sole `tier1_locked_core` arm carrying fusion-free `B2M−/− CIITA−/−` knockout (`B2M_KO_CIITA_KO_FusionFree`) with **zero NK-inhibitory ligand** (zero `CD47`, zero `HLA-E`, zero `HLA-G`, zero retained `HLA-C`), because knocking out `B2M` also abolishes endogenous surface `HLA-E` display (`Parent et al. 2021 PMID:34407395`). At Tier-2, **`Arm-Z-Open-EP`** carries the same cloak-free `B2M−/− CIITA−/−` logic at `H2 = 80%`.
   - Prior to `IIP-0081`, neither `GATE-46` (`GATE-46-DOPEN` for `Open-S`, `GATE-46-OHAPLO` for `Open-M`, `GATE-46-CUFF-OPEN` for cuff-bearing arms — zero `GATE-46-ONULL` sub-gate) nor `GATE-51` (explicitly forbidden on `CD47`-free Open Track arms) imposed any primary human NK cytotoxicity or macrophage phagocytosis acceptance criterion on `Open-N` (`O-Null-v2`) or `Arm-Z-Open-EP`.
   - Furthermore, the sole guardrail previously cited on `Open-N`'s public risk summary (`GY-009`, `GRAVEYARD_009_RESTING_B2M_PROMOTER_HOUR0_INNATE_DENSITY_DEFICIT`) is a grid `WARN` rule scoped to an `HLA-E + CD47` cassette knocked into `B2M` exon 1 that `Open-N` does not build (`IIP-0048`), and cannot fire on off-grid Open Track arms.
2. **Additive Companion Gate (`GATE-52` / `GATE-46-ONULL`):**
   - `IIP-0081` (`DEC-163`) registers **`GATE-52`** (canonical sub-gate alias **`GATE-46-ONULL`**) in `data/protocols/stage0_master_gate_topology_v0.9.1.json` as a mandatory `required_base_gate` for **`Open-N` (`O-Null-v2`)** and **`Arm-Z-Open-EP`**, and `forbidden_gate` on all 6 Reference Track arms (`A`, `B`, `X`, `Y`, `D`, `Z`) and on the ligand-bearing / self-HLA Open Track arms (`Open-S`, `Open-C`, `Open-M`, `O-miR-Open`).
   - Executable shadow-mode verifier (`release_authorizing = False`, `authority_scope = "SHADOW_DIAGNOSTIC_ONLY"`, `live_odds_delta_pp = 0.0`): `scripts/verify_iip0081_onull_innate_gate_and_h2_sensitivity.py` with machine-verified receipt `data/extracted/iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1.json`.
   - Registers revocable precautionary `WARN` guardrail **`GY-043`** (`OFFGRID_GUARD_032_CLASS_I_NULL_ZERO_NK_LIGAND_UNGATED`, zero scoring penalty) in `data/graveyard/idea_graveyard_v0.5.json` (`10` grid + `33` off-grid = `43` total rules) and Open Question **`OQ-021`**.

---

## 2. Executable Stage-0 Acceptance Criteria (`GATE-52` / `GATE-46-ONULL`)

`GATE-52` intentionally separates **non-waivable quantitative innate-survival thresholds** (Section 2.1) from **mandatory reportable mechanistic stratifications** (Section 2.2), evaluated on the **same physical Stage-7 lot** (`lot_id` and `product_id` bound identically across NK, macrophage, control, and surface-flow sub-records).

### 2.1 Non-Waivable Pass/Fail Thresholds (Same Physical Stage-7 Lot)

1. **Primary Human NK Cytotoxicity (`n >= 6` independent CMV-serotyped donors):**
   - Must evaluate **`n >= 6`** distinct primary human NK donors (unique donor IDs, zero duplicates) with **balanced CMV serostatus (`>= 2` CMV-seropositive and `>= 2` CMV-seronegative donors)** so CMV-expanded adaptive `NKG2C+` NK subsets (`Chimienti et al. 2022 PMID:36170817`; `Zhang et al. 2025 PMID:39368806`) cannot be masked by an all-CMV-negative panel.
   - Must run **BOTH paired resting AND IFN-gamma-primed arms** on the same lot (`Parent et al. 2021 PMID:34407395` and `Bogomiakova et al. 2023 PMID:37038186` show missing-self / cytokine-primed divergence where a resting-only readout can pass spuriously).
   - **Hard release bounds (applied to BOTH resting and IFN-gamma-primed arms):**
     - Both the reported and donor-roster mean specific NK lysis must be **`<= 15.0%`** and agree within `0.10 pp`. Each one-sided 95% upper confidence bound (`u95`) on the mean must be **`<= 20.0%`**, with `u95 >= point`. The empirical bound uses a Student-$t$ critical value from a six-decimal table for `df = n - 1 <= 30` and a Cornish–Fisher approximation for `df > 30`.
     - The `0.15 pp` allowance guards against underreporting only (`reported_u95 + 0.15 >= empirical_u95`). A higher reported bound is allowed up to `20.0%`. These checks apply to the mean and its uncertainty. They impose no individual donor ceiling.
     - Any non-waivable breach or waiver request in either resting or IFN-gamma-primed lysis emits `FAIL` (`promotion_authorized = False`).
2. **Primary Human Macrophage Phagocytosis (Strictly Non-Waivable; `n >= 3` independent donors):**
   - Because `GATE-51` is forbidden on `CD47`-free Open Track arms, `GATE-52` enforces a strictly non-waivable macrophage phagocytosis readout on the **same physical Stage-7 lot** (`phagocytosis_nonwaivable = True`; any waiver flag or omission fails closed).
   - **Hard release bounds:** Mean macrophage phagocytosis index **`<= 10.0%`** AND one-sided 95% upper confidence bound (`u95`) **`<= 15.0%`** across `n >= 3` unique primary human macrophage donors, backed by per-donor phagocytosis measurements from which the evaluator independently recomputes mean and one-sided Student-$t$ `u95` (mirroring `nk_cytotoxicity`; aggregate-only submissions without per-donor values are treated as unverified externally-attested metadata until implemented).
3. **Isogenic Comparator & Positive-Control Validity (Anti-Null-Assay Guard):**
   - Same plate MUST include (linked via shared `plate_id` / `assay_run_id` binding `assay_controls` to `nk_cytotoxicity`, or explicitly flagged as unverified externally-attested metadata until bound): (a) a positive NK-lysis effector competence control (`>= 30.0%` specific lysis on K562 or cytokine-primed bare class-I-null control targets) so an inactive effector preparation cannot yield a false pass; (b) an unedited isogenic WT HLA-I+ comparator; and (c) surface flow confirmation of authentic `B2M`-null phenotype (`surface_hla_abc_pct < 2.0%` AND `surface_hla_e_pct < 2.0%`, per `Parent et al. 2021 PMID:34407395`).

### 2.2 Mandatory Reportable Stratifications (Missing -> `HOLD_MISSING_STRATIFICATION_DATA`)

Omitting any required stratification never fails silently and never passes; it routes to `HOLD` (`promotion_authorized = False`):
1. **Sorted NK effector subsets:** `NKG2A+/NKG2C-` vs `NKG2C+/NKG2A-` specific lysis (`PMID:36170817`).
2. **CD16 subset split:** `CD16+` vs `CD16-dim` specific lysis (`PMID:36170817`).
3. **CMV serostatus split:** `CMV+` vs `CMV-` IFN-gamma-primed donor subgroup mean lysis summaries matching the empirical CMV-serotyped donor roster within `<= 0.15 pp` (`PMID:39368806`).
4. **Activating-ligand surface flow panel (same lot):** Quantitative surface expression (`% positive` and `MFI`) for **`PVR` (`CD155`), `NECTIN2` (`CD112`), `MICA`, and `B7-H3` (`CD276`)** (`PMID:37038186`, `PMID:36170817`) to distinguish missing-self killing from activating-ligand imbalance and inform provisional non-`FTO-13`/`FTO-14` activating-ligand knockout comparators (subject to per-jurisdiction `GATE-46` counsel FTO screening) while honoring `GY-037`.

---

## 3. Hurdle-2 Ordinal Inversion Audit, A10 Reconciliation & `H2 × φ` Sensitivity

1. **Baseline Reconciliation (Closing Issue #81 Item A10):**
   - Exact inspection and deterministic replay of frozen `scripts/verify_track2_v2_open80.py` against `data/extracted/ws7_open80_receipt.json` confirms **zero labeling swap** on the published Tier-1 locked 3-arm core (`63.71%` modular / `59.28%` locked): at `/earned_track2_v2_iip0073_0076/frozen_deliverable_earned_core_3arm/scenarios/E3_Earned_3Arm_Locked_ZD/phi_0p50`, the receipt holds **`modular_pct = 63.7079`** (`63.71%` at 2 d.p.) and **`locked_pct = 59.2798`** (`59.28%` at 2 d.p.), reconciling to `0.000000 pp` exact replay parity. The apparent mismatch noted in Issue #81 arose from searching the 4-decimal-place JSON file for the literal 2-decimal rounded strings `"63.71"` and `"59.28"`.
2. **Verified Hurdle-2 Ordinal Inversion:**
   - In frozen `ARM_PDL1_FREE_BASELINES` and `data/protocols/blueprint_spec_registry.json`, cloak-free `Open-N` (`O-Null-v2`) and `Arm-Z-Open-EP` carry **`H2 = 0.80` (`80%`)**, which sits **2 pp above Reference Design A's `H2 = 0.78` (`78%`)** despite Design A carrying an `HLA-E + CD47` cloak plus mandatory `GATE-38` and `GATE-51`, and only 2 pp below ligand-bearing `Open-C` (`82%`) and `O-miR-Open` (`82%`).
   - Rather than inventing an arbitrary pre-lab replacement `H2` scalar before `GATE-52` bench data exist, `IIP-0081` holds live frozen Track 2 v2 headline odds invariant (`live_odds_delta_pp = 0.0`) and publishes the exact deterministic **`H2 ∈ {0.80, 0.78, 0.75, 0.70, 0.65, 0.60, 0.50, 0.40, 0.20, 0.00}` × `phi_inc ∈ {0.00, 0.25, 0.50, 0.75, 1.00}`** sensitivity surface sequenced directly against `GY-042`'s `PGK1_300` correlation band:

| Cloak-Free `H2` (`O-Null-v2` & `Arm-Z-Open-EP`) | 3-Arm Core (`φ=0.50` Mod / Lck) | ΔMod vs `0.80` | 2-Arm No-X (`φ=0.50` Mod / Lck) | ΔMod vs `0.80` | 5-Arm Staged (`φ=0.50` Mod / Lck) | 3-Arm Joint (`φ=0.75` Mod / Lck) |
| ---: | :---: | ---: | :---: | ---: | :---: | :---: |
| **`0.80`** (published baseline) | `63.71%` / `59.28%` | `+0.00 pp` | `61.88%` / `55.34%` | `+0.00 pp` | `66.87%` / `64.33%` | `60.63%` / `56.72%` |
| **`0.78`** (ordinal cap `≤ Design A`) | `63.61%` / `59.14%` | `-0.10 pp` | `61.59%` / `55.02%` | `-0.29 pp` | `66.79%` / `64.20%` | `60.53%` / `56.59%` |
| **`0.70`** (`-10 pp` penalty) | `63.20%` / `58.56%` | `-0.51 pp` | `60.43%` / `53.73%` | `-1.45 pp` | `66.44%` / `63.69%` | `60.14%` / `56.08%` |
| **`0.60`** (`-20 pp` penalty) | `62.69%` / `57.85%` | `-1.02 pp` | `58.97%` / `52.13%` | `-2.91 pp` | `65.99%` / `63.02%` | `59.65%` / `55.44%` |
| **`0.40`** (severe NK clearance) | `61.67%` / `56.41%` | `-2.04 pp` | `56.07%` / `48.91%` | `-5.81 pp` | `65.03%` / `61.64%` | `58.67%` / `54.16%` |
| **`0.00`** (complete `O-Null` H2 loss) | `59.63%` / `53.55%` | `-4.08 pp` | `50.25%` / `42.48%` | `-11.63 pp` | `62.84%` / `58.62%` | `56.70%` / `51.60%` |

- **Key quantitative finding:** Every `-0.10` drop in `O-Null-v2` `H2` reduces 3-Arm Core modular odds by exactly `-0.5099 pp` (`-0.7164 pp` locked) at `φ = 0.50`, whereas the **2-Arm No-X fallback loses `-1.4534 pp` modular (`-1.6075 pp` locked) per `-0.10` `H2`** (**2.85× higher sensitivity** because `O-Null-v2` is one of only two arms!). Enforcing the ordinal ceiling (`H2 ≤ 0.78`) moves the 3-Arm Core by `-0.1020 pp` (`63.71% → 63.61%`), whereas severe uncloaked NK clearance (`H2 = 0.60`) combined with elevated switch-promoter correlation (`φ = 0.75`, `GY-042`) drops 3-Arm Core to `59.65%` modular (`55.44%` locked) and 2-Arm No-X to `57.36%` modular (`51.06%` locked).

---

## 4. Accurate FTO Remedy Space, Primary Evidence & Open Question `OQ-021`

1. **Remedy-Space FTO Precision:**
   - **Barred on Open Track (`FTO-13` / `GY-041` / `forbidden_modules`):** `CD47`, `CD64t`, `NLRC5`/`RFXANK`/`TAP1`, `B2M+PD-L1` component use, and retired Wave-2 biologics (`NKCALM`, `DONTEAT`, `FcCAP` at permanently blocked `0.00 pp`).
   - **Not barred by `FTO-13` (`FTO-14` licence-and-timing docket):** `HLA-E` is absent from `FTO-13` and absent from `Open-N`'s `forbidden_modules`. University of Washington `B2M`/`HLA-II` families sit under `FTO-14` (2032/2033 EP base dates only. US projections run to 2035/2036, with the latter subject to a terminal disclaimer. Counsel must document the applicable term, non-coverage or a licence). Note also that `HLA-E` alone fails to protect against adaptive `NKG2C+` NK subsets in `CMV+` donors (`PMID:36170817`; `PMID:39368806`).
   - **Provisional non-`FTO-13`/`FTO-14` activating-ligand knockout comparators (`OQ-021`; subject to per-jurisdiction `GATE-46` counsel FTO screening, not yet counsel-cleared):** Knocking out activating NK ligands (`B7-H3`/`CD276`, `CD155`/`PVR`, `NECTIN2`) matched or exceeded `HLA-E` overexpression on `MHC-I−/−` iBeta cells in `Chimienti et al. 2022 PMID:36170817` (85% vs 57% 10-day implant retention in NK-injected NSG mice; `CD16-dim` lysis `37.23%` vs `58.31%` for `HLA-E`), and `Bogomiakova et al. 2023 PMID:37038186` attributes iPSC-derivative NK killing to activating-ligand upregulation (`PVR`, `NECTIN2`, `NCR3LG1`). Caveats: `Zhang et al. 2025 PMID:39368806` saw no clear difference from `CD48`/`CD54`/`CD58`/`CD155` KO in `B2M-KO` T cells, and `GY-037` requires beta-cell functional validation for `CD276`/`CD58`/`ICAM1` edits.
   - **`O-miR-Open` unfused `HLA-G1` caution:** `Zhao et al. 2013 PMID:23228393` (rat beta-cell line / human-`B2M`-deficient context; weak animal evidence) reported that `B2M`-free `HLA-G1`/`HLA-G3` activated rather than inhibited NK cells — tracked under `OQ-021` as a display-qualification check on `O-miR-Open`'s `DEFERRED_B2M_miR_Unfused_HLA_G1_Donor`.
2. **Primary Literature & Counter-Evidence (All 9 PMIDs Verified in NCBI PubMed & CEG):**
   - Supporting missing-self / ligand dependence: `Parent et al. 2021 PMID:34407395` (IFN-γ-conditional missing-self on SC-beta; resting null and 4-week NK absence also disclosed), `Gornalusse et al. 2017 PMID:28504668` (HLA-E rescue & anti-HLA-E/NKG2A blockade reversal; single-donor n=3 caveat), `Chimienti et al. 2022 PMID:36170817` (iBeta NK lysis, `NKG2C+` escape, `B7-H3`/`CD155` KO), `Zhang et al. 2025 PMID:39368806` (noncloaked `B2M-KO` negative control, `CMV+` adaptive NK escape, `CD47` non-protection in T-cell NK assay), `Koenig et al. 2019 PMID:31767837` (human transplant NK missing-self vascular rejection), and `Carlsson et al. 2025 PMID:40757665` (*NEJM* UP421 human zero-IS allogeneic beta-cell survival explicitly relied on `B2M−/− CIITA−/−` **plus `CD47` overexpression**, not a cloak-free zero-ligand bank).
   - Counter-evidence & scope limits: `Bogomiakova et al. 2023 PMID:37038186` (no B2M-KO vs WT missing-self delta in iPS-fibroblasts; killing driven by activating-ligand imbalance, while IFN-γ protected WT but not B2M-KO), `Chang et al. 2026 PMID:42518355` (mixed single-ligand results and counter-arms where bare `B2M-KO` outperformed WT or dual HLA-C/E under specific humanized-mouse HLA-C T-cell conditions), and `Zhao et al. 2013 PMID:23228393` (`B2M`-free HLA-G activation caution).

---

## 5. Verification Commands

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0081_onull_innate_gate_and_h2_sensitivity.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0081_onull_innate_gate_and_h2_sensitivity.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider tests/test_iip0081_onull_innate_gate_and_h2_sensitivity.py tests/test_stage0_master_gate_topology.py tests/test_iip0079_master_gate_topology_coverage.py
```

<!-- OPENISLET_CURRENT_LAYER_SCOPE -->
Layer 2 uses the pinned release pairing Ensembl release 112 / GENCODE v46 (GRCh38.p14, 1-based closed coordinates; ENST00000309268.11 reconciled) and contains 11 literature-anchored stage-specific prior profiles with 1,000 independent prior-scenario draws per endpoint; it is not a fitted dynamic GRN/ODE or held-out validated differentiation predictor. Arm 1B constitutive EEF1A1 drives antisense CD47 and inducible sense 5xISRE drives HLA-E. Computed Arm 1A/1B Hour-0 CD47 is 221,392/251,582 molecules/cell; Arm 1B/WT is 5.25015130x. Resting Arm 1B HLA-E is 11,682 and IFNg24h HLA-E 74,790; the resting endpoint is below the assumed 15,000 threshold. Exact edited beta/alpha/delta/iEC density is unmeasured, with a preregistered Stage-0 acceptance target for Hour-0 density. TYK2-KO Stage-6 prior is 0.360 versus 0.678 WT (-46.9%); this is distinct from the transcript-level endpoint. HNRNPA2B1-proximal 455-bp CpG-core candidate (GRCh38 chr7:26200580-26201034); anti-silencing function requires head-to-head lineage qualification against the published CBX3-side fragment. The local 3,118-row AVI table is quarantined in the private cache: end-to-end batch generation provenance for the full 3,118-row table is incomplete (as a whole it is not a certified model scan), a limited 28 Oct 2026 live re-run against alphagenome v0.10.0 verified 59/59 sampled rows (9 candidate edits plus 50 random rows), AlphaGenome non-commercial output terms conflict with CC-BY-4.0 public redistribution, and zero AlphaGenome outputs are shipped publicly or used as active ranking weights or insertion-safety certifications. Scenario-B P2A profiles are unsupported provisional comparators; the exact 2A-free Scenario-B donor/prediction remains unavailable.

Reference-geometry compatibility screen: 3CDG is a CD94/NKG2A complex. P8-Phe8 contributes 24 heavy-atom contacts to shared CD94 and 0 to NKG2A in copy 1, and 21/0 in copy 2. Removing Phe ring atoms is an atom-truncation diagnostic, not a relaxed Val8 model. This structure cannot discriminate NKG2A from NKG2C. Receptor-specific K_D values are working soluble-ectodomain reference priors; direct SPR and HCMV+ NKG2C+ NK-donor assays remain preregistered. Reference SIRPA V1/V2 sequence and geometry comparison; pan-allelic protection is unverified. Asp101 is inserted in SIRPA V1 (4CMM) relative to V2 (2JJS). Soluble crystal CD47 carries C33G/Cys15-to-Gly; engineered CD47 retains WT Cys15. Reference soluble-C15G structures place CD47 Val115 about 30.93 A from the nearest SIRPA atom. This coarse anchor-distance screen does not model membrane orientation, the engineered WT-Cys15/GPI stalk or V8; binding, membrane and phagocytosis assays remain pending. The 21-residue linker-2 path includes unresolved HLA-E Gly1 between the 20-aa (G4S)4 linker and HLA-E Ser2 N; 73.50 A contour, 0.4234 extension, 9.901 pN are coarse WLC quantities. The 3CDG reference-crystal Arg107 C-alpha distance is 17.02 A, nearest-heavy-atom distance 14.82 A; neither is a measured engineered Gly107 geometry. Foldseek is a cached-hit replay with missing historical database/tool/date provenance, not a reproducible original search. 8H4X was superseded by 8ZCR (Yan, Zhou et al., 2024, Acta Crystallogr F 80:286-293; DOI:10.1107/S2053230X24009439; PMID:39382088). Exact-product function remains unresolved.

Layer 4 is a conditional model, not validated graft survival. The physical source lamina half-width fraction is 0.34; its continuous central volume is derived from that same geometry and control-volume overlap at every mesh. Nominal minimum slab oxygen is 19.92 mmHg at 18 h. The 8.64-mmHg homogenized fixed-surface Dirichlet core is an upper-bound screen; operative uniform-supply / conservative gel-only two-zone cores are 4.08/2.15 mmHg. Physical supply topology remains a Stage-2 assay gate; mesh error is evaluated on unrounded values, with NUMERICALLY_UNRESOLVED whenever an uncertainty interval straddles the threshold. Reference fixed-functional-beta-IEQ ODE curves have pde_coupling_applied=false and cannot inherit a PDE-derived full-product verdict; matched PDE/ODE states are identified separately. Reference ODE outputs: OPENISLET_60_30_10_TRIHORMONAL_G6PC2_WT: minimum 4.59 mM / insulin shutoff t50 4.93 min; BETA_ONLY_MONOCULTURE_NO_ALPHA_DELTA: minimum 3.06 mM / insulin shutoff t50 9.24 min; G6PC2_KO_DISRUPTED_GLYCOLYTIC_RHEOSTAT_GY002: minimum 2.70 mM / insulin shutoff t50 10.44 min. Low-glucose challenge reference-ODE minima: lead 3.9218, composite-reflex OAT1 3.8805, pure-beta-clamp OAT1A 3.9186 mM; these share the specified prior kinetic constants and are not measured clinical protection. Nominal modeled peak peroxide is 0.725 uM and maximum pH 7.405.

Layer 5 is an illustrative assigned-rule population simulator, not a clinical forecast. Personalized analytic expectation is 97.4963%, standardized Plan A analytic 92.5019%; sampled personalized 97.40%. Analytic ancestry gap is 0.40 percentage points; sampled gap 1.80 points, with finite sample/seed scope. Genome-wide off-target enumeration is NOT_ENUMERATED and coding-hit count is null; assigned illustrative three-mismatch panel scores are not exhaustive genome/exome scans or empirical HiFi-SpCas9 specificity. Variant identity is source-verified dbSNP interval identity; rare-variant screening frequencies are explicit assumed priors, with gnomAD row-level AC/AN validation pending. Manufacturing yield is null/NOT_MEASURED; exp(-lambda_K*max(0,K-4))*gamma_B**B is a dimensionless engineering utility discount. The executable optional TYK2 design is PEmax+epegRNA. CGBE remains an unimplemented contingency requiring an engineered SpG/SpRY-compatible PAM, editing-window/bystander ledger and separate validation; no CGBE guide is qualified here.
<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->
