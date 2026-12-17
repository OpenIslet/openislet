# Gate 37 Companion Protocol: Foundry v2.0 Two-Stage `Islet-SORT v2.0`, Honest 6th Arm `Arm Z-EnSC`, and Master Wave-6 `2^20` / `2^24` Portfolio Crosswalk (Provisional `IIP-0058` / `DEC-139` / `GATE-37` / `GY-036`, Round-14 Blueprint Alignment)

> **Zero-LIMS-Touch Wave-6 Companion Protocol (Target Release `v0.9.0`, Round-14 Blueprint Alignment)** — staged at `docs/GATE-37-ARMZ-ENSC-ISLETSORT-V2-AND-2P24-PORTFOLIO-PROTOCOL.md` (filename preserved unchanged; provisional collision-free fold-in IDs **`IIP-0058` / `DEC-139` / `GATE-37` / `GY-036`**; live `IIP-0049` / `DEC-129` / `GY-032` [TNF-α+IFN-γ], live `GATE-32` [`DEC-130` Islet-SHIELD debris recall], and live `GATE-33` [`DEC-131` hTMPK/AZT PK] remain completely undisturbed).
> Leaves frozen LIMS files (`scripts/wetlab_contract.py`, `scripts/ingest_wetlab_results.py`, `data/protocols/wetlab_endpoint_contract_v0.8.0.json`) and canonical `§4.1.20` of `docs/STAGE-0-EXECUTION-PLAYBOOK.md` **0-byte untouched**.
> **Master Verifier:** `scripts/verify_iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio.py` (`--standalone`, `--integrated`, `--check`, `--check-portable`, `--contract`; pure Python standard library, zero `assert` nodes, zero runtime network calls, release-relative & flat `data/protocols/` manifest resolution, `< 1e-12` unrounded + `0.00e+00` display parity against external `wave6_master_contract.json` payload SHA-256 `53f90447f1f32213adff883f26d30aa1268f4848e6d3d1d946c03d9c7c8a8b42` [file SHA-256 `2108aa272bfe657c2767ba0f10961443fa280d5f074a84d5578d42c204fff35a`] and `wave6_canonical_arm_manifest.json` file SHA-256 `0a051b69687bd791feeaf55e97c07d993e27cdd7c453e6e3b67b599d243a4235` [canonical-JSON SHA-256 `9e84e0b64925f9fdeb9450b364728a4076fa43cf8b46085ba2215722541f0d50`]; **backward-compatible receipt key note [`DEC-167`]:** the saved verification receipt `data/extracted/iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio_v0.9.0.json` preserves legacy self-test key `executable_gate35_self_tests` for hash/schema compatibility while top-level `gate_id: "GATE-37"` is authoritative for tooling, matching `GATE-34:84` and `GATE-35:97`).

---

## 1. Governance Invariants & Red-Team Closure Summary (`RT-1` + `RT-2` + Round-2..14 Blueprint Alignment)

Provisional `IIP-0058` (`DEC-139` / `GATE-37` / `GY-036`; staging directory `iip0058`) closes the Wave-6 architecture across two coupled pillars: (i) **Foundry v2.0 Two-Stage `Islet-SORT v2.0` + 2025–2026 Intrinsic Maturation Stack** (prospective Stage-0 component-sort qualification only — BOTH `GP2` and `ITGA1` return `promotion_authorized = false` per live `GY-024`), and (ii) **Honest 6th Arm `Arm Z-EnSC` (`ISLET1_ARM_Z_ENSC_V090`, TRL-6)** together with the **Master Integrated Wave-6 `2^20` & `2^24` Crosswalk Engine (`W6-C1..W6-C4`: provisional `IIP-0055`..`IIP-0058` / `GATE-34`..`GATE-37`)**.

All Wave-6 figures are **staged computational scenario outputs (`+0.00 pp` live odds credit until wet-lab qualification)**; none reflect completed wet-lab lot qualification. Fixed all-pass payoffs (e.g., `71.7864%` 6-Arm Central) assume all stated prospective Stage-0/1 gates pass across all four packages, whereas the 24-state factorized scenario average (`63.4731%` Central; C4's own incremental contribution holding C1–C3 fixed is **`+0.29 pp`**, moving from `63.1858%` to `63.4731%`) integrates over all 24 qualification states including the **`59.2944%` exact all-fail Honest L1 fallback** (**`6.75%` central factorized weight** on the exact all-fail state; **`22.50%`** across the 4 fallback-equivalent states), while the central all-pass state (`71.7864%`) carries **`1.35%` factorized weight**, an **`8.3134 pp` gap** above the `63.4731%` central factorized mean. Governed `v0.8.0` baselines (`54.12%` Core 3-Arm modular / `61.59%` Shipped L1 / `59.29%` Honest Monoculture) remain explicitly reported alongside. Every hard invariant from `wave6_master_contract.json` and `wave6_canonical_arm_manifest.json` is enforced fail-closed:

1. **`H1_allo = 88.0%` STRICTLY LOCKED (`Gate 28-A`, `IIP-0041`):** Recomputed exact Beta-Binomial posteriors confirm that descriptive non-exchangeable pooling (`12/12` VX-880 `PMID:40544428` + `3/3` Shi 2026 T1D C-peptide under IS `PMID:41765034` + `1/1` Wu 2024 T2D `PMID:38684699` = `16/16`) gives Uniform `Beta(1,1)` `P(H1 >= 0.90) = 83.32% < 90.0%` (strictly below `n_eff = 20.854345`, cross-context sensitivity only — NOT drug-free qualification), while insulin-free counts (`10/12 + 1/3 = 11/15`) give `1.70%`. `NCT04786262` (`N = 57` est.) spans distinct study arms/products; a synthetic cluster-ICC sensitivity (`2 MCBs [30, 27]`, `15 lots`) clears moderate ICC (`DEFF = 2.663`, `n_eff = 21.403`) at `57/57` (`90.56%`) but fails at `54/57` (`63.49%`).
2. **Design A Strictly Invariant (`ISLET1_DESIGN_A_V080_REF`):** Design A is strictly invariant at `(0.88, 0.78, 0.57, 0.69)` across every governed Wave-6 scenario (zero post-transplant drugs, zero ex-vivo rest, zero additional systemic or cuff biologics beyond its pre-existing `v0.8.0` `P04040` catalase hydrogel encapsulation barrier [`design_a_strictly_zero_protein_biologics = false`], `R1`/`R2` only).
3. **Ex-Vivo Rest Primary `H4` Credit = `0.000`:** Any `+0.015` ex-vivo rest uplift is confined strictly to prospective sensitivities on ALL eligible arms `B/X/Y/D/Z` only (never `A`).
4. **Canonical Product Manifest Alignment & Pre-Wet-Lab Honesty (`wave6_canonical_arm_manifest.json`, SHA-256 `2ba6c14b...` / canonical `3d863780...`):**
   - `Design Y-v3` (`ISLET1_DESIGN_Y_V3`): `4` knock-in / `5` total edited loci; `Dual-FailSafe (TBP::iCasp9 + B2M-/- CDK1::HSV-TK)` under collision-free `GATE-34` + `GY-030` 5-lineage whole-graft (`dual_switch_required_for_release = true`, `dual_switch_wetlab_qualified = false` pending Stage-0 wet lab); home `R3P`, allowed `R3P/R4`.
   - `Design D` (`ISLET1_DESIGN_D1B_LEAN_K2`): `2` edited loci (`chr7:ACTB_iCasp8` single-layer [NOT dual-switch] + `chr4:CXCL10_KI(SERPINB9+PD-L1[SYN6+])`) + `GY-030` 5-lineage whole-graft; home `R4`, allowed `R3P/R4`.
   - `Arm Z-EnSC` (`ISLET1_ARM_Z_ENSC_V090`): `4` knock-in / `5` total edited loci; `cell_origin = "allogeneic_EnSC"`, `Dual-FailSafe (TBP::iCasp9 + B2M-/- CDK1::HSV-TK)` under collision-free `GATE-34` + `GY-030` 5-lineage whole-graft (`dual_switch_required_for_release = true`, `dual_switch_wetlab_qualified = false`); home `R4`, allowed `R3P/R4`; single-pass `<= P20` (`<= 55.0 PD`).
5. **Unified `v2_round5_unified` 14-Field Provenance, Live Blueprint §7 OQ-012 Exact 75-Digit Decimal CP U95, Collision-Free Gate Sources (`GATE-34` / `GATE-37-*`), Alias Consistency, Authority-Flag Hygiene & Synthetic Isolation:** Every Gate 37 evaluator returns a structured `FAIL` dict on top-level non-dict payloads, uses the exact 75-digit `decimal.Decimal` Clopper-Pearson U95 solver (`1 <= n <= 10^12`, `0 <= k <= n`, zero `OverflowError`, plus underflow-free exact zero-event evaluation) enforcing live Blueprint §7 OQ-012 (`survivor_count_k == 0`, `effective_clonogenic_trials_n_eff >= 299,573,228`, `spike_in_detection_efficiency_eta >= 0.30`, `u95_exact <= 1e-8`), REQUIRES an explicitly passed and canonical-JSON SHA-256 verified `canonical_manifest` (`3d863780...`) on EVERY `AUTHENTICATED_ARCHIVED_WETLAB` call (`FAIL_CANONICAL_MANIFEST_CONTEXT_REQUIRED`), separates `canonical_arm_manifest_sha256` (`2ba6c14b...`) from the distinct lot `construct_manifest_sha256`, enforces all 14 `v2_round5_unified` fields including `authority_scope`, `bank_qualified`, and `promotion_authorized`, rejects contradictory authority flags (`physical_qualification_complete=false`, `release_authorizing=false`, `modeled_qualification_only=true`) on ALL records, enforces `trusted_evidence_store` alias consistency (`stored_by_id == stored_by_sha`), and recomputes full canonical JSON `archive_sha256`. Any `SYNTHETIC_FIXTURE` evaluation MUST return `decision = "SYNTHETIC_SELF_TEST_PASS"`, `bank_qualified = false`, and **`promotion_authorized = false`**.
6. **All Live `GY-001`–`GY-032` & Provisional `GY-033`–`GY-036` Rules Strictly Enforced:** Including `GY-006` (`WGS >= 30x` + `CAST-seq` `0` translocations), `GY-014` (zero in-vivo diazoxide credit), `GY-018` (integer teratoma denominators + lot attribution + U95), `GY-021` (`PE2max` only), `GY-024` (single versioned `ENSC_TERMINAL_REAGENT_REGISTRY_V2` + target-class ALK5/TGFBR1 exclusion + pulse-resolved dynamic two-pulse perifusion + `η_sort` + strict atomic whole-graft clinical release scope so BOTH `GP2` and `ITGA1` sorting ALWAYS return `promotion_authorized = false`), `GY-026` (`gy_026_txnip_ko_removal_status = "PENDING_ATOMIC_FOLDIN_MIGRATION"`), `GY-027(1)` (enforced for EVERY arm's home route in BOTH locked AND modular modes; unhardened `A/B/X` strictly barred from `R4`; `C1` prerequisite enforced for `R4` & `Z` in all 24 states), `GY-030` (authenticated 5-lineage whole-graft stressed `Gate 0V`), live `GY-032` (undisturbed TNF-α+IFN-γ guardrail), and provisional **`GY-036` (`BLOCK`)**.

---

## 2. Foundry v2.0 Two-Stage `Islet-SORT v2.0` & 2025–2026 Intrinsic Maturation Stack

### 2.1 `Gate 37-SORT-GP2` — Stage-4 `GP2+` CliniMACS (`P55259`, `PDB:7P6S` `1.35 Å` / `7P6T` `1.40 Å`)
- **Crystal & Glycan Honesty:** All 6 N-terminal/`D10C` disulfides (`C48–C59`, `C63–C157`, `C85–C172`, `C107–C145`, `C113–C177`, `C138–C146`) span **`2.027–2.070 Å` in `7P6S`** vs **`2.032–2.074 Å` in `7P6T`**. Deposited `NAG` heavy atoms are reported **separately** from protein `Asn` sequons: `7P6S` resolves `NAG` at **2 sites** (`N65/NAG201`, `N122/NAG202`; `G3` min distance **`13.200 Å`**) while `7P6T` resolves `NAG` at **3 sites** (`N65`, `N122`, `N134`; `G3` min distance **`12.780 Å`**; `N88` unmodeled in both); `G3` min distance to all 4 protein `Asn` sequons (`N65/N88/N122/N134`) is `10.132 Å` (`7P6S`) / `10.142 Å` (`7P6T`). Crystal-specific `G3` residue-mean B-factors are **`15.571 Å²` in `7P6S`** vs **`26.909 Å²` in `7P6T`** (explicitly NOT a general solution rigidity proof). Live HPA reports pancreatic `UMOD` (`P07911`) qualitatively as **`"not detected"`**; GTEx v8 pancreas RNA ratio is `5,284.1×` (`13,259.0` vs `2.509` TPM).
- **Primary Literature vs Prospective Gate & Denominator Separation:**
  - `Aghazadeh et al. 2022 (PMID:35364010)` Fig. 2 observed **`0/11` `GP2+` NSG recipients at `15 wk`** (exact one-sided 95% **`U95 = 23.84%`**) vs `4/15` unsorted and `3/17` flow-through. The **`0/12` `SCID-Beige` at `26 wk`** criterion (`U95 = 22.09%`) is a **new prospective Gate 37 requirement**, NOT Aghazadeh's observed result.
  - `Aghazadeh 2022` Table 1 MACS recoveries divide recovered `GP2+` cells by **ALL loaded Stage-4 cells** (already incorporating starting `%GP2+`; MUST NOT be multiplied again by starting `%GP2+`): `H1` printed **`15.81%`** (`6.33 B` loaded cells per `1 B` `GP2+`), while `H9` reports printed **`23.83%`** (`4.20 B` loaded cells per `1 B` `GP2+`) alongside a 3-replicate displayed mean of **`23.38%`** (`4.28 B` loaded cells per `1 B` `GP2+`). Estimating `50–100 B` input cells at `5–10%` `GP2+` assumes a separate low **conditional** per-`GP2+` capture efficiency `η_cond = 20%` (`15.38–30.77 B` at `η_cond = 65%`), requiring direct empirical conditional recovery measurement from integer input and recovered `GP2+` cell counts.
- **Strict Fail-Closed Pass Criteria (`evaluate_gate35_sort_gp2` — Intermediate MCB Banking ONLY):**
  1. **Intermediate-Bank-Only Scope (`promotion_authorized = false` ALWAYS):** Per contract scope `ALLOGENEIC_MCB_INTERMEDIATE_BANKING_ONLY`, even on `AUTHENTICATED_ARCHIVED_WETLAB` pass, GP2 MUST emit **`verdict = "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED"`**, **`authority_scope = "BANK_QUALIFICATION_ONLY"`**, **`bank_qualified = true`**, and **`promotion_authorized = false` ALWAYS**. `starting_cell_origin` MUST be `"allogeneic_hiPSC"` or `"allogeneic_EnSC"` matching a canonical allogeneic `product_id`. Compute **`calc_input_gp2_pct = 100.0 * input_gp2_pos_cells / input_total_loaded_cells`** (`abs(calc - declared) <= 0.5` AND `calc >= 40.0%`) and conditional capture **`100.0 * recovered_gp2_pos_cells / input_gp2_pos_cells >= 65.0%`**. Autologous lots (`ISLET1_DESIGN_D1B_LEAN_K2`) with `< 25.0%` receive **`BYPASS_AUTOLOGOUS_LOW_GP2`** (`bank_qualified = false`, `promotion_authorized = false`); autologous `>= 25.0%` **FAIL**.
  2. **Explicit Archive-Derived Release Measurements, Strict ASCII Canonical Animal & Assay ID Validation, Order-Insensitive Canonical-ID Roster Reconciliation, Separator-First -> Digit-Padding-Second 1-to-1 Equivalence Deduplication, Finite Diagnostics, Exposure Dose, Per-Animal `tumor_detected` & Follow-Up Audit, Mature Acinar Exclusion & Trusted Archive:** All percentages bounded `[0, 100]%` (all ratios divide BEFORE scaling by `100.0` with strict-JSON finite diagnostic enforcement); **`mature_acinar_cpa1_prss1_ptf1a_pct <= 2.0%`**; `GPI` MFI retention `>= 85.0%` (reconciled within `<= 0.1 pp` against archived `gpi_post_dissociation_mfi / gpi_baseline_mfi`); `PDX1+/NKX6.1+ >= 85.0%` (reconciled within `<= 0.1 pp` against archived `post_sort_pdx1_nkx61_pos_cells / post_sort_total_evaluated_cells`); `K_D <= 5.0 nM`; `UMOD` selectivity `>= 100×`; **`tumor_host_strain == "SCID-Beige"`**; integer `teratoma_events == 0` with `teratoma_n >= 12`, `teratoma_followup_weeks >= 26.0`, **`challenge_dose_cells >= 10,000,000`** (`10^7` cells; rejects `0`, `1`, or omitted dose!), AND explicit **`per_animal_exposures`** list (`len == teratoma_n >= 12`, strict ASCII canonical `animal_id` matching `^[A-Za-z0-9][A-Za-z0-9._:-]{0,63}$` rejecting ALL Unicode formatting/control/space/combining/confusable characters and deduplicated under separator-first `[._:-]` stripping followed by digit-run leading-zero normalization with 1-to-1 raw-vs-canonical-equivalence consistency [`FAIL_NONUNIQUE_CANONICAL_EQUIVALENCE_ID`] BEFORE U95 denominator derivation so ASCII punctuation or padding spellings of one animal NEVER inflate `n` or understate U95, reconciled **order-insensitively by canonical animal ID** across caller and archive aliases [`Audit R10-07`], plus strict canonical ASCII validation across ALL assay/lot/bank/record `*_id` fields [`FAIL_NONCANONICAL_ASSAY_OR_RECORD_IDENTIFIER`], every animal `dose_cells >= 10,000,000`, `lot_id == lot_id`, strict bool `tumor_detected` [`None`/missing -> `HOLD` withholding bank qualification; any `tumor_detected is True` -> immediate `FAIL`], and `followup_weeks >= 26.0`, reconciling `sum(tumor_detected) == teratoma_events == 0`). **Archive-Derived Authority, Common Study-Level Alias Validator & Completeness-First 5-State U95 Discipline (`Audit R5-02` / `R6-04` / `R6-07` / `R7-04` / `R8-07` / `R10-06` / `R10-07` / `R11-06` / `R12-05`):** ALL governing GP2 release measurements (`input_gp2_pos_pct`, `input_total_loaded_cells`, `input_gp2_pos_cells`, `recovered_gp2_pos_cells`, `macs_recovery_denominator_type`, `macs_recovery_eta_pct`, `mature_acinar_cpa1_prss1_ptf1a_pct`, `gpi_post_dissociation_mfi_retention_pct`, `gpi_post_dissociation_mfi`, `gpi_baseline_mfi`, `post_sort_pdx1_nkx61_pct`, `post_sort_pdx1_nkx61_pos_cells`, `post_sort_total_evaluated_cells`, `kd_gp2_nM`, `selectivity_vs_umod_fold`, `challenge_dose_cells`, `teratoma_n`, `teratoma_events`, `teratoma_followup_weeks`, `tumor_host_strain`, and `per_animal_exposures`) MUST be stored inside the verified `GATE-37-GP2` `v2_round5_unified` `lot_evidence_record` in `trusted_evidence_store` (with archived `teratoma_followup_weeks >= 26.0`, reconciled identically with EnSC across ALL present study-level follow-up aliases [`teratoma_followup_weeks`, `followup_weeks`, `study_followup_weeks`, `teratoma_observation_weeks`, `observation_weeks`] in BOTH archive and caller payloads plus per-animal follow-up floor consistency via `_audit_study_level_followup_aliases`: archive alias disagreement fails closed with `WITHHELD_INTERNAL_ARCHIVE_CONFLICT`, explicit `None`/missing archive study follow-up alias records governed `HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS`, and caller alias disagreement or explicit `None` caller alias against a present archive fails closed with `AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT` keeping official U95 strictly archive-derived) with mandatory verified `canonical_manifest`; ALL threshold pass/fail decisions are derived strictly from the verified archived values, archive completeness is evaluated BEFORE absent-field comparison and paired archive/caller representations compare **only overlapping present values** (so an omitted/`None` required field in one or both paired archive representations records a governed `HOLD` [`HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:<field>` or `HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS`, `u95_derivation_source = "UNVERIFIED_AGGREGATE_HOLD_ONLY"`] rather than a false internal-conflict or caller-vs-archive `FAIL`, while ALL overlapping present values and canonical/raw animal IDs across every archive and caller representation are still strictly reconciled so ANY contradiction between two present values returns `FAIL` with `WITHHELD_INTERNAL_ARCHIVE_CONFLICT` or `WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL` — NEVER pairing `FAIL` with `UNVERIFIED_AGGREGATE_HOLD_ONLY`!), ANY corroborated parent-vs-archive mismatch (`> 1e-12` or unequal count/string) returns `FAIL`, and missing archived evidence alone returns governed `HOLD`.

### 2.2 `Gate 37-SORT-ITGA1-Ridge` — Stage-6/7 Narrowed Non-MIDAS `ITGA1` (`P56199`, `1PT6`/`1QC5`/ALL 10 `2M32` Conformers — Live `GY-024` Component Sort Qualification Only)
- **All-10-Conformer `2M32` Ensemble Kabsch Audit (Scale-Relative Two-Sided `SO(3)` SVD):**
  - Alignment over **`31 preselected core positions`** (`20/31` annotated β-sheet in both `1PT6:A` and `2M32:A`; restricting to those `20` β-sheet positions changes Model 1 RMSD from `1.2323 Å` to `0.6752 Å`) via scale-normalized two-sided `3×3` Kogbetliantz `SO(3)` SVD with scale-relative rank tolerance (`tol = 1e-9 * max_coord_scale`, `det(R) == +1.0`) across **all 10 NMR conformers of `2M32`** reproduces Model 1 (`RMSD 1.2323 Å` vs `1PT6:A`, `1.2165 Å` vs `1QC5:A`; C-terminal segment `338–358` mean/max CA shift `8.518 / 14.867 Å` at `u346`).
  - **Ensemble Min / Median / Max for `K292–Q295–D296` across ALL 10 `2M32` conformers:**
    - **Collagen nearest heavy atom:** Model 1 `15.605 Å`; ensemble min **`14.838 Å`** (conformer 6), median `16.889 Å`, max `17.733 Å`; **`7/10` >= `15.6 Å`**, **`10/10` >= `14.5 Å`**.
    - **C-terminal segment `338–358` nearest heavy atom:** Model 1 `12.263 Å`; ensemble min **`10.909 Å`** (conformer 5), median `12.574 Å`, max `14.044 Å`; **`7/10` >= `12.2 Å`**, **`10/10` >= `10.5 Å`**.
    - **Combined legacy cuts (`>= 15.6 Å` AND `>= 12.2 Å`):** **`6/10` conformers** (`1, 2, 3, 4, 8, 10`).
    - **`Mg²⁺` nearest heavy atom:** apo `1PT6:A` **`20.930 Å`**; `2M32` Model 1 `20.059 Å`, ensemble min **`19.690 Å`** (conformer 10).
    - **Glycan Honesty:** `1PT6`, `1QC5`, and `2M32` contain **zero deposited glycan atoms** (`0`). Distances to `N217/N317/N341` (`17.377 / 17.765 Å`) are strictly **protein Asn sequon heavy-atom distances**.
  - **Disposition:** `K292–Q295–D296` is strictly **`structural_non_overlap_candidate_only = True`** (`functional_preservation_established_in_silico = False`); `E333` and `E300` remain excised.
- **Strict Fail-Closed Pass Criteria (`evaluate_gate35_sort_itga1_ridge` — Live `GY-024` Component Sort Qualification Only):**
  1. **Live `GY-024` Authority Scope (`promotion_authorized = false` ALWAYS):** Per live `GY-024` (`OFFGRID_GUARD_014`) and `STAGE-0-EXECUTION-PLAYBOOK.md`, clinical lot release is strictly reserved for the live atomic whole-graft ledger + `Gate 0S > 138.3 IU` escalation + matched adult-islet two-pulse absolute insulin & glucagon traces + `SLC18A1 < 1%` reconciliation alongside `8% TPH1`. A passing authenticated `ITGA1` sorting evaluation ALWAYS returns **`verdict = decision = "PASS_COMPONENT_SORT_QUALIFICATION"`**, **`authority_scope = "COMPONENT_SORT_QUALIFICATION_ONLY"`**, **`promotion_authorized = false`**, **`component_sort_qualified = true`**, and **`clinical_release_requires_atomic_ledger = true`** (and `"SYNTHETIC_SELF_TEST_PASS"` / `promotion_authorized = false` on synthetic tier). ANY caller payload or archived `GATE-37-ITGA1` record claiming `CLINICAL_LOT_RELEASE` or `promotion_authorized = true` MUST **`FAIL`** closed (`GY024_FAIL_ITGA1_SORT_CANNOT_AUTHORIZE_CLINICAL_LOT_RELEASE`).
  2. **Exact Residue Allowlist:** `targeted_residues` MUST equal `{"K292", "Q295", "D296"}` — ANY MIDAS residue, collagen-contact residue, excised `E333`/`E300`, or unauthorized extra residue returns **`FAIL`**.
  3. **Explicit Same-Unit Live-Cell EC50 Selectivity, Complete 23-Field Archive-Derived Authority & Coherent Component-Sort Tuple (`Review #9` / `Audit R6-03` / Round-14 `GY-024`):** Record BOTH **`live_cell_ec50_itga1_target_nm`** and **`live_cell_ec50_itga2_offtarget_nm`** (nM, `> 0`) and require **`selectivity_ratio = live_cell_ec50_itga2_offtarget_nm / live_cell_ec50_itga1_target_nm >= 100.0`**. Require and derive ALL 23 governing ITGA1 component-sort measurements (`binder_id`, `assay_lot_id`, `epitope_contact_residues`, `binder_valency`, `capture_temp_C`, `kd_itga1_nM`, `spr_selectivity_vs_itga2_fold`, `spr_selectivity_vs_itga10_fold`, `spr_selectivity_vs_itga11_fold`, `live_cell_ec50_itga1_target_nm`, `live_cell_ec50_itga2_offtarget_nm`, `collagen_midas_inhibition_pct`, `isx9_nkx61_retention_pct`, `pcamkii_retention_pct`, `pfak_y397_fold_vs_vehicle`, `psrc_fold_vs_vehicle`, `integrin_internalization_pct`, `residual_ligand_ng_per_1e6`, `post_sort_tph1_sc_ec_pct`, `alpha_cell_respike_pct`, `oq018_low_glucose_1mM_glucagon_fold`, `oq018_glucagon_auc_l95`, `common_denom_eta_sort_pct`) plus **`entpd3_mature_beta_pct`** strictly inside the verified archived `GATE-37-ITGA1` `itga1_live_cell_selectivity_record` in `trusted_evidence_store` (ANY archive contradiction or caller mismatch `> 1e-12` MUST FAIL with `bank_qualified = false`, `component_sort_qualified = false`, `promotion_authorized = false`; ANY missing required archived field MUST HOLD!), AND validate `(decision, authority_scope, bank_qualified, promotion_authorized)` as ONE coherent non-release tuple (`PASS_COMPONENT_SORT_QUALIFICATION` / `PASS_ITGA1_RIDGE_QUALIFICATION` pairs ONLY with `authority_scope == "COMPONENT_SORT_QUALIFICATION_ONLY"`, `bank_qualified == true`, `promotion_authorized == false`; `STAGE_LIMITED_SORT_ONLY` pairs ONLY with `authority_scope == "STAGE_LIMITED_SORT_ONLY"` and `promotion_authorized == false`).
  4. **Non-Competition, Signaling, `OQ-018` Re-Spike & `ENTPD3` Component-Sort Gate:** `0–4 °C` `MONOVALENT_TRACELESS` release (`<= 1.0 ng/10^6` cells), `K_D <= 10.0 nM`, individual `>= 100×` SPR selectivity vs `ITGA2`, `ITGA10`, and `ITGA11`, `<= 10.0%` collagen inhibition, `>= 95.0%` `NKX6.1` AND **`p-CaMKII`** retention (`PMID:42962661`), live-cell **`p-FAK(Y397)` AND `p-Src` `<= 1.2×`** vehicle, internalization `<= 10.0%`, post-sort **`TPH1+ SC-EC <= 8.0%`** (paired with same-lot `SLC18A1 < 1%` reconciliation in the atomic ledger), **`25–30%` mature α-cell re-spiking** (`OQ-018` `1 mM` glucagon `>= 2.0×`, `L95_t >= 0.85`), `η_sort >= 55.0%`, lot-linked `assay_lot_id == lot_id`, mandatory verified `canonical_manifest`, AND **`entpd3_mature_beta_pct >= 50.0%`** reconciled with the archived record for `PASS_COMPONENT_SORT_QUALIFICATION` — when `entpd3_mature_beta_pct` is absent in both parent and archive, return explicit non-release **`STAGE_LIMITED_SORT_ONLY`** (`promotion_authorized = false`, `component_sort_qualified = false`); when `< 50.0%`, return **`FAIL`**.

### 2.3 `ENTPD3` (`O75355`) Empirical QC & 2025–2026 Intrinsic Maturation Stack
- **`ENTPD3` (`O75355`):** `0` experimental human PDBs (`AF-O75355-F1` pLDDT `90.81` only); retained strictly as empirical `hN3-B3s` GMP release QC (`>= 50.0%`; `Saunders 2019 PMID:30449685`; `Docherty 2021 PMID:34380694`).
- **Associative Stage-5 Hypothesis (`Misra et al. Mar 2026 PMID:41851084`) & Verified Maturation Stack:** Persistent `NGN3` expression is **associated** with pancreatic `EC`-like differentiation (observational association, not claimed causal); paired with empirical post-sort `TPH1+` readout (`<= 8.0%`), Stage-1 `LatA` (`41927580`, hPSC only), Stage-4 `ISX-9`/Collagen (`42962661`), `ENSC_TERMINAL_REAGENT_REGISTRY_V2` terminal `ALK5i`-free Stage-6/7 maturation (`30661993`, `GY-024`), `WY14643` (`41372150`), **`PKM1` overexpression** alleviating resting PEP accumulation and enhancing glucose-stimulated calcium and insulin secretion (`Lin et al. Dec 2025 PMID:41423449`; whereas acute PKM2 agonist `TEPP-46` produced **no significant enhancement** in insulin or calcium in Supp Fig 7F/G — NOT attributed as Lin 2025's PKM1 intervention), `DEC1` (`41385368`), Zinc-transport inhibition using GEO-deposited compound **`SU6656`** (`GSM8880337`, `Wang et al. Apr 2026 PMID:41932324`), and Stage-7 cryo enrichment (`39083654`).

---

## 3. Honest 6th Arm `Arm Z-EnSC` (`ISLET1_ARM_Z_ENSC_V090`) & `Arm Z-GINS` Reserve Gates

### 3.1 `Gate 37-EnSC-P19-SinglePass` (Unrounded Single-Pass Ceiling `<= 55.0 PD` & `<= P20`)
- **Truthful Precedent Disclosures (`Wu 2024 PMID:38684699`, `Shi 2026 PMID:41765034`, `NCT07126873`):**
  - `Wu 2024` monitored 1 T2D recipient for `116 wk` with insulin withdrawn at week `11` (**`~105` observed insulin-free weeks** under kidney-Tx immunosuppression), reporting static GSIS, one unedited `P25` karyogram, `0/20` teratomas (`U95 = 13.91%`), `23.1%` total FACS `GCG+` comprising `22.1%` bihormonal + **`1.0%` monohormonal `GCG+/C-pep-`**, `19.54%` scRNA-seq cells labeled `TPH1+` β cells, `29` differential exonic nonsynonymous genotype rows at unedited `P20` (`12/29` `het -> alt-hom` shifts), `~50%` avascular loss assumption, and Stage-4 `A83-01` retention.
  - `NCT07126873` does **not** qualify the edited `Arm Z-EnSC` bank. Secondary reporting on Shi 2026 (PMID:41765034, a mixed three-person series) describes loss of C-peptide after immunosuppression stopped. Individual subtype, serology and case details await primary full-text review. Intrinsic autoimmune protection has not been demonstrated, so the model assigns zero credit.
- **Strict Fail-Closed Pass Criteria (`evaluate_gate35_ensc_p19_singlepass`):**
  1. `product_id == "ISLET1_ARM_Z_ENSC_V090"`, non-PBMC seedline (`ADIPOSE_CIPSC`/`CLINICAL_HESC`), `0` baseline `BCOR`/COSMIC Tier-1 mutations.
  2. **Single Versioned Governed Terminal-Reagent Registry (`ENSC_TERMINAL_REAGENT_REGISTRY_V2`, `GY-024`, synchronized verbatim between verifier and machine-readable side contract and summarized here):** Explicitly **`FAIL`** on ALL 15 canonical `ALK5/TGFBR1` inhibitors (`A83-01`, `SB-431542`, `SB-505124`, `RepSox`, `LY364947`, `GW788388`, `Galunisertib`, `LY2157299`, `Vactosertib`, `TEW-7197`, `PF-06952229`, `ALK5i-II`, `SD-208`, `EW-7197`, `IN-1130`) and aliases, **`FAIL`** on blank tokens or contradictions with `terminal_alk5i_class_exposed`, **`FAIL`** on generic unidentifiable class labels (`"PKM1 activator"`, `"ZnT-inhibitor"`, `"small molecule"`, etc. — MUST NEVER pass!), **`ALLOW`** ONLY concrete registered compounds (authoritative full table + aliases in `iip0058_armz_ensc_sortv2_portfolio_side_contract_v0.9.0.json`, including `Betacellulin`, `Nicotinamide`, `DEC1-entrainer`, `T3`, `WY14643`, `N-acetylcysteine`, `Trolox`, `R428`, `LDN-193189`, `Sant-1`, `XXi`, `ISX9`, `SU6656` [`GSM8880337` / `PMID:41932324`], `TEPP-46` [non-ALK5i PKM2 comparator only, NOT Lin 2025 PKM1 overexpression], `TPEN`, `ZnSO4`, `Heparin`, `ZM447439`, `CMRL-1066`, `MCDB-131`, `BSA`, `HSA`, `GlutaMAX`, `B27`), and **`HOLD`** on ANY unknown/unregistered terminal reagent!
  3. **One Exact Unrounded Single-Pass Ceiling:** `editing_passes == 1`, `0.0 < mcb_plus_wcb_passage <= 20.0`, `0.0 < mcb_plus_wcb_pds <= 55.0` (matching modeled `53.3412 PD / 19.0504 P`, leaving `1.66 PD` margin requiring multi-lot differentiation verification), and `mcb_plus_wcb_pds >= mcb_plus_wcb_passage`.
  4. **Unified `v2_round5_unified` Trusted Upstream (`GATE-34`, Rejecting Live `GATE-32`) & Current-Assay (`GATE-37-ENSC`) Records, Prerequisite Digest Binding, Live Blueprint §7 OQ-012 Exact 75-Digit Decimal Gate 5, & Bank-vs-Clinical Separation:** Five 14-field schema-verified lot-linked records (mandatory verified `canonical_manifest`, distinct `construct_manifest_sha256`, full canonical `archive_sha256` verification in alias-consistent `trusted_evidence_store`): `dual_failsafe_record` (**`GATE-34`**, W6-C1 `W6_HYGIENE_DUAL_FAILSAFE`, explicitly REJECTING live `GATE-32` as a `DEC-130` Islet-SHIELD debris recall role collision: `TBP::iCasp9 + B2M-/-_CDK1::HSV-TK`, `dual_switch_qualified = true`, `bank_qualified = true`, AND `prerequisite_archive_sha256s` matching `gate0v_5lineage_record["archive_sha256"]` & `gate5_oq012_record["archive_sha256"]`), `gate0v_5lineage_record` (`GATE-0V`: exact 5 `lineages_verified`, **`whole_graft_stressed_tested = true`**, `bank_qualified = true`, `U_esc <= 1e-4`, `U_cond <= 1e-3`, `caspase >= 5.0x`), **`gate5_oq012_record` (`GATE-5`**, exact live Blueprint §7 / `wetlab_contract.py` OQ-012: `bank_qualified = true`, `oq012_clonogenic_regrowth_pass = true`, `survivor_count_k == 0` [ANY `k >= 1` returns `FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8`], explicit `tested_cells_n` [`1 <= n <= 10^12`], `clonogenic_fraction_f` in `(0, 1]`, `spike_in_detection_efficiency_eta >= 0.30` [`<= 1.0`], `effective_clonogenic_trials_n_eff <= floor(tested_cells_n * clonogenic_fraction_f * spike_in_detection_efficiency_eta)` [missing recovery/denominator fields return governed `HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR`], and `effective_clonogenic_trials_n_eff >= 299,573,228` with exact 75-digit Decimal Clopper-Pearson `u95_exact <= 1e-8` and zero understatement [zero-survivor underpowered runs return governed `HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS`]), `genomic_qc_record` (`GENOMIC-QC-GY006`: `P26 >= 20/20`, `WGS >= 30x`, `CAST-seq = 0`, `SA-beta-gal <= 5%`, rejecting conflicting terminal-exposure metadata if present), AND mandatory **`current_assay_evidence_record` (`GATE-37-ENSC`)** reconciling the lot's archived tumor count, challenge dose, follow-up, host, PD, passage, editing_passes, pulse1_si, pulse2_si, `entpd3_mature_beta_pct`, lineage fractions, AND `terminal_reagents`. **Bank vs Clinical Authority:** `PASS_COMPOSITE_BANK_QUALIFICATION` / `PASS_WHOLEGRAFT_BANK_QUALIFICATION` (`authority_scope = "BANK_QUALIFICATION_ONLY"`) yields **`STAGE_LIMITED_BANK_QUALIFIED`** (`authority_scope = "BANK_QUALIFICATION_ONLY"`, `bank_qualified = true`, **`promotion_authorized = false`**); clinical lot release (`authority_scope = "CLINICAL_LOT_RELEASE"`, `promotion_authorized = true`) REQUIRES Gate 0V `PASS_COMPOSITE_CLINICAL_RELEASE` / `PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE` (`promotion_authorized = true`, `bank_qualified = true`, `whole_graft_stressed_tested = true`) AND clinical `GATE-34`, live OQ-012 `GATE-5`, `GENOMIC-QC-GY006`, and `GATE-37-ENSC`.
  5. **Host, Challenge Dose, Common Study-Level Alias Validation, Archived Per-Animal Teratoma Roster Tuple Reconciliation, Strict Completeness-First 5-State U95 Archive Isolation & Alias Alignment (`Audit R7-03` / `R8-07` / `R8-08` / `R9-05` / `R10-06` / `R10-07` / `R11-06` / `R12-05`), Pulse-Resolved GSIS & Lineage Reconciliation:** **`tumor_host_strain == "SCID-Beige"`**, **`tumor_challenge_dose_cells >= 10,000,000`** (`10^7` edited cells), integer teratoma `0/n` (`n >= 20`, `>= 26 wk`, study-level follow-up aliases [`teratoma_followup_weeks`, `followup_weeks`, `study_followup_weeks`, `teratoma_observation_weeks`, `observation_weeks`] validated symmetrically with GP2 across BOTH archive and caller payloads via `_audit_study_level_followup_aliases` and reconciled against the per-animal follow-up floor, lot-linked & reconciled order-insensitively by canonical animal ID against a mandatory structured per-animal dict roster inside `current_assay_evidence_record`: canonical key **`per_animal_teratoma_outcomes`**, accepted structured roster aliases `per_animal_exposures` and `teratoma_animal_outcomes`; ID-only list aliases `animal_ids` and `teratoma_animal_ids` are reconciled for canonical + 1-to-1 raw identity when supplied but NEVER satisfy the full structured per-animal roster requirement on their own). Official teratoma U95 derivation evaluates **archive completeness BEFORE absent-field comparison and compares ONLY overlapping present values across paired archive and caller representations** (so an omitted/`None` required field in one or both paired archive representations records a governed `HOLD` rather than a false internal-conflict or caller-vs-archive `FAIL`, while ALL overlapping present values and canonical/raw animal IDs across every archive and caller representation are still strictly reconciled to preserve every genuine contradiction between present values) and enforces a strict **5-state `HOLD`-vs-`FAIL` consistent** archive-isolation discipline (applied symmetrically to EnSC and GP2; **NEVER pairing `FAIL` with any `*_HOLD_ONLY` `u95_derivation_source`**): (i) **internally conflicting or invalid archive** (e.g., two paired archive representations or study-level aliases disagreeing on overlapping present values or canonical/raw IDs, archive aggregate vs roster contradiction, duplicate canonical animal ID, invalid archive ID, or malformed row) withholds official `teratoma_onesided_95pct_u95_pct = null` and official counts with `u95_derivation_source = "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"` (`FAIL`); (ii) **missing or incomplete archived evidence ONLY (zero hard `FAIL` reasons anywhere — including when one or both paired archive representations omit otherwise consistent required fields or carry an explicit `None` study-level follow-up alias)** yields governed `HOLD` (e.g., `HOLD_ENSC_MISSING_ARCHIVED_PER_ANIMAL_TERATOMA_ROSTER`, `HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:<field>`, or `HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS`), sets `teratoma_onesided_95pct_u95_pct = null` and `u95_derivation_source = "UNVERIFIED_AGGREGATE_HOLD_ONLY"`, and isolates any valid aggregate-only bound under `provisional_unverified_aggregate_u95_pct`; (iii) **missing or incomplete archived evidence WITH an independent corroborated conflict or hard `FAIL` anywhere** (e.g., caller-vs-archive conflict on another present animal/field, caller-reported positive, Gate-34/Gate-5/identifier fail) preserves the hard `FAIL` (`bank_qualified = false`, `promotion_authorized = false`), withholds official `teratoma_onesided_95pct_u95_pct = null`, official counts `null`, and `provisional_unverified_aggregate_u95_pct = null`, and sets `u95_derivation_source = "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"` (NEVER `UNVERIFIED_AGGREGATE_HOLD_ONLY`); (iv) **internally valid complete authenticated archive with 100% clean caller reconciliation** derives official U95 and counts strictly from the authenticated archive with `u95_derivation_source = "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"` and `caller_roster_reconciliation_status = "MATCHED"`; (v) **internally valid complete authenticated archive contradicted by caller** (e.g., caller-only positive, dropped caller row, altered field, caller study-level alias conflict or explicit `None` caller alias against a present archive, or malformed caller roster) derives official `teratoma_onesided_95pct_u95_pct` and official counts strictly from the authenticated archive with zero caller contamination, sets `u95_derivation_source = "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"` and `caller_roster_reconciliation_status = "CONFLICT_CALLER_MISMATCH"`, isolates any parseable caller-only U95 separately under `caller_reported_unverified_u95_pct`, and withholds promotion (`FAIL`). Every per-animal row enforces strict ASCII canonical `animal_id` with separator-first -> digit-padding-second 1-to-1 raw equivalence, lot match, normalized dose (`challenge_dose_cells` / `dose_cells` / `tumor_challenge_dose_cells` `>= 10,000,000`), normalized follow-up (`followup_weeks` / `teratoma_followup_weeks` `>= 26.0`), and strict bool outcome (`tumor_detected` / `teratoma_detected` / `teratoma_observed` / `tumor_observed`), reconciling overlapping present values of ALL four normalized fields `(lot_id, challenge_dose_cells, followup_weeks, teratoma_detected)` per canonical animal order-insensitively across ALL paired archive aliases, caller aliases, and caller-vs-archive representations (`FAIL_ENSC_PER_ANIMAL_ROSTER_FIELD_MISMATCH` on ANY discrepancy between present values, rejecting ANY positive animal outcome even against aggregate `0` and rejecting disjoint rosters); `functional_maturation_record` requiring `DYNAMIC_TWO_PULSE` (`pulse1_si >= 2.0`, `pulse2_si >= 2.0`, consistent `dynamic_gsis_si >= 3.0`), `stepdown_shutoff_t90_min <= 3.0`, `oq018_low_glucose_1mM_glucagon_fold >= 2.0`, `oq018_glucagon_auc_l95 >= 0.85`, `stage7_ins_nkx61_beta_pct >= 50.0%`, **`entpd3_mature_beta_pct >= 50.0%`**, `stage7_monohormonal_gcg_cpep_neg_alpha_pct >= 20.0%`, `stage7_tph1_sc_ec_pct <= 8.0%`, AND mutually exclusive lineage sum `<= 100.0%`.

### 3.2 `Gate 37-GINS-OQ018-Reserve` (`0.00 pp` Active Wave-6 Credit)
- Holds `ISLET1_ARM_Z_GINS_WAVE7_RESERVE` (`Huang 2023 PMID:37106062` measuring `2.2 ± 1.3%` total `GCG+` — `11.36×` below `25%` / `13.64×` below `30%`; `Lu 2025 PMID:41202817`; preprint `Dattoli 2026 PMID:42523425`) at **`0.00 pp` active Wave-6 credit** (`promotion_authorized = false` ALWAYS!) until ALL pass with mandatory verified `canonical_manifest` and archived `GATE-37-GINS` `study_evidence_record` in `trusted_evidence_store` explicitly binding AND reconciling **`study_id`**, **`lot_id`**, **`non_integrating_platform_verified == True`**, **`vector_copy_number_per_cell == 0.0`**, **`process_class == "NON_INTEGRATING_NPM"`**, **`vcn_assay_id`**, **`mouse_durability_days >= 180.0`**, **`nhp_durability_days >= 90.0`**, **`nhp_durability_pass_count >= 3`**, **`polyclonal_donor_count >= 6`**, **`polyclonal_donor_survival_pct >= 80.0`**, enforcing strict canonical ASCII ID validation across ALL matching assay/study/lot/bank/record `*_id` fields (`FAIL_NONCANONICAL_ASSAY_OR_RECORD_IDENTIFIER` on any invisible Unicode format character), AND reconciling EVERY present donor/NHP roster alias across archive and caller to ONE canonical ASCII ID set with separator-first -> digit-padding-second 1-to-1 raw equivalence (`Audit R7-09` / `R7-04` / `R8-07`; plus tamoxifen-free, Liraglutide-free `t90 <= 3.0 min`, `25.0–30.0%` monohormonal α-cell co-aggregation, `50–150 µm` reaggregation, `OQ-018 >= 2.0× / L95_t >= 0.85`, mucin `<= 5.0%`, `>= 180 d` mouse & `>= 90 d` NHP durability, `>= 80.0%` polyclonal T1D PBMC survival).

---

## 4. Master Integrated Wave-6 `2^20` & `2^24` Crosswalk (`< 1e-12` Unrounded & `0.00e+00` Display Parity)

All figures below reproduce external `wave6_master_contract.json` (`bd229b24...`) to **`< 1e-12` unrounded** and **`0.00e+00` display** with `H1_allo = 88.0%` locked, Design A (`ISLET1_DESIGN_A_V080_REF`) strictly invariant at `(0.88, 0.78, 0.57, 0.69)`, `0.000` primary ex-vivo rest credit, exact sharp **`H2/H3` transportation LP** bounds (holding `H2/H3` marginals fixed with `H1/H4` independent), **`any_arm_per_hurdle_frechet_diagnostic_pct`**, exact **24-state weight-dependence LP** bounds (validating all 24 unique canonical states + finite non-bool payoffs + unit-sum marginal triples), and clean segregation of `reachable_scenarios` vs `diagnostic_prerequisite_waived_counterfactuals`. Note that **`Independent-Block Product of Hurdle Caps`** (`74.9586%` in 6-Arm Central) answers a different dependence question from the feasible **`77.4094%` sharp `H2/H3` transport LP maximum**:

| Reachable Scenario (`wave6_master_contract.json` Round-5) | Locked (%) | Modular (%) | Independent-Block Product of Hurdle Caps (%) | Strassen `H123/H4` (%) | Sharp `H2/H3` LP (%) / Scope Note |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`L0_core_3arm`** *(Frozen Layer-1 3-Design)* | `50.7782` | `54.1163` | `57.9176` | — | Core 3-design baseline (invariant) |
| **`L1_shipped_IIP0035_phi0`** *(Shipped 5-Arm)* | `60.6439` | `61.5921` | `66.4117` | `[50.7493, 70.7383]` | Governed `v0.8.0` 5-arm baseline |
| **`L1_honest_monoculture_phi_inc_0.50`** | `58.6592` | `59.2944` | `66.4117` | `[45.5304, 68.9550]` | All-fail fallback baseline (`59.2944%`) |
| **`Wave5_L3B_audited_caveated`** *(Ref)* | `66.0079` | `66.5731` | `70.5921` | `[56.9351, 75.7384]` | Audited Wave-5 comparator |
| `W6_C1_standalone_over_honest_L1` | `60.5418` | `61.2934` | `66.4117` | `[49.3262, 70.8869]` | `+1.9990 pp` vs Honest `L1` |
| `W6_C2_plus_C1_R4Omentum_zeroRest` | `63.9706` | `65.7716` | `69.3451` | `[59.6313, 70.8869]` | `+6.4772 pp` (`C1` prerequisite met) |
| `W6_C3_noinv` / `full` (`A` frozen) | `61.4821` / `62.6034` | `62.1160` / `63.2079` | `69.3964` / `70.2919` | `[48.8046, 72.0998]` / `[50.2311, 73.3096]` | `+2.8216` / `+3.9135 pp` (`A` frozen) |
| `W6_C4_plus_C1_ArmZ_EnSC_R3P` | `61.8340` | `62.5428` | `67.8250` | `[49.8451, 72.5763]` | `+3.2484 pp` (`C1` prerequisite met) |
| **`Wave6_5Arm_Conservative_NoInvVax`** | `66.7708` | `68.5061` | `72.0122` | `[62.3521, 74.2585]` | Sharp `H2/H3` LP **`[59.5756, 74.3372]`**; any-arm Fréchet `[67.10, 88.00]` |
| **`Wave6_5Arm_Central_H1_88_LOCKED`** | `68.4615` | `70.1592` | `73.3967` | `[64.5525, 75.5583]` | Sharp `H2/H3` LP **`[61.4097, 75.7935]`**; any-arm Fréchet `[69.02, 88.00]` |
| **`Wave6_6Arm_Conservative_NoInvVax`** | `68.8786` | `70.1147` | `73.5447` | `[64.5912, 75.9829]` | Sharp `H2/H3` LP **`[61.9240, 75.9092]`**; any-arm Fréchet `[69.24, 89.84]` |
| **`Wave6_6Arm_Central_EnSC_H1_88_LOCKED`** | **`70.5959`** | **`71.7864`** | **`74.9586`** | **`[66.7571, 77.2940]`** | **CANONICAL ALL-PASS PAYOFF** — Sharp `H2/H3` LP **`[64.0442, 77.4094]`**; any-arm Fréchet `[71.13, 89.84]` |
| **`Wave6_6Arm_Selected_Harsh_Stress_phi050_NoInvVax`** | `66.0575` | `67.0640` | `71.2157` | `[61.7824, 74.0830]` | Selected harsh correlation stress |
| *Wave-7 Horizon (True Non-hiPSC, `A` frozen, `0 pp` W6)* | `74.0486` | `75.6752` | `78.6453` | `[71.8828, 80.9542]` | Wave-7 Horizon (`0.00 pp` Wave-6 credit) |

- **Segregated Diagnostic Prerequisite-Waived Counterfactuals (Excluded from 24-State Reachable Set):** `Diag_PrereqWaived_C2_isolated_zeroRest` (`63.9005%`, `+4.6061 pp`); `Diag_PrereqWaived_C2_c4univ_held_0.92_site_only` (`62.3542%`, `+3.0598 pp`); `Diag_PrereqWaived_C2_prospective_rest_1p5pp_all_eligible_BXYD` (`64.0218%`, `+4.7275 pp`); `Diag_PrereqWaived_C4_isolated_EnSC_R3P` (`60.7711%`, `+1.4767 pp`).
- **Mandatory Audit Sensitivities (all verified `< 1e-12` unrounded):** `C1` marginals only at `phi_inc=0.50` (`60.3000%`) and `phi_inc=0.75` (`59.3226%`); `C3` `c3=0.89` (`60.9698%`); 6-Arm `phi_inc=0.50` (`71.2377%`); `c4_univ=0.92` (`70.0186%`); `c3=0.89` (`68.6010%`); `Z` fully nested `H1` (`70.6621%`); **FORWARD `H1=90%` sensitivities — BOTH `72.7709%` (true 1-param `c1_allo=0.90`, `c1_univ_z=0.925`) AND `73.1296%` (2-param `c1_allo=0.90`, `c1_univ_z=0.940`) move reference Arm A's `H1` `88% -> 90%` via its allogeneic class while leaving Arm A's `H2–H4` (`78%/57%/69%`) unchanged**; **5-eligible-arm prospective rest (`+1.5 pp` on ALL `B/X/Y/D/Z`, `A` frozen) `71.9131%`**.

### Released-Product 24-State Scenario Average & Exact 24-State Weight-Dependence LP Bounds (`C1` Prerequisite Enforced for `R4`/`Z`; InvVax `10%–17%`)
Factorized point estimates average across all 24 qualification states including the **`59.2944%` exact all-fail Honest L1 fallback** (**`6.75%` central factorized weight** on exact all-fail; **`22.50%`** across the 4 fallback-equivalent states); each sharp weight-LP interval holds the four package qualification marginals fixed over arbitrary joint dependence (validated for exact 24 unique canonical states, finite non-bool payoffs, length-3 `[0,1]` triples, and unit sum). **Event-semantics disclosure (`DEC-167`):** In this historical 24-state snapshot (`c1_prerequisite_enforced_for_r4_and_z_in_24state_ev: true`), `C1` (`GATE-34` v0.9.0 chassis/switch hardening) strictly gates `C2` (`R4`) and `C4` (`Arm Z-EnSC`), whereas external `C3` biologics (`SHIELD` / `Cuff v2.0` / `InvVax`) are modeled as transferable onto governed v0.8.0 parent arms even when v0.9.0 `C1` fails (distinguishing portfolio-transfer modeling from `GATE-36`'s v0.9.0 lot-level `GATE-34` upstream check); under strict `C1`-gating of `C3` (`C3` credited only when `C1` passes), the central 24-state pre-lab scenario average shifts from `63.4731%` to **`62.6234%`** (`-0.8497 pp`), while all-pass headline payoffs (`71.7864%` Wave-6 / `73.5239%` Wave-7) remain strictly invariant:
- **Conservative (`p_c1=0.35, p_c2=0.35, p_c3=(0.60,0.30,0.10), p_c4=0.25`; all-pass factorized weight `0.3062%`):** Locked **`61.1567%`**, Modular **`61.9345%`**, Indep.-Block Hurdle-Cap Product **`68.1894%`** (`+2.6401 pp` vs Honest `L1`, `+0.3424 pp` vs Shipped `L1`); **24-state arbitrary package-dependence LP: `[61.2319%, 63.3335%]`**.
- **Central (`p_c1=0.50, p_c2=0.50, p_c3=(0.45,0.415,0.135), p_c4=0.40`; exact all-fail weight `6.75%` [`22.50%` 4 fallback-equivalent states]; all-pass factorized weight `1.35%`, `8.3134 pp` gap between `71.7864%` and `63.4731%`):** Locked **`62.5908%`**, Modular **`63.4731%`**, Indep.-Block Hurdle-Cap Product **`69.2236%`** (`+4.1787 pp` vs Honest `L1`, `+1.8810 pp` vs Shipped `L1`); **24-state arbitrary package-dependence LP: `[62.0010%, 65.0638%]`**.
- **Upper (`p_c1=0.65, p_c2=0.65, p_c3=(0.35,0.48,0.17), p_c4=0.55`; all-pass factorized weight `3.9504%`):** Locked **`64.1657%`**, Modular **`65.1636%`**, Indep.-Block Hurdle-Cap Product **`70.3185%`** (`+5.8692 pp` vs Honest `L1`, `+3.5715 pp` vs Shipped `L1`); **24-state arbitrary package-dependence LP: `[64.2575%, 66.6530%]`**.

---

## 5. Verification Commands & Fail-Closed Acceptance Criteria

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio.py --standalone --check --check-portable
PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio.py --standalone --check --check-portable
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio.py --integrated --check --check-portable
PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio.py --integrated --check --check-portable
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio.py --integrated --out "$(mktemp -t iip0058_integrated_XXXXXX.json)"
PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v tests/test_iip0058_armz_ensc_isletsort_v2_portfolio.py
```

### Canonical Anchored Machine-Readable Threshold Record (Synchronized Verbatim with Side Contract)

<!-- GATE37_CANONICAL_THRESHOLDS_BEGIN -->
```json
{
  "schema_version": "gate37_canonical_thresholds_v0.9.0_r14",
  "h1_allo_locked_pct": 88.0,
  "canonical_ascii_id_grammar": "^[A-Za-z0-9][A-Za-z0-9._:-]{0,63}$",
  "canonical_equivalence_normalization": "SEPARATOR_FIRST_STRIP_DOT_UNDERSCORE_COLON_HYPHEN_THEN_DIGIT_RUN_LEADING_ZERO_STRIP_WITH_1TO1_RAW_CONSISTENCY",
  "canonical_ascii_all_assay_record_ids_required": true,
  "gp2": {
    "deployment_scope": "ALLOGENEIC_MCB_INTERMEDIATE_BANKING_ONLY",
    "authority_scope_on_wetlab_pass": "BANK_QUALIFICATION_ONLY",
    "verdict_on_wetlab_pass": "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED",
    "promotion_authorized_on_bank_pass": false,
    "allogeneic_min_input_gp2_pct": 40.0,
    "input_gp2_integer_count_reconciliation_tol_pp": 0.5,
    "autologous_bypass_threshold_gp2_pct": 25.0,
    "max_mature_acinar_cpa1_prss1_ptf1a_pct": 2.0,
    "min_gpi_post_dissociation_mfi_retention_pct": 85.0,
    "min_conditional_macs_recovery_eta_pct": 65.0,
    "min_post_sort_pdx1_nkx61_purity_pct": 85.0,
    "gpi_and_purity_count_reconciliation_tol_pp": 0.1,
    "max_kd_gp2_nM": 5.0,
    "min_selectivity_vs_umod_fold": 100.0,
    "required_tumor_host_strain": "SCID-Beige",
    "min_teratoma_cohort_n": 12,
    "min_teratoma_challenge_dose_cells": 10000000,
    "min_teratoma_followup_weeks": 26.0,
    "per_animal_exposures_required": true,
    "archived_gp2_release_measurements_required": true,
    "canonical_animal_id_dedup_required": true,
    "per_animal_roster_order_insensitive_by_canonical_id": true,
    "archive_completeness_before_absent_field_caller_comparison": true,
    "paired_archive_reconciliation_overlapping_present_only": true,
    "common_study_level_followup_alias_validator_required": true,
    "study_level_teratoma_followup_aliases": [
      "teratoma_followup_weeks",
      "followup_weeks",
      "study_followup_weeks",
      "teratoma_observation_weeks",
      "observation_weeks"
    ],
    "fail_never_pairs_with_hold_only_u95_source": true,
    "five_state_u95_derivation_sources": {
      "verified_matched": "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED",
      "valid_archive_caller_conflict": "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT",
      "internal_archive_conflict_withheld": "WITHHELD_INTERNAL_ARCHIVE_CONFLICT",
      "incomplete_archive_with_independent_fail_withheld": "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL",
      "missing_or_incomplete_archive_hold_only": "UNVERIFIED_AGGREGATE_HOLD_ONLY"
    }
  },
  "itga1": {
    "deployment_scope": "STAGE6_7_COMPONENT_SORT_QUALIFICATION_ONLY",
    "authority_scope_on_wetlab_pass": "COMPONENT_SORT_QUALIFICATION_ONLY",
    "verdict_on_wetlab_pass": "PASS_COMPONENT_SORT_QUALIFICATION",
    "promotion_authorized_on_sort_pass": false,
    "component_sort_qualified_on_wetlab_pass": true,
    "clinical_release_requires_atomic_ledger": true,
    "target_ridge_residues_exact_allowlist": ["K292", "Q295", "D296"],
    "min_live_cell_offtarget_over_target_ec50_ratio": 100.0,
    "min_spr_selectivity_vs_itga2_10_11_each": 100.0,
    "max_kd_itga1_nM": 10.0,
    "max_residual_ligand_ng_per_1e6_cells": 1.0,
    "capture_temperature_C_range": [0.0, 4.0],
    "max_collagen_midas_inhibition_pct": 10.0,
    "min_isx9_collagen_nkx61_retention_pct": 95.0,
    "min_pcamkii_retention_pct": 95.0,
    "max_live_cell_pfak_y397_fold_vs_vehicle": 1.2,
    "max_live_cell_psrc_fold_vs_vehicle": 1.2,
    "max_live_cell_integrin_internalization_pct": 10.0,
    "max_post_sort_tph1_sc_ec_pct": 8.0,
    "mandatory_alpha_cell_respike_pct_range": [25.0, 30.0],
    "oq018_min_low_glucose_1mM_glucagon_fold": 2.0,
    "oq018_min_glucagon_auc_l95_vs_60_30_10": 0.85,
    "min_common_denominator_eta_sort_pct": 55.0,
    "min_entpd3_mature_beta_pct_for_release": 50.0,
    "archived_itga1_release_measurements_required": true
  },
  "ensc": {
    "upstream_dual_failsafe_gate_source": "GATE-34",
    "prohibited_live_role_collision_gate_sources": ["GATE-32", "GATE-33"],
    "current_assay_gate_source": "GATE-37-ENSC",
    "gate5_oq012_live_blueprint_policy": {
      "required_observed_survivors_k": 0,
      "min_effective_clonogenic_trials_n_eff": 299573228,
      "min_spike_in_detection_efficiency_eta": 0.3,
      "max_u95_exact": "1e-8",
      "effective_trials_formula": "effective_clonogenic_trials_n_eff <= floor(tested_cells_n * clonogenic_fraction_f * spike_in_detection_efficiency_eta)",
      "underpowered_acute_screen_disposition": "HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS",
      "incomplete_recovery_disposition": "HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR",
      "nonzero_survivor_disposition": "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"
    },
    "unrounded_max_mcb_plus_wcb_passage": 20.0,
    "unrounded_max_mcb_plus_wcb_pds": 55.0,
    "min_tumor_challenge_dose_cells": 10000000,
    "min_teratoma_cohort_n": 20,
    "min_teratoma_followup_weeks": 26.0,
    "min_stage7_ins_nkx61_beta_pct": 50.0,
    "min_entpd3_mature_beta_pct": 50.0,
    "max_stage7_tph1_sc_ec_pct": 8.0,
    "min_stage7_monohormonal_alpha_pct": 20.0,
    "mutually_exclusive_lineage_sum_max_pct": 100.0,
    "oq018_dynamic_1mM_glucagon_fold_min": 2.0,
    "oq018_glucagon_auc_l95_min": 0.85,
    "stepdown_shutoff_t90_max_min": 3.0,
    "archived_ensc_release_measurements_required": true,
    "archived_ensc_per_animal_teratoma_roster_required": true,
    "archived_ensc_roster_canonical_key": "per_animal_teratoma_outcomes",
    "archived_ensc_accepted_structured_roster_aliases": [
      "per_animal_teratoma_outcomes",
      "per_animal_exposures",
      "teratoma_animal_outcomes"
    ],
    "archived_ensc_reconciled_id_list_only_aliases": [
      "animal_ids",
      "teratoma_animal_ids"
    ],
    "archived_ensc_id_list_only_satisfies_roster_requirement": false,
    "archived_ensc_per_animal_reconciled_tuple_fields": [
      "lot_id",
      "challenge_dose_cells",
      "followup_weeks",
      "teratoma_detected"
    ],
    "archive_completeness_before_absent_field_caller_comparison": true,
    "paired_archive_reconciliation_overlapping_present_only": true,
    "common_study_level_followup_alias_validator_required": true,
    "study_level_teratoma_followup_aliases": [
      "teratoma_followup_weeks",
      "followup_weeks",
      "study_followup_weeks",
      "teratoma_observation_weeks",
      "observation_weeks"
    ],
    "fail_never_pairs_with_hold_only_u95_source": true,
    "five_state_u95_derivation_sources": {
      "verified_matched": "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED",
      "valid_archive_caller_conflict": "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT",
      "internal_archive_conflict_withheld": "WITHHELD_INTERNAL_ARCHIVE_CONFLICT",
      "incomplete_archive_with_independent_fail_withheld": "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL",
      "missing_or_incomplete_archive_hold_only": "UNVERIFIED_AGGREGATE_HOLD_ONLY"
    },
    "registry_version": "ENSC_TERMINAL_REAGENT_REGISTRY_V2"
  },
  "gins": {
    "active_staged_credit_pp": 0.0,
    "vector_copy_number_per_cell": 0.0,
    "process_class": "NON_INTEGRATING_NPM",
    "min_alpha_coagg_monohormonal_gcg_pct": 25.0,
    "alpha_coagg_range_pct": [25.0, 30.0],
    "reaggregation_cluster_diameter_um_range": [50.0, 150.0],
    "min_mouse_durability_days": 180.0,
    "min_nhp_durability_days": 90.0,
    "min_nhp_cohort_n": 3,
    "min_polyclonal_t1d_pbmc_donors_n": 6,
    "min_polyclonal_t1d_pbmc_survival_pct": 80.0,
    "archived_gins_release_measurements_required": true,
    "gins_reconcile_all_roster_aliases_required": true,
    "canonical_ascii_all_assay_record_ids_required": true
  }
}
```
<!-- GATE37_CANONICAL_THRESHOLDS_END -->
