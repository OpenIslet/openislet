# IIP-0085 (`DEC-169` / `GATE-COMP-6x6-OPEN`): Open80 Class-0 Six-Allele, Six-Route Conditional Open Research Frontier & Compatibility Verification

**Contribution:** `IIP-0085` ([GitHub Issue `#85`](https://github.com/OpenIslet/openislet/issues/85))  
**Decision:** `DEC-169` · **Research Protocol:** `GATE-COMP-6x6-OPEN` (`docs/IIP-0085-OPEN80-COMP-6X6-AND-READOUT-GUARDS-PROTOCOL.md`; `0` new numbered Stage-0 topology gates)  
**Verifier & Machine Receipt:** [`scripts/verify_iip0085_open80_class0_six_arm_research_frontier.py`](../scripts/verify_iip0085_open80_class0_six_arm_research_frontier.py) · [`data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json`](../data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json)  
**Epistemic & Governance Locks:** `live_wetlab_credit_pp = +0.00 pp` · `published_open_active_baselines_unchanged = True` (`63.71%` frozen 3-arm core; `69.94%` central / `66.87%` strict 5-arm staged E3) · `published_reference_baselines_unchanged = True` (`54.12%` core / `73.52%` staged) · `active_gy036_gins_credit = HELD_PENDING_GATE_37_GINS` · `fto_clearance_inferred = False` · `release_authorized = False` · Native `chr11p13 CD59` / `IRIS-1`/`IRIS-2` preserved **100% unedited** (`B = 0` base edits; `docs/STAGE-0-EXECUTION-PLAYBOOK.md`).

> **Canonical Class-0 Regimen Definition:** Class 0 denotes zero immunosuppression (neither chronic nor induction/peri-transplant), zero graft-directed pharmacologic drugs, and zero exogenous non-insulin biologics/enzymes. The central model includes background T1D insulin tapering via automated insulin delivery (AID) on days 0–90 (standard clinical pump/CGM baseline; not a clinical recommendation; uncalibrated 90-day / fourth-cell assumptions) paired with all four No-Incremental-AID-Credit sensitivities (`C05a`–`C05d`; all 12 `C05` locks `< 80%`).

---

## 1. Summary & Independent Blind-Review Refinements Incorporated at Fold-In

Following 4 rounds of isolated blind `[OPENISLET-REVIEW-v1]` review (`Partly supported`, `High` confidence, `Submit to OpenIslet? Yes`; manifest SHA-256 `ce74d08dfc23e1fd9d608bcba038e3ba78d77e5eb162efbb089f7aaf98f6e27b`), `IIP-0085` registers a reproducible 13-step computational research bridge from live Track-2 v2 (`WS7 E3`: `66.87%` modular / `64.33%` locked at `phi = 0.50`; `69.94%` central at `phi = 0.25`) to a staged Class-0 six-arm (`D-Open`/`Open-S`, `X-Open`/`Open-C`, `O-Null`/`Open-N`, `O-miR-Open`, `Arm-Z-Open`/`Arm-Z-Open-EP`, and `GY-036(3)`/`GATE-37-GINS`-gated non-PSC `Auto-GINS-Open`; excluding regional fallback `Open-M`) and six-route enzyme-free research scenario, while keeping active published Open baselines and Reference Track baselines strictly unchanged (`+0.00 pp` live wet-lab credit).

All four substantive refinements identified in the Round-4 blind review are explicitly built into the landed verifier, machine receipt, and disclosures:
1. **Log-Residual-Risk Exponent (`0.90`) vs Absolute Uplift Transfer (`93.91%` vs Literal `90%`):** The channel reduction rule multiplies residual risk by `(1 - r)^0.90`, moving `Auto-GINS-Open` `H3` from `75.4855%` (zero transfer) to `87.0334%` vs `D-Open`'s `87.7818%` — transferring **`93.91%`** of `Lead`'s absolute uplift (`93.56%` on `A20Absent`, `94.18%` on `MaxResilience`). Transferring literally `90%` of the absolute uplift yields `86.5521%` `H3` and a still-clearing **`80.1071%`** (`Lead`), `80.0057%` (`A20Absent`), and `80.1101%` (`MaxResilience`) six-home lock (Stage 3).
2. **Authoritative Stage-Home Map & Conflict Rejection:** Executable home assignments are derived strictly from `authoritative_stage_home_map` (`T5–W4`: `4A-OpenV3`, `W5`: `R5-VascBed-Open`, `W6`: `4B-iEOG-Open`), with historical `initial_t5_home_default = "4A-OpenV3"` explicitly typed and conflicting literal `W6` `"4A-OpenV3"` declarations rejected fail-closed. Applying literal `4A-OpenV3` at `W6` gives **`79.7264%` / `79.6266%` / `79.7298%`** (all `< 80%`, Stage 5).
3. **Flexible-Routing `WM-PW` (`80.42%`) vs Independent Six-Home Lock (`80.12%`) & Feasible Pairwise Six-Home Counterexamples (`79.31%`):** The `80.4219%` (`Lead`) / `80.3452%` (`A20Absent`) / `80.4280%` (`MaxResilience`) exact pairwise-constrained optima guarantee **flexible routing (`6x6`) only**. Splitting each full-graph optimal witness proportionally across nonempty route masks preserves all six bivariate hurdle projections with zero pair residue while scoring the assigned six-home diagonal map at **`79.3129%` (`Lead`) / `79.2183%` (`A20Absent`) / `79.3210%` (`MaxResilience`)** (Stage 7). Thus `80.1209%` is strictly an **independent-hurdle** six-home pairing figure, not a pairwise-constrained six-home guarantee.
4. **Honest Exact-Rational vs Floating-Point Verifier Scope, Fixed 5-Deletion Witnesses, `GY-043` Live-80% H2 Sensitivity & Citation Precision:**
   - Stage 8 independently constructs and verifies the exact zero-residue fixed 5-deletion Arm-6-to-Home-6 witnesses (**`79.997910%` / `79.925850%` / `79.998551%`** `< 4/5`) via a nonnegative `1/3125` swap between non-`4B` and `4B`-active groups.
   - Stage 5 verifies the `GY-043` / `GATE-52` sensitivity holding ONLY `Open-N` (`O-Null`) and `Arm-Z-Open` `H2` marginals at their live `80%` (while keeping all revised shared ceilings and coupling intact), dropping every six-home lock below `80%` (**`79.9506%` / `79.8322%` / `79.9649%`**).
   - Verifier scope explicitly separates exact `fractions.Fraction` proofs (H4 laws, central & Regime-2 primal-dual `WM-PW`, 6-home pairwise counterexamples, fixed 5-deletion witnesses, 18 comparators, `82,215/82,215` protected-home fixed `k <= 4` graphs + 24 rectangle covers, 5-route non-necessity, literal-`4A` `W6`, 18 outages) from floating-point reconstructions (`<= 1e-4 pp` tolerance on the 13-step bridge, sensitivities, and 39-stress independent metrics; SHA-256 digests link the full 39-stress primal-dual and 3.39M-inequality adaptive certificate archives).
   - Citation corrections: `PVPON/TA` conformal encapsulation cites `Polishevska et al. 2023 PMID:37111623` (never `Sahoo et al. 2017 PMID:28815695`, which is a mouse erythrocyte CD59 glycation study); `PMID:42660457` is characterized accurately as an islet adenosine signaling and insulin secretion study (not a macrophage endpoint); and Sernova's patent application (`US 2026/0061009 A1`) distinguishes `Sernova Corp` (original assignee) from `Sernova Biotherapeutics Inc` (listed current-assignee field).

---

## 2. Exact 13-Step Bridge (`WS7 E3 66.87%` -> `T5b 78.65%` -> `V4_Lead 81.40%`)

Both oxygen ceilings remain frozen throughout (`c4_u_base = 0.950`, `c4_u_nonO2 = 0.960`) with irreducible floors held at `delta = 0.0`. Restoring `c3_u` alone to the live WS7 ceiling (`0.942`) drops `V4_Lead_A20_CLU` to **`79.7947%` modular / `78.5441%` six-home lock** even with `Auto-GINS-Open` included.

| Step | Step ID | Arms / Routes | `c1_u` | `c2_u` | `c3_u` | Shared Cap Product | `phi=0.50` Mod | `phi=0.50` Lock | `phi=0.50` `WM-PW` |
|---:|:---|:---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | `WS7_Live_E3_Track2_v2` | 5 / 4 | `0.930000` | `0.950000` | `0.942000` | `79.8967%` | `66.8688%` | `64.3318%` | — |
| 1 | `T0_Live_E3_Baseline` | 5 / 4 | `0.930000` | `0.950000` | `0.942000` | `79.8967%` | `66.6621%` | `64.1385%` | `64.3856%` |
| 2 | `T1_NearTerm_FrozenCeilings_Class0` | 5 / 4 | `0.930000` | `0.950000` | `0.942000` | `79.8967%` | `70.8754%` | `68.8052%` | `69.2056%` |
| 3 | `T2_Class0_5Arm_StrictZeroChAB_Fixed960` | 5 / 4 | `0.951029` | `0.966278` | `0.951497` | `83.9411%` | `76.1883%` | `74.3885%` | `75.1564%` |
| 4 | `T2b_Class0_5Arm_EndoCCL22_Fixed960` | 5 / 4 | `0.951029` | `0.966278` | `0.957596` | `84.4792%` | `76.7846%` | `75.0942%` | `75.7795%` |
| 5 | `T5_Class0_6Arm_AutoGINS_StrictZeroChAB_Nested` | 6 / 4 | `0.964840` | `0.966278` | `0.951497` | `85.1601%` | `78.0379%` | `76.5175%` | `76.6961%` |
| 6 | `T5b_Class0_6Arm_AutoGINS_EndoCCL22_Nested` | 6 / 4 | `0.964840` | `0.966278` | `0.957596` | `85.7060%` | `78.6515%` | `77.2646%` | `77.3902%` |
| 7 | `W1_Plus_P3_AID_Days0_90` | 6 / 4 | `0.969329` | `0.966278` | `0.957596` | `86.1047%` | `79.0174%` | `77.6241%` | `77.7912%` |
| 8 | `W2_Plus_P3_IAPP_KO` | 6 / 4 | `0.972995` | `0.966278` | `0.957596` | `86.4303%` | `79.3162%` | `77.9176%` | `78.1188%` |
| 9 | `W3_Plus_P1_CLU_TFPI_Brush_NoCD59` | 6 / 4 | `0.972995` | `0.969330` | `0.959500` | `86.8757%` | `79.7409%` | `78.3474%` | `78.5807%` |
| 10 | `W4_Plus_P2_A20_PROS1_CXCL_DDIT3` | 6 / 4 | `0.972995` | `0.969330` | `0.960910` | `87.0034%` | `80.7649%` | `79.4862%` | `79.7359%` |
| 11 | `W5_Plus_P4_Passive_PFC_R5` | 6 / 5 | `0.972995` | `0.969330` | `0.960910` | `87.0034%` | `80.8943%` | `79.5877%` | `79.8765%` |
| 12 | `W6_Plus_P4_Active_4B_iEOG_s3` (`V4_Lead`) | 6 / 6 | `0.972995` | `0.969330` | `0.960910` | `87.0034%` | `81.3966%` | `80.1209%` | `80.4219%` |

---

## 3. Eligibility-Aware Comparison & Key Sensitivity Boundaries (`phi = 0.50`)

| Scenario / Sensitivity (`H4_2_2Act_4P2A_s3`, `phi = 0.50`) | `V4_Lead_A20_CLU` | `V4_A20Absent_Complement` | `V4_MaxResilience_A20_MANF` |
| :--- | ---: | ---: | ---: |
| **Conditional 6-Arm Research (`0.90` exp = `93.9%` uplift; `phi=0.25` mod)** | `81.3966%` (`82.91%`) | `81.3284%` (`83.04%`) | `81.3944%` (`82.82%`) |
| **Independent 6-Home Lock (`[R4, R3P, R2, R5, 4A, 4B]`)** | `80.1209%` | `80.0174%` | `80.1255%` |
| **Exact Flexible-Routing Pairwise Optimum (`6x6` `WM-PW`)** | `80.4219%` | `80.3452%` | `80.4280%` |
| **Feasible Pairwise-Constrained 6-Home Counterexample (0 pair residue)** | `79.3129%` (`< 80%`) | `79.2183%` (`< 80%`) | `79.3210%` (`< 80%`) |
| **Literal `90%` Absolute `D-Open` H3 Uplift (6-Home Lock)** | `80.1071%` | `80.0057%` | `80.1101%` |
| **`GINS` Withheld under `GY-036(3)` (5-Arm Mod / 5-Home Lock)** | `79.5120%` / `77.6264%` | `79.4283%` / `77.5036%` | `79.5024%` / `77.6160%` |
| **`GINS` Zero Borrowed `H3` (`h3_6=0`: Mod / 6-Home Lock / `WM-PW`)** | `81.1465%` / `79.7899%` / `80.1098%` | `81.0960%` / `79.7099%` / `80.0683%` | `81.1339%` / `79.7800%` / `80.0874%` |
| **Holding `Open-N` & `Arm-Z` `H2` at Live `80%` (`GY-043` / `GATE-52` Lock)** | `79.9506%` (`< 80%`) | `79.8322%` (`< 80%`) | `79.9649%` (`< 80%`) |
| **Live `O-miR` `R2` 4-Route / `T5b` `R3P` 4-Route / Literal `4A` `W6` Lock** | `79.5683%` / `79.6119%` / `79.7264%` | `79.4657%` / `79.5105%` / `79.6266%` | `79.5739%` / `79.6176%` / `79.7298%` |
| **5-Route Fixed Non-Necessity Example (`[R4, 4A, 4A, R3P, R2, 4B]`)** | `80.1828%` | `80.0827%` | `80.1857%` |
| **Pre-Clearance `R4` Holds (`k=4` & `k=5`, Downward-Rounded `WM-PW` LB)** | `>= 80.3488%` | `>= 80.2721%` | `>= 80.3550%` |
| **Protected-Home Fixed `k <= 4` Floor (`27,405` graphs) / `k = 5` Witness** | `>= 80.0122%` / `79.9979%` | `>= 80.0226%` / `79.9259%` | `>= 80.0166%` / `79.9986%` |
| **Isolated 5% `4B-iEOG-Open` Outage (Exact 6-Home Lock)** | `79.9961421%` (`< 4/5`) | `79.8916720%` (`< 4/5`) | `79.9999945%` (`< 4/5`) |
| **39 Combined Stresses (2/39 3-Way, 37/39 6-Home Miss, 12/12 `C05` Miss)** | Lock floor `78.94%` | Lock floor `78.44%` | Lock floor `79.06%` |

---

## 4. Primary Evidence Base, Graveyard Boundaries & Legal Docket (`GATE-46-FTO-LEGAL`)

- **Biological evidence & scope boundaries:** `Zammit et al. 2019 PMID:31581152` (A20 alone ~45% permanent mouse allograft survival; `>80%` required rapamycin; `n=3` human GSIS preparations), `PMID:33316848` (porcine A20 study showing improved mouse glucose tolerance, consistent with bounded `GY-026` caution), `Sintov et al. 2022 PMID:36055241` (`CXCL10` KO in SC-islets), `Turan et al. 2023 PMID:36863480` and `PMID:41842939` (`THBD` preserves GSIS; durable `8/11` survival required CD47 co-display), `Golec et al. 2022 PMID:35666870` (intracellular `CD59` `IRIS-1`/`IRIS-2` required for insulin exocytosis; `Sahoo et al. 2017 PMID:28815695` is a mouse erythrocyte study and does not apply to human islet secretion), `Westwell-Roper et al. 2015 PMID:25491100`, `Westermark et al. 2012 PMID:22193043` (`3/4` selected autopsy cases), `Van Hulle et al. 2021 PMID:33206461` (`5–12%` aggregate fraction), `Carlsson et al. 2018 PMID:29288549`, `Carlsson et al. 2025 PMID:40757665` (`n=1` clinical case; 14-month follow-up letter `PMID:42430558`), `PMID:41595986` (cultured human macroencapsulation delay), `Van Hulle et al. 2022 PMID:34735732` (`4/7` omental recipients with low measured function), `Krishnan et al. 2023 PMID:37738292`, `Fraker et al. 2012 PMID:22652356`, `Chetboun et al. 2023 PMID:37105208`, `Hassaan et al. 2026 PMID:42053924`, `Polishevska et al. 2023 PMID:37111623` (`PVPON/TA` delayed rejection; zero core credit), `PMID:42660457` (islet adenosine signaling and insulin secretion; `ENTPD1`/`NT5E` excluded under `GY-017`), `PMID:36289205`, `Li et al. 2006 PMID:16731821`, and `Plecitá-Hlavatá et al. 2020 PMID:32245800` (intracellular `CAT` excluded).
- **Legal counsel docket (`GATE-46-FTO-LEGAL`, `fto_clearance_inferred = False`):** Executed Kyoto/CiRA licence required on `X-Open` (`Open-C`); written patent counsel review required across Giner (`US 12,070,383 B2`, `EP 3,049,020 B1`, `US 10,231,817 B2`, `US 11,773,496 B2`), MIT and The Children's Medical Center Corporation (`US 12,766,298 B2`), Harvard (`US 2025/0109386 A1`), Garvan (`WO 2020/168392 A1`), UC Regents & US Dept. of Veterans Affairs (`US 11,951,136 B2`), Columbia (`US 10,487,314 B2`), MANF (`US 9,891,231 B2`, `US 10,845,371 B2`, `EP 2,820,424 B1`), University of Alberta (`US 10,434,122 B2`), Sernova (`US 2026/0061009 A1`, original assignee `Sernova Corp`, listed current-assignee field `Sernova Biotherapeutics Inc`), and CRISPR-RNP freedom-to-operate.
