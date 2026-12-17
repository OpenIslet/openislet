# `GATE-COMP-6x6-OPEN` (`IIP-0085` / `DEC-169`): Open80 Six-Route Cross-Compatibility, `DDIT3-/-` & `IAPP-/-` Readout Guards, and `GY-036`/`GY-043` Credit Locks

**Status:** `OPEN` (`live_wetlab_credit_pp = +0.00 pp`, `release_authorized = False`, `fto_clearance_inferred = False`; `0` new numbered Stage-0 topology gates — preserves the frozen `27`-gate / `324`-pair master topology under `DEC-150`/`DEC-161`/`DEC-166`)  
**Scope:** Conditional Track-2 Class-0 six-arm / six-route research scenario (`D-Open`/`Open-S`, `X-Open`/`Open-C`, `O-Null`/`Open-N`, `O-miR-Open`, `Arm-Z-Open-EP`, and `GY-036(3)`-held `Auto-GINS-Open`; Reference Track designs untouched).  
**Verifier:** [`scripts/verify_iip0085_open80_class0_six_arm_research_frontier.py`](../scripts/verify_iip0085_open80_class0_six_arm_research_frontier.py) · **Specification:** [`docs/IIP-0085-OPEN80-CLASS0-SIX-ARM-RESEARCH-FRONTIER.md`](IIP-0085-OPEN80-CLASS0-SIX-ARM-RESEARCH-FRONTIER.md)

---

## 1. Mandatory Pre-Lab Research Sub-Guards (`COMP-01` through `COMP-06`)

1. **`COMP-01` — `DDIT3-/-` Stage-0 Playbook Readout-4 Replacement Panel (`UNASSESSABLE_ON_DDIT3_KO_ARMS`):**
   - `docs/STAGE-0-EXECUTION-PLAYBOOK.md` Readout 4 defines ER-stress clearance using `DDIT3/CHOP` induction `< 2x` baseline. On any `DDIT3-/-` arm, a missing `DDIT3/CHOP` signal or zero baseline is **unevaluable** and MUST NEVER be scored as a pass.
   - Before advancing any `DDIT3-/-` arm past Stage 0, labs must (a) ingest `DDIT3` (`chr12q13.3`) into local `data/omics/target_prior_table.json` and (b) clear a validated replacement ER-stress and apoptosis panel comprising spliced-to-unspliced `XBP1` (`sXBP1/uXBP1`) ratio, `HSPA5` (`BiP`), `ATF4` / cleaved `ATF6`, and cleaved Caspase-3 / viable endocrine retention alongside all other Readout 4 requirements.
2. **`COMP-02` — `IAPP-/-` `proIAPP/total-IAPP` Unassessable (`0/0`) Assay Guard:**
   - On any `IAPP-/-` arm, `proIAPP/total-IAPP` is structurally `0/0` (`UNASSESSABLE_ON_IAPP_KO_ARMS`) and must never be reported as `0%` pass. Retain `proIAPP/total-IAPP` strictly on intact-`IAPP` comparators (`Westwell-Roper et al. 2015 PMID:25491100`; `Westermark et al. 2012 PMID:22193043`; `Van Hulle et al. 2021 PMID:33206461`).
3. **`COMP-03` — Preserved Native `chr11p13 CD59` (`IRIS-1`/`IRIS-2`, `B = 0`):**
   - Native intracellular `CD59` (`Golec et al. 2022 PMID:35666870`) remains 100% unedited (`0` base edits). Complement/IBMIR hypotheses deploy safe-harbor `CLU`, `GPI-TFPI-beta`, or `THBD_M406L`/`PROCR`/`PROS1` only (`Turan et al. 2023 PMID:36863480`; `PMID:41842939`).
4. **`COMP-04` — `GATE-COMP-6x6-OPEN` Physical Cross-Route Compatibility Qualification:**
   - The 80.42% Lead WM-PW lower bound requires both physically compatible full 6×6 routing and whole-mask product pairs. Every pair of complete hurdle masks must be independent. Restricted routing gives separate bounds (`>= 80.3488%` under pre-clearance `R4` holds; protected-home fixed `k <= 4` passes across all `27,405` graphs/design, while fixed `k = 5` fails at `79.9979%` and feasible pairwise-constrained 6-home distributions reach `79.3129%`). Physical compatibility across `R4-Open`, `R3P-Open`, `R2-Open`, `R5-VascBed-Open` (`GY-028`), `4A-OpenV3`, and concept-stage `4B-iEOG-Open` (`GY-027` / `G47`, H2 venting, hypobaric pressure, `PFC`-silicone `phi <= 0.28`, thermal limits) must be verified before retiring `GATE-COMP-6x6-OPEN`.
5. **`COMP-05` — `GY-036(3)` / `GATE-37-GINS` & `GY-043` / `GATE-52` Credit Locks:**
   - Active credit for `Auto-GINS-Open` remains strictly `0.00 pp` pending `GATE-37-GINS` (lot-bound non-integrating proof, durability, polyclonal testing, and 25–30% monohormonal alpha-cell rescue; distinct from `2.2 +/- 1.3%` total glucagon-positive cells).
   - `Open-N` (`O-Null`) and `Arm-Z-Open` innate `H2` upgrades above `80%` remain gated by `GATE-52` / `GY-043` (holding ONLY those two `H2` marginals at `80%` drops every six-home lock to `79.83%–79.96%`).
   - `GATE-49` CRISPR-free departure (Stage-0 RNP off-target/translocation check), `GATE-48` / `GY-042` / `GY-044` dual-switch correlation, `GY-026` human SC-islet basal IVGTT/GSIS under inducible `p2xNFkB-A20` (`Zammit et al. 2019 PMID:31581152`), and deferred `O-miR-Open` / `Arm-Z-Open-EP` donors remain `OPEN`.
6. **`COMP-06` — `GATE-46-FTO-LEGAL` Written Counsel & Licences:**
   - Executed Kyoto/CiRA licence on `Open-C` (`X-Open`) and written patent-counsel clearance across all 14 docketed publications remain mandatory before any commercial advancement.
