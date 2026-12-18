# IIP-0087 (DEC-171): Establish `Primary Open Pathway` (Zero Lifelong Anti-Rejection Drugs — `92.68%` Staged Computational Frontier) & Planned-Withdrawal Operational Rules

**Contribution:** `IIP-0087` ([GitHub Issue #87](https://github.com/OpenIslet/openislet/issues/87))  
**Decision:** `DEC-171` · **Date:** `2026-12-18` · **Wet-Lab Evidence Credit:** `+0.00 pp`  
**Verifier & Receipt:** `scripts/verify_iip0086_0087_open_track_two_pathway_frontier.py` · `data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json`

## 1. Strategic Architecture & Two-Pathway Open Track

OpenIslet's mission is for people with type 1 diabetes to live without insulin injections or pumps, without severe low blood sugar, and **without lifelong anti-rejection drugs**. `IIP-0087` organizes **Open designs** into two transparent pathways alongside **Reference designs** (`Design A, B, C, D, X, Y, Z`):

1. **`Primary Open Pathway` (`IIP-0087`).** The staged computational estimate is **92.68%** for five designs including held Open-G, or **92.37%** for four designs without Open-G. Both cases assume a short course of anti-rejection (immune-calming) drugs around the time of transplant, followed by planned complete withdrawal — no lifelong anti-rejection drugs. The five-design estimate is 92.6805% without academic backups or 92.6817% with the floor adjustment. Optional academic-backup estimates (95.25% and 94.54% with restored floors) remain separate.
2. **`Zero-Drug Foundation` (`IIP-0086`):** Strict Class 0 pathway using zero systemic anti-rejection drugs at all (`78.52%` unchanged `IIP-0085` 4-design projection / `77.93%` on 9 non-`R5` pairings; `82.20%`–`84.22%` staged 4-design sensitivity), displayed transparently alongside the unchanged historical 6-design `IIP-0085` baseline (`82.91%` central / `80.98%` without held `Open-G`).

**Which designs count?** The four common options are Open-S, Open-N, Open-R and provisional null Z (`Arm-Z-Open`), distinct from intact Open-Z (`Arm-Z-Open-EP`). Only the five-design Primary estimate also counts Open-G (`Auto-GINS-Open`), which remains on hold. Both Primary cases exclude Reference Design C (formerly Open-C), regional fallback Open-M and academic backups.

**What changes without Open-G?** Holding all other Primary assumptions fixed gives 92.3706% without Open-G. Including Open-G adds 0.31 percentage points after rounding. The four-design Zero-Drug Foundation uses different assumptions. Comparing it with the Primary estimate cannot isolate the effect of medication.

The verifier checks membership and rounding for the two reported Primary estimates. It recalculates the unchanged `IIP-0085` projections, including 78.52%. It does not independently reproduce the Primary calculations.

All figures are uncalibrated pre-lab computational engineering judgements assuming prospective Stage-0 safety, efficacy, and withdrawal checks pass (`+0.00 pp` wet-lab evidence credit; clinical durable-withdrawal success probability remains unestimated).

## 2. Mandatory Planned-Withdrawal Operational Rule (Anti-Relabeling & Anti-Survivor-Bias)

To prevent retrospective relabeling of chronic immunosuppression or complication-driven discontinuation as planned finite withdrawal, every study or protocol evaluated under `Primary Open Pathway` must enforce six binding rules:

1. **Entry-fixed intent:** Intended finite exposure schedule and planned cessation window are fixed prospectively at protocol entry.
2. **Prospective seven-field logging:** Record actual start/stop dates, supportive or unrelated systemic immune agents, repeated courses, rescue therapy, conversion to chronic maintenance, and stop reasons for every participant.
3. **Strict confirmed-cessation clock:** Count continuous time off systemic immune treatment strictly from a confirmed cessation date until any re-exposure (an attempted taper is not a confirmed cessation date).
4. **`UNASCERTAINED` classification:** Missing cessation dates or incomplete post-cessation follow-up are classified as `UNASCERTAINED` (never counted as off-drug success or silent exclusion).
5. **Full assigned denominator:** Report early graft failures, deaths, adverse events, and incomplete observation across the entire assigned cohort.
6. **Strict separation of unplanned stops:** Complication-prompted discontinuation is tracked separately from planned finite withdrawal. Specifically, **Wisel et al. (2023; `PMID:37359825`, `10.3389/ti.2023.11367`, Fig. 3B)** — where participant `EFA-4` stopped maintenance immunosuppression at month 56 after PTLD diagnosis and received 8 cycles of rituximab — is logged as a separately labeled complication-driven exception, not a planned finite pathway.

A low-cost **9-case blinded duplicate-extraction pilot** (`Wisel`, `Mineo`, `Huurman`, `UP421` plus 5 synthetic mock edge cases covering missing stop dates, rescue therapy, repeat courses, and maintenance conversion) is preregistered prior to any quantitative clinical meta-calibration.

## 3. Clinical, Regulatory & Endpoint Boundaries

- **Endpoint comparability:** The six-criterion durable-withdrawal target is defined as a **separate six-criterion research endpoint with a higher time-in-range threshold and different exposure rules** (not directly comparable to Vertex VX-880 / FORWARD under chronic immunosuppression); all eight endpoint operational locks remain open and the joint participant-level rate remains unestimated.
- **Regulatory vs. project authority:** Inter-product ATG differences (`Thymoglobuline SmPC §4.4`, `medicines.org.uk/emc/product/6238/smpc`) are distinct from the project substitution hold (`GATE-50-MELD-ATG-CONSENT`); `Kineret` labeling (`US FDA §§5.2 & 7`) advises against concurrent TNF blockade and does not define OpenIslet endpoints; `GATE-30` and `Stage 5A` boundaries remain intact.
- **Clinical precision:** Observed harms are kept distinct from causal attribution (including the two deaths reported in FORWARD `NCT04786262`); induction followed by maintenance is clearly distinguished from finite induction with planned withdrawal; clinical registry and publication clocks are kept distinct; `BANDIT` timing/uncertainty, single active exposure day vs. masked follow-up, and short vs. prolonged murine comparisons are preserved accurately; `WS7` `+0.0555 pp` remains scoped to its central 5-design setting; `GY-040`, `GY-041`, `GY-043`, and `COMP-01`–`COMP-06` exclusions remain strictly enforced.
