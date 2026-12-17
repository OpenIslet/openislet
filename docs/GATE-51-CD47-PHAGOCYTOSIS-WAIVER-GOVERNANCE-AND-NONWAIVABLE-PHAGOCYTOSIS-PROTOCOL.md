# GATE-51: Resting CD47 Soft-Cliff Waiver Governance & Non-Waivable Macrophage Phagocytosis Protocol (`IIP-0077` / `DEC-159`)

- **Gate ID:** `GATE-51` (`IIP-0077` · `DEC-159` · Community GitHub Issue `#77`, credit: `giufra` / `@frafra013`)
- **Governance Mode:** **Release-Authorizing Dual-Evaluator Companion Gate** (`Zero-LIMS-Touch`, modeled on `GY-030` / `GATE-0V` `scripts/evaluate_gate0v_composite_release.py` and `GATE-44` / `GATE-45`)
- **Authority Scope:** `COUPLED_WETLAB_CONTRACT_AND_GATE51_RELEASE` (**non-authorizing default [`DEC-167`]:** default `evidence_tier` in `evaluate_gate51_cd47_phagocytosis_waiver()` and CLI `--evidence-tier` is non-authorizing `UNVERIFIED_UNAUTHENTICATED` / `SYNTHETIC_SELF_TEST`, never defaulting an unverified development fixture to `AUTHENTICATED_ARCHIVED_WETLAB`; emitting `AUTHENTICATED_ARCHIVED_WETLAB` / `release_authorizing = True` requires explicit external archive-provenance attestation even on no-waiver lots, and distinguishes standalone `component_qualification_passed` from whole-lot clinical release authority per `DEC-166`; `SYNTHETIC_SELF_TEST` always keeps `release_authorizing = False`)
- **Frozen Contract Pin:** `scripts/wetlab_contract.py` preserved `0`-byte untouched at SHA-256 `6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2`
- **Live Odds Impact:** **`+0.00 pp`** (all Track-1 staged, Track-2 Open, and Core 3-design `54.12%` / `50.78%` computational odds remain strictly invariant)
- **Executable Artifacts:**
  - Side contract: [`data/protocols/iip0077_cd47_phagocytosis_waiver_governance_side_contract_v0.9.1.json`](../data/protocols/iip0077_cd47_phagocytosis_waiver_governance_side_contract_v0.9.1.json)
  - Verifier: [`scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py`](../scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py)
  - Verification receipt: [`data/extracted/iip0077_cd47_phagocytosis_waiver_governance_verification_v0.9.1.json`](../data/extracted/iip0077_cd47_phagocytosis_waiver_governance_verification_v0.9.1.json)
  - CI regression suite: [`tests/test_iip0077_cd47_phagocytosis_waiver_governance.py`](../tests/test_iip0077_cd47_phagocytosis_waiver_governance.py)

---

## 1. Defect Closed (`IIP-0077` Live Reproduction)

In frozen `scripts/wetlab_contract.py` (`L4422–L4491`, `DEC-061`), lots failing the resting CD47 / macrophage phagocytosis soft cliff (`50,000 <= obs_cd47_hour0_molecules lower95 < 200,000` OR `5.0 < obs_phagocytosis_index_pct <= 10.0`) without `dxs_joint_retention_verified` are held (`HOLD_PLAYBOOK_CD47_200K_OR_PHAGO_5PCT_OR_HYPOXIC_RETENTION_CLIFF_FAILED`), but setting a single bare submitter-supplied boolean `cd47_playbook_200k_and_5pct_phago_waiver_approved = True` cleared all three downstream holds (`locus1_construct`, `lot_maturation_status`, and `has_explicit_dec047_tumour_and_retention_obs`) with:
1. **Zero governance:** no independent QP approver, no anti-self-approval check, no allowlisted reason code, no `GY-018` batch identity scope, no external ledger custody, and no normative Playbook definition despite the `"playbook"` name;
2. **Direct functional Test-3 bypass & perverse reporting asymmetry:** because `mandatory_hypoxic_or_p10_retention_cliff_failed` contains no phagocytosis term and `L4107`'s upper95 guard only fires when mean `<= 5.0%`, a lot reporting `obs_phagocytosis_index_pct = 10.0%` (`se = 0.05%`, `2×` the `5%` threshold) jumped directly from `HOLD_FAILED_OR_INCOMPLETE_GATE` to `READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE` on the bare boolean alone, whereas a borderline lot reporting `4.8% ± 0.5%` (`upper95 = 5.78%`) stayed hard-held.

---

## 2. Normative `GATE-51` Release Rules

No Stage-0 lot evaluated through `scripts/wetlab_contract.py` may be released unless **both** frozen `scripts/wetlab_contract.py` returns a complete-Stage-0 ready tier (`READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE` or `READY_WITH_RETAINED_PRIOR_S9_INVESTIGATION_HISTORY`, with zero `HOLD_` components) **and** `GATE-51` passes. Whenever `obs_stage0_independent_lot_replicates_n` (`>= 6`, integer) is supplied, `GATE-51` mirrors frozen `wetlab_contract.py:3534–3542` exactly by using the one-sided 95% Student-$t$ multiplier $t_{0.95, n-1}$ instead of the default $z_{0.95} = 1.644854$ across all primary and hypoxic confidence bounds.

### 2.1 Macrophage Phagocytosis Is Strictly Non-Waivable
This gate checks aggregate values. Equality at 5.0% is within each aggregate limit. The full Readout 3A claim uses a strict `< 5.0%` criterion in each SIRPA stratum and remains held pending contract-owner approval of a separate evidence schema and verification. An aggregate result cannot certify that claim.

- `obs_phagocytosis_index_pct` MUST be explicitly present with finite non-negative `obs_phagocytosis_index_se <= 2.5%`, point estimate **`<= 5.0%`**, and one-sided 95% upper bound (`mean + crit_95_mult * SE`) **`<= 5.0%`**.
- `obs_complement_c3b_opsonized_phagocytosis_pct` MUST similarly satisfy `SE <= 2.5%`, point estimate **`<= 5.0%`**, and one-sided 95% upper bound **`<= 5.0%`**.
- Neither endpoint can be waived under any flag (`HOLD_DEC159_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT` / `HOLD_DEC159_C3B_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT`), eliminating both the `10.0%` bypass and the `L4107` perverse reporting asymmetry.

### 2.2 Governed Resting Hour-0 CD47 Soft-Cliff Waiver (`50,000 <= lower95 < 200,000` molecules/cell)
The intentional `DEC-061` resting Hour-0 CD47 soft cliff is preserved **strictly for resting Hour-0 CD47 density** (when `not dxs_joint_retention_verified` and `cd47_playbook_200k_and_5pct_phago_waiver_approved is True`), and is **refused (`HOLD_DEC159_*`)** unless ALL of the following hold conjunctively:
1. **Immutable `GY-018` 4-Part Lot Identity Binding:** non-empty unpadded alphanumeric identifiers `product_variant_id`, `mcb_clone_id`, `batch_id`, and `current_lot_id` (no `::` delimiter injection) matching `cd47_waiver_bound_scope_key == "{product_variant_id}::{mcb_clone_id}::{batch_id}::{current_lot_id}"`.
2. **Independent QP Approver & Explicit Non-Empty Submitter:** `submitter_id` (`>= 3` normalized alphanumeric chars, mandatory — closing `wetlab_contract.py:3758`'s empty-submitter gap) and `cd47_waiver_independent_qp_approver_id` (`>= 3` normalized chars) MUST differ after casefold + non-alphanumeric normalization (`HOLD_DEC159_SELF_APPROVAL_OR_COLLIDING_IDENTITY_FORBIDDEN`).
3. **Allowlisted Reason Code (No Free Text):** `cd47_waiver_reason_code` MUST belong to:
   - `HOUR0_POST_THAW_RECOVERY_KINETICS_VERIFIED_AT_72H`
   - `CALIBRATED_ANTIBODY_LOT_SHIFT_CONFIRMED_BY_QIFIKIT_BEADS`
   - `ISLET_CLUSTER_SURFACE_ACCESSIBILITY_DISSOCIATION_ARTIFACT_VERIFIED`
   - `DONOR_SPECIFIC_B2M_BASAL_EXPRESSION_OFFSET_COMPENSATED_UNDER_HYPOXIA`
4. **External Trusted QA Waiver Ledger (Single-Use per Batch Identity & Full Measurement Custody Binding):** clinical release (`evidence_tier` in `AUTHENTICATED_ARCHIVED_WETLAB` / `ARCHIVE_AUTH_VERIFIED`) MUST supply an external `--trusted-waiver-ledger` with a mandatory non-empty `authorized_qp_approver_ids` roster, strict `consumed_waiver_batch_bindings` dict, zero malformed entries, strict boolean `revoked is False`, and normalized `cd47_waiver_approval_id` (`>= 6` normalized chars) uniqueness/single-use checks. The cryptographic `waiver_record_sha256` binds ALL primary lot measurements (resting CD47, primary & C3b phagocytosis, `CC2C6/B6H12`, replicate count, all `7` mandatory hypoxic/p10 endpoints + SEs), the full canonical `observation_sha256`, and all governance/companion records so zero post-QP measurement tampering is possible.
5. **Mandatory Quantitative Evidentiary Backstops:**
   - All `7` `DEC-061` mandatory post-stress/hypoxic/single-cell `p10`, `72 h` retention, five-transgene joint coverage (`>= 0.90`, max `1.0`), and `f_ISR` (`>= 0.50`, max `2.0` matching `STAGE0_DECISION_TREE_ENDPOINT_SPECS`) endpoints explicitly present with explicit SE and passing on **both** point estimate and one-sided 95% lower bound;
   - **Independent repeat primary human macrophage phagocytosis assay** (`cd47_waiver_repeat_phagocytosis_assay`): `macrophage_species == "PRIMARY_HUMAN_MACROPHAGE"`, distinct `assay_run_id != primary_phagocytosis_assay_run_id`, `>= 3` distinct human macrophage `donor_ids`, non-zero inter-donor variance whenever mean `> 0%` (enforced via explicit constant-vector equality and tolerance guard `all(x == vals[0]) or sd_v <= 1e-12` so binary float rounding on identical decimal triplets like `[1.4, 1.4, 1.4]` cannot bypass the zero-variance check), every donor `<= 5.0%`, mean `<= 5.0%`, and exact Student-$t$ one-sided 95% upper bound `<= 5.0%`;
   - **Paired functional conformation, SIRPα & `IIP-0047` TSP-1 screen** (`cd47_waiver_functional_screen`, minimum explicit `SE >= 1e-6`): `obs_cd47_cc2c6_over_b6h12_ratio` `lower95 >= 0.90` (max `2.0`), `sirpa_fc_binding_mfi_ratio` `lower95 >= 0.85`, `tsp1_gsis_si_retention_ratio` `lower95 >= 0.85`, and `tsp1_hypoxic_viability_retention_ratio` `lower95 >= 0.85`.
6. **Zero Boilerplate Waiver Drift:** Setting `cd47_playbook_200k_and_5pct_phago_waiver_approved = True` outside the resting CD47 soft cliff or under a verified DX-S retention path (`S3_Locus1_Constitutive_Split_Fallback_DX_S == "PROMOTE_ISLET1_A4_DXS_ARM1C_L4CD47"`) fails closed (`HOLD_DEC159_SPURIOUS_WAIVER_FLAG_*`).

### 2.3 Master Stage-0 Topology & Wave-6+ Product-ID Bridge Policy
`GATE-51` is registered as a required base Stage-0 gate across all `6` canonical arms (`A`, `B`, `X`, `Y`, `D`, `Z`) in [`stage0_master_gate_topology_v0.9.1.json`](../data/protocols/stage0_master_gate_topology_v0.9.1.json). Under Zero-LIMS-Touch:
- Governed v0.8.0 Design A (`canonical_arm_product_id = "ISLET1_DESIGN_A_V080_REF"`) maps strictly to frozen executable `ISLET1_A4_ARM1B` (`execution_supported = true`), enabling direct unmodified `GATE-51` receipt ingestion into the shadow topology aggregator.
- Wave-6+ arms (`ISLET1_DESIGN_A_V090_TBP_CANDIDATE`, `ISLET1_DESIGN_B_V090`, `ISLET1_DESIGN_X_V090`, `ISLET1_DESIGN_Y_V3`, `ISLET1_DESIGN_D1B_LEAN_K2`, `ISLET1_ARM_Z_ENSC_V090`) remain `execution_supported = false` in frozen v0.8.0 `scripts/wetlab_contract.py`; attempting to bridge any non-executable Wave-6+ arm onto `ISLET1_A4_ARM1B` fails closed (`HOLD_DEC159_INVALID_OR_NONEXECUTABLE_CANONICAL_ARM_BRIDGE`), and direct Wave-6+ calls remain held until v0.9.0 LIMS cutover (`DEC-151+`).
