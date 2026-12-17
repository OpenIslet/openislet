#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
Unified Fail-Closed Track 2 v2 Wave Verifier (IIP-0073..0076 / DEC-155..158 / GATE-47..50 / GY-041).

Pure Python stdlib ONLY, ZERO `ast.Assert` nodes, ZERO bare `except:` handlers, ZERO disk writes
during `--check` / self-tests, strict duplicate-key-rejecting lossless JSON ingestion, raw-byte
UTF-8 LF-only enforcement, ZERO private local paths or personal identifiers, and ZERO raw
AlphaGenome 2 numeric predictions or protected-derived fingerprints (`Rule C3` clean-room).

Implements all 10 mandatory fail-closed gates (`W1..W10`), supporting BOTH full staging
verification (`--mode staged`) AND self-contained 15-target public installed repository
verification (`--mode installed --check`, zero private R&D files AND zero excluded private
`docs/PROJECT-DECISIONS-LOG.md` required):
  - W1: Live read-only `OpenIslet` governance ID de-collision (`--mode staged`: `IIP <= 72`,
        `DEC <= 154`, `GATE <= 46`, `GY <= 40` / `OFFGRID_GUARD_029`; `--mode installed`:
        handles BOTH Privacy-Filtered Public Export Projection [`public_filtered_projection`,
        without `_NEVER_PUBLIC` `docs/PROJECT-DECISIONS-LOG.md`, verifying `DEC-155..158` &
        `GATE-47..50` directly from exported `docs/DEC_155_156_ENTRIES.md`,
        `docs/DEC_157_158_ENTRIES.md`, `docs/IIP_0073..0076`, and `idea_graveyard_v0.5.json`]
        AND Private Upstream Fold-In Projection [`private_upstream_foldin`, failing closed if
        `PROJECT-DECISIONS-LOG.md` exists without exact normalized `DEC-155..158` section body
        content and `GATE-47..50` merged]), parent `idea_graveyard_v0.5.json` registry metadata
        check (`latest_update_decision_id >= DEC-158` & `contribution_id` includes `IIP-0076`),
        `GY-041` schema & merge check, & pinned 14-record NCBI PubMed ESummary cache verification
        across ALL wave docs (rejects any uncached/synthetic PMID fail-closed).
  - W2: Public `Rule C3` hygiene scan across ALL public-exportable files (19 in staged mode;
        15 deployed tracked files in installed mode) with ZERO protected-derived salted hashes,
        ZERO AG2 fingerprints, and ZERO private quarantined archive SHA-256 digests (dynamically
        hashed when local staging private archive exists and rejected everywhere, plus Markdown
        table-row hash ban on quarantined rows), strict 12-key JSON-tree schema validation of
        `ws3_public_section9p1_metadata.json`, AND honest replayability provenance verification
        of `us11788101b2_table2_verbatim_excerpt.json` (directly replaying `37/37` `TABLE-US-00007`
        `hg19` rows ONLY when the staging excerpt is physically present during the current run,
        reporting `current_run_table2_rows_directly_replayed = 0` with explicit
        `pinned_upstream_table2_replay_attestation` in source-free installed/public layouts;
        `table3_contrast_verification` and `hg19 -> GRCh38` liftover explicitly labeled
        `UPSTREAM_CHECK_NOT_REPLAYED_FROM_EXCERPT_ONLY`).
        (Exact private raw-value comparison is isolated to private R&D
        `ws3_alphagenome2_safe_harbors/private_rule_c3_prepub_audit.py`.)
  - W3: Public export `LEAKS` across all public-exportable files (running live
        `export-public.mjs` `LEAKS` regexes when available without perturbing `portable_payload_sha256`),
        LF-only UTF-8, `.pyc`/`__pycache__`, & scoped AST hygiene check.
  - W4: Cross-workstream primary artifact SHA-256 verification (`28` artifacts, v1.16.0 pinned, incl.
        `fetched_patents_supplemental_r3.json`, `WS1_VERBATIM_CLAIM_CHART_REPORT.md`,
        `WS1_ROUND2_DELTA_REPORT.md`, `WS4_TIER1_STRUCTURAL_REPORT.md`,
        `WS4_TIER3_CONSENSUS_REPORT.md`, and `pubmed_14_verified_esummary.json`), pinned 8-file
        v1.14.0 staged draft digest verification (`EXPECTED_STAGED_WAVE_SHA256`), plus optional
        staging verification of private `ws1_patent_claim_charts/us11788101b2_table2_verbatim_excerpt.json`
        (file digest + `37/37` Table 2 exact match when present vs `0/37` direct replay + pinned upstream
        attestation in source-free layouts + `metadata_file_sha256` + honest
        `UPSTREAM_CHECK_NOT_REPLAYED_FROM_EXCERPT_ONLY` provenance for Table 3 contrast & `hg19->GRCh38`
        liftover; NOT required in installed/public mode and never perturbing `portable_payload_sha256`),
        independently derived 8 full-length `OpenFokI-Het-v1` ZFN fusion hashes, 100% embedded 64-hex
        & case-insensitive abbreviated hash audit, & `GY-041` provenance/`evidence_artifacts` dict.
        In installed mode (`W4_public`), verifies all `15/15` deployed tracked artifacts against
        `receipt_iip0073_0076_wave.json` & pinned digests.
  - W5: WS4 governed provisional US+global primary `OpenFokI-Het-v1` (`0/8` `US 10,640,790 B2`,
        `0/33` literal `US 10,975,393 B2` / `US 11,827,900 B2` Claim 1 programmatically extracted
        from verbatim `fetched_patents_supplemental_r3.json` in staged mode, `0/3` catalytic triad),
        explicit `US_HELD_US10975393B2_US11827900B2` verification of `OpenFokI-Het-v2` (`Q531R`)
        & `Het-v3` (`S446D`), preliminary HTTP-404 status of `US12766298B2`, 8 isolated 178-aa
        ZFPs, & all 8 full-length `OpenFokI-Het-v1` ZFN fusions (`TGKKTS` excised).
  - W6: WS3 clean-room public `ws3_public_section9p1_metadata.json` (`Rule C3`-clean 12-key schema,
        zero private archive hash, decoupled from quarantined private WS3 JSON): live UCSC `hg38`
        501-bp digests + explicit display 1-based closed vs UCSC REST API 0-based half-open
        conversion (`start=23247305;end=23247806` & `start=40882329;end=40882830`) matching
        `IIP-0074` + `DEC-156`, governed `OpenFokI-Het-v1` ZFN alignment (rejecting unqualified
        `OpenFokI-Het-v2`), `exact_inverted_repeat_matches_ge_10bp == 0`, absence of withdrawn
        overclaims, insulators, 7+1 donors, 37/37 Table 2 loci, diploid phased genotype map
        (`<= 2` insertions/locus, 3-site unoccupied-`OSH-2b` `HELD_OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY`
        with `0.0` credit), `evaluate_gate0v_composite_release.py` `AP1903`-only scope + second/dual-trigger
        hold + `HELD_PENDING_ICASP8_EFFECTOR_MEASUREMENT_CONTRACT_AND_SAME_BANK_VALIDATION` in `IIP-0074`
        & `DEC-156`, & WS5A `OpenSwitch-2` translated AA lock.
  - W7: WS6 `v1.7.8` (`WIN_A-PosG` idealized-`B0` candidate lead, assembled-stack HELD pending
        `G47-02`/`G47-05`, nominal `80.0 um` slab-thickness scope
        `NOMINAL_80P0_UM_SLAB_THICKNESS_ONLY_SWELLED_GT_80P0_TO_85P0_UM_HELD_G47_02_G47_03` with live
        4-case `slab_thickness_swelling_sensitivity_audit` [`80.0 um` PASS `2.9976758 / 2.9982681`,
        `80.05 um` sub-micron swelled probe PASS `2.9988593 / 2.9994522 <= 3.00 min` with verdict
        `PASS_SUBMICRON_PROBE_STILL_HELD_ABOVE_NOMINAL_80P0_UM_G47_02_G47_03`, `81.0 um` FAIL
        `3.0236596 / 3.0232520`, `85.0 um` FAIL `3.1233891 / 3.1228950`, holding `> 80.0-85.0 um` under
        `G47-02`/`G47-03`], centered-monolayer reference-origin
        scope `CENTERED_MONOLAYER_Z0_REFERENCE_LATERAL_ORIGIN_TESTED_MESHES_ONLY_SHIFTED_0P07_VOXEL_COARSE_FAIL_SEPARATELY_DISCLOSED`,
        separately disclosing shifted `(0.07, 0.07)`-voxel coarse `3.0000877` FAIL vs refined `2.9995214` PASS,
        nominal-brush scope `NOMINAL_3P0_UM_BRUSH_THICKNESS_AND_NOMINAL_MODELED_PERMEABILITY_ONLY_ACCEPTED_MANUFACTURING_RANGE_COVERED_BY_G47_02_AND_G47_03_EMPIRICAL_QUALIFICATION`,
        off-center sizing hold `HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_03_OFF_CENTER_CONVERGED_OR_MEASURED_DEMAND`,
        sole unified `13.58 um` full-band `B0` ceiling passing BOTH `18x18x24` and `24x24x32` meshes strictly at
        reference lateral origin `(0, 0)` with `13.66 um` release exception withdrawn as
        `coarse_18x18x24_mesh_only_diagnostic`, exact full-precision
        `>= 36.0 h` zero-tolerance canister comparator & just-below-boundary self-check, unified `G47-05`
        hyperoxia rule `STRICT_FULL_CYCLE_CLUSTER_PEAK_LE_160P0_MMHG_ZERO_EXCURSION_ALLOWANCE_TIME_ABOVE_160_DIAGNOSTIC_ONLY`,
        whole-cluster `cluster_max_po2_definition = WHOLE_CLUSTER_MAX_OF_VOXEL_CENTERS_AND_RECONSTRUCTED_FV_INTERFACE_FACES`,
        strictly cruise-phase-only extrema `cruise_phase_extrema_window = STRICTLY_CRUISE_PHASE_ONLY_EXCLUDING_T0_AND_CLIMB`
        (ambient-only cruise peak `54.89–56.30 mmHg` across all 6 ambient rows, core `61.71 mmHg`),
        explicit 4-phase post-cruise partition
        `post_cruise_phase_partition = EXPLICIT_DESCENT_ONLY_20MIN_AND_POST_LANDING_160MIN_SEPARATED_WITH_COMBINED_DESCENT_PLUS_POST_LANDING_LABELED`
        (`Host40` `8.07/42.75 min` & `8.17/67.37 min`, `24/24` 4-phase conservation verified),
        and full-float64 unrounded `pO2` extrema (`FULL_FLOAT64_UNROUNDED_ROUND_ONLY_ON_DISPLAY`, `4.0426 mmHg`
        coarse `28x28x24` gap [`685.5018 vs 689.5444 mmHg`], all 3 `689.4 mmHg` meshes FAIL `<= 160.0 mmHg`
        [`163.531 / 160.437 / 162.166 mmHg`], `0/24` flight cases pass [`224.09–228.91 mmHg`, `0.83–11.18 h > 160`]),
        engrafted `bed=25/FBR=15 um` tested discrete linear ground schedules only
        (`15` discrete schedules = `30` runs under `n2_equilibration_tau_assumption_min = 30.0 min` + illustrative
        non-physiological `tau_n2 = 60.0 min` sensitivity `14.5124 mmHg` / `4.38 min < 15` FAIL at `h = 1.0 mm`
        and separate operational `> 800 m` hold; unified sign convention `P_atm(t) = P_start + delta_P_signed * (t / T_ramp)^p`,
        `TESTED_DISCRETE_LINEAR_AMBIENT_PRESSURE_SCHEDULES_ONLY_UNTESTED_RATES_AND_NONLINEAR_WAVEFORMS_HELD_G47_05`)
        with nonlinear monotonic `1,000 m / 90 min` counterexamples (`14.43710` / `13.14615 mmHg`) & Day-0 `bed=12/fbr=0`
        failures held, exact 4-component startup with `co2_free_binary` False, `24 = 18 constant-floor + 6 ambient` flight
        counts with `flight_dual_limit_convergence_status` & `mesh_independent_no_overlap_proven == False`,
        `G47-01`-aligned `>= 98.0%` `64.0-65.0 um` RSA spec, `[0.5, 260.0] mmHg` wall-flux lookup vs `>= 260.0 mmHg`
        extrapolation & full-grid low-`pO2` error disclosures, `US5705583A` crosslinking-process separation in `pmpc_brush`)
        + WS7 `v2.14.0` (`27/27` self-tests incl. `WS7-T20..T27`,
        `ws6_v178_submicron_swelled_probe_verified == True`,
        `single_round_unrounded_deltas_and_strassen_verified == True` [`0.9801`, `[65.40, 71.82]`,
        Dinic Strassen coupling footnotes],
        `gate28a_ae_downside_dependence_disclosed_and_labeled == True`,
        `ws6_v177_slab_thickness_and_tau_n2_verified == True`,
        `gate28a_shared_gate_dependence_disclosed == True`,
        `h4_builders_reject_boolean_probabilities == True`,
        `ws6_provenance_value_and_alias_consistency_verified == True`,
        `governed_post_g48_route_declaration_required == True`,
        `earned_policy_mode_coupled_entry_point_verified == True`,
        6-cell `gate28a_shared_gate_dependence_sensitivity_disclosure` [incl. AE `{D, Z}` cells `+0.447638 / +0.427703 pp`]
        & updated `E6_AE_Downside_5Arm_ATG` shared-gate label with zero `'Eligible-Only'` wording,
        `stage_specific_pre_gate_route_declaration_consistent == True`,
        `ws6_named_scenario_parameter_binding_and_source_ids_verified == True`,
        `ws6_current_schema_completeness_and_conflict_verified == True`,
        `governed_bank_component_and_route_declarations_consistent == True`,
        `hurdle_probability_vectors_nonnegative_and_bounded_verified == True`,
        `ws6_pinned_results_sha256_verified == True`,
        `unique_route_identity_and_ws6_roster_role_verified == True`,
        `governed_bank_declared_constructs_consistent_and_replayable == True`,
        `closed_arm_key_schema_enforced_scoring_and_serialization == True`,
        `closed_arm_non_occupancy_key_count == 32`,
        `explicit_allele_occupancy_representation_uniform_4site_completeness_verified == True`,
        whole-cluster max `pO2`, strictly cruise-phase-only extrema (`54.89–56.30` / `61.71`), explicit 4-phase post-cruise
        partition, reference lateral origin `(0, 0)` vs shifted `(0.07, 0.07)`-voxel probe, nominal `80.0 um` slab-thickness
        scope & `tau_n2` sensitivity, discrete linear ground schedules,
        full-float64 `pO2` precision, nominal-`3.0 um`-brush, `[0.5, 260.0] mmHg` lookup, & off-center hold
        propagated in receipt & report, `91` blocked `GY-041` identifier strings / `85` normalized blocked across both regimens,
        product-specific Thymoglobuline regimen ID, immutable canonical bank identity registry + distinct bank IDs & roster parity +
        unoccupied-`OSH-2b` 3-site hold, two-tier Earned-Only 3-arm Core `63.7079% / 66.8938%` & 5-arm Staged `66.8688% / 69.9355%`,
        ZERO pre-`GATE-49` editor `H1`/`H2` lift, segregated `Het-v2` comparators `claimed_in_iip0073_0076=False`, `Arm-Z` `H3` coupling,
        fixed-joint exclusives, `0.000000 pp` passive leak, `Design A` `26.9961%`, `c3=0.942`, `D H2=0.92`, `M4..M7` unclaimed)
        + WS1 `track2_v2_claim_chart_constraints.json` (`track2_v2_ws1_claim_chart_constraints_v1.3.0_round5_reconciled`,
        `round9_harvard_gsis_screening_trigger_qualification` retaining US hold `2034-10-14`,
        `round10_ws1_us12559867b2_and_wo2018039448_closures`,
        `round11_ws1_vertex_janssen_betao2_a1_closures`,
        `round12_ws1_spelling_assignee_and_a1_count_closures`, AND
        `round13_ws1_cnrs_ep3474911b1_claim1_vs_claim13_closure`: CNRS `EP3474911B1` Claim 1 `:4357` vs Product Claim 13 `:4448`
        [final aryl-amino formula (VI)] vs `US11383008B2` Claim 1 `:5760`, plus `US11788101B2` `anticipated_expiration` `2037-03-29`)
        + `v1.14.0` cross-IIP consistency hardening (incl. `WS6 v1.7.8` `80.05 um` sub-micron swelled probe,
        Google Patents publication screening [zero `"Primary-Register"`], `UCSC LiftOver` excerpt `:110/:679`
        unverified attribution [zero `"Ensembl REST"`], Gate 5 `1e-18` tolerance separated from `<= 1e-8` cutoff,
        `EP3138910` unverified qualifier, single-rounded `0.9801` / `[65.40, 71.82]` & Dinic Strassen coupling
        footnotes, mandatory Step 4A `private_upstream_foldin` check before Step 4B public bundle check,
        Gate 5 missing-denominator-with-survivor alignment hold `:4497/:4507`,
        standalone `:6085/:6200` vs composite `:3738` unregistered-ID hold separation, `<= 2.0%` cross-activation criterion,
        proposed Stage-0 ZFN protocol pending Stage-0 qualification, `GATE-46` baseline CRISPR term projections, clean two-sentence
        graft-model vs `MELD-ATG` clinical trial endpoint separation, `Arm-Z` coupling constants, `PMAIP1_KD` knockdown wording,
        and zero stale pre-`v1.14.0` versions) + blanket IP-clearance, hyphenated Kyoto/CiRA licence
        phrasing, and unqualified licence-free wording ban + 43-key spec parity.
  - W8: Option-C honest negative-data audit (`0` promoted leads) & honest higher-precision reconstructed 9-campaign
        billing inequality discipline (`<= $38.761059` exact ceiling [`<= $38.7611` conservative 4-dp upward bound] incl.
        WS4 Tier-3 ceiling + `>= $0.077641` exact residual lower bound [`>= $0.0776` conservative 4-dp downward bound] =
        `$38.8387` builder-reported total across all 5 governance/spec/brief docs, rejecting stale `<= $38.7610` /
        `>= $0.0777`; `provider_billing_independently_verified=False`).
  - W9: Deterministic fixture-pinned website plain-English, full §2.1 `43`-key JSON parity against
        live `WS7 v2.14.0` receipt, end-to-end `31/31` `OpenTrack.astro` explicit display-variable
        source-key/formatter/value/placeholder parity, semantic tier/regimen copy binding
        (BOTH zero-drug-only `Odds.astro` paragraph #4 `364/459/11` chars with Kyoto/CiRA licence
        disclosure & Open Track pointer while banning unpaired ATG ranges, AND `OpenTrack.astro`
        primary hero `64%` / `63.71%` Tier-1 locked core with Kyoto/CiRA licence disclosure &
        `No Open-C HLA-C licence assumption (FTO-14). Kyoto/CiRA reprogramming and source-line review (FTO-07) stays open under Gate 46 (2-Arm No-X)` `61.88%` vs `67%` / `66.87%` Tier-2 follow-on,
        progress-bar binding, & Tiles 3 & 4 `phi=0.25 core` + `Gate 28-A` (`t2v2G28a3ArmAtgPhi025Exact`
        / `t2v2G28a5ArmAtgPhi025Exact`) bindings), clean two-sentence separation of unvalidated graft-model
        scenarios vs `MELD-ATG` clinical trial native beta-cell endpoint (`PMID 40976248`) in BOTH changelog
        and starter-pack instructions, variable-width `%` ban, `manifest.json` + `--export-public-bundle` /
        `--verify-public-bundle` discipline (verified directly against `scripts/generate_release_manifest.py`
        CLI; zero stale manifest or invalid CLI flags), `RENDER_EXEMPT_DOCS` (`8` new `docs/*.md`
        basenames in `scripts/render_documentation.py`), `OpenTrack.astro` 10 static pairs, 4 `<dt>`,
        `>= 24` snippets, `§2.5`, `§2.6` 15-file manifest inventory, & exact 5 distinct arm names.
  - W10: 28 in-memory fail-closed self-tests (`WAVE-T01..T28`, 0 disk writes).

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error iip_wave_drafts/verify_iip0073_0076_wave.py --write-receipt
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error iip_wave_drafts/verify_iip0073_0076_wave.py --check
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error scripts/verify_iip0073_0076_wave.py --mode installed --check
"""

from __future__ import annotations

import argparse
import ast
import copy
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any, Mapping, Sequence

VERIFIER_VERSION = "1.16.0"
SCHEMA_VERSION = "open80_track2v2_iip0073_0076_wave_receipt_v1.16.0"
AUDIT_DATE_UTC = "2026-12-08"

PURE_STDLIB_ALLOWLIST: frozenset[str] = frozenset(
    {
        "__future__",
        "argparse",
        "ast",
        "copy",
        "hashlib",
        "json",
        "math",
        "pathlib",
        "re",
        "sys",
        "types",
        "typing",
    }
)

DRAFT_DIR = Path(__file__).resolve().parent
TRACK2_V2_ROOT = DRAFT_DIR.parent
DEFAULT_RECEIPT_OUT = DRAFT_DIR / "receipt_iip0073_0076_wave.json"

STAGED_WAVE_FILES: tuple[str, ...] = (
    "DEC_155_156_ENTRIES.md",
    "DEC_157_158_ENTRIES.md",
    "GRAVEYARD_ENTRY_GY041.json",
    "IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md",
    "IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
    "IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
    "IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md",
    "WEBSITE_TRACK2_V2_DELTA_SPEC.md",
)

PUBLIC_INSTALLED_WAVE_DOC_FILES: tuple[str, ...] = (
    "DEC_155_156_ENTRIES.md",
    "DEC_157_158_ENTRIES.md",
    "IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md",
    "IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
    "IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
    "IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md",
    "WEBSITE_TRACK2_V2_DELTA_SPEC.md",
)

PRIMARY_WORKSTREAM_ARTIFACTS: tuple[tuple[str, str, bool], ...] = (
    ("GOV", "iip_wave_drafts/pubmed_14_verified_esummary.json", True),
    ("WS1", "ws1_patent_claim_charts/WS1_VERBATIM_CLAIM_CHART_REPORT.md", False),
    ("WS1", "ws1_patent_claim_charts/WS1_ROUND2_DELTA_REPORT.md", False),
    ("WS1", "ws1_patent_claim_charts/fetched_patents_raw.json", True),
    ("WS1", "ws1_patent_claim_charts/fetched_patents_delta_r2.json", True),
    ("WS1", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json", True),
    ("WS1", "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json", True),
    ("WS2", "ws2_cellgemma_local/ws2_cellgemma_local_results.json", True),
    ("WS3", "iip_wave_drafts/ws3_public_section9p1_metadata.json", True),
    ("WS4", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/ws4_tier1_results.json", True),
    ("WS4", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/WS4_TIER1_STRUCTURAL_REPORT.md", False),
    ("WS4", "phase2_modal_gpu_runs/ws4_tier3_consensus/ws4_tier3_results.json", True),
    ("WS4", "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md", False),
    ("WS4", "phase2_modal_gpu_runs/ws4_tier3_consensus/inputs/ws4_tier3_catalog.json", True),
    ("WS5", "phase2_modal_gpu_runs/ws5_open_biologics/gpu_cost_ledger.json", True),
    ("WS5A", "phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/gpu_cost_ledger.json", True),
    ("WS5A", "phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/ws5a_tier3_results.json", True),
    ("WS5A", "phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/inputs/ws5a_tier3_manifest.json", True),
    ("WS5B", "phase2_modal_gpu_runs/ws5b_tier3_fccap_nkcalm_donteat/gpu_cost_ledger.json", True),
    ("WS5C", "phase2_modal_gpu_runs/ws5c_tier4_shield_v3/ws5c_shield_results.json", True),
    ("WS5C", "phase2_modal_gpu_runs/ws5c_tier4_donteat/ws5c_donteat_results.json", True),
    ("WS5C", "phase2_modal_gpu_runs/ws5c_tier4_fccap/ws5c_fccap_results.json", True),
    ("WS5C", "phase2_modal_gpu_runs/ws5c_tier4_nkcalm/ws5c_nkcalm_results.json", True),
    ("WS6", "ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py", False),
    ("WS6", "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json", True),
    ("WS7", "ws7_portfolio_verifier/verify_track2_v2_open80.py", False),
    ("WS7", "ws7_portfolio_verifier/ws7_open80_receipt.json", True),
    ("WS7", "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md", False),
)

# Quarantined private WS3 R&D archives are NEVER required AND their SHA-256 fingerprints are
# strictly FORBIDDEN anywhere in public-exportable files (including this verifier and its receipt).
# When local private staging files exist under `ws3_alphagenome2_safe_harbors/`, their SHA-256
# digests are computed dynamically in memory ONLY to reject any occurrence across all 19 public files
# without ever hardcoding or serializing those digests or perturbing `portable_payload_sha256`.
OPTIONAL_PRIVATE_WS3_DIR_REL = "ws3_alphagenome2_safe_harbors"
OPTIONAL_PRIVATE_WS3_JSON_REL = "ws3_alphagenome2_safe_harbors/ws3_pd4_final_lock_results.json"

# Public-exportable upstream artifacts scanned alongside iip_wave_drafts/* in Gates W2 and W3 (19 files total incl. receipt).
PUBLIC_UPSTREAM_ARTIFACTS: tuple[str, ...] = (
    "ws7_portfolio_verifier/verify_track2_v2_open80.py",
    "ws7_portfolio_verifier/ws7_open80_receipt.json",
    "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md",
    "ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py",
    "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json",
    "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json",
)

EXPECTED_PINNED_SHA256: dict[str, str] = {
    "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json": "cccbdb831ae68e3f32662511570d283caef03638ef39052cc86139e26ea9590e",
    "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json": "388a585f5170407248b4a43bbf9a30fcc4bffcf898bfc751bfa2641376e44f8b",
    "ws1_patent_claim_charts/WS1_ROUND2_DELTA_REPORT.md": "b29fa51b339bf84592c2268425ac6510da83bc8d6a4374533369ff59f6e694ab",
    "ws1_patent_claim_charts/WS1_VERBATIM_CLAIM_CHART_REPORT.md": "e13b213f1ff8110540c2a4ed4622dba19185e155fe040ecf20c62009341932a9",
    "iip_wave_drafts/ws3_public_section9p1_metadata.json": "24582cbe37dd243bc879eb844d41382951940962b8c2ecdd1e9f31abd0af7d7f",
    "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/WS4_TIER1_STRUCTURAL_REPORT.md": "2db6e6f3ba2e2022d1394129203679f00b55ea4345d8fdc60b8227bd563cd90c",
    "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md": "05b157e602becbfdc749e47628bdf616b42e0c91a4fdbada17e5bb8bc6412b94",
    "ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py": "39f9fa227e7c6f2e7305c4336f784df29451810409381cec15fc06da0672bf93",
    "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json": "613bc7b28f07bbaddc9cb27c03965f514d10e1d9402ccd56ce17e93c613a34c6",
    "ws7_portfolio_verifier/verify_track2_v2_open80.py": "d15a22a28d4595d931f8e499106674602887fa6c626b4610de6304c1e5184e53",
    "ws7_portfolio_verifier/ws7_open80_receipt.json": "149d0e38331e2e12f4e45691ef43f184854381a7cd74725f50fc4e468dcef8d9",
    "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md": "540f989cfdc527ab67fbf083cf3aa09bdb037d54576115879367c43bbcc6d1f7",
    "iip_wave_drafts/pubmed_14_verified_esummary.json": "fc812499a04590b3b7a42557d5e66aa110e1fdb39deff7c4facfa18650e4cbb2",
}

EXPECTED_STAGED_WAVE_SHA256: dict[str, str] = {
    "iip_wave_drafts/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md": "cf94ed51212c8864a3fa143f36b2ae89526bf8483fa6375d3d61bed4f53508d1",
    "iip_wave_drafts/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md": "0050ec8e6e4082ef30ec8d9868a0b03b7b63c63ffae57ea337e12aac7a5291f6",
    "iip_wave_drafts/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md": "d4ef3e5b941a046aa0acfa10fa0cebdf782f780cc2de3b230579979c8b0faf31",
    "iip_wave_drafts/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md": "301158a6e983160f44fddcfb5aba90a6daa6a6e2060f268474c301653b22a9ea",
    "iip_wave_drafts/DEC_155_156_ENTRIES.md": "d959b154fc35e28a8d9a03f59829fb2e3cb47c5a8187d61daf2d350686ba3df7",
    "iip_wave_drafts/DEC_157_158_ENTRIES.md": "90c00f73bf5a800390feadff4b1e95408f3c157ff9276fa9b279d4cd96160289",
    "iip_wave_drafts/GRAVEYARD_ENTRY_GY041.json": "4841fc771c77aed0591f14e3632e7707abd141a9ae1b0f41e7204c5dd22475ef",
    "iip_wave_drafts/WEBSITE_TRACK2_V2_DELTA_SPEC.md": "5452c46d58fe0b4fc4610bb79778ab50f49c6f707c58b85f4587733644a154f9",
}

ARCHIVED_PORTABLE_SHA256 = "042602af9654c2dc3af08d2fe8ebc7ea09a40b3662caf5782cf540889b46e5f5"
# Immutable DEC-167 record and separate installed publication revision.
# The original decision did not approve the later wording. The revision adds
# no experimental evidence, operating permission or rights clearance.
DEC167_RECEIPT_SHA256 = "399e3bc787468cbdac078a880134aacb777fc1038fccdcd0ab22cea300b673cd"
INSTALLED_PUBLICATION_REVISION = "publication-bindings-v2"
PUBLICATION_DOC_PINS = {
    "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md": "9b617e5312983b0cfae5f089e784cc81e46ed4576b19a727ffed356e1cf8176b",
    "docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md": "e5b0ad0cb4a72c55a4a900d07f31f0a2db30a2470c0aa626174aea4efbfc44f0",
    "docs/WEBSITE_TRACK2_V2_DELTA_SPEC.md": "5c616efbb81c11821c8035a337b3cb07d70e207ff4025850b8cc5c365e7cb504"
}
DEC167_INSTALLED_PINS = {
    "docs/DEC_155_156_ENTRIES.md": "bff339efd1168697ec87178ac5fe1518c9295cff7e2d1af5d37a12b71dfa6af2",
    "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md": "87ecd4ba872f07b6a39ef23c0a4df790a4cb6984e2054c6a7966e92561ad96bb",
    "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md": "2b58ed2dd8af10a356c685d5434109effdecfbddac0df938ddbb21f6739ec175",
    "docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md": "5b4bedb651939791789999fe4baae462ae32c70a335317882e2564371c00cbac",
}
DEC167_INSTALLED_UPSTREAM_PINS = {
    "scripts/verify_track2_v2_open80.py": "8490c7b2ffe1fa9c96b684bb88dedb03fa1dd351fb6faae88f61d737dbe5d61b",
}

# Staging-only private evidence archive for verbatim US 11,788,101 B2 Table 2 cross-check
# (NOT required in installed/public mode and never alters portable_payload_sha256).
STAGING_US11788101_TABLE2_EXCERPT_REL = "ws1_patent_claim_charts/us11788101b2_table2_verbatim_excerpt.json"
EXPECTED_US11788101_TABLE2_EXCERPT_SHA256 = "f870fe727f193f16d9f0b50cc53d665b40238cdf07ed625f564d80e7f554bca9"
EXPECTED_US11788101_TABLE2_EXCERPT_SNAP_WS3_SHA256 = "ab17b198d6c7c16b6b6f06b881125aaf574484e012a2e617db65750d7ceaa073"
EXPECTED_US11788101_RAW_HTML_SHA256 = "e766c8a36f1cb50398e54a5585f220cd524dd1ee77799d0062dfbc428a88871f"
EXPECTED_US11788101_TABLE2_HTML_SHA256 = "81581d40ad7c55278225a48c62e36f4f480dade7d5692d529380a6bd324ac9c6"
EXPECTED_US11788101_TABLE2_TEXT_SHA256 = "7e7961e9f6333fe0fa52e5f78ef52909a6844c7abc612ffe2b3407455bc52a2c"
TABLE2_REPLAY_MODE_DIRECT = "staged_verbatim_excerpt_directly_replayed_37_of_37"
TABLE2_REPLAY_MODE_SOURCE_FREE = (
    "source_free_layout_0_rows_directly_replayed_pinned_upstream_attestation_only"
)
TABLE2_UPSTREAM_ATTESTATION_NOTE = (
    "upstream_staged_attestation_not_directly_replayed_in_source_free_layout"
)

SANGAMO_US10640790B2_SET: frozenset[int] = frozenset({483, 486, 487, 490, 496, 499, 537, 538})
US10975393B2_US11827900B2_CLAIM1_MUTATIONS: frozenset[str] = frozenset(
    {
        # Clause (i)-(xvi): 33 exact enumerated FokI cleavage-domain substitutions
        "Q481A", "Q481C", "Q481D", "Q481S", "Q481E",
        "S418E", "S418D",
        "I479Q", "I479T",
        "P478D",
        "K525A", "K525C", "K525E", "K525I", "K525S", "K525T", "K525V",
        "R416D", "R416E", "R416H", "R416N",
        "G480D",
        "S472D",
        "N476E", "N476G",
        "Q531R", "Q531T",
        "R422H",
        "S446D",
        "K448A",
        "H523E",
        "L424F",
        "N542D",
    }
)
FOKI_CATALYTIC_TRIAD_SET: frozenset[int] = frozenset({450, 467, 469})
FOKI_START_RESIDUE = 384
FOKI_WT_LANDMARKS: tuple[tuple[int, str], ...] = (
    (450, "D"),
    (467, "D"),
    (469, "K"),
    (483, "D"),
    (486, "Q"),
    (487, "R"),
    (490, "E"),
    (496, "N"),
    (499, "I"),
    (537, "H"),
    (538, "I"),
)

EXPECTED_WS7_PORTABLE_SHA256 = "c32470e79234558bbb6e57dcd7cef78537ccfb48ccbb4182f7c4deaae9cc90a7"
EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE = (
    "SHARED_GATE_C1_0P88_TO_0P90_DEPENDENCE_SENSITIVITY_ELIGIBLE_MARGINALS_RAISED_INELIGIBLE_DZ_MARGINALS_FIXED_JOINT_DEPENDENCE_DISCLOSED"
)
EXPECTED_WS6_PATCH_REVISION = (
    "v1.7.8_remediated_swelled_slab_thickness_tested_failures_and_hold_scope"
)
EXPECTED_WS6_SLAB_THICKNESS_SCOPE = (
    "NOMINAL_80P0_UM_SLAB_THICKNESS_ONLY_SWELLED_GT_80P0_TO_85P0_UM_HELD_G47_02_G47_03"
)
EXPECTED_WS6_SUBMICRON_PROBE_CASE_TAG = (
    "swelled_80p05um_submicron_probe_7p525um_wall_clearance"
)
EXPECTED_WS6_SUBMICRON_PROBE_VERDICT = (
    "PASS_SUBMICRON_PROBE_STILL_HELD_ABOVE_NOMINAL_80P0_UM_G47_02_G47_03"
)
EXPECTED_WS6_N2_TAU_ASSUMPTION_MIN = 30.0
EXPECTED_WS6_N2_TAU_SENSITIVITY_CLASS = (
    "ILLUSTRATIVE_PARAMETER_SENSITIVITY_ONLY_NOT_A_PHYSIOLOGICAL_ESTIMATE"
)
EXPECTED_WS6_N2_TAU_BASELINE_OP_DISP = (
    "MARGINAL_MODELED_PASS_AT_ASSUMED_TAU_N2_30MIN_SEPARATELY_HELD_BY_OPERATIONAL_GT_800M_RAPID_ASCENT_HOLD_G47_05"
)
EXPECTED_GATE5_MISSING_DENOM_HOLD = (
    "HOLD_PENDING_GATE5_NATIVE_MISSING_DENOMINATOR_SURVIVOR_PRECEDENCE_ALIGNMENT"
)
EXPECTED_GATE0V_STANDALONE_UNREG_HOLD = "HOLD_GATE0V_UNREGISTERED_PRODUCT_VARIANT_ID"
EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD = "HOLD_COMPOSITE_UNREGISTERED_PRODUCT_VARIANT_ID"
EXPECTED_CNRS_COUNSEL_SIGN_OFF_STATUS = "PENDING_WRITTEN_GATE46_COUNSEL_SIGN_OFF"
EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION = (
    "EXPLICIT_DESCENT_ONLY_20MIN_AND_POST_LANDING_160MIN_SEPARATED_WITH_COMBINED_DESCENT_PLUS_POST_LANDING_LABELED"
)
EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW = (
    "STRICTLY_CRUISE_PHASE_ONLY_EXCLUDING_T0_AND_CLIMB"
)
EXPECTED_WS6_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG = 61.71
EXPECTED_WS6_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_RANGE_MMHG: list[float] = [54.89, 56.3]
EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION = (
    "WHOLE_CLUSTER_MAX_OF_VOXEL_CENTERS_AND_RECONSTRUCTED_FV_INTERFACE_FACES"
)
EXPECTED_WS6_PRESSURE_RAMP_SIGN_CONVENTION = (
    "P_atm(t) = P_start + delta_P_signed * (t / T_ramp)^ramp_power for 0 <= t <= T_ramp "
    "(delta_P_signed = P_end - P_start <= 0 for pressure drops; P_atm(t) = P_end for t > T_ramp)"
)
EXPECTED_WS6_GROUND_WAVEFORM_SCOPE = (
    "TESTED_DISCRETE_LINEAR_AMBIENT_PRESSURE_SCHEDULES_ONLY_UNTESTED_RATES_AND_NONLINEAR_WAVEFORMS_HELD_G47_05"
)
LEGACY_R9_WS6_GROUND_WAVEFORM_SCOPE = (
    "TESTED_LINEAR_AMBIENT_PRESSURE_RAMPS_AND_RATES_ONLY_NONLINEAR_WAVEFORMS_HELD_G47_05"
)
EXPECTED_WS6_PO2_EXTREMA_PRECISION = "FULL_FLOAT64_UNROUNDED_ROUND_ONLY_ON_DISPLAY"
EXPECTED_WS1_SCHEMA_VERSION = "track2_v2_ws1_claim_chart_constraints_v1.3.0_round5_reconciled"
EXPECTED_HARVARD_GSIS_CLASSIFICATION = (
    "CONSERVATIVE_FTO_SCREENING_TRIGGER_NOT_STANDALONE_COVERAGE_DEFINITION"
)
EXPECTED_US12559867B2_HOLD_STATUS = (
    "UNRESOLVED_PENDING_OPERATIVE_FORMULA_RETRIEVAL_AND_WRITTEN_COUNSEL_REVIEW"
)
EXPECTED_WO2018039448A1_HOLD_STATUS = (
    "PROVISIONAL_FAMILY_HOLD_NO_VERBATIM_RECORD_IN_FROZEN_CORPORA"
)
EXPECTED_US20240092844A1_HOLD_STATUS = (
    "PROVISIONAL_FAMILY_HOLD_ARCHIVED_A1_PUBLICATION_ONLY"
)
EXPECTED_US20240092844A1_R11_HOLD_STATUS = (
    "PROVISIONAL_FAMILY_HOLD_ARCHIVED_A1_CLAIM1_VERBATIM_ONLY"
)
EXPECTED_EP4194548B1_HOLD_STATUS = (
    "UNRESOLVED_PENDING_OPERATIVE_CLAIM_RETRIEVAL_AND_WRITTEN_COUNSEL_REVIEW"
)
EXPECTED_BETA_O2_SEPARATE_GRANT_REL = (
    "SEPARATELY_CHARTED_BETA_O2_GRANT_DISTINCT_PRIORITY_CHAIN_NOT_SAME_FAMILY"
)
EXPECTED_G48_07_INDIRECT_DENOM_HOLD = (
    "HOLD_INDIRECT_CONDITIONAL_ESCAPE_UNSUPPORTED_FOR_RELEASE"
)
EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE = (
    "CENTERED_MONOLAYER_Z0_REFERENCE_LATERAL_ORIGIN_TESTED_MESHES_ONLY_SHIFTED_0P07_VOXEL_COARSE_FAIL_SEPARATELY_DISCLOSED"
)
LEGACY_R11_WS6_PLACEMENT_GEOMETRY_SCOPE = (
    "CENTERED_MONOLAYER_Z0_TESTED_MESHES_AND_LATERAL_ORIGINS_ONLY"
)
EXPECTED_WS6_B0_LATERAL_ORIGIN_STATUS = (
    "REFERENCE_LATERAL_ORIGIN_0_0_PASSES_ALL_3_DIAMETERS_ON_18X18X24_AND_24X24X32_SHIFTED_0P07_VOXEL_64P0UM_COARSE_18X18X24_FAIL_VS_REFINED_24X24X32_PASS_SEPARATELY_DISCLOSED"
)
EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE = (
    "NOMINAL_3P0_UM_BRUSH_THICKNESS_AND_NOMINAL_MODELED_PERMEABILITY_ONLY_ACCEPTED_MANUFACTURING_RANGE_COVERED_BY_G47_02_AND_G47_03_EMPIRICAL_QUALIFICATION"
)
EXPECTED_WS6_TABULATED_LOOKUP_RANGE_MMHG: list[float] = [0.5, 260.0]
EXPECTED_WS7_CLOSED_ARM_NON_OCCUPANCY_KEY_COUNT = 32
EXPECTED_JP7900832B2_HOLD_STATUS = (
    "PENDING_OPERATIVE_CLAIM_RETRIEVAL_AND_WRITTEN_COUNSEL_REVIEW"
)
EXPECTED_WS6_OFF_CENTER_SIZING_STATUS = (
    "HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_03_OFF_CENTER_CONVERGED_OR_MEASURED_DEMAND"
)
EXPECTED_WS6_FBR_UNIFIED_SCOPE = (
    "SOLE_UNIFIED_FULL_BAND_64P0_TO_65P0UM_13P58UM_CENTERED_MONOLAYER_Z0_REFERENCE_LATERAL_ORIGIN_0_0_TESTED_MESHES_ONLY_PASSES_18X18X24_AND_24X24X32_SHIFTED_0P07_VOXEL_COARSE_FAIL_SEPARATELY_DISCLOSED_13P66UM_RELEASE_EXCEPTION_WITHDRAWN_OFF_CENTER_HELD_G47_02_G47_03"
)
EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED = (
    "STRICT_FULL_CYCLE_CLUSTER_PEAK_LE_160P0_MMHG_ZERO_EXCURSION_ALLOWANCE_TIME_ABOVE_160_DIAGNOSTIC_ONLY"
)
EXPECTED_WS6_AUTONOMY_COMPARATOR_RULE = "EXACT_UNROUNDED_FLOAT64_HOURS_GE_36P0_ZERO_TOLERANCE"
EXPECTED_WS6_GROUND_STATUS = (
    "PASS_ENGRAFTED_BED25_FBR15_TESTED_DISCRETE_LINEAR_SCHEDULES_ONLY_UNTESTED_RATES_NONLINEAR_WAVEFORMS_AND_DAY0_BED12_HELD_G47_05"
)
LEGACY_R9_WS6_GROUND_STATUS = (
    "PASS_ENGRAFTED_BED25_FBR15_TESTED_LINEAR_RAMPS_SEA_LEVEL_STORM_0_TO_50MMHG_AND_LE_800M_40MIN_OR_1000M_GE_90MIN_ONLY_NONLINEAR_DAY0_BED12_AND_UNTESTED_HELD_G47_05"
)
LEGACY_PRE_R9_WS6_GROUND_STATUS = (
    "PASS_ENGRAFTED_BED25_FBR15_SEA_LEVEL_STORM_0_TO_50MMHG_AND_LE_800M_40MIN_OR_1000M_GE_90MIN_ONLY_DAY0_BED12_AND_UNTESTED_HELD_G47_05"
)
EXPECTED_WS6_FLIGHT_STATUS = "CONDITIONAL_FLIGHT_DAY0_AND_RAPID_GT_800M_ASCENT_HOLD_PENDING_G47_05"
EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS = (
    "WHOLE_CLUSTER_CENTER_AND_INTERFACE_MAX_EXCEEDS_160_ON_ALL_3_TESTED_MESHES_AT_689P4MMHG_UNCONVERGED_FULL_CYCLE_FLIGHT_HELD_G47_05"
)
LEGACY_R9_WS6_FLIGHT_CONVERGENCE_STATUS = (
    "MESH_DEPENDENT_UNCONVERGED_COARSE_28X28X24_ONLY_FINER_MESHES_MEET_15_160_AT_689P4MMHG_FULL_CYCLE_FLIGHT_HELD_G47_05"
)
EXPECTED_WS6_CANISTER_SCOPE_STATUS = (
    "PASS_NOMINAL_65UM_CENTERED_MONOLAYER_Z0_TESTED_MESHES_AND_LATERAL_ORIGINS_FROZEN_32X32X28_ONLY_UNRESOLVED_NUMERICAL_MARGIN_ACROSS_64_TO_65UM_BAND_VIRIAL_PASSES_ALL_3_OFF_CENTER_HELD_G47_03"
)
EXPECTED_WS6_CANISTER_THRESHOLD_VERDICT = (
    "8P00_ATM_8P106_BAR_ABS_PASSES_36H_NOMINAL_65UM_FROZEN_32X32X28_ONLY_WHILE_LITERAL_8P00_BAR_ABS_FAILS_36H_ON_47P955ML"
)
EXPECTED_WS7_THYMOGLOBULINE_REGIMEN_ID = (
    "OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD"
)
EXPECTED_OSH2B_3SITE_HOLD_STATUS = "HELD_OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY"
EXPECTED_SECOND_DUAL_TRIGGER_HOLD_STATUS = (
    "HELD_PENDING_SEPARATELY_ATTRIBUTABLE_SECOND_AND_DUAL_TRIGGER_EVALUATOR_PATH"
)
EXPECTED_ICASP8_EFFECTOR_HOLD_STATUS = (
    "HELD_PENDING_ICASP8_EFFECTOR_MEASUREMENT_CONTRACT_AND_SAME_BANK_VALIDATION"
)
EXPECTED_G49_03_STAGE0_HOLD_STATUS = (
    "HELD_PENDING_STAGE0_RECOVERY_BACKGROUND_JOINT_COVERAGE_AND_ENDPOINT_QUALIFICATION"
)
EXPECTED_G49_03_SNV_HOLD_STATUS = (
    "HELD_OUTSIDE_INDEL_ENDPOINT_PENDING_DEDICATED_SNV_COUNTED_ENDPOINT_AND_LOT_RULE"
)
EXPECTED_EP2225331B1_HOLD_STATUS = (
    "UNRESOLVED_PENDING_OPERATIVE_CLAIM1_RETRIEVAL_AND_WRITTEN_GATE46_COUNSEL_REVIEW"
)
EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS = "UPSTREAM_CHECK_NOT_REPLAYED_FROM_EXCERPT_ONLY"

EXPECTED_OPENTRACK_31_BINDINGS: dict[str, tuple[str, str]] = {
    "t2v2E0Exact": ("track2V2BaselineE0ModularPct", "toFixed(2)"),
    "t2v2NoPdl1Exact": ("track2V2CounterfactualNoPdl1PreG48ModularPct", "toFixed(2)"),
    "t2v2Core3ArmZdExact": ("track2V2EarnedCore3ArmZeroDrugModularPct", "toFixed(2)"),
    "t2v2Core3ArmZdWhole": ("track2V2EarnedCore3ArmZeroDrugModularPct", "wholePercent"),
    "t2v2Core3ArmZdLockExact": ("track2V2EarnedCore3ArmZeroDrugLockedPct", "toFixed(2)"),
    "t2v2Core3ArmZdPhi025Exact": ("track2V2EarnedCore3ArmZeroDrugPhi025ModularPct", "toFixed(2)"),
    "t2v2NoX2ArmZdExact": ("track2V2EarnedCore2ArmNoXZeroDrugModularPct", "toFixed(2)"),
    "t2v2G28a3ArmZdExact": ("track2V2EarnedGate28A3ArmZeroDrugModularPct", "toFixed(2)"),
    "t2v2G28a3ArmZdPhi025Exact": ("track2V2EarnedGate28A3ArmZeroDrugPhi025ModularPct", "toFixed(2)"),
    "t2v2Core3ArmAtgExact": ("track2V2EarnedCore3ArmMeldAtgModularPct", "toFixed(2)"),
    "t2v2G28a3ArmAtgExact": ("track2V2EarnedGate28A3ArmMeldAtgModularPct", "toFixed(2)"),
    "t2v2Core3ArmAtgAeExact": ("track2V2EarnedCore3ArmMeldAtgAeDownsideModularPct", "toFixed(2)"),
    "t2v2G28a3ArmAtgAeExact": ("track2V2EarnedGate28A3ArmMeldAtgAeDownsideModularPct", "toFixed(2)"),
    "t2v2Core3ArmAtgPhi025Exact": ("track2V2EarnedCore3ArmMeldAtgPhi025ModularPct", "toFixed(2)"),
    "t2v2Core3ArmAtgAePhi025Exact": ("track2V2EarnedCore3ArmMeldAtgAeDownsidePhi025Pct", "toFixed(2)"),
    "t2v2G28a3ArmAtgPhi025Exact": ("track2V2EarnedGate28A3ArmMeldAtgPhi025ModularPct", "toFixed(2)"),
    "t2v2G28a3ArmAtgAePhi025Exact": ("track2V2EarnedGate28A3ArmMeldAtgAeDownsidePhi025Pct", "toFixed(2)"),
    "t2v2Staged5ArmZdExact": ("track2V2Staged5ArmZeroDrugModularPct", "toFixed(2)"),
    "t2v2Staged5ArmZdWhole": ("track2V2Staged5ArmZeroDrugModularPct", "wholePercent"),
    "t2v2Staged5ArmZdLockExact": ("track2V2Staged5ArmZeroDrugLockedPct", "toFixed(2)"),
    "t2v2Staged5ArmZdPhi025Exact": ("track2V2Staged5ArmZeroDrugPhi025ModularPct", "toFixed(2)"),
    "t2v2G28a5ArmZdExact": ("track2V2StagedGate28A5ArmZeroDrugModularPct", "toFixed(2)"),
    "t2v2G28a5ArmZdPhi025Exact": ("track2V2StagedGate28A5ArmZeroDrugPhi025ModularPct", "toFixed(2)"),
    "t2v2Staged5ArmAtgExact": ("track2V2Staged5ArmMeldAtgModularPct", "toFixed(2)"),
    "t2v2G28a5ArmAtgExact": ("track2V2StagedGate28A5ArmMeldAtgModularPct", "toFixed(2)"),
    "t2v2Staged5ArmAtgAeExact": ("track2V2Staged5ArmMeldAtgAeDownsideModularPct", "toFixed(2)"),
    "t2v2G28a5ArmAtgAeExact": ("track2V2StagedGate28A5ArmMeldAtgAeDownsideModularPct", "toFixed(2)"),
    "t2v2Staged5ArmAtgPhi025Exact": ("track2V2Staged5ArmMeldAtgPhi025ModularPct", "toFixed(2)"),
    "t2v2Staged5ArmAtgAePhi025Exact": ("track2V2Staged5ArmMeldAtgAeDownsidePhi025Pct", "toFixed(2)"),
    "t2v2G28a5ArmAtgPhi025Exact": ("track2V2StagedGate28A5ArmMeldAtgPhi025ModularPct", "toFixed(2)"),
    "t2v2G28a5ArmAtgAePhi025Exact": ("track2V2StagedGate28A5ArmMeldAtgAeDownsidePhi025Pct", "toFixed(2)"),
}
EXPECTED_OSH1_UCSC_WINDOW_SHA256 = "6c22660f7c4800b81bda7e4df1feef7163617f19edbd8931475999cebde03518"
EXPECTED_OSH2_UCSC_WINDOW_SHA256 = "c839b61d9f75841ed6877968172fa6111e135412f47b5af29ebcd7d37031f4bc"
EXPECTED_INSULATOR_L_SHA256 = "1af176b409cd5261550a70c56059b93f1897be6f6aa763b025d45ca7f5bc2b9a"
EXPECTED_INSULATOR_R_SHA256 = "e0d97f8ddfb9ebc7870b06e1b6099a8d67ce2285e20b22b2d5eaaa6f6d51eda3"
EXPECTED_SWITCH2_C_AA_SHA256 = "55bb4c198d21233e109be2ffa75593d42c704710b175351c72f3e68795d63314"
EXPECTED_SWITCH2_D_AA_SHA256 = "b3f552069a7a717c00902707a00f76a566887dedae14295ce99ca90cc0b32673"

EXPECTED_WS3_PUBLIC_TOP_KEYS: frozenset[str] = frozenset(
    {
        "schema_version",
        "license",
        "genome_build",
        "rule_c3_quarantine_notice",
        "us11788101_source_table_correction",
        "diploid_phased_genotype_map",
        "safe_harbors",
        "pd4_insulators",
        "wo2015138852_excluded_seq_ids_1_to_9",
        "us11788101_table3_all_37_loci_grch38",
        "locked_donors_7_plus_1_backup",
        "ws5a_frozen_switch2_verification",
    }
)

EXPECTED_RENDER_EXEMPT_8_DOCS: tuple[str, ...] = (
    "IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md",
    "IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
    "IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
    "IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md",
    "DEC_155_156_ENTRIES.md",
    "DEC_157_158_ENTRIES.md",
    "WS7_PORTFOLIO_VERIFIER_REPORT.md",
    "WEBSITE_TRACK2_V2_DELTA_SPEC.md",
)

EXPECTED_FIVE_ARM_NAMES: frozenset[str] = frozenset(
    {"D-Open-v2", "X-Open-v2", "O-Null-v2", "O-miR-Open", "Arm-Z-Open-EP"}
)

EXPECTED_MANIFEST_15_TRACKED_ARTIFACTS: tuple[str, ...] = (
    "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md",
    "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
    "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
    "docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md",
    "docs/DEC_155_156_ENTRIES.md",
    "docs/DEC_157_158_ENTRIES.md",
    "docs/WEBSITE_TRACK2_V2_DELTA_SPEC.md",
    "docs/WS7_PORTFOLIO_VERIFIER_REPORT.md",
    "scripts/verify_track2_v2_open80.py",
    "scripts/verify_iip0073_0076_wave.py",
    "data/extracted/ws7_open80_receipt.json",
    "data/extracted/receipt_iip0073_0076_wave.json",
    "data/extracted/ws3_public_section9p1_metadata.json",
    "data/extracted/ws6_4a_openv3_results.json",
    "data/extracted/pubmed_14_verified_esummary.json",
)

INSTALLED_TO_STAGING_PIN_MAP: dict[str, str] = {
    "docs/WS7_PORTFOLIO_VERIFIER_REPORT.md": "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md",
    "scripts/verify_track2_v2_open80.py": "ws7_portfolio_verifier/verify_track2_v2_open80.py",
    "data/extracted/ws7_open80_receipt.json": "ws7_portfolio_verifier/ws7_open80_receipt.json",
    "data/extracted/ws3_public_section9p1_metadata.json": "iip_wave_drafts/ws3_public_section9p1_metadata.json",
    "data/extracted/ws6_4a_openv3_results.json": "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json",
    "data/extracted/pubmed_14_verified_esummary.json": "iip_wave_drafts/pubmed_14_verified_esummary.json",
}

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "AGT": "S", "AGC": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

DNA_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


# ---------------------------------------------------------------------------
# Core Fail-Closed Utilities, Strict Lossless JSON, & Hashing
# ---------------------------------------------------------------------------

def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED WAVE VERIFIER ERROR: {msg}")


def _reject_duplicate_keys_hook(pairs: Sequence[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"DUPLICATE_JSON_KEY:{k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"NONFINITE_JSON_CONSTANT:{token!r}")


def strict_json_loads(raw: bytes | str) -> Any:
    text = raw.decode("utf-8") if isinstance(raw, bytes) else raw
    return json.loads(
        text,
        object_pairs_hook=_reject_duplicate_keys_hook,
        parse_constant=_reject_nonfinite_constant,
    )


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8"))


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(
        obj,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
        allow_nan=False,
    ).encode("utf-8")


def render_canonical_receipt_bytes(receipt: Mapping[str, Any]) -> bytes:
    return (
        json.dumps(
            receipt,
            indent=2,
            sort_keys=True,
            ensure_ascii=True,
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")


def check_lf_only_utf8(raw: bytes, filename: str) -> str:
    require(b"\r" not in raw, f"CRLF_OR_CR_DETECTED:{filename}")
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise RuntimeError(f"INVALID_UTF8:{filename}:{exc}") from exc


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1]


def translate_cds_dna(dna: str) -> str:
    s = dna.strip().upper()
    require(len(s) % 3 == 0 and len(s) >= 6, f"CDS length not divisible by 3: {len(s)}")
    aa_chars: list[str] = []
    for i in range(0, len(s), 3):
        codon = s[i : i + 3]
        require(codon in CODON_TABLE, f"Invalid codon {codon!r} at nt {i + 1}")
        aa_chars.append(CODON_TABLE[codon])
    aa = "".join(aa_chars)
    require(aa.endswith("*"), "CDS missing terminal stop codon")
    body = aa[:-1]
    require("*" not in body, "Premature internal stop codon detected in CDS")
    return body


def max_homopolymer_run(seq: str) -> int:
    if not seq:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def verify_receipt_payload_integrity(
    existing: Any,
    expected_receipt: Mapping[str, Any],
    *,
    raw_disk_bytes: bytes | None = None,
) -> None:
    require(isinstance(existing, dict), "Receipt must be a JSON object")
    claimed_sha = existing.get("portable_payload_sha256")
    require(
        isinstance(claimed_sha, str)
        and len(claimed_sha) == 64
        and all(c in "0123456789abcdef" for c in claimed_sha),
        f"RECEIPT_INVALID_SHA256:{claimed_sha!r}",
    )
    disk_body = {k: v for k, v in existing.items() if k != "portable_payload_sha256"}
    recomputed_disk_sha = sha256_bytes(canonical_json_bytes(disk_body))
    require(
        recomputed_disk_sha == claimed_sha,
        f"RECEIPT_PAYLOAD_TAMPER_DETECTED: body={recomputed_disk_sha} != claimed={claimed_sha}",
    )
    require(
        claimed_sha == expected_receipt["portable_payload_sha256"],
        f"RECEIPT_SHA256_MISMATCH: disk={claimed_sha} != expected={expected_receipt['portable_payload_sha256']}",
    )
    require(
        existing == expected_receipt,
        "RECEIPT_BODY_MISMATCH: parsed receipt differs from recomputed receipt",
    )
    if raw_disk_bytes is not None:
        expected_bytes = render_canonical_receipt_bytes(expected_receipt)
        require(
            raw_disk_bytes == expected_bytes,
            "RECEIPT_BYTE_DRIFT_DETECTED: disk bytes differ from canonical LF JSON bytes",
        )


def ast_audit_python_file_list(py_files: Sequence[Path], base_dir: Path) -> dict[str, Any]:
    files_sorted = sorted(py_files)
    require(len(files_sorted) >= 1, f"No Python files provided for AST audit under {base_dir.name}")
    stdlib_names: frozenset[str] = (
        frozenset(sys.stdlib_module_names) | {"__future__"}
        if hasattr(sys, "stdlib_module_names")
        else PURE_STDLIB_ALLOWLIST
    )
    audited: list[dict[str, Any]] = []
    total_asserts = 0
    total_bare_excepts = 0
    for p in files_sorted:
        require(p.is_file(), f"Missing Python script for AST audit: {p.name}")
        raw = p.read_bytes()
        rel = p.relative_to(base_dir).as_posix()
        src = check_lf_only_utf8(raw, rel)
        tree = ast.parse(src, filename=p.name)
        n_assert = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
        n_bare = sum(
            1 for node in ast.walk(tree)
            if isinstance(node, ast.ExceptHandler) and node.type is None
        )
        non_stdlib: list[str] = []
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top = alias.name.split(".")[0]
                    if top not in stdlib_names:
                        non_stdlib.append(top)
            elif isinstance(node, ast.ImportFrom):
                if node.level > 0 or node.module is None:
                    non_stdlib.append("<relative>")
                else:
                    top = node.module.split(".")[0]
                    if top not in stdlib_names:
                        non_stdlib.append(top)
        require(n_assert == 0, f"AST_ASSERT_FORBIDDEN:{p.name}:{n_assert}")
        require(n_bare == 0, f"BARE_EXCEPT_FORBIDDEN:{p.name}:{n_bare}")
        require(len(non_stdlib) == 0, f"NON_STDLIB_IMPORT_FORBIDDEN:{p.name}:{sorted(set(non_stdlib))}")
        total_asserts += n_assert
        total_bare_excepts += n_bare
        audited.append(
            {
                "repo_relative_path": rel,
                "sha256": sha256_bytes(raw),
                "ast_assert_nodes": n_assert,
                "bare_except_nodes": n_bare,
                "pure_stdlib_only": True,
            }
        )
    return {
        "scripts_audited": audited,
        "total_ast_assert_nodes": total_asserts,
        "total_bare_except_nodes": total_bare_excepts,
        "zero_assert_and_zero_bare_except": (total_asserts == 0 and total_bare_excepts == 0),
        "all_scripts_pure_stdlib_only": True,
    }


def ast_audit_python_files(directory: Path) -> dict[str, Any]:
    py_files = sorted(directory.rglob("*.py"))
    return ast_audit_python_file_list(py_files, directory.parent)


# ---------------------------------------------------------------------------
# Gate W2 & Gate W3 Scanners (ZERO Protected-Derived AG2 Fingerprints or PII)
# ---------------------------------------------------------------------------

def _build_rule_c3_patterns() -> tuple[tuple[str, re.Pattern[str]], ...]:
    """
    Build compiled public Rule C3 modality/API/field regexes.
    ZERO raw AlphaGenome 2 numbers and ZERO protected-derived salted hashes exist anywhere
    in this public verifier; exact raw-value checking runs strictly in private R&D
    `ws3_alphagenome2_safe_harbors/private_rule_c3_prepub_audit.py`.
    """
    j = "".join
    u = "_".join
    specs: tuple[tuple[str, str, int], ...] = (
        ("mod_rna", r"\b" + u(("RNA", "SEQ")) + r"\b", re.I),
        ("mod_sc_expr", r"\b" + u(("SC", "GENE", "EXPRESSION")) + r"\b", re.I),
        ("mod_meth_bs", r"\b" + j(("WG", "BS")) + r"\b", re.I),
        ("mod_chip_tf", r"\b" + u(("CHIP", "TF")) + r"\b", re.I),
        ("mod_chip_hist", r"\b" + u(("CHIP", "HISTONE")) + r"\b", re.I),
        ("mod_contact", r"\b" + u(("CONTACT", "MAPS")) + r"\b", re.I),
        ("mod_sp_sites", r"\b" + u(("SPLICE", "SITES")) + r"\b", re.I),
        ("mod_sp_usage", r"\b" + u(("SPLICE", "SITE", "USAGE")) + r"\b", re.I),
        ("mod_sp_junc", r"\b" + u(("SPLICE", "JUNCTIONS")) + r"\b", re.I),
        ("api_sv", r"\b" + u(("score", "variants")) + r"\b", re.I),
        ("api_ps", r"\b" + u(("predict", "sequence")) + r"\b", re.I),
        ("api_sdk_ver", r"\b" + u(("alphagenome", "sdk", "version")) + r"\b", re.I),
        ("api_model", r"\b" + u(("alphagenome", "api", "model")) + r"\b", re.I),
        ("key_ag2_raw", r"\b" + u(("ag2", "raw")) + r"\b", re.I),
        ("key_ag_score", r"\b" + u(("alphagenome", "score")) + r"\b", re.I),
        ("key_sp_delta", r"\b" + u(("splice", "site", "delta")) + r"\b", re.I),
        ("key_rna_lfc", r"\b" + u(("rna", "seq", "log2fc")) + r"\b", re.I),
        ("key_cage_d", r"\b" + u(("cage", "delta")) + r"\b", re.I),
        ("key_dnase_d", r"\b" + u(("dnase", "delta")) + r"\b", re.I),
        ("key_atac_d", r"\b" + u(("atac", "delta")) + r"\b", re.I),
        ("key_cm_delta", r"\b" + u(("contact", "map", "delta")) + r"\b", re.I),
        ("key_raw_preds", r"\b" + u(("raw", "alphagenome", "predictions")) + r"\b", re.I),
        ("met_direct_ps", r"\b" + u(("direct", "ps")) + r"\b", re.I),
        ("met_cm_d", r"\b" + u(("CM", "d")) + r"\b", re.I),
        ("met_max_lfc", j(("max", r"\s*\|", "LFC", r"\|")), re.I),
        ("met_max_abs_lfc", r"\b" + u(("max", "abs", "lfc")) + r"\b", re.I),
        ("met_endj", r"\b" + j(("end", "J")) + r"\b", re.I),
        ("met_pred_rna", r"\b" + u(("pred", "rna")) + r"\b", re.I),
        ("met_bdelta", u(("3d", "boundary", "delta")), re.I),
        ("met_bdelta_field", r"\b" + u(("boundary", "delta")) + r"\b", re.I),
        ("met_delta_wt", r"\b" + u(("delta", "pct", "vs", "wt")) + r"\b", re.I),
        ("met_ctcf_lmax", r"\b" + u(("ctcf", "left", "max")) + r"\b", re.I),
        ("met_rad21_lmax", r"\b" + u(("rad21", "left", "max")) + r"\b", re.I),
        ("met_cds_polya", r"\b" + u(("cds", "rna", "polya")) + r"\b", re.I),
        ("met_vtcn1_polya", r"\b" + u(("vtcn1", "cds", "rna", "polya")) + r"\b", re.I),
        ("met_cds_meth", r"\b" + u(("cds", j(("wg", "bs")), "mean")) + r"\b", re.I),
        ("met_int_sp_prob", r"\b" + u(("max", "internal", "splice", "prob")) + r"\b", re.I),
        ("met_int_sp_use", r"\b" + u(("max", "internal", "splice", "usage")) + r"\b", re.I),
        ("met_readthrough", r"\b" + u(("downstream", "1p5kb", "readthrough")) + r"\b", re.I),
        ("met_cm_diamond", r"\b" + u(("contact", "map", "diamond", "8bins")) + r"\b", re.I),
    )
    return tuple((name, re.compile(pat, flags)) for name, pat, flags in specs)


RULE_C3_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = _build_rule_c3_patterns()

FORBIDDEN_WS3_PUBLIC_JSON_KEY_SUBSTRINGS: tuple[str, ...] = (
    "".join(("alpha", "genome")),
    "_".join(("ag2", "")),
    "_".join(("rna", "seq")),
    "_".join(("sc", "gene")),
    "".join(("wg", "bs")),
    "_".join(("chip", "tf")),
    "_".join(("chip", "histone")),
    "_".join(("contact", "map")),
    "_".join(("splice", "site")),
    "_".join(("splice", "junction")),
    "_".join(("boundary", "delta")),
    "_".join(("delta", "pct", "vs", "wt")),
    "_".join(("ctcf", "left", "max")),
    "_".join(("rad21", "left", "max")),
    "_".join(("pred", "rna")),
    "_".join(("direct", "ps")),
    "_".join(("cage", "delta")),
    "_".join(("dnase", "delta")),
    "_".join(("atac", "delta")),
    "_".join(("max", "abs", "lfc")),
)


def scan_rule_c3_leaks(text: str, filename: str) -> list[dict[str, Any]]:
    """Public Rule C3 modality/API/field scanner (ZERO protected-derived hashes or AG2 numbers)."""
    hits: list[dict[str, Any]] = []
    for rule_name, rx in RULE_C3_PATTERNS:
        for m in rx.finditer(text):
            line_no = text.count("\n", 0, m.start()) + 1
            hits.append(
                {
                    "file": filename,
                    "line": line_no,
                    "rule": rule_name,
                }
            )
    return hits


FORBIDDEN_PRIVATE_HASH_KEY_NAME = "_".join(("private", "quarantined", "source", "sha256"))
FORBIDDEN_PRIVATE_HASH_KEY_RE = re.compile(
    r"(?:quarantin.*sha256|private.*sha256|sha256.*quarantin|sha256.*private)",
    re.I,
)
QUARANTINED_ROW_MARKER_RE = re.compile(r"QUARANTINED_PRIVATE_RND|ws3_pd4_final_lock", re.I)
HEX64_RE = re.compile(r"(?<![0-9a-fA-F])[0-9a-fA-F]{64}(?![0-9a-fA-F])")
ABBR_HEX_RE = re.compile(r"(?<![0-9a-fA-F])[0-9a-fA-F]{8,16}\.\.\.")


def collect_local_quarantined_ws3_digests(track2_root: Path) -> tuple[str, ...]:
    """
    Dynamically compute SHA-256 digests of local quarantined private WS3 files ONLY when
    `ws3_alphagenome2_safe_harbors/` exists in staging mode. Digests live strictly in
    ephemeral memory to reject any accidental appearance across public files and are NEVER
    hardcoded in this verifier or serialized into any receipt.
    """
    priv_dir = track2_root / OPTIONAL_PRIVATE_WS3_DIR_REL
    if not priv_dir.is_dir():
        return ()
    digests: set[str] = set()
    for p in sorted(priv_dir.rglob("*")):
        if not p.is_file():
            continue
        if p.name == "__pycache__" or p.suffix == ".pyc":
            continue
        digests.add(sha256_bytes(p.read_bytes()))
    return tuple(sorted(digests))


def scan_quarantined_private_fingerprints(
    texts_by_file: Mapping[str, str],
    *,
    quarantined_digests: Sequence[str] = (),
) -> list[dict[str, Any]]:
    """
    Fail-closed public scanner enforcing ZERO private quarantined WS3 archive fingerprints:
      1. Rejects the retired private-source hash key name anywhere in public files.
      2. When local private WS3 archive digests are supplied dynamically in staging mode,
         rejects any full 64-hex digest OR abbreviated `xxxxxxxx...` prefix in any public file.
      3. In BOTH staged and installed modes (requiring zero private files on disk), rejects
         any Markdown table row mentioning `QUARANTINED_PRIVATE_RND` or `ws3_pd4_final_lock`
         that carries ANY 64-hex SHA-256 digest or abbreviated hex hash.
    """
    norm_digests = tuple(
        d.lower() for d in quarantined_digests
        if isinstance(d, str) and len(d) == 64 and all(c in "0123456789abcdefABCDEF" for c in d)
    )
    abbr_rxs = tuple(
        re.compile(rf"(?<![0-9a-f]){re.escape(d[:8])}[0-9a-f]{{0,8}}\.\.\.")
        for d in norm_digests
    )
    hits: list[dict[str, Any]] = []
    for fname in sorted(texts_by_file.keys()):
        txt = texts_by_file[fname]
        txt_low = txt.lower()
        if FORBIDDEN_PRIVATE_HASH_KEY_NAME in txt_low:
            idx = txt_low.index(FORBIDDEN_PRIVATE_HASH_KEY_NAME)
            hits.append(
                {
                    "file": fname,
                    "line": txt.count("\n", 0, idx) + 1,
                    "rule": "forbidden_private_quarantined_hash_key",
                }
            )
        for d, arx in zip(norm_digests, abbr_rxs):
            pos = txt_low.find(d)
            if pos != -1:
                hits.append(
                    {
                        "file": fname,
                        "line": txt.count("\n", 0, pos) + 1,
                        "rule": "quarantined_private_archive_sha256_leaked",
                    }
                )
            m_ab = arx.search(txt_low)
            if m_ab is not None:
                hits.append(
                    {
                        "file": fname,
                        "line": txt.count("\n", 0, m_ab.start()) + 1,
                        "rule": "quarantined_private_archive_abbr_hash_leaked",
                    }
                )
        ws3_pub_pin = EXPECTED_PINNED_SHA256["iip_wave_drafts/ws3_public_section9p1_metadata.json"].lower()
        for line_no, ln in enumerate(txt.splitlines(), 1):
            if ln.lstrip().startswith("|") and QUARANTINED_ROW_MARKER_RE.search(ln) is not None:
                row_hex64 = [h.lower() for h in HEX64_RE.findall(ln)]
                row_abbr = [a.lower().rstrip(".") for a in ABBR_HEX_RE.findall(ln)]
                if not row_hex64 and not row_abbr:
                    continue
                is_clean_public_ws3_row = (
                    "quarantined_private_rnd" not in ln.lower()
                    and "ws3_public_section9p1_metadata.json" in ln
                    and all(h == ws3_pub_pin for h in row_hex64)
                    and all(ws3_pub_pin.startswith(a) for a in row_abbr)
                )
                if not is_clean_public_ws3_row:
                    hits.append(
                        {
                            "file": fname,
                            "line": line_no,
                            "rule": "quarantined_markdown_table_row_contains_hash",
                        }
                    )
    return hits


def audit_ws3_public_json_rule_c3_schema(ws3_public_doc: Any) -> dict[str, Any]:
    """
    Fail-closed JSON-tree schema validation proving `ws3_public_section9p1_metadata.json`
    contains ONLY the 12 deterministic public-provenance top-level keys, ZERO AlphaGenome 2
    numeric keys, and ZERO private/quarantined archive SHA-256 fingerprint keys.
    """
    require(isinstance(ws3_public_doc, dict), "ws3_public_section9p1_metadata.json must be a JSON object")
    require(
        FORBIDDEN_PRIVATE_HASH_KEY_NAME not in ws3_public_doc,
        "WS3_PUBLIC_FORBIDDEN_PRIVATE_QUARANTINED_HASH_KEY_PRESENT",
    )
    extra_top = sorted(set(ws3_public_doc.keys()) - EXPECTED_WS3_PUBLIC_TOP_KEYS)
    missing_top = sorted(EXPECTED_WS3_PUBLIC_TOP_KEYS - set(ws3_public_doc.keys()))
    require(len(extra_top) == 0, f"WS3_PUBLIC_UNEXPECTED_TOP_KEYS:{extra_top}")
    require(len(missing_top) == 0, f"WS3_PUBLIC_MISSING_TOP_KEYS:{missing_top}")
    require(len(ws3_public_doc) == 12, f"WS3_PUBLIC_EXPECTED_12_TOP_KEYS:{len(ws3_public_doc)}")

    bad_keys: list[str] = []
    bad_private_hash_keys: list[str] = []
    total_keys_checked = 0

    def _walk(obj: Any, path: str) -> None:
        nonlocal total_keys_checked
        if isinstance(obj, dict):
            for k, v in obj.items():
                total_keys_checked += 1
                kl = str(k).lower()
                cur_path = f"{path}.{k}" if path else str(k)
                if any(sub in kl for sub in FORBIDDEN_WS3_PUBLIC_JSON_KEY_SUBSTRINGS):
                    bad_keys.append(cur_path)
                if kl == FORBIDDEN_PRIVATE_HASH_KEY_NAME or FORBIDDEN_PRIVATE_HASH_KEY_RE.search(kl) is not None:
                    bad_private_hash_keys.append(cur_path)
                _walk(v, cur_path)
        elif isinstance(obj, list):
            for idx, item in enumerate(obj):
                _walk(item, f"{path}[{idx}]")

    _walk(ws3_public_doc, "")
    require(len(bad_keys) == 0, f"WS3_PUBLIC_FORBIDDEN_AG2_JSON_KEYS:{bad_keys[:5]}")
    require(len(bad_private_hash_keys) == 0, f"WS3_PUBLIC_FORBIDDEN_PRIVATE_HASH_KEYS:{bad_private_hash_keys[:5]}")
    return {
        "top_level_keys_match_allowlist": True,
        "top_level_key_count": len(ws3_public_doc),
        "total_json_keys_audited": total_keys_checked,
        "forbidden_ag2_json_keys_found": 0,
        "forbidden_private_hash_keys_found": 0,
    }


EXPORT_GUARD_SALT = b"openislet-export-guard-v1:"
# Irreversible salted SHA-256 64-bit personal-name guard (not derived from any AG2 data)
SURNAME_GUARD_SPECS: tuple[tuple[int, str], ...] = ((8, "f4359ee3e3f430a4"),)
ALPHA_RUN_RE = re.compile(r"[A-Za-z]{4,}")


def _salted_guard_digest16(token: str) -> str:
    return hashlib.sha256(EXPORT_GUARD_SALT + token.lower().encode("ascii")).hexdigest()[:16]


def _build_export_leak_patterns() -> tuple[tuple[str, re.Pattern[str]], ...]:
    """Build portable export leak patterns with ZERO embedded credentials, PII, or private hostnames."""
    slash = chr(47)
    bslash = chr(92)
    tilde = chr(126)
    users_mac = slash + "Users" + slash + r"[^\s'\"`),]+"
    users_lin = slash + "home" + slash + r"[A-Za-z0-9._-]+" + slash
    users_win = r"[A-Za-z]:" + bslash + bslash + "Users" + bslash + bslash + r"[^\s'\"`),]+"
    agent_tmp_tok = "".join(("cl", "aude"))
    priv_tmp = slash + "private" + slash + "tmp" + slash + agent_tmp_tok
    home_dirs = (
        tilde
        + slash
        + "(?:"
        + "|".join(
            (
                "Library",
                "Developer",
                "Downloads",
                "Desktop",
                "Documents",
                r"\." + "".join(("gem", "ini")),
                r"\." + agent_tmp_tok,
            )
        )
        + r")\b"
    )
    file_uri = "://".join(("file", ""))
    cgnat_ip = r"(?<![0-9.])100\.(?:6[4-9]|[7-9]\d|1[01]\d|12[0-7])\.\d{1,3}\.\d{1,3}(?![0-9.])"
    secret_tok = "|".join(
        (
            "-".join(("sk", "ant", "")),
            "".join(("gh", "[pousr]", "_")),
            "_".join(("github", "pat", "")),
            "".join(("AI", "za")),
            " ".join(("-----BEGIN", "[A-Z ]*PRIVATE", "KEY-----")),
        )
    )
    return (
        ("local_user_path", re.compile("|".join((users_mac, users_lin, users_win, priv_tmp, home_dirs)))),
        ("file_uri", re.compile(re.escape(file_uri) + r"[^\s'\"`<>)]+", re.I)),
        ("cgnat_private_ip", re.compile(cgnat_ip)),
        ("secret_token", re.compile(secret_tok)),
    )


EXPORT_LEAK_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = _build_export_leak_patterns()
ALLOWED_EMAIL_DOMAIN_RE = re.compile(
    r"(^|\.)openislet\.org$|^example\.(com|org|net)$|^users\.noreply\.github\.com$|^anthropic\.com$",
    re.I,
)
EMAIL_RE = re.compile(r"[\w.+-]+@((?:[\w-]+\.)+[a-z]{2,})", re.I)
HALLUCINATED_PMID_RE = re.compile(
    r"(?:PMID[:\s#]*)?(?:"
    + "".join(("1915", "5348"))
    + "|"
    + "".join(("1152", "8395"))
    + "|"
    + "".join(("1743", "0758"))
    + r")\b",
    re.I,
)
PMID_CITATION_RE = re.compile(r"PMID[:\s#]*(\d{7,8})\b", re.I)


def resolve_website_root(
    explicit_website_root: Path | None,
    default_website_root: Path | None,
    *,
    require_live_astro: bool = False,
) -> Path | None:
    """
    Fail-closed resolution of --website-root.
    In default portable mode (require_live_astro=False), ONLY `scripts/export/export-public.mjs`
    is required; live Astro components are NEVER read unless `--check-live-website` is requested.
    """
    required_rel: tuple[Path, ...] = (
        (
            Path("scripts/export/export-public.mjs"),
            Path("src/components/Odds.astro"),
            Path("src/components/OpenTrack.astro"),
        )
        if require_live_astro
        else (Path("scripts/export/export-public.mjs"),)
    )
    if explicit_website_root is not None:
        require(
            explicit_website_root.is_dir(),
            f"WEBSITE_ROOT_NOT_FOUND: explicit --website-root does not exist: {explicit_website_root.name}",
        )
        for rel in required_rel:
            require(
                (explicit_website_root / rel).is_file(),
                f"WEBSITE_ROOT_INCOMPLETE: missing {rel.as_posix()} inside explicit --website-root",
            )
        return explicit_website_root
    if default_website_root is not None and default_website_root.is_dir():
        for rel in required_rel:
            if not (default_website_root / rel).is_file():
                require(
                    not require_live_astro,
                    f"WEBSITE_ROOT_INCOMPLETE: default website checkout missing {rel.as_posix()}",
                )
                return None
        return default_website_root
    require(
        not require_live_astro,
        "LIVE_WEBSITE_CHECK_REQUESTED_BUT_WEBSITE_ROOT_ABSENT",
    )
    return None


def load_live_export_public_leaks(
    website_root: Path | None,
) -> tuple[tuple[str, re.Pattern[str], bool], ...]:
    """Load live export-public.mjs LEAKS regexes read-only in memory (fail-closed if website_root is set)."""
    if website_root is None:
        return ()
    exp_path = website_root / "scripts" / "export" / "export-public.mjs"
    require(exp_path.is_file(), "Missing scripts/export/export-public.mjs inside website_root")
    src = exp_path.read_text(encoding="utf-8")
    m_block = re.search(r"const LEAKS = \[([\s\S]*?)\n\];", src)
    require(m_block is not None, "Could not parse const LEAKS block in live export-public.mjs")
    block = m_block.group(1) if m_block is not None else ""
    rule_re = re.compile(
        r"\{\s*name:\s*'([^']+)',\s*re:\s*/((?:\\.|\[(?:\\.|[^\]\n])*\]|[^/\\\n])+)/([gimsuy]*)",
        re.M,
    )
    compiled: list[tuple[str, re.Pattern[str], bool]] = []
    for name, pat, flags in rule_re.findall(block):
        fl = re.I if "i" in flags else 0
        rx = re.compile(pat.replace(r"\/", "/"), fl)
        is_email = name == "personal email"
        compiled.append((f"export_public_mjs:{name}", rx, is_email))
    require(len(compiled) >= 10, f"Expected >= 10 live export-public.mjs LEAKS rules, parsed {len(compiled)}")
    return tuple(compiled)


def check_hallucinated_pmids(text: str, filename: str) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    for m in HALLUCINATED_PMID_RE.finditer(text):
        line_no = text.count("\n", 0, m.start()) + 1
        hits.append({"file": filename, "line": line_no, "rule": "hallucinated_pmid"})
    return hits


def validate_pubmed_esummary_cache(cache_doc: Any) -> dict[str, dict[str, Any]]:
    """Fail-closed validation of the pinned 14-record NCBI PubMed ESummary cache."""
    require(isinstance(cache_doc, dict), "pubmed_14_verified_esummary.json must be a JSON object")
    require(
        cache_doc.get("schema") == "openislet_pubmed_esummary_cache_v1",
        f"Unexpected PubMed cache schema: {cache_doc.get('schema')!r}",
    )
    records = cache_doc.get("records")
    require(isinstance(records, dict) and len(records) == 14, "PubMed cache must contain exactly 14 records")
    require(int(cache_doc.get("pmids_count", -1)) == 14, "PubMed cache pmids_count != 14")
    validated: dict[str, dict[str, Any]] = {}
    for pmid_key, rec in records.items():
        require(isinstance(pmid_key, str) and pmid_key.isdigit() and len(pmid_key) in (7, 8), f"Invalid cache PMID key: {pmid_key!r}")
        require(not HALLUCINATED_PMID_RE.search(pmid_key), f"Denylisted PMID inside cache: {pmid_key!r}")
        require(isinstance(rec, dict), f"Cache record for {pmid_key} must be an object")
        require(str(rec.get("pmid", "")) == pmid_key, f"Cache pmid field mismatch for {pmid_key}")
        for req_str in ("title", "source", "pubdate"):
            val = rec.get(req_str)
            require(isinstance(val, str) and len(val.strip()) > 0, f"Cache record {pmid_key} missing non-empty {req_str}")
        authors = rec.get("authors")
        require(
            isinstance(authors, list) and len(authors) >= 1 and all(isinstance(a, str) and len(a.strip()) > 0 for a in authors),
            f"Cache record {pmid_key} missing non-empty authors list",
        )
        validated[pmid_key] = dict(rec)
    return validated


def audit_pmids_against_cache(
    texts_by_file: Mapping[str, str],
    cache_records: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    """
    Fail-closed PMID auditor: rejects BOTH denylisted hallucinated PMIDs AND any uncached
    or synthetic `PMID:XXXXXXXX` citation across all audited files.
    """
    cited_by_file: dict[str, list[str]] = {}
    all_cited: set[str] = set()
    uncached: list[dict[str, Any]] = []
    denylisted: list[dict[str, Any]] = []

    for fname in sorted(texts_by_file.keys()):
        txt = texts_by_file[fname]
        denylisted.extend(check_hallucinated_pmids(txt, fname))
        found_in_file: set[str] = set()
        for m in PMID_CITATION_RE.finditer(txt):
            pmid = m.group(1)
            found_in_file.add(pmid)
            all_cited.add(pmid)
            if pmid not in cache_records:
                line_no = txt.count("\n", 0, m.start()) + 1
                uncached.append({"file": fname, "line": line_no, "pmid": pmid})
        cited_by_file[fname] = sorted(found_in_file)

    require(len(denylisted) == 0, f"HALLUCINATED_PMID_DENYLIST_HIT:{denylisted[:5]}")
    require(len(uncached) == 0, f"UNCACHED_OR_SYNTHETIC_PMID_DETECTED:{uncached[:5]}")
    return {
        "pmid_verification_scope": "verified_against_pinned_ncbi_esummary_cache_14_records_plus_denylist",
        "cache_records_count": len(cache_records),
        "distinct_pmids_cited_count": len(all_cited),
        "distinct_pmids_cited": sorted(all_cited),
        "uncached_pmid_hits": 0,
        "denylisted_pmid_hits": 0,
        "cited_by_file": cited_by_file,
    }


def scan_export_leaks(
    text: str,
    filename: str,
    *,
    extra_live_rules: Sequence[tuple[str, re.Pattern[str], bool]] = (),
    extra_guard_specs: Sequence[tuple[int, str]] = (),
) -> list[dict[str, Any]]:
    """Isolated portable export LEAKS + irreversible surname guard + optional live export-public.mjs scanner."""
    hits: list[dict[str, Any]] = []
    for rule_name, rx in EXPORT_LEAK_PATTERNS:
        for m in rx.finditer(text):
            line_no = text.count("\n", 0, m.start()) + 1
            hits.append({"file": filename, "line": line_no, "rule": rule_name})
    for m in EMAIL_RE.finditer(text):
        domain = m.group(1)
        if not ALLOWED_EMAIL_DOMAIN_RE.search(domain):
            line_no = text.count("\n", 0, m.start()) + 1
            hits.append({"file": filename, "line": line_no, "rule": "personal_email"})

    guard_by_len: dict[int, set[str]] = {}
    for wlen, d16 in tuple(SURNAME_GUARD_SPECS) + tuple(extra_guard_specs):
        guard_by_len.setdefault(wlen, set()).add(d16)
    if guard_by_len:
        min_wlen = min(guard_by_len.keys())
        checked_words: dict[str, bool] = {}
        for m in ALPHA_RUN_RE.finditer(text):
            w = m.group(0).lower()
            if len(w) < min_wlen:
                continue
            matched = checked_words.get(w)
            if matched is None:
                matched = False
                for wlen, targets in guard_by_len.items():
                    if len(w) < wlen:
                        continue
                    for idx in range(len(w) - wlen + 1):
                        if _salted_guard_digest16(w[idx : idx + wlen]) in targets:
                            matched = True
                            break
                    if matched:
                        break
                checked_words[w] = matched
            if matched:
                line_no = text.count("\n", 0, m.start()) + 1
                hits.append({"file": filename, "line": line_no, "rule": "personal_surname_guard"})

    for rule_name, rx, is_email in extra_live_rules:
        for m in rx.finditer(text):
            if is_email:
                matched_str = m.group(0)
                if "@" in matched_str and ALLOWED_EMAIL_DOMAIN_RE.search(matched_str.split("@", 1)[1]):
                    continue
            line_no = text.count("\n", 0, m.start()) + 1
            hits.append({"file": filename, "line": line_no, "rule": rule_name})

    hits.extend(check_hallucinated_pmids(text, filename))
    return hits


# ---------------------------------------------------------------------------
# Gate W1: Live Read-Only Governance ID De-Collision, GY-041 Merge & PMID Cache
# ---------------------------------------------------------------------------

def check_governance_id_decollision(
    *,
    mode: str = "staged",
    live_max_iip: int,
    live_max_dec: int,
    live_max_gate: int,
    live_max_gy: int,
    live_max_offgrid_guard: int,
    proposed_iips: Sequence[int],
    proposed_decs: Sequence[int],
    proposed_gates: Sequence[int],
    proposed_gys: Sequence[int],
    proposed_offgrid_guards: Sequence[int],
    live_iip_set: set[int] | None = None,
    live_dec_set: set[int] | None = None,
    live_gate_set: set[int] | None = None,
    live_gy_set: set[int] | None = None,
    live_offgrid_set: set[int] | None = None,
    installed_iip_doc_counts: Mapping[int, int] | None = None,
    installed_dec_heading_counts: Mapping[int, int] | None = None,
) -> dict[str, Any]:
    require(mode in ("staged", "installed"), f"Unsupported mode: {mode!r}")
    if mode == "staged":
        require(live_max_iip <= 72, f"LIVE_IIP_COLLISION: live_max_iip={live_max_iip} > 72")
        require(live_max_dec <= 154, f"LIVE_DEC_COLLISION: live_max_dec={live_max_dec} > 154")
        require(live_max_gate <= 46, f"LIVE_GATE_COLLISION: live_max_gate={live_max_gate} > 46")
        require(live_max_gy <= 40, f"LIVE_GY_COLLISION: live_max_gy={live_max_gy} > 40")
        require(
            live_max_offgrid_guard <= 29,
            f"LIVE_OFFGRID_GUARD_COLLISION: live_max_offgrid_guard={live_max_offgrid_guard} > 29",
        )
        for n in proposed_iips:
            require(n > live_max_iip, f"PROPOSED_IIP_COLLISION: IIP-{n:04d} <= live max {live_max_iip}")
        for n in proposed_decs:
            require(n > live_max_dec, f"PROPOSED_DEC_COLLISION: DEC-{n} <= live max {live_max_dec}")
        for n in proposed_gates:
            require(n > live_max_gate, f"PROPOSED_GATE_COLLISION: GATE-{n} <= live max {live_max_gate}")
        for n in proposed_gys:
            require(n > live_max_gy, f"PROPOSED_GY_COLLISION: GY-{n:03d} <= live max {live_max_gy}")
        for n in proposed_offgrid_guards:
            require(
                n > live_max_offgrid_guard,
                f"PROPOSED_OFFGRID_GUARD_COLLISION: OFFGRID_GUARD_{n:03d} <= live max {live_max_offgrid_guard}",
            )
    else:
        iips = live_iip_set if live_iip_set is not None else set()
        decs = live_dec_set if live_dec_set is not None else set()
        gates = live_gate_set if live_gate_set is not None else set()
        gys = live_gy_set if live_gy_set is not None else set()
        ogs = live_offgrid_set if live_offgrid_set is not None else set()
        for n in proposed_iips:
            require(n in iips, f"INSTALLED_MISSING_IIP: IIP-{n:04d} not found in live OpenIslet")
        for n in proposed_decs:
            require(n in decs, f"INSTALLED_MISSING_DEC: DEC-{n} not found in live OpenIslet")
        for n in proposed_gates:
            require(n in gates, f"INSTALLED_MISSING_GATE: GATE-{n} not found in live OpenIslet")
        for n in proposed_gys:
            require(n in gys, f"INSTALLED_MISSING_GY: GY-{n:03d} not found in live OpenIslet")
        for n in proposed_offgrid_guards:
            require(n in ogs, f"INSTALLED_MISSING_OFFGRID_GUARD: OFFGRID_GUARD_{n:03d} not found in live OpenIslet")
        if installed_iip_doc_counts is not None:
            dup_iip_docs = sorted(k for k, cnt in installed_iip_doc_counts.items() if cnt > 1)
            require(len(dup_iip_docs) == 0, f"INSTALLED_DUPLICATE_IIP_DOCS: {dup_iip_docs}")
            for n in proposed_iips:
                cnt = installed_iip_doc_counts.get(n, 0)
                require(
                    cnt == 1,
                    f"INSTALLED_IIP_DOC_COUNT_INVALID: expected 1 docs/IIP_{n:04d}_*.md file, found {cnt}",
                )
        if installed_dec_heading_counts is not None:
            dup_dec_hdrs = sorted(k for k, cnt in installed_dec_heading_counts.items() if cnt > 1)
            require(len(dup_dec_hdrs) == 0, f"INSTALLED_DUPLICATE_DEC_HEADINGS: {dup_dec_hdrs}")
            for n in proposed_decs:
                cnt = installed_dec_heading_counts.get(n, 0)
                require(
                    cnt == 1,
                    f"INSTALLED_DEC_HEADING_COUNT_INVALID: expected 1 '## DEC-{n}' heading, found {cnt}",
                )
    return {
        "mode": mode,
        "live_max_iip": live_max_iip,
        "live_max_dec": live_max_dec,
        "live_max_gate": live_max_gate,
        "live_max_gy": live_max_gy,
        "live_max_offgrid_guard": live_max_offgrid_guard,
        "proposed_iips": [f"IIP-{n:04d}" for n in proposed_iips],
        "proposed_decs": [f"DEC-{n}" for n in proposed_decs],
        "proposed_gates": [f"GATE-{n}" for n in proposed_gates],
        "proposed_gys": [f"GY-{n:03d}" for n in proposed_gys],
        "proposed_offgrid_guards": [f"OFFGRID_GUARD_{n:03d}" for n in proposed_offgrid_guards],
        "zero_collision_verified": True,
    }


def _extract_dec_sections(markdown_text: str, *, stop_at_any_h2: bool) -> dict[int, list[str]]:
    """
    Extract raw `## DEC-<n>` sections from a Markdown document.
    - For authoritative `DEC_*_ENTRIES.md` files (`stop_at_any_h2=False`), each section runs until
      the next `^## DEC-` heading or EOF.
    - For private `PROJECT-DECISIONS-LOG.md` (`stop_at_any_h2=True`), each section runs until
      the next `^## ` level-2 heading or EOF.
    """
    text = markdown_text.replace("\r\n", "\n").replace("\r", "\n")
    dec_start_re = re.compile(r"^##\s+DEC-(\d+)\b")
    stop_re = re.compile(r"^##\s+") if stop_at_any_h2 else dec_start_re
    sections: dict[int, list[str]] = {}
    cur_dec: int | None = None
    cur_buf: list[str] = []

    def _flush() -> None:
        nonlocal cur_dec, cur_buf
        if cur_dec is not None:
            sections.setdefault(cur_dec, []).append("\n".join(cur_buf))
            cur_dec = None
            cur_buf = []

    for ln in text.split("\n"):
        m_dec = dec_start_re.match(ln)
        if m_dec is not None:
            _flush()
            cur_dec = int(m_dec.group(1))
            cur_buf = [ln]
            continue
        if cur_dec is not None and stop_re.match(ln) is not None:
            _flush()
            continue
        if cur_dec is not None:
            cur_buf.append(ln)
    _flush()
    return sections


def _normalize_dec_section_for_foldin(section_text: str) -> str:
    """
    Strict canonicalizer for comparing `## DEC-155..158` decision sections between
    authoritative public `docs/DEC_*_ENTRIES.md` files and merged private
    `docs/PROJECT-DECISIONS-LOG.md`:
      - Normalize `\\r\\n` / `\\r` -> `\\n`
      - Strip trailing horizontal whitespace (` `, `\\t`) per line
      - Strip leading/trailing blank lines and standalone trailing inter-entry `---` dividers
      - Collapse multiple consecutive blank lines to a single blank line
    ZERO content omissions, stub replacements, or word edits are permitted.
    """
    norm = section_text.replace("\r\n", "\n").replace("\r", "\n")
    raw_lines = [ln.rstrip(" \t") for ln in norm.split("\n")]
    while raw_lines and raw_lines[0] == "":
        raw_lines.pop(0)
    while raw_lines and (raw_lines[-1] == "" or raw_lines[-1] == "---"):
        raw_lines.pop()
    collapsed: list[str] = []
    prev_blank = False
    for ln in raw_lines:
        is_blank = (ln == "")
        if is_blank and prev_blank:
            continue
        collapsed.append(ln)
        prev_blank = is_blank
    return "\n".join(collapsed)


def validate_installed_governance_projection(
    *,
    public_dec_texts: Mapping[str, str],
    public_iip_texts: Mapping[int, str],
    private_dec_log_text: str | None = None,
) -> dict[str, Any]:
    """
    Fail-closed governance validator for `--mode installed`, handling BOTH valid installed layouts:
      - Layout A (`public_filtered_projection`): `_NEVER_PUBLIC` `docs/PROJECT-DECISIONS-LOG.md`
        and `docs/DECISIONS.md` are absent; verifies `DEC-155..158` headings and `GATE-47..50`
        directly from exported public `docs/DEC_155_156_ENTRIES.md`, `docs/DEC_157_158_ENTRIES.md`,
        and `docs/IIP_0073..0076` (failing closed if any public file or ID is missing/duplicated).
      - Layout B (`private_upstream_foldin`): `docs/PROJECT-DECISIONS-LOG.md` (or `DECISIONS.md`)
        is present on disk; verifies `DEC-155..158` headings, `GATE-47..50`, AND exact normalized
        full-body section content equality against `docs/DEC_155_156_ENTRIES.md` and
        `docs/DEC_157_158_ENTRIES.md` (failing closed on heading-only stubs, omissions,
        duplications, or any material body alteration) AND verifies all public exported DEC/IIP files.
    """
    required_public_dec_specs: tuple[tuple[str, tuple[int, ...], tuple[str, ...]], ...] = (
        ("DEC_155_156_ENTRIES.md", (155, 156), ("DEC-155", "DEC-156", "IIP-0073", "IIP-0074", "GATE-47", "GATE-48")),
        (
            "DEC_157_158_ENTRIES.md",
            (157, 158),
            ("DEC-157", "DEC-158", "IIP-0075", "IIP-0076", "GATE-49", "GATE-50", "GY-041", "OFFGRID_GUARD_030"),
        ),
    )
    iip_rx = re.compile(r"(?<![A-Za-z0-9])IIP[_-](\d+)(?![0-9])")
    gate_rx = re.compile(r"(?<![A-Za-z0-9])GATE[_-](\d+)(?![0-9])")
    dec_rx = re.compile(r"(?<![A-Za-z0-9])DEC[_-](\d+)(?![0-9])")
    dec_hdr_rx = re.compile(r"^##\s+DEC-(\d+)\b", re.M)

    public_dec_heading_counts: dict[int, int] = {}
    authoritative_dec_sections: dict[int, str] = {}
    extracted_iips: list[int] = []
    extracted_decs: list[int] = []
    extracted_gates: list[int] = []

    for fname, expected_hdr_nums, required_toks in required_public_dec_specs:
        txt = public_dec_texts.get(fname)
        require(
            isinstance(txt, str) and len(txt.strip()) > 0,
            f"INSTALLED_PUBLIC_MISSING_DEC_ENTRY_FILE: docs/{fname}",
        )
        assert_txt = txt if isinstance(txt, str) else ""
        file_hdr_counts: dict[int, int] = {}
        for m_hdr in dec_hdr_rx.finditer(assert_txt):
            dnum = int(m_hdr.group(1))
            file_hdr_counts[dnum] = file_hdr_counts.get(dnum, 0) + 1
            public_dec_heading_counts[dnum] = public_dec_heading_counts.get(dnum, 0) + 1
        file_sections = _extract_dec_sections(assert_txt, stop_at_any_h2=False)
        for exp_d in expected_hdr_nums:
            require(
                file_hdr_counts.get(exp_d, 0) == 1,
                f"INSTALLED_PUBLIC_DEC_HEADING_MISSING_OR_DUP: docs/{fname} expected 1 '## DEC-{exp_d}' heading, found {file_hdr_counts.get(exp_d, 0)}",
            )
            sec_list = file_sections.get(exp_d, [])
            require(
                len(sec_list) == 1 and len(_normalize_dec_section_for_foldin(sec_list[0])) > 0,
                f"INSTALLED_PUBLIC_DEC_SECTION_PARSE_FAILED: docs/{fname} DEC-{exp_d}",
            )
            authoritative_dec_sections[exp_d] = _normalize_dec_section_for_foldin(sec_list[0])
        for tok in required_toks:
            require(
                re.search(rf"(?<![A-Za-z0-9_]){re.escape(tok)}(?![A-Za-z0-9])", assert_txt) is not None,
                f"INSTALLED_PUBLIC_DEC_MISSING_TOKEN: docs/{fname} missing {tok!r}",
            )
        for m in iip_rx.finditer(assert_txt):
            extracted_iips.append(int(m.group(1)))
        for m in dec_rx.finditer(assert_txt):
            extracted_decs.append(int(m.group(1)))
        for m in gate_rx.finditer(assert_txt):
            extracted_gates.append(int(m.group(1)))

    for iip_num, dec_tok, gate_tok in (
        (73, "DEC-155", "GATE-47"),
        (74, "DEC-156", "GATE-48"),
        (75, "DEC-157", "GATE-49"),
        (76, "DEC-158", "GATE-50"),
    ):
        itxt = public_iip_texts.get(iip_num)
        require(
            isinstance(itxt, str) and len(itxt.strip()) > 0,
            f"INSTALLED_PUBLIC_MISSING_IIP_DOC: IIP-{iip_num:04d}",
        )
        assert_itxt = itxt if isinstance(itxt, str) else ""
        for tok in (f"IIP-{iip_num:04d}", dec_tok, gate_tok):
            require(
                re.search(rf"(?<![A-Za-z0-9_]){re.escape(tok)}(?![A-Za-z0-9])", assert_itxt) is not None,
                f"INSTALLED_PUBLIC_IIP_MISSING_TOKEN: IIP-{iip_num:04d} missing {tok!r}",
            )
        for m in iip_rx.finditer(assert_itxt):
            extracted_iips.append(int(m.group(1)))
        for m in dec_rx.finditer(assert_itxt):
            extracted_decs.append(int(m.group(1)))
        for m in gate_rx.finditer(assert_itxt):
            extracted_gates.append(int(m.group(1)))

    dup_pub_decs = sorted(k for k, cnt in public_dec_heading_counts.items() if cnt > 1)
    require(len(dup_pub_decs) == 0, f"INSTALLED_PUBLIC_DUPLICATE_DEC_HEADINGS: {dup_pub_decs}")
    for d in (155, 156, 157, 158):
        require(
            public_dec_heading_counts.get(d, 0) == 1,
            f"INSTALLED_PUBLIC_DEC_HEADING_COUNT_INVALID: expected 1 '## DEC-{d}', found {public_dec_heading_counts.get(d, 0)}",
        )

    if private_dec_log_text is None:
        return {
            "installed_projection_mode": "public_filtered_projection",
            "effective_dec_heading_counts": public_dec_heading_counts,
            "extracted_iips": extracted_iips,
            "extracted_decs": extracted_decs,
            "extracted_gates": extracted_gates,
        }

    # Layout B: Private upstream fold-in projection — PROJECT-DECISIONS-LOG.md exists on disk and MUST contain
    # exact normalized full-body merged DEC-155..158 sections & GATE-47..50!
    private_dec_heading_counts: dict[int, int] = {}
    for m_hdr in dec_hdr_rx.finditer(private_dec_log_text):
        dnum = int(m_hdr.group(1))
        private_dec_heading_counts[dnum] = private_dec_heading_counts.get(dnum, 0) + 1
    dup_priv_decs = sorted(k for k, cnt in private_dec_heading_counts.items() if cnt > 1)
    require(len(dup_priv_decs) == 0, f"INSTALLED_PRIVATE_LOG_DUPLICATE_DEC_HEADINGS: {dup_priv_decs}")
    private_log_sections = _extract_dec_sections(private_dec_log_text, stop_at_any_h2=True)
    for d in (155, 156, 157, 158):
        cnt = private_dec_heading_counts.get(d, 0)
        require(
            cnt == 1,
            f"INSTALLED_PRIVATE_LOG_MISSING_OR_DUP_DEC: PROJECT-DECISIONS-LOG.md present on disk but expected 1 '## DEC-{d}' heading, found {cnt}",
        )
        priv_sec_list = private_log_sections.get(d, [])
        require(
            len(priv_sec_list) == 1,
            f"INSTALLED_PRIVATE_LOG_DEC_CONTENT_MISMATCH:DEC-{d}: expected 1 section, found {len(priv_sec_list)}",
        )
        norm_log_sec = _normalize_dec_section_for_foldin(priv_sec_list[0])
        norm_auth_sec = authoritative_dec_sections[d]
        require(
            norm_log_sec == norm_auth_sec,
            f"INSTALLED_PRIVATE_LOG_DEC_CONTENT_MISMATCH:DEC-{d}: private PROJECT-DECISIONS-LOG.md section diverges from authoritative docs/DEC_*_ENTRIES.md",
        )
    for gtok in ("GATE-47", "GATE-48", "GATE-49", "GATE-50"):
        require(
            re.search(rf"(?<![A-Za-z0-9_]){re.escape(gtok)}(?![A-Za-z0-9])", private_dec_log_text) is not None,
            f"INSTALLED_PRIVATE_LOG_MISSING_GATE: PROJECT-DECISIONS-LOG.md present on disk without {gtok}",
        )
    for m in iip_rx.finditer(private_dec_log_text):
        extracted_iips.append(int(m.group(1)))
    for m in dec_rx.finditer(private_dec_log_text):
        extracted_decs.append(int(m.group(1)))
    for m in gate_rx.finditer(private_dec_log_text):
        extracted_gates.append(int(m.group(1)))

    return {
        "installed_projection_mode": "private_upstream_foldin",
        "effective_dec_heading_counts": private_dec_heading_counts,
        "private_log_dec_sections_content_verified": [155, 156, 157, 158],
        "extracted_iips": extracted_iips,
        "extracted_decs": extracted_decs,
        "extracted_gates": extracted_gates,
    }


def _validate_installed_graveyard_parent_metadata(gy_payload: Mapping[str, Any]) -> dict[str, Any]:
    """
    Fail-closed validator for parent registry metadata inside `idea_graveyard_v0.5.json`
    (`off_grid_molecular_dead_end_guardrails`):
      - `latest_update_decision_id` must include `DEC-158` or a later decision (`DEC-<n>` with `n >= 158`,
        rejecting stale `DEC-154`-only metadata when `GY-041` has been folded in).
      - `contribution_id` must include `IIP-0076` (individually or within an explicit `IIP-xxxx..IIP-yyyy`
        range covering 76, permitting later valid additions such as `IIP-0077`).
    """
    require(isinstance(gy_payload, Mapping), "INSTALLED_GRAVEYARD_STALE_PARENT_METADATA: payload must be a JSON object")
    og_block = gy_payload.get("off_grid_molecular_dead_end_guardrails")
    require(
        isinstance(og_block, Mapping),
        "INSTALLED_GRAVEYARD_STALE_PARENT_METADATA: missing off_grid_molecular_dead_end_guardrails object",
    )
    latest_dec_raw = og_block.get("latest_update_decision_id")
    contrib_raw = og_block.get("contribution_id")
    require(
        isinstance(latest_dec_raw, str) and len(latest_dec_raw.strip()) > 0,
        f"INSTALLED_GRAVEYARD_STALE_PARENT_METADATA: missing/empty latest_update_decision_id ({latest_dec_raw!r})",
    )
    require(
        isinstance(contrib_raw, str) and len(contrib_raw.strip()) > 0,
        f"INSTALLED_GRAVEYARD_STALE_PARENT_METADATA: missing/empty contribution_id ({contrib_raw!r})",
    )
    latest_dec_str = str(latest_dec_raw)
    contrib_str = str(contrib_raw)

    dec_nums = [
        int(m.group(1))
        for m in re.finditer(r"(?<![A-Za-z0-9])DEC[_-](\d+)(?![0-9])", latest_dec_str)
    ]
    require(
        len(dec_nums) >= 1 and max(dec_nums) >= 158,
        f"INSTALLED_GRAVEYARD_STALE_PARENT_METADATA: latest_update_decision_id={latest_dec_str!r} must include DEC-158 or later (>= 158)",
    )

    iip_nums: set[int] = set()
    for m_rng in re.finditer(r"(?<![A-Za-z0-9])IIP[_-](\d+)\.\.IIP[_-](\d+)(?![0-9])", contrib_str):
        lo_n, hi_n = int(m_rng.group(1)), int(m_rng.group(2))
        if lo_n <= hi_n and (hi_n - lo_n) <= 500:
            iip_nums.update(range(lo_n, hi_n + 1))
    for m_iip in re.finditer(r"(?<![A-Za-z0-9])IIP[_-](\d+)(?![0-9])", contrib_str):
        iip_nums.add(int(m_iip.group(1)))
    require(
        76 in iip_nums,
        f"INSTALLED_GRAVEYARD_STALE_PARENT_METADATA: contribution_id={contrib_str!r} must include IIP-0076",
    )

    return {
        "parent_metadata_verified": True,
        "latest_update_decision_id": latest_dec_str,
        "max_parent_decision_num": max(dec_nums),
        "contribution_id_includes_iip0076": True,
    }


def run_gate_w1(
    openislet_root: Path,
    draft_texts: Mapping[str, str],
    draft_raw_bytes: Mapping[str, bytes],
    ws3_public_text: str,
    pubmed_cache_raw: bytes,
    *,
    mode: str = "staged",
) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    require(mode in ("staged", "installed"), f"Unsupported Gate W1 mode: {mode!r}")
    docs_dir = openislet_root / "docs"
    gy_path = openislet_root / "data" / "graveyard" / "idea_graveyard_v0.5.json"
    require(docs_dir.is_dir(), "OpenIslet docs directory not found (read-only check)")
    require(gy_path.is_file(), "OpenIslet idea_graveyard_v0.5.json not found (read-only check)")

    # Validate pinned 14-record NCBI PubMed ESummary cache
    pubmed_cache_doc = strict_json_loads(pubmed_cache_raw)
    pubmed_records = validate_pubmed_esummary_cache(pubmed_cache_doc)
    pubmed_cache_sha = sha256_bytes(pubmed_cache_raw)

    live_iips: list[int] = []
    live_gates: list[int] = []
    live_decs: list[int] = []

    iip_rx = re.compile(r"(?<![A-Za-z0-9])IIP[_-](\d+)(?![0-9])")
    gate_rx = re.compile(r"(?<![A-Za-z0-9])GATE[_-](\d+)(?![0-9])")
    dec_rx = re.compile(r"(?<![A-Za-z0-9])DEC[_-](\d+)(?![0-9])")
    gy_rx = re.compile(r"(?<![A-Za-z0-9])GY-(\d+)(?![0-9])")
    offgrid_rx = re.compile(r"(?<![A-Za-z0-9])OFFGRID_GUARD_(\d+)(?![0-9])")

    iip_doc_files_by_id: dict[int, list[Path]] = {}
    iip_top_re = re.compile(r"^IIP[_-](\d+)(?![0-9]).*\.md$")
    for p in sorted(docs_dir.rglob("*")):
        if not p.is_file():
            continue
        name = p.name
        if p.parent == docs_dir:
            m_top = iip_top_re.match(name)
            if name == "IIP-0082-THERAPEUTICS-AND-JUST-DIAGNOSED-KINASE-UPDATE.md":
                # The public site brief is ancillary. Its primary proposal must
                # still exist, and every other duplicate remains an error.
                main_doc = docs_dir / "IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md"
                require(main_doc.is_file() and main_doc.read_text(encoding="utf-8").startswith("# IIP-0082:"),
                        "INSTALLED_MISSING_IIP_0082_PRIMARY")
                require(p.read_text(encoding="utf-8").startswith("# OpenIslet ") and
                        "Kinome-Wave Update Brief" in p.read_text(encoding="utf-8").splitlines()[0],
                        "INSTALLED_INVALID_IIP_0082_COMPANION")
            elif m_top is not None:
                iip_doc_files_by_id.setdefault(int(m_top.group(1)), []).append(p)
        for m in iip_rx.finditer(name):
            live_iips.append(int(m.group(1)))
        for m in gate_rx.finditer(name):
            live_gates.append(int(m.group(1)))
        for m in dec_rx.finditer(name):
            live_decs.append(int(m.group(1)))

    installed_projection_mode: str | None = None
    dec_heading_counts: dict[int, int] = {}
    if mode == "staged":
        dec_log = docs_dir / "PROJECT-DECISIONS-LOG.md"
        if not dec_log.is_file() and (docs_dir / "DECISIONS.md").is_file():
            dec_log = docs_dir / "DECISIONS.md"
        require(dec_log.is_file(), "OpenIslet PROJECT-DECISIONS-LOG.md (or DECISIONS.md) not found")
        dec_log_txt = dec_log.read_text(encoding="utf-8")
        for m_hdr in re.finditer(r"^##\s+DEC-(\d+)\b", dec_log_txt, re.M):
            dnum = int(m_hdr.group(1))
            dec_heading_counts[dnum] = dec_heading_counts.get(dnum, 0) + 1
        for m in dec_rx.finditer(dec_log_txt):
            live_decs.append(int(m.group(1)))
        for m in iip_rx.finditer(dec_log_txt):
            live_iips.append(int(m.group(1)))
        for m in gate_rx.finditer(dec_log_txt):
            live_gates.append(int(m.group(1)))
    else:
        # Installed mode supports BOTH privacy-filtered public export projection (no PROJECT-DECISIONS-LOG.md
        # per _NEVER_PUBLIC) AND private upstream fold-in projection (PROJECT-DECISIONS-LOG.md present & merged).
        public_dec_texts: dict[str, str] = {}
        for dec_fname in ("DEC_155_156_ENTRIES.md", "DEC_157_158_ENTRIES.md"):
            dec_p = docs_dir / dec_fname
            require(dec_p.is_file(), f"INSTALLED_PUBLIC_MISSING_DEC_ENTRY_FILE: docs/{dec_fname}")
            public_dec_texts[dec_fname] = dec_p.read_text(encoding="utf-8")
        public_iip_texts: dict[int, str] = {}
        for iip_num in (73, 74, 75, 76):
            matches = iip_doc_files_by_id.get(iip_num, [])
            require(
                len(matches) == 1,
                f"INSTALLED_IIP_DOC_COUNT_INVALID: expected 1 docs/IIP_{iip_num:04d}_*.md file, found {len(matches)}",
            )
            public_iip_texts[iip_num] = matches[0].read_text(encoding="utf-8")

        private_dec_log_text: str | None = None
        if (docs_dir / "PROJECT-DECISIONS-LOG.md").is_file():
            private_dec_log_text = (docs_dir / "PROJECT-DECISIONS-LOG.md").read_text(encoding="utf-8")
        elif (docs_dir / "DECISIONS.md").is_file():
            private_dec_log_text = (docs_dir / "DECISIONS.md").read_text(encoding="utf-8")

        proj_res = validate_installed_governance_projection(
            public_dec_texts=public_dec_texts,
            public_iip_texts=public_iip_texts,
            private_dec_log_text=private_dec_log_text,
        )
        installed_projection_mode = str(proj_res["installed_projection_mode"])
        dec_heading_counts = dict(proj_res["effective_dec_heading_counts"])
        live_iips.extend(proj_res["extracted_iips"])
        live_decs.extend(proj_res["extracted_decs"])
        live_gates.extend(proj_res["extracted_gates"])

    gates_md = docs_dir / "GATES.md"
    if gates_md.is_file():
        for m in gate_rx.finditer(gates_md.read_text(encoding="utf-8")):
            live_gates.append(int(m.group(1)))

    live_gy_doc = strict_json_loads(gy_path.read_bytes())
    require(isinstance(live_gy_doc, dict), "Live graveyard JSON must be an object")
    og_block = live_gy_doc["off_grid_molecular_dead_end_guardrails"]
    live_guardrails = og_block["guardrails"]
    if mode == "staged":
        require(
            isinstance(live_guardrails, list) and len(live_guardrails) == 30,
            f"Expected 30 live guardrails in staged mode, got {len(live_guardrails)}",
        )
    else:
        require(
            isinstance(live_guardrails, list) and len(live_guardrails) >= 31,
            f"Expected >= 31 live guardrails in installed mode, got {len(live_guardrails)}",
        )

    live_gys: list[int] = []
    live_offgrids: list[int] = []
    gy040_entry: dict[str, Any] | None = None

    for entry in live_gy_doc.get("graveyard_entries", []):
        for key in ("id", "graveyard_card_id", "card_id"):
            val = entry.get(key)
            if isinstance(val, str):
                for m in gy_rx.finditer(val):
                    live_gys.append(int(m.group(1)))

    for g in live_guardrails:
        cid = str(g.get("graveyard_card_id", ""))
        gid = str(g.get("guardrail_id", ""))
        did = str(g.get("decision_id", ""))
        ctrib = str(g.get("contribution_id", ""))
        gtid = str(g.get("gate_id", ""))
        for m in gy_rx.finditer(cid):
            live_gys.append(int(m.group(1)))
        for m in offgrid_rx.finditer(gid):
            live_offgrids.append(int(m.group(1)))
        for m in dec_rx.finditer(did):
            live_decs.append(int(m.group(1)))
        for m in iip_rx.finditer(ctrib):
            live_iips.append(int(m.group(1)))
        for m in gate_rx.finditer(gtid):
            live_gates.append(int(m.group(1)))
        if cid == "GY-040":
            gy040_entry = g

    for m in dec_rx.finditer(str(og_block.get("latest_update_decision_id", ""))):
        live_decs.append(int(m.group(1)))

    installed_parent_metadata_audit: dict[str, Any] | None = None
    if mode == "installed":
        installed_parent_metadata_audit = _validate_installed_graveyard_parent_metadata(live_gy_doc)
    else:
        spec_txt = draft_texts.get("WEBSITE_TRACK2_V2_DELTA_SPEC.md", "")
        require(
            'latest_update_decision_id: "DEC-158"' in spec_txt
            and '"IIP-0076"' in spec_txt
            and "contribution_id" in spec_txt,
            "STAGED_SPEC_MISSING_GRAVEYARD_PARENT_METADATA_UPDATE: WEBSITE_TRACK2_V2_DELTA_SPEC.md must mandate updating both latest_update_decision_id (DEC-158) and contribution_id (IIP-0076) at fold-in",
        )

    require(len(live_iips) > 0 and len(live_decs) > 0 and len(live_gates) > 0, "Empty live governance ID sets")
    require(len(live_gys) > 0 and len(live_offgrids) > 0, "Empty live graveyard ID sets")

    require(gy040_entry is not None, "Canonical GY-040 entry not found in live graveyard")
    assert_gy040 = gy040_entry if gy040_entry is not None else {}
    canonical_gy040_keys = sorted(assert_gy040.keys())
    require(
        len(canonical_gy040_keys) == 13,
        f"Expected 13 canonical GY-040 keys, found {len(canonical_gy040_keys)}",
    )

    decollision = check_governance_id_decollision(
        mode=mode,
        live_max_iip=max(live_iips),
        live_max_dec=max(live_decs),
        live_max_gate=max(live_gates),
        live_max_gy=max(live_gys),
        live_max_offgrid_guard=max(live_offgrids),
        proposed_iips=(73, 74, 75, 76),
        proposed_decs=(155, 156, 157, 158),
        proposed_gates=(47, 48, 49, 50),
        proposed_gys=(41,),
        proposed_offgrid_guards=(30,),
        live_iip_set=set(live_iips),
        live_dec_set=set(live_decs),
        live_gate_set=set(live_gates),
        live_gy_set=set(live_gys),
        live_offgrid_set=set(live_offgrids),
        installed_iip_doc_counts={k: len(v) for k, v in iip_doc_files_by_id.items()},
        installed_dec_heading_counts=dec_heading_counts,
    )
    if mode == "installed":
        for iip_num, gate_tok in ((73, "GATE-47"), (74, "GATE-48"), (75, "GATE-49"), (76, "GATE-50")):
            inst_iip_txt = iip_doc_files_by_id[iip_num][0].read_text(encoding="utf-8")
            require(
                re.search(rf"(?<![A-Za-z0-9_]){re.escape(gate_tok)}(?![A-Za-z0-9])", inst_iip_txt) is not None,
                f"INSTALLED_IIP_MISSING_GATE: docs/{iip_doc_files_by_id[iip_num][0].name} missing {gate_tok}",
            )

    if mode == "staged":
        gy041 = strict_json_loads(draft_raw_bytes["GRAVEYARD_ENTRY_GY041.json"])
    else:
        installed_gy041_rows = [g for g in live_guardrails if g.get("graveyard_card_id") == "GY-041"]
        require(
            len(installed_gy041_rows) == 1,
            f"Installed mode expects exactly 1 GY-041 row in idea_graveyard_v0.5.json, found {len(installed_gy041_rows)}",
        )
        gy041 = copy.deepcopy(installed_gy041_rows[0])
        if "GRAVEYARD_ENTRY_GY041.json" in draft_raw_bytes:
            staged_gy041 = strict_json_loads(draft_raw_bytes["GRAVEYARD_ENTRY_GY041.json"])
            require(
                canonical_json_bytes(gy041) == canonical_json_bytes(staged_gy041),
                "Installed GY-041 row diverges from staged GRAVEYARD_ENTRY_GY041.json",
            )

    require(isinstance(gy041, dict), "GY-041 record must be a JSON object")
    missing_canonical = sorted(set(canonical_gy040_keys) - set(gy041.keys()))
    require(len(missing_canonical) == 0, f"GY-041 missing canonical GY-040 keys: {missing_canonical}")
    for ck in canonical_gy040_keys:
        val = gy041.get(ck)
        require(val is not None and val != "" and val != [], f"GY-041 canonical key {ck!r} is empty")
    require(gy041["graveyard_card_id"] == "GY-041", f"Unexpected GY-041 card id: {gy041['graveyard_card_id']!r}")
    require(
        str(gy041["guardrail_id"]).startswith("OFFGRID_GUARD_030_"),
        f"Unexpected GY-041 guardrail_id prefix: {gy041['guardrail_id']!r}",
    )
    require(gy041["severity_level"] == "BLOCK", f"GY-041 severity_level must be BLOCK, got {gy041['severity_level']!r}")
    require(gy041["contribution_id"] == "IIP-0076", f"GY-041 contribution_id mismatch: {gy041['contribution_id']!r}")
    require(gy041["decision_id"] == "DEC-158", f"GY-041 decision_id mismatch: {gy041['decision_id']!r}")
    require(gy041["gate_id"] == "GATE-50", f"GY-041 gate_id mismatch: {gy041['gate_id']!r}")

    sub_rules = gy041.get("sub_rules")
    require(isinstance(sub_rules, list) and len(sub_rules) == 5, "GY-041 must contain exactly 5 sub_rules (G41-A..E)")
    sub_rule_ids = [sr.get("sub_rule_id") for sr in sub_rules]
    require(sub_rule_ids == ["G41-A", "G41-B", "G41-C", "G41-D", "G41-E"], f"Unexpected sub_rule_ids: {sub_rule_ids}")
    for sr in sub_rules:
        require(sr.get("severity_level") == "BLOCK", f"Sub-rule {sr.get('sub_rule_id')} must be BLOCK")
    gy041_canonical_sha = sha256_bytes(canonical_json_bytes(gy041))

    if mode == "staged":
        merged_doc = copy.deepcopy(live_gy_doc)
        merged_og = merged_doc["off_grid_molecular_dead_end_guardrails"]
        merged_guardrails = merged_og["guardrails"]
        merged_guardrails.append(copy.deepcopy(gy041))
        merged_og["latest_update_decision_id"] = "DEC-158"
        base_contrib = str(merged_og.get("contribution_id", "")).strip()
        merged_og["contribution_id"] = f"{base_contrib} + IIP-0076" if base_contrib else "IIP-0076"
        _validate_installed_graveyard_parent_metadata(merged_doc)
        require(len(merged_guardrails) == 31, f"Expected 31 merged guardrails, got {len(merged_guardrails)}")
    else:
        merged_doc = copy.deepcopy(live_gy_doc)
        merged_guardrails = merged_doc["off_grid_molecular_dead_end_guardrails"]["guardrails"]

    merged_gids = [g["guardrail_id"] for g in merged_guardrails]
    merged_cids = [g.get("graveyard_card_id") for g in merged_guardrails]
    require(len(set(merged_gids)) == len(merged_gids), "Duplicate guardrail_id detected in graveyard")
    require(len(set(merged_cids)) == len(merged_cids), "Duplicate graveyard_card_id detected in graveyard")
    prefix_030_matches = [gid for gid in merged_gids if str(gid).startswith("OFFGRID_GUARD_030_")]
    require(len(prefix_030_matches) == 1, f"Expected unique OFFGRID_GUARD_030_ prefix, found {len(prefix_030_matches)}")
    gy041_card_matches = [g for g in merged_guardrails if g.get("graveyard_card_id") == "GY-041"]
    require(len(gy041_card_matches) == 1, "Expected unique GY-041 graveyard_card_id")
    merged_roundtrip = strict_json_loads(
        json.dumps(merged_doc, sort_keys=True, ensure_ascii=True, allow_nan=False)
    )
    require(
        len(merged_roundtrip["off_grid_molecular_dead_end_guardrails"]["guardrails"]) == len(merged_guardrails),
        "In-memory merged graveyard roundtrip count mismatch",
    )

    required_draft_id_claims: tuple[tuple[str, tuple[str, ...]], ...] = (
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", ("IIP-0073", "DEC-155", "GATE-47")),
        ("IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", ("IIP-0074", "DEC-156", "GATE-48")),
        ("IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", ("IIP-0075", "DEC-157", "GATE-49")),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", ("IIP-0076", "DEC-158", "GATE-50", "GY-041", "OFFGRID_GUARD_030")),
        ("DEC_155_156_ENTRIES.md", ("DEC-155", "DEC-156", "IIP-0073", "IIP-0074", "GATE-47", "GATE-48")),
        ("DEC_157_158_ENTRIES.md", ("DEC-157", "DEC-158", "IIP-0075", "IIP-0076", "GATE-49", "GATE-50", "GY-041")),
    )
    for fname, tokens in required_draft_id_claims:
        txt = draft_texts[fname]
        for tok in tokens:
            require(
                re.search(rf"(?<![A-Za-z0-9_]){re.escape(tok)}(?![A-Za-z0-9])", txt) is not None,
                f"Wave file {fname} missing declared governance ID {tok!r}",
            )

    # Audit EVERY PMID cited across ALL wave docs + GY-041 + ws3_public_section9p1_metadata.json against pinned 14-record cache
    pmid_audit_texts: dict[str, str] = dict(draft_texts)
    if "GRAVEYARD_ENTRY_GY041.json" not in pmid_audit_texts:
        pmid_audit_texts["GY-041_from_idea_graveyard_v0.5.json"] = json.dumps(
            gy041, sort_keys=True, ensure_ascii=True, allow_nan=False
        )
    pmid_audit_texts["ws3_public_section9p1_metadata.json"] = ws3_public_text
    pmid_audit = audit_pmids_against_cache(pmid_audit_texts, pubmed_records)

    # Verify all 10 GY-041 PMIDs are in pinned NCBI cache + present in summary, sub_rules, and IIP-0076
    pmids = gy041.get("pmids")
    require(isinstance(pmids, list) and len(pmids) == 10, f"Expected 10 PMIDs in GY-041, got {len(pmids) if isinstance(pmids, list) else type(pmids)}")
    require(len(set(pmids)) == 10, "Duplicate PMID in GY-041")
    summary_txt = str(gy041["summary"])
    sub_rules_txt = json.dumps(sub_rules, ensure_ascii=True, allow_nan=False)
    iip76_txt = draft_texts["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"]
    for pmid in pmids:
        require(isinstance(pmid, str) and pmid.isdigit(), f"Non-numeric PMID in GY-041: {pmid!r}")
        require(pmid in pubmed_records, f"GY-041 PMID:{pmid} missing from pinned pubmed_14_verified_esummary.json")
        require(not HALLUCINATED_PMID_RE.search(pmid), "Hallucinated PMID found in GY-041")
        pmid_rx = re.compile(rf"(?<!\d){re.escape(pmid)}(?!\d)")
        require(pmid_rx.search(summary_txt) is not None, f"PMID:{pmid} missing from GY-041 summary")
        require(pmid_rx.search(sub_rules_txt) is not None, f"PMID:{pmid} missing from GY-041 sub_rules")
        require(pmid_rx.search(iip76_txt) is not None, f"PMID:{pmid} missing from IIP-0076")

    w1_out: dict[str, Any] = {
        "passed": True,
        "mode": mode,
        "decollision": decollision,
        "gy040_canonical_key_count": len(canonical_gy040_keys),
        "gy041_total_key_count": len(gy041.keys()),
        "gy041_canonical_schema_match": True,
        "gy041_canonical_sha256": gy041_canonical_sha,
        "gy041_sub_rule_ids": sub_rule_ids,
        "in_memory_merged_guardrails_count": len(merged_guardrails),
        "parent_registry_metadata_foldin_verified": True,
        "unique_offgrid_guard_030_prefix": True,
        "pmid_verification_scope": pmid_audit["pmid_verification_scope"],
        "pubmed_cache_file": (
            "iip_wave_drafts/pubmed_14_verified_esummary.json"
            if mode == "staged"
            else "data/extracted/pubmed_14_verified_esummary.json"
        ),
        "pubmed_cache_sha256": pubmed_cache_sha,
        "pubmed_cache_records_verified": len(pubmed_records),
        "staged_docs_pmid_audit": pmid_audit,
        "gy041_verified_pmids_count": len(pmids),
        "gy041_verified_pmids": list(pmids),
    }
    if installed_parent_metadata_audit is not None:
        w1_out["installed_parent_registry_metadata"] = installed_parent_metadata_audit
    if installed_projection_mode is not None:
        w1_out["installed_projection_mode"] = installed_projection_mode
    return (w1_out, pubmed_records)


# ---------------------------------------------------------------------------
# Gate W4: Cross-Workstream Artifact & Embedded 64-Hex SHA-256 Verification
# ---------------------------------------------------------------------------

def audit_embedded_sha256s(
    texts_by_file: Mapping[str, str],
    ground_truth_registry: Mapping[str, Sequence[str]],
) -> dict[str, Any]:
    """Verify 100% of 64-hex and abbreviated SHA-256 digests embedded across staged files."""
    hex64_re = re.compile(r"(?<![0-9a-fA-F])[0-9a-fA-F]{64}(?![0-9a-fA-F])")
    abbr_re = re.compile(r"(?<![0-9a-fA-F])([0-9a-fA-F]{8,16})\.\.\.(?:([0-9a-fA-F]{4,8})(?![0-9a-fA-F]))?")
    gt_keys = tuple(ground_truth_registry.keys())
    total_occurrences = 0
    unique_found: set[str] = set()
    unverified: list[dict[str, Any]] = []
    per_file_counts: dict[str, int] = {}
    abbr_verified_count = 0
    abbr_unverified: list[dict[str, Any]] = []

    for fname in sorted(texts_by_file.keys()):
        txt = texts_by_file[fname]
        matches = hex64_re.findall(txt)
        per_file_counts[fname] = len(matches)
        for h in matches:
            total_occurrences += 1
            h_low = h.lower()
            if h_low not in ground_truth_registry:
                unverified.append({"file": fname, "digest": h_low})
            else:
                unique_found.add(h_low)
        for pre, suf in abbr_re.findall(txt):
            pre_low = pre.lower()
            suf_low = suf.lower()
            matched_gt = [
                d for d in gt_keys
                if d.startswith(pre_low) and (not suf_low or d.endswith(suf_low))
            ]
            if not matched_gt:
                abbr_unverified.append({"file": fname, "prefix": pre, "suffix": suf})
            else:
                abbr_verified_count += 1

    require(
        len(unverified) == 0,
        f"UNVERIFIED_EMBEDDED_SHA256_DETECTED: {len(unverified)} dangling 64-hex digest(s): {unverified[:5]}",
    )
    require(
        len(abbr_unverified) == 0,
        f"UNVERIFIED_ABBREVIATED_SHA256_DETECTED: {abbr_unverified[:5]}",
    )
    return {
        "total_occurrences_verified": total_occurrences,
        "unique_digests_verified": len(unique_found),
        "abbreviated_prefixes_verified": abbr_verified_count,
        "unverified_count": 0,
        "per_file_occurrence_counts": per_file_counts,
    }


def audit_us11788101_table2_excerpt_doc(
    doc: Mapping[str, Any],
    ws3_public_doc: Mapping[str, Any],
) -> dict[str, Any]:
    """
    Fail-closed in-memory validator for `us11788101b2_table2_verbatim_excerpt.json`
    enforcing honest replayability provenance:
      - Verifies 37/37 directly replayed TABLE-US-00007 hg19 rows matching
        `ws3_public_section9p1_metadata.json` (`ab17b198...`).
      - Verifies internal raw HTML, Table 2 HTML, and Table 2 text SHA-256 digests.
      - Verifies BOTH `table3_contrast_verification` (35-row TABLE-US-00008 contrast)
        AND `hg19 -> GRCh38` coordinate liftover are explicitly labeled
        `UPSTREAM_CHECK_NOT_REPLAYED_FROM_EXCERPT_ONLY`.
    """
    require(isinstance(doc, dict), "US11788101 Table 2 verbatim excerpt must be a JSON object")
    require(doc.get("patent_id") == "US11788101B2", f"Unexpected Table 2 patent_id: {doc.get('patent_id')!r}")
    require(int(doc.get("http_status", -1)) == 200, f"Unexpected Table 2 http_status: {doc.get('http_status')!r}")
    require(doc.get("table2_xml_table_id") == "TABLE-US-00007", f"Unexpected Table 2 XML ID: {doc.get('table2_xml_table_id')!r}")
    require(int(doc.get("table2_row_count", -1)) == 37, f"Expected 37 Table 2 rows, got {doc.get('table2_row_count')!r}")
    require(
        doc.get("raw_html_sha256") == EXPECTED_US11788101_RAW_HTML_SHA256
        and doc.get("verbatim_table2_html_sha256") == EXPECTED_US11788101_TABLE2_HTML_SHA256
        and doc.get("verbatim_table2_text_sha256") == EXPECTED_US11788101_TABLE2_TEXT_SHA256,
        "US11788101 Table 2 excerpt internal SHA-256 mismatch",
    )
    require(
        sha256_text(str(doc.get("verbatim_table2_plain_text", ""))) == EXPECTED_US11788101_TABLE2_TEXT_SHA256,
        "US11788101 Table 2 verbatim_table2_plain_text digest mismatch",
    )
    require(
        sha256_text(str(doc.get("verbatim_table2_html_excerpt", ""))) == EXPECTED_US11788101_TABLE2_HTML_SHA256,
        "US11788101 Table 2 verbatim_table2_html_excerpt digest mismatch",
    )

    # Honest replayability provenance: Table 3 35-row contrast & hg19 -> GRCh38 liftover MUST be UPSTREAM_CHECK_NOT_REPLAYED_FROM_EXCERPT_ONLY
    t3_cv = doc.get("table3_contrast_verification")
    require(isinstance(t3_cv, dict), "Missing table3_contrast_verification in Table 2 excerpt")
    require(
        t3_cv.get("verification_replay_status") == EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS
        and t3_cv.get("embedded_table3_html_present") is False
        and t3_cv.get("table3_xml_table_id") == "TABLE-US-00008"
        and int(t3_cv.get("table3_locus_row_count", -1)) == 35,
        f"US11788101_TABLE3_CONTRAST_PROVENANCE_MISMATCH: {t3_cv!r}",
    )
    rscope = doc.get("replayability_and_verification_scope")
    require(isinstance(rscope, dict), "Missing replayability_and_verification_scope in Table 2 excerpt")
    direct_blk = rscope.get("directly_replayable_from_embedded_table2_excerpt", {})
    upstream_blk = rscope.get("upstream_checks_not_replayed_from_excerpt_only", {})
    require(
        isinstance(direct_blk, dict)
        and direct_blk.get("status") == "DIRECTLY_REPLAYABLE_FROM_EMBEDDED_TABLE_US_00007_EXCERPT",
        f"US11788101_DIRECT_REPLAY_STATUS_MISMATCH: {direct_blk!r}",
    )
    require(
        isinstance(upstream_blk, dict)
        and upstream_blk.get("table3_us_00008_35_row_count_and_c2_d2_omission", {}).get("status")
        == EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS
        and upstream_blk.get("hg19_to_grch38_coordinate_liftover", {}).get("status")
        == EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
        f"US11788101_UPSTREAM_REPLAYABILITY_SCOPE_MISMATCH: {upstream_blk!r}",
    )

    cc = doc.get("cross_check_against_ws3_public_metadata")
    require(isinstance(cc, dict), "Missing cross_check_against_ws3_public_metadata in Table 2 excerpt")
    expected_ws3_meta_sha = EXPECTED_PINNED_SHA256["iip_wave_drafts/ws3_public_section9p1_metadata.json"]
    require(
        cc.get("status") == "VERIFIED_37_OF_37_EXACT_MATCH"
        and int(cc.get("total_rows_expected", -1)) == 37
        and int(cc.get("total_rows_matched_all_fields", -1)) == 37
        and cc.get("mismatched_rows") == [],
        f"US11788101 Table 2 cross-check block mismatch: status={cc.get('status')!r}",
    )
    require(
        cc.get("metadata_file_sha256") in (EXPECTED_US11788101_TABLE2_EXCERPT_SNAP_WS3_SHA256, expected_ws3_meta_sha),
        f"US11788101_TABLE2_CROSS_CHECK_WS3_SHA256_MISMATCH: observed={cc.get('metadata_file_sha256')!r} not in ({EXPECTED_US11788101_TABLE2_EXCERPT_SNAP_WS3_SHA256!r}, {expected_ws3_meta_sha!r})",
    )
    require(
        cc.get("table3_35row_contrast_aligned_in_metadata") is True,
        f"US11788101_TABLE2_TABLE3_35ROW_CONTRAST_NOT_ALIGNED: {cc.get('table3_35row_contrast_aligned_in_metadata')!r}",
    )
    require(
        cc.get("table3_35row_contrast_replay_status") == EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
        f"US11788101_CC_TABLE3_PROVENANCE_MISMATCH: {cc.get('table3_35row_contrast_replay_status')!r}",
    )
    require(
        cc.get("hg19_to_grch38_coordinate_liftover_status") == EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
        f"US11788101_CC_LIFTOVER_PROVENANCE_MISMATCH: {cc.get('hg19_to_grch38_coordinate_liftover_status')!r}",
    )

    parsed_rows = doc.get("parsed_37_rows")
    require(isinstance(parsed_rows, list) and len(parsed_rows) == 37, "Table 2 parsed_37_rows must have 37 items")
    t2_by_id = {str(r["locus_id"]): r for r in parsed_rows}
    ws3_rows = ws3_public_doc["us11788101_table3_all_37_loci_grch38"]
    ws3_by_id = {str(r["locus_id"]): r for r in ws3_rows}
    require(
        len(t2_by_id) == 37 and set(t2_by_id.keys()) == set(ws3_by_id.keys()),
        "US11788101 Table 2 parsed_37_rows locus ID set mismatch vs ws3_public_section9p1_metadata.json",
    )
    for lid, r2 in sorted(t2_by_id.items()):
        r3 = ws3_by_id[lid]
        require(
            str(r2["hg19_chrom"]) == str(r3["hg19_chrom"])
            and int(r2["hg19_start"]) == int(r3["hg19_start"])
            and int(r2["hg19_end"]) == int(r3["hg19_end"])
            and int(r2["hg19_length_bp"]) == int(r3["length_bp"])
            and int(r2["seq_id_no"]) == int(r3["wo_seq_id_no"]),
            f"US11788101 Table 2 live 37/37 mismatch on locus {lid}",
        )
    return {
        "table2_rows_verified": 37,
        "table2_rows_directly_replayed": 37,
        "table3_35row_contrast_provenance": EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
        "hg19_to_grch38_liftover_provenance": EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
        "metadata_file_sha256_verified": True,
        "table3_35row_contrast_aligned_in_metadata": True,
        "live_37_of_37_ws3_match": True,
    }


def audit_us11788101_table2_verbatim_excerpt(
    excerpt_path: Path,
    ws3_public_doc: Mapping[str, Any],
) -> dict[str, Any]:
    """
    Staging-mode verifier for private evidence archive
    `ws1_patent_claim_charts/us11788101b2_table2_verbatim_excerpt.json` (NOT required in
    installed/public mode):
      - Verifies exact file SHA-256 (`f870fe72...`) and internal raw/HTML/text SHA-256 digests.
      - Verifies 37/37 directly replayed TABLE-US-00007 hg19 rows matching
        `ws3_public_section9p1_metadata.json` (`ab17b198...`), AND verifies that both
        `table3_contrast_verification` and `hg19 -> GRCh38` liftover are explicitly labeled
        `UPSTREAM_CHECK_NOT_REPLAYED_FROM_EXCERPT_ONLY`.
    """
    raw = excerpt_path.read_bytes()
    file_digest = sha256_bytes(raw)
    require(
        file_digest == EXPECTED_US11788101_TABLE2_EXCERPT_SHA256,
        f"US11788101_TABLE2_EXCERPT_SHA256_MISMATCH: observed={file_digest} != expected={EXPECTED_US11788101_TABLE2_EXCERPT_SHA256}",
    )
    doc = strict_json_loads(raw)
    res = audit_us11788101_table2_excerpt_doc(doc, ws3_public_doc)
    res["file_sha256"] = file_digest
    return res


def build_table2_replay_result(
    *,
    excerpt_present_and_replayed: bool,
    replayed_audit: Mapping[str, Any] | None,
    is_installed_layout: bool,
) -> dict[str, Any]:
    """
    Build honest current-run Table 2 direct-replay metadata separated from the portable
    pinned upstream attestation.

    NEVER preloads 37 before verifying that the verbatim excerpt was physically present
    and directly replayed during the current run. In ANY source-free layout (installed
    or staged with excerpt absent), `current_run_table2_rows_directly_replayed` is 0.
    """
    current_run_table2_rows_directly_replayed = 0
    current_run_table2_replay_mode = TABLE2_REPLAY_MODE_SOURCE_FREE
    optional_table2_status = (
        "absent_not_required_source_free_installed_layout"
        if is_installed_layout
        else "absent_not_required"
    )
    table3_contrast_prov = EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS
    hg19_liftover_prov = EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS

    if excerpt_present_and_replayed:
        require(
            isinstance(replayed_audit, Mapping),
            "TABLE2_DIRECT_REPLAY_MISSING_AUDIT_PAYLOAD",
        )
        replayed_rows = int((replayed_audit or {}).get("table2_rows_directly_replayed", 0))
        require(
            replayed_rows == 37,
            f"TABLE2_DIRECT_REPLAY_ROW_COUNT_MISMATCH: expected 37, got {replayed_rows}",
        )
        current_run_table2_rows_directly_replayed = replayed_rows
        current_run_table2_replay_mode = TABLE2_REPLAY_MODE_DIRECT
        table3_contrast_prov = str((replayed_audit or {}).get("table3_35row_contrast_provenance", ""))
        hg19_liftover_prov = str((replayed_audit or {}).get("hg19_to_grch38_liftover_provenance", ""))
        require(
            table3_contrast_prov == EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS
            and hg19_liftover_prov == EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
            "TABLE2_DIRECT_REPLAY_UPSTREAM_PROVENANCE_MISMATCH",
        )
        optional_table2_status = (
            f"verified_sha256_and_{current_run_table2_rows_directly_replayed}_of_37_directly_replayed_upstream_not_replayed_labeled"
        )

    return {
        "current_run_table2_rows_directly_replayed": current_run_table2_rows_directly_replayed,
        "current_run_table2_replay_mode": current_run_table2_replay_mode,
        "optional_staging_us11788101_table2_excerpt": optional_table2_status,
        "table3_35row_contrast_provenance": table3_contrast_prov,
        "hg19_to_grch38_liftover_provenance": hg19_liftover_prov,
        "pinned_upstream_table2_replay_attestation": {
            "pinned_upstream_rows_verified": 37,
            "source_free_layout_note": TABLE2_UPSTREAM_ATTESTATION_NOTE,
            "excerpt_sha256": EXPECTED_US11788101_TABLE2_EXCERPT_SHA256,
        },
    }


def evaluate_current_run_table2_replay(
    table2_excerpt_path: Path | None,
    ws3_public_doc: Mapping[str, Any],
    *,
    is_installed_layout: bool = False,
) -> dict[str, Any]:
    """
    Evaluate US 11,788,101 B2 Table 2 direct replay strictly from on-disk presence during
    THIS run. Starts at 0 rows directly replayed and only reaches 37 when the excerpt
    file physically exists and passes full verbatim SHA-256 + 37-row cross-check.
    """
    if table2_excerpt_path is not None and table2_excerpt_path.is_file():
        t2_audit = audit_us11788101_table2_verbatim_excerpt(table2_excerpt_path, ws3_public_doc)
        return build_table2_replay_result(
            excerpt_present_and_replayed=True,
            replayed_audit=t2_audit,
            is_installed_layout=is_installed_layout,
        )
    return build_table2_replay_result(
        excerpt_present_and_replayed=False,
        replayed_audit=None,
        is_installed_layout=is_installed_layout,
    )


def format_table2_replay_summary_tag(
    current_run_rows_directly_replayed: int,
    pinned_upstream_rows: int = 37,
) -> str:
    """
    Format stdout Table 2 summary tag: prints `T2 direct=37/37` ONLY when 37 rows were
    directly replayed in the current run, and `T2 direct=0/37 (upstream_attested=37/37)`
    whenever 0 rows were directly replayed in a source-free run.
    """
    if int(current_run_rows_directly_replayed) == 37:
        return "T2 direct=37/37"
    return (
        f"T2 direct={int(current_run_rows_directly_replayed)}/{int(pinned_upstream_rows)} "
        f"(upstream_attested={int(pinned_upstream_rows)}/37)"
    )


def _verify_markdown_table_row_binding(
    markdown_text: str,
    row_key: str,
    expected_tokens: Sequence[str],
    context_label: str,
) -> None:
    """Verify a markdown table row containing row_key also binds all expected_tokens on the same row."""
    matching_rows = [
        ln for ln in markdown_text.splitlines()
        if ln.lstrip().startswith("|") and row_key in ln
    ]
    require(len(matching_rows) >= 1, f"Missing markdown table row for {row_key!r} in {context_label}")
    bound = any(all(tok in ln for tok in expected_tokens) for ln in matching_rows)
    require(
        bound,
        f"TABLE_ROW_BINDING_MISMATCH: row {row_key!r} in {context_label} missing expected token(s) {list(expected_tokens)}",
    )


# ---------------------------------------------------------------------------
# Gate W5: WS4 OpenFokI-Het-v1 Primary + '393/'900 Audit + 8 Full-Length Fusions
# ---------------------------------------------------------------------------

def audit_foki_fto_positions(
    wt_seq: str,
    variant_seq: str,
    *,
    start_residue: int = FOKI_START_RESIDUE,
    expected_mutations: Sequence[str] | None = None,
    enforce_zero_393_900: bool = True,
    expected_393_900_hits: Sequence[str] | None = None,
) -> dict[str, Any]:
    """
    Programmatically verify WT FokI P14870 frame, exact residue diff, 0/8 Sangamo US 10,640,790 B2,
    US 10,975,393 B2 / US 11,827,900 B2 Claim 1 (33 enumerated substitutions), and 0/3 catalytic triad.
    """
    require(len(wt_seq) == len(variant_seq) and len(wt_seq) == 196, f"Unexpected FokI length: wt={len(wt_seq)}, var={len(variant_seq)}")
    require(len(US10975393B2_US11827900B2_CLAIM1_MUTATIONS) == 33, "US10975393B2/US11827900B2 Claim 1 mutation set must have 33 entries")
    for pos, exp_aa in FOKI_WT_LANDMARKS:
        obs_aa = wt_seq[pos - start_residue]
        require(
            obs_aa == exp_aa,
            f"FOKI_WT_NUMBERING_FRAME_MISMATCH: expected {exp_aa}{pos}, observed {obs_aa}{pos}",
        )
    mutations: list[str] = []
    positions: list[int] = []
    for idx, (a, b) in enumerate(zip(wt_seq, variant_seq)):
        pos = start_residue + idx
        if a != b:
            mutations.append(f"{a}{pos}{b}")
            positions.append(pos)
    sangamo_790_overlap = sorted(set(positions) & SANGAMO_US10640790B2_SET)
    sangamo_393_900_overlap = sorted(set(mutations) & US10975393B2_US11827900B2_CLAIM1_MUTATIONS)
    triad_overlap = sorted(set(positions) & FOKI_CATALYTIC_TRIAD_SET)
    require(
        len(sangamo_790_overlap) == 0,
        f"SANGAMO_US10640790B2_OVERLAP_VIOLATION: positions={sangamo_790_overlap}",
    )
    require(
        len(triad_overlap) == 0,
        f"FOKI_CATALYTIC_TRIAD_OVERLAP_VIOLATION: positions={triad_overlap}",
    )
    if enforce_zero_393_900:
        require(
            len(sangamo_393_900_overlap) == 0,
            f"SANGAMO_US10975393B2_US11827900B2_CLAIM1_OVERLAP_VIOLATION: mutations={sangamo_393_900_overlap}",
        )
    if expected_393_900_hits is not None:
        require(
            sangamo_393_900_overlap == sorted(expected_393_900_hits),
            f"SANGAMO_393_900_EXPECTED_HITS_MISMATCH: observed={sangamo_393_900_overlap} != expected={sorted(expected_393_900_hits)}",
        )
    if expected_mutations is not None:
        require(
            sorted(mutations) == sorted(expected_mutations),
            f"FOKI_MUTATION_MISMATCH: observed={mutations} != expected={list(expected_mutations)}",
        )
    return {
        "mutations": mutations,
        "mutated_positions": positions,
        "sangamo_790_overlap_count": 0,
        "us10975393_us11827900_claim1_literal_hits": sangamo_393_900_overlap,
        "us10975393_us11827900_claim1_overlap_count": len(sangamo_393_900_overlap),
        "catalytic_triad_overlap_count": 0,
    }


def _parse_fenced_fasta_blocks(markdown_text: str, fence_lang: str) -> dict[str, dict[str, str]]:
    """Parse all ```<fence_lang> ... ``` FASTA blocks from IIP-0075."""
    out: dict[str, dict[str, str]] = {}
    pat = rf"```{re.escape(fence_lang)}\n([\s\S]*?)\n```"
    for block in re.findall(pat, markdown_text):
        lines = [ln.strip() for ln in block.splitlines() if ln.strip()]
        idx = 0
        while idx < len(lines):
            hdr = lines[idx]
            require(hdr.startswith(">"), f"Malformed FASTA header line in ```{fence_lang}: {hdr!r}")
            require(idx + 1 < len(lines), f"Missing FASTA sequence after {hdr!r}")
            seq = lines[idx + 1]
            name = hdr[1:].split("|")[0].strip()
            m_sha = re.search(r"sha256=([0-9a-f]{64})", hdr)
            require(m_sha is not None, f"Missing sha256= tag in FASTA header for {name}")
            claimed_sha = m_sha.group(1) if m_sha is not None else ""
            require(name not in out, f"Duplicate FASTA sequence entry: {name}")
            out[name] = {"sequence": seq, "header_sha256": claimed_sha, "header": hdr}
            idx += 2
    return out


def extract_claim1_mutations_from_verbatim_text(
    claim1_text: str,
    wt_seq: str,
    *,
    start_residue: int = FOKI_START_RESIDUE,
) -> set[str]:
    """
    Programmatically parse all 16 enumerated clauses (i)-(xvi) from raw Google Patents
    Claim 1 text of US10975393B2 / US11827900B2 and extract the exact 33 FokI substitutions
    against the WT FokI P14870[384..579] frame (zero hardcoded shortcuts).
    """
    require(isinstance(claim1_text, str) and len(claim1_text) >= 500, "Verbatim Claim 1 text unexpectedly short")
    clauses = re.findall(r"\([ivx]+\)[^\n]+", claim1_text)
    require(len(clauses) == 16, f"Expected 16 clauses (i)-(xvi) in Claim 1 text, parsed {len(clauses)}")
    parsed: set[str] = set()
    for cl in clauses:
        require("is replaced" in cl, f"Claim 1 clause missing 'is replaced': {cl[:80]!r}")
        pre, post = cl.split("is replaced", 1)
        m_pos = re.search(r"position\s+(\d+)", pre)
        require(m_pos is not None, f"Claim 1 clause missing residue position: {pre!r}")
        pos = int(m_pos.group(1)) if m_pos is not None else -1
        idx = pos - start_residue
        require(0 <= idx < len(wt_seq), f"Claim 1 position out of FokI range: {pos}")
        wt_ref = wt_seq[idx]
        m_wt = re.search(r"\(([A-Z])\)", pre)
        if m_wt is not None:
            require(
                m_wt.group(1) == wt_ref,
                f"Claim 1 WT residue mismatch at pos {pos}: text={m_wt.group(1)} != wt_seq={wt_ref}",
            )
        m_op = re.search(r"^(.*?)\s*\([^)]*\d", post)
        op_prose = m_op.group(1) if m_op is not None else post
        alts = re.findall(r"\(([A-Z])\)", op_prose)
        require(len(alts) >= 1, f"Claim 1 clause yielded 0 replacement residues: {cl[:80]!r}")
        for alt in alts:
            parsed.add(f"{wt_ref}{pos}{alt}")
    return parsed


def audit_supplemental_r3_patent_corpus(
    r3_doc: Mapping[str, Any],
    wt_seq: str,
    het_v1_mutations: Sequence[str],
) -> dict[str, Any]:
    """
    Fail-closed programmatic verification of ws1_patent_claim_charts/fetched_patents_supplemental_r3.json:
    - Confirms BOTH US10975393B2 and US11827900B2 verbatim Claim 1 records exist (http_status == 200).
    - Extracts all 33/33 Claim 1 mutations directly from raw claim_1_text & checks extracted_claim1_mutations.
    - Confirms Q531R (Het-v2) and S446D (Het-v3) hit verbatim while OpenFokI-Het-v1 has 0/33 literal hits.
    - Confirms US12766298B2 is transparently flagged http_status == 404 / preliminary.
    """
    require(isinstance(r3_doc, dict), "fetched_patents_supplemental_r3.json must be a JSON object")
    het_v1_set = set(het_v1_mutations)
    require(len(het_v1_set) == 4, f"Expected 4 OpenFokI-Het-v1 mutations, got {sorted(het_v1_set)}")
    per_patent: dict[str, dict[str, Any]] = {}
    for pid in ("US10975393B2", "US11827900B2"):
        require(pid in r3_doc, f"Missing {pid} in fetched_patents_supplemental_r3.json")
        rec = r3_doc[pid]
        require(isinstance(rec, dict), f"{pid} record must be a JSON object")
        require(int(rec.get("http_status", -1)) == 200, f"{pid} http_status != 200: {rec.get('http_status')!r}")
        require(
            rec.get("source_status") == "verified_direct_google_patents_html",
            f"{pid} unexpected source_status: {rec.get('source_status')!r}",
        )
        raw_c1 = rec.get("claim_1_text")
        require(isinstance(raw_c1, str) and len(raw_c1) >= 500, f"{pid} missing verbatim claim_1_text")
        extracted_field = rec.get("extracted_claim1_mutations")
        require(
            isinstance(extracted_field, list) and len(extracted_field) == 33,
            f"{pid} extracted_claim1_mutations must have 33 entries",
        )
        require(
            rec.get("expected_33_mutations_verified") is True,
            f"{pid} expected_33_mutations_verified is not True",
        )
        parsed_set = extract_claim1_mutations_from_verbatim_text(raw_c1, wt_seq)
        extracted_set = set(str(x) for x in extracted_field)
        require(
            parsed_set == US10975393B2_US11827900B2_CLAIM1_MUTATIONS,
            f"{pid} verbatim claim_1_text parsed mutations mismatch: diff={sorted(parsed_set ^ US10975393B2_US11827900B2_CLAIM1_MUTATIONS)}",
        )
        require(
            extracted_set == US10975393B2_US11827900B2_CLAIM1_MUTATIONS,
            f"{pid} extracted_claim1_mutations mismatch vs 33-mutation reference set",
        )
        require("Q531R" in parsed_set and "S446D" in parsed_set, f"{pid} verbatim Claim 1 missing Q531R or S446D")
        het_v1_hits = sorted(het_v1_set & parsed_set)
        require(
            len(het_v1_hits) == 0,
            f"{pid} OpenFokI-Het-v1 unexpectedly matched verbatim Claim 1: {het_v1_hits}",
        )
        per_patent[pid] = {
            "http_status": 200,
            "parsed_claim1_mutations_count": len(parsed_set),
            "matches_33_of_33_reference": True,
            "q531r_and_s446d_verbatim_hit": True,
            "openfoki_het_v1_literal_hits": 0,
        }

    require("US12766298B2" in r3_doc, "Missing US12766298B2 preliminary transparency record in fetched_patents_supplemental_r3.json")
    rec_298 = r3_doc["US12766298B2"]
    require(isinstance(rec_298, dict), "US12766298B2 record must be a JSON object")
    require(int(rec_298.get("http_status", -1)) == 404, f"US12766298B2 http_status expected 404, got {rec_298.get('http_status')!r}")
    src_298 = str(rec_298.get("source_status", ""))
    gov_298 = str(rec_298.get("governance_status", ""))
    require(
        "preliminary" in src_298.lower() and "PRELIMINARY" in gov_298,
        f"US12766298B2 must be flagged preliminary: source_status={src_298!r}, governance_status={gov_298!r}",
    )
    return {
        "supplemental_r3_records_total": len(r3_doc),
        "verbatim_393_900_verified": per_patent,
        "us12766298b2_http_status": 404,
        "us12766298b2_preliminary_flagged": True,
    }


def run_gate_w5(
    iip75_text: str,
    ws4_catalog: Mapping[str, Any] | None = None,
    ws4_tier1: Mapping[str, Any] | None = None,
    fetched_patents_r3: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    parsed_text = _parse_fenced_fasta_blocks(iip75_text, "text")
    parsed_fusions = _parse_fenced_fasta_blocks(iip75_text, "fasta")

    foki_names = (
        "OpenFokI-Het-v1_L",
        "OpenFokI-Het-v1_R",
        "OpenFokI-Het-v2_L",
        "OpenFokI-Het-v2_R",
        "FokI_WT",
    )
    zfp_names = (
        "ZFP6_OSH1_L2",
        "ZFP6_OSH1_R2",
        "ZFP6_OSH2_L",
        "ZFP6_OSH2_R",
        "ZFP6_B2M_L",
        "ZFP6_B2M_R",
        "ZFP6_CIITA_L",
        "ZFP6_CIITA_R",
    )
    require(len(parsed_text) == 13, f"Expected 13 ```text FASTA entries (5 FokI + 8 ZFP) in IIP-0075, got {len(parsed_text)}")
    require(len(parsed_fusions) == 8, f"Expected 8 ```fasta full-length ZFN fusion entries in IIP-0075, got {len(parsed_fusions)}")

    if ws4_catalog is not None:
        foki_cat = ws4_catalog["foki_seqs"]
        expected_foki_seqs = {
            "OpenFokI-Het-v1_L": foki_cat["Het_v1"]["seq_L"],
            "OpenFokI-Het-v1_R": foki_cat["Het_v1"]["seq_R"],
            "OpenFokI-Het-v2_L": foki_cat["Het_v2"]["seq_L"],
            "OpenFokI-Het-v2_R": foki_cat["Het_v2"]["seq_R"],
            "FokI_WT": foki_cat["WT"]["seq_WT"],
        }
        expected_mut_map: dict[str, Sequence[str]] = {
            "OpenFokI-Het-v1_L": foki_cat["Het_v1"]["left_mutations"],
            "OpenFokI-Het-v1_R": foki_cat["Het_v1"]["right_mutations"],
            "OpenFokI-Het-v2_L": foki_cat["Het_v2"]["left_mutations"],
            "OpenFokI-Het-v2_R": foki_cat["Het_v2"]["right_mutations"],
            "FokI_WT": (),
        }
    else:
        for name in foki_names:
            require(name in parsed_text, f"Missing FokI FASTA entry in IIP-0075: {name}")
        expected_foki_seqs = {name: parsed_text[name]["sequence"] for name in foki_names}
        expected_mut_map = {
            "OpenFokI-Het-v1_L": ("R447E", "R534E"),
            "OpenFokI-Het-v1_R": ("I479K", "E491K"),
            "OpenFokI-Het-v2_L": ("R447D", "R534E"),
            "OpenFokI-Het-v2_R": ("E491R", "Q531R"),
            "FokI_WT": (),
        }
    wt_seq = expected_foki_seqs["FokI_WT"]

    foki_verified: dict[str, dict[str, Any]] = {}
    for name in foki_names:
        require(name in parsed_text, f"Missing FokI FASTA entry in IIP-0075: {name}")
        seq = parsed_text[name]["sequence"]
        hdr_sha = parsed_text[name]["header_sha256"]
        calc_sha = sha256_text(seq)
        require(seq == expected_foki_seqs[name], f"FokI sequence mismatch vs catalog: {name}")
        require(calc_sha == hdr_sha, f"FokI FASTA header SHA-256 mismatch: {name}")

        if name == "OpenFokI-Het-v2_R":
            # Explicitly verify OpenFokI-Het-v2_R hits US 10,975,393 B2 / US 11,827,900 B2 Claim 1(x) {"Q531R"}
            fto = audit_foki_fto_positions(
                wt_seq,
                seq,
                expected_mutations=expected_mut_map[name],
                enforce_zero_393_900=False,
                expected_393_900_hits=("Q531R",),
            )
            _verify_markdown_table_row_binding(
                iip75_text,
                f"`{name}`",
                (f"`{calc_sha}`", "US_HELD_US10975393B2_US11827900B2", "Q531R"),
                "IIP-0075 FokI table (Het-v2_R US_HELD)",
            )
        elif name == "OpenFokI-Het-v2_L":
            fto = audit_foki_fto_positions(
                wt_seq,
                seq,
                expected_mutations=expected_mut_map[name],
                enforce_zero_393_900=True,
            )
            _verify_markdown_table_row_binding(
                iip75_text,
                f"`{name}`",
                (f"`{calc_sha}`", "US_HELD_US10975393B2_US11827900B2"),
                "IIP-0075 FokI table (Het-v2_L US_HELD)",
            )
        else:
            # OpenFokI-Het-v1_L, OpenFokI-Het-v1_R, FokI_WT: 0/8 '790, 0/33 '393/'900, 0/3 triad
            fto = audit_foki_fto_positions(
                wt_seq,
                seq,
                expected_mutations=expected_mut_map[name],
                enforce_zero_393_900=True,
            )
            _verify_markdown_table_row_binding(
                iip75_text,
                f"`{name}`",
                (f"`{calc_sha}`", "`0/8` / `0/33`"),
                "IIP-0075 FokI table",
            )

        foki_verified[name] = {
            "length_aa": len(seq),
            "sha256": calc_sha,
            "mutations": fto["mutations"],
            "sangamo_us10640790_overlap": "0/8",
            "us10975393_us11827900_claim1_literal_overlap": f"{fto['us10975393_us11827900_claim1_overlap_count']}/33",
            "us10975393_us11827900_claim1_hits": fto["us10975393_us11827900_claim1_literal_hits"],
            "catalytic_triad_overlap": "0/3",
        }

    # Verify IIP-0075 explicitly classifies Het-v2 as US_HELD and promotes Het-v1 (with I479K DOE flag)
    require("US_HELD_US10975393B2_US11827900B2" in iip75_text, "IIP-0075 missing US_HELD_US10975393B2_US11827900B2 classification")
    require("OpenFokI-Het-v1" in iip75_text and "I479K" in iip75_text and "doctrine-of-equivalents" in iip75_text.lower(), "IIP-0075 missing OpenFokI-Het-v1 promotion or I479K DOE flag")

    # Programmatic verbatim 33-mutation verification against fetched_patents_supplemental_r3.json (staged mode)
    r3_audit: dict[str, Any] | None = None
    if fetched_patents_r3 is not None:
        het_v1_all_muts = list(foki_verified["OpenFokI-Het-v1_L"]["mutations"]) + list(
            foki_verified["OpenFokI-Het-v1_R"]["mutations"]
        )
        r3_audit = audit_supplemental_r3_patent_corpus(fetched_patents_r3, wt_seq, het_v1_all_muts)

    # Cross-check ws4_tier1_results.json Sangamo audit block (staged mode)
    if ws4_tier1 is not None:
        t1_fto = ws4_tier1["fto_sangamo_us10640790b2_audit"]
        require(t1_fto["all_openfoki_het_zero_overlap_verified"] is True, "WS4 tier1 Sangamo audit not verified")
        require(
            set(t1_fto["sangamo_us10640790b2_claimed_set"]) == SANGAMO_US10640790B2_SET,
            "WS4 tier1 Sangamo residue set mismatch",
        )
        require(
            set(t1_fto["foki_catalytic_triad_protected_set"]) == FOKI_CATALYTIC_TRIAD_SET,
            "WS4 tier1 catalytic triad set mismatch",
        )

    # Verify all 8 isolated 178-aa ZFPs
    zfp_cat_by_name = (
        {f"ZFP6_{z['tag']}": z for z in ws4_catalog["all_8_zfps"]}
        if ws4_catalog is not None
        else {}
    )
    zfp_verified: dict[str, dict[str, Any]] = {}
    zfp_seqs_by_name: dict[str, str] = {}
    for name in zfp_names:
        require(name in parsed_text, f"Missing ZFP FASTA entry in IIP-0075: {name}")
        seq = parsed_text[name]["sequence"]
        hdr_sha = parsed_text[name]["header_sha256"]
        calc_sha = sha256_text(seq)
        if ws4_catalog is not None:
            require(name in zfp_cat_by_name, f"Missing ZFP entry in ws4_tier3_catalog.json: {name}")
            cat_obj = zfp_cat_by_name[name]["zfp_obj"]
            require(seq == cat_obj["protein_sequence"], f"ZFP sequence mismatch vs ws4_tier3_catalog.json: {name}")
        require(len(seq) == 178, f"Expected 178-aa ZFP for {name}, got {len(seq)}")
        require(seq.endswith("TGKKTS") and seq[171] == "H", f"ZFP {name} missing H172 + TGKKTS C-terminal cap")
        require(seq.count("C") == 12, f"Expected 12 Cys in {name}, got {seq.count('C')}")
        require(calc_sha == hdr_sha, f"ZFP FASTA header SHA-256 mismatch: {name}")
        _verify_markdown_table_row_binding(iip75_text, f"`{name}`", (f"`{calc_sha}`",), "IIP-0075 ZFP table")
        zfp_seqs_by_name[name] = seq
        zfp_verified[name] = {
            "length_aa": len(seq),
            "cys_count": seq.count("C"),
            "sha256": calc_sha,
        }

    # Verify all 8 full-length OpenFokI-Het-v1 ZFN fusions (372/375 aa, TGKKTS excised, H172-[LRGS/TGAAARA]-Q384)
    fusion_specs: tuple[tuple[str, str, str, str, int], ...] = (
        ("ZFN_OSH1_L2_HetV1_L", "ZFP6_OSH1_L2", "LRGS", "OpenFokI-Het-v1_L", 372),
        ("ZFN_OSH1_R2_HetV1_R", "ZFP6_OSH1_R2", "LRGS", "OpenFokI-Het-v1_R", 372),
        ("ZFN_OSH2_L_HetV1_L", "ZFP6_OSH2_L", "TGAAARA", "OpenFokI-Het-v1_L", 375),
        ("ZFN_OSH2_R_HetV1_R", "ZFP6_OSH2_R", "TGAAARA", "OpenFokI-Het-v1_R", 375),
        ("ZFN_B2M_L_HetV1_L", "ZFP6_B2M_L", "LRGS", "OpenFokI-Het-v1_L", 372),
        ("ZFN_B2M_R_HetV1_R", "ZFP6_B2M_R", "LRGS", "OpenFokI-Het-v1_R", 372),
        ("ZFN_CIITA_L_HetV1_L", "ZFP6_CIITA_L", "LRGS", "OpenFokI-Het-v1_L", 372),
        ("ZFN_CIITA_R_HetV1_R", "ZFP6_CIITA_R", "LRGS", "OpenFokI-Het-v1_R", 372),
    )
    fusions_verified: dict[str, dict[str, Any]] = {}
    for fusion_id, zfp_id, linker, foki_id, exp_len in fusion_specs:
        require(fusion_id in parsed_fusions, f"Missing full-length fusion in IIP-0075 ```fasta block: {fusion_id}")
        zfp_full = zfp_seqs_by_name[zfp_id]
        require(zfp_full[172:] == "TGKKTS" and zfp_full[171] == "H", f"Unexpected ZFP core boundary on {zfp_id}")
        foki_seq = expected_foki_seqs[foki_id]
        require(foki_seq.startswith("QLVKSE"), f"Unexpected FokI N-terminus on {foki_id}")
        derived_fusion = zfp_full[:172] + linker + foki_seq
        require(len(derived_fusion) == exp_len, f"Derived fusion length mismatch for {fusion_id}: {len(derived_fusion)}")
        require("TGKKTS" not in derived_fusion, f"Uncut TGKKTS cap leaked into {fusion_id}")
        require(f"HQRTH{linker}QLVKSE" in derived_fusion, f"Junction H172-[{linker}]-Q384 missing in {fusion_id}")
        obs_seq = parsed_fusions[fusion_id]["sequence"]
        hdr_sha = parsed_fusions[fusion_id]["header_sha256"]
        calc_sha = sha256_text(derived_fusion)
        require(obs_seq == derived_fusion, f"Full-length fusion byte mismatch in IIP-0075 vs derived sequence: {fusion_id}")
        require(hdr_sha == calc_sha, f"Full-length fusion FASTA header SHA-256 mismatch: {fusion_id}")
        _verify_markdown_table_row_binding(
            iip75_text,
            f"`{fusion_id}`",
            (f"`{exp_len} aa`", f"`{calc_sha}`", f"-[{linker}]-"),
            "IIP-0075 §3.4 full-length fusion table",
        )
        fusions_verified[fusion_id] = {
            "zfp_core_1_172": zfp_id,
            "handel_linker": linker,
            "foki_domain": foki_id,
            "length_aa": exp_len,
            "tgkkts_excised": True,
            "sha256": calc_sha,
        }

    result: dict[str, Any] = {
        "passed": True,
        "scope": "full_staging_with_verbatim_r3_corpus" if r3_audit is not None else "public_installed_iip0075_self_contained",
        "promoted_provisional_primary": "OpenFokI-Het-v1",
        "het_v2_status": "US_HELD_US10975393B2_US11827900B2",
        "het_v1_us10640790_overlap": "0/8",
        "het_v1_us10975393_us11827900_claim1_literal_overlap": "0/33",
        "het_v1_catalytic_triad_overlap": "0/3",
        "het_v2_us10975393_us11827900_claim1_literal_hits": ["Q531R"],
        "foki_sequences_verified_count": len(foki_verified),
        "zfp_sequences_verified_count": len(zfp_verified),
        "full_length_het_v1_fusions_verified_count": len(fusions_verified),
        "foki_verified": foki_verified,
        "zfp_verified": zfp_verified,
        "full_length_fusions_verified": fusions_verified,
    }
    if r3_audit is not None:
        result["supplemental_r3_verbatim_claim1_audit"] = r3_audit
    return result


# ---------------------------------------------------------------------------
# Gate W6: WS3 Public-Safe Diploid Metadata & WS5A OpenSwitch-2 AA Lock
# ---------------------------------------------------------------------------

def _audit_wo2015138852_dual_strand(dna: str, excluded_motifs: Mapping[str, str]) -> dict[str, Any]:
    """Directly scan both + and - strands of a donor DNA against all 9 WO2015138852 14-mers."""
    seq_plus = dna.upper()
    seq_minus = reverse_complement(seq_plus)
    exact_hits = 0
    min_hd = 999
    for motif in excluded_motifs.values():
        k = len(motif)
        for strand_seq in (seq_plus, seq_minus):
            if motif in strand_seq:
                exact_hits += 1
            for i in range(len(strand_seq) - k + 1):
                sub = strand_seq[i : i + k]
                hd = sum(1 for a, b in zip(sub, motif) if a != b)
                if hd < min_hd:
                    min_hd = hd
    return {"exact_hits": exact_hits, "min_hamming_distance": min_hd}


US11788101_ADJUSTED_QUALIFIER_RE = re.compile(
    r"(?:US\s*11,?788,?101\s*B2|US11788101B2)"
    r"(?:(?!(?:US\s*\d|EP\s*\d|WO\s*\d|;|confirmation\s+of\s+any\s+adjusted|leaving\s+confirmation\s+of\s+any\s+adjusted|zero\s+occurrences\s+of\s+an\s+'adjusted'))[^\n]){0,90}"
    r"(?:adjusted\s+expir|adj\.\s*expir|expir[^\n;]{0,25}\(\s*adjusted|2037-03-29[^\n;]{0,20}adjusted)"
    r"|(?:adjusted\s+expir(?:y|ation)|adj\.\s*expir(?:y|ation))[^\n;]{0,30}2037-03-29",
    re.I,
)
ZERO_CROSS_ACTIVATION_RE = re.compile(r"\bzero\s+cross[- ]activation\b", re.I)
ZFN_VALIDATED_RE = re.compile(r"\bZFN-validated\b", re.I)
REMAIN_IN_FORCE_2033_RE = re.compile(r"remain\s+in\s+force\s+until\s+late\s+2033", re.I)
PRIMARY_REGISTER_RE = re.compile(r"\bPrimary-Register\b", re.I)
ENSEMBL_REST_RE = re.compile(r"\bEnsembl\s+REST\b", re.I)


def audit_ws3_public_metadata_governance(ws3_public_doc: Mapping[str, Any]) -> dict[str, Any]:
    """
    Fail-closed governance audit of ws3_public_section9p1_metadata.json:
    - Live UCSC hg38 501-bp digests on OSH-1 & OSH-2 + explicit display 1-based closed vs
      UCSC REST API 0-based half-open conversion (`start=23247305;end=23247806` &
      `start=40882329;end=40882830`) in window_sha256_canonicalization & coordinate fields.
    - Governed editor assignment strictly OpenFokI-Het-v1 (rejects unqualified OpenFokI-Het-v2 in zfn_pair_id).
    - exact_inverted_repeat_matches_ge_10bp == 0 and absence of withdrawn overclaims
      ('zero_snapback_verified' and '100% methylation-insensitive').
    """
    safe_harbors = ws3_public_doc["safe_harbors"]
    expected_windows: dict[str, tuple[str, str, str, str]] = {
        "OSH-1": (
            EXPECTED_OSH1_UCSC_WINDOW_SHA256,
            "chr20:23247306-23247806",
            "chr20:23247305-23247806",
            "start=23247305;end=23247806",
        ),
        "OSH-2": (
            EXPECTED_OSH2_UCSC_WINDOW_SHA256,
            "chr6:40882330-40882830",
            "chr6:40882329-40882830",
            "start=40882329;end=40882830",
        ),
    }
    governed_pairs: dict[str, str] = {}
    for lid, (exp_win_sha, exp_1based, exp_0based, exp_api_query) in expected_windows.items():
        lrec = safe_harbors[lid]
        obs_sha = str(lrec.get("window_sha256", ""))
        require(
            obs_sha == exp_win_sha,
            f"WS3_UCSC_501BP_DIGEST_MISMATCH:{lid}: observed={obs_sha} != expected={exp_win_sha}",
        )
        require(
            str(lrec.get("window_501bp_grch38_1based", "")) == exp_1based,
            f"WS3_UCSC_1BASED_WINDOW_MISMATCH:{lid}: observed={lrec.get('window_501bp_grch38_1based')!r} != {exp_1based!r}",
        )
        require(
            str(lrec.get("window_501bp_grch38_0based", "")) == exp_0based,
            f"WS3_UCSC_0BASED_WINDOW_MISMATCH:{lid}: observed={lrec.get('window_501bp_grch38_0based')!r} != {exp_0based!r}",
        )
        ucsc_live = lrec.get("ucsc_hg38_live_track_audit")
        require(
            isinstance(ucsc_live, dict) and ucsc_live.get("coordinate_system") == "0-based half-open",
            f"WS3_UCSC_COORDINATE_SYSTEM_MISMATCH:{lid}",
        )
        canon = lrec.get("window_sha256_canonicalization")
        require(
            isinstance(canon, str) and len(canon.strip()) >= 20,
            f"WS3_MISSING_WINDOW_SHA256_CANONICALIZATION:{lid}",
        )
        canon_str = str(canon)
        for req_coord_tok in ("1-based closed", "0-based half-open", exp_1based, exp_api_query):
            require(
                req_coord_tok in canon_str,
                f"WS3_COORDINATE_CONVERSION_MISSING:{lid}: missing {req_coord_tok!r} in window_sha256_canonicalization",
            )
        zfn_align = lrec.get("iip0075_zfn_alignment")
        require(isinstance(zfn_align, dict), f"WS3_MISSING_IIP0075_ZFN_ALIGNMENT:{lid}")
        gov_ed = zfn_align.get("governed_editor_candidate")
        require(
            gov_ed == "OpenFokI-Het-v1",
            f"WS3_GOVERNED_EDITOR_VIOLATION:{lid}: expected 'OpenFokI-Het-v1', got {gov_ed!r}",
        )
        pair_id = str(zfn_align.get("zfn_pair_id", ""))
        require(
            "OpenFokI-Het-v1" in pair_id and "OpenFokI-Het-v2" not in pair_id and "Het-v2" not in pair_id,
            f"WS3_ZFN_PAIR_ID_UNQUALIFIED_HETV2_OR_MISMATCH:{lid}:{pair_id!r}",
        )
        governed_pairs[lid] = pair_id

    pd4_ins = ws3_public_doc["pd4_insulators"]
    inv_rep = pd4_ins.get("exact_inverted_repeat_matches_ge_10bp")
    require(
        isinstance(inv_rep, int) and not isinstance(inv_rep, bool) and inv_rep == 0,
        f"WS3_INVERTED_REPEAT_MATCHES_NONZERO:{inv_rep!r}",
    )
    us11788_fto = str(
        pd4_ins.get("verbatim_patent_fto_clearance", {}).get("US11788101B2_Claims_1_and_10_exp_2037_03_29", "")
    )
    require(
        "anticipated expiration 2037-03-29" in us11788_fto
        and "anticipated_expiration" in us11788_fto
        and US11788101_ADJUSTED_QUALIFIER_RE.search(us11788_fto) is None,
        f"WS3_US11788101B2_EXPIRATION_QUALIFIER_MISMATCH:{us11788_fto[:160]!r}",
    )

    serialized_low = json.dumps(ws3_public_doc, sort_keys=True, ensure_ascii=True, allow_nan=False).lower()
    for withdrawn in ("zero_snapback_verified", "100% methylation-insensitive"):
        require(
            withdrawn not in serialized_low,
            f"WS3_WITHDRAWN_OVERCLAIM_PRESENT:{withdrawn!r}",
        )

    # Verify G48-05 4-occupied-site contract & 3-site unoccupied-OSH-2b hold with 0.0 WS7 credit
    dmap = ws3_public_doc["diploid_phased_genotype_map"]
    contract = dmap["clonal_phasing_and_copy_number_contract_g48_05"]
    require(
        list(contract.get("defined_g48_05_release_pathway_required_occupied_sites", []))
        == ["OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"],
        "WS3_G48_05_REQUIRED_4_SITES_MISMATCH",
    )
    require(
        contract.get("three_occupied_site_unoccupied_osh2b_status") == EXPECTED_OSH2B_3SITE_HOLD_STATUS
        and abs(float(contract.get("three_occupied_site_unoccupied_osh2b_ws7_credit", -1.0))) < 1e-12,
        f"WS3_UNOCCUPIED_OSH2B_3SITE_HOLD_CONTRACT_MISMATCH: status={contract.get('three_occupied_site_unoccupied_osh2b_status')!r}, credit={contract.get('three_occupied_site_unoccupied_osh2b_ws7_credit')!r}",
    )
    onull_rec = dmap["genotypes"]["O-Null-v2"]
    require(
        list(onull_rec.get("g48_05_defined_release_required_occupied_sites", []))
        == ["OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"],
        "WS3_ONULL_REQUIRED_4_SITES_MISMATCH",
    )
    require(
        onull_rec.get("unoccupied_osh2b_3site_alternative_disposition") == EXPECTED_OSH2B_3SITE_HOLD_STATUS
        and abs(float(onull_rec.get("unoccupied_osh2b_3site_alternative_ws7_portfolio_credit", -1.0))) < 1e-12,
        f"WS3_ONULL_UNOCCUPIED_OSH2B_HOLD_MISMATCH: disp={onull_rec.get('unoccupied_osh2b_3site_alternative_disposition')!r}",
    )

    return {
        "osh1_ucsc_501bp_window_sha256_verified": True,
        "osh2_ucsc_501bp_window_sha256_verified": True,
        "window_sha256_canonicalization_verified": True,
        "ucsc_display_1based_vs_api_0based_half_open_verified": True,
        "governed_editor_candidate_both_loci": "OpenFokI-Het-v1",
        "governed_zfn_pair_ids": governed_pairs,
        "exact_inverted_repeat_matches_ge_10bp": 0,
        "withdrawn_snapback_and_methylation_overclaims_absent": True,
        "unoccupied_osh2b_3site_held_outside_g48_05_verified": True,
        "unoccupied_osh2b_3site_ws7_credit": 0.0,
        "us11788101b2_anticipated_expiration_2037_03_29_verified": True,
    }


def audit_w6_iip74_dec156_tokens(
    iip74_text: str,
    dec155_156_text: str | None,
) -> None:
    """
    Fail-closed W6 governance token check across IIP-0074 and DEC-156:
    enforces UCSC 1-based vs 0-based API conversion, 3-site unoccupied-OSH-2b hold,
    AP1903-only evaluate_gate0v_composite_release.py scope, second/dual-trigger hold,
    post-registration iCasp8-vs-iCasp9 effector measurement contract hold,
    Gate 5 missing-denominator-with-survivor alignment hold (:4497/:4507),
    standalone (:6085/:6200) vs composite (:3738) unregistered-ID hold separation,
    <= 2.0% cross-activation numeric criterion (zero 'zero cross-activation'), and
    US 11,788,101 B2 anticipated_expiration (2037-03-29, zero 'adjusted' qualifier).
    """
    required_iip74_dec156_tokens = (
        "1-based closed",
        "0-based half-open",
        "start=23247305;end=23247806",
        "start=40882329;end=40882830",
        EXPECTED_OSH2B_3SITE_HOLD_STATUS,
        "evaluate_gate0v_composite_release.py",
        "AP1903",
        EXPECTED_SECOND_DUAL_TRIGGER_HOLD_STATUS,
        EXPECTED_ICASP8_EFFECTOR_HOLD_STATUS,
        EXPECTED_GATE5_MISSING_DENOM_HOLD,
        ":4497",
        ":4507",
        EXPECTED_GATE0V_STANDALONE_UNREG_HOLD,
        EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD,
        ":6085",
        ":6200",
        ":3738",
        "<= 2.0%",
        "2037-03-29",
        "anticipated_expiration",
    )
    require(
        ZERO_CROSS_ACTIVATION_RE.search(iip74_text) is None,
        "IIP0074_ZERO_CROSS_ACTIVATION_OVERCLAIM_FORBIDDEN",
    )
    require(
        US11788101_ADJUSTED_QUALIFIER_RE.search(iip74_text) is None,
        "IIP0074_US11788101B2_ADJUSTED_EXPIRATION_QUALIFIER_FORBIDDEN",
    )
    for tok in required_iip74_dec156_tokens:
        require(
            tok in iip74_text,
            f"IIP0074_MISSING_REQUIRED_GOVERNANCE_TOKEN:{tok!r}",
        )
    if dec155_156_text is not None:
        dec_secs = _extract_dec_sections(dec155_156_text, stop_at_any_h2=False)
        dec156_list = dec_secs.get(156, [])
        require(
            len(dec156_list) == 1,
            f"DEC156_SECTION_MISSING_OR_DUPLICATE: found {len(dec156_list)}",
        )
        dec156_body = dec156_list[0]
        require(
            ZERO_CROSS_ACTIVATION_RE.search(dec156_body) is None,
            "DEC156_ZERO_CROSS_ACTIVATION_OVERCLAIM_FORBIDDEN",
        )
        require(
            US11788101_ADJUSTED_QUALIFIER_RE.search(dec156_body) is None,
            "DEC156_US11788101B2_ADJUSTED_EXPIRATION_QUALIFIER_FORBIDDEN",
        )
        for tok in required_iip74_dec156_tokens:
            require(
                tok in dec156_body,
                f"DEC156_MISSING_REQUIRED_GOVERNANCE_TOKEN:{tok!r}",
            )


def run_gate_w6(
    iip74_text: str,
    ws3_public_doc: Mapping[str, Any],
    ws5a_results: Mapping[str, Any] | None = None,
    ws5a_manifest: Mapping[str, Any] | None = None,
    *,
    dec155_156_text: str | None = None,
) -> dict[str, Any]:
    # 0. Verify live UCSC hg38 501-bp digests, explicit 1-based closed vs UCSC API 0-based half-open
    #    coordinate conversion, governed OpenFokI-Het-v1 alignment, G48-05 4-site hold, iCasp8 hold, & withdrawn-overclaim absence
    ws3_gov_audit = audit_ws3_public_metadata_governance(ws3_public_doc)
    require(
        FORBIDDEN_PRIVATE_HASH_KEY_NAME not in ws3_public_doc,
        "WS3_PUBLIC_FORBIDDEN_PRIVATE_QUARANTINED_HASH_KEY_IN_W6",
    )
    audit_w6_iip74_dec156_tokens(iip74_text, dec155_156_text)

    # 1. Parse verbatim 80-bp locked insulators directly from IIP-0074
    m_l = re.search(
        r"`PD_CTCF_L_HBB5HS5_80_DIV`[^\n]*\n\s*`([ACGT]{80})`",
        iip74_text,
    )
    m_r = re.search(
        r"`PD_CTCF_R_MYCMINE_80_DIV`[^\n]*\n\s*`([ACGT]{80})`",
        iip74_text,
    )
    require(m_l is not None, "Could not parse verbatim 80-bp PD_CTCF_L_HBB5HS5_80_DIV from IIP-0074")
    require(m_r is not None, "Could not parse verbatim 80-bp PD_CTCF_R_MYCMINE_80_DIV from IIP-0074")
    seq_l = m_l.group(1) if m_l is not None else ""
    seq_r = m_r.group(1) if m_r is not None else ""

    gc_l = round(100.0 * (seq_l.count("G") + seq_l.count("C")) / len(seq_l), 2)
    gc_r = round(100.0 * (seq_r.count("G") + seq_r.count("C")) / len(seq_r), 2)
    cpg_l_total = seq_l.count("CG")
    cpg_r_total = seq_r.count("CG")
    cpg_r_core41 = seq_r[20:61].count("CG")
    motif_l = reverse_complement(seq_l)[31:50]
    motif_r = seq_r[30:49]
    sha_l = sha256_text(seq_l)
    sha_r = sha256_text(seq_r)

    require(len(seq_l) == 80 and gc_l == 47.50 and cpg_l_total == 0, f"PD_CTCF_L_HBB5HS5_80_DIV geometry mismatch: len={len(seq_l)}, gc={gc_l}, cpg={cpg_l_total}")
    require(motif_l == "TGACCACTAGAGGGAAGAA" and motif_l.count("CG") == 0, f"PD_CTCF_L motif mismatch: {motif_l}")
    require(max_homopolymer_run(seq_l) == 3, f"PD_CTCF_L max_hp mismatch: {max_homopolymer_run(seq_l)}")
    require(sha_l == EXPECTED_INSULATOR_L_SHA256, f"PD_CTCF_L sha256 mismatch: {sha_l}")

    require(len(seq_r) == 80 and gc_r == 53.75 and cpg_r_total == 6 and cpg_r_core41 == 0, f"PD_CTCF_R_MYCMINE_80_DIV geometry mismatch: len={len(seq_r)}, gc={gc_r}, cpg={cpg_r_total}, core41={cpg_r_core41}")
    require(motif_r == "CTGCCAGTAGAGGGCACAC" and motif_r.count("CG") == 0, f"PD_CTCF_R motif mismatch: {motif_r}")
    require(max_homopolymer_run(seq_r) == 3, f"PD_CTCF_R max_hp mismatch: {max_homopolymer_run(seq_r)}")
    require(sha_r == EXPECTED_INSULATOR_R_SHA256, f"PD_CTCF_R sha256 mismatch: {sha_r}")

    # 2. Verify strictly public-safe clean-room ws3_public_section9p1_metadata.json
    pd4_ins = ws3_public_doc["pd4_insulators"]
    left_ins = pd4_ins["left_insulator"]
    right_ins = pd4_ins["right_insulator"]
    require(
        left_ins["sha256"] == sha_l and left_ins["sequence_5to3_on_donor_plus"] == seq_l,
        "Public WS3 metadata mismatch for PD_CTCF_L_HBB5HS5_80_DIV",
    )
    require(
        right_ins["sha256"] == sha_r and right_ins["sequence_5to3_on_donor_plus"] == seq_r,
        "Public WS3 metadata mismatch for PD_CTCF_R_MYCMINE_80_DIV",
    )

    # 2a. Verify diploid_phased_genotype_map (<= 2 insertions per diploid locus OSH-1, OSH-2)
    dmap = ws3_public_doc.get("diploid_phased_genotype_map")
    require(isinstance(dmap, dict), "Missing diploid_phased_genotype_map in ws3_public_section9p1_metadata.json")
    contract = dmap["clonal_phasing_and_copy_number_contract_g48_05"]
    require(int(contract["copies_per_diploid_locus_max"]) <= 2, "copies_per_diploid_locus_max must be <= 2")
    require(int(contract["copies_per_allele"]) == 1, "copies_per_allele must be 1")
    require(int(contract["total_targeted_single_copy_insertions_per_cell"]) == 4, "total targeted insertions/cell must be 4")
    require(contract["zero_concatemers_required"] is True, "zero_concatemers_required must be True")
    genotypes = dmap["genotypes"]
    expected_genotypes = ("G0_Reference_Switch_Only", "D-Open-v2", "X-Open-v2", "O-Null-v2")
    for gname in expected_genotypes:
        require(gname in genotypes, f"Missing genotype {gname!r} in diploid_phased_genotype_map")
        grec = genotypes[gname]
        require(int(grec["total_targeted_single_copy_insertions"]) == 4, f"Genotype {gname} total insertions != 4")
        osh1_slots = [grec.get("osh1_allele_a"), grec.get("osh1_allele_b")]
        osh2_slots = [grec.get("osh2_allele_a"), grec.get("osh2_allele_b")]
        require(all(isinstance(s, str) and len(s) > 0 for s in osh1_slots) and len(osh1_slots) <= 2, f"Genotype {gname} OSH-1 diploid slots invalid")
        require(all(isinstance(s, str) and len(s) > 0 for s in osh2_slots) and len(osh2_slots) <= 2, f"Genotype {gname} OSH-2 diploid slots invalid")
    deferred = dmap.get("deferred_follow_on_arms_outside_7_donor_single_tu_lock", {})
    require("O-miR-Open" in deferred and "Arm-Z-Open-EP" in deferred, "Deferred follow-on arms missing in diploid_phased_genotype_map")

    # 2b. Verify UCSC hg38 phastCons100way & rmsk tracks recorded on OSH-1 and OSH-2
    safe_harbors = ws3_public_doc["safe_harbors"]
    ucsc_tracks_summary: dict[str, dict[str, Any]] = {}
    for lid in ("OSH-1", "OSH-2"):
        lrec = safe_harbors[lid]
        ucsc = lrec.get("ucsc_hg38_live_track_audit")
        require(isinstance(ucsc, dict), f"Missing ucsc_hg38_live_track_audit for {lid}")
        require(ucsc.get("genome_build") == "hg38", f"Expected hg38 UCSC genome_build for {lid}")
        require(
            "window_501bp_phastcons100way_min" in lrec
            and "window_501bp_phastcons100way_mean" in lrec
            and "window_501bp_phastcons100way_max" in lrec,
            f"Missing UCSC phastCons100way fields for {lid}",
        )
        require(
            "canonical_800bp_rmsk_overlap_bp" in lrec
            and "primary_recentered_800bp_rmsk_overlap_bp" in lrec
            and "backup_800bp_rmsk_overlap_bp" in lrec,
            f"Missing UCSC rmsk 800-bp fields for {lid}",
        )
        ucsc_tracks_summary[lid] = {
            "window_sha256": str(lrec["window_sha256"]),
            "phastcons100way_min": float(lrec["window_501bp_phastcons100way_min"]),
            "phastcons100way_mean": float(lrec["window_501bp_phastcons100way_mean"]),
            "phastcons100way_max": float(lrec["window_501bp_phastcons100way_max"]),
            "canonical_800bp_rmsk_bp": int(lrec["canonical_800bp_rmsk_overlap_bp"]),
            "primary_recentered_800bp_rmsk_bp": int(lrec["primary_recentered_800bp_rmsk_overlap_bp"]),
            "backup_800bp_rmsk_bp": int(lrec["backup_800bp_rmsk_overlap_bp"]),
        }

    # 2c. Verify WO2015138852 motifs & 37/37 US 11,788,101 B2 Table 2 loci (legacy JSON key preserved)
    wo_motifs = ws3_public_doc["wo2015138852_excluded_seq_ids_1_to_9"]
    require(len(wo_motifs) == 9, f"Expected 9 WO2015138852 SEQ ID NOs, got {len(wo_motifs)}")
    require(
        "Table 2" in str(ws3_public_doc.get("us11788101_source_table_correction", "")),
        "Missing US 11,788,101 B2 Table 2 source_table_correction annotation",
    )
    table2_loci = ws3_public_doc["us11788101_table3_all_37_loci_grch38"]
    require(len(table2_loci) == 37, f"Expected 37 US11788101B2 Table 2 GRCh38 loci, got {len(table2_loci)}")

    interval_re = re.compile(r"^(chr[0-9XY]+):(\d+)-(\d+)$")

    def _locus_span(lid: str) -> tuple[str, str, int, int]:
        lrec = safe_harbors[lid]
        m_lha = interval_re.match(str(lrec["lha_400bp_coords_1based"]))
        m_rha = interval_re.match(str(lrec["rha_400bp_coords_1based"]))
        require(m_lha is not None and m_rha is not None, f"Malformed LHA/RHA coords in WS3 public metadata for {lid}")
        assert_lha = m_lha.groups() if m_lha is not None else ("", "0", "0")
        assert_rha = m_rha.groups() if m_rha is not None else ("", "0", "0")
        require(assert_lha[0] == assert_rha[0] == lrec["chrom"], f"Chrom mismatch for {lid}")
        return (lid, assert_lha[0], int(assert_lha[1]), int(assert_rha[2]))

    protected_intervals: tuple[tuple[str, str, int, int], ...] = (
        _locus_span("OSH-1"),
        _locus_span("OSH-2"),
        (
            "PD_CTCF_L_HBB5HS5_80_DIV",
            str(left_ins["chrom"]),
            int(left_ins["start_1based"]),
            int(left_ins["end_1based"]),
        ),
        (
            "PD_CTCF_R_MYCMINE_80_DIV",
            str(right_ins["chrom"]),
            int(right_ins["start_1based"]),
            int(right_ins["end_1based"]),
        ),
    )
    require(
        protected_intervals
        == (
            ("OSH-1", "chr20", 23247157, 23247956),
            ("OSH-2", "chr6", 40882181, 40882980),
            ("PD_CTCF_L_HBB5HS5_80_DIV", "chr11", 5291403, 5291482),
            ("PD_CTCF_R_MYCMINE_80_DIV", "chr8", 127734076, 127734155),
        ),
        f"WS3 public metadata protected interval coordinates drifted: {protected_intervals}",
    )
    for elem_name, chrom, start, end in protected_intervals:
        for t2 in table2_loci:
            if t2["grch38_chrom"] == chrom:
                t_start = int(t2["grch38_start"])
                t_end = int(t2["grch38_end"])
                overlaps = not (end < t_start or start > t_end)
                require(not overlaps, f"US11788101B2 Table 2 overlap detected: {elem_name} vs {t2['locus_id']}")

    for lid in ("OSH-1", "OSH-2"):
        clr = safe_harbors[lid]["us11788101_table3_grch38_clearance"]
        require(clr["audited_table3_locus_count"] == 37 and clr["zero_table3_overlap"] is True, f"Table 2 clearance failed on {lid}")

    all_donors_map = ws3_public_doc["locked_donors_7_plus_1_backup"]
    require(len(all_donors_map) == 8, f"Expected 8 donors (7 locked + 1 Stage-0 backup), got {len(all_donors_map)}")
    locked_count = sum(1 for d in all_donors_map.values() if d.get("tier") != "STAGE0_BACKUP_DIAG")
    backup_count = sum(1 for d in all_donors_map.values() if d.get("tier") == "STAGE0_BACKUP_DIAG")
    require(locked_count == 7 and backup_count == 1, f"Expected 7 locked + 1 backup donor, got {locked_count}+{backup_count}")

    donors_verified: dict[str, dict[str, Any]] = {}
    for did in sorted(all_donors_map.keys()):
        drec = all_donors_map[did]
        dna = str(drec["full_itr_to_itr_dna"]).upper()
        require(len(dna) == int(drec["itr_to_itr_bp"]), f"Donor {did} length mismatch")
        require(len(dna) <= 4700, f"Donor {did} exceeds 4,700 bp AAV6 ceiling: {len(dna)}")
        calc_itr_sha = sha256_text(dna)
        require(calc_itr_sha == drec["itr_sha256"], f"Donor {did} ITR-to-ITR SHA-256 mismatch")

        parts = drec["part_layout"]
        l_parts = [p for p in parts if p["part"] == "PD_CTCF_L_HBB5HS5_80_DIV"]
        r_parts = [p for p in parts if p["part"] == "PD_CTCF_R_MYCMINE_80_DIV"]
        require(len(l_parts) == 1 and len(r_parts) == 1, f"Donor {did} missing locked PD4 insulators in part_layout")
        l_sub = dna[l_parts[0]["start_1based"] - 1 : l_parts[0]["end_1based"]]
        r_sub = dna[r_parts[0]["start_1based"] - 1 : r_parts[0]["end_1based"]]
        require(l_sub == seq_l, f"Donor {did} embedded left insulator does not match verbatim IIP-0074 sequence")
        require(r_sub == seq_r, f"Donor {did} embedded right insulator does not match verbatim IIP-0074 sequence")

        pay_dna = dna[l_parts[0]["start_1based"] - 1 : r_parts[0]["end_1based"]]
        calc_pay_sha = sha256_text(pay_dna)
        require(calc_pay_sha == drec["payload_sha256"], f"Donor {did} payload SHA-256 mismatch")

        wo_audit = _audit_wo2015138852_dual_strand(dna, wo_motifs)
        require(wo_audit["exact_hits"] == 0, f"Donor {did} has WO2015138852 exact hit(s): {wo_audit['exact_hits']}")
        require(wo_audit["min_hamming_distance"] == 2, f"Donor {did} minHD={wo_audit['min_hamming_distance']} != 2")
        _verify_markdown_table_row_binding(
            iip74_text,
            f"`{did}`",
            (f"`{len(dna):,}`", f"`{calc_pay_sha}`", f"`{calc_itr_sha}`"),
            "IIP-0074 §2.1 donor table",
        )
        donors_verified[did] = {
            "canonical_locus": drec["locus"],
            "itr_to_itr_bp": len(dna),
            "le_4700_bp": True,
            "payload_sha256": calc_pay_sha,
            "itr_to_itr_sha256": calc_itr_sha,
            "wo2015138852_hits": 0,
            "wo2015138852_min_hd": wo_audit["min_hamming_distance"],
        }

    # 3. Verify OpenSwitch-2 byte-for-byte translated DNA -> AA SHA-256 lock (+ optional private WS5A results/manifest in staged mode)
    switch2_verified: dict[str, dict[str, Any]] = {}
    switch2_pairs = (
        ("OSH2_Switch2_C_Cterm", "Switch2_C_Cterm", 597, EXPECTED_SWITCH2_C_AA_SHA256),
        ("OSH2_Switch2_D_Cterm_DEVDGGSP", "Switch2_D_Cterm_DEVDGGSP", 605, EXPECTED_SWITCH2_D_AA_SHA256),
    )
    osw2_res = ws5a_results["openswitch2"] if ws5a_results is not None else None
    ws5a_frozen_ver = ws3_public_doc["ws5a_frozen_switch2_verification"]
    for donor_id, sw_key, exp_len, exp_sha in switch2_pairs:
        drec = all_donors_map[donor_id]
        dna = str(drec["full_itr_to_itr_dna"]).upper()
        cds_parts = [p for p in drec["part_layout"] if "REVCASP3" in p["part"]]
        require(len(cds_parts) == 1, f"Missing REVCASP3 CDS part in {donor_id}")
        cds_dna = dna[cds_parts[0]["start_1based"] - 1 : cds_parts[0]["end_1based"]]
        translated_aa = translate_cds_dna(cds_dna)
        require(len(translated_aa) == exp_len, f"Unexpected AA length for {sw_key}: {len(translated_aa)}")
        calc_aa_sha = sha256_text(translated_aa)
        require(calc_aa_sha == exp_sha, f"AA SHA-256 mismatch for {sw_key}: {calc_aa_sha}")
        require(
            ws5a_frozen_ver[sw_key]["aa_sha256"] == calc_aa_sha
            and int(ws5a_frozen_ver[sw_key]["length_aa"]) == exp_len,
            f"WS3 public ws5a_frozen_switch2_verification mismatch for {sw_key}",
        )
        require(calc_aa_sha in iip74_text, f"AA SHA-256 missing in IIP-0074 for {sw_key}")
        sw_entry: dict[str, Any] = {
            "donor_id": donor_id,
            "length_aa": len(translated_aa),
            "aa_sha256": calc_aa_sha,
            "translated_cds_exact_match_public_lock": True,
        }
        if ws5a_manifest is not None:
            manifest_rec = ws5a_manifest["openswitch2"][sw_key]
            manifest_aa = str(manifest_rec["sequence"])
            require(translated_aa == manifest_aa, f"Translated AA mismatch vs WS5A manifest for {sw_key}")
            require(int(manifest_rec["length_aa"]) == exp_len, f"WS5A manifest length_aa mismatch for {sw_key}")
            require(manifest_rec["sha256"] == calc_aa_sha, f"WS5A manifest sha256 mismatch for {sw_key}")
            sw_entry["translated_cds_exact_match_ws5a_manifest"] = True
        if osw2_res is not None:
            mat = osw2_res["construct_3engine_matrix"][sw_key]["homodimer_2OHT"]
            for eng in ("openfold3", "protenix_v1", "boltz2_v221"):
                require(
                    mat[eng]["best"]["geometry"]["oht_chains_distinct"] is True,
                    f"WS5A {sw_key} {eng} homodimer distinct OHT check failed",
                )
            sw_entry["three_engine_homodimer_oht_distinct"] = True
        switch2_verified[sw_key] = sw_entry

    md_clashes: int | None = None
    if osw2_res is not None:
        md_rec = osw2_res["explicit_solvent_openmm_md"]
        require(md_rec["duration_ns"] == 5.0, f"Expected 5.0 ns Switch2 MD, got {md_rec['duration_ns']}")
        md_clashes = int(md_rec["snapshot_final"]["ert2_to_casp3_clashes_lt2A"])
        require(
            md_clashes == 0,
            f"Expected 0 final Switch2 MD clashes, got {md_clashes}",
        )

    out_w6: dict[str, Any] = {
        "passed": True,
        "primary_ws3_source": (
            "iip_wave_drafts/ws3_public_section9p1_metadata.json"
            if ws5a_results is not None
            else "data/extracted/ws3_public_section9p1_metadata.json"
        ),
        "decoupled_from_private_ws3_json": True,
        "private_ws3_archive_required": False,
        "zero_private_quarantined_source_hash_in_public_metadata": True,
        "rule_c3_raw_alphagenome2_scores_exported": False,
        "evaluate_gate0v_ap1903_only_and_second_dual_trigger_hold_verified": True,
        "icasp8_effector_measurement_contract_hold_verified": True,
        "unoccupied_osh2b_3site_held_outside_g48_05_verified": True,
        "ws3_governance_and_ucsc_digest_audit": ws3_gov_audit,
        "diploid_phased_genotype_map_verified": True,
        "copies_per_diploid_locus_max": int(contract["copies_per_diploid_locus_max"]),
        "ucsc_hg38_phastcons_and_rmsk_tracks_verified": ucsc_tracks_summary,
        "insulators_verified": {
            "PD_CTCF_L_HBB5HS5_80_DIV": {
                "length_bp": len(seq_l),
                "gc_pct": gc_l,
                "total_cpgs": cpg_l_total,
                "motif_cpgs": 0,
                "max_hp": max_homopolymer_run(seq_l),
                "sha256": sha_l,
            },
            "PD_CTCF_R_MYCMINE_80_DIV": {
                "length_bp": len(seq_r),
                "gc_pct": gc_r,
                "total_cpgs": cpg_r_total,
                "motif_cpgs": 0,
                "core41_cpgs": cpg_r_core41,
                "max_hp": max_homopolymer_run(seq_r),
                "sha256": sha_r,
            },
        },
        "us11788101_table2_loci_cleared_in_ws3_metadata": "37/37",
        "us11788101_table2_clearance_provenance": "ws3_public_metadata_grch38_intervals_not_direct_verbatim_table2_replay",
        "locked_donors_verified_count": 7,
        "stage0_backup_donors_verified_count": 1,
        "all_donors_le_4700_bp": True,
        "all_donors_zero_wo2015138852_hits_minhd_2": True,
        "donors_verified": donors_verified,
        "openswitch2_aa_lock": switch2_verified,
    }
    if md_clashes is not None:
        out_w6["openswitch2_md_5ns_final_clashes"] = md_clashes
    return out_w6


# ---------------------------------------------------------------------------
# Gate W7: WS1, WS6 v1.7.8 & WS7 v2.14.0 Two-Tier Earned-Only Parity & Zero Credit
# ---------------------------------------------------------------------------

def audit_ws1_claim_chart_constraints(ws1_doc: Mapping[str, Any]) -> dict[str, Any]:
    """
    Fail-closed audit of WS1 `track2_v2_claim_chart_constraints.json`:
    - Schema version == `track2_v2_ws1_claim_chart_constraints_v1.3.0_round5_reconciled`.
    - `round5_ws1_operative_claim_scope_closures.round9_harvard_gsis_screening_trigger_qualification`
      present with classification `CONSERVATIVE_FTO_SCREENING_TRIGGER_NOT_STANDALONE_COVERAGE_DEFINITION`,
      US commercial hold `2034-10-14` (`earliest_unencumbered_us_date == "2034-10-15"`),
      counsel gate `GATE-46-FTO-LEGAL`, and all 5 archived Harvard grants carrying instrument-specific
      predicates beyond the shared in vitro GSIS screening trigger.
    - `round5_ws1_operative_claim_scope_closures.round10_ws1_us12559867b2_and_wo2018039448_closures`
      present with Cornell `US12559867B2` reclassified
      `UNRESOLVED_PENDING_OPERATIVE_FORMULA_RETRIEVAL_AND_WRITTEN_COUNSEL_REVIEW`
      (`categorical_exclusion_withdrawn is True`) AND `WO2018039448A1` (no verbatim record in frozen
      corpora) / `US20240092844A1` (archived `2024-03-21` published A1 + metadata only, no amended
      pending claim set) under provisional family holds preserving all operative legal holds.
    - `round5_ws1_operative_claim_scope_closures.round11_ws1_vertex_janssen_betao2_a1_closures`
      present with Vertex `US12049645B2` Claim 13 independent predicate & counterexample, Janssen
      `EP4194548B1` unresolved, Beta-O2 separately charted grants `US8012500B2`/`US8444630B2`/`US9540630B2`,
      and `US20240092844A1` archived Claim 1 verbatim only + count `20` + later register metadata.
    - `round5_ws1_operative_claim_scope_closures.round12_ws1_spelling_assignee_and_a1_count_closures`
      present with Janssen `UCN0646` vs `UNC0646`, Sangamo `'393`/`'900` expiry separation, ZFDesign
      per-publication archived assignees, and `US20250191685A1` declared A1 count `27` + Claim 1 verbatim ONLY.
    - `round5_ws1_operative_claim_scope_closures.round13_ws1_cnrs_ep3474911b1_claim1_vs_claim13_closure`
      present with separate charting of CNRS `EP3474911B1` Method Claim 1 (`:4357`) vs Product Claim 13
      (`:4448`, final aryl-amino formula (VI), `method_route_avoidance_establishes_product_claim_13_non_coverage is False`)
      vs `US11383008B2` sole independent Method Claim 1 (`:5760`), PLUS `US11788101B2` `anticipated_expiration`
      (`2037-03-29`, zero `'adjusted'` qualifier in constraints JSON).
    """
    require(isinstance(ws1_doc, Mapping), "WS1 claim chart constraints must be a JSON object")
    require(
        ws1_doc.get("schema_version") == EXPECTED_WS1_SCHEMA_VERSION,
        f"WS1_SCHEMA_VERSION_MISMATCH: expected {EXPECTED_WS1_SCHEMA_VERSION!r}, got {ws1_doc.get('schema_version')!r}",
    )
    closures = ws1_doc.get("round5_ws1_operative_claim_scope_closures")
    require(isinstance(closures, Mapping), "WS1 missing round5_ws1_operative_claim_scope_closures")
    r9_harv = closures.get("round9_harvard_gsis_screening_trigger_qualification")
    require(
        isinstance(r9_harv, Mapping),
        "WS1_MISSING_ROUND9_HARVARD_GSIS_SCREENING_TRIGGER_QUALIFICATION",
    )
    require(
        r9_harv.get("classification") == EXPECTED_HARVARD_GSIS_CLASSIFICATION,
        f"WS1_HARVARD_GSIS_CLASSIFICATION_MISMATCH: got {r9_harv.get('classification')!r}",
    )
    require(
        r9_harv.get("us_commercial_hold_until") == "2034-10-14"
        and r9_harv.get("earliest_unencumbered_us_date") == "2034-10-15"
        and r9_harv.get("counsel_review_gate") == "GATE-46-FTO-LEGAL",
        f"WS1_HARVARD_US_COMMERCIAL_HOLD_MISMATCH: {r9_harv.get('us_commercial_hold_until')!r} / {r9_harv.get('earliest_unencumbered_us_date')!r}",
    )
    grants = r9_harv.get("archived_five_grant_independent_claim_predicates")
    expected_five = {
        "US10030229B2",
        "US10655106B2",
        "US11827905B2",
        "US12049646B2",
        "US12054745B2",
    }
    require(
        isinstance(grants, Mapping) and set(grants.keys()) == expected_five,
        f"WS1_HARVARD_FIVE_GRANT_PREDICATES_MISMATCH: {sorted(grants.keys()) if isinstance(grants, Mapping) else None}",
    )
    for g_id in sorted(expected_five):
        grec = grants[g_id]
        require(
            isinstance(grec, Mapping)
            and isinstance(grec.get("gsis_predicate"), str)
            and (
                "gsis" in grec["gsis_predicate"].lower()
                or "glucose-stimulated insulin secretion" in grec["gsis_predicate"].lower()
            ),
            f"WS1_HARVARD_GRANT_MISSING_GSIS_PREDICATE:{g_id}",
        )
        add_preds = grec.get("additional_instrument_specific_predicates")
        require(
            isinstance(add_preds, list) and len(add_preds) >= 2,
            f"WS1_HARVARD_GRANT_MISSING_ADDITIONAL_PREDICATES:{g_id}",
        )

    r10 = closures.get("round10_ws1_us12559867b2_and_wo2018039448_closures")
    require(
        isinstance(r10, Mapping),
        "WS1_MISSING_ROUND10_US12559867B2_AND_WO2018039448_CLOSURES",
    )
    cornell = r10.get("cornell_us12559867b2_unresolved_formula_closure")
    require(
        isinstance(cornell, Mapping)
        and cornell.get("patent_id") == "US12559867B2"
        and cornell.get("status") == EXPECTED_US12559867B2_HOLD_STATUS
        and cornell.get("categorical_exclusion_withdrawn") is True
        and isinstance(cornell.get("counsel_review_gates"), list)
        and "GATE-46-FTO-LEGAL" in cornell["counsel_review_gates"]
        and "GATE-47-FTO-2026" in cornell["counsel_review_gates"],
        f"WS1_CORNELL_US12559867B2_CLOSURE_MISMATCH: {cornell!r}",
    )
    wo_us = r10.get("wo2018039448a1_and_us20240092844a1_archived_publication_and_provisional_holds")
    require(
        isinstance(wo_us, Mapping)
        and wo_us.get("wo2018039448a1_status") == EXPECTED_WO2018039448A1_HOLD_STATUS
        and wo_us.get("us20240092844a1_status") == EXPECTED_US20240092844A1_HOLD_STATUS
        and wo_us.get("operative_legal_holds_preserved") is True
        and wo_us.get("counsel_review_gate") == "GATE-46-FTO-LEGAL"
        and "no verbatim" in str(wo_us.get("wo2018039448a1_corpus_boundary", "")).lower()
        and "2024-03-21" in str(wo_us.get("us20240092844a1_corpus_boundary", ""))
        and "no amended" in str(wo_us.get("us20240092844a1_corpus_boundary", "")).lower(),
        f"WS1_WO2018039448_US20240092844_CLOSURE_MISMATCH: {wo_us!r}",
    )

    # Round 11 closures: Vertex US12049645B2 Claim 13, Janssen EP4194548B1, Beta-O2 separate grants, US20240092844A1 Claim 1 only
    r11 = closures.get("round11_ws1_vertex_janssen_betao2_a1_closures")
    require(
        isinstance(r11, Mapping),
        "WS1_MISSING_ROUND11_VERTEX_JANSSEN_BETAO2_A1_CLOSURES",
    )
    vtx = r11.get("vertex_per_claim_independent_predicates_and_regression_examples")
    require(
        isinstance(vtx, Mapping)
        and vtx.get("counsel_review_gate") == "GATE-46-FTO-LEGAL"
        and vtx.get("mandatory_written_counsel_hold_retained") is True
        and vtx.get("us12049645b2_claim13_cross_grant_size_or_marker_pct_applied") is False
        and vtx.get("us11992506b2_four_quadrant_rule_preserved") is True,
        f"WS1_R11_VERTEX_PER_CLAIM_CLOSURE_MISMATCH: {vtx!r}",
    )
    vtx_ce13 = vtx.get("us12049645b2_claim13_independent_regression_counterexample")
    require(
        isinstance(vtx_ce13, Mapping)
        and vtx_ce13.get("satisfies_us12049645b2_claim13") is True
        and vtx_ce13.get("misses_size_75_250_um_trigger") is True
        and vtx_ce13.get("misses_other_vertex_marker_percentage_triggers") is True
        and int(vtx_ce13.get("nkx61_neg_isl1_neg_pct", 99)) < 6,
        f"WS1_R11_US12049645B2_CLAIM13_COUNTEREXAMPLE_MISMATCH: {vtx_ce13!r}",
    )
    vtx_c13 = vtx.get("charted_vertex_independent_claims", {}).get("US12049645B2_Claim_13")
    require(
        isinstance(vtx_c13, Mapping)
        and vtx_c13.get("patent_id") == "US12049645B2"
        and int(vtx_c13.get("claim_number", -1)) == 13
        and vtx_c13.get("cluster_size_predicate_recited") is False
        and vtx_c13.get("isl1_percentage_threshold_recited") is False,
        f"WS1_R11_US12049645B2_CLAIM13_RECORD_MISMATCH: {vtx_c13!r}",
    )

    jan = r11.get("janssen_ep4194548b1_unresolved_european_divisional_closure")
    require(
        isinstance(jan, Mapping)
        and jan.get("patent_id") == "EP4194548B1"
        and jan.get("status") == EXPECTED_EP4194548B1_HOLD_STATUS
        and jan.get("blanket_janssen_family_clearance_removed") is True
        and jan.get("operative_claim_text_in_frozen_corpora") is False
        and isinstance(jan.get("counsel_review_gates"), list)
        and "GATE-46-FTO-LEGAL" in jan["counsel_review_gates"]
        and "GATE-47-FTO-2026" in jan["counsel_review_gates"],
        f"WS1_R11_JANSSEN_EP4194548B1_CLOSURE_MISMATCH: {jan!r}",
    )

    bo2 = r11.get("beta_o2_separately_charted_grants_distinct_priority_chains_closure")
    require(
        isinstance(bo2, Mapping)
        and bo2.get("us8043271b2_erroneous_same_family_label_removed") is True
        and isinstance(bo2.get("us8043271b2_family_anchor"), Mapping)
        and bo2["us8043271b2_family_anchor"].get("patent_id") == "US8043271B2",
        f"WS1_R11_BETA_O2_ANCHOR_MISMATCH: {bo2!r}",
    )
    bo2_sep = bo2.get("separately_charted_expired_beta_o2_grants")
    expected_bo2_sep = {"US8012500B2", "US8444630B2", "US9540630B2"}
    require(
        isinstance(bo2_sep, Mapping) and set(bo2_sep.keys()) == expected_bo2_sep,
        f"WS1_R11_BETA_O2_SEPARATE_GRANTS_SET_MISMATCH: {sorted(bo2_sep.keys()) if isinstance(bo2_sep, Mapping) else None}",
    )
    for bpid in sorted(expected_bo2_sep):
        brec = bo2_sep[bpid]
        require(
            isinstance(brec, Mapping)
            and brec.get("relationship_to_us8043271b2") == EXPECTED_BETA_O2_SEPARATE_GRANT_REL,
            f"WS1_R11_BETA_O2_GRANT_RELATIONSHIP_MISMATCH:{bpid}:{brec!r}",
        )

    a1_r11 = r11.get("us20240092844a1_archived_claim1_only_and_metadata_closure")
    require(
        isinstance(a1_r11, Mapping)
        and a1_r11.get("patent_id") == "US20240092844A1"
        and a1_r11.get("status") == EXPECTED_US20240092844A1_R11_HOLD_STATUS
        and a1_r11.get("operative_legal_holds_preserved") is True
        and int(a1_r11.get("claims_count_declared", -1)) == 20
        and a1_r11.get("verbatim_claims_retained_in_frozen_archives") == [1]
        and a1_r11.get("dependent_claims_2_to_20_replayable_verbatim_from_frozen_archives") is False
        and a1_r11.get("amended_prosecution_claim_set_in_frozen_archives") is False
        and isinstance(a1_r11.get("later_prosecution_register_event_metadata"), list)
        and len(a1_r11["later_prosecution_register_event_metadata"]) >= 3,
        f"WS1_R11_US20240092844A1_CLAIM1_ONLY_CLOSURE_MISMATCH: {a1_r11!r}",
    )

    # Spelling, expiry-qualifier, ZFDesign per-publication assignee, & US20250191685A1 declared A1 count 27 closures
    sp_cl = closures.get("round12_ws1_spelling_assignee_and_a1_count_closures")
    require(
        isinstance(sp_cl, Mapping),
        "WS1_MISSING_SPELLING_ASSIGNEE_AND_A1_COUNT_CLOSURES",
    )
    jan_sp = sp_cl.get("janssen_ucn0646_vs_unc0646_instrument_spelling_closure")
    require(
        isinstance(jan_sp, Mapping)
        and jan_sp.get("chemical_and_legal_equivalence_reserved_for_counsel") is True
        and isinstance(jan_sp.get("counsel_review_gates"), list)
        and "GATE-46-FTO-LEGAL" in jan_sp["counsel_review_gates"]
        and "GATE-47-FTO-2026" in jan_sp["counsel_review_gates"],
        f"WS1_JANSSEN_SPELLING_CLOSURE_MISMATCH: {jan_sp!r}",
    )
    by_inst = jan_sp.get("preserved_spellings_by_instrument")
    require(
        isinstance(by_inst, Mapping)
        and by_inst.get("EP3472303B1", {}).get("printed_0646_spelling") == "UCN0646"
        and by_inst.get("WO2017222879A1", {}).get("printed_0646_spelling") == "UCN0646"
        and by_inst.get("US10633635B2", {}).get("printed_0646_spelling") == "UNC0646"
        and by_inst.get("US20240417693A1", {}).get("printed_0646_spelling") == "UNC0646"
        and "US11952591B2" in by_inst
        and by_inst["US11952591B2"].get("printed_0646_spelling") is None,
        f"WS1_JANSSEN_BY_INSTRUMENT_SPELLING_MISMATCH: {by_inst!r}",
    )

    sang_exp = sp_cl.get("sangamo_us10975393b2_vs_us11827900b2_expiry_qualifier_separation")
    require(
        isinstance(sang_exp, Mapping)
        and sang_exp.get("conflated_single_date_references_removed") is True
        and isinstance(sang_exp.get("US10975393B2"), Mapping)
        and sang_exp["US10975393B2"].get("expiration_type") == "adjusted_expiration"
        and sang_exp["US10975393B2"].get("adjusted_expiration") == "2037-11-13"
        and isinstance(sang_exp.get("US11827900B2"), Mapping)
        and sang_exp["US11827900B2"].get("expiration_type") == "anticipated_expiration"
        and sang_exp["US11827900B2"].get("anticipated_expiration") == "2037-08-24"
        and sang_exp["US11827900B2"].get("adjusted_expiration") is None
        and sang_exp["US11827900B2"].get("no_adjusted_expiration_in_supplemental_archive") is True,
        f"WS1_SANGAMO_EXPIRY_SEPARATION_MISMATCH: {sang_exp!r}",
    )

    zfd_ass = sp_cl.get("zfdesign_per_publication_archived_assignee_separation")
    require(
        isinstance(zfd_ass, Mapping)
        and zfd_ass.get("operative_claim_counsel_hold_retained") is True
        and zfd_ass.get("counsel_review_gate") == "GATE-46-FTO-LEGAL"
        and isinstance(zfd_ass.get("WO2023097406A1"), Mapping)
        and zfd_ass["WO2023097406A1"].get("assignee_archived") == "University of Toronto"
        and zfd_ass["WO2023097406A1"].get("includes_nyu") is False
        and isinstance(zfd_ass.get("US20250191685A1"), Mapping)
        and zfd_ass["US20250191685A1"].get("assignee_archived") == "University of Toronto"
        and zfd_ass["US20250191685A1"].get("includes_nyu") is False
        and isinstance(zfd_ass.get("US20240092844A1"), Mapping)
        and zfd_ass["US20240092844A1"].get("assignee_archived") == "University of Toronto; New York University"
        and zfd_ass["US20240092844A1"].get("includes_nyu") is True,
        f"WS1_ZFDESIGN_ASSIGNEE_SEPARATION_MISMATCH: {zfd_ass!r}",
    )

    a1_27 = sp_cl.get("us20250191685a1_declared_a1_count_and_claim1_only_boundary")
    require(
        isinstance(a1_27, Mapping)
        and a1_27.get("patent_id") == "US20250191685A1"
        and int(a1_27.get("claims_count_declared_a1_publication", -1)) == 27
        and a1_27.get("verbatim_claims_retained_in_archive") == [1]
        and a1_27.get("claims_2_to_27_replayable_verbatim_from_archive") is False
        and a1_27.get("register_entries_establish_current_operative_pending_claims") is False
        and a1_27.get("operative_pending_claim_count_and_scope_counsel_gate") == "GATE-46-FTO-LEGAL",
        f"WS1_US20250191685A1_DECLARED_COUNT_27_CLOSURE_MISMATCH: {a1_27!r}",
    )

    # CNRS EP3474911B1 Claim 1 (:4357) vs Product Claim 13 (:4448, formula (VI)) vs US11383008B2 Claim 1 (:5760) + US11788101B2 anticipated_expiration
    cnrs_cl = closures.get("round13_ws1_cnrs_ep3474911b1_claim1_vs_claim13_closure")
    require(
        isinstance(cnrs_cl, Mapping),
        "WS1_MISSING_CNRS_EP3474911B1_CLAIM1_VS_CLAIM13_CLOSURE",
    )
    require(
        cnrs_cl.get("method_and_product_claims_charted_separately") is True
        and cnrs_cl.get("method_route_avoidance_establishes_product_claim_13_non_coverage") is False
        and cnrs_cl.get("counsel_sign_off_status") == EXPECTED_CNRS_COUNSEL_SIGN_OFF_STATUS
        and isinstance(cnrs_cl.get("counsel_review_gates"), list)
        and "GATE-46-FTO-LEGAL" in cnrs_cl["counsel_review_gates"]
        and "GATE-47-FTO-2026" in cnrs_cl["counsel_review_gates"],
        f"WS1_CNRS_CLOSURE_FLAGS_MISMATCH: {cnrs_cl.get('method_and_product_claims_charted_separately')!r} / {cnrs_cl.get('method_route_avoidance_establishes_product_claim_13_non_coverage')!r}",
    )
    ep_c1 = cnrs_cl.get("ep3474911b1_method_claim_1")
    require(
        isinstance(ep_c1, Mapping)
        and ep_c1.get("patent_id") == "EP3474911B1"
        and int(ep_c1.get("claim_number", -1)) == 1
        and ep_c1.get("claim_category") == "method"
        and ep_c1.get("expiration_type") == "anticipated_expiration"
        and ep_c1.get("anticipated_expiration") == "2037-06-23"
        and any(":4357" in str(p) for p in ep_c1.get("archive_pointers", [])),
        f"WS1_CNRS_EP3474911B1_METHOD_CLAIM1_MISMATCH: {ep_c1!r}",
    )
    ep_c13 = cnrs_cl.get("ep3474911b1_product_claim_13")
    ep_c13_preds_txt = " ".join(str(x) for x in (ep_c13.get("archived_product_predicates", []) if isinstance(ep_c13, Mapping) else []))
    require(
        isinstance(ep_c13, Mapping)
        and ep_c13.get("patent_id") == "EP3474911B1"
        and int(ep_c13.get("claim_number", -1)) == 13
        and ep_c13.get("claim_category") == "product"
        and ep_c13.get("recites_starting_ch_substrate") is False
        and ep_c13.get("recites_aryl_azide_precursor_or_irradiation_process") is False
        and any("4448" in str(p) and "fetched_patents_delta_r2.json:" in str(p) for p in ep_c13.get("archive_pointers", []))
        and "formula (VI)" in ep_c13_preds_txt
        and "aryl-amino" in ep_c13_preds_txt.lower(),
        f"WS1_CNRS_EP3474911B1_PRODUCT_CLAIM13_MISMATCH: {ep_c13!r}",
    )
    us_c1 = cnrs_cl.get("us11383008b2_method_claim_1")
    require(
        isinstance(us_c1, Mapping)
        and us_c1.get("patent_id") == "US11383008B2"
        and int(us_c1.get("claim_number", -1)) == 1
        and us_c1.get("claim_category") == "method"
        and us_c1.get("contains_independent_product_claim_like_ep3474911b1_claim13") is False
        and us_c1.get("expiration_type") == "adjusted_expiration"
        and us_c1.get("adjusted_expiration") == "2037-07-29"
        and any("5760" in str(p) and "fetched_patents_delta_r2.json:" in str(p) for p in us_c1.get("archive_pointers", [])),
        f"WS1_CNRS_US11383008B2_METHOD_CLAIM1_MISMATCH: {us_c1!r}",
    )
    us11788_ver = cnrs_cl.get("us11788101b2_expiration_qualifier_verification")
    require(
        isinstance(us11788_ver, Mapping)
        and us11788_ver.get("patent_id") == "US11788101B2"
        and us11788_ver.get("expiration_type") == "anticipated_expiration"
        and us11788_ver.get("anticipated_expiration") == "2037-03-29"
        and int(us11788_ver.get("adjusted_expiration_occurrences_found_in_constraints_json", -1)) == 0,
        f"WS1_US11788101B2_EXPIRATION_VERIFICATION_MISMATCH: {us11788_ver!r}",
    )
    t2_src = closures.get("us11788101b2_table2_verbatim_source_excerpt")
    if isinstance(t2_src, Mapping):
        require(
            t2_src.get("expiration_type") == "anticipated_expiration"
            and t2_src.get("anticipated_expiration") == "2037-03-29",
            f"WS1_US11788101B2_EXCERPT_BLOCK_EXPIRY_MISMATCH: {t2_src!r}",
        )
    ws1_serialized = json.dumps(ws1_doc, sort_keys=True, ensure_ascii=True, allow_nan=False)
    require(
        US11788101_ADJUSTED_QUALIFIER_RE.search(ws1_serialized) is None,
        "WS1_US11788101B2_ADJUSTED_EXPIRATION_QUALIFIER_FORBIDDEN",
    )

    return {
        "ws1_schema_version": EXPECTED_WS1_SCHEMA_VERSION,
        "round9_harvard_gsis_screening_trigger_classification": EXPECTED_HARVARD_GSIS_CLASSIFICATION,
        "harvard_us_commercial_hold_until": "2034-10-14",
        "harvard_archived_grants_verified_count": 5,
        "harvard_gsis_not_blanket_coverage_verified": True,
        "round10_cornell_us12559867b2_status": EXPECTED_US12559867B2_HOLD_STATUS,
        "round10_wo2018039448a1_status": EXPECTED_WO2018039448A1_HOLD_STATUS,
        "round10_us20240092844a1_status": EXPECTED_US20240092844A1_HOLD_STATUS,
        "round10_ws1_closures_verified": True,
        "round11_vertex_us12049645b2_claim13_independent_verified": True,
        "round11_janssen_ep4194548b1_status": EXPECTED_EP4194548B1_HOLD_STATUS,
        "round11_beta_o2_separately_charted_grants_verified_count": 3,
        "round11_us20240092844a1_status": EXPECTED_US20240092844A1_R11_HOLD_STATUS,
        "round11_us20240092844a1_verbatim_claims_retained": [1],
        "round11_ws1_closures_verified": True,
        "janssen_ucn0646_vs_unc0646_verified": True,
        "sangamo_393_900_expiry_separation_verified": True,
        "zfdesign_assignee_separation_verified": True,
        "us20250191685a1_declared_count_27_claim1_only_verified": True,
        "spelling_assignee_and_a1_count_closures_verified": True,
        "cnrs_ep3474911b1_claim1_vs_claim13_and_us11383008b2_separated_verified": True,
        "us11788101b2_anticipated_expiration_2037_03_29_zero_adjusted_verified": True,
    }

def _collect_all_ws7_claimed_scenarios(w7_doc: Mapping[str, Any]) -> dict[str, Mapping[str, Any]]:
    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    bw = earned["baselines_and_hardware_waterfall"]
    t1 = earned["frozen_deliverable_earned_core_3arm"]
    t2 = earned["conditional_staged_follow_on_5arm"]
    out: dict[str, Mapping[str, Any]] = {}
    for code in ("E0", "E0_NoPDL1_PreG48_2R", "E1a_PlusR2_3Passive", "E1b_Plus4A_4Route"):
        out[code] = bw[code]
    for code, sc in t1["scenarios"].items():
        out[code] = sc
    for code, sc in t1["sensitivities"].items():
        out[code] = sc
    for code, sc in t2["scenarios"].items():
        out[code] = sc
    for code, sc in t2["sensitivities"].items():
        out[code] = sc
    return out


def audit_no_blanket_ip_clearance_language(
    texts_by_file: Mapping[str, str],
    *,
    retired_odds_baseline_file: str | None = None,
) -> dict[str, Any]:
    """
    Fail-closed prohibition on blanket IP-clearance phrasing and unqualified licence-free
    wording across all wave governance docs, graveyard entries, website replacement copy,
    brief, and WS7 artifacts.
    Allows ONLY the single verbatim pre-fold-in retired baseline quote of live `Odds.astro`
    line 250 inside `WEBSITE_TRACK2_V2_DELTA_SPEC.md`.
    """
    blanket_pf_re = re.compile(r"\b" + "-".join(("patent", "free")) + r"\b", re.I)
    blanket_exus_re = re.compile(r"\b" + " ".join(("cleared", "ex-US")) + r"\b", re.I)
    blanket_zero_lic_re = re.compile(r"\b" + "zero" + r"[-\s]+" + "licen[cs]e" + r"\b", re.I)
    kyoto_cira_licensed_re = re.compile(r"Kyoto/CiRA" + "-" + "licensed", re.I)

    hits: list[dict[str, Any]] = []
    retired_baseline_quotes_exempted = 0

    for fname in sorted(texts_by_file.keys()):
        txt = texts_by_file[fname]
        for line_no, ln in enumerate(txt.splitlines(), 1):
            if blanket_exus_re.search(ln) is not None:
                hits.append({"file": fname, "line": line_no, "rule": "blanket_ex_us_clearance"})
            if blanket_zero_lic_re.search(ln) is not None:
                hits.append({"file": fname, "line": line_no, "rule": "zero_licence_phrase_forbidden"})
            if kyoto_cira_licensed_re.search(ln) is not None:
                hits.append({"file": fname, "line": line_no, "rule": "kyoto_cira_licensed_phrase_forbidden"})
            pf_matches = list(blanket_pf_re.finditer(ln))
            if pf_matches:
                is_exact_retired_odds_quote = (
                    retired_odds_baseline_file is not None
                    and fname == retired_odds_baseline_file
                    and len(pf_matches) == 1
                    and "Current (364 chars stripped)" in ln
                    and "legacy Track 2 v1 live-file string retired and removed by this delta" in ln
                )
                if is_exact_retired_odds_quote:
                    retired_baseline_quotes_exempted += 1
                else:
                    hits.append({"file": fname, "line": line_no, "rule": "blanket_ip_free_phrase"})

    require(
        len(hits) == 0,
        f"BLANKET_IP_CLEARANCE_PHRASE_DETECTED:{hits[:5]}",
    )
    return {
        "files_audited_count": len(texts_by_file),
        "blanket_ip_hits": 0,
        "zero_licence_hits": 0,
        "kyoto_cira_licensed_hits": 0,
        "retired_odds_baseline_quotes_exempted": retired_baseline_quotes_exempted,
    }


def _validate_ws6_b0_lateral_origin_qualification(b0_lat: Any, ctx: str) -> None:
    require(isinstance(b0_lat, Mapping), f"{ctx}: missing b0_13p58_lateral_origin_qualification")
    require(
        b0_lat.get("status") == EXPECTED_WS6_B0_LATERAL_ORIGIN_STATUS
        and b0_lat.get("placement_geometry_scope") == EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE
        and abs(float(b0_lat.get("fbr_1x_um", 0.0)) - 13.58) < 1e-9
        and b0_lat.get("reference_lateral_origin_voxels") == [0.0, 0.0]
        and b0_lat.get("reference_lateral_origin_0_0_passes_all_3_diameters_both_meshes") is True
        and [round(float(x), 2) for x in b0_lat.get("reference_lateral_origin_0_0_diameters_um", [])] == [64.0, 64.5, 65.0],
        f"{ctx}: b0_13p58_lateral_origin_qualification top-level mismatch: {b0_lat!r}",
    )
    probe = b0_lat.get("shifted_0p07_voxel_64p0um_probe")
    require(
        isinstance(probe, Mapping)
        and abs(float(probe.get("cluster_diam_um", 0.0)) - 64.0) < 1e-9
        and abs(float(probe.get("fbr_1x_um", 0.0)) - 13.58) < 1e-9
        and probe.get("lateral_shift_voxels") == [0.07, 0.07]
        and probe.get("coarse_18x18x24_passes_unrounded") is False
        and float(probe.get("coarse_18x18x24_t50_coupled_exact_min", 0.0)) > 3.0
        and abs(float(probe.get("coarse_18x18x24_t50_coupled_exact_min", 0.0)) - 3.0000877) < 1e-6
        and probe.get("refined_24x24x32_passes_unrounded") is True
        and float(probe.get("refined_24x24x32_t50_coupled_exact_min", 99.0)) <= 3.0
        and abs(float(probe.get("refined_24x24x32_t50_coupled_exact_min", 0.0)) - 2.9995214) < 1e-6,
        f"{ctx}: shifted_0p07_voxel_64p0um_probe mismatch: {probe!r}",
    )


def _validate_ws6_post_cruise_partition_summary(pc_sum: Any, ctx: str) -> None:
    require(isinstance(pc_sum, Mapping), f"{ctx}: missing post_cruise_phase_partition_summary")
    require(
        pc_sum.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION
        and abs(float(pc_sum.get("descent_only_duration_min", 0.0)) - 20.0) < 1e-6
        and abs(float(pc_sum.get("post_landing_only_duration_min", 0.0)) - 160.2) < 1e-6
        and pc_sum.get("all_24_exact_4phase_conservation_verified") is True,
        f"{ctx}: post_cruise_phase_partition_summary flags/durations mismatch: {pc_sum!r}",
    )
    d_rng = pc_sum.get("all_24_descent_only_time_above_160mmhg_min_range")
    p_rng = pc_sum.get("all_24_post_landing_only_time_above_160mmhg_min_range")
    c_rng = pc_sum.get("all_24_descent_plus_post_landing_time_above_160mmhg_h_range")
    require(
        isinstance(d_rng, list) and len(d_rng) == 2 and abs(float(d_rng[0]) - 7.9) < 1e-6 and abs(float(d_rng[1]) - 20.0) < 1e-6
        and isinstance(p_rng, list) and len(p_rng) == 2 and abs(float(p_rng[0]) - 41.77) < 1e-6 and abs(float(p_rng[1]) - 67.37) < 1e-6
        and isinstance(c_rng, list) and len(c_rng) == 2 and abs(float(c_rng[0]) - 0.83) < 1e-6 and abs(float(c_rng[1]) - 1.46) < 1e-6,
        f"{ctx}: post_cruise_phase_partition_summary ranges mismatch: d={d_rng!r}, p={p_rng!r}, c={c_rng!r}",
    )
    h05 = pc_sum.get("host40_ambient_plus6g_h0p5mm")
    h10 = pc_sum.get("host40_ambient_plus6g_h1p0mm")
    require(
        isinstance(h05, Mapping)
        and abs(float(h05.get("descent_only_time_above_160mmhg_min", 0.0)) - 8.07) < 1e-6
        and abs(float(h05.get("post_landing_only_time_above_160mmhg_min", 0.0)) - 42.75) < 1e-6
        and abs(float(h05.get("descent_plus_post_landing_time_above_160mmhg_min", 0.0)) - 50.82) < 1e-6
        and isinstance(h10, Mapping)
        and abs(float(h10.get("descent_only_time_above_160mmhg_min", 0.0)) - 8.17) < 1e-6
        and abs(float(h10.get("post_landing_only_time_above_160mmhg_min", 0.0)) - 67.37) < 1e-6
        and abs(float(h10.get("descent_plus_post_landing_time_above_160mmhg_min", 0.0)) - 75.53) < 1e-6,
        f"{ctx}: post_cruise_phase_partition_summary Host40 values mismatch: h05={h05!r}, h10={h10!r}",
    )


def _validate_ws6_slab_thickness_swelling_audit(slab_audit: Any, ctx: str) -> None:
    require(isinstance(slab_audit, Mapping), f"{ctx}: missing slab_thickness_swelling_sensitivity_audit")
    require(
        slab_audit.get("slab_thickness_scope") == EXPECTED_WS6_SLAB_THICKNESS_SCOPE
        and abs(float(slab_audit.get("permissible_verified_slab_thickness_um", 0.0)) - 80.0) < 1e-9
        and slab_audit.get("held_gates") == ["G47-02", "G47-03"]
        and slab_audit.get("nominal_80p0um_passes_both_meshes") is True
        and slab_audit.get("swelled_81p0um_fails_both_meshes_with_8p0um_wall_clearance") is True
        and slab_audit.get("swelled_85p0um_fails_both_meshes_with_10p0um_wall_clearance") is True,
        f"{ctx}: slab_thickness_swelling_sensitivity_audit flags mismatch: {slab_audit.get('slab_thickness_scope')!r}",
    )
    cases = slab_audit.get("cases")
    require(isinstance(cases, list) and len(cases) == 4, f"{ctx}: expected 4 slab swelling cases (80.0, 80.05, 81.0, 85.0 um)")
    by_h = {round(float(c.get("slab_h_um", -1.0)), 2): c for c in cases}
    require(set(by_h.keys()) == {80.0, 80.05, 81.0, 85.0}, f"{ctx}: unexpected slab_h_um set: {sorted(by_h.keys())}")
    expected_specs: dict[float, tuple[bool, float, float, str, str, float]] = {
        80.0: (True, 2.9976758, 2.9982681, "PASS_NOMINAL_80P0_UM", "nominal_80p0um_7p5um_wall_clearance", 7.5),
        80.05: (True, 2.9988593, 2.9994522, EXPECTED_WS6_SUBMICRON_PROBE_VERDICT, EXPECTED_WS6_SUBMICRON_PROBE_CASE_TAG, 7.525),
        81.0: (False, 3.0236596, 3.0232520, "FAIL_EXCEEDS_3P00MIN_HELD_G47_02_G47_03", "swelled_81p0um_8p0um_wall_clearance", 8.0),
        85.0: (False, 3.1233891, 3.1228950, "FAIL_EXCEEDS_3P00MIN_HELD_G47_02_G47_03", "swelled_85p0um_upper_casting_rejection_boundary_10p0um_wall_clearance", 10.0),
    }
    for h_um, (exp_pass, exp_c18, exp_r24, exp_verdict, exp_tag, exp_wc) in expected_specs.items():
        rec = by_h[h_um]
        require(
            rec.get("case_tag") == exp_tag
            and abs(float(rec.get("per_face_wall_clearance_um", -1.0)) - exp_wc) < 1e-6
            and rec.get("coarse_18x18x24_passes_unrounded") is exp_pass
            and rec.get("refined_24x24x32_passes_unrounded") is exp_pass
            and rec.get("passes_both_18x18x24_and_24x24x32") is exp_pass
            and abs(float(rec.get("coarse_18x18x24_t50_coupled_exact_min", 0.0)) - exp_c18) < 1e-6
            and abs(float(rec.get("refined_24x24x32_t50_coupled_exact_min", 0.0)) - exp_r24) < 1e-6
            and rec.get("verdict") == exp_verdict,
            f"{ctx}: slab_h={h_um} um audit mismatch: {rec!r}",
        )


def _validate_ws6_n2_tau_sensitivity(tau_sens: Any, ctx: str) -> None:
    require(isinstance(tau_sens, Mapping), f"{ctx}: missing n2_equilibration_tau_sensitivity_900m_40min")
    require(
        tau_sens.get("sensitivity_classification") == EXPECTED_WS6_N2_TAU_SENSITIVITY_CLASS
        and tau_sens.get("is_physiological_estimate") is False
        and abs(float(tau_sens.get("baseline_n2_equilibration_tau_assumption_min", 0.0)) - EXPECTED_WS6_N2_TAU_ASSUMPTION_MIN) < 1e-9
        and abs(float(tau_sens.get("illustrative_sensitivity_tau_n2_min", 0.0)) - 60.0) < 1e-9
        and tau_sens.get("empirical_qualification_gate") == "G47-05",
        f"{ctx}: n2_equilibration_tau_sensitivity_900m_40min header mismatch: {tau_sens.get('sensitivity_classification')!r} / {tau_sens.get('is_physiological_estimate')!r}",
    )
    b30 = tau_sens.get("baseline_tau_n2_30min_h1p0mm")
    s60_10 = tau_sens.get("illustrative_tau_n2_60min_h1p0mm")
    s60_05 = tau_sens.get("illustrative_tau_n2_60min_h0p5mm")
    require(
        isinstance(b30, Mapping)
        and b30.get("passes_15_to_160_window") is True
        and abs(float(b30.get("fvm_min_islet_po2_mmhg", 0.0)) - 15.7297) < 1e-3
        and b30.get("operational_disposition") == EXPECTED_WS6_N2_TAU_BASELINE_OP_DISP,
        f"{ctx}: baseline_tau_n2_30min_h1p0mm mismatch: {b30!r}",
    )
    require(
        isinstance(s60_10, Mapping)
        and s60_10.get("passes_islet_ge_15mmhg") is False
        and s60_10.get("passes_15_to_160_window") is False
        and abs(float(s60_10.get("fvm_min_islet_po2_mmhg", 0.0)) - 14.5124) < 1e-3
        and abs(float(s60_10.get("time_islet_below_15mmhg_min", 0.0)) - 4.38) < 1e-2
        and s60_10.get("verdict") == "FAIL_BELOW_15P0_MMHG_ILLUSTRATIVE_PARAMETER_SENSITIVITY",
        f"{ctx}: illustrative_tau_n2_60min_h1p0mm mismatch: {s60_10!r}",
    )
    require(
        isinstance(s60_05, Mapping)
        and s60_05.get("passes_islet_ge_15mmhg") is True
        and abs(float(s60_05.get("fvm_min_islet_po2_mmhg", 0.0)) - 15.6895) < 1e-3,
        f"{ctx}: illustrative_tau_n2_60min_h0p5mm mismatch: {s60_05!r}",
    )


def audit_ws6_v1p7_8(ws6_doc: Mapping[str, Any]) -> dict[str, Any]:
    """
    Fail-closed audit of WS6 v1.7.8 (`ws6_4a_openv3_results.json`):
    - Exact `patch_revision == v1.7.8_remediated_swelled_slab_thickness_tested_failures_and_hold_scope`.
    - Nominal `80.0 um` slab-thickness scope (`NOMINAL_80P0_UM_SLAB_THICKNESS_ONLY_SWELLED_GT_80P0_TO_85P0_UM_HELD_G47_02_G47_03`)
      and live 4-case `slab_thickness_swelling_sensitivity_audit` (`80.0 um` PASS `2.9976758 / 2.9982681`,
      `80.05 um` sub-micron swelled probe PASS `2.9988593 / 2.9994522 <= 3.00 min` with verdict
      `PASS_SUBMICRON_PROBE_STILL_HELD_ABOVE_NOMINAL_80P0_UM_G47_02_G47_03`,
      `81.0 um` FAIL `3.0236596 / 3.0232520`, `85.0 um` FAIL `3.1233891 / 3.1228950`).
    - Explicit `n2_equilibration_tau_assumption_min == 30.0` and `n2_equilibration_tau_sensitivity_900m_40min`
      (`is_physiological_estimate is False`, `14.5124 mmHg`, `4.38 min < 15.0 mmHg` FAIL at `h = 1.0 mm`) alongside
      separate operational `> 800 m` hold.
    - Explicit 4-phase post-cruise partition, reference lateral origin `(0, 0)` vs shifted `(0.07, 0.07)`-voxel probe,
      cruise-phase-only extrema, whole-cluster max pO2, unified pressure-ramp sign convention, full-float64 precision,
      sole unified `13.58 um` full-band `B0` ceiling, exact `>= 36.0 h` zero-tolerance canister comparator, unified
      `G47-05` hyperoxia rule, tested discrete linear ground schedules (`15` = `30` runs), `24 = 18 + 6` aviation
      (`0/24` pass), `[0.5, 260.0] mmHg` lookup, `US5705583A` separation, `EP2370021B1` dates, & `US12766298B2` HTTP-404.
    """
    require(
        ws6_doc.get("patch_revision") == EXPECTED_WS6_PATCH_REVISION,
        f"Expected WS6 v1.7.8 patch_revision {EXPECTED_WS6_PATCH_REVISION!r}, got {ws6_doc.get('patch_revision')!r}",
    )
    require(
        ws6_doc.get("slab_thickness_scope") == EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
        f"WS6 top-level slab_thickness_scope mismatch: {ws6_doc.get('slab_thickness_scope')!r}",
    )
    _validate_ws6_slab_thickness_swelling_audit(
        ws6_doc.get("slab_thickness_swelling_sensitivity_audit"),
        "WS6 top-level",
    )
    require(
        abs(float(ws6_doc.get("n2_equilibration_tau_assumption_min", 0.0)) - EXPECTED_WS6_N2_TAU_ASSUMPTION_MIN) < 1e-9,
        f"WS6 top-level n2_equilibration_tau_assumption_min mismatch: {ws6_doc.get('n2_equilibration_tau_assumption_min')!r}",
    )
    _validate_ws6_n2_tau_sensitivity(
        ws6_doc.get("n2_equilibration_tau_sensitivity_900m_40min"),
        "WS6 top-level",
    )
    require(
        ws6_doc.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
        f"WS6 top-level post_cruise_phase_partition mismatch: {ws6_doc.get('post_cruise_phase_partition')!r}",
    )
    require(
        ws6_doc.get("placement_geometry_scope") == EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
        f"WS6 top-level placement_geometry_scope mismatch: {ws6_doc.get('placement_geometry_scope')!r}",
    )
    _validate_ws6_b0_lateral_origin_qualification(
        ws6_doc.get("b0_13p58_lateral_origin_qualification"),
        "WS6 top-level",
    )
    require(
        ws6_doc.get("cruise_phase_extrema_window") == EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
        f"WS6 top-level cruise_phase_extrema_window mismatch: {ws6_doc.get('cruise_phase_extrema_window')!r}",
    )
    require(
        ws6_doc.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
        f"WS6 top-level cluster_max_po2_definition mismatch: {ws6_doc.get('cluster_max_po2_definition')!r}",
    )
    require(
        ws6_doc.get("pressure_ramp_sign_convention") == EXPECTED_WS6_PRESSURE_RAMP_SIGN_CONVENTION,
        f"WS6 top-level pressure_ramp_sign_convention mismatch: {ws6_doc.get('pressure_ramp_sign_convention')!r}",
    )
    require(
        ws6_doc.get("ground_pressure_waveform_scope") == EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
        f"WS6 top-level ground_pressure_waveform_scope mismatch: {ws6_doc.get('ground_pressure_waveform_scope')!r}",
    )
    require(
        ws6_doc.get("po2_extrema_comparison_precision") == EXPECTED_WS6_PO2_EXTREMA_PRECISION,
        f"WS6 top-level po2_extrema_comparison_precision mismatch: {ws6_doc.get('po2_extrema_comparison_precision')!r}",
    )
    po2_sc = ws6_doc.get("po2_extrema_full_precision_comparator_self_check")
    require(
        isinstance(po2_sc, Mapping)
        and po2_sc.get("po2_extrema_comparison_precision") == EXPECTED_WS6_PO2_EXTREMA_PRECISION
        and po2_sc.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION
        and po2_sc.get("self_check_verified") is True
        and po2_sc.get("boundary_test_max_po2_passes_exact_le_160p0") is False
        and po2_sc.get("boundary_test_max_po2_would_have_passed_legacy_3dp") is True
        and po2_sc.get("boundary_test_min_po2_passes_exact_ge_15p0") is False
        and po2_sc.get("boundary_test_min_po2_would_have_passed_legacy_3dp") is True
        and po2_sc.get("boundary_test_whole_cluster_passes_exact_le_160p0") is False
        and po2_sc.get("boundary_test_whole_cluster_would_have_passed_legacy_center_only") is True,
        f"WS6 po2_extrema_full_precision_comparator_self_check failed: {po2_sc!r}",
    )
    require(ws6_doc["ast_audit"]["ast_assert_nodes"] == 0, "WS6 ast_assert_nodes != 0")
    require(ws6_doc["ast_audit"]["bare_except_nodes"] == 0, "WS6 bare_except_nodes != 0")
    require(ws6_doc["ast_audit"]["fail_closed_verified"] is True, "WS6 AST fail_closed_verified != True")
    require(
        ws6_doc["parity_and_round1_regression"]["layer4_parity"]["parity_verified"] is True,
        "WS6 layer4_parity.parity_verified != True",
    )

    ep = ws6_doc["engineering_plenum_and_transient_checks"]
    exp_ground = EXPECTED_WS6_GROUND_STATUS
    exp_flight = EXPECTED_WS6_FLIGHT_STATUS
    exp_agg = "CANDIDATE_LEAD_HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_05_PRESSURE_ENVELOPE"
    exp_lead = "G4_Dual80_2500_200cm2_p100_WIN_A_PosG"

    require(
        ep.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
        f"Unexpected WS6 ep.post_cruise_phase_partition: {ep.get('post_cruise_phase_partition')!r}",
    )
    require(
        ep.get("cruise_phase_extrema_window") == EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
        f"Unexpected WS6 ep.cruise_phase_extrema_window: {ep.get('cruise_phase_extrema_window')!r}",
    )
    require(
        ep.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
        f"Unexpected WS6 ep.cluster_max_po2_definition: {ep.get('cluster_max_po2_definition')!r}",
    )
    require(
        ep.get("pressure_ramp_sign_convention") == EXPECTED_WS6_PRESSURE_RAMP_SIGN_CONVENTION,
        f"Unexpected WS6 ep.pressure_ramp_sign_convention: {ep.get('pressure_ramp_sign_convention')!r}",
    )
    require(
        ep.get("ground_pressure_waveform_scope") == EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
        f"Unexpected WS6 ep.ground_pressure_waveform_scope: {ep.get('ground_pressure_waveform_scope')!r}",
    )
    require(
        ep.get("ground_pressure_envelope_status") == exp_ground,
        f"Unexpected WS6 ground_pressure_envelope_status: {ep.get('ground_pressure_envelope_status')!r}",
    )
    require(
        ep.get("flight_qualification_status") == exp_flight,
        f"Unexpected WS6 flight_qualification_status: {ep.get('flight_qualification_status')!r}",
    )
    require(
        ep.get("flight_dual_limit_convergence_status") == EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
        f"Unexpected WS6 ep.flight_dual_limit_convergence_status: {ep.get('flight_dual_limit_convergence_status')!r}",
    )
    require(
        ep.get("g47_05_hyperoxia_rule_unified") == EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED,
        f"Unexpected WS6 ep.g47_05_hyperoxia_rule_unified: {ep.get('g47_05_hyperoxia_rule_unified')!r}",
    )
    require(
        abs(float(ep.get("n2_equilibration_tau_assumption_min", 0.0)) - EXPECTED_WS6_N2_TAU_ASSUMPTION_MIN) < 1e-9,
        f"Unexpected WS6 ep.n2_equilibration_tau_assumption_min: {ep.get('n2_equilibration_tau_assumption_min')!r}",
    )

    # Engrafted-only tested discrete linear ground schedules (15 schedules = 30 runs) + nonlinear 1000m/90min & Day-0 counterexamples
    gpre = ep.get("ground_pressure_and_rate_envelope")
    require(isinstance(gpre, dict), "WS6 missing ground_pressure_and_rate_envelope")
    require(
        abs(float(gpre.get("n2_equilibration_tau_assumption_min", 0.0)) - EXPECTED_WS6_N2_TAU_ASSUMPTION_MIN) < 1e-9,
        f"Unexpected WS6 gpre.n2_equilibration_tau_assumption_min: {gpre.get('n2_equilibration_tau_assumption_min')!r}",
    )
    _validate_ws6_n2_tau_sensitivity(
        gpre.get("n2_equilibration_tau_sensitivity_900m_40min"),
        "WS6 ground_pressure_and_rate_envelope",
    )
    require(
        gpre.get("ground_pressure_waveform_scope") == EXPECTED_WS6_GROUND_WAVEFORM_SCOPE
        and gpre.get("ground_pressure_envelope_status") == exp_ground
        and gpre.get("pressure_ramp_sign_convention") == EXPECTED_WS6_PRESSURE_RAMP_SIGN_CONVENTION
        and gpre.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION
        and gpre.get("flight_qualification_status") == exp_flight
        and gpre.get("g47_05_hyperoxia_rule_unified") == EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED,
        "WS6 ground_pressure_and_rate_envelope waveform scope, sign convention, cluster max def, status, or unified hyperoxia rule mismatch",
    )
    tested_scheds = gpre.get("tested_linear_ground_schedules")
    sched_counts = gpre.get("tested_linear_ground_schedule_counts")
    require(
        isinstance(tested_scheds, list)
        and len(tested_scheds) == 15
        and isinstance(sched_counts, Mapping)
        and int(sched_counts.get("total_discrete_linear_schedules", -1)) == 15
        and int(sched_counts.get("total_linear_runs_across_h_0p5_and_1p0mm", -1)) == 30,
        f"WS6 tested_linear_ground_schedules count mismatch: len={len(tested_scheds) if isinstance(tested_scheds, list) else None}, counts={sched_counts!r}",
    )
    kfs = gpre.get("key_findings_summary")
    require(
        isinstance(kfs, Mapping)
        and kfs.get("ground_pressure_waveform_scope") == EXPECTED_WS6_GROUND_WAVEFORM_SCOPE
        and kfs.get("pressure_ramp_sign_convention") == EXPECTED_WS6_PRESSURE_RAMP_SIGN_CONVENTION
        and kfs.get("nonlinear_1000m_90min_quadratic_h1p0_fails") is True
        and kfs.get("nonlinear_1000m_90min_cubic_h1p0_fails") is True
        and abs(float(kfs.get("nonlinear_1000m_90min_quadratic_h1p0_min_islet_exact_mmhg", 0.0)) - 14.4371) < 1e-4
        and abs(float(kfs.get("nonlinear_1000m_90min_cubic_h1p0_min_islet_exact_mmhg", 0.0)) - 13.14615) < 1e-4,
        f"WS6 nonlinear 1000m/90min key_findings_summary counterexample check failed: {kfs!r}",
    )
    nl_ce = gpre.get("nonlinear_monotonic_waveform_counterexample")
    require(
        isinstance(nl_ce, Mapping)
        and nl_ce.get("ground_pressure_waveform_scope") == EXPECTED_WS6_GROUND_WAVEFORM_SCOPE
        and nl_ce.get("pressure_ramp_sign_convention") == EXPECTED_WS6_PRESSURE_RAMP_SIGN_CONVENTION
        and nl_ce.get("quadratic_p_start_plus_neg85p9_t_over_90_sq_h1p0_fails") is True
        and nl_ce.get("cubic_p_start_plus_neg85p9_t_over_90_cu_h1p0_fails") is True,
        f"WS6 nonlinear_monotonic_waveform_counterexample flags failed: {nl_ce!r}",
    )
    nl_q_mins = nl_ce.get("quadratic_h0p5_h1p0_min_islet_exact_mmhg", [])
    nl_c_mins = nl_ce.get("cubic_h0p5_h1p0_min_islet_exact_mmhg", [])
    require(
        isinstance(nl_q_mins, list)
        and len(nl_q_mins) == 2
        and float(nl_q_mins[1]) < 15.0
        and abs(float(nl_q_mins[1]) - 14.4371) < 1e-4
        and isinstance(nl_c_mins, list)
        and len(nl_c_mins) == 2
        and float(nl_c_mins[1]) < 15.0
        and abs(float(nl_c_mins[1]) - 13.14615) < 1e-4,
        f"WS6 nonlinear_monotonic_waveform_counterexample minima mismatch: q={nl_q_mins!r}, c={nl_c_mins!r}",
    )
    require(
        gpre.get("storm_tested_discrete_signed_delta_p_mmhg") == [-35.0, -50.0]
        and gpre.get("storm_tested_discrete_p_end_mmhg") == [725.0, 710.0],
        f"WS6 discrete storm tested signed delta-P mismatch: {gpre.get('storm_tested_discrete_signed_delta_p_mmhg')!r} / {gpre.get('storm_tested_discrete_p_end_mmhg')!r}",
    )
    day0_ce = gpre.get("day0_bed12_fbr0_counterexample")
    require(isinstance(day0_ce, dict), "WS6 missing day0_bed12_fbr0_counterexample")
    require(
        day0_ce.get("ascent_800m_40min_fails_both_h") is True
        and day0_ce.get("ascent_1000m_90min_fails_both_h") is True,
        "WS6 Day-0 bed=12/fbr=0 ascent counterexample failures must both be True",
    )
    d0_800 = day0_ce.get("ascent_800m_40min_h0p5_h1p0_min_islet_mmhg", [])
    d0_1000 = day0_ce.get("ascent_1000m_90min_h0p5_h1p0_min_islet_mmhg", [])
    require(
        isinstance(d0_800, list) and len(d0_800) == 2 and all(float(x) < 15.0 for x in d0_800),
        f"WS6 Day-0 800m/40min minima must both be < 15.0 mmHg: {d0_800!r}",
    )
    require(
        isinstance(d0_1000, list) and len(d0_1000) == 2 and all(float(x) < 15.0 for x in d0_1000),
        f"WS6 Day-0 1000m/90min minima must both be < 15.0 mmHg: {d0_1000!r}",
    )
    d0_cases = day0_ce.get("transient_cases", [])
    d0_ascent_fails = [
        c for c in d0_cases
        if "Ascent_" in str(c.get("scenario_id", "")) and c.get("passes_islet_ge_15mmhg") is False
    ]
    require(
        len(d0_ascent_fails) >= 4,
        f"WS6 Day-0 counterexample expected >= 4 failing ascent cases, found {len(d0_ascent_fails)}",
    )

    # Exact 4-component equilibrated startup pre-fill & CO2-free binary O2/N2 non-equivalence
    ist = ep.get("implantation_startup_transient")
    require(isinstance(ist, dict), "WS6 missing implantation_startup_transient")
    prefill4 = ist.get("modeled_4component_prefill_state")
    require(isinstance(prefill4, dict), "WS6 missing modeled_4component_prefill_state")
    require(
        abs(float(prefill4.get("p_o2_mmhg", 0.0)) - 100.0) < 1e-6
        and abs(float(prefill4.get("p_n2_mmhg", 0.0)) - 573.0) < 1e-6
        and abs(float(prefill4.get("p_co2_mmhg", 0.0)) - 46.0) < 1e-6
        and abs(float(prefill4.get("p_h2o_mmhg", 0.0)) - 47.0) < 1e-6
        and abs(float(prefill4.get("total_wet_mmhg", 0.0)) - 766.0) < 1e-6
        and abs(float(prefill4.get("total_dry_mmhg", 0.0)) - 719.0) < 1e-6,
        f"WS6 modeled_4component_prefill_state partial pressures mismatch: {prefill4!r}",
    )
    require(
        prefill4.get("co2_free_binary_o2_n2_humidification_equivalent") is False,
        "WS6 co2_free_binary_o2_n2_humidification_equivalent must be False",
    )

    # Commercial aviation exact 24 = 18 constant-floor (0/18) + 6 ambient-only (0/6) breakdown & mesh convergence disclosure
    av = ep.get("commercial_aviation_8000ft_climb")
    require(isinstance(av, dict), "WS6 missing commercial_aviation_8000ft_climb")
    fc_counts = av.get("full_cycle_scenario_counts")
    require(isinstance(fc_counts, dict), "WS6 commercial_aviation missing full_cycle_scenario_counts")
    require(
        int(fc_counts.get("total_full_cycle_scenarios", -1)) == 24
        and int(fc_counts.get("constant_floor_scenarios", -1)) == 18
        and int(fc_counts.get("constant_floor_pass_count", -1)) == 0
        and int(fc_counts.get("ambient_only_scenarios", -1)) == 6
        and int(fc_counts.get("ambient_only_pass_count", -1)) == 0
        and int(fc_counts.get("total_pass_count", -1)) == 0,
        f"WS6 aviation full_cycle_scenario_counts mismatch: {fc_counts!r}",
    )
    require(
        av.get("flight_dual_limit_convergence_status") == EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
        f"WS6 flight_dual_limit_convergence_status mismatch: {av.get('flight_dual_limit_convergence_status')!r}",
    )
    require(
        av.get("g47_05_hyperoxia_rule_unified") == EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED,
        f"WS6 commercial_aviation g47_05_hyperoxia_rule_unified mismatch: {av.get('g47_05_hyperoxia_rule_unified')!r}",
    )
    hyp_acc = av.get("g47_05_hyperoxia_acceptance_rule")
    require(
        isinstance(hyp_acc, dict)
        and hyp_acc.get("g47_05_hyperoxia_rule_unified") == EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED
        and abs(float(hyp_acc.get("hard_full_cycle_cluster_max_po2_cap_mmhg", 0.0)) - 160.0) < 1e-6
        and abs(float(hyp_acc.get("allowed_excursion_above_160mmhg_min", -1.0))) < 1e-12
        and hyp_acc.get("excursion_allowance_15min_policy_retired") is True,
        f"WS6 g47_05_hyperoxia_acceptance_rule mismatch: {hyp_acc!r}",
    )
    cfl_sw = av.get("constant_floor_no_overlap_sweep_h0p5mm")
    require(isinstance(cfl_sw, dict), "WS6 missing constant_floor_no_overlap_sweep_h0p5mm")
    require(
        cfl_sw.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION
        and cfl_sw.get("po2_extrema_comparison_precision") == EXPECTED_WS6_PO2_EXTREMA_PRECISION
        and abs(float(cfl_sw.get("exact_floor_max_for_bed40_cruise_le_160mmhg", 0.0)) - 685.5018) < 1e-4
        and abs(float(cfl_sw.get("exact_floor_min_for_bed25_climb_ge_15mmhg", 0.0)) - 689.5444) < 1e-4
        and abs(float(cfl_sw.get("no_overlap_gap_mmhg", 0.0)) - 4.0426) < 1e-4
        and abs(float(cfl_sw.get("coarse_28x28x24_interp_no_overlap_gap_mmhg", 0.0)) - 4.0426) < 1e-4,
        f"WS6 whole-cluster coarse 28x28x24 aviation floor/ceiling/gap mismatch: max={cfl_sw.get('exact_floor_max_for_bed40_cruise_le_160mmhg')}, min={cfl_sw.get('exact_floor_min_for_bed25_climb_ge_15mmhg')}, gap={cfl_sw.get('coarse_28x28x24_interp_no_overlap_gap_mmhg')}",
    )
    require(
        cfl_sw.get("mesh_independent_no_overlap_proven") is False
        and cfl_sw.get("mesh_independent_structural_impossibility_withdrawn") is True
        and cfl_sw.get("no_overlap_proven") is False
        and cfl_sw.get("coarse_28x28x24_interpolated_no_overlap_observed") is True
        and cfl_sw.get("flight_dual_limit_convergence_status") == EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
        f"WS6 mesh-dependent aviation convergence disclosure mismatch: {cfl_sw.get('mesh_independent_no_overlap_proven')!r}",
    )
    ms_audit = cfl_sw.get("mesh_sensitivity_audit_at_689p4mmhg")
    require(
        isinstance(ms_audit, dict)
        and ms_audit.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION
        and ms_audit.get("finer_meshes_32_and_40_both_meet_individual_15_160_bounds") is False
        and ms_audit.get("all_3_tested_meshes_exceed_160_at_689p4mmhg_under_whole_cluster_max") is True
        and ms_audit.get("prior_center_only_32_and_40_cruise_pass_reversed_to_fail") is True
        and ms_audit.get("establishes_full_cycle_flight_qualification") is False
        and ms_audit.get("flight_dual_limit_convergence_status") == EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
        f"WS6 mesh_sensitivity_audit_at_689p4mmhg flags mismatch: {ms_audit!r}",
    )
    mesh_cases = ms_audit.get("mesh_cases", [])
    expected_mesh_cruise = {
        (28, 28, 24): 163.531,
        (32, 32, 28): 160.437,
        (40, 40, 32): 162.166,
    }
    require(
        isinstance(mesh_cases, list) and len(mesh_cases) == 3,
        f"WS6 mesh_sensitivity_audit_at_689p4mmhg expected 3 mesh_cases, got {len(mesh_cases) if isinstance(mesh_cases, list) else None}",
    )
    seen_mesh_grids: set[tuple[int, int, int]] = set()
    for mc in mesh_cases:
        g_tup = tuple(int(x) for x in mc.get("grid", []))
        require(g_tup in expected_mesh_cruise, f"WS6 unexpected 689.4 mmHg mesh grid: {g_tup!r}")
        seen_mesh_grids.add(g_tup)
        require(
            mc.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION
            and mc.get("passes_cruise_cluster_le_160mmhg") is False
            and mc.get("passes_both_individual_15_160_bounds") is False
            and mc.get("passes_descent_cluster_le_160mmhg") is False
            and mc.get("passes_full_cycle_flight_qualification") is False
            and abs(float(mc.get("cruise_direct_fvm_max_cluster_po2_mmhg", 0.0)) - expected_mesh_cruise[g_tup]) < 1e-3
            and float(mc.get("cruise_direct_fvm_max_cluster_po2_mmhg_exact", 0.0)) > 160.0
            and float(mc.get("descent_direct_fvm_peak_cluster_po2_mmhg", 0.0)) > 220.0,
            f"WS6 689.4 mmHg whole-cluster mesh_case mismatch for {g_tup}: {mc!r}",
        )
    require(seen_mesh_grids == set(expected_mesh_cruise.keys()), f"WS6 missing 689.4 mmHg mesh grids: {seen_mesh_grids}")

    av_rows = av.get("aviation_full_cycle_rows", [])
    require(isinstance(av_rows, list) and len(av_rows) == 24, f"WS6 expected 24 aviation_full_cycle_rows, got {len(av_rows) if isinstance(av_rows, list) else None}")
    require(
        all(
            r.get("passes_full_cycle_15_to_160_window") is False
            and r.get("passes_full_cycle_cluster_le_160mmhg") is False
            and r.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION
            for r in av_rows
        ),
        "WS6 aviation_full_cycle_rows must have 0/24 passing under whole-cluster <= 160.0 mmHg",
    )
    av_min_peak = min(float(r["full_cycle_fvm_max_cluster_po2_mmhg"]) for r in av_rows)
    av_max_peak = max(float(r["full_cycle_fvm_max_cluster_po2_mmhg"]) for r in av_rows)
    av_min_h160 = min(float(r["full_cycle_time_cluster_above_160mmhg_h"]) for r in av_rows)
    av_max_h160 = max(float(r["full_cycle_time_cluster_above_160mmhg_h"]) for r in av_rows)
    require(
        abs(av_min_peak - 224.09) < 0.02
        and abs(av_max_peak - 228.91) < 0.02
        and abs(av_min_h160 - 0.83) < 0.02
        and abs(av_max_h160 - 11.18) < 0.02,
        f"WS6 aviation peak/time ranges mismatch: peaks=[{av_min_peak}, {av_max_peak}], hrs=[{av_min_h160}, {av_max_h160}]",
    )

    require(
        av.get("cruise_phase_extrema_window") == EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
        f"WS6 commercial_aviation cruise_phase_extrema_window mismatch: {av.get('cruise_phase_extrema_window')!r}",
    )
    require(
        av.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION
        and hyp_acc.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION
        and cfl_sw.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION
        and ms_audit.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
        f"WS6 commercial_aviation post_cruise_phase_partition mismatch: {av.get('post_cruise_phase_partition')!r}",
    )
    _validate_ws6_post_cruise_partition_summary(
        av.get("post_cruise_phase_partition_summary"),
        "WS6 commercial_aviation",
    )
    pf_audit = av.get("post_flight_descent_and_post_landing_audit")
    require(
        isinstance(pf_audit, list) and len(pf_audit) == 6,
        f"WS6 post_flight_descent_and_post_landing_audit expected 6 rows, got {len(pf_audit) if isinstance(pf_audit, list) else None}",
    )
    pf_685_by_h: dict[float, Mapping[str, Any]] = {}
    for pf_row in pf_audit:
        require(
            isinstance(pf_row, Mapping)
            and pf_row.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
            f"WS6 post_flight_descent_and_post_landing_audit row partition mismatch: {pf_row!r}",
        )
        if pf_row.get("scenario") == "After_685mmHg_Cruise":
            pf_685_by_h[round(float(pf_row.get("plenum_h_mm", 0.0)), 2)] = pf_row
    require(
        0.5 in pf_685_by_h and 1.0 in pf_685_by_h
        and abs(float(pf_685_by_h[0.5].get("descent_only_time_cluster_above_160mmhg_min", 0.0)) - 8.07) < 1e-6
        and abs(float(pf_685_by_h[0.5].get("post_landing_only_time_cluster_above_160mmhg_min", 0.0)) - 42.75) < 1e-6
        and abs(float(pf_685_by_h[1.0].get("descent_only_time_cluster_above_160mmhg_min", 0.0)) - 8.17) < 1e-6
        and abs(float(pf_685_by_h[1.0].get("post_landing_only_time_cluster_above_160mmhg_min", 0.0)) - 67.37) < 1e-6,
        f"WS6 post_flight_descent_and_post_landing_audit Host40 After_685mmHg_Cruise mismatch: {pf_685_by_h!r}",
    )
    require(
        abs(float(av.get("ambient_only_cruise_max_core_po2_mmhg", 0.0)) - EXPECTED_WS6_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG) < 1e-6,
        f"WS6 ambient_only_cruise_max_core_po2_mmhg mismatch: {av.get('ambient_only_cruise_max_core_po2_mmhg')!r}",
    )
    amb_peak_rng = av.get("ambient_only_cruise_peak_cluster_po2_range_mmhg")
    require(
        isinstance(amb_peak_rng, list)
        and len(amb_peak_rng) == 2
        and abs(float(amb_peak_rng[0]) - EXPECTED_WS6_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_RANGE_MMHG[0]) < 1e-6
        and abs(float(amb_peak_rng[1]) - EXPECTED_WS6_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_RANGE_MMHG[1]) < 1e-6,
        f"WS6 ambient_only_cruise_peak_cluster_po2_range_mmhg mismatch: {amb_peak_rng!r}",
    )
    ambient_av_rows = [r for r in av_rows if str(r.get("regulator_mode", "")).startswith("Ambient_")]
    require(
        len(ambient_av_rows) == 6,
        f"WS6 expected 6 ambient-only aviation rows, got {len(ambient_av_rows)}",
    )
    amb_cl_vals: list[float] = []
    for ar in ambient_av_rows:
        cl_v = float(ar.get("cruise_fvm_max_cluster_po2_mmhg", 0.0))
        core_v = float(ar.get("cruise_max_core_po2_mmhg", 0.0))
        require(
            54.89 - 1e-6 <= cl_v <= 56.30 + 1e-6
            and abs(core_v - EXPECTED_WS6_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG) < 1e-6,
            f"WS6 ambient row cruise extrema out of bounds: {ar.get('regulator_mode')!r} cl={cl_v} core={core_v}",
        )
        amb_cl_vals.append(cl_v)
    require(
        abs(min(amb_cl_vals) - 54.89) < 1e-6 and abs(max(amb_cl_vals) - 56.3) < 1e-6,
        f"WS6 ambient rows min/max cruise cluster pO2 mismatch: [{min(amb_cl_vals)}, {max(amb_cl_vals)}]",
    )

    # Full-grid wall-flux linear-fit error disclosures & [0.5, 260.0] mmHg tabulated lookup range
    wfc = ep.get("wall_flux_calibration")
    require(isinstance(wfc, dict), "WS6 missing engineering_plenum_and_transient_checks.wall_flux_calibration")
    tab_range = wfc.get("tabulated_lookup_range_mmhg")
    require(
        isinstance(tab_range, list)
        and len(tab_range) == 2
        and abs(float(tab_range[0]) - EXPECTED_WS6_TABULATED_LOOKUP_RANGE_MMHG[0]) < 1e-9
        and abs(float(tab_range[1]) - EXPECTED_WS6_TABULATED_LOOKUP_RANGE_MMHG[1]) < 1e-9,
        f"WS6 wall_flux_calibration.tabulated_lookup_range_mmhg mismatch: {tab_range!r}",
    )
    extrap_pol = str(wfc.get("above_260_mmhg_extrapolation_policy", ""))
    require(
        "260" in extrap_pol and "EXTRAPOLATION" in extrap_pol.upper(),
        f"WS6 wall_flux_calibration.above_260_mmhg_extrapolation_policy missing/invalid: {extrap_pol!r}",
    )
    full_grid = wfc.get("full_grid_linear_fit_error_by_p_bed")
    require(isinstance(full_grid, dict), "WS6 wall_flux_calibration missing full_grid_linear_fit_error_by_p_bed")
    for pbed_key in ("p_bed_40_mmhg", "p_bed_32_mmhg", "p_bed_25_mmhg"):
        require(pbed_key in full_grid, f"WS6 full_grid_linear_fit_error_by_p_bed missing {pbed_key}")
        gpts = full_grid[pbed_key].get("grid_points")
        require(isinstance(gpts, list) and len(gpts) >= 9, f"WS6 {pbed_key} grid_points incomplete")
        low_po2_errs = [
            float(pt["rel_err_pct"])
            for pt in gpts
            if pt.get("in_verified_lt_0p5pct_operating_set") is False and float(pt["p_core_mmhg"]) <= 15.0
        ]
        require(
            len(low_po2_errs) >= 3 and max(low_po2_errs) > 10.0,
            f"WS6 {pbed_key} low-pO2 linear-fit errors not transparently recorded",
        )
    low_disc = wfc.get("low_po2_nonlinearity_disclosures")
    require(
        isinstance(low_disc, dict)
        and float(low_disc.get("host40_at_15mmhg_rel_err_pct", 0.0)) > 10.0
        and low_disc.get("host32_at_5mmhg_sign_match") is False
        and low_disc.get("host25_at_0p5mmhg_sign_match") is False,
        "WS6 low_po2_nonlinearity_disclosures missing or inconsistent",
    )

    g4 = ws6_doc["geometry4_compact_and_winners"]
    require(
        g4.get("slab_thickness_scope") == EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
        f"WS6 geometry4 slab_thickness_scope mismatch: {g4.get('slab_thickness_scope')!r}",
    )
    require(
        g4.get("ground_pressure_waveform_scope") == EXPECTED_WS6_GROUND_WAVEFORM_SCOPE
        and g4.get("ground_pressure_envelope_status") == exp_ground,
        f"WS6 geometry4 ground_pressure_waveform_scope/status mismatch: {g4.get('ground_pressure_waveform_scope')!r}",
    )
    require(
        g4.get("placement_geometry_scope") == EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
        f"WS6 geometry4 placement_geometry_scope mismatch: {g4.get('placement_geometry_scope')!r}",
    )
    require(
        g4.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
        f"WS6 geometry4 post_cruise_phase_partition mismatch: {g4.get('post_cruise_phase_partition')!r}",
    )
    _validate_ws6_b0_lateral_origin_qualification(
        g4.get("b0_13p58_lateral_origin_qualification"),
        "WS6 geometry4",
    )
    require(
        g4.get("brush_model_parameter_scope") == EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        f"WS6 geometry4 brush_model_parameter_scope mismatch: {g4.get('brush_model_parameter_scope')!r}",
    )
    require(
        g4.get("lead_spec_summary", {}).get("brush_model_parameter_scope") == EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        f"WS6 geometry4.lead_spec_summary brush_model_parameter_scope mismatch: {g4.get('lead_spec_summary', {}).get('brush_model_parameter_scope')!r}",
    )
    require(
        ws6_doc.get("geometry2_lowp_pdms_and_tank", {}).get("storage_density_ti6al4v_audit", {}).get("brush_model_parameter_scope")
        == EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        "WS6 geometry2.storage_density_ti6al4v_audit brush_model_parameter_scope mismatch",
    )
    require(
        g4.get("off_center_axial_and_lateral_phase_sizing_status") == EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
        f"WS6 geometry4 off_center_axial_and_lateral_phase_sizing_status mismatch: {g4.get('off_center_axial_and_lateral_phase_sizing_status')!r}",
    )
    require(
        g4.get("promoted_sole_idealized_b0_candidate_lead") == exp_lead,
        f"WS6 promoted_sole_idealized_b0_candidate_lead mismatch: {g4.get('promoted_sole_idealized_b0_candidate_lead')!r}",
    )
    require(
        g4.get("promoted_sole_buildable_lead") is None,
        f"WS6_PROMOTED_BUILDABLE_LEAD_MUST_BE_NONE: got {g4.get('promoted_sole_buildable_lead')!r}",
    )
    require(
        g4.get("aggregate_device_status") == exp_agg,
        f"WS6 geometry4 aggregate_device_status mismatch: {g4.get('aggregate_device_status')!r}",
    )

    # Sole unified 13.58 um full-band B0 upper bound on BOTH 18x18x24 and 24x24x32 (13.66 um release exception withdrawn)
    fbr_blk = g4["win_a_insulin_fbr_ceiling"]
    require(
        fbr_blk.get("slab_thickness_scope") == EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
        f"WS6 win_a_insulin_fbr_ceiling slab_thickness_scope mismatch: {fbr_blk.get('slab_thickness_scope')!r}",
    )
    _validate_ws6_slab_thickness_swelling_audit(
        fbr_blk.get("slab_thickness_swelling_sensitivity_audit"),
        "WS6 win_a_insulin_fbr_ceiling",
    )
    _validate_ws6_b0_lateral_origin_qualification(
        fbr_blk.get("b0_13p58_lateral_origin_qualification"),
        "WS6 win_a_insulin_fbr_ceiling",
    )
    require(
        fbr_blk.get("placement_geometry_scope") == EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE
        and fbr_blk.get("brush_model_parameter_scope") == EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE
        and fbr_blk.get("off_center_axial_and_lateral_phase_sizing_status") == EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
        f"WS6 win_a_insulin_fbr_ceiling placement/brush/off-center scope mismatch: {fbr_blk.get('placement_geometry_scope')!r} / {fbr_blk.get('brush_model_parameter_scope')!r} / {fbr_blk.get('off_center_axial_and_lateral_phase_sizing_status')!r}",
    )
    require(
        abs(float(fbr_blk["sole_unified_full_band_b0_fbr_1x_upper_bound_um"]) - 13.58) < 1e-6
        and abs(float(fbr_blk["fbr_1x_ceiling_for_t50_le_3p00min_um"]) - 13.58) < 1e-6
        and abs(float(fbr_blk["band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"]) - 13.58) < 1e-6,
        f"WS6 sole unified B0 ceiling != 13.58 um: sole={fbr_blk.get('sole_unified_full_band_b0_fbr_1x_upper_bound_um')}, fbr={fbr_blk.get('fbr_1x_ceiling_for_t50_le_3p00min_um')}",
    )
    require(
        fbr_blk.get("band_64p0_to_65p0um_conservative_passes_all_three_diameters_unrounded") is True
        and fbr_blk.get("passes_both_18x18x24_and_24x24x32_all_3_diameters") is True
        and fbr_blk.get("release_exception_13p66um_withdrawn") is True
        and fbr_blk.get("at_13p66um_64p0um_and_64p5um_fail_unrounded") is True
        and fbr_blk.get("fbr_1x_ceiling_scope") == EXPECTED_WS6_FBR_UNIFIED_SCOPE,
        f"WS6 sole unified 13.58 um dual-mesh B0 ceiling flags/scope mismatch: scope={fbr_blk.get('fbr_1x_ceiling_scope')!r}",
    )
    require(fbr_blk["at_inward_ceiling_passes_unrounded_le_3p0min"] is True, "WS6 inward 13.58 um ceiling failed unrounded check")
    coarse_diag = fbr_blk.get("coarse_18x18x24_mesh_only_diagnostic")
    require(
        isinstance(coarse_diag, dict)
        and coarse_diag.get("classification") == "coarse_18x18x24_mesh_only_diagnostic"
        and abs(float(coarse_diag.get("fbr_um", 0.0)) - 13.66) < 1e-6
        and coarse_diag.get("passes_24x24x32_refined_mesh") is False
        and coarse_diag.get("release_exception_withdrawn") is True,
        f"WS6 coarse_18x18x24_mesh_only_diagnostic mismatch: {coarse_diag!r}",
    )
    b1_blk = fbr_blk["finite_resistance_b1_membrane_sensitivity"]
    b1_clean_pass = b1_blk.get("clean_0um_passes_t50_le_3p0min")
    b1_fbr_pass = b1_blk.get("at_fbr_crossing_passes_t50_le_3p0min")
    require(
        b1_blk.get("assembled_membrane_kinetics_status") == "PENDING_G47_02_EMPIRICAL_PERIFUSION"
        and b1_clean_pass is False
        and b1_fbr_pass is False,
        "WS6 B1 finite-resistance sensitivity audit mismatch",
    )

    cands = g4["compact_candidates_32x32x28"]
    cand_by_tag = {c["tag"]: c for c in cands}
    require(exp_lead in cand_by_tag, f"WS6 missing candidate {exp_lead}")
    win_a = cand_by_tag[exp_lead]
    require(
        win_a.get("passes_idealized_b0_screen_with_barometric_margin") is True,
        "WS6 WIN_A-PosG passes_idealized_b0_screen_with_barometric_margin must be True",
    )
    if b1_clean_pass is False or b1_fbr_pass is False:
        require(
            win_a.get("passes_assembled_stack_full_gate") is False,
            "WS6_TAMPER_ASSEMBLED_STACK_PASS_WHILE_B1_FAILS: WIN_A-PosG passes_assembled_stack_full_gate cannot be True while B1 fails",
        )
    require(
        win_a.get("passes_assembled_stack_full_gate") is False,
        "WS6 WIN_A-PosG passes_assembled_stack_full_gate must be False",
    )
    require(
        win_a.get("passes_full_gate_with_barometric_margin") is False,
        "WS6 WIN_A-PosG passes_full_gate_with_barometric_margin must be False",
    )
    require(
        win_a.get("passes_full_gate_6reg_buildable") is False,
        "WS6 WIN_A-PosG passes_full_gate_6reg_buildable must be False",
    )
    require(
        win_a.get("aggregate_device_status") == exp_agg,
        f"WS6 WIN_A-PosG aggregate_device_status mismatch: {win_a.get('aggregate_device_status')!r}",
    )

    idealized_b0_pass_tags = [
        c["tag"] for c in cands
        if c.get("passes_idealized_b0_screen_with_barometric_margin") is True
    ]
    require(
        idealized_b0_pass_tags == [exp_lead],
        f"WS6 WIN_A-PosG must be sole idealized-B0 candidate lead, got {idealized_b0_pass_tags}",
    )
    assembled_pass_tags = [
        c["tag"] for c in cands
        if c.get("passes_assembled_stack_full_gate") is True
        or c.get("passes_full_gate_with_barometric_margin") is True
    ]
    require(
        len(assembled_pass_tags) == 0,
        f"WS6_UNEXPECTED_ASSEMBLED_STACK_FULL_PASS:{assembled_pass_tags}",
    )

    for disq_suffix in ("WIN_B", "WIN_C", "p80", "p90"):
        matched_tags = [t for t in cand_by_tag if t.endswith(disq_suffix)]
        require(len(matched_tags) >= 1, f"Missing expected disqualified WS6 candidate *{disq_suffix}")
        for mt in matched_tags:
            require(
                cand_by_tag[mt]["passes_idealized_b0_screen_with_barometric_margin"] is False
                and cand_by_tag[mt]["passes_full_gate_6reg_buildable"] is False,
                f"Disqualified candidate {mt} unexpectedly passed WS6",
            )

    rsa_blk = g4["rsa_cluster_size_envelope_audit"]
    require(
        rsa_blk.get("narrow_band_feasible_cluster_range_um") == "64.0-65.0",
        f"WS6 narrow_band_feasible_cluster_range_um mismatch: {rsa_blk.get('narrow_band_feasible_cluster_range_um')!r}",
    )
    require(
        abs(float(rsa_blk.get("fill_pass_threshold_pct", 0.0)) - 98.0) < 1e-6
        and rsa_blk.get("qualifying_flag_aligned_with_g47_01_98pct") is True,
        "WS6 RSA fill_pass_threshold_pct must be 98.0 and qualifying_flag_aligned_with_g47_01_98pct must be True",
    )
    passing_diams = [round(float(x), 2) for x in rsa_blk.get("passing_diameters_um", [])]
    require(
        passing_diams == [64.0, 64.5, 65.0],
        f"WS6 RSA passing_diameters_um mismatch: {passing_diams}",
    )
    rsa_by_d = {round(float(c["cluster_diam_um"]), 2): c for c in rsa_blk["cases"]}
    expected_rsa_diams = {55.0, 60.0, 63.0, 63.5, 64.0, 64.5, 65.0, 65.5, 67.0}
    require(
        set(rsa_by_d.keys()) == expected_rsa_diams,
        f"WS6 RSA envelope diameters mismatch: {sorted(rsa_by_d.keys())}",
    )
    for d_pass in (64.0, 64.5, 65.0):
        require(
            rsa_by_d[d_pass]["wall_margin_feasible"] is True
            and rsa_by_d[d_pass].get("passes_3d_rsa_random_casting") is True
            and rsa_by_d[d_pass].get("passes_g47_01_ge_98pct") is True
            and rsa_by_d[d_pass]["envelope_verdict"] == "PASS_GE_98PCT",
            f"WS6 {d_pass} um RSA must pass with wall_margin_feasible=True and passes_3d_rsa_random_casting=True (>=98.0% G47-01)",
        )
    for d_jam in (55.0, 60.0, 63.0, 63.5):
        require(
            rsa_by_d[d_jam].get("passes_3d_rsa_random_casting") is False
            and rsa_by_d[d_jam]["envelope_verdict"] == "NON_PASS_LT_98PCT_JAMMING",
            f"WS6 {d_jam} um RSA must be passes_3d_rsa_random_casting=False & NON_PASS_LT_98PCT_JAMMING",
        )
    for d_inf in (65.5, 67.0):
        require(
            rsa_by_d[d_inf]["wall_margin_feasible"] is False
            and rsa_by_d[d_inf].get("passes_3d_rsa_random_casting") is False
            and rsa_by_d[d_inf]["envelope_verdict"] == "FAIL_WALL_MARGIN_INFEASIBLE"
            and rsa_by_d[d_inf]["fabrication_verdict"] == "FAIL_WALL_MARGIN_INFEASIBLE",
            f"WS6 {d_inf} um RSA must be wall_margin_feasible=False, passes_3d_rsa_random_casting=False & FAIL_WALL_MARGIN_INFEASIBLE",
        )

    p10_blk = g4["operating_point_plus10_sensitivity"]
    require(
        abs(float(p10_blk["locked_nominal_plus6g"]["p_ch_abs_mmhg"]) - 766.0) < 1e-6
        and abs(float(p10_blk["plus10g_sensitivity"]["p_ch_abs_mmhg"]) - 770.0) < 1e-6,
        "WS6 operating_point_plus10_sensitivity anchor mismatch",
    )
    require(
        p10_blk["locked_nominal_plus6g"]["equilibrated_prefill_4component_state"].get(
            "co2_free_binary_o2_n2_humidification_equivalent"
        )
        is False,
        "WS6 locked_nominal_plus6g co2_free_binary_o2_n2_humidification_equivalent must be False",
    )

    # 8.00 atm scoped nominal 65.0 um PASS vs literal 8.00 bar abs FAIL canister unit & exact >= 36.0 h comparator
    pu_blk = p10_blk.get("pressure_unit_sensitivity_8atm_vs_8p00bar")
    require(isinstance(pu_blk, dict), "WS6 missing pressure_unit_sensitivity_8atm_vs_8p00bar")
    require(
        pu_blk.get("placement_geometry_scope") == EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE
        and pu_blk.get("brush_model_parameter_scope") == EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE
        and pu_blk.get("off_center_axial_and_lateral_phase_sizing_status") == EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
        f"WS6 pressure_unit_sensitivity placement/brush/off-center scope mismatch: {pu_blk.get('placement_geometry_scope')!r} / {pu_blk.get('brush_model_parameter_scope')!r} / {pu_blk.get('off_center_axial_and_lateral_phase_sizing_status')!r}",
    )
    require(
        abs(float(pu_blk.get("locked_canister_internal_gas_volume_mL", 0.0)) - 47.955) < 1e-6,
        "WS6 pressure_unit_sensitivity canister volume != 47.955 mL",
    )
    require(
        pu_blk.get("autonomy_comparator_rule") == EXPECTED_WS6_AUTONOMY_COMPARATOR_RULE
        and abs(float(pu_blk.get("autonomy_comparator_tolerance_h", -1.0))) < 1e-12,
        f"WS6 autonomy_comparator_rule/tolerance_h mismatch: rule={pu_blk.get('autonomy_comparator_rule')!r}, tol={pu_blk.get('autonomy_comparator_tolerance_h')!r}",
    )
    jbb = pu_blk.get("just_below_boundary_comparator_self_check")
    require(
        isinstance(jbb, dict)
        and jbb.get("passes_exact_ge_36p0h") is False
        and jbb.get("self_check_verified") is True
        and abs(float(jbb.get("tolerance_h", -1.0))) < 1e-12,
        f"WS6 just_below_boundary_comparator_self_check mismatch: {jbb!r}",
    )
    require(
        pu_blk.get("nominal_65p0um_frozen_32x32x28_only") is True
        and pu_blk.get("canister_ideal_36h_47p955ml_scope_status") == EXPECTED_WS6_CANISTER_SCOPE_STATUS
        and abs(float(pu_blk.get("conservative_full_band_ideal_pass_canister_volume_mL", 0.0)) - 47.97) < 1e-6,
        f"WS6 canister_ideal_36h_47p955ml_scope_status mismatch: {pu_blk.get('canister_ideal_36h_47p955ml_scope_status')!r}",
    )
    pu_atm = pu_blk.get("at_8p00_atm_8p106_bar_abs_6080_mmhg", {})
    pu_bar = pu_blk.get("at_literal_8p00_bar_abs_6000p5_mmhg", {})
    require(
        pu_atm.get("ideal_gas_passes_ge_36p0h") is True
        and pu_atm.get("virial_z_o2_passes_ge_36p0h") is True
        and abs(float(pu_atm.get("ideal_gas_autonomy_on_canister_h", 0.0)) - 36.0) < 1e-6
        and abs(float(pu_atm.get("virial_z_o2_autonomy_on_canister_h", 0.0)) - 36.18) < 1e-6,
        f"WS6 8.00 atm canister autonomy audit mismatch: {pu_atm!r}",
    )
    require(
        pu_bar.get("ideal_gas_passes_ge_36p0h") is False
        and pu_bar.get("virial_z_o2_passes_ge_36p0h") is False
        and abs(float(pu_bar.get("ideal_gas_autonomy_on_canister_h", 0.0)) - 35.44) < 1e-6
        and abs(float(pu_bar.get("virial_z_o2_autonomy_on_canister_h", 0.0)) - 35.61) < 1e-6,
        f"WS6 literal 8.00 bar abs canister autonomy audit mismatch: {pu_bar!r}",
    )
    require(
        pu_blk.get("threshold_crossing_verdict") == EXPECTED_WS6_CANISTER_THRESHOLD_VERDICT,
        f"WS6 pressure_unit_sensitivity verdict mismatch: {pu_blk.get('threshold_crossing_verdict')!r}",
    )

    # EP2370021B1 Spanish effective lapse (2019-11-26) & official notice (2021-08-31) + US12766298B2 HTTP-404 transparency
    fto_ep237 = str(
        ws6_doc.get("fto_patent_status", {})
        .get("beta_o2_refillable_gas_chamber", {})
        .get("lapsed_ex_us_family_members", {})
        .get("EP", "")
    )
    require(
        "EP2370021B1" in fto_ep237 and "2019-11-26" in fto_ep237 and "2021-08-31" in fto_ep237,
        f"WS6 EP2370021B1 ES effective/notice dates check failed: {fto_ep237!r}",
    )
    fto_298 = str(
        ws6_doc.get("fto_patent_status", {})
        .get("optional_ieog_backup_instruments_held_g47_06", {})
        .get("instruments", {})
        .get("US12766298B2", "")
    )
    require(
        "404" in fto_298 and "claim 18" not in fto_298.lower() and "claims 1, 18" not in fto_298.lower(),
        f"WS6 US12766298B2 HTTP-404 transparency check failed: {fto_298!r}",
    )
    fto_pmpc = str(
        ws6_doc.get("fto_patent_status", {})
        .get("linear_zwitterionic_brushes", {})
        .get("pmpc_brush", "")
    )
    fto_pmpc_low = fto_pmpc.lower()
    require(
        "US5705583A" in fto_pmpc
        and "crosslinking" in fto_pmpc_low
        and "0.00 mol%" in fto_pmpc_low
        and ("distinct from" in fto_pmpc_low or "rather than" in fto_pmpc_low)
        and "non-crosslinked" in fto_pmpc_low,
        f"WS6 fto_patent_status.linear_zwitterionic_brushes.pmpc_brush US5705583A crosslinking-process separation check failed: {fto_pmpc!r}",
    )

    ws6_tree = ws6_doc["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]
    ws6_passive_leak = float(ws6_tree["passive_only_leak_pp_max"])
    require(ws6_passive_leak == 0.0, f"WS6 passive_only_leak_pp_max != 0.0: {ws6_passive_leak}")

    return {
        "ws6_patch_revision": str(ws6_doc["patch_revision"]),
        "ws6_slab_thickness_scope": EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
        "ws6_slab_thickness_swelling_sensitivity_audit_verified": True,
        "ws6_v178_submicron_swelled_probe_verified": True,
        "ws6_n2_equilibration_tau_assumption_min": EXPECTED_WS6_N2_TAU_ASSUMPTION_MIN,
        "ws6_n2_equilibration_tau_sensitivity_900m_40min_verified": True,
        "ws6_post_cruise_phase_partition": EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
        "ws6_b0_13p58_lateral_origin_qualification_verified": True,
        "ws6_post_flight_descent_and_post_landing_audit_verified": True,
        "ws6_host40_descent_vs_post_landing_min": {"h0p5mm": [8.07, 42.75], "h1p0mm": [8.17, 67.37]},
        "ws6_cruise_phase_extrema_window": EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
        "ws6_ambient_only_cruise_max_core_po2_mmhg": EXPECTED_WS6_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG,
        "ws6_ambient_only_cruise_peak_cluster_po2_range_mmhg": list(EXPECTED_WS6_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_RANGE_MMHG),
        "ws6_ambient_only_6_rows_cruise_bounds_verified": True,
        "ws6_cluster_max_po2_definition": EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
        "ws6_pressure_ramp_sign_convention_verified": True,
        "ws6_ground_pressure_waveform_scope": EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
        "ws6_tested_discrete_linear_ground_schedules_count": 15,
        "ws6_po2_extrema_comparison_precision": EXPECTED_WS6_PO2_EXTREMA_PRECISION,
        "ws6_po2_extrema_full_precision_self_check_verified": True,
        "ws6_nonlinear_1000m_90min_quadratic_h1p0_fails": True,
        "ws6_nonlinear_1000m_90min_cubic_h1p0_fails": True,
        "ws6_coarse_28x28x24_interp_no_overlap_gap_mmhg": float(cfl_sw["coarse_28x28x24_interp_no_overlap_gap_mmhg"]),
        "ws6_689p4_all_3_meshes_fail_cruise_le_160": True,
        "ws6_aviation_full_cycle_pass_count": 0,
        "ws6_aviation_peak_cluster_po2_range_mmhg": [av_min_peak, av_max_peak],
        "ws6_aviation_time_above_160_h_range": [av_min_h160, av_max_h160],
        "ws6_placement_geometry_scope": EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
        "ws6_brush_model_parameter_scope": EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        "ws6_tabulated_lookup_range_mmhg": list(EXPECTED_WS6_TABULATED_LOOKUP_RANGE_MMHG),
        "ws6_us5705583a_crosslinking_separated_from_linear_brush": True,
        "ws6_off_center_axial_and_lateral_phase_sizing_status": EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
        "ws6_promoted_sole_idealized_b0_candidate_lead": exp_lead,
        "ws6_promoted_sole_buildable_lead": None,
        "ws6_aggregate_device_status": exp_agg,
        "ws6_ground_pressure_envelope_status": exp_ground,
        "ws6_flight_qualification_status": exp_flight,
        "ws6_flight_dual_limit_convergence_status": EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
        "ws6_g47_05_hyperoxia_rule_unified": EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED,
        "ws6_mesh_independent_no_overlap_proven": False,
        "ws6_day0_bed12_fbr0_counterexample_failures_verified": True,
        "ws6_co2_free_binary_o2_n2_humidification_equivalent": False,
        "ws6_canister_ideal_36h_47p955ml_scope_status": EXPECTED_WS6_CANISTER_SCOPE_STATUS,
        "ws6_canister_autonomy_comparator_tolerance_h": 0.0,
        "ws6_canister_just_below_boundary_rejected": True,
        "ws6_canister_8atm_pass_vs_8bar_abs_fail_verified": True,
        "ws6_sole_unified_full_band_b0_fbr_1x_upper_bound_um": 13.58,
        "ws6_passes_both_18x18x24_and_24x24x32_all_3_diameters": True,
        "ws6_release_exception_13p66um_withdrawn": True,
        "ws6_fbr_1x_ceiling_for_t50_le_3p00min_um": float(fbr_blk["fbr_1x_ceiling_for_t50_le_3p00min_um"]),
        "ws6_b1_assembled_membrane_kinetics_status": b1_blk["assembled_membrane_kinetics_status"],
        "ws6_flight_counts_24_eq_18_const_plus_6_ambient_verified": True,
        "ws6_rsa_narrow_band_feasible_range_um": "64.0-65.0",
        "ws6_rsa_passing_diameters_um": passing_diams,
        "ws6_rsa_qualifying_flag_aligned_with_g47_01_98pct": True,
        "ws6_rsa_wall_margin_infeasible_65p5_67p0_verified": True,
        "ws6_wall_flux_full_grid_low_po2_errors_verified": True,
        "ws6_operating_point_plus10_sensitivity_verified": True,
        "ws6_ast_assert_nodes": 0,
        "ws6_layer4_parity_verified": True,
        "ws6_passive_only_leak_pp_max": ws6_passive_leak,
    }


def audit_ws7_earned_zero_credit(w7_doc: Mapping[str, Any]) -> dict[str, Any]:
    """
    Fail-closed audit of WS7 v2.14.0 two-tier Earned-Only invariance, governed primary editor lock
    (ZERO pre-GATE-49 editor H1/H2 lift), 91 blocked GY-041 identifier strings (85 normalized)
    blocked across BOTH regimens, product-specific Thymoglobuline regimen ID, immutable canonical
    bank identity registry + distinct bank IDs & roster parity + unoccupied-OSH-2b 3-site hold +
    explicit allele-occupancy type, canonical agreement, representation-uniform 4-site completeness
    (`WS7-T20`), strict closed arm-key schema (`WS7-T21`, 32 validated non-occupancy keys),
    unique route identity / WS6 roster-role / governed-bank replayable declared_constructs
    (`WS7-T22`), current-schema WS6 completeness/conflict/explicit-role + governed-bank component/
    nested-route consistency + bounded non-negative hurdle probability vectors (`WS7-T23`),
    stage-specific pre-gate route declaration consistency + WS6 named-scenario parameter binding &
    source-ID verification (`WS7-T24`), Gate 28-A shared-gate dependence disclosure +
    non-Boolean H4 probability scalars + scored-model WS6 numerical/alias consistency + governed
    post-G48 route declaration + coupled earned_policy_mode (`WS7-T25`), 6-cell Gate 28-A
    shared-gate dependence disclosure (incl. AE downside `{D, Z}` cells `+0.447638 / +0.427703 pp`),
    updated `E6_AE_Downside_5Arm_ATG` shared-gate label (zero `'Eligible-Only'`), & WS6 `v1.7.7`
    slab/tau_n2 propagation (`WS7-T26`), AND WS6 `v1.7.8` `80.05 um` sub-micron swelled probe +
    single-round unrounded `full_5arm_delta_pp` (`0.9801`, not `0.9802`) & 2-dp Dinic Strassen
    rounding (`[65.40, 71.82]`, not `[65.41, 71.82]`; `M5`: `[75.57, 80.46]`) (`WS7-T27`,
    27/27 self-tests PASS) across BOTH regimens.
    """
    require(w7_doc.get("verifier_version") == "2.14.0", f"Expected WS7 v2.14.0, got {w7_doc.get('verifier_version')!r}")
    require(
        w7_doc.get("schema_version") == "open80_track2v2_ws7_receipt_v2.14.0",
        f"Expected WS7 schema_version v2.14.0, got {w7_doc.get('schema_version')!r}",
    )
    require(w7_doc["ast_hygiene"]["total_ast_assert_nodes"] == 0, "WS7 AST assert count non-zero")
    require(w7_doc["ast_hygiene"]["total_bare_except_nodes"] == 0, "WS7 bare except count non-zero")
    fc_tests = w7_doc["fail_closed_self_tests"]
    require(
        fc_tests["passed_tests"] == 27 and fc_tests["total_tests"] == 27,
        f"WS7 v2.14.0 must pass 27/27 fail-closed self-tests, got {fc_tests['passed_tests']}/{fc_tests['total_tests']}",
    )
    for req_tid in ("WS7-T20", "WS7-T21", "WS7-T22", "WS7-T23", "WS7-T24", "WS7-T25", "WS7-T26", "WS7-T27"):
        matched_cases = [c for c in fc_tests.get("cases", []) if c.get("test_id") == req_tid and c.get("passed") is True]
        require(len(matched_cases) == 1, f"WS7 v2.14.0 fail_closed_self_tests missing passing {req_tid} case")

    ws6_ing = w7_doc.get("ws6_4a_openv3_ingestion")
    require(isinstance(ws6_ing, dict), "WS7 v2.14.0 missing ws6_4a_openv3_ingestion")
    require(
        ws6_ing.get("patch_revision") == EXPECTED_WS6_PATCH_REVISION,
        f"WS7 ws6_4a_openv3_ingestion patch_revision must be {EXPECTED_WS6_PATCH_REVISION!r}, got {ws6_ing.get('patch_revision')!r}",
    )
    require(
        ws6_ing.get("slab_thickness_scope") == EXPECTED_WS6_SLAB_THICKNESS_SCOPE
        and abs(float(ws6_ing.get("n2_equilibration_tau_assumption_min", 0.0)) - EXPECTED_WS6_N2_TAU_ASSUMPTION_MIN) < 1e-9
        and ws6_ing.get("ws6_v177_slab_thickness_and_tau_n2_verified") is True
        and ws6_ing.get("ws6_v178_submicron_swelled_probe_verified") is True,
        f"WS7 ws6_4a_openv3_ingestion WS6 v1.7.8 slab_thickness_scope / submicron probe / tau_n2 mismatch: {ws6_ing.get('slab_thickness_scope')!r} / {ws6_ing.get('ws6_v178_submicron_swelled_probe_verified')!r}",
    )
    _validate_ws6_slab_thickness_swelling_audit(
        ws6_ing.get("slab_thickness_swelling_sensitivity_audit"),
        "WS7 ws6_4a_openv3_ingestion",
    )
    _validate_ws6_n2_tau_sensitivity(
        ws6_ing.get("n2_equilibration_tau_sensitivity_900m_40min"),
        "WS7 ws6_4a_openv3_ingestion",
    )
    require(
        ws6_ing.get("post_cruise_phase_partition") == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
        f"WS7 ws6_4a_openv3_ingestion post_cruise_phase_partition mismatch: {ws6_ing.get('post_cruise_phase_partition')!r}",
    )
    _validate_ws6_b0_lateral_origin_qualification(
        ws6_ing.get("b0_13p58_lateral_origin_qualification"),
        "WS7 ws6_4a_openv3_ingestion",
    )
    _validate_ws6_post_cruise_partition_summary(
        ws6_ing.get("post_cruise_phase_partition_summary"),
        "WS7 ws6_4a_openv3_ingestion",
    )
    ing_amb_rng = ws6_ing.get("ambient_only_cruise_peak_cluster_po2_range_mmhg")
    require(
        ws6_ing.get("cruise_phase_extrema_window") == EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW
        and abs(float(ws6_ing.get("ambient_only_cruise_max_core_po2_mmhg", 0.0)) - EXPECTED_WS6_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG) < 1e-6
        and isinstance(ing_amb_rng, list)
        and len(ing_amb_rng) == 2
        and abs(float(ing_amb_rng[0]) - EXPECTED_WS6_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_RANGE_MMHG[0]) < 1e-6
        and abs(float(ing_amb_rng[1]) - EXPECTED_WS6_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_RANGE_MMHG[1]) < 1e-6
        and ws6_ing.get("ws6_named_scenario_parameter_binding_and_source_ids_verified") is True,
        f"WS7 ws6_4a_openv3_ingestion WS6 v1.7.7 cruise-phase or named-scenario binding mismatch: {ws6_ing.get('cruise_phase_extrema_window')!r} / {ing_amb_rng!r}",
    )
    require(
        ws6_ing.get("cluster_max_po2_definition") == EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION
        and ws6_ing.get("pressure_ramp_sign_convention") == EXPECTED_WS6_PRESSURE_RAMP_SIGN_CONVENTION
        and ws6_ing.get("ground_pressure_waveform_scope") == EXPECTED_WS6_GROUND_WAVEFORM_SCOPE
        and ws6_ing.get("ground_pressure_envelope_status") == EXPECTED_WS6_GROUND_STATUS
        and ws6_ing.get("flight_dual_limit_convergence_status") == EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS
        and ws6_ing.get("po2_extrema_comparison_precision") == EXPECTED_WS6_PO2_EXTREMA_PRECISION
        and ws6_ing.get("po2_extrema_full_precision_self_check_verified") is True
        and ws6_ing.get("ws6_current_schema_completeness_and_conflict_verified") is True
        and ws6_ing.get("ws6_pinned_results_sha256_verified") is True
        and int(ws6_ing.get("ws6_total_scenarios_recomputed_count", -1)) == 21
        and int(ws6_ing.get("ws6_native_two_gate_scenarios_verified_count", -1)) == 10
        and ws6_ing.get("pinned_ws6_results_sha256") == EXPECTED_PINNED_SHA256["ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json"]
        and ws6_ing.get("pinned_ws6_script_sha256") == EXPECTED_PINNED_SHA256["ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py"],
        f"WS7 ws6_4a_openv3_ingestion WS6 v1.7.7 propagation mismatch: {ws6_ing.get('cluster_max_po2_definition')!r} / {ws6_ing.get('ground_pressure_waveform_scope')!r}",
    )
    f_wc = ws6_ing.get("flight_dual_limit_whole_cluster_audit")
    require(
        isinstance(f_wc, Mapping)
        and f_wc.get("all_3_tested_meshes_exceed_160_at_689p4mmhg_under_whole_cluster_max") is True
        and f_wc.get("all_3_tested_meshes_fail_cruise_le_160mmhg") is True
        and f_wc.get("prior_center_only_32_and_40_cruise_pass_reversed_to_fail") is True
        and abs(float(f_wc.get("coarse_28x28x24_interp_no_overlap_gap_mmhg", 0.0)) - 4.0426) < 1e-4
        and abs(float(f_wc.get("exact_floor_max_for_bed40_cruise_le_160mmhg", 0.0)) - 685.5018) < 1e-4
        and abs(float(f_wc.get("exact_floor_min_for_bed25_climb_ge_15mmhg", 0.0)) - 689.5444) < 1e-4
        and int(f_wc.get("aviation_full_cycle_scenarios_exceeding_160mmhg", -1)) == 24
        and int(f_wc.get("aviation_full_cycle_scenarios_total", -1)) == 24
        and abs(float(f_wc.get("aviation_min_peak_cluster_po2_mmhg", 0.0)) - 224.09) < 0.02
        and abs(float(f_wc.get("aviation_max_peak_cluster_po2_mmhg", 0.0)) - 228.91) < 0.02
        and abs(float(f_wc.get("aviation_min_time_above_160mmhg_h", 0.0)) - 0.83) < 0.02
        and abs(float(f_wc.get("aviation_max_time_above_160mmhg_h", 0.0)) - 11.18) < 0.02
        and isinstance(f_wc.get("mesh_689p4_whole_cluster_cruise_max_po2_mmhg"), Mapping)
        and abs(float(f_wc["mesh_689p4_whole_cluster_cruise_max_po2_mmhg"].get("28x28x24", 0.0)) - 163.531) < 1e-3
        and abs(float(f_wc["mesh_689p4_whole_cluster_cruise_max_po2_mmhg"].get("32x32x28", 0.0)) - 160.437) < 1e-3
        and abs(float(f_wc["mesh_689p4_whole_cluster_cruise_max_po2_mmhg"].get("40x40x32", 0.0)) - 162.166) < 1e-3,
        f"WS7 ws6_4a_openv3_ingestion.flight_dual_limit_whole_cluster_audit mismatch: {f_wc!r}",
    )
    require(
        ws6_ing.get("placement_geometry_scope") == EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
        f"WS7 ws6_4a_openv3_ingestion placement_geometry_scope mismatch: {ws6_ing.get('placement_geometry_scope')!r}",
    )
    require(
        ws6_ing.get("brush_model_parameter_scope") == EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        f"WS7 ws6_4a_openv3_ingestion brush_model_parameter_scope mismatch: {ws6_ing.get('brush_model_parameter_scope')!r}",
    )
    ws6_ing_designs = ws6_ing.get("compact_4a_openv3_passing_designs", [])
    require(
        isinstance(ws6_ing_designs, list)
        and len(ws6_ing_designs) >= 1
        and all(
            isinstance(d, dict) and d.get("brush_model_parameter_scope") == EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE
            for d in ws6_ing_designs
        ),
        "WS7 ws6_4a_openv3_ingestion compact_4a_openv3_passing_designs brush_model_parameter_scope mismatch",
    )
    ing_tab = ws6_ing.get("tabulated_lookup_range_mmhg")
    require(
        isinstance(ing_tab, list)
        and len(ing_tab) == 2
        and abs(float(ing_tab[0]) - EXPECTED_WS6_TABULATED_LOOKUP_RANGE_MMHG[0]) < 1e-9
        and abs(float(ing_tab[1]) - EXPECTED_WS6_TABULATED_LOOKUP_RANGE_MMHG[1]) < 1e-9,
        f"WS7 ws6_4a_openv3_ingestion tabulated_lookup_range_mmhg mismatch: {ing_tab!r}",
    )
    require(
        ws6_ing.get("off_center_axial_and_lateral_phase_sizing_status") == EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
        f"WS7 ws6_4a_openv3_ingestion off_center_axial_and_lateral_phase_sizing_status mismatch: {ws6_ing.get('off_center_axial_and_lateral_phase_sizing_status')!r}",
    )
    require(
        ws6_ing.get("fbr_1x_ceiling_scope") == EXPECTED_WS6_FBR_UNIFIED_SCOPE
        and ws6_ing.get("canister_ideal_36h_47p955ml_scope_status") == EXPECTED_WS6_CANISTER_SCOPE_STATUS,
        "WS7 ws6_4a_openv3_ingestion fbr_1x_ceiling_scope or canister scope status mismatch",
    )

    # Design A invariance
    da = w7_doc["design_a_invariance"]
    require(abs(float(da["design_a_recomputed_pct"]) - 26.9961) < 1e-6, f"Design A mismatch: {da['design_a_recomputed_pct']}")
    require(float(da["design_a_drift_pp"]) == 0.0, f"Design A drift non-zero: {da['design_a_drift_pp']}")
    require(int(da["design_a_aliases_blocked_count"]) == 5, "Design A alias block count mismatch")

    # Future Wave-3 aspirational biologic ceilings, hypothetical sensitivities, & withdrawn Het-v2 comparators MUST NOT be claimed
    fut = w7_doc["future_wave3_aspirational_biologic_ceilings"]
    require(
        fut.get("claimed_in_iip0073_0076") is False,
        "UNEARNED_CREDIT_VIOLATION: future_wave3_aspirational_biologic_ceilings.claimed_in_iip0073_0076 is not False",
    )
    for seg_sec in ("hypothetical_unadjudicated_sensitivities", "segregated_unclaimed_sensitivities"):
        seg_blk = w7_doc.get(seg_sec)
        require(isinstance(seg_blk, dict), f"WS7 v2.13.0 missing {seg_sec}")
        require(
            seg_blk.get("claimed_in_iip0073_0076") is False,
            f"UNEARNED_CREDIT_VIOLATION: {seg_sec}.claimed_in_iip0073_0076 is not False",
        )
        seg_scens = seg_blk.get("scenarios", {})
        for comp_key in ("comp_post_gate49_or_ex_us_hetv2_3arm_zd", "comp_post_gate49_or_ex_us_hetv2_5arm_zd"):
            require(comp_key in seg_scens, f"WS7 v2.13.0 {seg_sec} missing withdrawn comparator {comp_key}")
            require(
                seg_scens[comp_key].get("claimed_in_iip0073_0076") is False,
                f"UNEARNED_CREDIT_VIOLATION: {seg_sec}.scenarios.{comp_key}.claimed_in_iip0073_0076 is not False",
            )

    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    require(earned.get("claimed_in_iip0073_0076") is True, "earned_track2_v2_iip0073_0076 must be claimed")

    # E0 == M0 parity
    e0_chk = earned["e0_parity_check"]
    require(e0_chk["exact_e0_eq_m0_verified"] is True, "E0 == M0 parity failed")
    require(abs(float(e0_chk["recomputed_e0_phi_0p50_pct"]) - 61.8007) < 1e-4, "E0 phi=0.50 != 61.8007%")
    require(abs(float(e0_chk["recomputed_e0_phi_0p25_pct"]) - 64.4449) < 1e-4, "E0 phi=0.25 != 64.4449%")

    bw = earned["baselines_and_hardware_waterfall"]
    t1_blk = earned["frozen_deliverable_earned_core_3arm"]
    t1_sc = t1_blk["scenarios"]
    t2_block = earned["conditional_staged_follow_on_5arm"]
    t2_sc = t2_block["scenarios"]

    # Exact counterfactual, hardware waterfall, Tier-1 3-arm core, & Tier-2 5-arm staged headline assertions (WS7 v2.13.0)
    require(abs(float(bw["E0_NoPDL1_PreG48_2R"]["model_1b_central"]["phi_0p50"]["modular_pct"]) - 55.7226) < 1e-4, "E0_NoPDL1_PreG48_2R != 55.7226%")
    require(abs(float(bw["E1a_PlusR2_3Passive"]["model_1b_central"]["phi_0p50"]["modular_pct"]) - 59.3667) < 1e-4, "E1a_PlusR2_3Passive != 59.3667%")
    require(abs(float(bw["E1b_Plus4A_4Route"]["model_1b_central"]["phi_0p50"]["modular_pct"]) - 61.7162) < 1e-4, "E1b_Plus4A_4Route != 61.7162%")
    require(abs(float(t1_sc["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]) - 63.7079) < 1e-4, "E3_Earned_3Arm_Locked_ZD phi=0.50 != 63.7079%")
    require(abs(float(t1_sc["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p25"]["modular_pct"]) - 66.8938) < 1e-4, "E3_Earned_3Arm_Locked_ZD phi=0.25 != 66.8938%")
    require(abs(float(t1_sc["E5_Earned_G28A_3Arm_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]) - 64.9962) < 1e-4, "E5_Earned_G28A_3Arm_ZD != 64.9962%")
    require(abs(float(t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]) - 66.8688) < 1e-4, "E3_Staged_5Arm_FollowOn_ZD phi=0.50 != 66.8688%")
    require(abs(float(t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p25"]["modular_pct"]) - 69.9355) < 1e-4, "E3_Staged_5Arm_FollowOn_ZD phi=0.25 != 69.9355%")
    require(abs(float(t2_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]) - 67.7658) < 1e-4, "E5_Staged_G28A_EligOnly_5Arm_ZD != 67.7658%")

    # Arm-Z H3 coupling sensitivity & fixed_joint_exclusive_arm_pp checks
    az_sens = t2_block["arm_z_h3_coupling_sensitivity"]
    require(
        set(az_sens.keys()) == {
            "designated_incumbent_X_Open_v2",
            "designated_incumbent_O_Null_v2",
            "designated_incumbent_O_miR_Open",
            "all_incumbent_union",
        },
        f"Unexpected arm_z_h3_coupling_sensitivity keys: {sorted(az_sens.keys())}",
    )
    fj_5a = t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p50"]["fixed_joint_exclusive_arm_pp"]
    require(set(fj_5a.keys()) == EXPECTED_FIVE_ARM_NAMES, f"fixed_joint_exclusive_arm_pp arm set mismatch: {sorted(fj_5a.keys())}")
    require(
        sum(float(v) for v in fj_5a.values()) <= float(t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]),
        "fixed_joint_exclusive_arm_pp sum exceeds modular_pct",
    )

    # Governed primary editor & ZERO pre-GATE-49 editor H1/H2 lift check across ALL 18 Tier-1 & Tier-2 earned scenarios/sensitivities
    forbidden_editor_tokens = ("OpenFokI_Het_v2", "OpenFokI_Het_v3", "CoDA_OPEN_6F_ZFP", "Het_v2", "Het_v3", "CoDA_OPEN")
    earned_arms_audited = 0
    for tier_blk in (t1_blk, t2_block):
        for grp_name in ("scenarios", "sensitivities"):
            for sc_code, sc_obj in tier_blk[grp_name].items():
                is_g28a = "_G28A_" in sc_code or sc_code.startswith("E5_") or sc_code.startswith("E6_")
                for arm_name, aval in sc_obj["arm_marginals"].items():
                    dc = aval.get("declared_constructs", [])
                    require(isinstance(dc, list) and len(dc) >= 1, f"{sc_code}.{arm_name} missing declared_constructs")
                    require(
                        "OpenFokI_Het_v1_Provisional_Primary" in dc,
                        f"GOVERNED_EDITOR_VIOLATION: {sc_code}.{arm_name} missing OpenFokI_Het_v1_Provisional_Primary",
                    )
                    require(
                        "Modular_6F_C2H2_ZFP_PreSelection" in dc,
                        f"GOVERNED_EDITOR_VIOLATION: {sc_code}.{arm_name} missing Modular_6F_C2H2_ZFP_PreSelection",
                    )
                    for ctok in dc:
                        for bad_tok in forbidden_editor_tokens:
                            require(
                                bad_tok not in str(ctok),
                                f"FORBIDDEN_EDITOR_CONSTRUCT_IN_EARNED_ARM: {sc_code}.{arm_name} has {ctok!r}",
                            )
                    da_arm = aval.get("delta_attribution", {})
                    h2_att = da_arm.get("h2", {})
                    require(
                        abs(float(h2_att.get("delta", 1.0))) < 1e-12 and h2_att.get("sources") == ["NONE"],
                        f"PRE_GATE49_EDITOR_H2_LIFT_VIOLATION: {sc_code}.{arm_name} h2={h2_att!r}",
                    )
                    h1_att = da_arm.get("h1", {})
                    if not is_g28a:
                        require(
                            abs(float(h1_att.get("delta", 1.0))) < 1e-12 and h1_att.get("sources") == ["NONE"],
                            f"PRE_GATE49_EDITOR_H1_LIFT_VIOLATION: {sc_code}.{arm_name} h1={h1_att!r}",
                        )
                    else:
                        h1_sources = h1_att.get("sources", [])
                        for src_tok in h1_sources:
                            require(
                                src_tok == "NONE" or "GATE28A" in str(src_tok),
                                f"PRE_GATE49_EDITOR_H1_SOURCE_IN_G28A: {sc_code}.{arm_name} source={src_tok!r}",
                            )
                    earned_arms_audited += 1

    # Direct per-scenario audit across all 22 claimed scenarios
    all_claimed = _collect_all_ws7_claimed_scenarios(w7_doc)
    require(len(all_claimed) == 22, f"Expected 22 claimed WS7 v2.13.0 scenarios, got {len(all_claimed)}")

    zero_drug_checked: list[str] = []
    thymoglobuline_checked: list[str] = []
    d_open_h2_checked: list[str] = []

    for code, sc in sorted(all_claimed.items()):
        require(float(sc["passive_only_leak_pp"]) == 0.0, f"{code}: passive_only_leak_pp != 0.0")
        if code in ("E0", "E0_NoPDL1_PreG48_2R"):
            require(sc.get("p_3r_passive_only_pct") is None, f"{code}: 2R baseline must have p_3r_passive_only_pct is None")
            require(abs(float(sc["p_h4_model_1b_pct"]) - 89.6958) < 1e-4, f"{code}: 2R H4 != 89.6958%")
        elif code == "E1a_PlusR2_3Passive":
            require(sc.get("p_3r_passive_only_pct") is None, "E1a_PlusR2_3Passive is 3R-passive; p_3r_passive_only_pct must be None")
            require(abs(float(sc["p_h4_model_1b_pct"]) - 91.8883) < 1e-4, "E1a_PlusR2_3Passive H4 != 91.8883%")
        elif "_AE_Downside_" in code:
            require(abs(float(sc["p_3r_passive_only_pct"]) - 90.3658) < 1e-4, f"{code}: AE-haircut 3R_Passive != 90.3658%")
        else:
            require(abs(float(sc["p_3r_passive_only_pct"]) - 91.8883) < 1e-4, f"{code}: 3R_Passive != 91.8883%")

        regimen = sc.get("drug_regimen")
        if regimen == "STRICTLY_ZERO_DRUG":
            c3_val = float(sc["ceilings"]["c3"])
            require(abs(c3_val - 0.942) < 1e-9, f"UNEARNED_ZERO_DRUG_C3_VIOLATION: {code} has c3={c3_val} != 0.942")
            zero_drug_checked.append(code)
        else:
            require(
                regimen == EXPECTED_WS7_THYMOGLOBULINE_REGIMEN_ID,
                f"WS7_GENERIC_OR_UNEXPECTED_ATG_REGIMEN_ID: {code} has {regimen!r} != {EXPECTED_WS7_THYMOGLOBULINE_REGIMEN_ID!r}",
            )
            thymoglobuline_checked.append(code)
            if "_AE_Downside_" in code:
                c3_val = float(sc["ceilings"]["c3"])
                require(abs(c3_val - 0.952) < 1e-9, f"{code}: expected AE-downside c3=0.952, got {c3_val}")
            else:
                c3_val = float(sc["ceilings"]["c3"])
                require(abs(c3_val - 0.962) < 1e-9, f"{code}: expected nominal ATG c3=0.962, got {c3_val}")

        for ak, aval in sc["arm_marginals"].items():
            if ak.startswith("D-Open"):
                h2_val = float(aval["h2"])
                require(abs(h2_val - 0.92) < 1e-9, f"DESIGN_D_H2_DRIFT_VIOLATION: {code} {ak} h2={h2_val} != 0.92")
                d_open_h2_checked.append(code)

    require(len(zero_drug_checked) == 14, f"Expected 14 zero-drug scenarios checked, got {len(zero_drug_checked)}")
    require(len(thymoglobuline_checked) == 8, f"Expected 8 product-specific Thymoglobuline scenarios checked, got {len(thymoglobuline_checked)}")
    require(len(d_open_h2_checked) == 22, f"Expected 22 D-Open H2=0.92 scenarios checked, got {len(d_open_h2_checked)}")

    # Verify strict honest ordering E3_3Arm < E3_5Arm < M4
    e3_3a = float(t1_sc["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"])
    e3_5a = float(t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"])
    m4_m1b = float(fut["scenarios_m0_to_m7"]["M4"]["model_1b_central"]["phi_0p50"]["modular_pct"])
    require(e3_3a < e3_5a < m4_m1b - 5.0, f"Honest ordering broken: E3_3A={e3_3a}, E3_5A={e3_5a}, M4={m4_m1b}")

    z_audit = earned["zero_unearned_biologic_credit_audit"]
    require(
        int(z_audit.get("gy041_blocked_identifier_strings_count", -1)) == 91,
        f"WS7 gy041_blocked_identifier_strings_count != 91: {z_audit.get('gy041_blocked_identifier_strings_count')!r}",
    )
    require(
        int(z_audit.get("gy041_blocked_identifier_strings_normalized_count", -1)) == 85,
        f"WS7 gy041_blocked_identifier_strings_normalized_count != 85: {z_audit.get('gy041_blocked_identifier_strings_normalized_count')!r}",
    )
    require(
        int(z_audit.get("canonical_bank_identity_registry_size", -1)) == 8,
        f"WS7 canonical_bank_identity_registry_size != 8: {z_audit.get('canonical_bank_identity_registry_size')!r}",
    )
    require(
        int(z_audit.get("closed_arm_non_occupancy_key_count", -1)) == EXPECTED_WS7_CLOSED_ARM_NON_OCCUPANCY_KEY_COUNT,
        f"WS7 closed_arm_non_occupancy_key_count != 32: {z_audit.get('closed_arm_non_occupancy_key_count')!r}",
    )
    require(
        abs(float(z_audit.get("unoccupied_osh2b_3site_ws7_credit", -1.0))) < 1e-12,
        f"WS7 unoccupied_osh2b_3site_ws7_credit != 0.0: {z_audit.get('unoccupied_osh2b_3site_ws7_credit')!r}",
    )
    require(
        z_audit.get("thymoglobuline_product_specific_regimen_id") == EXPECTED_WS7_THYMOGLOBULINE_REGIMEN_ID,
        f"WS7 thymoglobuline_product_specific_regimen_id mismatch: {z_audit.get('thymoglobuline_product_specific_regimen_id')!r}",
    )
    for flag in (
        "audit_passed",
        "all_earned_arms_use_governed_primary_editors_verified",
        "zero_us_held_hetv2_or_pre_gate49_editor_credit_verified",
        "full_4allele_diploid_registry_verified",
        "canonical_bank_complete_construct_identity_verified",
        "distinct_canonical_bank_ids_and_roster_parity_verified",
        "canonical_bank_identity_registry_enforced",
        "explicit_allele_occupancy_type_and_canonical_agreement_verified",
        "explicit_allele_occupancy_representation_uniform_4site_completeness_verified",
        "closed_arm_key_schema_enforced_scoring_and_serialization",
        "unique_route_identity_and_ws6_roster_role_verified",
        "governed_bank_declared_constructs_consistent_and_replayable",
        "ws6_current_schema_completeness_and_conflict_verified",
        "ws6_named_scenario_parameter_binding_and_source_ids_verified",
        "ws6_provenance_value_and_alias_consistency_verified",
        "stage_specific_pre_gate_route_declaration_consistent",
        "governed_post_g48_route_declaration_required",
        "governed_bank_component_and_route_declarations_consistent",
        "hurdle_probability_vectors_nonnegative_and_bounded_verified",
        "h4_builders_reject_boolean_probabilities",
        "earned_policy_mode_coupled_entry_point_verified",
        "unoccupied_osh2b_3site_held_outside_g48_05_verified",
        "all_zero_drug_earned_c3_locked_0p942",
        "all_claimed_d_open_h2_locked_0p92",
        "zero_passive_only_leak_verified",
        "gate28a_eligible_only_invariance_verified",
        "gate28a_armz_h1_c1z_c1univ_strictly_fixed_verified",
        "gate28a_shared_gate_dependence_disclosed",
        "gate28a_ae_downside_dependence_disclosed_and_labeled",
        "ws6_v177_slab_thickness_and_tau_n2_verified",
        "ws6_v178_submicron_swelled_probe_verified",
        "single_round_unrounded_deltas_and_strassen_verified",
        "pre_g48_allo_r4_hold_verified",
        "arm_z_h3_default_iip0058_designated_incumbent_verified",
        "fixed_joint_exclusive_identities_verified",
        "all_claimed_scenarios_strict_attribution_verified",
    ):
        require(z_audit.get(flag) is True, f"WS7 zero_unearned_biologic_credit_audit flag {flag!r} is not True")

    # Verify E6_AE_Downside_5Arm_ATG shared-gate label (zero 'Eligible-Only') & comparison_type
    e6_ae_5a = t2_block["sensitivities"]["E6_AE_Downside_5Arm_ATG"]
    e6_ae_lbl = str(e6_ae_5a.get("label", ""))
    require(
        e6_ae_5a.get("comparison_type") == EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE
        and "Shared-Gate" in e6_ae_lbl
        and "c1_psc: 0.88 -> 0.90" in e6_ae_lbl
        and "eligible-only" not in e6_ae_lbl.lower(),
        f"WS7_E6_AE_DOWNSIDE_5ARM_LABEL_OR_COMPARISON_TYPE_MISMATCH: comp={e6_ae_5a.get('comparison_type')!r}, label={e6_ae_lbl[:160]!r}",
    )

    # Verify BOTH copies of Gate 28-A shared-gate dependence sensitivity disclosure across ALL 6 (regimen, phi) cells + 3-arm note
    g28_dep = t2_block.get("gate28a_shared_gate_dependence_sensitivity_disclosure")
    g28_dep_top = earned.get("gate28a_shared_gate_dependence_sensitivity_disclosure")
    require(
        isinstance(g28_dep, Mapping) and isinstance(g28_dep_top, Mapping),
        "WS7 v2.13.0 missing gate28a_shared_gate_dependence_sensitivity_disclosure (both copies required)",
    )
    require(
        canonical_json_bytes(g28_dep) == canonical_json_bytes(g28_dep_top),
        "WS7_GATE28A_DEPENDENCE_DISCLOSURE_DUPLICATE_COPY_DIVERGENCE",
    )
    require(
        g28_dep.get("comparison_type") == EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
        f"WS7 gate28a_shared_gate_dependence_sensitivity_disclosure.comparison_type mismatch: {g28_dep.get('comparison_type')!r}",
    )
    dz_h1 = g28_dep.get("ineligible_dz_h1_joint_dependence_shift")
    require(
        isinstance(dz_h1, Mapping)
        and abs(float(dz_h1.get("p_d_and_z_h1_c1_0p88_pct", 0.0)) - 73.950605) < 1e-6
        and abs(float(dz_h1.get("p_d_and_z_h1_c1_0p90_pct", 0.0)) - 73.024355) < 1e-6
        and abs(float(dz_h1.get("p_d_and_z_h1_delta_pp", 0.0)) - (-0.92625)) < 1e-6
        and abs(float(dz_h1.get("p_d_or_z_h1_c1_0p88_pct", 0.0)) - 89.549395) < 1e-6
        and abs(float(dz_h1.get("p_d_or_z_h1_c1_0p90_pct", 0.0)) - 90.475645) < 1e-6
        and abs(float(dz_h1.get("p_d_or_z_h1_delta_pp", 0.0)) - 0.92625) < 1e-6,
        f"WS7 gate28a_shared_gate_dependence ineligible_dz_h1_joint_dependence_shift mismatch: {dz_h1!r}",
    )
    dz_cells = g28_dep.get("five_arm_ineligible_dz_full_success_by_regimen_and_phi")
    expected_g28_cells: dict[str, tuple[float, float, float, float, float]] = {
        "zero_drug_c3_0p942__phi_0p50": (62.901640, 63.336543, 0.434903, 0.8970, 0.896964),
        "zero_drug_c3_0p942__phi_0p25": (64.610671, 65.024168, 0.413497, 0.9801, 0.980137),
        "optional_thymoglobuline_c3_0p962__phi_0p50": (66.241958, 66.717642, 0.475684, 0.9253, 0.925262),
        "optional_thymoglobuline_c3_0p962__phi_0p25": (67.763200, 68.219830, 0.456630, 0.9998, 0.999770),
        "optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50": (63.538205, 63.985843, 0.447638, 0.8962, 0.896185),
        "optional_thymoglobuline_ae_downside_c3_0p952__phi_0p25": (65.129813, 65.557516, 0.427703, 0.9738, 0.973788),
    }
    require(
        isinstance(dz_cells, Mapping) and set(dz_cells.keys()) == set(expected_g28_cells.keys()),
        f"WS7 gate28a_shared_gate_dependence 6-cell keys mismatch: {sorted(dz_cells.keys()) if isinstance(dz_cells, Mapping) else None}",
    )
    for ckey, (exp_b, exp_a, exp_d, exp_f5_4dp, exp_f5_6dp) in expected_g28_cells.items():
        crec = dz_cells[ckey]
        require(
            isinstance(crec, Mapping)
            and abs(float(crec.get("p_d_or_z_full_success_c1_0p88_pct", 0.0)) - exp_b) < 1e-6
            and abs(float(crec.get("p_d_or_z_full_success_c1_0p90_pct", 0.0)) - exp_a) < 1e-6
            and abs(float(crec.get("p_d_or_z_full_success_delta_pp", 0.0)) - exp_d) < 1e-6
            and abs(float(crec.get("full_5arm_delta_pp", -1.0)) - exp_f5_4dp) < 1e-6
            and abs(float(crec.get("full_5arm_delta_unrounded_6dp_pp", -1.0)) - exp_f5_6dp) < 1e-6
            and abs(float(crec.get("p_d_and_z_h1_c1_0p88_pct", 0.0)) - 73.950605) < 1e-6
            and abs(float(crec.get("p_d_and_z_h1_c1_0p90_pct", 0.0)) - 73.024355) < 1e-6
            and abs(float(crec.get("p_d_or_z_h1_c1_0p88_pct", 0.0)) - 89.549395) < 1e-6
            and abs(float(crec.get("p_d_or_z_h1_c1_0p90_pct", 0.0)) - 90.475645) < 1e-6,
            f"WS7 gate28a_shared_gate_dependence cell {ckey} mismatch: {crec!r}",
        )
    # Single-rounded 2-dp Dinic Strassen endpoints & Arm-Z single-rounded deltas (WS7 v2.14.0 / WS7-T27)
    e5_5a_50 = t2_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"]["model_1b_central"]["phi_0p50"]
    require(
        abs(float(e5_5a_50.get("strassen_min_2dp_pct", 0.0)) - 65.40) < 1e-6
        and abs(float(e5_5a_50.get("strassen_max_2dp_pct", 0.0)) - 71.82) < 1e-6,
        f"WS7_E5_5A_STRASSEN_2DP_MISMATCH: {e5_5a_50.get('strassen_min_2dp_pct')!r} / {e5_5a_50.get('strassen_max_2dp_pct')!r}",
    )
    m5_50 = fut["scenarios_m0_to_m7"]["M5"]["model_1b_central"]["phi_0p50"]
    require(
        abs(float(m5_50.get("strassen_min_2dp_pct", 0.0)) - 75.57) < 1e-6
        and abs(float(m5_50.get("strassen_max_2dp_pct", 0.0)) - 80.46) < 1e-6,
        f"WS7_M5_STRASSEN_2DP_MISMATCH: {m5_50.get('strassen_min_2dp_pct')!r} / {m5_50.get('strassen_max_2dp_pct')!r}",
    )
    az_all_u = az_sens["all_incumbent_union"]
    require(
        abs(float(az_all_u.get("delta_vs_default_X_1b_phi0p50_pp", -1.0)) - 0.0629) < 1e-6
        and abs(float(az_all_u.get("delta_vs_default_X_1b_phi0p25_pp", -1.0)) - 0.0754) < 1e-6,
        f"WS7_ARMZ_SINGLE_ROUND_DELTA_MISMATCH: {az_all_u.get('delta_vs_default_X_1b_phi0p50_pp')!r} / {az_all_u.get('delta_vs_default_X_1b_phi0p25_pp')!r}",
    )
    three_note = g28_dep.get("three_arm_shared_gate_dependence_note", {}).get("by_phi", {})
    require(
        isinstance(three_note, Mapping)
        and abs(float(three_note.get("phi_0p50", {}).get("p_d_and_x_h1_delta_pp", 0.0)) - 0.059091) < 1e-6
        and abs(float(three_note.get("phi_0p25", {}).get("p_d_and_x_h1_delta_pp", 0.0)) - 0.088636) < 1e-6,
        f"WS7 gate28a_shared_gate_dependence 3-arm note mismatch: {three_note!r}",
    )

    # Direct per-parameter Gate 28-A eligible-PSC-only H1 diff on BOTH Tier-1 3-Arm AND Tier-2 5-Arm
    g28_pairs: tuple[tuple[Mapping[str, Any], Mapping[str, Any], str, bool], ...] = (
        (t1_sc["E5_Earned_G28A_3Arm_ZD"], t1_sc["E3_Earned_3Arm_Locked_ZD"], "Tier1_ZD", False),
        (t1_sc["E6_Earned_G28A_3Arm_ATG"], t1_sc["E4_Earned_3Arm_Locked_ATG"], "Tier1_ATG", False),
        (t2_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"], t2_sc["E3_Staged_5Arm_FollowOn_ZD"], "Tier2_ZD", True),
        (t2_sc["E6_Staged_G28A_EligOnly_5Arm_ATG"], t2_sc["E4_Staged_5Arm_FollowOn_ATG"], "Tier2_ATG", True),
    )
    for g_sc, b_sc, lbl, has_arm_z in g28_pairs:
        ceil_keys = ("c2_u", "c2_allo", "c2_auto", "c3", "phi_z_h1", "phi_z_h2", "phi_z_h3", "c1_z", "c1_univ")
        for ck in ceil_keys:
            if ck in b_sc["ceilings"]:
                require(
                    abs(float(g_sc["ceilings"][ck]) - float(b_sc["ceilings"][ck])) < 1e-12,
                    f"GATE28A_ELIG_ONLY_BREACH: {lbl} ceiling {ck} changed",
                )
        require(
            abs(float(g_sc["c4_u_nonO2"]) - float(b_sc["c4_u_nonO2"])) < 1e-12,
            f"GATE28A_ELIG_ONLY_BREACH: {lbl} c4_u_nonO2 changed",
        )
        require(
            set(g_sc["arm_marginals"].keys()) == set(b_sc["arm_marginals"].keys()),
            f"GATE28A_ELIG_ONLY_BREACH: {lbl} arm set changed",
        )
        require(
            abs(float(g_sc["arm_marginals"]["D-Open-v2"]["h1"]) - 0.78) < 1e-12,
            f"GATE28A_ELIG_ONLY_BREACH: {lbl} autologous D-Open-v2 H1 != 0.78",
        )
        if has_arm_z:
            require(
                abs(float(g_sc["arm_marginals"]["Arm-Z-Open-EP"]["h1"]) - 0.855) < 1e-12,
                f"GATE28A_ELIG_ONLY_BREACH: {lbl} non-pluripotent Arm-Z-Open-EP H1 != 0.855",
            )
        for ak in sorted(b_sc["arm_marginals"].keys()):
            require(
                abs(float(g_sc["arm_marginals"][ak]["h2"]) - float(b_sc["arm_marginals"][ak]["h2"])) < 1e-12,
                f"GATE28A_ELIG_ONLY_BREACH: {lbl} arm {ak} H2 changed",
            )
            require(
                abs(float(g_sc["arm_marginals"][ak]["h3"]) - float(b_sc["arm_marginals"][ak]["h3"])) < 1e-12,
                f"GATE28A_ELIG_ONLY_BREACH: {lbl} arm {ak} H3 changed",
            )

    return {
        "ws7_verifier_version": "2.14.0",
        "ws7_self_tests_passed": "27/27",
        "ws7_t20_verified": True,
        "ws7_t21_verified": True,
        "ws7_t22_verified": True,
        "ws7_t23_verified": True,
        "ws7_t24_verified": True,
        "ws7_t25_verified": True,
        "ws7_t26_verified": True,
        "ws7_t27_verified": True,
        "gate28a_shared_gate_dependence_disclosed": True,
        "gate28a_ae_downside_dependence_disclosed_and_labeled": True,
        "gate28a_e6_ae_5arm_shared_gate_label_verified": True,
        "gate28a_shared_gate_dependence_comparison_type": EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
        "gate28a_shared_gate_dependence_6cells_verified": True,
        "ws6_v177_slab_thickness_and_tau_n2_verified": True,
        "ws6_v178_submicron_swelled_probe_verified": True,
        "single_round_unrounded_deltas_and_strassen_verified": True,
        "ws6_slab_thickness_scope_propagated": True,
        "ws6_n2_equilibration_tau_assumption_propagated": True,
        "h4_builders_reject_boolean_probabilities": True,
        "ws6_provenance_value_and_alias_consistency_verified": True,
        "governed_post_g48_route_declaration_required": True,
        "earned_policy_mode_coupled_entry_point_verified": True,
        "ws6_post_cruise_phase_partition_propagated": True,
        "ws6_b0_13p58_lateral_origin_qualification_propagated": True,
        "stage_specific_pre_gate_route_declaration_consistent": True,
        "ws6_named_scenario_parameter_binding_and_source_ids_verified": True,
        "ws6_cruise_phase_extrema_window_propagated": True,
        "ws6_ambient_only_cruise_bounds_propagated": True,
        "ws6_current_schema_completeness_and_conflict_verified": True,
        "governed_bank_component_and_route_declarations_consistent": True,
        "hurdle_probability_vectors_nonnegative_and_bounded_verified": True,
        "ws6_pinned_results_sha256_verified": True,
        "ws6_cluster_max_po2_definition_propagated": True,
        "ws6_flight_dual_limit_whole_cluster_audit_propagated": True,
        "closed_arm_key_schema_enforced_scoring_and_serialization": True,
        "closed_arm_non_occupancy_key_count": EXPECTED_WS7_CLOSED_ARM_NON_OCCUPANCY_KEY_COUNT,
        "unique_route_identity_and_ws6_roster_role_verified": True,
        "governed_bank_declared_constructs_consistent_and_replayable": True,
        "gy041_blocked_identifier_strings_count": 91,
        "gy041_blocked_identifier_strings_normalized_count": 85,
        "thymoglobuline_product_specific_regimen_id": EXPECTED_WS7_THYMOGLOBULINE_REGIMEN_ID,
        "thymoglobuline_product_specific_scenarios_checked": len(thymoglobuline_checked),
        "canonical_bank_complete_construct_identity_verified": True,
        "distinct_canonical_bank_ids_and_roster_parity_verified": True,
        "canonical_bank_identity_registry_enforced": True,
        "explicit_allele_occupancy_type_and_canonical_agreement_verified": True,
        "explicit_allele_occupancy_representation_uniform_4site_completeness_verified": True,
        "ws6_ground_pressure_waveform_scope_propagated": True,
        "ws6_po2_extrema_comparison_precision_propagated": True,
        "ws6_placement_geometry_scope_propagated": True,
        "ws6_brush_model_parameter_scope_propagated": True,
        "ws6_tabulated_lookup_range_mmhg_propagated": True,
        "ws6_off_center_sizing_status_propagated": True,
        "unoccupied_osh2b_3site_held_outside_g48_05_verified": True,
        "governed_primary_editor_arms_audited_count": earned_arms_audited,
        "zero_pre_gate49_editor_h1_h2_lift_verified": True,
        "withdrawn_hetv2_comparators_segregated_unclaimed": True,
        "e0_eq_m0_phi_0p50_pct": float(e0_chk["recomputed_e0_phi_0p50_pct"]),
        "e0_no_pdl1_pre_g48_2r_pct": float(bw["E0_NoPDL1_PreG48_2R"]["model_1b_central"]["phi_0p50"]["modular_pct"]),
        "e1a_plus_r2_3passive_pct": float(bw["E1a_PlusR2_3Passive"]["model_1b_central"]["phi_0p50"]["modular_pct"]),
        "e1b_plus_4a_4route_pct": float(bw["E1b_Plus4A_4Route"]["model_1b_central"]["phi_0p50"]["modular_pct"]),
        "tier1_3arm_e3_zd_phi050_pct": e3_3a,
        "tier1_3arm_e3_zd_phi025_pct": float(t1_sc["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p25"]["modular_pct"]),
        "tier1_3arm_e5_g28a_zd_phi050_pct": float(t1_sc["E5_Earned_G28A_3Arm_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]),
        "tier2_5arm_e3_zd_phi050_pct": e3_5a,
        "tier2_5arm_e3_zd_phi025_pct": float(t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p25"]["modular_pct"]),
        "tier2_5arm_e5_g28a_eligonly_zd_phi050_pct": float(t2_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]),
        "design_a_pct": float(da["design_a_recomputed_pct"]),
        "design_a_drift_pp": float(da["design_a_drift_pp"]),
        "passive_3r_pct": 91.8883,
        "passive_only_leak_pp": 0.0,
        "zero_drug_c3_locked_0p942_count": len(zero_drug_checked),
        "d_open_h2_locked_0p92_count": len(d_open_h2_checked),
        "gate28a_eligible_psc_only_invariance_verified": True,
        "arm_z_h3_coupling_sensitivity_verified": True,
        "fixed_joint_exclusive_arm_pp_verified": True,
        "future_wave3_claimed_in_iip0073_0076": False,
        "hypothetical_sensitivities_claimed_in_iip0073_0076": False,
    }


def compute_expected_website_spec_43_keys(w7_doc: Mapping[str, Any]) -> dict[str, float]:
    """Compute the exact 43 additive `track2V2*` Model 1b percentages directly from live WS7 v2.13.0 receipt."""
    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    bw = earned["baselines_and_hardware_waterfall"]
    t1_sc = earned["frozen_deliverable_earned_core_3arm"]["scenarios"]
    t1_se = earned["frozen_deliverable_earned_core_3arm"]["sensitivities"]
    t2_sc = earned["conditional_staged_follow_on_5arm"]["scenarios"]
    t2_se = earned["conditional_staged_follow_on_5arm"]["sensitivities"]

    def _m1b(container: Mapping[str, Any], code: str, phi: str, field: str) -> float:
        return float(container[code]["model_1b_central"][phi][field])

    return {
        "track2V2BaselineE0ModularPct": _m1b(bw, "E0", "phi_0p50", "modular_pct"),
        "track2V2BaselineE0LockedPct": _m1b(bw, "E0", "phi_0p50", "locked_pct"),
        "track2V2CounterfactualNoPdl1PreG48ModularPct": _m1b(bw, "E0_NoPDL1_PreG48_2R", "phi_0p50", "modular_pct"),
        "track2V2HardwarePlusR2ModularPct": _m1b(bw, "E1a_PlusR2_3Passive", "phi_0p50", "modular_pct"),
        "track2V2HardwarePlus4AModularPct": _m1b(bw, "E1b_Plus4A_4Route", "phi_0p50", "modular_pct"),
        "track2V2EarnedCore3ArmZeroDrugModularPct": _m1b(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p50", "modular_pct"),
        "track2V2EarnedCore3ArmZeroDrugLockedPct": _m1b(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p50", "locked_pct"),
        "track2V2EarnedCore3ArmZeroDrugPhi025ModularPct": _m1b(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p25", "modular_pct"),
        "track2V2EarnedCore2ArmNoXZeroDrugModularPct": _m1b(t1_se, "E3_Earned_2Arm_noX_ZD", "phi_0p50", "modular_pct"),
        "track2V2EarnedCore2ArmNoXZeroDrugLockedPct": _m1b(t1_se, "E3_Earned_2Arm_noX_ZD", "phi_0p50", "locked_pct"),
        "track2V2EarnedCore2ArmNoXZeroDrugPhi025ModularPct": _m1b(t1_se, "E3_Earned_2Arm_noX_ZD", "phi_0p25", "modular_pct"),
        "track2V2EarnedCore3ArmMeldAtgModularPct": _m1b(t1_sc, "E4_Earned_3Arm_Locked_ATG", "phi_0p50", "modular_pct"),
        "track2V2EarnedCore3ArmMeldAtgLockedPct": _m1b(t1_sc, "E4_Earned_3Arm_Locked_ATG", "phi_0p50", "locked_pct"),
        "track2V2EarnedCore3ArmMeldAtgPhi025ModularPct": _m1b(t1_sc, "E4_Earned_3Arm_Locked_ATG", "phi_0p25", "modular_pct"),
        "track2V2EarnedCore3ArmMeldAtgAeDownsideModularPct": _m1b(t1_se, "E4_AE_Downside_3Arm_ATG", "phi_0p50", "modular_pct"),
        "track2V2EarnedCore3ArmMeldAtgAeDownsidePhi025Pct": _m1b(t1_se, "E4_AE_Downside_3Arm_ATG", "phi_0p25", "modular_pct"),
        "track2V2EarnedGate28A3ArmZeroDrugModularPct": _m1b(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p50", "modular_pct"),
        "track2V2EarnedGate28A3ArmZeroDrugLockedPct": _m1b(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p50", "locked_pct"),
        "track2V2EarnedGate28A3ArmZeroDrugPhi025ModularPct": _m1b(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p25", "modular_pct"),
        "track2V2EarnedGate28A3ArmMeldAtgModularPct": _m1b(t1_sc, "E6_Earned_G28A_3Arm_ATG", "phi_0p50", "modular_pct"),
        "track2V2EarnedGate28A3ArmMeldAtgLockedPct": _m1b(t1_sc, "E6_Earned_G28A_3Arm_ATG", "phi_0p50", "locked_pct"),
        "track2V2EarnedGate28A3ArmMeldAtgPhi025ModularPct": _m1b(t1_sc, "E6_Earned_G28A_3Arm_ATG", "phi_0p25", "modular_pct"),
        "track2V2EarnedGate28A3ArmMeldAtgAeDownsideModularPct": _m1b(t1_se, "E6_AE_Downside_3Arm_ATG", "phi_0p50", "modular_pct"),
        "track2V2EarnedGate28A3ArmMeldAtgAeDownsidePhi025Pct": _m1b(t1_se, "E6_AE_Downside_3Arm_ATG", "phi_0p25", "modular_pct"),
        "track2V2Staged5ArmZeroDrugModularPct": _m1b(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p50", "modular_pct"),
        "track2V2Staged5ArmZeroDrugLockedPct": _m1b(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p50", "locked_pct"),
        "track2V2Staged5ArmZeroDrugPhi025ModularPct": _m1b(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p25", "modular_pct"),
        "track2V2Staged4ArmNoXZeroDrugModularPct": _m1b(t2_se, "E3_Staged_4Arm_noX_ZD", "phi_0p50", "modular_pct"),
        "track2V2Staged4ArmNoXZeroDrugLockedPct": _m1b(t2_se, "E3_Staged_4Arm_noX_ZD", "phi_0p50", "locked_pct"),
        "track2V2Staged4ArmNoXZeroDrugPhi025ModularPct": _m1b(t2_se, "E3_Staged_4Arm_noX_ZD", "phi_0p25", "modular_pct"),
        "track2V2Staged5ArmMeldAtgModularPct": _m1b(t2_sc, "E4_Staged_5Arm_FollowOn_ATG", "phi_0p50", "modular_pct"),
        "track2V2Staged5ArmMeldAtgLockedPct": _m1b(t2_sc, "E4_Staged_5Arm_FollowOn_ATG", "phi_0p50", "locked_pct"),
        "track2V2Staged5ArmMeldAtgPhi025ModularPct": _m1b(t2_sc, "E4_Staged_5Arm_FollowOn_ATG", "phi_0p25", "modular_pct"),
        "track2V2Staged5ArmMeldAtgAeDownsideModularPct": _m1b(t2_se, "E4_AE_Downside_5Arm_ATG", "phi_0p50", "modular_pct"),
        "track2V2Staged5ArmMeldAtgAeDownsidePhi025Pct": _m1b(t2_se, "E4_AE_Downside_5Arm_ATG", "phi_0p25", "modular_pct"),
        "track2V2StagedGate28A5ArmZeroDrugModularPct": _m1b(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p50", "modular_pct"),
        "track2V2StagedGate28A5ArmZeroDrugLockedPct": _m1b(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p50", "locked_pct"),
        "track2V2StagedGate28A5ArmZeroDrugPhi025ModularPct": _m1b(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p25", "modular_pct"),
        "track2V2StagedGate28A5ArmMeldAtgModularPct": _m1b(t2_sc, "E6_Staged_G28A_EligOnly_5Arm_ATG", "phi_0p50", "modular_pct"),
        "track2V2StagedGate28A5ArmMeldAtgLockedPct": _m1b(t2_sc, "E6_Staged_G28A_EligOnly_5Arm_ATG", "phi_0p50", "locked_pct"),
        "track2V2StagedGate28A5ArmMeldAtgPhi025ModularPct": _m1b(t2_sc, "E6_Staged_G28A_EligOnly_5Arm_ATG", "phi_0p25", "modular_pct"),
        "track2V2StagedGate28A5ArmMeldAtgAeDownsideModularPct": _m1b(t2_se, "E6_AE_Downside_5Arm_ATG", "phi_0p50", "modular_pct"),
        "track2V2StagedGate28A5ArmMeldAtgAeDownsidePhi025Pct": _m1b(t2_se, "E6_AE_Downside_5Arm_ATG", "phi_0p25", "modular_pct"),
    }


G48_07_UNIVERSAL_25_ADVERSE_HARD_STOP_RE = re.compile(
    r"(?:caspase-3/9\s*<\s*5\.0[×x]?(?:(?!\.\s)[^\n]){0,120}vk\s*>=\s*1"
    r"|vk\s*>=\s*1(?:(?!\.\s)[^\n]){0,120}caspase-3/9\s*<\s*5\.0[×x]?)"
    r"(?:(?!\.\s)[^\n]){0,120}FAIL_HARD_STOP"
    r"(?:(?!\.\s)[^\n]){0,120}(?:ANY|all)\s+of\s+(?:all\s+|the\s+)?25"
    r"(?:(?!\.\s)[^\n]){0,180}both(?:(?!\.\s)[^\n]){0,60}infected"
    r"(?:(?!\.\s)[^\n]){0,80}uninfected(?:(?!\.\s)[^\n]){0,40}when\s+supplied",
    re.I,
)
G48_07_INFECTED_10_ESTIMAND_RE = re.compile(
    r"(?:U_esc(?:,total)?(?:(?!\.\s)[^\n]){0,80}U_(?:esc,)?cond"
    r"(?:(?!\.\s)[^\n]){0,220}10\s+infected(?:(?!\.\s)[^\n]){0,120}(?:CVB4|HCMV)"
    r"|10\s+(?:Combinations|infected)(?:(?!\.\s)[^\n]){0,420}U_esc(?:,total)?"
    r"(?:(?!\.\s)[^\n]){0,80}U_(?:esc,)?cond)",
    re.I,
)
G48_07_NARROWING_REGRESSION_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    (
        "adverse_veto_narrowed_to_10_infected",
        re.compile(
            r"(?:vk\s*>=\s*1|caspase-3/9\s*<\s*5\.0[×x]?|viable\s+viral-positive\s+survivor|FAIL_HARD_STOP)"
            r"(?:(?!(?:\.\s|however|whereas|while|any\s+of\s+(?:all\s+|the\s+)?25|;\s))[^\n]){0,180}"
            r"(?:(?:appl(?:y|ies|ied)|scop(?:e|ed|ing)|restrict(?:ed)?|limit(?:ed)?|trigger(?:s|ed)?)\s+)?"
            r"(?:strictly|only|exclusively)\s+(?:to|in|for|on)\s+(?:the\s+)?10\s*(?:infected|CVB4|HCMV)",
            re.I,
        ),
    ),
    (
        "adverse_veto_scoped_to_10_infected_no_25",
        re.compile(
            r"(?:vk\s*>=\s*1|caspase-3/9\s*<\s*5\.0[×x]?|FAIL_HARD_STOP)"
            r"(?:(?!(?:\.\s|however|whereas|while|any\s+of\s+(?:all\s+|the\s+)?25|;\s))[^\n]){0,90}"
            r"(?:in\s+the\s+10\s+infected|to\s+the\s+10\s+infected|on\s+the\s+10\s+infected)",
            re.I,
        ),
    ),
    (
        "10_infected_only_includes_adverse_veto",
        re.compile(
            r"(?:strictly|only|exclusively)\s+(?:to|in|for|on)\s+(?:the\s+)?10\s*infected"
            r"(?:(?!(?:\.\s|however|whereas|while|any\s+of\s+(?:all\s+|the\s+)?25))[^\n]){0,140}"
            r"(?:including|covering|for\s+both|namely)\s+(?:(?!\.\s)[^\n]){0,80}(?:vk\s*>=\s*1|caspase-3/9\s*<\s*5\.0[×x]?)",
            re.I,
        ),
    ),
    (
        "uninfected_15_exempt_from_adverse_hard_stop",
        re.compile(
            r"(?:15\s+uninfected|uninfected\s+(?:regimes?|combinations?))(?:(?!\.\s)[^\n]){0,120}"
            r"(?:exempt\s+from|excluded\s+from|do\s+not\s+(?:trigger|check|enforce|apply)|never\s+trigger|skip(?:s|ping)?\s+all)"
            r"(?:(?!\.\s)[^\n]){0,80}(?:FAIL_HARD_STOP|vk\s*>=\s*1|caspase-3/9)",
            re.I,
        ),
    ),
)


def audit_g48_07_universal_adverse_hard_stop_guard(
    texts_by_doc: Mapping[str, str],
) -> dict[str, Any]:
    """
    Cross-IIP P1 Regression Guard (`G48-07`):
    Confirms every audited governance/brief document:
      1. Scopes infection-conditional dual escape estimands (`U_esc,total` / `U_esc,cond`) to the
         `10` infected CVB4/HCMV combinations;
      2. Preserves universal `FAIL_HARD_STOP` on ANY supplied adverse `caspase-3/9 < 5.0x` or viable
         viral-positive survivor `vk >= 1` across ANY of the `25` combinations (both infected AND
         uninfected when supplied); and
      3. Contains ZERO narrowing regressions restricting `vk >= 1` or `caspase-3/9 < 5.0x` strictly
         to the `10` infected combinations or exempting uninfected combinations from `FAIL_HARD_STOP`.
    """
    checked: list[str] = []
    for label, txt in sorted(texts_by_doc.items()):
        norm = txt.replace("`", "").replace("*", "")
        for pat_name, rx in G48_07_NARROWING_REGRESSION_PATTERNS:
            require(
                rx.search(norm) is None,
                f"G48_07_ADVERSE_VETO_NARROWED_TO_10_INFECTED:{label}:{pat_name}",
            )
        require(
            G48_07_INFECTED_10_ESTIMAND_RE.search(norm) is not None,
            f"G48_07_MISSING_10_INFECTED_ESTIMAND_SCOPE:{label}",
        )
        require(
            G48_07_UNIVERSAL_25_ADVERSE_HARD_STOP_RE.search(norm) is not None,
            f"G48_07_MISSING_UNIVERSAL_25_ADVERSE_HARD_STOP:{label}",
        )
        checked.append(label)
    return {
        "g48_07_universal_25_adverse_hard_stop_verified": True,
        "docs_audited": checked,
        "narrowing_regression_hits": 0,
    }


UNCONSTRAINED_MONOTONIC_GROUND_RE = re.compile(
    r"(?:\b(?:any|all|unconstrained)\s+monotonic\s+(?:ground|ascent|ambient[\s-]pressure|pressure[\s-]time|waveform)"
    r"|\bmonotonic\s+(?:ground\s+)?(?:ascent|ramp|waveform)s?\s+(?:up\s+to\s+1,?000\s*m|<=?\s*1,?000\s*m|pass(?:es|ing)?|qualif(?:y|ies|ied)))",
    re.I,
)
ARBITRARY_MONOTONIC_GROUND_RE = re.compile(
    r"\barbitrary\s+monotonic\s+(?:ground|ascent|ambient[\s-]pressure|pressure[\s-]time|waveform)",
    re.I,
)


MIXED_PRESSURE_RAMP_SIGN_RE = re.compile(
    r"(?:760(?:\.0)?\s*[\-\u2212]\s*(?:ΔP|delta_P|85\.9)|P_start\s*[\-\u2212]\s*(?:ΔP|delta_P))",
    re.I,
)
ALL_PENDING_CLAIMS_RE = re.compile(r"\ball\s+pending\s+claims\b", re.I)


def _audit_no_unconstrained_monotonic_ground_wording(text: str, label: str) -> None:
    """Reject regressions reverting ground waveform scope to unconstrained monotonic or mixed-sign wording."""
    require(
        LEGACY_PRE_R9_WS6_GROUND_STATUS not in text,
        f"{label}_LEGACY_PRE_R9_UNCONSTRAINED_GROUND_STATUS_FORBIDDEN",
    )
    require(
        LEGACY_R9_WS6_GROUND_STATUS not in text
        and LEGACY_R9_WS6_GROUND_WAVEFORM_SCOPE not in text
        and LEGACY_R9_WS6_FLIGHT_CONVERGENCE_STATUS not in text,
        f"{label}_LEGACY_R9_WS6_STATUS_FORBIDDEN",
    )
    require(
        MIXED_PRESSURE_RAMP_SIGN_RE.search(text) is None,
        f"{label}_MIXED_PRESSURE_RAMP_SIGN_CONVENTION_FORBIDDEN",
    )
    require(
        UNCONSTRAINED_MONOTONIC_GROUND_RE.search(text) is None,
        f"{label}_UNCONSTRAINED_MONOTONIC_GROUND_WORDING_FORBIDDEN",
    )
    for m in ARBITRARY_MONOTONIC_GROUND_RE.finditer(text):
        prefix = text[max(0, m.start() - 12) : m.start()].lower().rstrip()
        require(
            prefix.endswith("not"),
            f"{label}_UNNEGATED_ARBITRARY_MONOTONIC_GROUND_WORDING_FORBIDDEN",
        )


def _audit_dec158_unambiguous_heading(dec158_body: str) -> None:
    """
    Fail-closed check that DEC-158's heading line clearly distinguishes Zero-Drug Core / Gate 28-A
    (63.71%/65.00% & 66.87%/67.77%) from Optional 1-Day Thymoglobuline MELD-ATG Core / Gate 28-A
    (66.76%/68.11% & 69.72%/70.65%) without ambiguous unlabeled 'Zero-Drug vs Optional' conflation.
    """
    heading = dec158_body.splitlines()[0] if dec158_body.splitlines() else ""
    heading_norm = heading.replace("`", "")
    require(
        re.search(r"Zero-Drug\s+vs\.?\s+Optional", heading_norm, re.I) is None,
        f"DEC158_HEADING_AMBIGUOUS_ZERO_DRUG_VS_OPTIONAL_FORBIDDEN:{heading[:140]!r}",
    )
    for req_tok in (
        "Zero-Drug Core / Gate 28-A",
        "63.71%",
        "65.00%",
        "66.87%",
        "67.77%",
        "Optional 1-Day Thymoglobuline MELD-ATG Core / Gate 28-A",
        "66.76%",
        "68.11%",
        "69.72%",
        "70.65%",
    ):
        require(
            req_tok in heading_norm,
            f"DEC158_HEADING_MISSING_EXPLICIT_REGIMEN_TOKEN:{req_tok!r}",
        )
    idx_zd = heading_norm.index("Zero-Drug Core / Gate 28-A")
    idx_63 = heading_norm.index("63.71%")
    idx_65 = heading_norm.index("65.00%")
    idx_6687 = heading_norm.index("66.87%")
    idx_6777 = heading_norm.index("67.77%")
    idx_opt = heading_norm.index("Optional 1-Day Thymoglobuline MELD-ATG Core / Gate 28-A")
    idx_6676 = heading_norm.index("66.76%")
    idx_6811 = heading_norm.index("68.11%")
    idx_6972 = heading_norm.index("69.72%")
    idx_7065 = heading_norm.index("70.65%")
    require(
        idx_zd < idx_63 < idx_65 < idx_6687 < idx_6777 < idx_opt < idx_6676 < idx_6811 < idx_6972 < idx_7065,
        f"DEC158_HEADING_REGIMEN_PAIR_ORDERING_AMBIGUOUS:{heading[:180]!r}",
    )


def _audit_two_sentence_trial_vs_graft_model_separation(website_spec_text: str) -> None:
    """
    Fail-closed verification that BOTH §2.5 plain-English website summaries
    (changelog/contributions guidance AND openislet-starter-pack.md.ts replacement)
    explicitly separate unvalidated conditional graft-model Thymoglobuline scenarios
    from the cited MELD-ATG clinical trial native beta-cell C-peptide endpoint
    (PMID 40976248) across two distinct sentences.
    """
    changelog_bullet = None
    starter_bullet = None
    for ln in website_spec_text.splitlines():
        if "Communicate clearly in plain English:" in ln:
            changelog_bullet = ln
        elif "**Starter Pack Replacement" in ln:
            starter_bullet = ln
    require(
        changelog_bullet is not None and starter_bullet is not None,
        "WEBSITE_SPEC_MISSING_CHANGELOG_OR_STARTER_PACK_SUMMARY_BULLETS",
    )
    for lbl, ln in (("changelog_guidance", changelog_bullet or ""), ("starter_pack", starter_bullet or "")):
        require(
            "unvalidated conditional graft-model scenarios in the modeled allogeneic/autologous islet-transplant setting" in ln
            and "neither measured graft outcomes nor clinical trial confidence intervals. Separately, the cited" in ln
            and "preservation of native beta-cell function (stimulated C-peptide)" in ln
            and "not transplanted islet graft outcomes." in ln,
            f"WEBSITE_SPEC_MISSING_TWO_SENTENCE_TRIAL_VS_GRAFT_SEPARATION:{lbl}",
        )


def _audit_website_spec_step4a_before_step4b(website_spec_text: str) -> None:
    """
    Fail-closed verification that `WEBSITE_TRACK2_V2_DELTA_SPEC.md` §2.6
    enforces running `scripts/verify_iip0073_0076_wave.py --mode installed --check` from
    the private `OpenIslet` root FIRST (`Step 4A`, requiring `projection = private_upstream_foldin`
    to verify full `DEC-155..158` bodies in private `docs/PROJECT-DECISIONS-LOG.md`) strictly
    BEFORE checking the exported public bundle `<tmpPublicDir>` (`Step 4B` / `--verify-public-bundle`).
    """
    m_26 = re.search(r"### 2\.6[\s\S]*?(?=\n---|\Z)", website_spec_text)
    require(m_26 is not None, "WEBSITE_SPEC_STEP4A_MISSING_SECTION_2P6")
    sec_26 = m_26.group(0) if m_26 is not None else ""
    for req_tok in (
        "Step 4A",
        "Step 4B",
        "projection = private_upstream_foldin",
        "scripts/verify_iip0073_0076_wave.py --mode installed --check",
        "--verify-public-bundle",
    ):
        require(req_tok in sec_26, f"WEBSITE_SPEC_STEP4A_4B_MISSING_TOKEN:{req_tok!r}")
    idx_4a = sec_26.index("Step 4A")
    idx_4b = sec_26.index("Step 4B")
    require(idx_4a < idx_4b, "WEBSITE_SPEC_STEP4A_MUST_PRECEDE_STEP4B")
    step4a_block = sec_26[idx_4a:idx_4b]
    require(
        "projection = private_upstream_foldin" in step4a_block
        and "scripts/verify_iip0073_0076_wave.py --mode installed --check" in step4a_block
        and "docs/PROJECT-DECISIONS-LOG.md" in step4a_block,
        "WEBSITE_SPEC_STEP4A_BLOCK_MISSING_PRIVATE_UPSTREAM_FOLDIN_REQUIREMENT",
    )
    step4b_block = sec_26[idx_4b:]
    require(
        "--verify-public-bundle" in step4b_block and "<tmpPublicDir>" in step4b_block,
        "WEBSITE_SPEC_STEP4B_BLOCK_MISSING_PUBLIC_BUNDLE_VERIFICATION",
    )


def audit_w7_cross_iip_governance_disclosures(
    *,
    iip73_text: str,
    iip74_text: str | None,
    iip75_text: str | None,
    iip76_text: str,
    dec155_156_text: str,
    dec157_158_text: str,
    website_spec_text: str | None = None,
    ws7_report_text: str | None = None,
    gy041_text: str | None = None,
    brief_text: str | None = None,
    ws4_t3_report_text: str | None = None,
) -> dict[str, bool]:
    """
    Fail-closed cross-IIP consistency & v1.14.0 hardening audit in Gate W7:
      1. IIP-0073 & DEC-155: `WS6 v1.7.8` nominal `80.0 um` slab-thickness scope (`80.0 um` PASS `2.9976758 / 2.9982681`,
         live `80.05 um` sub-micron swelled probe PASS `2.9988593 / 2.9994522 <= 3.00 min` with verdict
         `PASS_SUBMICRON_PROBE_STILL_HELD_ABOVE_NOMINAL_80P0_UM_G47_02_G47_03`, `81.0 um` FAIL `3.0236596 / 3.0232520`,
         `85.0 um` FAIL `3.1233891 / 3.1228950`), `Google Patents publication screening` (zero `"Primary-Register"`),
         `n2_equilibration_tau_assumption_min = 30.0 min` + operational `> 800 m` hold + illustrative non-physiological
         `tau_n2 = 60.0 min` sensitivity (`14.5124 mmHg`, `4.38 min < 15`), CNRS `EP3474911B1` Method Claim 1 (`:4357`)
         vs Product Claim 13 (`:4448`, final aryl-amino formula (VI)) vs `US11383008B2` Claim 1 (`:5760`),
         Janssen `UCN0646`/`UNC0646`, reference lateral origin `(0, 0)` vs `(0.07, 0.07)`, explicit 4-phase post-cruise partition,
         and `v1.7.8`/`v1.14.0`/`v1.16.0`/`v2.14.0`/`27/27`/`WS7-T27`/`28/28`/`WAVE-T28`.
      2. IIP-0074 & DEC-156: `UCSC LiftOver` excerpt `:110/:679` unverified/not-replayed attribution (zero `"Ensembl REST"`),
         Gate 5 submitted `u95_exact` `1e-18` absolute tolerance (`:4560/:4583/:4595`) separated from strict `<= 1e-8` cutoff
         on independently recomputed 75-digit Decimal bound (`:4586`), Gate 5 native `:4497/:4507` missing-denominator-with-survivor
         disclosure + `HOLD_PENDING_GATE5_NATIVE_MISSING_DENOMINATOR_SURVIVOR_PRECEDENCE_ALIGNMENT`, standalone `:6085/:6200`
         `HOLD_GATE0V_UNREGISTERED_PRODUCT_VARIANT_ID` vs composite `:3738` `HOLD_COMPOSITE_UNREGISTERED_PRODUCT_VARIANT_ID`,
         `<= 2.0%` cross-activation numeric criterion (zero `"zero cross-activation"`), `US 11,788,101 B2`
         `anticipated_expiration = 2037-03-29` (zero `"adjusted"` qualifier), unconditional `oq012_clonogenic_regrowth_pass`
         (`:4464/:4576/:5367`), first-trigger vs composite release authority, & `v1.14.0`/`v1.16.0`/`v2.14.0`/`27/27`/`WS7-T27`/`28/28`/`WAVE-T28`.
      3. IIP-0075 & DEC-157 (+ staging-only `WS4_TIER3_CONSENSUS_REPORT.md` supersession notice):
         `Dec 5, 2033` / `0 d` PTA scoped strictly to US `US 10,731,181 B2` with `EP3138910` explicitly unverified,
         proposed Stage-0 ZFN off-target nomination protocol pending Stage-0 qualification (zero `"ZFN-Validated"`/`"ZFN-validated"`),
         `GATE-46` baseline projection attribution for Broad/MilliporeSigma/CVC US CRISPR patent terms (zero `"remain in force until late 2033"`),
         separate Sangamo `'393`/`'900` expiries, separate ZFDesign assignees, `US20250191685A1` declared A1 count `27` + Claim 1 verbatim ONLY,
         `G49-03` locks, & `v1.14.0`/`v2.14.0`/`27/27`/`WS7-T27`.
      4. IIP-0076, DEC-158, GY-041, WEBSITE_TRACK2_V2_DELTA_SPEC.md, Brief, & WS7 Report:
         single-rounded unrounded deltas (`0.9801`, `[65.40, 71.82]`), Dinic Strassen coupling footnotes (`d123`, `d4_mod`),
         mandatory Step 4A `private_upstream_foldin` check before Step 4B public-bundle verification in `WEBSITE_TRACK2_V2_DELTA_SPEC.md`,
         6-cell Gate 28-A shared-gate dependence disclosure incl. AE downside `{D, Z}` (`+0.447638 / +0.427703 pp`,
         `63.538205 -> 63.985843%` / `65.129813 -> 65.557516%`) & updated `E6_AE_Downside_5Arm_ATG` shared-gate label (`:8948`),
         `Arm-Z` constant `H3` overlap (`72.476847%` / `73.223551%`) & reduced full-success overlap (`-0.062880 / -0.075361 pp`),
         `PMAIP1_KD` computational `CRISPRi` knockdown excluding proposed `PMAIP1` knockout, two-sentence website trial-vs-graft-model
         separation, `WS7 v2.14.0` (`27/27` / `WS7-T27`), `Wave v1.16.0` (`28/28` / `WAVE-T28`), unambiguous `DEC-158` heading,
         & universal `25`-cell adverse `FAIL_HARD_STOP`.
      5. Global stale version/extrema/regression bans across all audited documents (allowing clean `24/24` X-ray Zn2+ bonds /
         flight scenarios and `27/27` WS7 self-tests while rejecting stale pre-`v1.14.0` / `v1.15.0` / `v1.7.7` / `v2.13.0` / `26/26` / `WAVE-T27` / `:8841` tokens).
    """
    dec55_secs = _extract_dec_sections(dec155_156_text, stop_at_any_h2=False)
    dec155_list = dec55_secs.get(155, [])
    dec156_list = dec55_secs.get(156, [])
    require(len(dec155_list) == 1, f"DEC155_SECTION_MISSING_OR_DUPLICATE: found {len(dec155_list)}")
    require(len(dec156_list) == 1, f"DEC156_SECTION_MISSING_OR_DUPLICATE: found {len(dec156_list)}")
    dec155_body = dec155_list[0]
    dec156_body = dec156_list[0]

    dec57_secs = _extract_dec_sections(dec157_158_text, stop_at_any_h2=False)
    dec157_list = dec57_secs.get(157, [])
    dec158_list = dec57_secs.get(158, [])
    require(len(dec157_list) == 1, f"DEC157_SECTION_MISSING_OR_DUPLICATE: found {len(dec157_list)}")
    require(len(dec158_list) == 1, f"DEC158_SECTION_MISSING_OR_DUPLICATE: found {len(dec158_list)}")
    dec157_body = dec157_list[0]
    dec158_body = dec158_list[0]

    _audit_dec158_unambiguous_heading(dec158_body)

    forbidden_counsel_phrase = "counsel" + "-confirmed"
    us_siblings_re = re.compile(r"\bUS\s+siblings\b", re.I)
    stale_ambient_cruise_re = re.compile(r"89\.56[\u2013\-]90\.97|\b90\.97\b")
    pub_20_a1_claims_re = re.compile(r"20\s+published\s+A1\s+claims", re.I)
    pending_27_claims_re = re.compile(r"pending\s+across\s+27\s+claims", re.I)
    only_if_both_marginal_re = re.compile(r"ONLY\s+IF\s+both\s+marginal", re.I)
    req_each_marginal_95_re = re.compile(r"requires\s+each\s+marginal\s+to\s+achieve\s+at\s+least\s+95%", re.I)
    oq012_in_de_paren_re = re.compile(r"decision-eligible\s+branch\s*\(\s*`?oq012_clonogenic_regrowth_pass", re.I)
    oq012_restricted_de_re = re.compile(
        r"`?oq012_clonogenic_regrowth_pass`?[^\n]{0,120}(?:strictly\s+)?(?:restricted|applies?\s+only|limited)\s+to\s+(?:the\s+)?decision-eligible\s+branch",
        re.I,
    )
    zfdesign_nyu_conflate_re = re.compile(
        r"(?:WO\s*2023/097406\s*A1|WO2023097406A1|US\s*2025/0191685\s*A1|US20250191685A1)"
        r"(?:(?!US\s*2024|20240092844|\bvs\b|NOT\s+NYU)[^\n]){0,140}"
        r"(?<!NOT\s)(?<!not\s)\b(?:NYU\s*(?:\+|/|and|;|,)\s*(?:University\s+of\s+)?Toronto|"
        r"(?:University\s+of\s+)?Toronto\s*(?:\+|/|and|;|,)\s*(?:NYU|New\s+York\s+University))",
        re.I,
    )
    stale_24_selftest_re = re.compile(r"\b24/24\s+(?:fail-closed\s+)?(?:self-test|PASS|WS7|Wave)", re.I)
    stale_wave_pre_v1160_re = re.compile(r"\bWave(?:\s+Verifier)?\s+v1\.1[345]\.0\b", re.I)

    # 1. IIP-0073 & DEC-155 v1.14.0 hardening (WS6 v1.7.8 80.05 um sub-micron probe, Google Patents publication screening, slab scope & tau_n2, CNRS Claim 1 vs Product Claim 13, Janssen spellings, ref origin, 4-phase partition)
    for label, txt in (("IIP-0073", iip73_text), ("DEC-155", dec155_body)):
        require(
            PRIMARY_REGISTER_RE.search(txt) is None,
            f"{label}_PRIMARY_REGISTER_OVERCLAIM_FORBIDDEN",
        )
        require(
            re.search(r">=\s*48\.05\s*mL", txt) is None,
            f"{label}_WITHDRAWN_48P05_ML_FIXED_OFFCENTER_ALT_FORBIDDEN",
        )
        require(
            re.search(re.escape(forbidden_counsel_phrase), txt, re.I) is None,
            f"{label}_COUNSEL_CONFIRMED_OVERCLAIM_FORBIDDEN",
        )
        require(
            us_siblings_re.search(txt) is None,
            f"{label}_BETA_O2_US_SIBLINGS_MISCLASSIFICATION_FORBIDDEN",
        )
        require(
            stale_ambient_cruise_re.search(txt) is None,
            f"{label}_STALE_89P56_90P97_AMBIENT_CRUISE_PEAK_FORBIDDEN",
        )
        _audit_no_unconstrained_monotonic_ground_wording(txt, label)
        for req_tok in (
            EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
            "80.05",
            "2.9988593",
            "2.9994522",
            EXPECTED_WS6_SUBMICRON_PROBE_VERDICT,
            "2.9976758",
            "2.9982681",
            "3.0236596",
            "3.0232520",
            "3.1233891",
            "3.1228950",
            "n2_equilibration_tau_assumption_min",
            "30.0",
            "60.0",
            "14.5124",
            "4.38",
            "tau_n2",
            "EP3474911B1",
            ":4357",
            ":4448",
            "formula (VI)",
            "aryl-amino",
            "US11383008B2",
            ":5760",
            "EP2225331B1",
            EXPECTED_EP2225331B1_HOLD_STATUS,
            "EP2370021B1",
            "2019-11-26",
            "2021-08-31",
            "US12559867B2",
            EXPECTED_US12559867B2_HOLD_STATUS,
            "US12049645B2",
            "Claim 13",
            "EP4194548B1",
            EXPECTED_EP4194548B1_HOLD_STATUS,
            "EP4691479A3",
            "EP3472303B1",
            "US10633635B2",
            "US20240417693A1",
            "US11952591B2",
            "UCN0646",
            "UNC0646",
            "US8012500B2",
            "US8444630B2",
            "US9540630B2",
            EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
            EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
            "(0, 0)",
            "(0.07, 0.07)",
            "3.0000877",
            "2.9995214",
            "8.07",
            "42.75",
            "8.17",
            "67.37",
            "descent-plus-post-landing",
            "54.89",
            "56.30",
            "61.71",
            EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
            EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
            EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
            EXPECTED_WS6_GROUND_STATUS,
            EXPECTED_WS6_PO2_EXTREMA_PRECISION,
            EXPECTED_HARVARD_GSIS_CLASSIFICATION,
            "2034-10-14",
            "14.43710",
            "13.14615",
            "4.0426",
            "685.5018",
            "689.5444",
            "163.531",
            "160.437",
            "162.166",
            "224.09",
            "228.91",
            "P_atm(t) = P_start +",
            "v1.7.8",
            "v1.14.0",
            "v1.16.0",
            "v2.14.0",
            "27/27",
            "WS7-T27",
            "28/28",
            "WAVE-T28",
            EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
            EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
            EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
            "US5705583A",
            "0.00 mol%",
            "pMPC",
            "[0.5, 260.0]",
            "260.0 mmHg",
        ):
            require(req_tok in txt, f"{label}_MISSING_GOVERNANCE_TOKEN:{req_tok!r}")
        if label == "IIP-0073":
            require(
                "method_route_avoidance_establishes_product_claim_13_non_coverage" in txt,
                "IIP-0073_MISSING_CNRS_CLAIM13_METHOD_ROUTE_FLAG",
            )
            require(
                "Google Patents publication screening" in txt,
                "IIP-0073_MISSING_GOOGLE_PATENTS_PUBLICATION_SCREENING_LABEL",
            )
        require(
            re.search(r"15`?\s+discrete", txt, re.I) is not None,
            f"{label}_MISSING_15_DISCRETE_LINEAR_GROUND_SCHEDULES",
        )
        txt_low = txt.lower()
        require(
            ("non-physiological" in txt_low or "not a physiological" in txt_low)
            and ("> 800 m" in txt_low or "gt_800m" in txt_low),
            f"{label}_MISSING_TAU_N2_NON_PHYSIOLOGICAL_OR_GT_800M_HOLD_SCOPE",
        )
        require(
            "crosslinking" in txt_low and "extrapol" in txt_low,
            f"{label}_MISSING_US5705583A_CROSSLINKING_OR_260MMHG_EXTRAPOLATION_SCOPE",
        )
        require(
            "separately charted" in txt_low and "distinct" in txt_low,
            f"{label}_MISSING_BETA_O2_SEPARATELY_CHARTED_DISTINCT_PRIORITY_SCOPE",
        )
        require(
            "reference lateral origin" in txt_low
            and "equivalence" in txt_low
            and "counsel" in txt_low,
            f"{label}_MISSING_REFERENCE_ORIGIN_OR_UCN0646_EQUIVALENCE_COUNSEL_SCOPE",
        )

    # 2. IIP-0074 & DEC-156 v1.14.0 hardening (UCSC LiftOver :110/:679 unverified, Gate 5 1e-18 tolerance vs <=1e-8 cutoff, :4497/:4507 hold, standalone vs composite unregistered-ID hold, <= 2.0% cross-activation, US 11,788,101 B2 anticipated_expiration)
    iip74_targets: list[tuple[str, str]] = [("DEC-156", dec156_body)]
    if iip74_text is not None:
        iip74_targets.insert(0, ("IIP-0074", iip74_text))
    unsupported_3ert_eq_re = re.compile(
        r"(?<!rather than )exact(?:ly)?\s+(?:match(?:es|ing)?|equal(?:s|ity)?)\s+(?:to\s+)?(?:all\s+three\s+)?(?:crystal\s+)?3ERT",
        re.I,
    )
    for label, txt in iip74_targets:
        require(
            ENSEMBL_REST_RE.search(txt) is None,
            f"{label}_ENSEMBL_REST_LIFTOVER_ATTRIBUTION_FORBIDDEN",
        )
        require(
            "total_cells_n" not in txt,
            f"{label}_NON_NATIVE_TOTAL_CELLS_N_FORBIDDEN",
        )
        require(
            ZERO_CROSS_ACTIVATION_RE.search(txt) is None,
            f"{label}_ZERO_CROSS_ACTIVATION_OVERCLAIM_FORBIDDEN",
        )
        require(
            US11788101_ADJUSTED_QUALIFIER_RE.search(txt) is None,
            f"{label}_US11788101B2_ADJUSTED_EXPIRATION_QUALIFIER_FORBIDDEN",
        )
        require(
            oq012_in_de_paren_re.search(txt) is None
            and oq012_restricted_de_re.search(txt) is None,
            f"{label}_OQ012_REGROWTH_RESTRICTED_TO_DECISION_ELIGIBLE_FORBIDDEN",
        )
        for m75 in re.finditer(r"75`?[- ]digit", txt, re.I):
            win75 = txt[max(0, m75.start() - 120) : min(len(txt), m75.end() + 120)].lower()
            require(
                ("1e-8" in win75 or "n_eff" in win75 or "oq012" in win75)
                and not any(bad_tok in win75 for bad_tok in ("g48-07", "u_esc", "pre_ap1903")),
                f"{label}_WRONG_75_DIGIT_PRECISION_ON_G48_07_FORBIDDEN",
            )
        for req_tok in (
            EXPECTED_GATE5_MISSING_DENOM_HOLD,
            ":4497",
            ":4507",
            EXPECTED_GATE0V_STANDALONE_UNREG_HOLD,
            EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD,
            ":6085",
            ":6200",
            ":3738",
            "<= 2.0%",
            "anticipated_expiration",
            "2037-03-29",
            "verify_iip0043_wholegraft_gate0v_and_calibration.py:5608",
            "pre_ap1903_lineage_input_cells_n",
            ":7735",
            ":7942",
            ":15852",
            "0.9820",
            "0.9862",
            "0.4617",
            "0.6789",
            "CVB4",
            "HCMV",
            "48/48",
            "rather than exact numerical equality",
            EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
            "INAPPLICABLE_SILENT_STATE_DENOMINATOR",
            EXPECTED_G48_07_INDIRECT_DENOM_HOLD,
            "oq012_clonogenic_regrowth_pass",
            ":4464",
            ":4576",
            ":5367",
            "evaluate_gate0v_composite_release.py",
            "wetlab_contract.py",
            ":373",
            ":387",
            ":7693",
            ":7717",
            ":7800",
            "Fixture 103",
            "Fixture 104",
            "UCSC LiftOver",
            ":110",
            ":679",
            "1e-18",
            ":4560",
            ":4583",
            ":4595",
            ":4586",
            "v1.14.0",
            "v1.16.0",
            "v2.14.0",
            "27/27",
            "WS7-T27",
            "28/28",
            "WAVE-T28",
            "G48-02",
            "CDK1_300",
            "EXEMPT",
            "Ki67+",
            "G48-03",
            "H0_eq",
            "H0_DE",
            "supplemental_hpsc_pre_diff_bank_qc",
            "HOLD_UNRECOGNIZED_LINEAGE_KEY_GATE0V_KILL_*",
            "G48-08",
            "GATE-34",
            "gate5_panlineage_clonogenic_record",
            "tested_cells_n",
            "clonogenic_fraction_f",
            "spike_in_detection_efficiency_eta",
            "effective_clonogenic_trials_n_eff",
            "299,573,228",
        ):
            require(req_tok in txt, f"{label}_MISSING_GOVERNANCE_TOKEN:{req_tok!r}")
        txt_low = txt.lower()
        txt_norm = txt.replace("`", "").replace("*", "")
        require(
            re.search(r"unenumerated\s+extra\s+lineage[^\n]{0,600}FAIL_HARD_STOP", txt_norm, re.I) is not None,
            f"{label}_MISSING_G48_07_EXTRA_LINEAGE_FAIL_HARD_STOP_PRECEDENCE",
        )
        require(
            re.search(r"60`?-?(?:/`?80`?-?)?digit", txt, re.I) is not None
            and re.search(r"80`?-?digit", txt, re.I) is not None,
            f"{label}_MISSING_G48_07_60_80_DIGIT_NATIVE_PRECISION",
        )
        require(
            "monomer" in txt_low and "homodimer" in txt_low,
            f"{label}_MISSING_MONOMER_VS_HOMODIMER_IPTM_SEPARATION",
        )
        require(
            "total-input" in txt_low
            and ("infected population at risk" in txt_low or "infected-population-at-risk" in txt_low)
            and "decision-eligible" in txt_low,
            f"{label}_MISSING_G48_07_TWO_DENOMINATORS_OR_G48_08_DECISION_ELIGIBLE",
        )
        require(
            "independent" in txt_low
            and "unconditionally" in txt_low
            and "statistical power" in txt_low
            and "composite whole-product release authority" in txt_low,
            f"{label}_MISSING_UNCONDITIONAL_OQ012_OR_COMPOSITE_RELEASE_AUTHORITY_SCOPE",
        )
        require(
            "no infection-conditional denominator" in txt_low
            and "10" in txt
            and "15" in txt,
            f"{label}_MISSING_G48_07_10_INFECTED_VS_15_UNINFECTED_SCOPE",
        )
        require(
            "state-matched" in txt_low
            and "cross-state" in txt_low
            and "mutually exclusive" in txt_low
            and "outside the native 5-lineage" in txt_low
            and "unverified" in txt_low
            and "tolerance" in txt_low
            and "independently recomputed" in txt_low,
            f"{label}_MISSING_G48_02_03_07_LIFTOVER_OR_1E18_TOLERANCE_CLAUSES",
        )
        require(
            unsupported_3ert_eq_re.search(txt) is None,
            f"{label}_UNSUPPORTED_3ERT_EXACT_DISTANCE_EQUALITY_PROSE_FORBIDDEN",
        )

    # 3. IIP-0075 & DEC-157 v1.13.0 hardening (proposed Stage-0 ZFN protocol, GATE-46 baseline CRISPR term projection, G49-03 locks)
    iip75_targets: list[tuple[str, str]] = [("DEC-157", dec157_body)]
    if iip75_text is not None:
        iip75_targets.insert(0, ("IIP-0075", iip75_text))
    for label, txt in iip75_targets:
        require(
            ZFN_VALIDATED_RE.search(txt) is None,
            f"{label}_PREMATURE_ZFN_VALIDATED_CLAIM_FORBIDDEN",
        )
        require(
            REMAIN_IN_FORCE_2033_RE.search(txt) is None,
            f"{label}_UNQUALIFIED_REMAIN_IN_FORCE_2033_FORBIDDEN",
        )
        require(
            ALL_PENDING_CLAIMS_RE.search(txt) is None,
            f"{label}_ALL_PENDING_CLAIMS_OVERCLAIM_FORBIDDEN",
        )
        require(
            pub_20_a1_claims_re.search(txt) is None,
            f"{label}_20_PUBLISHED_A1_CLAIMS_OVERCLAIM_FORBIDDEN",
        )
        require(
            pending_27_claims_re.search(txt) is None,
            f"{label}_PENDING_ACROSS_27_CLAIMS_OVERCLAIM_FORBIDDEN",
        )
        require(
            zfdesign_nyu_conflate_re.search(txt) is None,
            f"{label}_ZFDESIGN_WO2023_US2025_NYU_CONFLATION_FORBIDDEN",
        )
        require(
            only_if_both_marginal_re.search(txt) is None
            and req_each_marginal_95_re.search(txt) is None,
            f"{label}_INVALID_NECESSARY_95_MARGINAL_BONFERRONI_CLAIM_FORBIDDEN",
        )
        for req_tok in (
            EXPECTED_G49_03_STAGE0_HOLD_STATUS,
            EXPECTED_G49_03_SNV_HOLD_STATUS,
            "GATE-46",
            "Broad",
            "MilliporeSigma",
            "US 10,731,181 B2",
            "EP3138910",
            "CVC",
            "Oct 15, 2033",
            "Dec 5, 2033",
            "US10975393B2",
            "US11827900B2",
            "2037-11-13",
            "2037-08-24",
            "WO2018039448A1",
            "US20240092844A1",
            "WO2023097406A1",
            "US20250191685A1",
            "University of Toronto",
            "New York University",
            "27",
            "Claim 1 ONLY",
            "2024-03-21",
            "2026-05-15",
            "2026-06-18",
            "2026-06-24",
            "1\u201320",
            "2\u201320",
            "190%",
            "94%",
            "97%",
            "91%",
            "93.3488%",
            "UCB_95",
            "LCB_95",
            "COMPLETELY WITHDRAWN",
            "Tier 1 FAIL",
            "Tier 2 PASS",
            "STRICTLY HELD",
            "Tier 3 HOLD",
            "Miettinen\u2013Nurminen",
            "Newcombe\u2013Wilson",
            "-0.01017715%",
            "-0.00705217%",
            "-0.13306089%",
            "-0.13876768%",
            "Clopper",
            "v1.14.0",
            "v2.14.0",
            "27/27",
            "WS7-T27",
        ):
            require(req_tok in txt, f"{label}_MISSING_G49_03_OR_FTO_TOKEN:{req_tok!r}")
        ep313_hits = list(re.finditer(r"EP3138910", txt))
        require(len(ep313_hits) >= 1, f"{label}_MISSING_EP3138910_DISCLOSURE")
        require(
            re.search(r"EP3138910[^\n]{0,120}unverified", txt, re.I) is not None,
            f"{label}_EP3138910_MISSING_EXPLICIT_UNVERIFIED_QUALIFIER",
        )
        for m_ep in ep313_hits:
            ln_start = txt.rfind("\n", 0, m_ep.start()) + 1
            ln_end = txt.find("\n", m_ep.end())
            if ln_end < 0:
                ln_end = len(txt)
            ep_win = txt[max(ln_start, m_ep.start() - 100) : min(ln_end, m_ep.end() + 140)].lower()
            require(
                any(q in ep_win for q in ("unverified", "lack direct entries", "lacking direct entries", "no direct entries", "absence of direct entries", "absent from the frozen")),
                f"{label}_UNQUALIFIED_EP3138910_CITATION:{ep_win!r}",
            )
        if label == "IIP-0075":
            require(
                "Miettinen\u2013Nurminen Nominal 95% LCB_95(\u0394)" in txt
                and "Miettinen\u2013Nurminen Nominal 95% UCB_95(\u0394)" in txt,
                "IIP-0075_MISSING_MIETTINEN_NURMINEN_TABLE_COLUMN_LABELS",
            )
            require(
                "FTO-08" in txt and "v1.16.0" in txt and "28/28" in txt and "WAVE-T28" in txt,
                "IIP-0075_MISSING_FTO08_OR_WAVE_V1P16_TOKEN",
            )
        txt_low = txt.lower()
        require(
            "proposed stage-0" in txt_low
            and "baseline projection" in txt_low
            and "nomination" in txt_low,
            f"{label}_MISSING_PROPOSED_STAGE0_ZFN_PROTOCOL_OR_GATE46_BASELINE_PROJECTION",
        )
        require(
            "no verbatim" in txt_low
            and "no amended" in txt_low
            and "provisional" in txt_low
            and "register" in txt_low
            and "marginal" in txt_low
            and "union-bound" in txt_low
            and "sufficient condition" in txt_low
            and "two-arm risk-difference" in txt_low
            and "single-arm" in txt_low
            and "declared a1" in txt_low
            and "university of toronto alone" in txt_low.replace("*", ""),
            f"{label}_MISSING_WO2018_US2024_US2025_MARGINAL_OR_RISK_DIFF_SCOPE",
        )
        require(
            "nominal 95%" in txt_low
            and "planned stage-0" in txt_low
            and "concordant" in txt_low
            and "cross-check" in txt_low,
            f"{label}_MISSING_MIETTINEN_OR_NEWCOMBE_PLANNED_CROSSCHECK_ATTRIBUTION",
        )
        require(
            "illustrative" in txt_low and "diagnostic" in txt_low,
            f"{label}_MISSING_ILLUSTRATIVE_DIAGNOSTIC_LABELS",
        )
        require(
            "HELD_PENDING_QUANTITATIVE_RECOVERY_BIAS_AND_UNCERTAINTY_QUALIFICATION" not in txt,
            f"{label}_STALE_G49_03_HOLD_TOKEN_FORBIDDEN",
        )

    # 4. IIP-0076 & DEC-158 v1.14.0 cross-IIP propagation & WS7 v2.14.0 / Wave v1.16.0 sync
    for label, txt in (("IIP-0076", iip76_text), ("DEC-158", dec158_body)):
        _audit_no_unconstrained_monotonic_ground_wording(txt, label)
        require(
            oq012_in_de_paren_re.search(txt) is None
            and oq012_restricted_de_re.search(txt) is None,
            f"{label}_OQ012_REGROWTH_RESTRICTED_TO_DECISION_ELIGIBLE_FORBIDDEN",
        )
        for req_tok in (
            "+2.5",
            "0.952",
            "0.945",
            "0.935",
            "c4_u_nonO2",
            "c4_u_base",
            "-0.015",
            "v2.14.0",
            "27/27",
            "WS7-T27",
            "v1.16.0",
            "v1.7.8",
            "v1.14.0",
            EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
            "gate28a_ae_downside_dependence_disclosed_and_labeled",
            "ws6_v177_slab_thickness_and_tau_n2_verified",
            "ws6_v178_submicron_swelled_probe_verified",
            "single_round_unrounded_deltas_and_strassen_verified",
            "0.9801",
            "80.05",
            "2.9988593",
            "2.9994522",
            "UCSC LiftOver",
            "1e-18",
            "Strassen",
            "62.901640",
            "63.336543",
            "0.434903",
            "64.610671",
            "65.024168",
            "0.413497",
            "66.241958",
            "66.717642",
            "0.475684",
            "67.763200",
            "68.219830",
            "0.456630",
            "63.538205",
            "63.985843",
            "0.447638",
            "65.129813",
            "65.557516",
            "0.427703",
            "E6_AE_Downside_5Arm_ATG",
            ":8948",
            "89.549395",
            "90.475645",
            "73.950605",
            "73.024355",
            "0.926250",
            EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
            "3.0236596",
            "3.1233891",
            "n2_equilibration_tau_assumption_min",
            "14.5124",
            "4.38",
            "EP3474911B1",
            "formula (VI)",
            "aryl-amino",
            ":4357",
            ":4448",
            EXPECTED_GATE5_MISSING_DENOM_HOLD,
            ":4497",
            ":4507",
            EXPECTED_GATE0V_STANDALONE_UNREG_HOLD,
            EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD,
            ":6085",
            ":6200",
            ":3738",
            "<= 2.0%",
            "anticipated_expiration",
            "2037-03-29",
            "PMAIP1_KD",
            "CRISPRi",
            "oq012_clonogenic_regrowth_pass",
            ":4464",
            ":4576",
            ":5367",
            "evaluate_gate0v_composite_release.py",
            "wetlab_contract.py",
            "UCN0646",
            "UNC0646",
            EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
            "3.0000877",
            "2.9995214",
            "descent-plus-post-landing",
            "US12049645B2",
            "Claim 13",
            "EP4194548B1",
            EXPECTED_EP4194548B1_HOLD_STATUS,
            EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
            "54.89",
            "56.30",
            "61.71",
            ":7735",
            ":7942",
            ":15852",
            EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
            EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
            EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
            EXPECTED_WS6_GROUND_STATUS,
            EXPECTED_WS6_PO2_EXTREMA_PRECISION,
            EXPECTED_HARVARD_GSIS_CLASSIFICATION,
            "US12559867B2",
            EXPECTED_US12559867B2_HOLD_STATUS,
            EXPECTED_G48_07_INDIRECT_DENOM_HOLD,
            "Fixture 103",
            "Fixture 104",
            "2034-10-14",
            "14.43710",
            "13.14615",
            "4.0426",
            "685.5018",
            "689.5444",
            "163.531",
            "160.437",
            "162.166",
            "224.09",
            "228.91",
            "P_atm(t) = P_start +",
            "NKCALM",
            "JP7900832B2",
            EXPECTED_JP7900832B2_HOLD_STATUS,
            EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
            EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
            EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        ):
            require(req_tok in txt, f"{label}_MISSING_GOVERNANCE_TOKEN:{req_tok!r}")
        if label == "IIP-0076":
            require("28/28" in txt and "WAVE-T28" in txt, "IIP-0076_MISSING_WAVE_T28_28_OF_28")
            require(
                "[65.40, 71.82]" in txt
                and txt.count("Dinic Strassen coupling footnote") >= 3
                and "d123" in txt
                and "d4_mod" in txt,
                "IIP-0076_MISSING_SINGLE_ROUND_STRASSEN_65P40_OR_DINIC_FOOTNOTES",
            )
            for az_tok in ("72.476847", "73.223551", "44.858390", "44.795510", "45.295012", "45.219651", "0.062880", "0.075361"):
                require(az_tok in txt, f"IIP-0076_MISSING_ARMZ_COUPLING_OVERLAP_TOKEN:{az_tok!r}")
        if label == "DEC-158":
            require("private_upstream_foldin" in txt, "DEC-158_MISSING_PRIVATE_UPSTREAM_FOLDIN_STEP4A")
        txt_low = txt.lower()
        require(
            "knockdown" in txt_low and "not a genetic knockout" in txt_low,
            f"{label}_MISSING_PMAIP1_KD_KNOCKDOWN_NOT_KNOCKOUT_SCOPE",
        )
        require(
            "total-input" in txt_low
            and ("infected population at risk" in txt_low or "infected-population-at-risk" in txt_low)
            and "decision-eligible" in txt_low
            and "independently of statistical power" in txt_low,
            f"{label}_MISSING_MIRRORED_G48_07_08_OR_INDEPENDENT_REGROWTH_SCOPE",
        )
        require(
            "inferred" in txt_low
            and "structural" in txt_low
            and "md skipped" in txt_low
            and "no cellular" in txt_low,
            f"{label}_MISSING_NKCALM_STRUCTURAL_INFERENCE_SCOPE",
        )
        require(
            "operative japanese grant" in txt_low and "fcr" in txt_low,
            f"{label}_MISSING_JP7900832B2_PROJECT_HOLD_AND_OPERATIVE_GRANT_SCOPE",
        )

    # 4b. GY-041, WEBSITE_TRACK2_V2_DELTA_SPEC.md, & Brief v1.14.0 propagation
    if gy041_text is not None:
        _audit_no_unconstrained_monotonic_ground_wording(gy041_text, "GRAVEYARD_ENTRY_GY041.json")
        require(
            oq012_in_de_paren_re.search(gy041_text) is None
            and oq012_restricted_de_re.search(gy041_text) is None,
            "GY041_OQ012_REGROWTH_RESTRICTED_TO_DECISION_ELIGIBLE_FORBIDDEN",
        )
        gy_low = gy041_text.lower()
        for req_tok in (
            "v2.14.0",
            "27/27",
            "WS7-T27",
            "v1.7.8",
            EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
            "gate28a_ae_downside_dependence_disclosed_and_labeled",
            "ws6_v177_slab_thickness_and_tau_n2_verified",
            "ws6_v178_submicron_swelled_probe_verified",
            "single_round_unrounded_deltas_and_strassen_verified",
            "0.9801",
            "80.05",
            "2.9988593",
            "2.9994522",
            "UCSC LiftOver",
            "1e-18",
            "62.901640",
            "63.336543",
            "0.434903",
            "63.538205",
            "63.985843",
            "0.447638",
            "65.129813",
            "65.557516",
            "0.427703",
            "E6_AE_Downside_5Arm_ATG",
            ":8948",
            "89.549395",
            "90.475645",
            EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
            "3.0236596",
            "3.1233891",
            "n2_equilibration_tau_assumption_min",
            "14.5124",
            "4.38",
            "EP3474911B1",
            "formula (VI)",
            "aryl-amino",
            ":4357",
            ":4448",
            EXPECTED_GATE5_MISSING_DENOM_HOLD,
            ":4497",
            ":4507",
            EXPECTED_GATE0V_STANDALONE_UNREG_HOLD,
            EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD,
            ":6085",
            ":6200",
            ":3738",
            "<= 2.0%",
            "anticipated_expiration",
            "2037-03-29",
            "PMAIP1_KD",
            "CRISPRi",
            "oq012_clonogenic_regrowth_pass",
            ":4464",
            ":4576",
            ":5367",
            "evaluate_gate0v_composite_release.py",
            "wetlab_contract.py",
            "UCN0646",
            "UNC0646",
            EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
            EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
            "3.0000877",
            "2.9995214",
            "US12049645B2",
            "EP4194548B1",
            EXPECTED_EP4194548B1_HOLD_STATUS,
            EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
            "54.89",
            "56.30",
            "61.71",
            EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
            EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
            EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
            EXPECTED_WS6_GROUND_STATUS,
            EXPECTED_WS6_PO2_EXTREMA_PRECISION,
            "US12559867B2",
            EXPECTED_US12559867B2_HOLD_STATUS,
            EXPECTED_G48_07_INDIRECT_DENOM_HOLD,
            "Fixture 103",
            "Fixture 104",
            "14.43710",
            "13.14615",
            "4.0426",
            "685.5018",
            "689.5444",
            "163.531",
            "160.437",
            "162.166",
            "224.09",
            "228.91",
            "P_atm(t) = P_start +",
            EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
            "NKCALM",
            "JP7900832B2",
            EXPECTED_JP7900832B2_HOLD_STATUS,
        ):
            require(req_tok in gy041_text, f"GY041_MISSING_GOVERNANCE_TOKEN:{req_tok!r}")
        require(
            "knockdown" in gy_low
            and "not a genetic knockout" in gy_low
            and "inferred" in gy_low
            and "md skipped" in gy_low
            and "no cellular" in gy_low
            and "operative japanese grant" in gy_low
            and "total-input" in gy_low
            and ("infected population at risk" in gy_low or "infected-population-at-risk" in gy_low)
            and "decision-eligible" in gy_low
            and "independently of statistical power" in gy_low,
            "GY041_MISSING_PMAIP1_KD_NKCALM_JP7900832B2_OR_INDEPENDENT_REGROWTH_SCOPE",
        )
    if website_spec_text is not None:
        _audit_two_sentence_trial_vs_graft_model_separation(website_spec_text)
        _audit_website_spec_step4a_before_step4b(website_spec_text)
        for req_tok in (
            "v1.7.8",
            "v1.14.0",
            "v1.16.0",
            "v2.14.0",
            "27/27",
            "WS7-T27",
            "0.9801",
            "80.05",
            "2.9988593",
            "2.9994522",
            "Step 4A",
            "Step 4B",
            "private_upstream_foldin",
            EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
            "62.901640",
            "63.336543",
            "0.434903",
            "63.538205",
            "63.985843",
            "0.447638",
            "65.129813",
            "65.557516",
            "0.427703",
            "E6_AE_Downside_5Arm_ATG",
            ":8948",
            "89.549395",
            "90.475645",
            "73.950605",
            "73.024355",
            EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
            "3.0236596",
            "3.1233891",
            "n2_equilibration_tau_assumption_min",
            "14.5124",
            "4.38",
            "EP3474911B1",
            "formula (VI)",
            "aryl-amino",
            ":4357",
            ":4448",
            "PMAIP1_KD",
            "CRISPRi",
            EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
            EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
            "3.0000877",
            "2.9995214",
            "UCN0646",
            "UNC0646",
        ):
            require(req_tok in website_spec_text, f"WEBSITE_SPEC_MISSING_GOVERNANCE_TOKEN:{req_tok!r}")
    if brief_text is not None:
        _audit_no_unconstrained_monotonic_ground_wording(brief_text, "MORNING_EXECUTIVE_BRIEF.md")
        require(
            oq012_in_de_paren_re.search(brief_text) is None
            and oq012_restricted_de_re.search(brief_text) is None,
            "BRIEF_OQ012_REGROWTH_RESTRICTED_TO_DECISION_ELIGIBLE_FORBIDDEN",
        )
        br_low = brief_text.lower()
        for req_tok in (
            "v1.16.0",
            "28/28",
            "WAVE-T28",
            "v2.14.0",
            "27/27",
            "WS7-T27",
            "v1.7.8",
            "v1.14.0",
            "ws6_v178_submicron_swelled_probe_verified",
            "single_round_unrounded_deltas_and_strassen_verified",
            "80.05",
            "2.9988593",
            "2.9994522",
            "UCSC LiftOver",
            "1e-18",
            "EP3138910",
            "0.9801",
            "[65.40, 71.82]",
            "private_upstream_foldin",
            EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
            "62.901640",
            "63.336543",
            "0.434903",
            "63.538205",
            "63.985843",
            "0.447638",
            "65.129813",
            "65.557516",
            "0.427703",
            "E6_AE_Downside_5Arm_ATG",
            ":8948",
            "72.476847",
            "73.223551",
            "44.858390",
            "44.795510",
            "0.062880",
            "0.075361",
            "89.549395",
            "90.475645",
            "73.950605",
            "73.024355",
            "0.926250",
            EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
            "2.9976758",
            "2.9982681",
            "3.0236596",
            "3.0232520",
            "3.1233891",
            "3.1228950",
            "n2_equilibration_tau_assumption_min",
            "14.5124",
            "4.38",
            "EP3474911B1",
            "formula (VI)",
            "aryl-amino",
            ":4357",
            ":4448",
            "method_route_avoidance_establishes_product_claim_13_non_coverage",
            EXPECTED_GATE5_MISSING_DENOM_HOLD,
            ":4497",
            ":4507",
            EXPECTED_GATE0V_STANDALONE_UNREG_HOLD,
            EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD,
            ":6085",
            ":6200",
            ":3738",
            "<= 2.0%",
            "anticipated_expiration",
            "2037-03-29",
            "PMAIP1_KD",
            "CRISPRi",
            "oq012_clonogenic_regrowth_pass",
            ":4464",
            ":4576",
            ":5367",
            "evaluate_gate0v_composite_release.py",
            "wetlab_contract.py",
            "UCN0646",
            "UNC0646",
            EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
            EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
            "3.0000877",
            "2.9995214",
            "descent-plus-post-landing",
            "2037-11-13",
            "2037-08-24",
            "University of Toronto",
            "New York University",
            "US20250191685A1",
            "US12049645B2",
            "Claim 13",
            "EP4194548B1",
            EXPECTED_EP4194548B1_HOLD_STATUS,
            EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
            "54.89",
            "56.30",
            "61.71",
            "pre_ap1903_lineage_input_cells_n",
            ":7735",
            ":7942",
            ":15852",
            EXPECTED_US20240092844A1_R11_HOLD_STATUS,
            "190%",
            EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
            EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
            EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
            EXPECTED_WS6_GROUND_STATUS,
            EXPECTED_WS6_PO2_EXTREMA_PRECISION,
            EXPECTED_HARVARD_GSIS_CLASSIFICATION,
            "US12559867B2",
            EXPECTED_US12559867B2_HOLD_STATUS,
            EXPECTED_G48_07_INDIRECT_DENOM_HOLD,
            "Fixture 103",
            "Fixture 104",
            "WO2018039448A1",
            "US20240092844A1",
            "93.3488%",
            "2034-10-14",
            "14.43710",
            "13.14615",
            "4.0426",
            "685.5018",
            "689.5444",
            "163.531",
            "160.437",
            "162.166",
            "224.09",
            "228.91",
            "P_atm(t) = P_start +",
            "Miettinen\u2013Nurminen",
            "Newcombe\u2013Wilson",
            "-0.01017715%",
            "-0.00705217%",
            "-0.13306089%",
            "-0.13876768%",
            EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
            "NKCALM",
            "JP7900832B2",
            EXPECTED_JP7900832B2_HOLD_STATUS,
        ):
            require(req_tok in brief_text, f"BRIEF_MISSING_GOVERNANCE_TOKEN:{req_tok!r}")
        require(
            "knockdown" in br_low
            and "not a genetic knockout" in br_low
            and "inferred" in br_low
            and "md skipped" in br_low
            and "no cellular" in br_low
            and "operative japanese grant" in br_low
            and "total-input" in br_low
            and ("infected population at risk" in br_low or "infected-population-at-risk" in br_low)
            and "decision-eligible" in br_low
            and "independently of statistical power" in br_low
            and "two-arm risk-difference" in br_low
            and "single-arm" in br_low,
            "BRIEF_MISSING_GOVERNANCE_SCOPE_CLAUSES",
        )

    # 4c. Cross-IIP P1 Regression Guard (`G48-07` universal 25-combination adverse FAIL_HARD_STOP)
    g48_07_guard_docs: dict[str, str] = {
        "IIP-0076": iip76_text,
        "DEC-158": dec158_body,
        "DEC-156": dec156_body,
    }
    if iip74_text is not None:
        g48_07_guard_docs["IIP-0074"] = iip74_text
    if brief_text is not None:
        g48_07_guard_docs["MORNING_EXECUTIVE_BRIEF.md"] = brief_text
    if gy041_text is not None:
        g48_07_guard_docs["GRAVEYARD_ENTRY_GY041.json"] = gy041_text
    audit_g48_07_universal_adverse_hard_stop_guard(g48_07_guard_docs)

    # 5. WS7_PORTFOLIO_VERIFIER_REPORT.md v2.14.0 propagation check
    if ws7_report_text is not None:
        for req_tok in (
            "v2.14.0",
            "27/27",
            "WS7-T27",
            "v1.7.8",
            "80.05",
            "2.9988593",
            "2.9994522",
            EXPECTED_WS6_SUBMICRON_PROBE_VERDICT,
            "ws6_v178_submicron_swelled_probe_verified",
            "single_round_unrounded_deltas_and_strassen_verified",
            "0.9801",
            "[65.40, 71.82]",
            "Dinic Strassen Coupling Scope Footnote",
            "d123",
            "d4_mod",
            EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
            "gate28a_shared_gate_dependence_disclosed",
            "gate28a_ae_downside_dependence_disclosed_and_labeled",
            "ws6_v177_slab_thickness_and_tau_n2_verified",
            "h4_builders_reject_boolean_probabilities",
            "ws6_provenance_value_and_alias_consistency_verified",
            "governed_post_g48_route_declaration_required",
            "earned_policy_mode_coupled_entry_point_verified",
            "INVALID_PROBABILITY_SCALAR",
            "WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH",
            "WS6_CONFLICTING_SOURCE_FIELD_ALIAS",
            "EARNED_POLICY_MODE_C3_LOCK_VIOLATION",
            "62.901640",
            "63.336543",
            "63.538205",
            "63.985843",
            "0.447638",
            "65.129813",
            "65.557516",
            "0.427703",
            "E6_AE_Downside_5Arm_ATG",
            "89.549395",
            "90.475645",
            EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
            "2.9976758",
            "2.9982681",
            "3.0236596",
            "3.1233891",
            "n2_equilibration_tau_assumption_min",
            "14.5124",
            "4.38",
            "3.0000877",
            "2.9995214",
            EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
            EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
            "54.89",
            "56.3",
            "61.71",
            "stage_specific_pre_gate_route_declaration_consistent",
            "ws6_named_scenario_parameter_binding_and_source_ids_verified",
            "WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH",
            "WS6_NONEXISTENT_SOURCE_SCENARIO_ID",
            "LOCALLY_DERIVED_SENSITIVITY_FROM_WS7_AE_PARAMETERS",
            "WS6_INCOMPLETE_SOURCE_SCENARIO_SET",
            "WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW",
            "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE",
            "INVALID_PROBABILITY_WEIGHT_VECTOR",
            "DUPLICATE_ROUTE_IDENTIFIER",
            "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH",
            "MISSING_ARM_DECLARED_CONSTRUCTS",
            "KNOWN_NON_OCCUPANCY_ARM_KEYS",
            "32",
            "[0.5, 260.0]",
            "4.0426",
            "685.5018",
            "163.531",
            "160.437",
            "162.166",
            "224.09",
            "228.91",
            EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
            EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
            EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
            EXPECTED_WS6_GROUND_STATUS,
            EXPECTED_WS6_PO2_EXTREMA_PRECISION,
            EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
            EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
            EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        ):
            require(
                req_tok in ws7_report_text,
                f"WS7_REPORT_MISSING_PROPAGATION_TOKEN:{req_tok!r}",
            )

    # 5b. Staging-only WS4_TIER3_CONSENSUS_REPORT.md supersession notice check (None in installed public mode)
    if ws4_t3_report_text is not None:
        sup_block = ws4_t3_report_text.split("# WS4 Tier-3", 1)[0]
        for req_tok in (
            "SUPERSESSION NOTICE",
            "IIP-0075",
            "v1.8.0",
            EXPECTED_G49_03_STAGE0_HOLD_STATUS,
            EXPECTED_G49_03_SNV_HOLD_STATUS,
        ):
            require(
                req_tok in sup_block,
                f"WS4_T3_REPORT_SUPERSESSION_MISSING_TOKEN:{req_tok!r}",
            )
        require(
            "v1.7.0" not in sup_block,
            "WS4_T3_REPORT_SUPERSESSION_STALE_V1P7_0_FORBIDDEN",
        )

    # 6. Cross-wave stale version, stale extrema/regressions, mixed sign, overclaims, >= 48.05 mL, premature counsel phrase, & forbidden decimal prohibition
    global_ban_docs: dict[str, str] = {
        "IIP-0073": iip73_text,
        "IIP-0076": iip76_text,
        "DEC_155_156_ENTRIES.md": dec155_156_text,
        "DEC_157_158_ENTRIES.md": dec157_158_text,
    }
    if iip74_text is not None:
        global_ban_docs["IIP-0074"] = iip74_text
    if iip75_text is not None:
        global_ban_docs["IIP-0075"] = iip75_text
    if website_spec_text is not None:
        global_ban_docs["WEBSITE_TRACK2_V2_DELTA_SPEC.md"] = website_spec_text
    if ws7_report_text is not None:
        global_ban_docs["WS7_PORTFOLIO_VERIFIER_REPORT.md"] = ws7_report_text
    if gy041_text is not None:
        global_ban_docs["GRAVEYARD_ENTRY_GY041.json"] = gy041_text
    if brief_text is not None:
        global_ban_docs["MORNING_EXECUTIVE_BRIEF.md"] = brief_text

    forbidden_zero_0001 = "0." + "0001"
    for doc_lbl, txt in sorted(global_ban_docs.items()):
        _audit_no_unconstrained_monotonic_ground_wording(txt, doc_lbl)
        require(
            ZERO_CROSS_ACTIVATION_RE.search(txt) is None,
            f"GLOBAL_ZERO_CROSS_ACTIVATION_OVERCLAIM_DETECTED:{doc_lbl}",
        )
        require(
            US11788101_ADJUSTED_QUALIFIER_RE.search(txt) is None,
            f"GLOBAL_US11788101B2_ADJUSTED_EXPIRATION_DETECTED:{doc_lbl}",
        )
        require(
            ZFN_VALIDATED_RE.search(txt) is None,
            f"GLOBAL_PREMATURE_ZFN_VALIDATED_DETECTED:{doc_lbl}",
        )
        require(
            REMAIN_IN_FORCE_2033_RE.search(txt) is None,
            f"GLOBAL_UNQUALIFIED_REMAIN_IN_FORCE_2033_DETECTED:{doc_lbl}",
        )
        require(
            PRIMARY_REGISTER_RE.search(txt) is None,
            f"GLOBAL_PRIMARY_REGISTER_OVERCLAIM_DETECTED:{doc_lbl}",
        )
        require(
            ENSEMBL_REST_RE.search(txt) is None,
            f"GLOBAL_ENSEMBL_REST_LIFTOVER_DETECTED:{doc_lbl}",
        )
        require(
            stale_wave_pre_v1160_re.search(txt) is None,
            f"GLOBAL_STALE_WAVE_PRE_V1P16_0_DETECTED:{doc_lbl}",
        )
        if doc_lbl != "WS7_PORTFOLIO_VERIFIER_REPORT.md":
            require(
                "0.9802" not in txt and "[65.41," not in txt and "65.41%" not in txt,
                f"GLOBAL_STALE_DOUBLE_ROUNDED_0P9802_OR_65P41_DETECTED:{doc_lbl}",
            )
        else:
            for m_dr in re.finditer(r"0\.9802|65\.41", txt):
                dr_win = txt[max(0, m_dr.start() - 35) : m_dr.end()]
                require(
                    "NOT" in dr_win or "stale double-rounded" in dr_win,
                    f"WS7_REPORT_UNNEGATED_DOUBLE_ROUNDED_VALUE_DETECTED:{dr_win!r}",
                )
        require(
            ALL_PENDING_CLAIMS_RE.search(txt) is None,
            f"GLOBAL_ALL_PENDING_CLAIMS_OVERCLAIM_DETECTED:{doc_lbl}",
        )
        require(
            pub_20_a1_claims_re.search(txt) is None,
            f"GLOBAL_20_PUBLISHED_A1_CLAIMS_OVERCLAIM_DETECTED:{doc_lbl}",
        )
        require(
            pending_27_claims_re.search(txt) is None,
            f"GLOBAL_PENDING_ACROSS_27_CLAIMS_OVERCLAIM_DETECTED:{doc_lbl}",
        )
        require(
            oq012_in_de_paren_re.search(txt) is None
            and oq012_restricted_de_re.search(txt) is None,
            f"GLOBAL_OQ012_REGROWTH_RESTRICTED_TO_DECISION_ELIGIBLE_DETECTED:{doc_lbl}",
        )
        require(
            zfdesign_nyu_conflate_re.search(txt) is None,
            f"GLOBAL_ZFDESIGN_WO2023_US2025_NYU_CONFLATION_DETECTED:{doc_lbl}",
        )
        require(
            only_if_both_marginal_re.search(txt) is None
            and req_each_marginal_95_re.search(txt) is None,
            f"GLOBAL_INVALID_NECESSARY_95_MARGINAL_BONFERRONI_DETECTED:{doc_lbl}",
        )
        require(
            us_siblings_re.search(txt) is None,
            f"GLOBAL_BETA_O2_US_SIBLINGS_MISCLASSIFICATION_DETECTED:{doc_lbl}",
        )
        require(
            stale_ambient_cruise_re.search(txt) is None,
            f"GLOBAL_STALE_89P56_90P97_AMBIENT_CRUISE_PEAK_DETECTED:{doc_lbl}",
        )
        require(
            stale_24_selftest_re.search(txt) is None,
            f"GLOBAL_STALE_24_OF_24_SELFTEST_DETECTED:{doc_lbl}",
        )
        for m24 in re.finditer(r"\b24/24\b", txt):
            win24 = txt[max(0, m24.start() - 40) : min(len(txt), m24.end() + 60)].lower()
            win24_tight = txt[max(0, m24.start() - 25) : min(len(txt), m24.end() + 40)].lower()
            require(
                ("zn2+" in win24 or "x-ray" in win24 or "160" in win24 or "scenario" in win24)
                and not any(bad_w in win24_tight for bad_w in ("self-test", "ws7", "wave", "pass")),
                f"STALE_24_OF_24_SELFTEST_TOKEN_DETECTED:{doc_lbl}:{win24!r}",
            )
        require(
            "total_cells_n" not in txt,
            f"GLOBAL_NON_NATIVE_TOTAL_CELLS_N_DETECTED:{doc_lbl}",
        )
        require(
            re.search(r">=\s*48\.05\s*mL", txt) is None,
            f"GLOBAL_WITHDRAWN_48P05_ML_DETECTED:{doc_lbl}",
        )
        require(
            re.search(re.escape(forbidden_counsel_phrase), txt, re.I) is None,
            f"GLOBAL_COUNSEL_CONFIRMED_DETECTED:{doc_lbl}",
        )
        require(
            forbidden_zero_0001 not in txt,
            f"FORBIDDEN_DECIMAL_ZERO_0001_DETECTED:{doc_lbl}",
        )
        for stale_tok in (
            "v1.7.0",
            "v1.7.1",
            "v1.7.2",
            "v1.7.3",
            "v1.7.4",
            "v1.7.5",
            "v1.7.6",
            "v1.7.7",
            "v1.8.0",
            "v1.9.0",
            "v1.10.0",
            "v1.11.0",
            "v1.12.0",
            "v1.13.0",
            "v1.15.0",
            "v2.6.0",
            "v2.7.0",
            "v2.8.0",
            "v2.9.0",
            "v2.10.0",
            "v2.11.0",
            "v2.12.0",
            "v2.13.0",
            "19/19",
            "21/21",
            "22/22",
            "23/23",
            "25/25",
            "26/26",
            "WAVE-T24",
            "WAVE-T25",
            "WAVE-T26",
            "WAVE-T27",
            ":8841",
            "0.7707",
            "0.7705",
            "688.7736",
            "688.7739",
            "689.5443",
            "219.72",
            "224.73",
            LEGACY_PRE_R9_WS6_GROUND_STATUS,
            LEGACY_R9_WS6_GROUND_STATUS,
            LEGACY_R9_WS6_GROUND_WAVEFORM_SCOPE,
            LEGACY_R9_WS6_FLIGHT_CONVERGENCE_STATUS,
            LEGACY_R11_WS6_PLACEMENT_GEOMETRY_SCOPE,
        ):
            require(
                stale_tok not in txt,
                f"STALE_PRE_V1P14_TOKEN_DETECTED:{doc_lbl}:{stale_tok}",
            )
        for line_no, ln in enumerate(txt.splitlines(), 1):
            if re.search(r"\b20/20\b", ln):
                low_ln = ln.lower()
                require(
                    "karyotyp" in low_ln or "metaphas" in low_ln,
                    f"STALE_20_OF_20_SELFTEST_TOKEN_DETECTED:{doc_lbl}:line={line_no}",
                )
        if doc_lbl == "IIP-0075":
            # In IIP-0075, historical mentions of v1.6.0 are allowed ONLY in explicit withdrawal/refutation lines
            for line_no, ln in enumerate(txt.splitlines(), 1):
                if "v1.6.0" in ln:
                    low_ln = ln.lower()
                    require(
                        any(w in low_ln for w in ("withdraw", "false", "supersed"))
                        and "iip-0075 v1.6.0" not in low_ln
                        and "(`v1.6.0`)" not in low_ln,
                        f"STALE_ACTIVE_V1P6_0_IN_IIP0075:line={line_no}",
                    )
        else:
            require(
                "v1.6.0" not in txt,
                f"STALE_V1P6_0_TOKEN_DETECTED:{doc_lbl}",
            )

    return {
        "iip0073_dec155_slab_tau_n2_cnrs_and_ucn0646_verified": True,
        "iip0073_submicron_80p05um_and_google_patents_screening_verified": True,
        "iip0074_dec156_gate5_missing_denom_gate0v_unreg_cross_act_and_us11788_verified": True,
        "iip0074_dec156_ucsc_liftover_unverified_and_gate5_1e18_tolerance_verified": True,
        "iip0075_dec157_proposed_zfn_protocol_gate46_crispr_terms_and_g49_03_verified": True,
        "iip0075_dec157_ep3138910_unverified_and_us10731181_scoped_verified": True,
        "iip0076_dec158_gy041_webspec_6cell_g28a_armz_and_pmaip1_kd_verified": True,
        "iip0076_single_round_0p9801_65p40_and_dinic_strassen_footnotes_verified": True,
        "website_two_sentence_trial_vs_graft_model_separation_verified": (website_spec_text is not None),
        "website_step4a_private_foldin_before_step4b_verified": (website_spec_text is not None),
        "g48_07_universal_25_adverse_hard_stop_verified": True,
        "ws7_report_v2p14_t27_6cell_g28a_and_v1p7_8_propagation_verified": (ws7_report_text is not None),
        "ws4_t3_report_supersession_verified": (ws4_t3_report_text is not None),
        "zero_stale_pre_v1p13_version_extrema_and_regressions_verified": True,
        "zero_stale_pre_v1p14_version_extrema_and_polish_regressions_verified": True,
    }


def run_gate_w7(
    ws6_doc: Mapping[str, Any],
    w7_doc: Mapping[str, Any],
    iip73_text: str,
    iip76_text: str,
    dec155_156_text: str,
    dec157_158_text: str,
    website_spec_text: str,
    *,
    ws1_constraints_doc: Mapping[str, Any] | None = None,
    iip74_text: str | None = None,
    iip75_text: str | None = None,
    ws7_report_text: str | None = None,
    gy041_text: str | None = None,
    brief_text: str | None = None,
    ws4_t3_report_text: str | None = None,
    blanket_ip_audit_texts: Mapping[str, str] | None = None,
    retired_odds_baseline_file: str | None = None,
) -> dict[str, Any]:
    # 1. Verify WS6 v1.7.7 nominal 80.0 um slab-thickness scope & swelling audit, tau_n2 = 30.0 min assumption &
    #    illustrative 60.0 min sensitivity, post-cruise phase partition, reference lateral origin (0, 0) vs shifted
    #    (0.07, 0.07)-voxel probe, cruise-phase-only extrema, whole-cluster center+interface max pO2, discrete linear
    #    ground schedules, unified pressure-ramp sign convention, live nonlinear counterexamples, full-float64 precision,
    #    candidate-lead hold, centered-monolayer & nominal-3.0-um-brush scope, off-center sizing hold, sole unified
    #    13.58 um dual-mesh B0 ceiling, exact >= 36.0 h comparator, unified G47-05 hyperoxia rule, & FTO dates
    ws6_summary = audit_ws6_v1p7_8(ws6_doc)
    ws1_summary: dict[str, Any] | None = (
        audit_ws1_claim_chart_constraints(ws1_constraints_doc)
        if ws1_constraints_doc is not None
        else None
    )

    ws6_tree = ws6_doc["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]
    ws6_scen_map = {s["scenario"]: s for s in ws6_tree["scenarios"]}
    ws6_4r_c96 = ws6_scen_map["4R_TwoGate_c4u0p960"]
    w7_e1b = w7_doc["earned_track2_v2_iip0073_0076"]["baselines_and_hardware_waterfall"]["E1b_Plus4A_4Route"]
    require(
        abs(float(ws6_4r_c96["model_1a_fixed_4a_p_h4_pct"]) - float(w7_e1b["p_h4_model_1a_pct"])) < 1e-4
        and abs(float(ws6_4r_c96["model_1b_plus_4a_p_h4_pct"]) - float(w7_e1b["p_h4_model_1b_pct"])) < 1e-4,
        "WS6 <-> WS7 Two-Gate 4R_TwoGate_c4u0p960 P(H4) parity mismatch",
    )

    # 2. Verify WS7 v2.13.0 portable_payload_sha256 canonical recomputation
    w7_body = {k: v for k, v in w7_doc.items() if k != "portable_payload_sha256"}
    recomputed_w7_sha = sha256_bytes(canonical_json_bytes(w7_body))
    require(
        recomputed_w7_sha == w7_doc["portable_payload_sha256"] == EXPECTED_WS7_PORTABLE_SHA256,
        f"WS7 portable_payload_sha256 mismatch: recomputed={recomputed_w7_sha}, file={w7_doc.get('portable_payload_sha256')}",
    )

    zero_credit_summary = audit_ws7_earned_zero_credit(w7_doc)

    # 2b. Zero blanket IP-clearance phrasing across all wave docs, graveyard, brief, website spec replacement copy, & WS7 artifacts
    blanket_ip_audit: dict[str, Any] | None = None
    if blanket_ip_audit_texts is not None:
        blanket_ip_audit = audit_no_blanket_ip_clearance_language(
            blanket_ip_audit_texts,
            retired_odds_baseline_file=retired_odds_baseline_file,
        )

    # 3. Verify 43/43 track2V2* JSON keys in WEBSITE_TRACK2_V2_DELTA_SPEC.md match WS7 v2.13.0 model_1b_central to 0.00 pp
    m_json = re.search(r"```json\n(\{[\s\S]*?\})\n```", website_spec_text)
    require(m_json is not None, "Could not locate embedded 43-key JSON block in WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    spec_keys = strict_json_loads(m_json.group(1) if m_json is not None else "{}")
    require(isinstance(spec_keys, dict) and len(spec_keys) == 43, f"Expected 43 track2V2* keys, got {len(spec_keys)}")

    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    bw = earned["baselines_and_hardware_waterfall"]
    t1_sc = earned["frozen_deliverable_earned_core_3arm"]["scenarios"]
    t1_se = earned["frozen_deliverable_earned_core_3arm"]["sensitivities"]
    t2_sc = earned["conditional_staged_follow_on_5arm"]["scenarios"]
    t2_se = earned["conditional_staged_follow_on_5arm"]["sensitivities"]

    def _m1b(container: Mapping[str, Any], code: str, phi: str, field: str) -> float:
        return float(container[code]["model_1b_central"][phi][field])

    expected_43 = compute_expected_website_spec_43_keys(w7_doc)
    require(set(spec_keys.keys()) == set(expected_43.keys()), "Website spec 43-key names mismatch")
    max_spec_diff_pp = 0.0
    for k, raw_v in expected_43.items():
        exp_2dp = round(raw_v, 2)
        got_2dp = float(spec_keys[k])
        diff = abs(got_2dp - exp_2dp)
        if diff > max_spec_diff_pp:
            max_spec_diff_pp = diff
        require(diff < 1e-9, f"Website spec key {k} mismatch: spec={got_2dp} != ws7_2dp={exp_2dp}")

    # 4. Verify expanded WS7 v2.13.0 percentages across IIP-0073, IIP-0076, DEC-155..158
    iip73_checks: tuple[tuple[str, float], ...] = (
        ("E0_1b_0p50", _m1b(bw, "E0", "phi_0p50", "modular_pct")),
        ("E0_NoPDL1_0p50", _m1b(bw, "E0_NoPDL1_PreG48_2R", "phi_0p50", "modular_pct")),
        ("E1a_PlusR2_0p50", _m1b(bw, "E1a_PlusR2_3Passive", "phi_0p50", "modular_pct")),
        ("E1b_fixed_0p50", float(bw["E1b_Plus4A_4Route"]["fixed_c4u0p950_baseline"]["phi_0p50"]["modular_pct"])),
        ("E1b_1a_0p50", float(bw["E1b_Plus4A_4Route"]["model_1a_conservative"]["phi_0p50"]["modular_pct"])),
        ("E1b_1b_0p50", _m1b(bw, "E1b_Plus4A_4Route", "phi_0p50", "modular_pct")),
    )
    iip73_cited: dict[str, str] = {}
    for label, val in iip73_checks:
        s_pct = f"{val:.4f}%"
        require(s_pct in iip73_text, f"WS7 v2.13.0 percentage {label}={s_pct} missing from IIP-0073")
        require(s_pct in dec155_156_text, f"WS7 v2.13.0 percentage {label}={s_pct} missing from DEC_155_156_ENTRIES.md")
        iip73_cited[label] = s_pct

    fut_m = w7_doc["future_wave3_aspirational_biologic_ceilings"]["scenarios_m0_to_m7"]

    def _get_sub(container: Mapping[str, Any], code: str, model_key: str, phi: str, field: str) -> float:
        return float(container[code][model_key][phi][field])

    iip76_checks: tuple[tuple[str, float, str], ...] = (
        ("E0_1b_0p50", _m1b(bw, "E0", "phi_0p50", "modular_pct"), "%"),
        ("E0_NoPDL1_0p50", _m1b(bw, "E0_NoPDL1_PreG48_2R", "phi_0p50", "modular_pct"), "%"),
        ("E1a_PlusR2_0p50", _m1b(bw, "E1a_PlusR2_3Passive", "phi_0p50", "modular_pct"), "%"),
        ("E1b_Plus4A_0p50", _m1b(bw, "E1b_Plus4A_4Route", "phi_0p50", "modular_pct"), "%"),
        ("T1_E3_1b_0p50", _m1b(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p50", "modular_pct"), "%"),
        ("T1_E3_lock_0p50", _m1b(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p50", "locked_pct"), "%"),
        ("T1_E3_1b_0p25", _m1b(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p25", "modular_pct"), "%"),
        ("T1_E4_1b_0p50", _m1b(t1_sc, "E4_Earned_3Arm_Locked_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T1_E4_AE_0p50", _m1b(t1_se, "E4_AE_Downside_3Arm_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T1_E5_1b_0p50", _m1b(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p50", "modular_pct"), "%"),
        ("T1_E6_1b_0p50", _m1b(t1_sc, "E6_Earned_G28A_3Arm_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T1_E6_AE_0p50", _m1b(t1_se, "E6_AE_Downside_3Arm_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T1_2A_noX_0p50", _m1b(t1_se, "E3_Earned_2Arm_noX_ZD", "phi_0p50", "modular_pct"), "%"),
        ("T2_E3_fixed_0p50", _get_sub(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "fixed_c4u0p950_baseline", "phi_0p50", "modular_pct"), "%"),
        ("T2_E3_1a_0p50", _get_sub(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "model_1a_conservative", "phi_0p50", "modular_pct"), "%"),
        ("T2_E3_1b_0p50", _m1b(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p50", "modular_pct"), "%"),
        ("T2_E3_lock_0p50", _m1b(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p50", "locked_pct"), "%"),
        ("T2_E3_1b_0p25", _m1b(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p25", "modular_pct"), "%"),
        ("T2_E4_1b_0p50", _m1b(t2_sc, "E4_Staged_5Arm_FollowOn_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T2_E4_AE_0p50", _m1b(t2_se, "E4_AE_Downside_5Arm_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T2_E5_1b_0p50", _m1b(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p50", "modular_pct"), "%"),
        ("T2_E6_1b_0p50", _m1b(t2_sc, "E6_Staged_G28A_EligOnly_5Arm_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T2_E6_AE_0p50", _m1b(t2_se, "E6_AE_Downside_5Arm_ATG", "phi_0p50", "modular_pct"), "%"),
        ("T2_4A_noX_0p50", _m1b(t2_se, "E3_Staged_4Arm_noX_ZD", "phi_0p50", "modular_pct"), "%"),
        ("M4_seg_1b_0p50", _m1b(fut_m, "M4", "phi_0p50", "modular_pct"), "%"),
        ("M5_seg_1b_0p50", _m1b(fut_m, "M5", "phi_0p50", "modular_pct"), "%"),
        ("M6_seg_1b_0p50", _m1b(fut_m, "M6", "phi_0p50", "modular_pct"), "%"),
        ("M7_seg_1b_0p50", _m1b(fut_m, "M7", "phi_0p50", "modular_pct"), "%"),
        ("M7_seg_1b_0p25", _m1b(fut_m, "M7", "phi_0p25", "modular_pct"), "%"),
    )
    iip76_cited: dict[str, str] = {}
    for label, val, suffix in iip76_checks:
        s_pct = f"{val:.4f}{suffix}"
        require(s_pct in iip76_text, f"WS7 v2.13.0 percentage {label}={s_pct} missing from IIP-0076")
        iip76_cited[label] = s_pct

    dec157_158_required_tokens: tuple[str, ...] = (
        f"{_m1b(bw, 'E0', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(bw, 'E0_NoPDL1_PreG48_2R', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(bw, 'E1a_PlusR2_3Passive', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(bw, 'E1b_Plus4A_4Route', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(t1_sc, 'E3_Earned_3Arm_Locked_ZD', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(t1_sc, 'E5_Earned_G28A_3Arm_ZD', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(t2_sc, 'E3_Staged_5Arm_FollowOn_ZD', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(t2_sc, 'E5_Staged_G28A_EligOnly_5Arm_ZD', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(t1_se, 'E4_AE_Downside_3Arm_ATG', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(t2_se, 'E4_AE_Downside_5Arm_ATG', 'phi_0p50', 'modular_pct'):.4f}%",
        f"{_m1b(fut_m, 'M7', 'phi_0p25', 'modular_pct'):.2f}%",
    )
    for tok in dec157_158_required_tokens:
        require(tok in dec157_158_text, f"WS7 v2.13.0 token {tok!r} missing from DEC_157_158_ENTRIES.md")

    cross_iip_disc = audit_w7_cross_iip_governance_disclosures(
        iip73_text=iip73_text,
        iip74_text=iip74_text,
        iip75_text=iip75_text,
        iip76_text=iip76_text,
        dec155_156_text=dec155_156_text,
        dec157_158_text=dec157_158_text,
        website_spec_text=website_spec_text,
        ws7_report_text=ws7_report_text,
        gy041_text=gy041_text,
        brief_text=brief_text,
        ws4_t3_report_text=ws4_t3_report_text,
    )

    out_w7: dict[str, Any] = {
        "passed": True,
        **ws6_summary,
        "ws7_portable_payload_sha256": recomputed_w7_sha,
        "ws7_zero_credit_audit": zero_credit_summary,
        "website_spec_43_keys_verified": True,
        "website_spec_max_diff_pp": max_spec_diff_pp,
        "iip0073_and_dec155_verbatim_earned_pcts": iip73_cited,
        "iip0076_expanded_numeric_checks_verified_count": len(iip76_cited),
        "dec157_158_numeric_checks_verified_count": len(dec157_158_required_tokens),
        "cross_iip_governance_audit": cross_iip_disc,
    }
    if ws1_summary is not None:
        out_w7["ws1_claim_chart_constraints_audit"] = ws1_summary
    if blanket_ip_audit is not None:
        out_w7["blanket_ip_clearance_prohibition_audit"] = blanket_ip_audit
    return out_w7


# ---------------------------------------------------------------------------
# Gate W8: Option-C Honest Negative-Data & Honest Reconstructed Billing Audit
# ---------------------------------------------------------------------------

def audit_billing_inequality_discipline(texts_by_doc: Mapping[str, str]) -> dict[str, Any]:
    """
    Verify strict honest higher-precision Modal billing inequality discipline across all
    governance, spec, graveyard, and executive-brief documents:
      - Exact full-precision reconstructed 9-campaign ceiling: `<= $38.761059`
      - Conservative upward-rounded 4-dp ceiling: `<= $38.7611`
      - Exact full-precision unattributed residual lower bound: `>= $0.077641`
      - Conservative downward-rounded 4-dp lower bound: `>= $0.0776`
      - Builder-reported provider total: `$38.8387`
      - REJECTS stale/unrounded strict inequalities `<= $38.7610` (without `59`) or `>= $0.0777`
        as well as unqualified bare `$38.761059`, `$38.7611`, `$0.077641`, `$0.0776`, or `$0.0777`.
    """
    stale_le_387610_re = re.compile(r"<=\s*\$38\.7610(?!59)")
    stale_ge_00777_re = re.compile(r">=\s*\$0\.0777|\$0\.0777\b")
    bare_exact_subtotal_re = re.compile(r"(?<!<= )\$38\.761059")
    bare_4dp_subtotal_re = re.compile(r"(?<!<= )\$38\.7611")
    bare_exact_residual_re = re.compile(r"(?<!>= )\$0\.077641")
    bare_4dp_residual_re = re.compile(r"(?<!>= )\$0\.0776(?!41)")
    docs_checked: list[str] = []
    for doc_name in sorted(texts_by_doc.keys()):
        txt = texts_by_doc[doc_name]
        require("<= $38.761059" in txt, f"BILLING_INEQUALITY_MISSING_EXACT_LE_38P761059:{doc_name}")
        require("<= $38.7611" in txt, f"BILLING_INEQUALITY_MISSING_4DP_LE_38P7611:{doc_name}")
        require(">= $0.077641" in txt, f"BILLING_INEQUALITY_MISSING_EXACT_GE_0P077641:{doc_name}")
        require(">= $0.0776" in txt, f"BILLING_INEQUALITY_MISSING_4DP_GE_0P0776:{doc_name}")
        require("$38.8387" in txt, f"BILLING_INEQUALITY_MISSING_BUILDER_TOTAL:{doc_name}")
        require(
            stale_le_387610_re.search(txt) is None,
            f"BILLING_INEQUALITY_STALE_STRICT_LE_38P7610_FORBIDDEN:{doc_name}",
        )
        require(
            stale_ge_00777_re.search(txt) is None,
            f"BILLING_INEQUALITY_STALE_STRICT_GE_0P0777_FORBIDDEN:{doc_name}",
        )
        require(
            bare_exact_subtotal_re.search(txt) is None and bare_4dp_subtotal_re.search(txt) is None,
            f"BILLING_INEQUALITY_UNQUALIFIED_SUBTOTAL:{doc_name}",
        )
        require(
            bare_exact_residual_re.search(txt) is None and bare_4dp_residual_re.search(txt) is None,
            f"BILLING_INEQUALITY_UNQUALIFIED_RESIDUAL:{doc_name}",
        )
        docs_checked.append(doc_name)
    return {
        "billing_inequality_docs_verified_count": len(docs_checked),
        "billing_inequality_docs_verified": docs_checked,
        "exact_le_38p761059_and_ge_0p077641_enforced": True,
        "directional_4dp_le_38p7611_and_ge_0p0776_enforced": True,
        "stale_strict_le_38p7610_and_ge_0p0777_rejected": True,
    }


def run_gate_w8(
    ws2_doc: Mapping[str, Any],
    ws4_t1: Mapping[str, Any],
    ws4_t3: Mapping[str, Any],
    ws5_t1_ledger: Mapping[str, Any],
    ws5a_ledger: Mapping[str, Any],
    ws5a_res: Mapping[str, Any],
    ws5b_ledger: Mapping[str, Any],
    shield_doc: Mapping[str, Any],
    donteat_doc: Mapping[str, Any],
    fccap_doc: Mapping[str, Any],
    nkcalm_doc: Mapping[str, Any],
    billing_docs: Mapping[str, str],
) -> dict[str, Any]:
    # 1. SHIELD v3.0: 0/6
    shield_n_screened = len(shield_doc["wave1a1_scoreboard"])
    shield_n_qual = len(shield_doc["verdict_summary"]["qualifying_candidates"])
    shield_n_rescued = len(shield_doc["verdict_summary"]["cdrmask_rescued_of3_qualifying_candidates"])
    shield_n_w1a2 = len(shield_doc["wave1a2_qualifying_winners"])
    require(shield_n_screened == 6, f"SHIELD screened count mismatch: {shield_n_screened}")
    require(shield_n_qual == 0 and shield_n_rescued == 0 and shield_n_w1a2 == 0, "SHIELD promoted leads must be 0/6")
    require(shield_doc["verdict_summary"]["wave1a2_triggered"] is False, "SHIELD wave1a2_triggered must be False")
    require("NO-GO" in str(shield_doc["verdict_summary"]["verdict"]), "SHIELD verdict must be NO-GO")

    # 2. DONTEAT: pass_md_gate == False
    dt_md = donteat_doc["openmm_mode_a_md"]
    dt_pass_md = bool(dt_md["native_pass_md_gate"])
    require(dt_pass_md is False, "DONTEAT pass_md_gate must be False")
    require(float(dt_md["duration_ns"]) == 25.0, f"DONTEAT MD duration mismatch: {dt_md['duration_ns']}")
    require(float(dt_md["q4_mean_rmsd_A"]) > 3.5, f"DONTEAT Q4 RMSD unexpectedly low: {dt_md['q4_mean_rmsd_A']}")
    dt_ptx_v2 = float(donteat_doc["selectivity_summary"]["t01_seq8_V2_LoopPack"]["protenix"]["best_sym_iptm"]["SIRPa_v2"])
    require(dt_ptx_v2 < 0.50, f"DONTEAT Protenix SIRPa_v2 collapse expected < 0.50, got {dt_ptx_v2}")
    cd47_wt = donteat_doc["selectivity_summary"]["CD47_WT"]
    for eng in ("openfold3", "protenix", "boltz2"):
        sirpb1_score = float(cd47_wt[eng]["best_sym_iptm"]["SIRPb1"])
        require(sirpb1_score > 0.80, f"DONTEAT CD47_WT {eng} SIRPb1 floor unexpectedly low: {sirpb1_score}")

    # 3. FcCAP: 0/3
    fccap_n_screened = len(fccap_doc["stage3_3engine_consensus"])
    fccap_n_pass = int(fccap_doc["stage3_n_passing_candidates"])
    require(fccap_n_screened == 3 and fccap_n_pass == 0, f"FcCAP must be 0/3, got {fccap_n_pass}/{fccap_n_screened}")
    require("NO-GO" in str(fccap_doc["verdict"]), "FcCAP verdict must be NO-GO")

    # 4. NKCALM: 0/5
    nk_n_screened = len(nkcalm_doc["stage3_selectivity_matrix"])
    nk_n_pass = len(nkcalm_doc["final_verdict"]["passing_candidates"])
    require(nk_n_screened == 5 and nk_n_pass == 0, f"NKCALM must be 0/5, got {nk_n_pass}/{nk_n_screened}")
    require(nkcalm_doc["final_verdict"]["decision"] == "NO-GO", "NKCALM decision must be NO-GO")

    # 5. WS2 GY-037 zero live odds delta
    require(float(ws2_doc["live_odds_delta_pp"]) == 0.0, f"WS2 live_odds_delta_pp must be 0.0, got {ws2_doc['live_odds_delta_pp']}")

    # 6. Honest higher-precision reconstructed 9-campaign ledger billing arithmetic & directional inequality discipline across all 5 docs
    campaign_spend_exact: dict[str, float] = {
        "ws4_tier1": round(float(ws4_t1["budget_and_gpu_accounting"]["total_cost_usd"]), 6),
        "ws4_tier3_workspace_ceiling": round(float(ws4_t3["budget_and_gpu_accounting"]["tier3_modal_billed_usd_ceiling"]), 6),
        "ws5_tier1": round(float(ws5_t1_ledger["total_usd"]), 6),
        "ws5a_tier3": round(float(ws5a_res["budget_audit"]["total_usd_exact"]), 6),
        "ws5b_tier3": round(float(ws5b_ledger["total_usd"]), 6),
        "ws5c_shield_v3": round(float(shield_doc["budget_audit"]["total_usd_exact"]), 6),
        "ws5c_donteat": round(float(donteat_doc["budget_ledger"]["total_usd_exact"]), 6),
        "ws5c_fccap": round(float(fccap_doc["budget_audit"]["total_usd_exact"]), 6),
        "ws5c_nkcalm": round(float(nkcalm_doc["budget_audit"]["total_usd_exact"]), 6),
    }
    campaign_spend_4dp_displayed: dict[str, float] = {
        "ws4_tier1": round(float(ws4_t1["budget_and_gpu_accounting"]["total_cost_usd"]), 4),
        "ws4_tier3_workspace_ceiling": round(float(ws4_t3["budget_and_gpu_accounting"]["tier3_modal_billed_usd_ceiling"]), 4),
        "ws5_tier1": round(float(ws5_t1_ledger["total_usd"]), 4),
        "ws5a_tier3": round(float(ws5a_ledger["total_usd"]), 4),
        "ws5b_tier3": round(float(ws5b_ledger["total_usd"]), 4),
        "ws5c_shield_v3": round(float(shield_doc["budget_audit"]["total_usd_rounded"]), 4),
        "ws5c_donteat": round(float(donteat_doc["budget_ledger"]["total_usd_rounded"]), 4),
        "ws5c_fccap": round(float(fccap_doc["budget_audit"]["total_usd_rounded"]), 4),
        "ws5c_nkcalm": round(float(nkcalm_doc["budget_audit"]["total_usd_ledger"]), 4),
    }
    subtotal_exact_micro = sum(int(round(v * 1_000_000)) for v in campaign_spend_exact.values())
    reconstructed_subtotal_exact_usd = subtotal_exact_micro / 1_000_000.0
    reconstructed_subtotal_4dp_ceil_usd = ((subtotal_exact_micro + 99) // 100) / 10_000.0
    displayed_4dp_entry_sum_usd = round(sum(campaign_spend_4dp_displayed.values()), 4)
    require(
        subtotal_exact_micro == 38_761_059,
        f"9-campaign exact higher-precision subtotal mismatch: {reconstructed_subtotal_exact_usd:.6f}",
    )
    require(
        abs(reconstructed_subtotal_4dp_ceil_usd - 38.7611) < 1e-9,
        f"9-campaign conservative 4-dp upward ceiling mismatch: {reconstructed_subtotal_4dp_ceil_usd:.4f}",
    )
    require(
        abs(displayed_4dp_entry_sum_usd - 38.7610) < 1e-9,
        f"9-campaign 4-dp displayed-entry sum mismatch: {displayed_4dp_entry_sum_usd:.4f}",
    )

    builder_reported_total_micro = 38_838_700
    builder_reported_total_usd = builder_reported_total_micro / 1_000_000.0
    residual_exact_micro = builder_reported_total_micro - subtotal_exact_micro
    unattributed_residual_exact_usd = residual_exact_micro / 1_000_000.0
    unattributed_residual_4dp_floor_usd = (residual_exact_micro // 100) / 10_000.0
    hard_cap_usd = 45.00
    unused_buffer_usd = round(hard_cap_usd - builder_reported_total_usd, 4)
    require(
        residual_exact_micro == 77_641,
        f"Exact residual lower bound mismatch: {unattributed_residual_exact_usd:.6f}",
    )
    require(
        abs(unattributed_residual_4dp_floor_usd - 0.0776) < 1e-9,
        f"Conservative 4-dp downward residual lower bound mismatch: {unattributed_residual_4dp_floor_usd:.4f}",
    )
    require(abs(builder_reported_total_usd - 38.8387) < 1e-9, f"Builder-reported Modal total mismatch: {builder_reported_total_usd}")
    require(abs(unused_buffer_usd - 6.1613) < 1e-9, f"Unused buffer mismatch: {unused_buffer_usd}")
    require(builder_reported_total_usd < hard_cap_usd, "Builder-reported Modal spend exceeded $45.00 hard cap")
    iip76_text = billing_docs["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"]
    require("$45.00" in iip76_text, "Modal $45.00 hard cap missing in IIP-0076")
    ineq_audit = audit_billing_inequality_discipline(billing_docs)

    return {
        "passed": True,
        "total_promoted_wetlab_leads_across_option_c": 0,
        "option_c_campaigns": {
            "SHIELD_v3": {"promoted_leads": 0, "screened": shield_n_screened, "verdict": "NO-GO", "spend_usd": campaign_spend_exact["ws5c_shield_v3"]},
            "DONTEAT": {"promoted_leads": 0, "pass_md_gate": dt_pass_md, "md_q4_rmsd_A": float(dt_md["q4_mean_rmsd_A"]), "verdict": "NO-GO", "spend_usd": campaign_spend_exact["ws5c_donteat"]},
            "FcCAP": {"promoted_leads": 0, "screened": fccap_n_screened, "verdict": "NO-GO", "spend_usd": campaign_spend_exact["ws5c_fccap"]},
            "NKCALM": {"promoted_leads": 0, "screened": nk_n_screened, "verdict": "NO-GO", "spend_usd": campaign_spend_exact["ws5c_nkcalm"]},
        },
        "ws2_cellgemma_live_odds_delta_pp": 0.0,
        "modal_billing_reconciliation": {
            "pinned_local_campaign_ledgers_verified": True,
            "campaign_spend_exact_usd": campaign_spend_exact,
            "campaign_spend_4dp_displayed_usd": campaign_spend_4dp_displayed,
            "reconstructed_9_campaign_subtotal_upper_bound_exact_usd": reconstructed_subtotal_exact_usd,
            "reconstructed_9_campaign_subtotal_upper_bound_4dp_ceil_usd": reconstructed_subtotal_4dp_ceil_usd,
            "displayed_4dp_entry_sum_usd": displayed_4dp_entry_sum_usd,
            "builder_reported_provider_total_usd": builder_reported_total_usd,
            "unattributed_residual_lower_bound_exact_usd": unattributed_residual_exact_usd,
            "unattributed_residual_lower_bound_4dp_floor_usd": unattributed_residual_4dp_floor_usd,
            "inequality_discipline_audit": ineq_audit,
            "provider_billing_independently_verified": False,
            "hard_cap_usd": hard_cap_usd,
            "unused_buffer_vs_builder_total_usd": unused_buffer_usd,
            "within_hard_cap": True,
        },
    }


# ---------------------------------------------------------------------------
# Gate W9: Deterministic Fixture-Pinned Website Plain-English & Export Audit
# ---------------------------------------------------------------------------

WEBSITE_BANNED_PUBLIC_JARGON: tuple[re.Pattern[str], ...] = (
    re.compile(r"\bBooking A\b", re.I),
    re.compile(r"\bDelta K\b|\u0394K\s*=", re.I),
    re.compile(r"\bp_hold\b", re.I),
    re.compile(r"\bp5b\s*=", re.I),
    re.compile(r"\bMW-C5[ab]?\b", re.I),
    re.compile(r"\bISLET1_DESIGN_", re.I),
    re.compile(r"\bT2C-3\b|\bnoFTO13\b", re.I),
    re.compile(r"\bB-0a\b", re.I),
    re.compile(r"\bHunks 1", re.I),
    re.compile(r"\bZero-LIMS-Touch\b", re.I),
    re.compile(r"\bOFFGRID_GUARD_\d", re.I),
    re.compile(r"\bBonferroni\b", re.I),
    re.compile(r"\buncalibrated cond\.", re.I),
    re.compile(r"\bh_weq\b", re.I),
    re.compile(r"\b(?:2,304|3,072|768)-state\b", re.I),
    re.compile(r"\bscripts/verify_[a-z0-9_]+\.py\b", re.I),
    re.compile(r"\bCheck D-[12]\b", re.I),
)

HARDCODED_PCT_RE = re.compile(r"(?<![A-Za-z0-9_])\d+(?:\.\d+)?\s*%")

CANONICAL_ODDS_P4_TEMPLATE = (
    "<strong>Updated as designs evolve.</strong> Up from about {oddsLaunchThree}% across three "
    "designs ({oddsLaunchSingle}% solo) on {longDate(draft.opens)} to {sharedAxModularExact}% "
    "(core three), {fiveArmModularExact}% (five-arm), {wave5ZeroDrugModularExact}% (Wave-5), "
    "{wave6SixArmCentralModularExact}% (Wave-6), and <strong>about {wave7SixArmCentralModularVal}%"
    "</strong> ({wave7SixArmCentralModularExact}% headline; {wave7SixArmCentralCeilingExact}% "
    "ceiling). Core A, B and X stay unchanged; a separate open-access patent-free pathway is "
    "tracked alongside ({mwT2LowExact}%\u2013{mwT2HighExact}% in early models). Updated "
    "{longDate(oddsLastUpdated)}."
)


def _strip_tags_and_exprs(html: str) -> str:
    s = re.sub(r"<[^>]+>", " ", html)
    s = re.sub(r"\{[^}]+\}", "XX.XX", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def audit_odds_p4_semantic_binding(
    website_spec_text: str,
    upd_clause: str,
    w7_doc: Mapping[str, Any],
) -> dict[str, Any]:
    """
    Fail-closed semantic label -> tier -> regimen binding auditor on `Odds.astro` paragraph #4
    and `WEBSITE_TRACK2_V2_DELTA_SPEC.md`:
    - Rejects any variable-width hardcoded `%` literal (`9%`, `63.7%`, `100%`, etc.).
    - Rejects any unpaired `66.76`–`69.72` ATG range or `MeldAtg` / `AtgExact` binding inside
      `Odds.astro` paragraph #4 (ATG belongs on `/blueprint?track=open` paired with AE downside).
    - Parses §2.4 `const <var> = oddsPortfolioScenarios.<key>.toFixed(2);` bindings (exact 3
      zero-drug keys) and verifies each resolves strictly to its exact WS7 v2.11.0 scenario value:
      `t2v2Core3ArmZdExact = 63.71`, `t2v2NoX2ArmZdExact = 61.88`, `t2v2Staged5ArmZdExact = 66.87`.
    - Requires explicit `Kyoto/CiRA` licence disclosure on `X-Open-v2` AND an explicit pointer to
      `<a href="/blueprint?track=open">Open Track</a>` for optional 1-day Thymoglobuline and
      adverse-event downside.
    """
    require(
        HARDCODED_PCT_RE.search(upd_clause) is None,
        f"HARDCODED_PCT_IN_ODDS_P4_CLAUSE:{upd_clause!r}",
    )
    require(
        re.search(r"66\.76|69\.72|MeldAtg|AtgExact|AtgModular", upd_clause) is None,
        f"ODDS_P4_UNPAIRED_ATG_RANGE_FORBIDDEN:{upd_clause!r}",
    )
    require(
        "Kyoto/CiRA" in upd_clause and "licence" in upd_clause.lower() and "X-Open-v2" in upd_clause,
        f"ODDS_P4_MISSING_KYOTO_CIRA_DISCLOSURE:{upd_clause!r}",
    )
    require(
        '<a href="/blueprint?track=open">Open Track</a>' in upd_clause
        and "Thymoglobuline" in upd_clause
        and "adverse-event downside" in upd_clause,
        f"ODDS_P4_MISSING_OPENTRACK_THYMOGLOBULINE_POINTER:{upd_clause!r}",
    )

    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    t1_sc = earned["frozen_deliverable_earned_core_3arm"]["scenarios"]
    t1_se = earned["frozen_deliverable_earned_core_3arm"]["sensitivities"]
    t2_sc = earned["conditional_staged_follow_on_5arm"]["scenarios"]
    expected_key_vals: dict[str, float] = {
        "track2V2EarnedCore3ArmZeroDrugModularPct": round(
            float(t1_sc["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]), 2
        ),
        "track2V2EarnedCore2ArmNoXZeroDrugModularPct": round(
            float(t1_se["E3_Earned_2Arm_noX_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]), 2
        ),
        "track2V2Staged5ArmZeroDrugModularPct": round(
            float(t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]), 2
        ),
    }

    m_sec24 = re.search(r"### 2\.4[\s\S]*?(?=\n### 2\.5|\Z)", website_spec_text)
    require(m_sec24 is not None, "Could not locate §2.4 Odds.astro section for semantic binding audit")
    sec24 = m_sec24.group(0) if m_sec24 is not None else ""

    decl_re = re.compile(
        r"`const\s+([A-Za-z0-9_]+)\s*=\s*oddsPortfolioScenarios\.([A-Za-z0-9_]+)\.toFixed\(2\);`\s*\(`(\d+\.\d{2})`\)"
    )
    decls = decl_re.findall(sec24)
    require(len(decls) == 3, f"Expected 3 zero-drug Odds.astro frontmatter const bindings in §2.4, found {len(decls)}")

    var_bindings: dict[str, tuple[str, float]] = {}
    for var_name, json_key, stated_2dp in decls:
        require(var_name not in var_bindings, f"Duplicate §2.4 const binding: {var_name!r}")
        require(
            "MeldAtg" not in json_key and "Atg" not in var_name,
            f"ODDS_P4_UNPAIRED_ATG_RANGE_FORBIDDEN: §2.4 binds ATG variable {var_name!r} -> {json_key!r}",
        )
        require(json_key in expected_key_vals, f"Unexpected §2.4 Odds.astro scenario key: {json_key!r}")
        exp_val = expected_key_vals[json_key]
        require(
            abs(float(stated_2dp) - exp_val) < 1e-9,
            f"ODDS_P4_BINDING_VALUE_MISMATCH: {var_name} -> {json_key} stated={stated_2dp} != ws7={exp_val:.2f}",
        )
        var_bindings[var_name] = (json_key, exp_val)

    slot_re = re.compile(
        r"our drug-free Open Track is \{([A-Za-z0-9_]+)\}% "
        r"\(3 locked; Kyoto/CiRA licence on X-Open-v2, \{([A-Za-z0-9_]+)\}% no-X\) "
        r"and \{([A-Za-z0-9_]+)\}% \(5 staged\); "
        r'see <a href="/blueprint\?track=open">Open Track</a> '
        r"for optional 1-day Thymoglobuline and adverse-event downside\."
    )
    m_slots = slot_re.search(upd_clause)
    require(
        m_slots is not None,
        f"ODDS_P4_SEMANTIC_STRUCTURE_MISMATCH: could not match zero-drug 3-slot + Kyoto/CiRA + Open Track pointer in {upd_clause!r}",
    )
    v_t1_zd, v_nox_zd, v_t2_zd = m_slots.groups() if m_slots is not None else ("", "", "")

    expected_slot_keys = (
        ("tier1_3arm_zero_drug", v_t1_zd, "track2V2EarnedCore3ArmZeroDrugModularPct"),
        ("tier1_2arm_nox_zero_drug", v_nox_zd, "track2V2EarnedCore2ArmNoXZeroDrugModularPct"),
        ("tier2_5arm_staged_zero_drug", v_t2_zd, "track2V2Staged5ArmZeroDrugModularPct"),
    )
    resolved_slots: dict[str, dict[str, Any]] = {}
    for slot_lbl, var_name, exp_json_key in expected_slot_keys:
        require(
            var_name in var_bindings,
            f"ODDS_P4_SEMANTIC_BINDING_MISMATCH: slot {slot_lbl} uses undeclared variable {var_name!r}",
        )
        got_key, got_val = var_bindings[var_name]
        exp_val = expected_key_vals[exp_json_key]
        require(
            got_key == exp_json_key and abs(got_val - exp_val) < 1e-9,
            f"ODDS_P4_SEMANTIC_BINDING_MISMATCH: slot {slot_lbl} bound to {var_name}->{got_key} ({got_val:.2f}%), expected {exp_json_key} ({exp_val:.2f}%)",
        )
        resolved_slots[slot_lbl] = {"var": var_name, "json_key": got_key, "resolved_pct": got_val}

    # Render resolved prose and verify exact semantic phrase matches (strictly zero-drug, Kyoto/CiRA disclosed, no unpaired ATG range)
    rendered_clause = upd_clause
    for var_name, (_jk, val) in var_bindings.items():
        rendered_clause = rendered_clause.replace("{" + var_name + "}", f"{val:.2f}")
    e3_3a = expected_key_vals["track2V2EarnedCore3ArmZeroDrugModularPct"]
    e3_nox = expected_key_vals["track2V2EarnedCore2ArmNoXZeroDrugModularPct"]
    e3_5a = expected_key_vals["track2V2Staged5ArmZeroDrugModularPct"]
    require(
        f"our drug-free Open Track is {e3_3a:.2f}% (3 locked; Kyoto/CiRA licence on X-Open-v2, {e3_nox:.2f}% no-X)" in rendered_clause,
        f"ODDS_P4_RENDERED_TIER1_ZD_MISMATCH:{rendered_clause!r}",
    )
    require(
        f"and {e3_5a:.2f}% (5 staged);" in rendered_clause,
        f"ODDS_P4_RENDERED_TIER2_ZD_MISMATCH:{rendered_clause!r}",
    )
    require(
        "66.76" not in rendered_clause and "69.72" not in rendered_clause,
        f"ODDS_P4_UNPAIRED_ATG_RANGE_FORBIDDEN:{rendered_clause!r}",
    )

    return {
        "semantic_tier_regimen_binding_verified": True,
        "zero_drug_only_with_opentrack_thymoglobuline_pointer": True,
        "kyoto_cira_licence_disclosure_verified": True,
        "unpaired_atg_range_absent": True,
        "resolved_slots": resolved_slots,
        "rendered_odds_p4_clause": rendered_clause,
    }


def audit_opentrack_primary_hero_semantic_binding(
    website_spec_text: str,
    w7_doc: Mapping[str, Any],
) -> dict[str, Any]:
    """
    Fail-closed semantic tier & regimen binding auditor on `OpenTrack.astro`'s primary hero
    interpolation, frontmatter bindings, and hero progress bar:
    - Enforces that the primary hero binds ONLY to the Tier-1 locked 3-arm zero-drug scenario
      (`E3_Earned_3Arm_Locked_ZD` -> `t2v2Core3ArmZdWhole` = `64%`, `t2v2Core3ArmZdExact` = `63.71%`),
      NEVER substituting Tier-2 staged 5-arm follow-on (`E3_Staged_5Arm_FollowOn_ZD` -> `67%`,
      `t2v2Staged5ArmZdWhole` / `t2v2Staged5ArmZdExact`) or any Thymoglobuline/comparator variable.
    - Enforces the hero progress bar binds strictly to `width:${t2v2Core3ArmZdWhole}%`.
    - Enforces the secondary follow-on clause beside the hero binds strictly to
      `t2v2Staged5ArmZdWhole` (`67%`) / `t2v2Staged5ArmZdExact` (`66.87%`).
    """
    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    t1_sc = earned["frozen_deliverable_earned_core_3arm"]["scenarios"]
    t2_sc = earned["conditional_staged_follow_on_5arm"]["scenarios"]
    t1_zd_exact = round(
        float(t1_sc["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]), 2
    )
    t1_zd_whole = int(t1_zd_exact + 0.5)
    t2_zd_exact = round(
        float(t2_sc["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]), 2
    )
    t2_zd_whole = int(t2_zd_exact + 0.5)

    m_ot_sec = re.search(
        r"3\. \*\*Update `OpenTrack\.astro`[\s\S]*?(?=\n### 2\.4)",
        website_spec_text,
    )
    require(m_ot_sec is not None, "OPENTRACK_HERO_AUDIT_MISSING_SECTION")
    ot_sec = m_ot_sec.group(0) if m_ot_sec is not None else ""

    # 1. Verify frontmatter wholePercent bindings match WS7 v2.11.0 Tier-1 (63.71 -> 64) and Tier-2 (66.87 -> 67)
    m_fm_t1 = re.search(
        r"`t2v2Core3ArmZdWhole`\s*\(`wholePercent\((\d+\.\d{2})\)`\s*=\s*`(\d+)`\)",
        ot_sec,
    )
    require(m_fm_t1 is not None, "OPENTRACK_FRONTMATTER_MISSING_TIER1_WHOLE_BINDING")
    fm_t1_ex = float(m_fm_t1.group(1)) if m_fm_t1 is not None else -1.0
    fm_t1_wh = int(m_fm_t1.group(2)) if m_fm_t1 is not None else -1
    require(
        abs(fm_t1_ex - t1_zd_exact) < 1e-9 and fm_t1_wh == t1_zd_whole,
        f"OPENTRACK_FRONTMATTER_TIER1_MISMATCH: stated ({fm_t1_ex}, {fm_t1_wh}) != ws7 ({t1_zd_exact}, {t1_zd_whole})",
    )
    m_fm_t2 = re.search(
        r"`t2v2Staged5ArmZdWhole`\s*\(`wholePercent\((\d+\.\d{2})\)`\s*=\s*`(\d+)`\)",
        ot_sec,
    )
    require(m_fm_t2 is not None, "OPENTRACK_FRONTMATTER_MISSING_TIER2_WHOLE_BINDING")
    fm_t2_ex = float(m_fm_t2.group(1)) if m_fm_t2 is not None else -1.0
    fm_t2_wh = int(m_fm_t2.group(2)) if m_fm_t2 is not None else -1
    require(
        abs(fm_t2_ex - t2_zd_exact) < 1e-9 and fm_t2_wh == t2_zd_whole,
        f"OPENTRACK_FRONTMATTER_TIER2_MISMATCH: stated ({fm_t2_ex}, {fm_t2_wh}) != ws7 ({t2_zd_exact}, {t2_zd_whole})",
    )

    # 2. Verify hero progress bar width binds strictly to Tier-1 zero-drug whole variable
    m_bar = re.search(
        r"`width:\$\{t2HeadlineWhole\}%`\s*->\s*`width:\$\{([A-Za-z0-9_]+)\}%`",
        ot_sec,
    )
    require(m_bar is not None, "OPENTRACK_HERO_PROGRESS_BAR_BINDING_MISSING")
    bar_var = m_bar.group(1) if m_bar is not None else ""
    require(
        bar_var == "t2v2Core3ArmZdWhole",
        f"OPENTRACK_HERO_PROGRESS_BAR_WRONG_TIER_OR_REGIMEN: bound to {bar_var!r}, expected 't2v2Core3ArmZdWhole'",
    )

    # 3. Verify Hero Big Number primary interpolation binds strictly to Tier-1 Core 3-Arm ZD (64% / 63.71%)
    hero_lines = [ln for ln in ot_sec.splitlines() if "**Hero Big Number:**" in ln]
    require(len(hero_lines) == 1, f"Expected 1 OpenTrack Hero Big Number line, found {len(hero_lines)}")
    hero_ln = hero_lines[0]

    m_hero = re.search(
        r"\*\*Hero Big Number:\*\*\s+`about \{([A-Za-z0-9_]+)\}%`\s*"
        r"\(renders `about (\d+)%`;\s*exact `\{([A-Za-z0-9_]+)\}%`\s*=\s*`(\d+\.\d{2})%`\s*"
        r"strictly zero-drug Tier-1 Locked 3-Arm Core",
        hero_ln,
    )
    require(
        m_hero is not None,
        f"OPENTRACK_PRIMARY_HERO_SEMANTIC_STRUCTURE_MISMATCH:{hero_ln!r}",
    )
    hero_whole_var = m_hero.group(1) if m_hero is not None else ""
    hero_whole_val = int(m_hero.group(2)) if m_hero is not None else -1
    hero_exact_var = m_hero.group(3) if m_hero is not None else ""
    hero_exact_val = float(m_hero.group(4)) if m_hero is not None else -1.0

    require(
        hero_whole_var == "t2v2Core3ArmZdWhole",
        f"OPENTRACK_PRIMARY_HERO_WRONG_WHOLE_VAR: bound to {hero_whole_var!r}, expected 't2v2Core3ArmZdWhole' (E3_Earned_3Arm_Locked_ZD)",
    )
    require(
        hero_whole_val == t1_zd_whole,
        f"OPENTRACK_PRIMARY_HERO_WRONG_WHOLE_VALUE: renders {hero_whole_val}%, expected {t1_zd_whole}% (Tier-1 Core 3-Arm ZD)",
    )
    require(
        hero_exact_var == "t2v2Core3ArmZdExact",
        f"OPENTRACK_PRIMARY_HERO_WRONG_EXACT_VAR: bound to {hero_exact_var!r}, expected 't2v2Core3ArmZdExact' (E3_Earned_3Arm_Locked_ZD)",
    )
    require(
        abs(hero_exact_val - t1_zd_exact) < 1e-9,
        f"OPENTRACK_PRIMARY_HERO_WRONG_EXACT_VALUE: stated {hero_exact_val:.2f}%, expected {t1_zd_exact:.2f}% (Tier-1 Core 3-Arm ZD)",
    )

    # 4. Verify secondary Tier-2 follow-on clause beside hero binds strictly to Tier-2 5-arm ZD (67% / 66.87%)
    m_sec_t2 = re.search(
        r"Tier-2 conditional 5-arm staged follow-on `about \{([A-Za-z0-9_]+)\}%`\s*/\s*`\{([A-Za-z0-9_]+)\}%`\s*=\s*`(\d+\.\d{2})%`",
        hero_ln,
    )
    require(
        m_sec_t2 is not None,
        f"OPENTRACK_HERO_SECONDARY_TIER2_CLAUSE_MISSING:{hero_ln!r}",
    )
    sec_whole_var = m_sec_t2.group(1) if m_sec_t2 is not None else ""
    sec_exact_var = m_sec_t2.group(2) if m_sec_t2 is not None else ""
    sec_exact_val = float(m_sec_t2.group(3)) if m_sec_t2 is not None else -1.0
    require(
        sec_whole_var == "t2v2Staged5ArmZdWhole"
        and sec_exact_var == "t2v2Staged5ArmZdExact"
        and abs(sec_exact_val - t2_zd_exact) < 1e-9,
        f"OPENTRACK_HERO_SECONDARY_TIER2_BINDING_MISMATCH: ({sec_whole_var}, {sec_exact_var}, {sec_exact_val})",
    )
    require(
        "`{t2v2NoPdl1Exact}%`" in hero_ln and "`{t2v2E0Exact}%`" in hero_ln,
        "OPENTRACK_HERO_MISSING_COUNTERFACTUAL_OR_E0_INTERPOLATION",
    )
    # 5. Require explicit Kyoto/CiRA licence disclosure beside the 3-arm 64% (63.71%) hero + 2-arm no-X fallback
    require(
        "Kyoto/CiRA" in hero_ln
        and "licence" in hero_ln.lower()
        and "X-Open-v2" in hero_ln
        and "No Open-C HLA-C licence assumption (FTO-14). Kyoto/CiRA reprogramming and source-line review (FTO-07) stays open under Gate 46 (2-Arm No-X)" in hero_ln
        and "`{t2v2NoX2ArmZdExact}%`" in hero_ln,
        f"OPENTRACK_HERO_MISSING_KYOTO_CIRA_DISCLOSURE:{hero_ln!r}",
    )

    return {
        "primary_hero_semantic_binding_verified": True,
        "primary_hero_kyoto_cira_disclosure_verified": True,
        "primary_hero_scenario": "E3_Earned_3Arm_Locked_ZD",
        "primary_hero_whole_var": hero_whole_var,
        "primary_hero_whole_pct": hero_whole_val,
        "primary_hero_exact_var": hero_exact_var,
        "primary_hero_exact_pct": hero_exact_val,
        "hero_progress_bar_var": bar_var,
        "secondary_followon_whole_var": sec_whole_var,
        "secondary_followon_exact_var": sec_exact_var,
        "secondary_followon_exact_pct": sec_exact_val,
    }


def audit_website_spec_five_distinct_arms(
    website_spec_text: str,
    ws7_e3_5arm_marginals: Mapping[str, Mapping[str, Any]],
    ws6_route_h4_m1b: Mapping[str, Any],
) -> dict[str, dict[str, Any]]:
    """
    Isolated fail-closed auditor enforcing EXACTLY 5 distinct arm names matching
    `EXPECTED_FIVE_ARM_NAMES` (`D-Open-v2`, `X-Open-v2`, `O-Null-v2`, `O-miR-Open`,
    `Arm-Z-Open-EP`), exact H1*H2*H3*H4 products, whole-% standalone rounding,
    WS7 v2.11.0 H1..H3 parity, and WS6 v1.7.5 Model 1b home-route H4 parity.
    """
    arm_pattern = re.compile(
        r"`([A-Za-z0-9_-]+)` \([^)]+\): \*?\*?`\[([0-9., ]+)\]`\*?\*? \(\*?\*?`(\d+)%` standalone\*?\*?, exact `(\d+\.\d{2})%`"
    )
    arm_matches = arm_pattern.findall(website_spec_text)
    require(len(arm_matches) == 5, f"Expected 5 arm hurdle entries in WEBSITE_TRACK2_V2_DELTA_SPEC.md, found {len(arm_matches)}")

    arms_verified: dict[str, dict[str, Any]] = {}
    for arm_name, hurdles_csv, standalone_whole_str, stated_pct_str in arm_matches:
        require(arm_name not in arms_verified, f"DUPLICATE_ARM_ROW_IN_WEBSITE_SPEC:{arm_name!r}")
        hurdles = [float(x.strip()) for x in hurdles_csv.split(",")]
        require(len(hurdles) == 4, f"Arm {arm_name} does not have 4 hurdles")
        exact_prod_pct = (hurdles[0] / 100.0) * (hurdles[1] / 100.0) * (hurdles[2] / 100.0) * (hurdles[3] / 100.0) * 100.0
        rounded_prod_pct = round(exact_prod_pct, 2)
        expected_whole = int(exact_prod_pct + 0.5)
        stated_whole = int(standalone_whole_str)
        stated_pct = float(stated_pct_str)
        require(
            stated_whole == expected_whole,
            f"Arm {arm_name} standalone whole% mismatch: stated={stated_whole}% != computed={expected_whole}%",
        )
        require(
            abs(rounded_prod_pct - stated_pct) < 1e-9,
            f"Arm {arm_name} hurdle product mismatch: computed={rounded_prod_pct:.2f}% != stated={stated_pct:.2f}%",
        )
        require(arm_name in ws7_e3_5arm_marginals, f"Arm {arm_name} missing from WS7 E3_Staged_5Arm_FollowOn_ZD")
        w7_arm = ws7_e3_5arm_marginals[arm_name]
        home_route = str(w7_arm["home"])
        require(home_route in ws6_route_h4_m1b, f"Home route {home_route} missing from WS6 Model 1b route marginals")
        require(abs(hurdles[0] - float(w7_arm["h1"]) * 100.0) < 1e-6, f"Arm {arm_name} H1 mismatch vs WS7")
        require(abs(hurdles[1] - float(w7_arm["h2"]) * 100.0) < 1e-6, f"Arm {arm_name} H2 mismatch vs WS7")
        require(abs(hurdles[2] - float(w7_arm["h3"]) * 100.0) < 1e-6, f"Arm {arm_name} H3 mismatch vs WS7")
        require(
            abs(hurdles[3] - round(float(ws6_route_h4_m1b[home_route]), 2)) < 1e-6,
            f"Arm {arm_name} H4 mismatch vs WS6 {home_route} Model 1b ({ws6_route_h4_m1b[home_route]})",
        )
        arms_verified[arm_name] = {
            "home_route": home_route,
            "hurdles_pct": hurdles,
            "standalone_whole_pct": stated_whole,
            "exact_product_pct": round(exact_prod_pct, 4),
            "rounded_2dp_pct": rounded_prod_pct,
        }

    require(
        set(arms_verified.keys()) == EXPECTED_FIVE_ARM_NAMES,
        f"WEBSITE_SPEC_DISTINCT_FIVE_ARM_SET_MISMATCH: observed={sorted(arms_verified.keys())} != expected={sorted(EXPECTED_FIVE_ARM_NAMES)}",
    )
    return arms_verified


def _prior_display_pairs(w7_doc: Mapping[str, Any]) -> tuple[tuple[str, float], ...]:
    epf = w7_doc["earned_track2_v2_iip0073_0076"]
    c3 = epf["frozen_deliverable_earned_core_3arm"]["scenarios"]
    s5 = epf["conditional_staged_follow_on_5arm"]["scenarios"]
    s5_sens = epf["conditional_staged_follow_on_5arm"]["sensitivities"]
    expected_sp_pairs = (
        ("wave7SixArmCentralModularPct", 73.5239),
        ("track2V2Staged5ArmZeroDrugPhi025ModularPct", float(s5["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p25"]["modular_pct"])),
        ("track2V2Staged5ArmZeroDrugModularPct", float(s5["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p50"]["modular_pct"])),
        ("track2V2Staged5ArmZeroDrugLockedPct", float(s5["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p50"]["locked_pct"])),
        ("track2V2EarnedCore3ArmZeroDrugPhi025ModularPct", float(c3["E3_Earned_3Arm_Locked_ZD"]["phi_0p25"]["modular_pct"])),
        ("track2V2EarnedCore3ArmZeroDrugModularPct", float(c3["E3_Earned_3Arm_Locked_ZD"]["phi_0p50"]["modular_pct"])),
        ("track2V2StagedGate28A5ArmZeroDrugPhi025ModularPct", float(s5["E5_Staged_G28A_EligOnly_5Arm_ZD"]["phi_0p25"]["modular_pct"])),
        ("track2V2Staged5ArmMeldAtgPhi025ModularPct", float(s5["E4_Staged_5Arm_FollowOn_ATG"]["phi_0p25"]["modular_pct"])),
        ("track2V2Staged5ArmMeldAtgAeDownsidePhi025Pct", float(s5_sens["E4_AE_Downside_5Arm_ATG"]["phi_0p25"]["modular_pct"])),
    )
    return expected_sp_pairs


def _verify_installed_publication_site(website_root: Path, openislet_root: Path,
                                       w7_doc: Mapping[str, Any]) -> str:
    """Optional check of the IIP-0085 presentation. Never select it by matching a clause.

    The archived W9 fixture describes the older five-design layout. The installed
    revision separates the Reference headline from the Open comparison. Require
    the reviewed display sources as well as numeric parity with both receipts.
    Pins here apply only when --check-live-website was explicitly requested.
    """
    def read_at(root: Path, rel: str) -> bytes:
        path = root / rel
        require(path.is_file() and path.resolve() == root.resolve() / rel,
                f"INSTALLED_SITE_MISSING_OR_INDIRECT:{rel}")
        return path.read_bytes()

    ref_rel = "data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json"
    frontier_raw = read_at(openislet_root, ref_rel)
    require(sha256_bytes(frontier_raw) == "d0c234f1e2a12f4e931c15e02e94063fa29bb80e2ea2cf7dc893b68f1af99843",
            "INSTALLED_SITE_FRONTIER_PIN")
    frontier = strict_json_loads(frontier_raw)
    locks = frontier["epistemic_locks"]
    require(locks["live_wetlab_credit_pp"] == 0 and locks["release_authorized"] is False
            and locks["fto_clearance_inferred"] is False, "INSTALLED_SITE_SCOPE")
    source_pins = {
        "src/components/Odds.astro": "4b1c0795b3bb6ec7e658a1ff9851e5d3ddf21f1f32633686bc5343278326a224",
        "src/components/OpenTrack.astro": "9d4f744643b3757aed7fbe9f1415a197837a73a21f2c1db1fb4feb21ae830f6d",
        "src/data/successProbability.ts": "7cb388ef10465d150160cf6b8c7e45089c11b9d466e33ede05e9aeda1c10c585",
    }
    sources = {}
    for rel, pin in source_pins.items():
        raw = read_at(website_root, rel)
        require(sha256_bytes(raw) == pin, f"INSTALLED_SITE_DISPLAY_REVISION:{rel}")
        sources[rel] = raw.decode("utf-8")
    odds = sources["src/components/Odds.astro"]
    view = sources["src/components/OpenTrack.astro"]
    require("about</span> {wave7SixArmCentralModularVal}%" in odds
            and "about</span> {open80ModCentralWhole}%" in view
            and "six staged open designs reach {open80ModCentralExact}%" in view
            and "{openStagedPhi025Exact}% on the prior five-design baseline" in view
            and "six reference designs reach {mainHeadlineExact}%" in view,
            "INSTALLED_SITE_LABELS")
    sp_raw = read_at(website_root, "src/data/success-probability.json")
    ps = strict_json_loads(sp_raw)["portfolioScenarios"]
    lead = "V4_Lead_A20_CLU"
    scenarios = frontier["final_three_designs"][lead]
    central, strict = scenarios["phi_0p25"], scenarios["phi_0p50"]
    held = frontier["eligibility_aware_five_regime_comparison"][lead]["regime_1_gins_withheld_gy036_active"]
    ref = frontier["round4_audit_refinements"]
    transfer = ref["h3_exponent_vs_literal_90pct_uplift"][lead]
    stress = frontier["combined_stresses_39"]
    no_aid = [float(x["exact_metrics"]["product_lock50_pct"]) for x in stress if x["case_id"].startswith("C05")]
    require(len(no_aid) == 12 and len(stress) == 39, "INSTALLED_SITE_DOWNSIDES")
    values = {
        "SixArmStrictModularPct": strict["modular_pct"],
        "SixArmCentralModularPct": central["modular_pct"],
        "SixArmCentralLockedPct": central["six_home_lock_pct"],
        "SixArmCentralFlexWmPwPct": central["wm_pw_lower_pct"],
        "SixArmIndepSixHomeLockPct": strict["six_home_lock_pct"],
        "SixArmFlexWmPwPct": strict["wm_pw_lower_pct"],
        "SixArmSixHomePwCounterexamplePct": ref["pairwise_constrained_six_home_counterexamples"][lead]["six_home_pw_feasible_pct"],
        "FiveArmGinsWithheldCentralModularPct": held["phi_0p25_central"]["modular_pct"],
        "FiveArmGinsWithheldModularPct": held["modular_pct"],
        "FiveArmGinsWithheldLockedPct": held["five_home_lock_pct"],
        "NoAidLockLowPct": min(no_aid),
        "NoAidLockHighPct": max(no_aid),
        "StressLockFloorPct": min(float(x["exact_metrics"]["product_lock50_pct"]) for x in stress),
        "UpliftTransferSharePct": transfer["exponent_0p90_share_of_absolute_uplift_pct"],
        "Literal90UpliftLockPct": transfer["literal_90pct_uplift_six_home_lock_pct"],
        "Gy043Live80LockPct": ref["gy043_live_80pct_onull_armz_h2_sensitivity"][lead]["six_home_lock_pct"],
    }
    expected = {"open80Class0" + key: val for key, val in values.items()}
    expected.update(_prior_display_pairs(w7_doc))
    require(len(expected) == 25, "INSTALLED_SITE_SCENARIO_COUNT")
    for key, raw_pct in expected.items():
        require(type(ps.get(key)) in (int, float) and ps[key] == round(float(raw_pct), 2),
                f"INSTALLED_SITE_SCENARIO_MISMATCH:{key}")
    require(sha256_bytes(sp_raw) == "8894d0bc12fd8f7ca6e4057efe880b76c4a277a7f78c3162a8967fb90a4d2399",
            "INSTALLED_SITE_DATA_REVISION")
    return "installed_iip0085_sources_verified (display=3/3, prior=9/9, frontier=16/16)"


def _verify_live_website_components_v2(
    odds_src: str,
    ot_src: str,
    sp_doc: Mapping[str, Any] | None,
    w7_doc: Mapping[str, Any] | None,
    live_p4: str,
    live_len: int,
) -> str:
    """
    R2-OPEN-03: Versioned live website parity check for the current apples-to-apples
    central (phi=0.25) staged 5-arm Open vs Reference comparison across BOTH
    `Odds.astro` and `OpenTrack.astro` (plus `success-probability.json` vs WS7).
    Explicitly catches swapped Reference/Open, staged/core, or phi=0.25/phi=0.50 bindings.
    """
    require(not HARDCODED_PCT_RE.search(live_p4), "LIVE_ODDS_ASTRO_P4_CONTAINS_HARDCODED_PCT")
    live_p4_stripped = _strip_tags_and_exprs(live_p4)
    for rx in WEBSITE_BANNED_PUBLIC_JARGON:
        require(not rx.search(live_p4_stripped), f"LIVE_ODDS_ASTRO_P4_BANNED_JARGON:{rx.pattern}")

    # 1. Verify Odds.astro frontmatter bindings (no swapped Reference / Open / coupling fields)
    odds_fm_match = re.match(r"\A---\s*\n([\s\S]*?)\n---", odds_src)
    require(odds_fm_match is not None, "LIVE_ODDS_ASTRO_MISSING_FRONTMATTER")
    odds_fm = odds_fm_match.group(1) if odds_fm_match is not None else ""
    expected_odds_bindings = (
        ("wave7SixArmCentralModularVal", "wholePercent(oddsPortfolioScenarios.wave7SixArmCentralModularPct)"),
        ("wave7SixArmCentralModularExact", "oddsPortfolioScenarios.wave7SixArmCentralModularPct.toFixed(2)"),
        ("t2v2Staged5ArmPhi025Whole", "wholePercent(oddsPortfolioScenarios.track2V2Staged5ArmZeroDrugPhi025ModularPct)"),
        ("t2v2Staged5ArmPhi025Exact", "oddsPortfolioScenarios.track2V2Staged5ArmZeroDrugPhi025ModularPct.toFixed(2)"),
        ("t2v2Core3ArmZdExact", "oddsPortfolioScenarios.track2V2EarnedCore3ArmZeroDrugModularPct.toFixed(2)"),
    )
    for var_name, expr_rhs in expected_odds_bindings:
        pat = rf"const\s+{re.escape(var_name)}\s*=\s*{re.escape(expr_rhs)}\s*;"
        require(re.search(pat, odds_fm) is not None, f"LIVE_ODDS_ASTRO_BINDING_MISMATCH:{var_name}")

    # Assert exact slot ordering & non-swapped Reference vs Open staged/core wording in live_p4
    require(
        re.search(
            r"about\s*\{wave7SixArmCentralModularVal\}%\s*</strong>\s*\(\{wave7SixArmCentralModularExact\}%\)",
            live_p4,
        )
        is not None,
        "LIVE_ODDS_ASTRO_P4_REFERENCE_SLOT_MISMATCH",
    )
    require(
        re.search(
            r"Open designs</a>\s+reach\s+about\s*\{t2v2Staged5ArmPhi025Whole\}%\s*"
            r"\(\{t2v2Staged5ArmPhi025Exact\}%\s+staged;\s*\{t2v2Core3ArmZdExact\}%\s+stricter core\)",
            live_p4,
        )
        is not None,
        "LIVE_ODDS_ASTRO_P4_OPEN_SLOT_OR_SWAPPED_LABEL_MISMATCH",
    )

    # 2. Verify OpenTrack.astro frontmatter + hero & stats markup (catching swapped labels or mixing weights)
    require("<style>" in ot_src, "Live OpenTrack.astro missing <style> block")
    ot_fm_match = re.match(r"\A---\s*\n([\s\S]*?)\n---", ot_src)
    require(ot_fm_match is not None, "LIVE_OPENTRACK_ASTRO_MISSING_FRONTMATTER")
    ot_fm = ot_fm_match.group(1) if ot_fm_match is not None else ""
    expected_ot_bindings = (
        ("mainHeadlineWhole", "wholePercent(oddsPortfolioScenarios.wave7SixArmCentralModularPct)"),
        ("openStagedPhi025Exact", "oddsPortfolioScenarios.track2V2Staged5ArmZeroDrugPhi025ModularPct.toFixed(2)"),
        ("openStagedPhi025Whole", "wholePercent(oddsPortfolioScenarios.track2V2Staged5ArmZeroDrugPhi025ModularPct)"),
        ("openStagedG28aPhi025Exact", "oddsPortfolioScenarios.track2V2StagedGate28A5ArmZeroDrugPhi025ModularPct.toFixed(2)"),
        ("openStagedPhi050Exact", "oddsPortfolioScenarios.track2V2Staged5ArmZeroDrugModularPct.toFixed(2)"),
        ("openStagedPhi050LockExact", "oddsPortfolioScenarios.track2V2Staged5ArmZeroDrugLockedPct.toFixed(2)"),
        ("openCorePhi025Exact", "oddsPortfolioScenarios.track2V2EarnedCore3ArmZeroDrugPhi025ModularPct.toFixed(2)"),
        ("openCorePhi050Exact", "oddsPortfolioScenarios.track2V2EarnedCore3ArmZeroDrugModularPct.toFixed(2)"),
        ("openStagedAtgPhi025Exact", "oddsPortfolioScenarios.track2V2Staged5ArmMeldAtgPhi025ModularPct.toFixed(2)"),
        ("openStagedAtgAePhi025Exact", "oddsPortfolioScenarios.track2V2Staged5ArmMeldAtgAeDownsidePhi025Pct.toFixed(2)"),
    )
    for var_name, expr_rhs in expected_ot_bindings:
        pat = rf"const\s+{re.escape(var_name)}\s*=\s*{re.escape(expr_rhs)}\s*;"
        require(re.search(pat, ot_fm) is not None, f"LIVE_OPENTRACK_ASTRO_BINDING_MISMATCH:{var_name}")

    ot_markup = ot_src[: ot_src.index("<style>")]
    require(
        re.search(
            r"same central model setting as the reference designs\s*\(about\s*\{mainHeadlineWhole\}%\)",
            ot_markup,
        )
        is not None,
        "LIVE_OPENTRACK_HERO_REFERENCE_COMPARISON_MISMATCH",
    )
    require(
        re.search(
            r"about</span>\s*\{openStagedPhi025Whole\}%\s*<span[^>]*>\(modular\s*·\s*zero-drug\)</span>",
            ot_markup,
        )
        is not None,
        "LIVE_OPENTRACK_HERO_OPEN_HEADLINE_MISMATCH",
    )
    require(
        re.search(
            r"<dt>Staged 5-design headline</dt>\s*<dd[^>]*><strong>\{openStagedPhi025Exact\}%</strong>\s*"
            r"<span>\{openStagedPhi050Exact\}%\s+stricter\s*·\s*\{openStagedPhi050LockExact\}%\s+stricter locked</span></dd>",
            ot_markup,
        )
        is not None,
        "LIVE_OPENTRACK_STATS_STAGED5_SLOT_MISMATCH",
    )
    require(
        re.search(
            r"<dt>Specified core \(3\)</dt>\s*<dd[^>]*><strong>\{openCorePhi025Exact\}%</strong>\s*"
            r"<span>\{openCorePhi050Exact\}%\s+stricter",
            ot_markup,
        )
        is not None,
        "LIVE_OPENTRACK_STATS_CORE3_SLOT_MISMATCH",
    )

    # 3. Cross-check live success-probability.json values against WS7 receipt when supplied
    sp_checked = False
    if sp_doc is not None and w7_doc is not None:
        ps = sp_doc.get("portfolioScenarios")
        require(isinstance(ps, Mapping), "LIVE_WEBSITE_SUCCESS_PROBABILITY_MISSING_SCENARIOS")
        expected_sp_pairs = _prior_display_pairs(w7_doc)
        for sp_key, ws7_val in expected_sp_pairs:
            require(sp_key in ps, f"LIVE_WEBSITE_MISSING_SCENARIO_KEY:{sp_key}")
            sp_val = float(ps[sp_key])
            require(
                abs(sp_val - round(ws7_val, 2)) <= 0.011,
                f"LIVE_WEBSITE_VALUE_DRIFT:{sp_key} website={sp_val} vs ws7={ws7_val:.4f}",
            )
        sp_checked = True

    return (
        f"live_v2_central_5arm_and_opentrack_verified "
        f"(odds_p4={live_len}/470, opentrack_bindings=10/10, ws7_json_parity={sp_checked})"
    )


def check_live_website_astro_optional(
    website_root: Path,
    cur_clause: str,
    upd_clause: str,
    *,
    w7_doc: Mapping[str, Any] | None = None,
) -> str:
    """
    Optional read-only inspection of live `Odds.astro`, `OpenTrack.astro`, and
    `src/data/success-probability.json` when `--check-live-website` is explicitly passed.
    NEVER included in `portable_payload_sha256`.
    """
    odds_astro = website_root / "src" / "components" / "Odds.astro"
    opentrack_astro = website_root / "src" / "components" / "OpenTrack.astro"
    sp_json = website_root / "src" / "data" / "success-probability.json"
    require(odds_astro.is_file(), "Live Odds.astro missing inside website_root")
    require(opentrack_astro.is_file(), "Live OpenTrack.astro missing inside website_root")
    odds_src = odds_astro.read_text(encoding="utf-8")
    ot_src = opentrack_astro.read_text(encoding="utf-8")
    require("<style>" in odds_src, "Live Odds.astro missing <style> block")
    require("<style>" in ot_src, "Live OpenTrack.astro missing <style> block")
    markup = odds_src[: odds_src.index("<style>")]
    m_notes = re.search(r'<div class="notes">([\s\S]*?)</div>', markup)
    require(m_notes is not None, "Could not locate .notes block in live Odds.astro")
    paras = re.findall(r"<p>([\s\S]*?)</p>", m_notes.group(1) if m_notes is not None else "")
    require(len(paras) == 4, f"Live Odds.astro .notes must have 4 paragraphs, found {len(paras)}")
    live_p4 = paras[3]
    live_len = len(_strip_tags_and_exprs(live_p4))
    require(live_len <= 470, f"Live Odds.astro paragraph #4 exceeds 470 stripped chars: {live_len}")
    if cur_clause in live_p4:
        patched_len = len(_strip_tags_and_exprs(live_p4.replace(cur_clause, upd_clause, 1)))
        require(patched_len <= 470, f"Live Odds.astro patched paragraph #4 exceeds 470 stripped chars: {patched_len}")
        return f"live_targets_matched_pre_foldin (live={live_len}, patched={patched_len}/470)"
    if upd_clause in live_p4:
        return f"live_targets_already_applied (live={live_len}/470)"
    sp_doc: Mapping[str, Any] | None = strict_json_loads(sp_json.read_bytes()) if sp_json.is_file() else None
    return _verify_live_website_components_v2(odds_src, ot_src, sp_doc, w7_doc, live_p4, live_len)


INVALID_VERIFY_ONLY_FLAG = "--verify" + "-only"


def verify_release_manifest_cli_flags_from_source(source_text: str) -> dict[str, Any]:
    """
    Fail-closed pure-AST verification of `scripts/generate_release_manifest.py` argparse CLI:
    confirms `--verify-public-bundle`, `--export-public-bundle`, and `--regenerate-repo-manifest`
    are defined and the nonexistent legacy verify flag is NOT defined.
    """
    tree = ast.parse(source_text, filename="generate_release_manifest.py")
    cli_flags: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "add_argument":
            for arg in node.args:
                if isinstance(arg, ast.Constant) and isinstance(arg.value, str) and arg.value.startswith("--"):
                    cli_flags.add(arg.value)
    require(
        "--verify-public-bundle" in cli_flags,
        f"RELEASE_MANIFEST_CLI_MISSING_VERIFY_PUBLIC_BUNDLE: found={sorted(cli_flags)}",
    )
    require(
        "--export-public-bundle" in cli_flags and "--regenerate-repo-manifest" in cli_flags,
        f"RELEASE_MANIFEST_CLI_MISSING_EXPORT_FLAGS: found={sorted(cli_flags)}",
    )
    require(
        INVALID_VERIFY_ONLY_FLAG not in cli_flags,
        f"RELEASE_MANIFEST_CLI_UNEXPECTED_INVALID_FLAG: found={sorted(cli_flags)}",
    )
    return {
        "cli_flags_verified": sorted(cli_flags),
        "verify_public_bundle_defined": True,
        "invalid_verify_only_absent": True,
    }


def verify_render_exempt_docs_from_source(source_text: str) -> list[str]:
    """
    Fail-closed pure-AST verification that `scripts/render_documentation.py`'s
    `RENDER_EXEMPT_DOCS` set contains all 8 Track 2 v2 verifier-owned `docs/*.md` basenames.
    """
    tree = ast.parse(source_text, filename="render_documentation.py")
    found_docs: set[str] | None = None
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name) and tgt.id == "RENDER_EXEMPT_DOCS":
                    val = node.value
                    if isinstance(val, ast.Call) and len(val.args) == 1 and isinstance(val.args[0], (ast.Set, ast.List, ast.Tuple)):
                        elems = val.args[0].elts
                    elif isinstance(val, (ast.Set, ast.List, ast.Tuple)):
                        elems = val.elts
                    else:
                        elems = []
                    found_docs = {
                        e.value for e in elems if isinstance(e, ast.Constant) and isinstance(e.value, str)
                    }
    require(found_docs is not None, "RENDER_DOCUMENTATION_MISSING_RENDER_EXEMPT_DOCS")
    assert_docs = found_docs if found_docs is not None else set()
    missing = [d for d in EXPECTED_RENDER_EXEMPT_8_DOCS if d not in assert_docs]
    require(
        len(missing) == 0,
        f"RENDER_EXEMPT_DOCS_MISSING_TRACK2_V2_DOCS:{missing}",
    )
    return list(EXPECTED_RENDER_EXEMPT_8_DOCS)


def audit_website_spec_43_keys_and_31_opentrack_bindings(
    website_spec_text: str,
    w7_doc: Mapping[str, Any],
) -> dict[str, Any]:
    """
    Fail-closed end-to-end W9 verifier binding:
      1. §2.1 `43`-key `success-probability.json` block (`spec_json_43`) directly against live
         `WS7 v2.11.0` receipt (`w7_doc`) to 2 decimal places (`abs(spec_val - expected_ws7_2dp) < 1e-9`),
         rejecting any missing key, extra key, or value drift.
      2. ALL `31/31` explicit `const t2v2... = ...` display-variable assignments in §2.3 item 3
         (`oddsPortfolioScenarios.<key>.toFixed(2)` and `wholePercent(oddsPortfolioScenarios.<key>)`):
         - Exact count == 31 unique declared display variables (zero duplicates, zero missing, zero malformed).
         - Exact 1-to-1 parity between the 31 declared variables and all `{t2v2...}` placeholders interpolated
           across Hero, Progress Bar, 4-Tile Grid, and Notes in §2.3.
         - Every assigned `<source_key>` exists in §2.1's `43`-key JSON AND matches the canonical
           `WS7 v2.11.0` source key and formatter in `EXPECTED_OPENTRACK_31_BINDINGS`.
         - For every variable, the §2.1 JSON value matches `w7_doc` (`2`-decimal rounded) AND the
           formatted display string (`toFixed(2)` or JS `Math.round`-equivalent `wholePercent`) matches
           the declared display comment in §2.3 verbatim.
    """
    # Step 1: Parse §2.1 43-key JSON block and verify exact key set + exact values against live WS7 v2.11.0 receipt
    m_sec21 = re.search(r"### 2\.1[\s\S]*?(?=\n### 2\.2|\Z)", website_spec_text)
    require(m_sec21 is not None, "W9_MISSING_SECTION_2P1_SUCCESS_PROBABILITY")
    sec21 = m_sec21.group(0) if m_sec21 is not None else ""
    m_json = re.search(r"```json\n(\{[\s\S]*?\})\n```", sec21)
    require(m_json is not None, "W9_MISSING_SECTION_2P1_JSON_BLOCK")
    spec_json_43 = strict_json_loads(m_json.group(1) if m_json is not None else "{}")
    require(isinstance(spec_json_43, dict), "W9_SECTION_2P1_JSON_MUST_BE_OBJECT")

    expected_43 = compute_expected_website_spec_43_keys(w7_doc)
    missing_keys = sorted(set(expected_43.keys()) - set(spec_json_43.keys()))
    extra_keys = sorted(set(spec_json_43.keys()) - set(expected_43.keys()))
    require(
        len(spec_json_43) == 43 and len(missing_keys) == 0 and len(extra_keys) == 0,
        f"W9_SPEC_SECTION2P1_KEY_COUNT_OR_SET_MISMATCH: count={len(spec_json_43)}, missing={missing_keys[:5]}, extra={extra_keys[:5]}",
    )
    max_diff_pp = 0.0
    for k, raw_v in sorted(expected_43.items()):
        exp_2dp = round(raw_v, 2)
        got_val = spec_json_43[k]
        require(
            isinstance(got_val, (int, float)) and not isinstance(got_val, bool),
            f"W9_SPEC_SECTION2P1_NON_NUMERIC_VALUE:{k}:{got_val!r}",
        )
        got_2dp = float(got_val)
        diff = abs(got_2dp - exp_2dp)
        if diff > max_diff_pp:
            max_diff_pp = diff
        require(
            diff < 1e-9,
            f"W9_SPEC_SECTION2P1_VALUE_MISMATCH:{k}: spec={got_2dp:.2f} != ws7_2dp={exp_2dp:.2f}",
        )

    # Step 2: Parse all 31 explicit `const t2v2... = ...` bindings in §2.3 item 3
    m_ot_sec = re.search(
        r"3\. \*\*Update `OpenTrack\.astro`[\s\S]*?(?=\n### 2\.4)",
        website_spec_text,
    )
    require(m_ot_sec is not None, "W9_MISSING_SECTION_2P3_OPENTRACK_ASTRO")
    ot_sec = m_ot_sec.group(0) if m_ot_sec is not None else ""

    all_const_vars = re.findall(r"\bconst\s+(t2v2[A-Za-z0-9_]+)\s*=", ot_sec)
    decl_rx = re.compile(
        r"`(t2v2[A-Za-z0-9_]+)`(?:\s*\(`wholePercent\((\d+\.\d{2})\)`\s*=\s*`(\d+)`\))?:\s*"
        r"`const\s+(t2v2[A-Za-z0-9_]+)\s*=\s*"
        r"(wholePercent\(oddsPortfolioScenarios\.([A-Za-z0-9_]+)\)|oddsPortfolioScenarios\.([A-Za-z0-9_]+)\.toFixed\(2\));`\s*"
        r"\(`([0-9.]+)`\)"
    )
    decls = decl_rx.findall(ot_sec)
    require(
        len(decls) == len(all_const_vars),
        f"W9_OPENTRACK_MALFORMED_CONST_DECLARATION: parsed={len(decls)} != total_const_t2v2={len(all_const_vars)}",
    )

    parsed_bindings: dict[str, dict[str, Any]] = {}
    for bullet_var, wp_in_str, wp_out_str, const_var, _rhs, wp_key, fix_key, stated_disp in decls:
        require(
            bullet_var == const_var,
            f"W9_OPENTRACK_BULLET_VS_CONST_NAME_MISMATCH: bullet={bullet_var!r} != const={const_var!r}",
        )
        require(
            const_var not in parsed_bindings,
            f"W9_OPENTRACK_DUPLICATE_DISPLAY_VARIABLE:{const_var!r}",
        )
        src_key = wp_key if wp_key else fix_key
        fmt_kind = "wholePercent" if wp_key else "toFixed(2)"
        require(
            src_key in spec_json_43,
            f"W9_OPENTRACK_SOURCE_KEY_NOT_IN_SECTION2P1:{const_var}->{src_key!r}",
        )
        require(
            const_var in EXPECTED_OPENTRACK_31_BINDINGS,
            f"W9_OPENTRACK_UNEXPECTED_DISPLAY_VARIABLE:{const_var!r}",
        )
        exp_key, exp_fmt = EXPECTED_OPENTRACK_31_BINDINGS[const_var]
        require(
            src_key == exp_key and fmt_kind == exp_fmt,
            f"W9_OPENTRACK_MISBOUND_SOURCE_KEY_OR_FORMATTER:{const_var}: got=({src_key!r}, {fmt_kind!r}) != expected=({exp_key!r}, {exp_fmt!r})",
        )
        spec_val = float(spec_json_43[src_key])
        ws7_2dp = round(expected_43[src_key], 2)
        require(
            abs(spec_val - ws7_2dp) < 1e-9,
            f"W9_OPENTRACK_BINDING_WS7_DRIFT:{const_var}->{src_key}: spec={spec_val:.2f} != ws7={ws7_2dp:.2f}",
        )
        if fmt_kind == "wholePercent":
            exp_disp = str(int(spec_val + 0.5))
            require(
                wp_in_str == f"{spec_val:.2f}" and wp_out_str == exp_disp,
                f"W9_OPENTRACK_WHOLEPERCENT_ANNOTATION_MISMATCH:{const_var}: ({wp_in_str}, {wp_out_str}) != ({spec_val:.2f}, {exp_disp})",
            )
        else:
            exp_disp = f"{spec_val:.2f}"
        require(
            stated_disp == exp_disp,
            f"W9_OPENTRACK_DISPLAY_VALUE_MISMATCH:{const_var}: stated={stated_disp!r} != computed={exp_disp!r}",
        )
        parsed_bindings[const_var] = {
            "source_key": src_key,
            "formatter": fmt_kind,
            "displayed_value": exp_disp,
        }

    missing_vars = sorted(set(EXPECTED_OPENTRACK_31_BINDINGS.keys()) - set(parsed_bindings.keys()))
    extra_vars = sorted(set(parsed_bindings.keys()) - set(EXPECTED_OPENTRACK_31_BINDINGS.keys()))
    require(
        len(parsed_bindings) == 31 and len(missing_vars) == 0 and len(extra_vars) == 0,
        f"W9_OPENTRACK_31_VARIABLE_COUNT_MISMATCH: count={len(parsed_bindings)}, missing={missing_vars}, extra={extra_vars}",
    )

    # Step 3: Exact 1-to-1 parity between declared 31 variables and ALL {t2v2...} placeholders interpolated in §2.3
    used_placeholders = set(re.findall(r"\{(t2v2[A-Za-z0-9_]+)\}", ot_sec))
    undeclared_placeholders = sorted(used_placeholders - set(parsed_bindings.keys()))
    unused_declarations = sorted(set(parsed_bindings.keys()) - used_placeholders)
    require(
        len(undeclared_placeholders) == 0,
        f"W9_OPENTRACK_UNDECLARED_INTERPOLATION_PLACEHOLDERS:{undeclared_placeholders}",
    )
    require(
        len(unused_declarations) == 0,
        f"W9_OPENTRACK_UNUSED_DISPLAY_VARIABLE_DECLARATIONS:{unused_declarations}",
    )

    return {
        "section_2p1_43_keys_verified_against_ws7": True,
        "section_2p1_43_keys_count": len(spec_json_43),
        "section_2p1_max_diff_pp": max_diff_pp,
        "opentrack_31_display_bindings_verified": True,
        "opentrack_31_display_bindings_count": len(parsed_bindings),
        "opentrack_31_placeholders_exact_1to1_parity": True,
        "opentrack_31_bindings_summary": parsed_bindings,
    }


def run_gate_w9(
    website_spec_text: str,
    ws6_doc: Mapping[str, Any],
    w7_doc: Mapping[str, Any],
    *,
    dec157_158_text: str | None = None,
    brief_text: str | None = None,
    release_manifest_script_path: Path | None = None,
    render_docs_script_path: Path | None = None,
    enforce_installed_render_exempt: bool = False,
) -> tuple[dict[str, Any], str, str]:
    """
    100% deterministic fixture-pinned website spec audit.
    Reads ZERO live Astro files so `portable_payload_sha256` is 100% reproducible
    in sandboxed read-only environments.
    """
    # 0. End-to-end §2.1 43-key JSON parity against live WS7 v2.14.0 receipt AND 31/31 OpenTrack.astro bindings
    bindings_43_31_audit = audit_website_spec_43_keys_and_31_opentrack_bindings(
        website_spec_text, w7_doc
    )
    _audit_two_sentence_trial_vs_graft_model_separation(website_spec_text)
    _audit_website_spec_step4a_before_step4b(website_spec_text)

    # 1. Verify Odds.astro proposed .notes paragraph #4 against CANONICAL_ODDS_P4_TEMPLATE + semantic tier/regimen binding
    m_cur = re.search(r"Current \((\d+) chars stripped\):\* `([^`]+)`", website_spec_text)
    m_upd = re.search(
        r"Updated \((\d+) chars stripped[^\n]*with (\d+) chars headroom[^\n]*\n\s*`([^`]+)`",
        website_spec_text,
    )
    require(m_cur is not None and m_upd is not None, "Could not parse Odds.astro current/updated clause & char counts in WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    stated_cur_len = int(m_cur.group(1)) if m_cur is not None else -1
    cur_clause = m_cur.group(2) if m_cur is not None else ""
    stated_upd_len = int(m_upd.group(1)) if m_upd is not None else -1
    stated_headroom = int(m_upd.group(2)) if m_upd is not None else -1
    upd_clause = m_upd.group(3) if m_upd is not None else ""

    base_p4 = CANONICAL_ODDS_P4_TEMPLATE
    require(cur_clause in base_p4, "Odds.astro current clause in delta spec does not match CANONICAL_ODDS_P4_TEMPLATE")
    base_p4_stripped = _strip_tags_and_exprs(base_p4)
    proposed_p4 = base_p4.replace(cur_clause, upd_clause, 1)
    require(not HARDCODED_PCT_RE.search(proposed_p4), "Proposed Odds.astro paragraph #4 contains hardcoded %")
    proposed_p4_stripped = _strip_tags_and_exprs(proposed_p4)
    actual_cur_len = len(base_p4_stripped)
    actual_upd_len = len(proposed_p4_stripped)
    actual_headroom = 470 - actual_upd_len
    require(
        stated_cur_len == actual_cur_len == 364,
        f"WEBSITE_TRACK2_V2_DELTA_SPEC.md stated current Odds p4 len {stated_cur_len} != actual {actual_cur_len}",
    )
    require(
        stated_upd_len == actual_upd_len == 459,
        f"WEBSITE_TRACK2_V2_DELTA_SPEC.md stated updated Odds p4 len {stated_upd_len} != actual {actual_upd_len}",
    )
    require(
        stated_headroom == actual_headroom == 11,
        f"WEBSITE_TRACK2_V2_DELTA_SPEC.md stated headroom {stated_headroom} != actual {actual_headroom}",
    )
    require(actual_upd_len <= 470, f"Proposed Odds.astro paragraph #4 exceeds 470 chars: {actual_upd_len}")
    for rx in WEBSITE_BANNED_PUBLIC_JARGON:
        require(not rx.search(proposed_p4_stripped), f"Proposed Odds.astro paragraph #4 contains banned jargon: {rx.pattern}")

    # Enforce zero blanket IP-clearance / unqualified licence-free wording directly inside W9 as well
    audit_no_blanket_ip_clearance_language(
        {"WEBSITE_TRACK2_V2_DELTA_SPEC.md": website_spec_text},
        retired_odds_baseline_file="WEBSITE_TRACK2_V2_DELTA_SPEC.md",
    )

    odds_semantic_audit = audit_odds_p4_semantic_binding(website_spec_text, upd_clause, w7_doc)

    # 1b. Verify §1 Tier-1 & Tier-2 summary bullets match WS7 v2.13.0 exact tier/regimen figures
    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    t1_e3_50 = float(earned["frozen_deliverable_earned_core_3arm"]["scenarios"]["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"])
    t2_e3_50 = float(earned["conditional_staged_follow_on_5arm"]["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"])
    t1_whole = int(round(t1_e3_50, 2) + 0.5)
    t2_whole = int(round(t2_e3_50, 2) + 0.5)
    require(
        f"Strictly Zero-Drug (`E3_Earned_3Arm_Locked_ZD`):** **`{t1_whole}%`** (`{t1_e3_50:.2f}%` [`{t1_e3_50:.4f}%`]" in website_spec_text,
        "WEBSITE_TRACK2_V2_DELTA_SPEC.md §1 Tier-1 zero-drug summary bullet mismatch",
    )
    require(
        f"Strictly Zero-Drug (`E3_Staged_5Arm_FollowOn_ZD`):** **`{t2_whole}%`** (`{t2_e3_50:.2f}%` [`{t2_e3_50:.4f}%`]" in website_spec_text,
        "WEBSITE_TRACK2_V2_DELTA_SPEC.md §1 Tier-2 zero-drug summary bullet mismatch",
    )

    # 2. Verify src/data/openTrack.ts guidance prose (zero banned jargon)
    m_ots_sec = re.search(
        r"2\. \*\*Update `openTrackExplain`[\s\S]*?(?=\n3\. \*\*Update `OpenTrack\.astro`)",
        website_spec_text,
    )
    require(m_ots_sec is not None, "Could not locate openTrack.ts update section in WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    ots_prose = m_ots_sec.group(0) if m_ots_sec is not None else ""
    for rx in WEBSITE_BANNED_PUBLIC_JARGON:
        require(not rx.search(ots_prose), f"BANNED_JARGON_IN_OPENTRACK_TS_GUIDANCE: {rx.pattern}")

    # 3. Verify OpenTrack.astro proposed v2 markup snippets (10 static pairs, 4 <dt>, >= 24 snippets, semantic tile binding, 0 hardcoded %, 0 banned jargon)
    m_ot_sec = re.search(
        r"3\. \*\*Update `OpenTrack\.astro`[\s\S]*?(?=\n### 2\.4)",
        website_spec_text,
    )
    require(m_ot_sec is not None, "Could not locate OpenTrack.astro update section in WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    ot_sec = m_ot_sec.group(0) if m_ot_sec is not None else ""
    markup_snippets: list[str] = []
    dt_headers_checked: list[str] = []
    static_copy_pairs: list[tuple[str, str]] = []
    tile_lines: dict[str, str] = {}
    for ln in ot_sec.splitlines():
        if "Missed v1 Static Copy" in ln:
            pairs = re.findall(r"`([^`]+)`\s*->\s*`([^`]+)`", ln)
            require(len(pairs) == 10, f"Expected 10 Missed v1 Static Copy replacement pairs, found {len(pairs)}")
            for old_s, new_s in pairs:
                static_copy_pairs.append((old_s, new_s))
                markup_snippets.append(new_s)
        elif any(tag in ln for tag in ("Hero Big Number:", "Tile 1", "Tile 2", "Tile 3", "Tile 4", "Notes Block")):
            m_dt = re.search(r"\*\*(Tile \d+) \(`([^`]+)`\):\*\*", ln)
            if m_dt is not None:
                tile_key = m_dt.group(1)
                dt_hdr = m_dt.group(2)
                dt_headers_checked.append(dt_hdr)
                markup_snippets.append(dt_hdr)
                tile_lines[tile_key] = ln
            for snip in re.findall(r"`([^`]+)`", ln):
                if "{" in snip or "<span" in snip:
                    markup_snippets.append(snip)
            if "Notes Block" in ln:
                notes_body = ln.split(":**", 1)[1] if ":**" in ln else ln
                require(
                    not HARDCODED_PCT_RE.search(notes_body),
                    f"HARDCODED_PCT_IN_OPENTRACK_NOTES_BLOCK: {notes_body!r}",
                )
                for rx in WEBSITE_BANNED_PUBLIC_JARGON:
                    require(not rx.search(_strip_tags_and_exprs(notes_body)), f"BANNED_JARGON_IN_OPENTRACK_NOTES: {rx.pattern}")
    require(len(static_copy_pairs) == 10, f"Expected 10 OpenTrack static copy replacement pairs, found {len(static_copy_pairs)}")
    require(len(dt_headers_checked) == 4, f"Expected 4 OpenTrack <dt> headers checked, found {len(dt_headers_checked)}")
    require(len(markup_snippets) >= 24, f"Expected >= 24 OpenTrack.astro v2 markup snippets, found {len(markup_snippets)}")
    for snip in markup_snippets:
        require(
            not HARDCODED_PCT_RE.search(snip),
            f"HARDCODED_PCT_IN_OPENTRACK_SNIPPET: {snip!r}",
        )
        stripped_snip = _strip_tags_and_exprs(snip)
        for rx in WEBSITE_BANNED_PUBLIC_JARGON:
            require(not rx.search(stripped_snip), f"BANNED_JARGON_IN_OPENTRACK_SNIPPET: {snip!r}")

    # Verify OpenTrack.astro primary hero semantic tier & regimen binding (Tier-1 64%/63.71% ONLY, never Tier-2 67% or ATG!)
    opentrack_hero_audit = audit_opentrack_primary_hero_semantic_binding(website_spec_text, w7_doc)

    # Verify OpenTrack 4-tile semantic tier/regimen binding (no swapped ZD/ATG or 3-arm/5-arm variables)
    require(
        "Locked 3-arm core" in tile_lines.get("Tile 1", "")
        and "{t2v2Core3ArmZdExact}% / {t2v2G28a3ArmZdExact}%" in tile_lines.get("Tile 1", "")
        and "Kyoto/CiRA" in tile_lines.get("Tile 1", "")
        and "{t2v2NoX2ArmZdExact}%" in tile_lines.get("Tile 1", "")
        and "Atg" not in tile_lines.get("Tile 1", ""),
        "OPENTRACK_TILE1_SEMANTIC_BINDING_MISMATCH",
    )
    require(
        "Staged 5-arm follow-on" in tile_lines.get("Tile 2", "")
        and "{t2v2Staged5ArmZdExact}% / {t2v2G28a5ArmZdExact}%" in tile_lines.get("Tile 2", "")
        and "Atg" not in tile_lines.get("Tile 2", "")
        and "follow-on donor construction (O-miR-Open)" in tile_lines.get("Tile 2", "")
        and "bank-stage qualification (Arm-Z-Open-EP)" in tile_lines.get("Tile 2", ""),
        "OPENTRACK_TILE2_SEMANTIC_BINDING_MISMATCH",
    )
    require(
        "3-arm core" in tile_lines.get("Tile 3", "")
        and "{t2v2Core3ArmAtgExact}% / {t2v2G28a3ArmAtgExact}%" in tile_lines.get("Tile 3", "")
        and "{t2v2Core3ArmAtgAeExact}% / {t2v2G28a3ArmAtgAeExact}%" in tile_lines.get("Tile 3", "")
        and "&phi;=0.25 core: {t2v2Core3ArmAtgPhi025Exact}% nom / {t2v2Core3ArmAtgAePhi025Exact}% AE" in tile_lines.get("Tile 3", "")
        and "Gate 28-A: {t2v2G28a3ArmAtgPhi025Exact}% nom / {t2v2G28a3ArmAtgAePhi025Exact}% AE" in tile_lines.get("Tile 3", ""),
        "OPENTRACK_TILE3_SEMANTIC_BINDING_MISMATCH",
    )
    require(
        "5-arm staged" in tile_lines.get("Tile 4", "")
        and "{t2v2Staged5ArmAtgExact}% / {t2v2G28a5ArmAtgExact}%" in tile_lines.get("Tile 4", "")
        and "{t2v2Staged5ArmAtgAeExact}% / {t2v2G28a5ArmAtgAeExact}%" in tile_lines.get("Tile 4", "")
        and "&phi;=0.25 core: {t2v2Staged5ArmAtgPhi025Exact}% nom / {t2v2Staged5ArmAtgAePhi025Exact}% AE" in tile_lines.get("Tile 4", "")
        and "Gate 28-A: {t2v2G28a5ArmAtgPhi025Exact}% nom / {t2v2G28a5ArmAtgAePhi025Exact}% AE" in tile_lines.get("Tile 4", ""),
        "OPENTRACK_TILE4_SEMANTIC_BINDING_MISMATCH",
    )
    for fm_phi25_g28a_var in (
        "t2v2G28a3ArmAtgPhi025Exact",
        "t2v2G28a3ArmAtgAePhi025Exact",
        "t2v2G28a5ArmAtgPhi025Exact",
        "t2v2G28a5ArmAtgAePhi025Exact",
    ):
        require(
            f"`{fm_phi25_g28a_var}`" in ot_sec,
            f"OPENTRACK_FRONTMATTER_MISSING_PHI025_G28A_BINDING:{fm_phi25_g28a_var}",
        )

    # 4. Verify §2.5 caps, prohibition list, & plain-English prose + manifest.json discipline (ZERO stale release_manifest.json)
    require(
        "release_manifest.json" not in website_spec_text,
        "WEBSITE_SPEC_STALE_RELEASE_MANIFEST_JSON_REFERENCE_FORBIDDEN",
    )
    m_cc_sec = re.search(r"### 2\.5[\s\S]*?(?=\n---|\Z)", website_spec_text)
    require(m_cc_sec is not None, "Could not locate §2.5 changelog/contributions section in WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    cc_sec = m_cc_sec.group(0) if m_cc_sec is not None else ""
    m_forbid_line = re.search(r"Do \*\*NOT\*\* write([^\n]+)", cc_sec)
    require(m_forbid_line is not None, "Missing explicit 'Do **NOT** write' prohibition line in §2.5")
    forbid_line = m_forbid_line.group(1) if m_forbid_line is not None else ""
    required_forbidden_tokens = ("OFFGRID_GUARD_", "Booking A", "Zero-LIMS-Touch", "T2C-3", "noFTO13")
    for tok in required_forbidden_tokens:
        require(tok in forbid_line, f"§2.5 changelog/contributions guidance does not forbid {tok!r}")
    for ln in cc_sec.splitlines():
        if "Do **NOT** write" in ln or 'source: "OFFGRID_GUARD_030_"' in ln:
            continue
        for rx in WEBSITE_BANNED_PUBLIC_JARGON:
            require(not rx.search(ln), f"BANNED_JARGON_IN_SECTION_2P5_PROSE: {rx.pattern} on {ln[:100]!r}")
    require("`title <= 115`" in cc_sec and "`summary <= 420`" in cc_sec and "`changes[].text <= 290`" in cc_sec, "Missing changelog.json char caps in §2.5")
    require("`summary <= 360`" in cc_sec and "`outcome.note <= 340`" in cc_sec, "Missing contributions.json char caps in §2.5")
    require("generate_release_manifest.py" in cc_sec and "manifest.json" in cc_sec, "§2.5 missing mandatory generate_release_manifest.py -> manifest.json rebuild order")
    require("tests/idea-graveyard-address.test.mjs" in website_spec_text, "Missing exact tests/idea-graveyard-address.test.mjs path in §3")

    # 5. Verify §2.6 generate_release_manifest.py tracked_artifacts 15-file inventory, --verify-public-bundle CLI
    #    discipline (zero invalid legacy verify flag), & RENDER_EXEMPT_DOCS 8-doc inventory in scripts/render_documentation.py
    m_26_sec = re.search(r"### 2\.6[\s\S]*?(?=\n---|\Z)", website_spec_text)
    require(m_26_sec is not None, "Could not locate §2.6 tracked_artifacts section in WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    sec_26 = m_26_sec.group(0) if m_26_sec is not None else ""
    require(
        INVALID_VERIFY_ONLY_FLAG not in website_spec_text,
        "WEBSITE_SPEC_INVALID_VERIFY_ONLY_FLAG_FORBIDDEN",
    )
    require(
        "tracked_artifacts" in sec_26
        and "generate_release_manifest.py" in sec_26
        and "manifest.json" in sec_26
        and "--export-public-bundle" in sec_26
        and "--verify-public-bundle" in sec_26
        and "RENDER_EXEMPT_DOCS" in sec_26
        and "scripts/render_documentation.py" in sec_26,
        "§2.6 missing tracked_artifacts / manifest.json / --export-public-bundle / --verify-public-bundle / RENDER_EXEMPT_DOCS requirement",
    )
    listed_15 = re.findall(r"^\s+\*\s+`([^`]+)`", sec_26, re.M)
    require(
        tuple(listed_15) == EXPECTED_MANIFEST_15_TRACKED_ARTIFACTS,
        f"§2.6 tracked_artifacts 15-file inventory mismatch: got {len(listed_15)} entries: {listed_15}",
    )
    listed_8_exempt = re.findall(r"^\s+-\s+`'([^']+\.md)'`", sec_26, re.M)
    require(
        len(listed_8_exempt) == 8 and set(listed_8_exempt) == set(EXPECTED_RENDER_EXEMPT_8_DOCS),
        f"§2.6 RENDER_EXEMPT_DOCS 8-doc inventory mismatch: got {len(listed_8_exempt)} entries: {listed_8_exempt}",
    )

    # Cross-check --verify-public-bundle & RENDER_EXEMPT_DOCS (and ban invalid legacy verify flag) in DEC-157/158 & Brief
    if dec157_158_text is not None:
        require(
            INVALID_VERIFY_ONLY_FLAG not in dec157_158_text,
            "DEC157_158_INVALID_VERIFY_ONLY_FLAG_FORBIDDEN",
        )
        require(
            "--verify-public-bundle" in dec157_158_text
            and "RENDER_EXEMPT_DOCS" in dec157_158_text
            and "scripts/render_documentation.py" in dec157_158_text,
            "DEC157_158_MISSING_VERIFY_PUBLIC_BUNDLE_OR_RENDER_EXEMPT_DOCS",
        )
    if brief_text is not None:
        require(
            INVALID_VERIFY_ONLY_FLAG not in brief_text,
            "MORNING_BRIEF_INVALID_VERIFY_ONLY_FLAG_FORBIDDEN",
        )
        require(
            "--verify-public-bundle" in brief_text
            and "RENDER_EXEMPT_DOCS" in brief_text
            and "scripts/render_documentation.py" in brief_text,
            "MORNING_BRIEF_MISSING_VERIFY_PUBLIC_BUNDLE_OR_RENDER_EXEMPT_DOCS",
        )

    baseline_cli_verified = False
    if release_manifest_script_path is not None and release_manifest_script_path.is_file():
        verify_release_manifest_cli_flags_from_source(release_manifest_script_path.read_text(encoding="utf-8"))
        baseline_cli_verified = True

    installed_render_exempt_verified = False
    if enforce_installed_render_exempt and render_docs_script_path is not None and render_docs_script_path.is_file():
        verify_render_exempt_docs_from_source(render_docs_script_path.read_text(encoding="utf-8"))
        installed_render_exempt_verified = True

    # 6. Verify exact 5 distinct arm names matching WS7 v2.13.0 & WS6 v1.7.7 Model 1b
    e3_5a_arms = w7_doc["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]["arm_marginals"]
    ws6_scenarios = ws6_doc["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
    ws6_route_h4_m1b = next(
        s["model_1b_route_marginals_pct"] for s in ws6_scenarios if s["scenario"] == "4R_TwoGate_c4u0p960"
    )
    arms_verified = audit_website_spec_five_distinct_arms(website_spec_text, e3_5a_arms, ws6_route_h4_m1b)

    w9_out: dict[str, Any] = {
        "passed": True,
        "audit_mode": "deterministic_fixture_pinned_portable",
        "live_astro_read_in_portable_mode": False,
        "variable_width_pct_guard_enforced": True,
        "banned_jargon_rules_enforced": len(WEBSITE_BANNED_PUBLIC_JARGON),
        "section_2p1_43_keys_verified_against_ws7": bindings_43_31_audit["section_2p1_43_keys_verified_against_ws7"],
        "section_2p1_43_keys_count": bindings_43_31_audit["section_2p1_43_keys_count"],
        "section_2p1_max_diff_pp": bindings_43_31_audit["section_2p1_max_diff_pp"],
        "opentrack_31_display_bindings_verified": bindings_43_31_audit["opentrack_31_display_bindings_verified"],
        "opentrack_31_display_bindings_count": bindings_43_31_audit["opentrack_31_display_bindings_count"],
        "opentrack_31_placeholders_exact_1to1_parity": bindings_43_31_audit["opentrack_31_placeholders_exact_1to1_parity"],
        "odds_p4_current_stripped_chars": actual_cur_len,
        "odds_p4_updated_stripped_chars": actual_upd_len,
        "odds_p4_headroom_chars": actual_headroom,
        "odds_p4_max_chars": 470,
        "odds_p4_hardcoded_pct_count": 0,
        "odds_p4_banned_jargon_count": 0,
        "odds_p4_semantic_binding": odds_semantic_audit,
        "opentrack_primary_hero_semantic_binding": opentrack_hero_audit,
        "opentrack_ts_guidance_checked": True,
        "opentrack_dt_headers_checked": len(dt_headers_checked),
        "opentrack_static_copy_pairs_verified": len(static_copy_pairs),
        "opentrack_markup_snippets_checked": len(markup_snippets),
        "opentrack_hardcoded_pct_count": 0,
        "opentrack_4tile_semantic_binding_verified": True,
        "opentrack_tiles_3_4_phi025_core_and_g28a_verified": True,
        "kyoto_cira_licensed_hits": 0,
        "zero_licence_hits": 0,
        "manifest_json_and_verify_public_bundle_commands_verified": True,
        "baseline_release_manifest_cli_verified": baseline_cli_verified,
        "zero_invalid_verify_only_flag_verified": True,
        "zero_stale_release_manifest_json_verified": True,
        "section_2p5_prose_jargon_checked": True,
        "two_sentence_trial_vs_graft_model_separation_verified": True,
        "section_2p6_step4a_private_foldin_before_step4b_verified": True,
        "changelog_contributions_forbidden_jargon_documented_count": len(required_forbidden_tokens),
        "section_2p6_tracked_artifacts_count": len(listed_15),
        "section_2p6_tracked_artifacts_verified": list(listed_15),
        "section_2p6_render_exempt_docs_count": len(listed_8_exempt),
        "section_2p6_render_exempt_docs_verified": list(listed_8_exempt),
        "five_distinct_arm_hurdle_products_verified": arms_verified,
    }
    if installed_render_exempt_verified:
        w9_out["installed_render_exempt_docs_in_script_verified"] = True
    return (w9_out, cur_clause, upd_clause)


# ---------------------------------------------------------------------------
# Gate W10: 28 In-Memory Fail-Closed Self-Tests (WAVE-T01..T28, 0 Disk Writes)
# ---------------------------------------------------------------------------

def verify_morning_executive_brief(
    brief_text: str,
    w7_doc: Mapping[str, Any],
    *,
    check_receipt_hashes: tuple[str, str] | None = None,
) -> None:
    """
    Non-circular semantic row-by-row table & factual integrity audit for Track 2 v2
    MORNING_EXECUTIVE_BRIEF.md (rejects swapped tier/regimen values, stale claimed headlines,
    stale pre-v1.14.0 version/extrema tokens, Primary-Register / Ensembl REST / double-rounded
    0.9802 / 65.41 regressions, mixed sign conventions, all-pending-claims /
    20-published-A1-claims / pending-across-27-claims / restricted-oq012 / invalid-Bonferroni /
    total_cells_n / US-siblings / zero-cross-activation / ZFN-validated / unqualified-2033 /
    US11788101B2-adjusted-expiry overclaims, withdrawn 48.05 mL fixed sizing, premature
    counsel-clearance claims, stale/unqualified billing inequalities, and internal review tags).
    """
    lines = brief_text.splitlines()
    require(10 <= len(lines) <= 95, f"MORNING_EXECUTIVE_BRIEF.md line count out of crisp bounds: {len(lines)}")
    forbidden_tokens: tuple[tuple[str, str], ...] = (
        ("stale_v211_e3_69p51", r"\b69\.51%"),
        ("stale_v211_e4_72p30", r"\b72\.30%"),
        ("stale_v211_e5_70p83", r"\b70\.83%"),
        ("stale_v211_e6_73p66", r"\b73\.66%"),
        ("stale_v220_atg_67p21", r"\b67\.21%"),
        ("stale_v220_atg_70p07", r"\b70\.07%"),
        ("stale_range_63_67", r"\b63[\u2013-]67\b"),
        ("stale_v170", r"\bv1\.7\.0\b"),
        ("stale_v171", r"\bv1\.7\.1\b"),
        ("stale_v172", r"\bv1\.7\.2\b"),
        ("stale_v173", r"\bv1\.7\.3\b"),
        ("stale_v174", r"\bv1\.7\.4\b"),
        ("stale_v175", r"\bv1\.7\.5\b"),
        ("stale_v176", r"\bv1\.7\.6\b"),
        ("stale_v177", r"\bv1\.7\.7\b"),
        ("stale_v180", r"\bv1\.8\.0\b"),
        ("stale_v190", r"\bv1\.9\.0\b"),
        ("stale_v1100", r"\bv1\.10\.0\b"),
        ("stale_v1110", r"\bv1\.11\.0\b"),
        ("stale_v1120", r"\bv1\.12\.0\b"),
        ("stale_v1130", r"\bv1\.13\.0\b"),
        ("stale_wave_v1140", r"\bWave(?:\s+Verifier)?\s+v1\.14\.0\b"),
        ("stale_v1150", r"\bv1\.15\.0\b"),
        ("stale_v260", r"\bv2\.6\.0\b"),
        ("stale_v270", r"\bv2\.7\.0\b"),
        ("stale_v280", r"\bv2\.8\.0\b"),
        ("stale_v290", r"\bv2\.9\.0\b"),
        ("stale_v2100", r"\bv2\.10\.0\b"),
        ("stale_v2110", r"\bv2\.11\.0\b"),
        ("stale_v2120", r"\bv2\.12\.0\b"),
        ("stale_v2130", r"\bv2\.13\.0\b"),
        ("stale_19_of_19", r"\b19/19\b"),
        ("stale_20_of_20", r"\b20/20\b"),
        ("stale_21_of_21", r"\b21/21\b"),
        ("stale_22_of_22", r"\b22/22\b"),
        ("stale_23_of_23", r"\b23/23\b"),
        ("stale_24_of_24_selftest", r"\b24/24\s+(?:fail-closed\s+)?(?:self-test|PASS|WS7|Wave)"),
        ("stale_25_of_25", r"\b25/25\b"),
        ("stale_26_of_26", r"\b26/26\b"),
        ("stale_wave_t24", r"\bWAVE-T24\b"),
        ("stale_wave_t25", r"\bWAVE-T25\b"),
        ("stale_wave_t26", r"\bWAVE-T26\b"),
        ("stale_wave_t27", r"\bWAVE-T27\b"),
        ("stale_line_8841", r":8841\b"),
        ("primary_register_overclaim", r"\bPrimary-Register\b"),
        ("ensembl_rest_liftover", r"\bEnsembl\s+REST\b"),
        ("stale_double_rounded_0p9802", r"\b0\.9802\b"),
        ("stale_double_rounded_65p41", r"\[65\.41,|\b65\.41%"),
        ("zero_cross_activation_overclaim", r"\bzero\s+cross[- ]activation\b"),
        ("premature_zfn_validated", r"\bZFN-validated\b"),
        ("unqualified_remain_in_force_2033", r"remain\s+in\s+force\s+until\s+late\s+2033"),
        ("stale_0p7707", r"\b0\.7707\b"),
        ("stale_0p7705", r"\b0\.7705\b"),
        ("stale_688p7736", r"\b688\.7736\b"),
        ("stale_688p7739", r"\b688\.7739\b"),
        ("stale_689p5443", r"\b689\.5443\b"),
        ("stale_219p72", r"\b219\.72\b"),
        ("stale_224p73", r"\b224\.73\b"),
        ("stale_ambient_cruise_90p97", r"89\.56[\u2013\-]90\.97|\b90\.97\b"),
        ("stale_us_siblings", r"\bUS\s+siblings\b"),
        ("non_native_total_cells_n", r"\btotal_cells_n\b"),
        ("overclaim_20_published_a1_claims", r"20\s+published\s+A1\s+claims"),
        ("overclaim_pending_across_27_claims", r"pending\s+across\s+27\s+claims"),
        ("oq012_restricted_in_de_paren", r"decision-eligible\s+branch\s*\(\s*`?oq012_clonogenic_regrowth_pass"),
        ("oq012_restricted_to_de", r"`?oq012_clonogenic_regrowth_pass`?[^\n]{0,120}(?:strictly\s+)?(?:restricted|applies?\s+only|limited)\s+to\s+(?:the\s+)?decision-eligible\s+branch"),
        ("invalid_only_if_both_marginal", r"ONLY\s+IF\s+both\s+marginal"),
        ("invalid_requires_each_marginal_95", r"requires\s+each\s+marginal\s+to\s+achieve\s+at\s+least\s+95%"),
        ("stale_pre_r9_ground_status", re.escape(LEGACY_PRE_R9_WS6_GROUND_STATUS)),
        ("stale_r9_ground_status", re.escape(LEGACY_R9_WS6_GROUND_STATUS)),
        ("stale_r9_ground_waveform_scope", re.escape(LEGACY_R9_WS6_GROUND_WAVEFORM_SCOPE)),
        ("stale_r9_flight_convergence", re.escape(LEGACY_R9_WS6_FLIGHT_CONVERGENCE_STATUS)),
        ("stale_r11_placement_scope", re.escape(LEGACY_R11_WS6_PLACEMENT_GEOMETRY_SCOPE)),
        ("mixed_sign_760_minus", r"760(?:\.0)?\s*[\-\u2212]\s*(?:ΔP|delta_P|85\.9)"),
        ("all_pending_claims_overclaim", r"\ball\s+pending\s+claims\b"),
        ("forbidden_decimal_0p0001", r"0\.000" + "1"),
        ("withdrawn_48p05_ml", r">=\s*48\.05\s*mL"),
        ("counsel_confirmed", "counsel" + "-confirmed"),
        ("fabricated_e4_ae_72p29", r"\b72\.29%"),
        ("fabricated_e6_ae_73p65", r"\b73\.65%"),
        ("fabricated_po2_25p85", r"\b25\.85\b"),
        ("fabricated_po2_37p67", r"\b37\.67\b"),
        ("wrong_switch2_casp9", r"\bCasp9\b"),
        ("unverified_g28a_date", r"\b2026-06-30\b"),
        ("internal_review_tag_1", r"\b" + "So" + "l" + r"\b|" + "SO" + "L-R"),
        ("internal_review_tag_2", r"\b" + "Ast" + "ra" + r"\b|" + "AST" + "RA-R"),
        ("internal_review_tag_3", r"\b" + "Bo" + "x-2" + r"\b|" + "BO" + "X2-"),
        ("internal_review_tag_4", r"\b" + "Gem" + r"ini\s+" + "Ne" + "on" + r"\b|\b" + "Op" + "us" + r"\b"),
        ("unverified_live_modal_claim", r"reconciled against live Modal billing"),
        ("unverified_zero_active_gpus_claim", r"0`?\s+active GPUs"),
        ("invalid_verify_only_flag", re.escape(INVALID_VERIFY_ONLY_FLAG)),
        ("unresolved_queued_status", r"\bqueued\b"),
    )
    ci_labels = {
        "stale_wave_v1140",
        "primary_register_overclaim",
        "ensembl_rest_liftover",
        "zero_cross_activation_overclaim",
        "premature_zfn_validated",
        "unqualified_remain_in_force_2033",
        "all_pending_claims_overclaim",
        "mixed_sign_760_minus",
        "stale_us_siblings",
        "overclaim_20_published_a1_claims",
        "overclaim_pending_across_27_claims",
        "oq012_restricted_in_de_paren",
        "oq012_restricted_to_de",
        "stale_24_of_24_selftest",
        "invalid_only_if_both_marginal",
        "invalid_requires_each_marginal_95",
    }
    for lbl, pat in forbidden_tokens:
        require(
            re.search(pat, brief_text, re.I if lbl in ci_labels else 0) is None,
            f"MORNING_BRIEF_FACTUAL_BUG:{lbl}",
        )
    require(
        US11788101_ADJUSTED_QUALIFIER_RE.search(brief_text) is None,
        "MORNING_BRIEF_FACTUAL_BUG:us11788101b2_adjusted_expiration_qualifier",
    )

    # Forbid withdrawn Het-v2 numbers (64.17% / 67.22%) as claimed headlines anywhere outside explicit withdrawn-comparator disclaimers
    for ln in lines:
        if "64.17%" in ln or "67.22%" in ln:
            low_ln = ln.lower()
            require(
                not ln.lstrip().startswith("|"),
                f"MORNING_BRIEF_STALE_CLAIMED_HEADLINE_IN_TABLE:{ln!r}",
            )
            require(
                "withdrawn" in low_ln
                and any(k in low_ln for k in ("zero", "segregated", "outside headlines", "claimed_in_iip0073_0076 = false")),
                f"MORNING_BRIEF_UNSEGREGATED_WITHDRAWN_COMPARATOR:{ln!r}",
            )

    earned = w7_doc["earned_track2_v2_iip0073_0076"]
    bw = earned["baselines_and_hardware_waterfall"]
    t1_sc = earned["frozen_deliverable_earned_core_3arm"]["scenarios"]
    t1_se = earned["frozen_deliverable_earned_core_3arm"]["sensitivities"]
    t2_sc = earned["conditional_staged_follow_on_5arm"]["scenarios"]
    t2_se = earned["conditional_staged_follow_on_5arm"]["sensitivities"]

    def _p2(container: Mapping[str, Any], code: str, phi: str, field: str = "modular_pct") -> str:
        return f"{float(container[code]['model_1b_central'][phi][field]):.2f}%"

    # Parse Section 1 Markdown table row by row and enforce exact cell-level WS7 v2.13.0 binding
    m_sec1 = re.search(r"## 1\.[\s\S]*?(?=\n## 2\.|\Z)", brief_text)
    require(m_sec1 is not None, "MORNING_BRIEF_MISSING_SECTION_1")
    sec1_text = m_sec1.group(0) if m_sec1 is not None else ""
    table_rows: list[list[str]] = []
    for ln in sec1_text.splitlines():
        s = ln.strip()
        if not s.startswith("|"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if len(cells) != 5:
            continue
        if cells[0].startswith(":---") or cells[0].startswith("---") or "Tier / Scenario" in cells[0]:
            continue
        table_rows.append(cells)

    require(
        len(table_rows) == 7,
        f"MORNING_BRIEF_TABLE_ROW_COUNT_MISMATCH: expected 7 Section-1 data rows, found {len(table_rows)}",
    )

    pct_re = re.compile(r"\d+\.\d{2}%")

    def _row_by_pred(label: str, pred: Any) -> list[str]:
        matched = [r for r in table_rows if pred(r[0])]
        require(len(matched) == 1, f"MORNING_BRIEF_TABLE_ROW_MISSING_OR_DUPLICATE:{label}")
        return matched[0]

    r_e0 = _row_by_pred("E0 / E0_NoPDL1", lambda c: "E0_NoPDL1" in c)
    require(
        pct_re.findall(r_e0[2]) == [_p2(bw, "E0", "phi_0p50"), _p2(bw, "E0_NoPDL1_PreG48_2R", "phi_0p50")],
        f"MORNING_BRIEF_ROW_E0_PHI050_MISMATCH:{r_e0[2]!r}",
    )
    require(
        pct_re.findall(r_e0[3]) == [_p2(bw, "E0", "phi_0p25"), _p2(bw, "E0_NoPDL1_PreG48_2R", "phi_0p25")],
        f"MORNING_BRIEF_ROW_E0_PHI025_MISMATCH:{r_e0[3]!r}",
    )
    require(
        pct_re.findall(r_e0[4]) == [_p2(bw, "E1a_PlusR2_3Passive", "phi_0p50"), _p2(bw, "E1b_Plus4A_4Route", "phi_0p50")],
        f"MORNING_BRIEF_ROW_E0_SENS_MISMATCH:{r_e0[4]!r}",
    )

    r_t1_e3 = _row_by_pred("Tier-1 E3_Earned_3Arm_Locked_ZD", lambda c: "Tier-1" in c and "E3_Earned_3Arm_Locked_ZD" in c)
    require("Zero-Drug" in r_t1_e3[1], f"MORNING_BRIEF_ROW_T1_E3_DESC_MISMATCH:{r_t1_e3[1]!r}")
    require(
        pct_re.findall(r_t1_e3[2]) == [_p2(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p50"), _p2(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p50", "locked_pct")],
        f"MORNING_BRIEF_ROW_T1_E3_PHI050_MISMATCH:{r_t1_e3[2]!r}",
    )
    require(
        pct_re.findall(r_t1_e3[3]) == [_p2(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p25"), _p2(t1_sc, "E3_Earned_3Arm_Locked_ZD", "phi_0p25", "locked_pct")],
        f"MORNING_BRIEF_ROW_T1_E3_PHI025_MISMATCH:{r_t1_e3[3]!r}",
    )
    require(
        pct_re.findall(r_t1_e3[4])
        == [
            _p2(t1_se, "E3_Earned_2Arm_noX_ZD", "phi_0p50"),
            _p2(t1_se, "E3_Earned_2Arm_noX_ZD", "phi_0p25"),
            _p2(t1_se, "E3_Earned_3Arm_PostG48_AlloR4_ZD", "phi_0p50"),
        ],
        f"MORNING_BRIEF_ROW_T1_E3_SENS_MISMATCH:{r_t1_e3[4]!r}",
    )

    r_t1_e5 = _row_by_pred("Tier-1 E5_Earned_G28A_3Arm_ZD", lambda c: "Tier-1" in c and "E5_Earned_G28A_3Arm_ZD" in c)
    require(
        pct_re.findall(r_t1_e5[2]) == [_p2(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p50"), _p2(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p50", "locked_pct")],
        f"MORNING_BRIEF_ROW_T1_E5_PHI050_MISMATCH:{r_t1_e5[2]!r}",
    )
    require(
        pct_re.findall(r_t1_e5[3]) == [_p2(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p25"), _p2(t1_sc, "E5_Earned_G28A_3Arm_ZD", "phi_0p25", "locked_pct")],
        f"MORNING_BRIEF_ROW_T1_E5_PHI025_MISMATCH:{r_t1_e5[3]!r}",
    )

    r_t1_atg = _row_by_pred("Tier-1 E4 / E6 (MELD-ATG)", lambda c: "Tier-1" in c and "E4" in c and "E6" in c and "MELD-ATG" in c)
    require(
        pct_re.findall(r_t1_atg[2]) == [_p2(t1_sc, "E4_Earned_3Arm_Locked_ATG", "phi_0p50"), _p2(t1_sc, "E6_Earned_G28A_3Arm_ATG", "phi_0p50")],
        f"MORNING_BRIEF_ROW_T1_ATG_PHI050_MISMATCH:{r_t1_atg[2]!r}",
    )
    require(
        pct_re.findall(r_t1_atg[3]) == [_p2(t1_sc, "E4_Earned_3Arm_Locked_ATG", "phi_0p25"), _p2(t1_sc, "E6_Earned_G28A_3Arm_ATG", "phi_0p25")],
        f"MORNING_BRIEF_ROW_T1_ATG_PHI025_MISMATCH:{r_t1_atg[3]!r}",
    )
    require(
        pct_re.findall(r_t1_atg[4])
        == [
            _p2(t1_se, "E4_AE_Downside_3Arm_ATG", "phi_0p50"),
            _p2(t1_se, "E6_AE_Downside_3Arm_ATG", "phi_0p50"),
            _p2(t1_se, "E4_AE_Downside_3Arm_ATG", "phi_0p25"),
            _p2(t1_se, "E6_AE_Downside_3Arm_ATG", "phi_0p25"),
        ],
        f"MORNING_BRIEF_ROW_T1_ATG_AE_MISMATCH:{r_t1_atg[4]!r}",
    )

    r_t2_e3 = _row_by_pred("Tier-2 E3_Staged_5Arm_FollowOn_ZD", lambda c: "Tier-2" in c and "E3_Staged_5Arm_FollowOn_ZD" in c)
    require("Zero-Drug" in r_t2_e3[1], f"MORNING_BRIEF_ROW_T2_E3_DESC_MISMATCH:{r_t2_e3[1]!r}")
    require(
        pct_re.findall(r_t2_e3[2]) == [_p2(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p50"), _p2(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p50", "locked_pct")],
        f"MORNING_BRIEF_ROW_T2_E3_PHI050_MISMATCH:{r_t2_e3[2]!r}",
    )
    require(
        pct_re.findall(r_t2_e3[3]) == [_p2(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p25"), _p2(t2_sc, "E3_Staged_5Arm_FollowOn_ZD", "phi_0p25", "locked_pct")],
        f"MORNING_BRIEF_ROW_T2_E3_PHI025_MISMATCH:{r_t2_e3[3]!r}",
    )
    require(
        pct_re.findall(r_t2_e3[4]) == [_p2(t2_se, "E3_Staged_4Arm_noX_ZD", "phi_0p50")],
        f"MORNING_BRIEF_ROW_T2_E3_SENS_MISMATCH:{r_t2_e3[4]!r}",
    )

    r_t2_e5 = _row_by_pred("Tier-2 E5_Staged_G28A_EligOnly_5Arm_ZD", lambda c: "Tier-2" in c and "E5_Staged_G28A_EligOnly_5Arm_ZD" in c)
    require(
        pct_re.findall(r_t2_e5[2]) == [_p2(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p50"), _p2(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p50", "locked_pct")],
        f"MORNING_BRIEF_ROW_T2_E5_PHI050_MISMATCH:{r_t2_e5[2]!r}",
    )
    require(
        pct_re.findall(r_t2_e5[3]) == [_p2(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p25"), _p2(t2_sc, "E5_Staged_G28A_EligOnly_5Arm_ZD", "phi_0p25", "locked_pct")],
        f"MORNING_BRIEF_ROW_T2_E5_PHI025_MISMATCH:{r_t2_e5[3]!r}",
    )

    r_t2_atg = _row_by_pred("Tier-2 E4 / E6 (MELD-ATG)", lambda c: "Tier-2" in c and "E4" in c and "E6" in c and "MELD-ATG" in c)
    require(
        pct_re.findall(r_t2_atg[2]) == [_p2(t2_sc, "E4_Staged_5Arm_FollowOn_ATG", "phi_0p50"), _p2(t2_sc, "E6_Staged_G28A_EligOnly_5Arm_ATG", "phi_0p50")],
        f"MORNING_BRIEF_ROW_T2_ATG_PHI050_MISMATCH:{r_t2_atg[2]!r}",
    )
    require(
        pct_re.findall(r_t2_atg[3]) == [_p2(t2_sc, "E4_Staged_5Arm_FollowOn_ATG", "phi_0p25"), _p2(t2_sc, "E6_Staged_G28A_EligOnly_5Arm_ATG", "phi_0p25")],
        f"MORNING_BRIEF_ROW_T2_ATG_PHI025_MISMATCH:{r_t2_atg[3]!r}",
    )
    require(
        pct_re.findall(r_t2_atg[4])
        == [
            _p2(t2_se, "E4_AE_Downside_5Arm_ATG", "phi_0p50"),
            _p2(t2_se, "E6_AE_Downside_5Arm_ATG", "phi_0p50"),
            _p2(t2_se, "E4_AE_Downside_5Arm_ATG", "phi_0p25"),
            _p2(t2_se, "E6_AE_Downside_5Arm_ATG", "phi_0p25"),
        ],
        f"MORNING_BRIEF_ROW_T2_ATG_AE_MISMATCH:{r_t2_atg[4]!r}",
    )

    required_tokens: tuple[str, ...] = (
        "73.52%",
        "54.12%",
        "50.78%",
        "26.9961%",
        "0.000000 pp",
        "OpenFokI-Het-v1",
        "US_HELD_US10975393B2_US11827900B2",
        "Kyoto/CiRA",
        "No Open-C HLA-C licence assumption (FTO-14). Kyoto/CiRA reprogramming and source-line review (FTO-07) stays open under Gate 46 (2-Arm No-X)",
        "13.58",
        "64.0\u201365.0",
        "<= 800 m",
        "CANDIDATE_LEAD_HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_05_PRESSURE_ENVELOPE",
        EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION,
        EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS,
        EXPECTED_WS6_GROUND_WAVEFORM_SCOPE,
        EXPECTED_WS6_GROUND_STATUS,
        EXPECTED_WS6_PO2_EXTREMA_PRECISION,
        EXPECTED_HARVARD_GSIS_CLASSIFICATION,
        "US12559867B2",
        EXPECTED_US12559867B2_HOLD_STATUS,
        EXPECTED_G48_07_INDIRECT_DENOM_HOLD,
        "Fixture 103",
        "Fixture 104",
        "WO2018039448A1",
        "US20240092844A1",
        "93.3488%",
        "2034-10-14",
        "14.43710",
        "13.14615",
        "4.0426",
        "685.5018",
        "689.5444",
        "163.531",
        "160.437",
        "162.166",
        "224.09",
        "228.91",
        "P_atm(t) = P_start +",
        "oq012_clonogenic_regrowth_pass",
        "silent-state denominator",
        "Miettinen\u2013Nurminen",
        "Newcombe\u2013Wilson",
        "-0.01017715%",
        "-0.00705217%",
        "-0.13306089%",
        "-0.13876768%",
        EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED,
        EXPECTED_WS7_THYMOGLOBULINE_REGIMEN_ID,
        EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW,
        "54.89",
        "56.30",
        "61.71",
        "US12049645B2",
        "Claim 13",
        "EP4194548B1",
        EXPECTED_EP4194548B1_HOLD_STATUS,
        "pre_ap1903_lineage_input_cells_n",
        ":7735",
        ":7942",
        ":15852",
        EXPECTED_US20240092844A1_R11_HOLD_STATUS,
        "190%",
        "<= $38.761059",
        "<= $38.7611",
        ">= $0.077641",
        ">= $0.0776",
        "$38.8387",
        "revCASP3",
        "GY-041",
        "27/27",
        "28/28",
        "WS7-T20",
        "WS7-T21",
        "WS7-T22",
        "WS7-T23",
        "WS7-T24",
        "WS7-T25",
        "WS7-T26",
        "WS7-T27",
        "WAVE-T28",
        "v1.14.0",
        "v1.7.8",
        "v1.16.0",
        "v2.14.0",
        "ws6_v178_submicron_swelled_probe_verified",
        "single_round_unrounded_deltas_and_strassen_verified",
        "80.05",
        "2.9988593",
        "2.9994522",
        "UCSC LiftOver",
        "1e-18",
        "EP3138910",
        "0.9801",
        "[65.40, 71.82]",
        "private_upstream_foldin",
        EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE,
        "62.901640",
        "63.336543",
        "0.434903",
        "63.538205",
        "63.985843",
        "0.447638",
        "65.129813",
        "65.557516",
        "0.427703",
        "E6_AE_Downside_5Arm_ATG",
        ":8948",
        "72.476847",
        "73.223551",
        "44.858390",
        "44.795510",
        "0.062880",
        "0.075361",
        "89.549395",
        "90.475645",
        "73.950605",
        "73.024355",
        "0.926250",
        EXPECTED_WS6_SLAB_THICKNESS_SCOPE,
        "2.9976758",
        "2.9982681",
        "3.0236596",
        "3.0232520",
        "3.1233891",
        "3.1228950",
        "n2_equilibration_tau_assumption_min",
        "14.5124",
        "4.38",
        "EP3474911B1",
        "formula (VI)",
        "aryl-amino",
        ":4357",
        ":4448",
        "method_route_avoidance_establishes_product_claim_13_non_coverage",
        EXPECTED_GATE5_MISSING_DENOM_HOLD,
        ":4497",
        ":4507",
        EXPECTED_GATE0V_STANDALONE_UNREG_HOLD,
        EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD,
        ":6085",
        ":6200",
        ":3738",
        "<= 2.0%",
        "anticipated_expiration",
        "2037-03-29",
        "PMAIP1_KD",
        "CRISPRi",
        ":4464",
        ":4576",
        ":5367",
        "wetlab_contract.py",
        "UCN0646",
        "UNC0646",
        EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION,
        "3.0000877",
        "2.9995214",
        "descent-plus-post-landing",
        "2037-11-13",
        "2037-08-24",
        "University of Toronto",
        "New York University",
        "US20250191685A1",
        "--verify-public-bundle",
        "RENDER_EXEMPT_DOCS",
        "scripts/render_documentation.py",
        EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE,
        EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE,
        EXPECTED_WS6_OFF_CENTER_SIZING_STATUS,
        EXPECTED_OSH2B_3SITE_HOLD_STATUS,
        EXPECTED_ICASP8_EFFECTOR_HOLD_STATUS,
        EXPECTED_G49_03_STAGE0_HOLD_STATUS,
        EXPECTED_G49_03_SNV_HOLD_STATUS,
        EXPECTED_EP2225331B1_HOLD_STATUS,
        EXPECTED_JP7900832B2_HOLD_STATUS,
        EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
        "US5705583A",
        "[0.5, 260.0] mmHg",
        "CDK1_300",
        "FAIL_HARD_STOP",
        "vk >= 1",
        "caspase-3/9 < 5.0",
        "NKCALM",
        "JP7900832B2",
        "+2.5",
        "0.952",
        "0.945",
        "0.935",
        "c4_u_nonO2",
        "c4_u_base",
        "evaluate_gate0v_composite_release.py",
    )
    for tok in required_tokens:
        require(tok in brief_text, f"MORNING_BRIEF_MISSING_REQUIRED_FACT:{tok!r}")
    _audit_no_unconstrained_monotonic_ground_wording(brief_text, "MORNING_EXECUTIVE_BRIEF.md")
    audit_g48_07_universal_adverse_hard_stop_guard({"MORNING_EXECUTIVE_BRIEF.md": brief_text})
    audit_no_blanket_ip_clearance_language({"MORNING_EXECUTIVE_BRIEF.md": brief_text})
    audit_billing_inequality_discipline({"MORNING_EXECUTIVE_BRIEF.md": brief_text})
    if check_receipt_hashes is not None:
        exp_portable, exp_file = check_receipt_hashes
        require("PENDING_FINAL_GENERATION" not in brief_text, "MORNING_BRIEF_UNRESOLVED_PENDING_HASH")
        require(
            re.search(r"pending\s+Wave\s+\d+D", brief_text, re.I) is None,
            "MORNING_BRIEF_UNRESOLVED_PENDING_WAVE_TOKEN",
        )
        require("28/28" in brief_text, "MORNING_BRIEF_MISSING_28_OF_28_SELF_TESTS_PASS")
        require(exp_portable in brief_text, f"MORNING_BRIEF_STALE_PORTABLE_SHA256:{exp_portable}")
        require(exp_file in brief_text, f"MORNING_BRIEF_STALE_FILE_SHA256:{exp_file}")


def run_gate_w10_self_tests(
    *,
    foki_wt_seq: str,
    foki_v1_l_seq: str,
    foki_v1_r_seq: str,
    foki_v2_r_seq: str,
    w7_doc: Mapping[str, Any],
    ws6_doc: Mapping[str, Any],
    ws3_public_doc: Mapping[str, Any],
    website_spec_text: str,
    pubmed_records: Mapping[str, Mapping[str, Any]],
    ground_truth_hashes: Mapping[str, Sequence[str]],
    iip73_text: str,
    iip74_text: str,
    iip75_text: str,
    iip76_text: str,
    dec155_156_text: str,
    dec157_158_text: str,
    ws7_report_text: str,
    gy041_text: str,
    brief_text: str | None = None,
    ws4_t3_report_text: str | None = None,
    ws1_constraints_doc: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    cases: list[dict[str, Any]] = []

    def _expect_raises(fn: Any, expected_exc: tuple[type[BaseException], ...], label: str) -> str:
        try:
            fn()
        except expected_exc as exc:
            return str(exc)
        raise RuntimeError(f"SELF_TEST_FAILED_TO_REJECT:{label}")

    # WAVE-T01: Public Rule C3 modality/field & JSON-schema scanner (ZERO protected-derived hashes!)
    t01_injections = (
        "_".join(("RNA", "SEQ")),
        "_".join(("ag2", "raw")),
        "_".join(("alphagenome", "score")),
        "_".join(("splice", "site", "delta")),
        "_".join(("rna", "seq", "log2fc")),
        "_".join(("cage", "delta")),
        "_".join(("dnase", "delta")),
        "_".join(("atac", "delta")),
        "_".join(("CHIP", "HISTONE")),
        "_".join(("contact", "map", "delta")),
        "_".join(("raw", "alphagenome", "predictions")),
        "max |" + "LFC" + "|",
    )
    for tok in t01_injections:
        hits = scan_rule_c3_leaks(f"Injected AG2 field {tok} in public file.", "synthetic.md")
        require(len(hits) >= 1, f"WAVE-T01 failed to catch injected Rule C3 field: {tok!r}")
    clean_s91 = "OSH-1 chr20:23,247,556 80 bp insulator phastCons100way mean 0.0147 ChIP-seq/DNase-seq 0 WO2015138852 hits 37/37 Table 2 cleared."
    require(len(scan_rule_c3_leaks(clean_s91, "clean.md")) == 0, "WAVE-T01 false positive on clean Section 9.1 text")
    require(audit_ws3_public_json_rule_c3_schema(ws3_public_doc)["forbidden_ag2_json_keys_found"] == 0, "WAVE-T01 clean WS3 public JSON failed")
    bad_ws3_pub = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_pub["safe_harbors"]["OSH-1"]["_".join(("alphagenome", "score"))] = 0.42
    _expect_raises(lambda: audit_ws3_public_json_rule_c3_schema(bad_ws3_pub), (RuntimeError,), "WAVE-T01_bad_json_key")
    cases.append({"test_id": "WAVE-T01", "passed": True, "summary": "Public Rule C3 modality/field & JSON-schema scanner (0 protected-derived hashes) rejected all 12 AG2 injections + bad JSON key and passed clean public metadata"})

    # WAVE-T02: Export LEAKS scanner catches local paths, file URI, secrets, CGNAT IP, & salted surname guard & passes clean relative text
    inj_local_path = "/".join(("", "Users", "alice", "private", "doc.json"))
    inj_file_uri = "://".join(("file", "/tmp/example.md"))
    inj_sk = "-".join(("sk", "ant", "synthetic01234567890123456789"))
    inj_gh = "_".join(("ghp", "synthetic012345678901234567890123456"))
    inj_aiza = "".join(("AI", "zaSySyntheticKey0123456789"))
    syn_guard = ((9, _salted_guard_digest16("synthname")),)
    require(len(scan_export_leaks(f"path={inj_local_path}", "synthetic.md")) >= 1, "WAVE-T02 failed to catch local path injection")
    require(len(scan_export_leaks(f"uri={inj_file_uri}", "synthetic.md")) >= 1, "WAVE-T02 failed to catch URI injection")
    require(len(scan_export_leaks(f"tok={inj_sk}", "synthetic.md")) >= 1, "WAVE-T02 failed to catch Anthropic secret prefix")
    require(len(scan_export_leaks(f"tok={inj_gh}", "synthetic.md")) >= 1, "WAVE-T02 failed to catch GitHub secret prefix")
    require(len(scan_export_leaks(f"tok={inj_aiza}", "synthetic.md")) >= 1, "WAVE-T02 failed to catch Google API secret prefix")
    require(
        len(scan_export_leaks("Author: userSynthName here.", "synthetic.md", extra_guard_specs=syn_guard)) >= 1,
        "WAVE-T02 failed to catch compound salted surname guard",
    )
    require(len(scan_export_leaks("ws7_portfolio_verifier/ws7_open80_receipt.json", "clean.md")) == 0, "WAVE-T02 false positive on repo-relative path")
    cases.append({"test_id": "WAVE-T02", "passed": True, "summary": "Export leak scanner rejected local path, URI scheme, API secret prefixes, and compound salted surname guard, and passed clean repo-relative path"})

    # WAVE-T03: LF-only check rejects CRLF injection & passes LF bytes
    _expect_raises(
        lambda: check_lf_only_utf8(b"line1\r\nline2\n", "synthetic.md"),
        (RuntimeError,),
        "WAVE-T03_CRLF",
    )
    require(check_lf_only_utf8(b"line1\nline2\n", "clean.md") == "line1\nline2\n", "WAVE-T03 failed on clean LF bytes")
    cases.append({"test_id": "WAVE-T03", "passed": True, "summary": "LF-only UTF-8 validator rejected CRLF bytes and passed LF bytes"})

    # WAVE-T04: Governance ID de-collision rejects staged collisions AND validates installed mode presence
    base_kwargs: dict[str, Any] = {
        "mode": "staged",
        "live_max_iip": 72,
        "live_max_dec": 154,
        "live_max_gate": 46,
        "live_max_gy": 40,
        "live_max_offgrid_guard": 29,
        "proposed_iips": (73, 74, 75, 76),
        "proposed_decs": (155, 156, 157, 158),
        "proposed_gates": (47, 48, 49, 50),
        "proposed_gys": (41,),
        "proposed_offgrid_guards": (30,),
    }
    require(check_governance_id_decollision(**base_kwargs)["zero_collision_verified"] is True, "WAVE-T04 staged baseline failed")
    for field, bad_val in (
        ("proposed_iips", (72, 73)),
        ("proposed_decs", (154, 155)),
        ("proposed_gates", (46, 47)),
        ("proposed_gys", (40,)),
        ("proposed_offgrid_guards", (29,)),
    ):
        bad_kw = dict(base_kwargs)
        bad_kw[field] = bad_val
        _expect_raises(lambda kw=bad_kw: check_governance_id_decollision(**kw), (RuntimeError,), f"WAVE-T04_{field}")
    inst_ok = check_governance_id_decollision(
        mode="installed",
        live_max_iip=76,
        live_max_dec=158,
        live_max_gate=50,
        live_max_gy=41,
        live_max_offgrid_guard=30,
        proposed_iips=(73, 74, 75, 76),
        proposed_decs=(155, 156, 157, 158),
        proposed_gates=(47, 48, 49, 50),
        proposed_gys=(41,),
        proposed_offgrid_guards=(30,),
        live_iip_set={72, 73, 74, 75, 76},
        live_dec_set={154, 155, 156, 157, 158},
        live_gate_set={46, 47, 48, 49, 50},
        live_gy_set={40, 41},
        live_offgrid_set={29, 30},
        installed_iip_doc_counts={72: 1, 73: 1, 74: 1, 75: 1, 76: 1},
        installed_dec_heading_counts={154: 1, 155: 1, 156: 1, 157: 1, 158: 1},
    )
    require(inst_ok["zero_collision_verified"] is True and inst_ok["mode"] == "installed", "WAVE-T04 installed baseline failed")
    for bad_label, extra_kw in (
        ("missing_iip76_set", {"live_iip_set": {73, 74, 75}}),
        ("dup_iip73_doc", {"installed_iip_doc_counts": {73: 2, 74: 1, 75: 1, 76: 1}}),
        ("dup_dec155_hdr", {"installed_dec_heading_counts": {155: 2, 156: 1, 157: 1, 158: 1}}),
    ):
        inst_bad: dict[str, Any] = {
            "mode": "installed",
            "live_max_iip": 76,
            "live_max_dec": 158,
            "live_max_gate": 50,
            "live_max_gy": 41,
            "live_max_offgrid_guard": 30,
            "proposed_iips": (73, 74, 75, 76),
            "proposed_decs": (155, 156, 157, 158),
            "proposed_gates": (47, 48, 49, 50),
            "proposed_gys": (41,),
            "proposed_offgrid_guards": (30,),
            "live_iip_set": {73, 74, 75, 76},
            "live_dec_set": {155, 156, 157, 158},
            "live_gate_set": {47, 48, 49, 50},
            "live_gy_set": {41},
            "live_offgrid_set": {30},
            "installed_iip_doc_counts": {73: 1, 74: 1, 75: 1, 76: 1},
            "installed_dec_heading_counts": {155: 1, 156: 1, 157: 1, 158: 1},
        }
        inst_bad.update(extra_kw)
        _expect_raises(lambda kw=inst_bad: check_governance_id_decollision(**kw), (RuntimeError,), f"WAVE-T04_installed_{bad_label}")
    cases.append({"test_id": "WAVE-T04", "passed": True, "summary": "Governance ID de-collision rejected staged collisions and installed-mode missing/duplicate IIP docs & DEC headings"})

    # WAVE-T05: FokI FTO auditor rejects Sangamo '790 residues, '393/'900 Claim 1 (Q531R, S446D), AND catalytic triad; passes Het-v1 L & R
    idx_486 = 486 - FOKI_START_RESIDUE
    idx_450 = 450 - FOKI_START_RESIDUE
    idx_446 = 446 - FOKI_START_RESIDUE
    mut_486 = foki_wt_seq[:idx_486] + ("A" if foki_wt_seq[idx_486] != "A" else "G") + foki_wt_seq[idx_486 + 1 :]
    mut_450 = foki_wt_seq[:idx_450] + ("A" if foki_wt_seq[idx_450] != "A" else "G") + foki_wt_seq[idx_450 + 1 :]
    mut_s446d = foki_wt_seq[:idx_446] + "D" + foki_wt_seq[idx_446 + 1 :]
    _expect_raises(lambda: audit_foki_fto_positions(foki_wt_seq, mut_486), (RuntimeError,), "WAVE-T05_790_486")
    _expect_raises(lambda: audit_foki_fto_positions(foki_wt_seq, mut_450), (RuntimeError,), "WAVE-T05_triad_450")
    _expect_raises(lambda: audit_foki_fto_positions(foki_wt_seq, foki_v2_r_seq, enforce_zero_393_900=True), (RuntimeError,), "WAVE-T05_393_Q531R")
    _expect_raises(lambda: audit_foki_fto_positions(foki_wt_seq, mut_s446d, enforce_zero_393_900=True), (RuntimeError,), "WAVE-T05_393_S446D")
    v1_l_res = audit_foki_fto_positions(foki_wt_seq, foki_v1_l_seq, enforce_zero_393_900=True)
    v1_r_res = audit_foki_fto_positions(foki_wt_seq, foki_v1_r_seq, enforce_zero_393_900=True)
    require(
        v1_l_res["sangamo_790_overlap_count"] == 0 and v1_l_res["us10975393_us11827900_claim1_overlap_count"] == 0
        and v1_r_res["sangamo_790_overlap_count"] == 0 and v1_r_res["us10975393_us11827900_claim1_overlap_count"] == 0,
        "WAVE-T05 clean OpenFokI-Het-v1 L/R failed",
    )
    cases.append({"test_id": "WAVE-T05", "passed": True, "summary": "FokI FTO auditor rejected Sangamo '790 (486), '393/'900 Claim 1 (Q531R, S446D), and catalytic triad (450), and passed OpenFokI-Het-v1 L/R (0/8 & 0/33)"})

    # WAVE-T06: WS7 v2.13.0 Earned-Only zero-credit auditor rejects c3=0.955, claimed Wave-3, Gate 28-A Arm-Z H1 leak, Het-v2 in earned arm, claimed Het-v2 comparator, generic ATG regimen, GY-041 blocked count/normalized tamper, explicit allele-occupancy & WS7-T20 uniform 4-site completeness flags False, WS7-T21 closed arm-key schema/count tamper, WS7-T22 unique-route/governed-bank-construct flags False, WS7-T23/T24/T25/T26 stage-specific/post-G48 route, WS6 parameter/provenance/alias, Gate 28-A shared-gate dependence, non-Boolean H4, & coupled earned_policy_mode flags False, WS6 v1.7.7 cruise/post-cruise/lateral-origin/slab/tau_n2 propagation tamper, & bank-registry/3-site hold regressions
    bad_c3_w7 = copy.deepcopy(dict(w7_doc))
    bad_c3_w7["earned_track2_v2_iip0073_0076"]["frozen_deliverable_earned_core_3arm"]["scenarios"]["E3_Earned_3Arm_Locked_ZD"]["ceilings"]["c3"] = 0.955
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_c3_w7), (RuntimeError,), "WAVE-T06_c3")
    bad_claim_w7 = copy.deepcopy(dict(w7_doc))
    bad_claim_w7["future_wave3_aspirational_biologic_ceilings"]["claimed_in_iip0073_0076"] = True
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_claim_w7), (RuntimeError,), "WAVE-T06_claimed")
    bad_g28_w7 = copy.deepcopy(dict(w7_doc))
    bad_g28_w7["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"]["E5_Staged_G28A_EligOnly_5Arm_ZD"]["arm_marginals"]["Arm-Z-Open-EP"]["h1"] = 0.875
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_g28_w7), (RuntimeError,), "WAVE-T06_g28a_armz_h1_leak")
    bad_ed_w7 = copy.deepcopy(dict(w7_doc))
    bad_ed_w7["earned_track2_v2_iip0073_0076"]["frozen_deliverable_earned_core_3arm"]["scenarios"]["E3_Earned_3Arm_Locked_ZD"]["arm_marginals"]["D-Open-v2"]["declared_constructs"].append("OpenFokI_Het_v2")
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ed_w7), (RuntimeError,), "WAVE-T06_hetv2_in_earned_arm")
    bad_comp_w7 = copy.deepcopy(dict(w7_doc))
    bad_comp_w7["segregated_unclaimed_sensitivities"]["scenarios"]["comp_post_gate49_or_ex_us_hetv2_3arm_zd"]["claimed_in_iip0073_0076"] = True
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_comp_w7), (RuntimeError,), "WAVE-T06_claimed_hetv2_comparator")
    bad_atg_w7 = copy.deepcopy(dict(w7_doc))
    bad_atg_w7["earned_track2_v2_iip0073_0076"]["frozen_deliverable_earned_core_3arm"]["scenarios"]["E4_Earned_3Arm_Locked_ATG"]["drug_regimen"] = "OPTIONAL_1DAY_0P5MGKG_GENERIC_ATG"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_atg_w7), (RuntimeError,), "WAVE-T06_generic_atg_regimen")
    bad_gy91_w7 = copy.deepcopy(dict(w7_doc))
    bad_gy91_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["gy041_blocked_identifier_strings_count"] = 89
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_gy91_w7), (RuntimeError,), "WAVE-T06_gy041_count_89")
    bad_gy85_w7 = copy.deepcopy(dict(w7_doc))
    bad_gy85_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["gy041_blocked_identifier_strings_normalized_count"] = 84
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_gy85_w7), (RuntimeError,), "WAVE-T06_gy041_norm_84")
    bad_reg_w7 = copy.deepcopy(dict(w7_doc))
    bad_reg_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["canonical_bank_identity_registry_enforced"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_reg_w7), (RuntimeError,), "WAVE-T06_bank_registry_false")
    bad_occ_w7 = copy.deepcopy(dict(w7_doc))
    bad_occ_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["explicit_allele_occupancy_type_and_canonical_agreement_verified"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_occ_w7), (RuntimeError,), "WAVE-T06_explicit_allele_occupancy_false")
    bad_unif_w7 = copy.deepcopy(dict(w7_doc))
    bad_unif_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["explicit_allele_occupancy_representation_uniform_4site_completeness_verified"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_unif_w7), (RuntimeError,), "WAVE-T06_uniform_4site_completeness_false")
    bad_closed_flag_w7 = copy.deepcopy(dict(w7_doc))
    bad_closed_flag_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["closed_arm_key_schema_enforced_scoring_and_serialization"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_closed_flag_w7), (RuntimeError,), "WAVE-T06_closed_arm_schema_false")
    bad_closed_cnt_w7 = copy.deepcopy(dict(w7_doc))
    bad_closed_cnt_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["closed_arm_non_occupancy_key_count"] = 31
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_closed_cnt_w7), (RuntimeError,), "WAVE-T06_closed_arm_key_count_31")
    bad_ws6_scope_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_scope_w7["ws6_4a_openv3_ingestion"]["placement_geometry_scope"] = "UNSCOPED"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_scope_w7), (RuntimeError,), "WAVE-T06_ws6_placement_scope_tamper")
    bad_ws6_brush_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_brush_w7["ws6_4a_openv3_ingestion"]["brush_model_parameter_scope"] = "UNSCOPED_BRUSH"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_brush_w7), (RuntimeError,), "WAVE-T06_ws6_brush_scope_tamper")
    bad_ws6_tab_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_tab_w7["ws6_4a_openv3_ingestion"]["tabulated_lookup_range_mmhg"] = [0.5, 700.0]
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_tab_w7), (RuntimeError,), "WAVE-T06_ws6_tabulated_range_tamper")
    bad_ws6_off_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_off_w7["ws6_4a_openv3_ingestion"]["off_center_axial_and_lateral_phase_sizing_status"] = "AUTHORIZED_48P05ML"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_off_w7), (RuntimeError,), "WAVE-T06_ws6_off_center_status_tamper")
    bad_3site_w7 = copy.deepcopy(dict(w7_doc))
    bad_3site_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["unoccupied_osh2b_3site_held_outside_g48_05_verified"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_3site_w7), (RuntimeError,), "WAVE-T06_3site_hold_false")
    bad_route_w7 = copy.deepcopy(dict(w7_doc))
    bad_route_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["unique_route_identity_and_ws6_roster_role_verified"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_route_w7), (RuntimeError,), "WAVE-T06_unique_route_false")
    bad_govbank_w7 = copy.deepcopy(dict(w7_doc))
    bad_govbank_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"]["governed_bank_declared_constructs_consistent_and_replayable"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_govbank_w7), (RuntimeError,), "WAVE-T06_governed_bank_constructs_false")
    bad_ws6_wf_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_wf_w7["ws6_4a_openv3_ingestion"]["ground_pressure_waveform_scope"] = "ALL_MONOTONIC"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_wf_w7), (RuntimeError,), "WAVE-T06_ws6_waveform_scope_tamper")
    bad_ws6_prec_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_prec_w7["ws6_4a_openv3_ingestion"]["po2_extrema_comparison_precision"] = "ROUNDED_3DP"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_prec_w7), (RuntimeError,), "WAVE-T06_ws6_po2_precision_tamper")
    for t23_flag in (
        "ws6_current_schema_completeness_and_conflict_verified",
        "ws6_named_scenario_parameter_binding_and_source_ids_verified",
        "stage_specific_pre_gate_route_declaration_consistent",
        "governed_bank_component_and_route_declarations_consistent",
        "hurdle_probability_vectors_nonnegative_and_bounded_verified",
    ):
        bad_t23_w7 = copy.deepcopy(dict(w7_doc))
        bad_t23_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"][t23_flag] = False
        _expect_raises(lambda bw7=bad_t23_w7: audit_ws7_earned_zero_credit(bw7), (RuntimeError,), f"WAVE-T06_{t23_flag}_false")
    bad_ws6_pin_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_pin_w7["ws6_4a_openv3_ingestion"]["ws6_pinned_results_sha256_verified"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_pin_w7), (RuntimeError,), "WAVE-T06_ws6_pinned_sha_false")
    bad_ws6_cmax_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_cmax_w7["ws6_4a_openv3_ingestion"]["cluster_max_po2_definition"] = "VOXEL_CENTERS_ONLY"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_cmax_w7), (RuntimeError,), "WAVE-T06_ws6_cluster_max_def_tamper")
    for t24_flag in (
        "stage_specific_pre_gate_route_declaration_consistent",
        "ws6_named_scenario_parameter_binding_and_source_ids_verified",
    ):
        bad_t24_w7 = copy.deepcopy(dict(w7_doc))
        bad_t24_w7["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"][t24_flag] = False
        _expect_raises(lambda bw7=bad_t24_w7: audit_ws7_earned_zero_credit(bw7), (RuntimeError,), f"WAVE-T06_{t24_flag}_false")
    bad_ws6_cruise_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_cruise_w7["ws6_4a_openv3_ingestion"]["cruise_phase_extrema_window"] = "FULL_CYCLE_INCLUDING_T0_AND_CLIMB"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_cruise_w7), (RuntimeError,), "WAVE-T06_ws6_cruise_window_tamper")
    bad_ws6_pcp_w7 = copy.deepcopy(dict(w7_doc))
    bad_ws6_pcp_w7["ws6_4a_openv3_ingestion"]["post_cruise_phase_partition"] = "COMBINED_ONLY_UNSEPARATED"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_ws6_pcp_w7), (RuntimeError,), "WAVE-T06_ws6_post_cruise_partition_tamper")
    cases.append({"test_id": "WAVE-T06", "passed": True, "summary": "WS7 v2.13.0 Earned-Only zero-credit auditor rejected c3=0.955, claimed Wave-3, Gate 28-A Arm-Z leak, Het-v2 in earned arm, claimed Het-v2 comparator, generic ATG regimen, GY-041 91/85 tamper, WS7-T20..T26 closed arm-key/unique-route/governed-bank/current-schema-WS6/probability-bounds/stage-specific-pre-gate-route/named-scenario-binding tamper, WS6 v1.7.7 post-cruise-partition/cruise-phase-only/whole-cluster/discrete-linear/pinned-SHA propagation tamper, and bank-registry/3-site hold regressions"})

    # WAVE-T07: Duplicate JSON key parser rejects top-level/nested duplicates, NaN, and Infinity
    _expect_raises(lambda: strict_json_loads('{"a": 1, "a": 2}'), (ValueError,), "WAVE-T07_dup")
    _expect_raises(lambda: strict_json_loads('{"outer": [{"k": 1, "k": 2}]}'), (ValueError,), "WAVE-T07_nested_dup")
    _expect_raises(lambda: strict_json_loads('{"a": NaN}'), (ValueError,), "WAVE-T07_nan")
    _expect_raises(lambda: strict_json_loads('{"a": Infinity}'), (ValueError,), "WAVE-T07_inf")
    require(strict_json_loads('{"a": 1, "b": 2}') == {"a": 1, "b": 2}, "WAVE-T07 clean JSON failed")
    cases.append({"test_id": "WAVE-T07", "passed": True, "summary": "Strict JSON parser rejected top-level/nested duplicate keys, NaN, and Infinity"})

    # WAVE-T08: Receipt tamper verifier rejects modified payload with unchanged portable_payload_sha256
    syn_body = {"schema_version": SCHEMA_VERSION, "gate_count": 10, "passed": True}
    syn_sha = sha256_bytes(canonical_json_bytes(syn_body))
    syn_receipt = dict(syn_body, portable_payload_sha256=syn_sha)
    syn_bytes = render_canonical_receipt_bytes(syn_receipt)
    verify_receipt_payload_integrity(strict_json_loads(syn_bytes), syn_receipt, raw_disk_bytes=syn_bytes)
    tampered_receipt = copy.deepcopy(syn_receipt)
    tampered_receipt["gate_count"] = 9
    _expect_raises(lambda: verify_receipt_payload_integrity(tampered_receipt, syn_receipt), (RuntimeError,), "WAVE-T08_tamper")
    cases.append({"test_id": "WAVE-T08", "passed": True, "summary": "Receipt integrity verifier passed canonical receipt and rejected tampered payload with unchanged digest"})

    # WAVE-T09: Embedded SHA-256 auditor rejects forged 64-hex & uppercase forged abbreviated prefix
    forged_hex = "0123456789abcdef" * 4
    require(forged_hex not in ground_truth_hashes, "WAVE-T09 synthetic forged digest collision")
    _expect_raises(lambda: audit_embedded_sha256s({"forged.md": f"sha256={forged_hex}"}, ground_truth_hashes), (RuntimeError,), "WAVE-T09_forged")
    _expect_raises(lambda: audit_embedded_sha256s({"forged_abbr.md": "sha=DEADBEEF1234...ABCD"}, ground_truth_hashes), (RuntimeError,), "WAVE-T09_forged_upper_abbr")
    valid_sample = EXPECTED_WS7_PORTABLE_SHA256
    require(audit_embedded_sha256s({"valid.md": f"sha256={valid_sample}"}, ground_truth_hashes)["unique_digests_verified"] == 1, "WAVE-T09 valid digest check failed")
    cases.append({"test_id": "WAVE-T09", "passed": True, "summary": "Embedded SHA-256 auditor rejected forged 64-hex and uppercase abbreviated digests and passed ground-truth digest"})

    # WAVE-T10: Pinned NCBI PMID cache auditor rejects denylisted bad PMIDs AND uncached synthetic PMIDs (PMID:99999999), passes all 14 cached NCBI PMIDs
    for bad_parts in (("1915", "5348"), ("1152", "8395"), ("1743", "0758")):
        bad_pmid_str = "PMID:" + "".join(bad_parts)
        _expect_raises(
            lambda s=bad_pmid_str: audit_pmids_against_cache({"bad.md": f"Citation {s}"}, pubmed_records),
            (RuntimeError,),
            f"WAVE-T10_denylist_{bad_pmid_str}",
        )
    _expect_raises(
        lambda: audit_pmids_against_cache({"syn.md": "Fabricated PMID:99999999 citation."}, pubmed_records),
        (RuntimeError,),
        "WAVE-T10_uncached_synthetic_99999999",
    )
    all_14_text = " ".join(f"PMID:{pid}" for pid in sorted(pubmed_records.keys()))
    res_14 = audit_pmids_against_cache({"all14.md": all_14_text}, pubmed_records)
    require(res_14["distinct_pmids_cited_count"] == 14 and res_14["uncached_pmid_hits"] == 0, "WAVE-T10 failed on 14 cached NCBI PMIDs")
    cases.append({"test_id": "WAVE-T10", "passed": True, "summary": "Pinned NCBI PMID cache auditor rejected all 3 denylisted PMIDs AND uncached synthetic PMID:99999999, and passed all 14 cached NCBI PMIDs"})

    # WAVE-T11: Fail-closed --website-root rejects explicit nonexistent path & incomplete directory
    _expect_raises(lambda: resolve_website_root(Path("/tmp/does_not_exist_99999"), None), (RuntimeError,), "WAVE-T11_nonexistent_website_root")
    _expect_raises(lambda: resolve_website_root(DRAFT_DIR, None), (RuntimeError,), "WAVE-T11_incomplete_website_root")
    require(resolve_website_root(None, Path("/tmp/does_not_exist_99999")) is None, "WAVE-T11 omitted default fallback failed")
    cases.append({"test_id": "WAVE-T11", "passed": True, "summary": "Fail-closed --website-root resolution rejected explicit nonexistent and incomplete directories"})

    # WAVE-T12: Semantic row-by-row Morning Executive Brief auditor rejects swapped Tier-1 ZD/ATG numbers, stale claimed headlines, stale pre-v1.14.0 version/extrema tokens, Primary-Register/Ensembl REST/0.9802/65.41, mixed sign, all-pending-claims, pending-across-27-claims, restricted oq012 regrowth, >=48.05 mL, premature counsel-clearance phrase, stale billing inequalities, invalid verify flag, queued leftover, internal review tags, Casp9, & wrong receipt digests
    good_brief = "\n".join(
        (
            "# Track 2 v2 Brief v1.14.0 v1.7.8 v1.16.0 v2.14.0 (27/27 WS7-T20 WS7-T21 WS7-T22 WS7-T23 WS7-T24 WS7-T25 WS7-T26 WS7-T27, 28/28 WAVE-T28 Wave)",
            "## 1. Bottom-Line Computational Odds",
            "| Tier / Scenario | Description | Modular `P(any)` (`phi=0.50`) | `phi = 0.25` | Key Sensitivity / Downside |",
            "| :--- | :--- | :---: | :---: | :--- |",
            "| **`E0` / `E0_NoPDL1_PreG48_2R`** | Legacy -> PD-L1-free | **61.80% -> 55.72%** | **64.44% -> 58.43%** | `+R2`: **59.37%**; `+4A`: **61.72%** |",
            "| **Tier-1 `E3_Earned_3Arm_Locked_ZD`** | Primary Zero-Drug | **63.71%** (`59.28%` lock) | **66.89%** (`61.88%` lock) | `No Open-C HLA-C licence assumption (FTO-14). Kyoto/CiRA reprogramming and source-line review (FTO-07) stays open under Gate 46 (2-Arm No-X)`: **61.88%** (`64.02%`); `R4`: **63.86%** |",
            "| **Tier-1 `E5_Earned_G28A_3Arm_ZD`** | Tier-1 G28A Zero-Drug | **65.00%** (`60.43%` lock) | **68.25%** (`63.07%` lock) | Fixed |",
            "| **Tier-1 `E4` / `E6` (`MELD-ATG`)** | Tier-1 MELD-ATG | **66.76% / 68.11%** | **69.53% / 70.95%** | AE: **64.18% / 65.48%** / **67.12% / 68.48%** (`+2.5`, `0.952`, `c4_u_nonO2` `0.945`, `c4_u_base` `0.935`) |",
            "| **Tier-2 `E3_Staged_5Arm_FollowOn_ZD`** | Staged Zero-Drug | **66.87%** (`64.33%` lock) | **69.94%** (`67.20%` lock) | `4A`: **66.49%** |",
            "| **Tier-2 `E5_Staged_G28A_EligOnly_5Arm_ZD`** | Tier-2 G28A Zero-Drug | **67.77%** (`65.25%` lock) | **70.92%** (`68.17%` lock) | Fixed |",
            "| **Tier-2 `E4` / `E6` (`MELD-ATG`)** | Tier-2 MELD-ATG | **69.72% / 70.65%** | **72.34% / 73.34%** | AE: **67.20% / 68.09%** / **69.99% / 70.96%** |",
            "## 2. Frozen Summary",
            f"73.52% 54.12% 50.78% 26.9961% 0.000000 pp OpenFokI-Het-v1 US_HELD_US10975393B2_US11827900B2 Kyoto/CiRA {EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE} E6_AE_Downside_5Arm_ATG :8948 73.950605% -> 73.024355% (-0.926250 pp) 89.549395% -> 90.475645% (+0.926250 pp) 62.901640% -> 63.336543% (+0.434903 pp) 63.538205% -> 63.985843% (+0.447638 pp) 65.129813% -> 65.557516% (+0.427703 pp) +0.9801 pp [65.40, 71.82] ws6_v178_submicron_swelled_probe_verified single_round_unrounded_deltas_and_strassen_verified Arm-Z 72.476847% 73.223551% 44.858390% -> 44.795510% (-0.062880 pp / -0.075361 pp)",
            f"13.58 64.0\u201365.0 <= 800 m CANDIDATE_LEAD_HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_05_PRESSURE_ENVELOPE {EXPECTED_WS6_SLAB_THICKNESS_SCOPE} 80.05 2.9988593 2.9994522 2.9976758 2.9982681 3.0236596 3.0232520 3.1233891 3.1228950 n2_equilibration_tau_assumption_min 14.5124 4.38 EP3474911B1 :4357 :4448 formula (VI) aryl-amino method_route_avoidance_establishes_product_claim_13_non_coverage US5705583A [0.5, 260.0] mmHg {EXPECTED_HARVARD_GSIS_CLASSIFICATION} 2034-10-14 US12559867B2 {EXPECTED_US12559867B2_HOLD_STATUS} US12049645B2 Claim 13 EP4194548B1 {EXPECTED_EP4194548B1_HOLD_STATUS} UCN0646 UNC0646",
            f"{EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW} {EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION} descent-plus-post-landing 3.0000877 2.9995214 54.89\u201356.30 61.71 {EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION} {EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS} {EXPECTED_WS6_GROUND_WAVEFORM_SCOPE} {EXPECTED_WS6_PO2_EXTREMA_PRECISION} 15 discrete P_atm(t) = P_start + 14.43710 13.14615 4.0426 685.5018 689.5444 163.531 160.437 162.166 224.09 228.91",
            f"{EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE} {EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE} {EXPECTED_WS6_OFF_CENTER_SIZING_STATUS} {EXPECTED_EP2225331B1_HOLD_STATUS} {EXPECTED_JP7900832B2_HOLD_STATUS} {EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS}",
            f"{EXPECTED_WS6_GROUND_STATUS} {EXPECTED_WS6_HYPEROXIA_RULE_UNIFIED} {EXPECTED_WS7_THYMOGLOBULINE_REGIMEN_ID}",
            f"G48-01 silent-state denominator; UCSC LiftOver :110 :679 unverified; G48-08 decision-eligible Fixture 103 Fixture 104 whereas SEPARATELY AND INDEPENDENTLY of statistical power or the numerical U95 branch, oq012_clonogenic_regrowth_pass is ALWAYS evaluated (:4464, :4576, :5367) + 1e-18 tolerance + :4497 vs :4507 {EXPECTED_GATE5_MISSING_DENOM_HOLD}; {EXPECTED_GATE0V_STANDALONE_UNREG_HOLD} :6085 :6200 vs {EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD} :3738; <= 2.0% cross-activation; US 11,788,101 B2 anticipated_expiration = 2037-03-29; G49-03 EP3138910 unverified 2037-11-13 2037-08-24 WO2018039448A1 US20240092844A1 (University of Toronto; New York University) vs US20250191685A1 (University of Toronto alone) {EXPECTED_US20240092844A1_R11_HOLD_STATUS} 190% 93.3488% two-arm risk-difference single-arm Miettinen\u2013Nurminen vs Newcombe\u2013Wilson -0.01017715% -0.00705217% -0.13306089% -0.13876768%.",
            f"G48-07 U_esc,total <= 1e-4 (total-input pre_ap1903_lineage_input_cells_n) & U_esc,cond <= 1e-3 (infected-population-at-risk, {EXPECTED_G48_07_INDIRECT_DENOM_HOLD}) apply strictly to the `10` infected CVB4/HCMV combinations, HOWEVER ANY supplied adverse observation [`caspase-3/9 < 5.0\u00d7` OR viable viral-positive survivor `vk >= 1`] ALWAYS triggers `FAIL_HARD_STOP` in ANY of the `25` regime-lineage combinations [both the `10` infected AND any of the `15` uninfected combinations when supplied], with extra-lineage adjudication :7735, :7942, :15852.",
            f"NKCALM inferred structural MD skipped no cellular; PMAIP1_KD CRISPRi knockdown — NOT a genetic knockout; JP7900832B2 operative Japanese grant FcR; CDK1_300 <= $38.761059 (<= $38.7611) >= $0.077641 (>= $0.0776) $38.8387 revCASP3 GY-041 {EXPECTED_OSH2B_3SITE_HOLD_STATUS} {EXPECTED_ICASP8_EFFECTOR_HOLD_STATUS} {EXPECTED_G49_03_STAGE0_HOLD_STATUS} {EXPECTED_G49_03_SNV_HOLD_STATUS} evaluate_gate0v_composite_release.py wetlab_contract.py",
            "private_upstream_foldin --verify-public-bundle RENDER_EXEMPT_DOCS scripts/render_documentation.py",
            ("a" * 64) + " " + ("b" * 64),
        )
    )
    verify_morning_executive_brief(good_brief, w7_doc, check_receipt_hashes=("a" * 64, "b" * 64))
    # Explicitly swap Tier-1 drug-free (63.71% / 66.89%) and Tier-1 ATG (66.76% / 69.53%) numbers across rows -> MUST RAISE!
    swapped_t1_brief = (
        good_brief
        .replace("**63.71%**", "__TMP_ZD50__")
        .replace("**66.89%**", "__TMP_ZD25__")
        .replace("**66.76% / 68.11%**", "**63.71% / 68.11%**")
        .replace("**69.53% / 70.95%**", "**66.89% / 70.95%**")
        .replace("__TMP_ZD50__", "**66.76%**")
        .replace("__TMP_ZD25__", "**69.53%**")
    )
    _expect_raises(
        lambda: verify_morning_executive_brief(swapped_t1_brief, w7_doc),
        (RuntimeError,),
        "WAVE-T12_swapped_tier1_zd_and_atg_numbers",
    )
    inj_counsel = "counsel" + "-confirmed"
    for bad_lbl, bad_txt in (
        ("stale_69p51", good_brief + "\nE3 = 69.51%\n"),
        ("stale_claimed_64p17", good_brief + "\nHeadline E3 = 64.17%\n"),
        ("stale_67p21", good_brief + "\nATG = 67.21%\n"),
        ("stale_v170", good_brief + "\nDraft v1.7.0\n"),
        ("stale_v176", good_brief + "\nWS6 v1.7.6\n"),
        ("stale_v177", good_brief + "\nWS6 v1.7.7\n"),
        ("stale_v1120", good_brief + "\nDraft v1.12.0\n"),
        ("stale_v1130", good_brief + "\nDraft v1.13.0\n"),
        ("stale_wave_v1140", good_brief + "\nWave v1.14.0\n"),
        ("stale_v1150", good_brief + "\nWave v1.15.0\n"),
        ("stale_v2120", good_brief + "\nWS7 v2.12.0\n"),
        ("stale_v2130", good_brief + "\nWS7 v2.13.0\n"),
        ("stale_24of24_selftest", good_brief + "\n24/24 self-tests PASS\n"),
        ("stale_25of25", good_brief + "\n25/25 PASS\n"),
        ("stale_26of26", good_brief + "\n26/26 PASS\n"),
        ("stale_wave_t27", good_brief + "\nWAVE-T27\n"),
        ("primary_register", good_brief + "\nPrimary-Register FTO audit\n"),
        ("ensembl_rest", good_brief + "\nEnsembl REST liftover\n"),
        ("stale_0p9802", good_brief + "\n+0.9802 pp delta\n"),
        ("stale_65p41", good_brief + "\n[65.41, 71.82] Strassen\n"),
        ("zero_cross_act", good_brief + "\nzero cross-activation verified\n"),
        ("zfn_validated", good_brief + "\nZFN-validated protocol\n"),
        ("remain_2033", good_brief + "\nremain in force until late 2033\n"),
        ("us11788_adj", good_brief + "\nUS 11,788,101 B2 adjusted expiration 2037-03-29\n"),
        ("pending_27_claims", good_brief + "\nUS20250191685A1 pending across 27 claims.\n"),
        ("oq012_in_de_paren", good_brief + "\ndecision-eligible branch (oq012_clonogenic_regrowth_pass)\n"),
        ("stale_0p7705", good_brief + "\n0.7705 mmHg gap\n"),
        ("stale_219p72", good_brief + "\n219.72 mmHg peak\n"),
        ("mixed_sign_760_minus", good_brief + "\n760 - 85.9*(t/90)\n"),
        ("all_pending_claims", good_brief + "\nAll pending claims avoided.\n"),
        ("withdrawn_48p05", good_brief + "\n>= 48.05 mL fixed\n"),
        ("counsel_confirmed", good_brief + f"\n{inj_counsel} clear\n"),
        ("wrong_casp9", good_brief + "\nOpenSwitch-2 uses Casp9\n"),
        ("review_tag_1", good_brief + "\nSo" + "l reviewed this.\n"),
        ("review_tag_2", good_brief + "\nAst" + "ra reviewed this.\n"),
        ("review_tag_3", good_brief + "\nBo" + "x-2 reviewed this.\n"),
        ("invalid_verify_flag", good_brief.replace("--verify-public-bundle", INVALID_VERIFY_ONLY_FLAG)),
        ("queued_leftover", good_brief + "\nReceipt generation queued.\n"),
        ("missing_hetv1", good_brief.replace("OpenFokI-Het-v1", "other")),
    ):
        _expect_raises(lambda bt=bad_txt: verify_morning_executive_brief(bt, w7_doc), (RuntimeError,), f"WAVE-T12_{bad_lbl}")
    _expect_raises(
        lambda: verify_morning_executive_brief(good_brief, w7_doc, check_receipt_hashes=("c" * 64, "b" * 64)),
        (RuntimeError,),
        "WAVE-T12_receipt_hash_mismatch",
    )
    cases.append({"test_id": "WAVE-T12", "passed": True, "summary": "Morning Executive Brief semantic table auditor rejected swapped Tier-1 ZD/ATG values, stale claimed headlines, stale pre-v1.13.0 version/extrema/24-of-24/25-of-25 tokens, zero-cross-activation, ZFN-validated, unqualified-2033, US11788101B2-adjusted-expiry, pending-across-27-claims, restricted oq012 regrowth, mixed 760-85.9 sign, all-pending-claims overclaim, >=48.05 mL, premature counsel-clearance phrase, invalid verify flag, queued status, internal review tags, Casp9, and mismatched receipt digests"})

    # WAVE-T13: W9 semantic Odds.astro p4 binding (identical 459-char length attack!), variable-width % guard (9%, 100%, 63.7%), & 5-distinct-arm auditor
    e3_5a_arms = w7_doc["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]["arm_marginals"]
    ws6_route_h4_m1b = next(
        s["model_1b_route_marginals_pct"]
        for s in ws6_doc["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
        if s["scenario"] == "4R_TwoGate_c4u0p960"
    )
    dup_4_arms_fixture = "\n".join(
        (
            "* `D-Open-v2` (a): `[78, 92, 74, 80]` (`42%` standalone, exact `42.48%`)",
            "* `D-Open-v2` (dup): `[78, 92, 74, 80]` (`42%` standalone, exact `42.48%`)",
            "* `O-Null-v2` (b): `[88, 80, 75, 72]` (`38%` standalone, exact `38.02%`)",
            "* `X-Open-v2` (c): `[82, 82, 74, 72]` (`36%` standalone, exact `35.83%`)",
            "* `O-miR-Open` (d): `[86, 82, 74, 72]` (`38%` standalone, exact `37.57%`)",
        )
    )
    _expect_raises(
        lambda: audit_website_spec_five_distinct_arms(dup_4_arms_fixture, e3_5a_arms, ws6_route_h4_m1b),
        (RuntimeError,),
        "WAVE-T13_duplicate_row_4_distinct_arms",
    )
    # (a) Swap 3-arm drug-free slot to 5-arm staged ZD value (66.87% / t2v2Staged5ArmZdExact) at IDENTICAL 459 stripped chars -> MUST RAISE!
    m_cur_t13 = re.search(r"Current \((\d+) chars stripped\):\* `([^`]+)`", website_spec_text)
    m_upd_t13 = re.search(
        r"Updated \((\d+) chars stripped[^\n]*with (\d+) chars headroom[^\n]*\n\s*`([^`]+)`",
        website_spec_text,
    )
    require(m_cur_t13 is not None and m_upd_t13 is not None, "WAVE-T13 failed to parse Odds.astro spec clauses")
    cur_c13 = m_cur_t13.group(2) if m_cur_t13 is not None else ""
    upd_c13 = m_upd_t13.group(3) if m_upd_t13 is not None else ""
    swapped_upd_c13 = upd_c13.replace("{t2v2Core3ArmZdExact}", "{t2v2Staged5ArmZdExact}", 1)
    swapped_p4_len = len(_strip_tags_and_exprs(CANONICAL_ODDS_P4_TEMPLATE.replace(cur_c13, swapped_upd_c13, 1)))
    require(swapped_p4_len == 459, f"WAVE-T13 swapped Odds.astro p4 did not preserve 459 stripped chars: {swapped_p4_len}")
    _expect_raises(
        lambda: audit_odds_p4_semantic_binding(website_spec_text, swapped_upd_c13, w7_doc),
        (RuntimeError,),
        "WAVE-T13_swapped_3arm_zd_to_5arm_zd_459chars",
    )
    rebound_spec_t13 = website_spec_text.replace(
        "`const t2v2Core3ArmZdExact = oddsPortfolioScenarios.track2V2EarnedCore3ArmZeroDrugModularPct.toFixed(2);` (`63.71`)",
        "`const t2v2Core3ArmZdExact = oddsPortfolioScenarios.track2V2Staged5ArmMeldAtgModularPct.toFixed(2);` (`69.72`)",
    )
    _expect_raises(
        lambda: audit_odds_p4_semantic_binding(rebound_spec_t13, upd_c13, w7_doc),
        (RuntimeError,),
        "WAVE-T13_rebound_const_3arm_zd_to_5arm_atg_459chars",
    )
    # (b) Variable-width % guard rejects 1-digit (9%), 3-digit (100%), and 1-decimal (63.7%) literals while passing clean interpolations
    for bad_pct_snip in ("<span>9% hardcoded</span>", "<span>100% hardcoded</span>", "<span>63.7% hardcoded</span>", "<span>63.71% hardcoded</span>"):
        require(HARDCODED_PCT_RE.search(bad_pct_snip) is not None, f"WAVE-T13 variable-width % regex missed: {bad_pct_snip!r}")
    _expect_raises(
        lambda: audit_odds_p4_semantic_binding(website_spec_text, upd_c13.replace("{t2v2Core3ArmZdExact}%", "9%"), w7_doc),
        (RuntimeError,),
        "WAVE-T13_1digit_9pct_in_odds_p4",
    )
    require(HARDCODED_PCT_RE.search("<span>{t2v2Core3ArmZdExact}% clean</span>") is None, "WAVE-T13 false positive on clean interpolation")
    cases.append({"test_id": "WAVE-T13", "passed": True, "summary": "W9 semantic & variable-width % auditor rejected 3-arm/5-arm & ATG swaps at exact 459 chars, rejected 9%/100%/63.7% literals, and rejected 4-distinct-arm duplicate"})

    # WAVE-T14: Rejects tampered WS6 v1.7.7 fields (slab thickness scope, tau_n2 sensitivity, post-cruise phase partition, reference lateral origin, cruise-phase-only extrema window/bounds, whole-cluster max pO2 def, 15 discrete linear schedules, 4.0426 gap, 689.4 mmHg 3-mesh cruise pass, assembled-stack pass while B1 fails, discrete linear ground waveform scope, nonlinear 1000m/90min counterexample flags, full-float64 pO2 extrema precision/self-check, centered-monolayer/nominal-brush/off-center hold tamper, [0.5, 260.0] lookup & US5705583A pmpc_brush tamper, Day-0 counterexample removal, CO2-free binary equivalence True, literal 8.00 bar abs pass, unified 13.58 um ceiling / 13.66 um withdrawal tamper, nonzero autonomy tolerance / just-below-boundary pass, unified G47-05 hyperoxia rule tamper, mesh-independent no-overlap True, canister band-scope tamper, RSA G47-01 misalignment) AND WS3 governance/coordinate/3-site-hold regressions
    bad_ws6 = copy.deepcopy(dict(ws6_doc))
    for cand in bad_ws6["geometry4_compact_and_winners"]["compact_candidates_32x32x28"]:
        if cand["tag"] == "G4_Dual80_2500_200cm2_p100_WIN_A_PosG":
            cand["passes_assembled_stack_full_gate"] = True
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6),
        (RuntimeError,),
        "WAVE-T14_ws6_assembled_pass_while_b1_fails",
    )
    bad_ws6_cmax = copy.deepcopy(dict(ws6_doc))
    bad_ws6_cmax["cluster_max_po2_definition"] = "VOXEL_CENTERS_ONLY"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_cmax),
        (RuntimeError,),
        "WAVE-T14_ws6_cluster_max_def_tamper",
    )
    bad_ws6_sched = copy.deepcopy(dict(ws6_doc))
    bad_ws6_sched["engineering_plenum_and_transient_checks"]["ground_pressure_and_rate_envelope"]["tested_linear_ground_schedules"].pop()
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_sched),
        (RuntimeError,),
        "WAVE-T14_ws6_tested_schedules_14_tamper",
    )
    bad_ws6_gap = copy.deepcopy(dict(ws6_doc))
    bad_ws6_gap["engineering_plenum_and_transient_checks"]["commercial_aviation_8000ft_climb"]["constant_floor_no_overlap_sweep_h0p5mm"]["coarse_28x28x24_interp_no_overlap_gap_mmhg"] = 0.7705
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_gap),
        (RuntimeError,),
        "WAVE-T14_ws6_stale_0p7705_gap_tamper",
    )
    bad_ws6_mc = copy.deepcopy(dict(ws6_doc))
    bad_ws6_mc["engineering_plenum_and_transient_checks"]["commercial_aviation_8000ft_climb"]["constant_floor_no_overlap_sweep_h0p5mm"]["mesh_sensitivity_audit_at_689p4mmhg"]["mesh_cases"][1]["passes_cruise_cluster_le_160mmhg"] = True
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_mc),
        (RuntimeError,),
        "WAVE-T14_ws6_689p4_mesh_cruise_pass_tamper",
    )
    bad_ws6_wf = copy.deepcopy(dict(ws6_doc))
    bad_ws6_wf["ground_pressure_waveform_scope"] = "ALL_MONOTONIC_WAVEFORMS"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_wf),
        (RuntimeError,),
        "WAVE-T14_ws6_ground_waveform_scope_tamper",
    )
    bad_ws6_prec = copy.deepcopy(dict(ws6_doc))
    bad_ws6_prec["po2_extrema_comparison_precision"] = "ROUNDED_3DP"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_prec),
        (RuntimeError,),
        "WAVE-T14_ws6_po2_precision_tamper",
    )
    bad_ws6_nlq = copy.deepcopy(dict(ws6_doc))
    bad_ws6_nlq["engineering_plenum_and_transient_checks"]["ground_pressure_and_rate_envelope"]["key_findings_summary"]["nonlinear_1000m_90min_quadratic_h1p0_fails"] = False
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_nlq),
        (RuntimeError,),
        "WAVE-T14_ws6_nonlinear_quad_flag_false",
    )
    bad_ws6_nlc = copy.deepcopy(dict(ws6_doc))
    bad_ws6_nlc["engineering_plenum_and_transient_checks"]["ground_pressure_and_rate_envelope"]["key_findings_summary"]["nonlinear_1000m_90min_cubic_h1p0_fails"] = False
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_nlc),
        (RuntimeError,),
        "WAVE-T14_ws6_nonlinear_cubic_flag_false",
    )
    bad_ws6_lead = copy.deepcopy(dict(ws6_doc))
    bad_ws6_lead["geometry4_compact_and_winners"]["promoted_sole_buildable_lead"] = "G4_Dual80_2500_200cm2_p100_WIN_A_PosG"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_lead),
        (RuntimeError,),
        "WAVE-T14_ws6_promoted_buildable_lead_non_none",
    )
    bad_ws6_place = copy.deepcopy(dict(ws6_doc))
    bad_ws6_place["geometry4_compact_and_winners"]["placement_geometry_scope"] = "ALL_PLACEMENTS"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_place),
        (RuntimeError,),
        "WAVE-T14_ws6_placement_geometry_scope_tamper",
    )
    bad_ws6_brush = copy.deepcopy(dict(ws6_doc))
    bad_ws6_brush["geometry4_compact_and_winners"]["brush_model_parameter_scope"] = "ALL_BRUSH_THICKNESSES"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_brush),
        (RuntimeError,),
        "WAVE-T14_ws6_brush_model_parameter_scope_tamper",
    )
    bad_ws6_tab = copy.deepcopy(dict(ws6_doc))
    bad_ws6_tab["engineering_plenum_and_transient_checks"]["wall_flux_calibration"]["tabulated_lookup_range_mmhg"] = [0.5, 673.0]
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_tab),
        (RuntimeError,),
        "WAVE-T14_ws6_tabulated_lookup_range_tamper",
    )
    bad_ws6_pmpc = copy.deepcopy(dict(ws6_doc))
    bad_ws6_pmpc["fto_patent_status"]["linear_zwitterionic_brushes"]["pmpc_brush"] = "Linear pMPC brush covered by expired US5705583A."
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_pmpc),
        (RuntimeError,),
        "WAVE-T14_ws6_us5705583a_pmpc_conflation",
    )
    bad_ws6_offc = copy.deepcopy(dict(ws6_doc))
    bad_ws6_offc["geometry4_compact_and_winners"]["off_center_axial_and_lateral_phase_sizing_status"] = "FIXED_48P05ML"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_offc),
        (RuntimeError,),
        "WAVE-T14_ws6_off_center_sizing_status_tamper",
    )
    bad_ws6_co2 = copy.deepcopy(dict(ws6_doc))
    bad_ws6_co2["engineering_plenum_and_transient_checks"]["implantation_startup_transient"]["modeled_4component_prefill_state"]["co2_free_binary_o2_n2_humidification_equivalent"] = True
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_co2),
        (RuntimeError,),
        "WAVE-T14_ws6_co2_free_binary_true",
    )
    bad_ws6_day0 = copy.deepcopy(dict(ws6_doc))
    bad_ws6_day0["engineering_plenum_and_transient_checks"]["ground_pressure_and_rate_envelope"]["day0_bed12_fbr0_counterexample"]["ascent_800m_40min_fails_both_h"] = False
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_day0),
        (RuntimeError,),
        "WAVE-T14_ws6_day0_counterexample_suppressed",
    )
    bad_ws6_8bar = copy.deepcopy(dict(ws6_doc))
    bad_ws6_8bar["geometry4_compact_and_winners"]["operating_point_plus10_sensitivity"]["pressure_unit_sensitivity_8atm_vs_8p00bar"]["at_literal_8p00_bar_abs_6000p5_mmhg"]["ideal_gas_passes_ge_36p0h"] = True
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_8bar),
        (RuntimeError,),
        "WAVE-T14_ws6_literal_8bar_abs_pass",
    )
    bad_ws6_b0band = copy.deepcopy(dict(ws6_doc))
    bad_ws6_b0band["geometry4_compact_and_winners"]["win_a_insulin_fbr_ceiling"]["sole_unified_full_band_b0_fbr_1x_upper_bound_um"] = 13.66
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_b0band),
        (RuntimeError,),
        "WAVE-T14_ws6_sole_unified_ceiling_tampered",
    )
    bad_ws6_1366 = copy.deepcopy(dict(ws6_doc))
    bad_ws6_1366["geometry4_compact_and_winners"]["win_a_insulin_fbr_ceiling"]["release_exception_13p66um_withdrawn"] = False
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_1366),
        (RuntimeError,),
        "WAVE-T14_ws6_release_exception_13p66um_not_withdrawn",
    )
    bad_ws6_tol = copy.deepcopy(dict(ws6_doc))
    bad_ws6_tol["geometry4_compact_and_winners"]["operating_point_plus10_sensitivity"]["pressure_unit_sensitivity_8atm_vs_8p00bar"]["autonomy_comparator_tolerance_h"] = 1e-4
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_tol),
        (RuntimeError,),
        "WAVE-T14_ws6_nonzero_autonomy_comparator_tolerance",
    )
    bad_ws6_jbb = copy.deepcopy(dict(ws6_doc))
    bad_ws6_jbb["geometry4_compact_and_winners"]["operating_point_plus10_sensitivity"]["pressure_unit_sensitivity_8atm_vs_8p00bar"]["just_below_boundary_comparator_self_check"]["passes_exact_ge_36p0h"] = True
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_jbb),
        (RuntimeError,),
        "WAVE-T14_ws6_just_below_boundary_passed",
    )
    bad_ws6_hyp = copy.deepcopy(dict(ws6_doc))
    bad_ws6_hyp["engineering_plenum_and_transient_checks"]["g47_05_hyperoxia_rule_unified"] = "ALLOW_15MIN_EXCURSION_ABOVE_160"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_hyp),
        (RuntimeError,),
        "WAVE-T14_ws6_hyperoxia_rule_weakened",
    )
    bad_ws6_mesh = copy.deepcopy(dict(ws6_doc))
    bad_ws6_mesh["engineering_plenum_and_transient_checks"]["commercial_aviation_8000ft_climb"]["constant_floor_no_overlap_sweep_h0p5mm"]["mesh_independent_no_overlap_proven"] = True
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_mesh),
        (RuntimeError,),
        "WAVE-T14_ws6_mesh_independent_no_overlap_true",
    )
    bad_ws6_can = copy.deepcopy(dict(ws6_doc))
    bad_ws6_can["geometry4_compact_and_winners"]["operating_point_plus10_sensitivity"]["pressure_unit_sensitivity_8atm_vs_8p00bar"]["canister_ideal_36h_47p955ml_scope_status"] = "PASS_ALL_BAND"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_can),
        (RuntimeError,),
        "WAVE-T14_ws6_canister_band_scope_tampered",
    )
    bad_ws6_rsa = copy.deepcopy(dict(ws6_doc))
    for rc in bad_ws6_rsa["geometry4_compact_and_winners"]["rsa_cluster_size_envelope_audit"]["cases"]:
        if abs(float(rc["cluster_diam_um"]) - 64.0) < 1e-6:
            rc["passes_3d_rsa_random_casting"] = False
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_rsa),
        (RuntimeError,),
        "WAVE-T14_ws6_rsa_64um_g47_01_misaligned",
    )
    bad_ws3_gov1 = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_gov1["safe_harbors"]["OSH-1"]["iip0075_zfn_alignment"]["governed_editor_candidate"] = "OpenFokI-Het-v2"
    _expect_raises(
        lambda: audit_ws3_public_metadata_governance(bad_ws3_gov1),
        (RuntimeError,),
        "WAVE-T14_ws3_stale_hetv2_governed_editor",
    )
    bad_ws3_gov2 = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_gov2["safe_harbors"]["OSH-2"]["iip0075_zfn_alignment"]["zfn_pair_id"] = "ZFP6_OSH2_L/R + OpenFokI-Het-v2"
    _expect_raises(
        lambda: audit_ws3_public_metadata_governance(bad_ws3_gov2),
        (RuntimeError,),
        "WAVE-T14_ws3_stale_hetv2_zfn_pair_id",
    )
    bad_ws3_coord = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_coord["safe_harbors"]["OSH-1"]["window_sha256_canonicalization"] = "UCSC hg38 REST API 1-based closed query chr20:23247306-23247806 -> 501 bp"
    _expect_raises(
        lambda: audit_ws3_public_metadata_governance(bad_ws3_coord),
        (RuntimeError,),
        "WAVE-T14_ws3_mixed_ucsc_coordinate_convention",
    )
    bad_ws3_3site = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_3site["diploid_phased_genotype_map"]["clonal_phasing_and_copy_number_contract_g48_05"]["three_occupied_site_unoccupied_osh2b_status"] = "ALLOWED"
    _expect_raises(
        lambda: audit_ws3_public_metadata_governance(bad_ws3_3site),
        (RuntimeError,),
        "WAVE-T14_ws3_3site_unoccupied_osh2b_allowed",
    )
    cases.append({"test_id": "WAVE-T14", "passed": True, "summary": "WS6 v1.7.7 & WS3 governance auditors rejected tampered whole-cluster max def, 14-schedule tamper, stale 0.7705 gap, 689.4 mmHg mesh cruise pass, assembled-stack pass, discrete-linear waveform scope, nonlinear 1000m/90min counterexample flags, full-float64 pO2 precision, centered-monolayer/nominal-brush/off-center hold, [0.5, 260.0] lookup & US5705583A pmpc conflation, Day-0/CO2-free/8-bar/13.58um-unified/13.66um-withdrawal/zero-tol-comparator/unified-hyperoxia/flight-mesh/canister-scope/RSA-G47-01 mutators, stale Het-v2, mixed UCSC coords, and 3-site OSH-2b hold regressions"})

    # WAVE-T15: Installed-mode W1 privacy-filtered public export projection vs private upstream fold-in full normalized DEC-155..158 content comparison (0 disk writes)
    syn_pub_decs = {
        "DEC_155_156_ENTRIES.md": (
            "## DEC-155 — Track 2 v2 IIP-0073\n\n- Enacts IIP-0073 and GATE-47 cleanly.\n\n---\n\n"
            "## DEC-156 — Track 2 v2 IIP-0074\n\n- Enacts IIP-0074 and GATE-48 cleanly.\n"
        ),
        "DEC_157_158_ENTRIES.md": (
            "## DEC-157 — Track 2 v2 IIP-0075\n\n- Enacts IIP-0075 and GATE-49 cleanly.\n\n---\n\n"
            "## DEC-158 — Track 2 v2 IIP-0076\n\n- Enacts IIP-0076, GATE-50, GY-041, OFFGRID_GUARD_030 cleanly.\n"
        ),
    }
    syn_pub_iips = {
        73: "IIP-0073 DEC-155 GATE-47",
        74: "IIP-0074 DEC-156 GATE-48",
        75: "IIP-0075 DEC-157 GATE-49",
        76: "IIP-0076 DEC-158 GATE-50",
    }
    res_pub_proj = validate_installed_governance_projection(
        public_dec_texts=syn_pub_decs,
        public_iip_texts=syn_pub_iips,
        private_dec_log_text=None,
    )
    require(
        res_pub_proj["installed_projection_mode"] == "public_filtered_projection",
        "WAVE-T15 Layout A public_filtered_projection did not pass",
    )
    # Layout A fail-closed: missing DEC_155_156_ENTRIES.md OR stripped ## DEC-155 heading OR missing GATE-50
    _expect_raises(
        lambda: validate_installed_governance_projection(
            public_dec_texts={"DEC_157_158_ENTRIES.md": syn_pub_decs["DEC_157_158_ENTRIES.md"]},
            public_iip_texts=syn_pub_iips,
            private_dec_log_text=None,
        ),
        (RuntimeError,),
        "WAVE-T15_public_missing_dec155_156_file",
    )
    _expect_raises(
        lambda: validate_installed_governance_projection(
            public_dec_texts={
                "DEC_155_156_ENTRIES.md": syn_pub_decs["DEC_155_156_ENTRIES.md"].replace("## DEC-155", "DEC-155"),
                "DEC_157_158_ENTRIES.md": syn_pub_decs["DEC_157_158_ENTRIES.md"],
            },
            public_iip_texts=syn_pub_iips,
            private_dec_log_text=None,
        ),
        (RuntimeError,),
        "WAVE-T15_public_stripped_dec155_heading",
    )
    _expect_raises(
        lambda: validate_installed_governance_projection(
            public_dec_texts={
                "DEC_155_156_ENTRIES.md": syn_pub_decs["DEC_155_156_ENTRIES.md"],
                "DEC_157_158_ENTRIES.md": syn_pub_decs["DEC_157_158_ENTRIES.md"].replace("GATE-50", "GATE-XX"),
            },
            public_iip_texts=syn_pub_iips,
            private_dec_log_text=None,
        ),
        (RuntimeError,),
        "WAVE-T15_public_stripped_gate50",
    )
    # Layout B fail-closed: unmerged log, heading-only stub ([decision text missing]), & 1-word tamper inside DEC-156 body!
    unmerged_priv_log = "## DEC-154\nBaseline only GATE-46\n"
    _expect_raises(
        lambda: validate_installed_governance_projection(
            public_dec_texts=syn_pub_decs,
            public_iip_texts=syn_pub_iips,
            private_dec_log_text=unmerged_priv_log,
        ),
        (RuntimeError,),
        "WAVE-T15_private_log_unmerged_missing_dec155_158",
    )
    stub_priv_log = (
        unmerged_priv_log
        + "\n## DEC-155\nGATE-47\n[decision text missing]\n"
        + "\n## DEC-156\nGATE-48\n[decision text missing]\n"
        + "\n## DEC-157\nGATE-49\n[decision text missing]\n"
        + "\n## DEC-158\nGATE-50\n[decision text missing]\n"
    )
    stub_err = _expect_raises(
        lambda: validate_installed_governance_projection(
            public_dec_texts=syn_pub_decs,
            public_iip_texts=syn_pub_iips,
            private_dec_log_text=stub_priv_log,
        ),
        (RuntimeError,),
        "WAVE-T15_private_log_heading_only_stub",
    )
    require("INSTALLED_PRIVATE_LOG_DEC_CONTENT_MISMATCH" in stub_err, f"Unexpected stub error: {stub_err}")
    merged_priv_log = (
        unmerged_priv_log
        + "\n\n"
        + syn_pub_decs["DEC_155_156_ENTRIES.md"]
        + "\n\n\n"
        + syn_pub_decs["DEC_157_158_ENTRIES.md"]
    )
    tampered_dec156_log = merged_priv_log.replace("Enacts IIP-0074 and GATE-48 cleanly.", "Enacts IIP-0074 and GATE-48 loosely.")
    tamper_err = _expect_raises(
        lambda: validate_installed_governance_projection(
            public_dec_texts=syn_pub_decs,
            public_iip_texts=syn_pub_iips,
            private_dec_log_text=tampered_dec156_log,
        ),
        (RuntimeError,),
        "WAVE-T15_private_log_dec156_one_word_tamper",
    )
    require("INSTALLED_PRIVATE_LOG_DEC_CONTENT_MISMATCH:DEC-156" in tamper_err, f"Unexpected DEC-156 tamper error: {tamper_err}")
    # Exact merged sections with harmless extra blank-line spacing -> PASS!
    spaced_merged_priv_log = merged_priv_log.replace(
        "## DEC-156 — Track 2 v2 IIP-0074\n\n- Enacts",
        "## DEC-156 — Track 2 v2 IIP-0074\n\n\n\n- Enacts",
    )
    res_priv_proj = validate_installed_governance_projection(
        public_dec_texts=syn_pub_decs,
        public_iip_texts=syn_pub_iips,
        private_dec_log_text=spaced_merged_priv_log,
    )
    require(
        res_priv_proj["installed_projection_mode"] == "private_upstream_foldin"
        and res_priv_proj.get("private_log_dec_sections_content_verified") == [155, 156, 157, 158],
        "WAVE-T15 Layout B private_upstream_foldin exact normalized content check did not pass",
    )
    cases.append({"test_id": "WAVE-T15", "passed": True, "summary": "Installed-mode W1 projection validator passed public export & normalized exact private fold-in, and failed closed on heading-only stubs ([decision text missing]), 1-word DEC-156 tamper, and unmerged logs"})

    # WAVE-T16: OpenTrack.astro primary hero semantic binding (64% -> 67% Tier-1-to-Tier-2 substitution fails closed in full run_gate_w9!), stale release_manifest.json ban, & blanket IP-clearance prohibition
    # (a) Mutate ONLY OpenTrack.astro primary hero interpolation from Tier-1 64% (t2v2Core3ArmZdWhole) to Tier-2 67% (t2v2Staged5ArmZdWhole) while leaving Odds.astro p4 untouched at 454 chars -> MUST FAIL CLOSED in full run_gate_w9!
    mut_hero_67_var = website_spec_text.replace(
        "**Hero Big Number:** `about {t2v2Core3ArmZdWhole}%`",
        "**Hero Big Number:** `about {t2v2Staged5ArmZdWhole}%`",
        1,
    )
    require(mut_hero_67_var != website_spec_text, "WAVE-T16 failed to construct OpenTrack hero variable substitution fixture")
    _expect_raises(
        lambda: run_gate_w9(mut_hero_67_var, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T16_opentrack_primary_hero_64_to_67_var_swap_in_w9",
    )
    mut_hero_67_full = (
        website_spec_text.replace(
            "**Hero Big Number:** `about {t2v2Core3ArmZdWhole}%` (renders `about 64%`; exact `{t2v2Core3ArmZdExact}%` = `63.71%`",
            "**Hero Big Number:** `about {t2v2Staged5ArmZdWhole}%` (renders `about 67%`; exact `{t2v2Staged5ArmZdExact}%` = `66.87%`",
            1,
        )
    )
    _expect_raises(
        lambda: run_gate_w9(mut_hero_67_full, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T16_opentrack_primary_hero_64_to_67_full_swap_in_w9",
    )
    mut_hero_bar = website_spec_text.replace(
        "`width:${t2HeadlineWhole}%` -> `width:${t2v2Core3ArmZdWhole}%`",
        "`width:${t2HeadlineWhole}%` -> `width:${t2v2Staged5ArmZdWhole}%`",
        1,
    )
    _expect_raises(
        lambda: audit_opentrack_primary_hero_semantic_binding(mut_hero_bar, w7_doc),
        (RuntimeError,),
        "WAVE-T16_opentrack_hero_progress_bar_tier2_swap",
    )
    mut_hero_atg = website_spec_text.replace(
        "**Hero Big Number:** `about {t2v2Core3ArmZdWhole}%`",
        "**Hero Big Number:** `about {t2v2Core3ArmAtgWhole}%`",
        1,
    )
    _expect_raises(
        lambda: audit_opentrack_primary_hero_semantic_binding(mut_hero_atg, w7_doc),
        (RuntimeError,),
        "WAVE-T16_opentrack_primary_hero_atg_swap",
    )
    mut_stale_manifest = website_spec_text.replace("`manifest.json`", "`release_manifest.json`", 1)
    _expect_raises(
        lambda: run_gate_w9(mut_stale_manifest, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T16_stale_release_manifest_json",
    )
    # (b) Blanket IP-clearance prohibition rejects injected blanket phrases while exempting ONLY the single verbatim retired Odds.astro baseline quote
    inj_pf = "-".join(("patent", "free"))
    inj_exus = " ".join(("cleared", "ex-US"))
    _expect_raises(
        lambda: audit_no_blanket_ip_clearance_language({"IIP_0076.md": f"Four routes are {inj_pf} globally."}),
        (RuntimeError,),
        "WAVE-T16_blanket_ip_free_in_iip76",
    )
    _expect_raises(
        lambda: audit_no_blanket_ip_clearance_language({"DEC_155.md": f"Chamber is {inj_exus} in 2026."}),
        (RuntimeError,),
        "WAVE-T16_blanket_cleared_ex_us_in_dec155",
    )
    _expect_raises(
        lambda: audit_no_blanket_ip_clearance_language(
            {"WEBSITE_TRACK2_V2_DELTA_SPEC.md": website_spec_text + f"\nProposed copy: {inj_pf} route.\n"},
            retired_odds_baseline_file="WEBSITE_TRACK2_V2_DELTA_SPEC.md",
        ),
        (RuntimeError,),
        "WAVE-T16_blanket_ip_free_in_website_proposed_copy",
    )
    ok_ip_res = audit_no_blanket_ip_clearance_language(
        {"WEBSITE_TRACK2_V2_DELTA_SPEC.md": website_spec_text},
        retired_odds_baseline_file="WEBSITE_TRACK2_V2_DELTA_SPEC.md",
    )
    require(
        ok_ip_res["blanket_ip_hits"] == 0 and ok_ip_res["retired_odds_baseline_quotes_exempted"] == 1,
        f"WAVE-T16 clean website spec blanket IP audit mismatch: {ok_ip_res!r}",
    )
    cases.append({"test_id": "WAVE-T16", "passed": True, "summary": "Full W9 OpenTrack.astro primary hero semantic check rejected 64%->67% Tier-2 & ATG swaps, progress-bar swap, stale release_manifest.json, and blanket IP-clearance phrasing"})

    # WAVE-T17: Zero private quarantined archive fingerprints in public files (WS3 JSON schema + Markdown quarantined row hash ban + dynamic quarantined digest rejection)
    syn_priv_digest = sha256_text("synthetic_quarantined_private_archive_payload_wave_t17")
    bad_ws3_priv_key = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_priv_key[FORBIDDEN_PRIVATE_HASH_KEY_NAME] = syn_priv_digest
    _expect_raises(
        lambda: audit_ws3_public_json_rule_c3_schema(bad_ws3_priv_key),
        (RuntimeError,),
        "WAVE-T17_ws3_public_private_quarantined_key",
    )
    bad_ws3_nested_priv = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_nested_priv["safe_harbors"]["OSH-1"]["quarantined_archive_sha256"] = syn_priv_digest
    _expect_raises(
        lambda: audit_ws3_public_json_rule_c3_schema(bad_ws3_nested_priv),
        (RuntimeError,),
        "WAVE-T17_ws3_public_nested_quarantined_sha256",
    )
    t17_row_with_hash = (
        f"| `ws3_alphagenome2_safe_harbors/ws3_pd4_final_lock_results.json` | Quarantined | `{syn_priv_digest}` | Private |\n"
    )
    t17_row_with_abbr = (
        f"| `ws3_alphagenome2_safe_harbors/ws3_pd4_final_lock_results.json` | `QUARANTINED_PRIVATE_RND_PER_RULE_C3` | `{syn_priv_digest[:12]}...` |\n"
    )
    t17_clean_row = (
        "| `ws3_alphagenome2_safe_harbors/ws3_pd4_final_lock_results.json` | Private R&D | **`QUARANTINED_PRIVATE_RND_PER_RULE_C3`** | Private |\n"
    )
    require(
        len(scan_quarantined_private_fingerprints({"IIP_0074.md": t17_row_with_hash})) >= 1,
        "WAVE-T17 failed to reject 64-hex hash on quarantined Markdown table row",
    )
    require(
        len(scan_quarantined_private_fingerprints({"IIP_0074.md": t17_row_with_abbr})) >= 1,
        "WAVE-T17 failed to reject abbreviated hash on quarantined Markdown table row",
    )
    require(
        len(scan_quarantined_private_fingerprints({"pub.md": f"leaked {syn_priv_digest}"}, quarantined_digests=(syn_priv_digest,))) >= 1,
        "WAVE-T17 failed to reject dynamically computed quarantined 64-hex digest in public doc",
    )
    require(
        len(scan_quarantined_private_fingerprints({"pub.md": f"leaked {syn_priv_digest[:8]}..."}, quarantined_digests=(syn_priv_digest,))) >= 1,
        "WAVE-T17 failed to reject dynamically computed quarantined abbreviated digest in public doc",
    )
    require(
        len(scan_quarantined_private_fingerprints({"ws3.json": f'{{"{FORBIDDEN_PRIVATE_HASH_KEY_NAME}": "none"}}'})) >= 1,
        "WAVE-T17 failed to reject retired private-quarantined key name in public text",
    )
    require(
        len(scan_quarantined_private_fingerprints({"IIP_0074.md": t17_clean_row}, quarantined_digests=(syn_priv_digest,))) == 0,
        "WAVE-T17 false positive on clean quarantined table row without hash",
    )
    cases.append({"test_id": "WAVE-T17", "passed": True, "summary": "Zero-private-quarantined-fingerprint gate rejected retired private hash key, nested quarantined sha256, 64-hex/abbr hash on IIP-0074 quarantined table row, and leaked dynamic quarantined digest"})

    # WAVE-T18: Public bundle CLI (--verify-public-bundle vs banned invalid verify flag) & RENDER_EXEMPT_DOCS 8-doc enforcement in W9
    mut_bad_verify_flag = website_spec_text.replace("--verify-public-bundle", INVALID_VERIFY_ONLY_FLAG)
    require(mut_bad_verify_flag != website_spec_text, "WAVE-T18 failed to construct invalid verify-flag substitution")
    _expect_raises(
        lambda: run_gate_w9(mut_bad_verify_flag, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T18_w9_invalid_verify_only_flag_in_website_spec",
    )
    mut_drop_exempt = website_spec_text.replace("    - `'WS7_PORTFOLIO_VERIFIER_REPORT.md'`\n", "", 1)
    require(mut_drop_exempt != website_spec_text, "WAVE-T18 failed to construct dropped RENDER_EXEMPT_DOCS fixture")
    _expect_raises(
        lambda: run_gate_w9(mut_drop_exempt, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T18_w9_missing_render_exempt_doc_in_website_spec",
    )
    good_cli_src = (
        "import argparse\n"
        "p = argparse.ArgumentParser()\n"
        "p.add_argument('--export-public-bundle')\n"
        "p.add_argument('--regenerate-repo-manifest', action='store_true')\n"
        "p.add_argument('--verify-public-bundle', action='store_true')\n"
    )
    require(
        verify_release_manifest_cli_flags_from_source(good_cli_src)["verify_public_bundle_defined"] is True,
        "WAVE-T18 clean CLI source failed",
    )
    _expect_raises(
        lambda: verify_release_manifest_cli_flags_from_source(
            good_cli_src.replace("--verify-public-bundle", INVALID_VERIFY_ONLY_FLAG)
        ),
        (RuntimeError,),
        "WAVE-T18_cli_missing_verify_public_bundle",
    )
    good_render_src = "RENDER_EXEMPT_DOCS = frozenset({" + ", ".join(repr(x) for x in EXPECTED_RENDER_EXEMPT_8_DOCS) + "})\n"
    require(
        len(verify_render_exempt_docs_from_source(good_render_src)) == 8,
        "WAVE-T18 clean RENDER_EXEMPT_DOCS source failed",
    )
    _expect_raises(
        lambda: verify_render_exempt_docs_from_source(
            good_render_src.replace(repr("WEBSITE_TRACK2_V2_DELTA_SPEC.md"), repr("OTHER.md"))
        ),
        (RuntimeError,),
        "WAVE-T18_render_exempt_docs_missing_spec",
    )
    cases.append({"test_id": "WAVE-T18", "passed": True, "summary": "W9 CLI & RENDER_EXEMPT_DOCS gate rejected invalid verify-only substitution, dropped RENDER_EXEMPT_DOCS entry, and AST-verified generate_release_manifest.py / render_documentation.py contracts"})

    # WAVE-T19: Parent idea_graveyard_v0.5.json registry metadata check (DEC-158 & IIP-0076 enforcement, forward-compatible)
    gy_meta_stale_both = {
        "off_grid_molecular_dead_end_guardrails": {
            "latest_update_decision_id": "DEC-154",
            "contribution_id": "IIP-0017..IIP-0033 + IIP-0065",
            "guardrails": [{"graveyard_card_id": "GY-041"}],
        }
    }
    err_stale_both = _expect_raises(
        lambda: _validate_installed_graveyard_parent_metadata(gy_meta_stale_both),
        (RuntimeError,),
        "WAVE-T19_stale_dec154_and_missing_iip0076",
    )
    require("INSTALLED_GRAVEYARD_STALE_PARENT_METADATA" in err_stale_both, f"WAVE-T19 unexpected error: {err_stale_both}")
    gy_meta_stale_contrib = {
        "off_grid_molecular_dead_end_guardrails": {
            "latest_update_decision_id": "DEC-158",
            "contribution_id": "IIP-0017..IIP-0033 + IIP-0065",
            "guardrails": [{"graveyard_card_id": "GY-041"}],
        }
    }
    err_stale_contrib = _expect_raises(
        lambda: _validate_installed_graveyard_parent_metadata(gy_meta_stale_contrib),
        (RuntimeError,),
        "WAVE-T19_dec158_without_iip0076",
    )
    require("INSTALLED_GRAVEYARD_STALE_PARENT_METADATA" in err_stale_contrib, f"WAVE-T19 unexpected contrib error: {err_stale_contrib}")
    gy_meta_stale_dec = {
        "off_grid_molecular_dead_end_guardrails": {
            "latest_update_decision_id": "DEC-154",
            "contribution_id": "IIP-0017..IIP-0033 + IIP-0065 + IIP-0076",
            "guardrails": [{"graveyard_card_id": "GY-041"}],
        }
    }
    err_stale_dec = _expect_raises(
        lambda: _validate_installed_graveyard_parent_metadata(gy_meta_stale_dec),
        (RuntimeError,),
        "WAVE-T19_dec154_with_iip0076",
    )
    require("INSTALLED_GRAVEYARD_STALE_PARENT_METADATA" in err_stale_dec, f"WAVE-T19 unexpected dec error: {err_stale_dec}")
    gy_meta_exact = {
        "off_grid_molecular_dead_end_guardrails": {
            "latest_update_decision_id": "DEC-158",
            "contribution_id": "IIP-0017..IIP-0033 + IIP-0065 + IIP-0076",
            "guardrails": [{"graveyard_card_id": "GY-041"}],
        }
    }
    res_meta_exact = _validate_installed_graveyard_parent_metadata(gy_meta_exact)
    require(
        res_meta_exact["parent_metadata_verified"] is True
        and res_meta_exact["max_parent_decision_num"] == 158
        and res_meta_exact["contribution_id_includes_iip0076"] is True,
        "WAVE-T19 exact DEC-158 + IIP-0076 metadata failed",
    )
    gy_meta_future = {
        "off_grid_molecular_dead_end_guardrails": {
            "latest_update_decision_id": "DEC-158, DEC-159",
            "contribution_id": "IIP-0017..IIP-0033 + IIP-0065 + IIP-0076, IIP-0077",
            "guardrails": [{"graveyard_card_id": "GY-041"}],
        }
    }
    res_meta_future = _validate_installed_graveyard_parent_metadata(gy_meta_future)
    require(
        res_meta_future["parent_metadata_verified"] is True
        and res_meta_future["max_parent_decision_num"] == 159,
        "WAVE-T19 forward-compatible DEC-158/DEC-159 + IIP-0076/IIP-0077 metadata failed",
    )
    cases.append({"test_id": "WAVE-T19", "passed": True, "summary": "Parent idea_graveyard_v0.5.json metadata validator failed closed on stale DEC-154 / missing IIP-0076 (INSTALLED_GRAVEYARD_STALE_PARENT_METADATA), and passed exact DEC-158+IIP-0076 and forward-compatible DEC-159+IIP-0077"})

    # WAVE-T20: Kyoto/CiRA licence disclosure on OpenTrack.astro hero & Odds.astro p4, unqualified licence-free phrase ban across governance/spec/brief, & unpaired 66.76%-69.72% ATG rejection in Odds.astro p4
    inj_zl = "-".join(("Zero", "licence"))
    mut_zl_spec = website_spec_text.replace("No Open-C HLA-C licence assumption (FTO-14). Kyoto/CiRA reprogramming and source-line review (FTO-07) stays open under Gate 46 (2-Arm No-X)", f"{inj_zl} 2-Arm No-X", 1)
    require(mut_zl_spec != website_spec_text, "WAVE-T20 failed to construct unqualified licence-free website spec fixture")
    _expect_raises(
        lambda: run_gate_w9(mut_zl_spec, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T20_zero_licence_in_website_spec",
    )
    _expect_raises(
        lambda: audit_no_blanket_ip_clearance_language({"IIP_0076.md": f"Fallback is {inj_zl.lower()}."}),
        (RuntimeError,),
        "WAVE-T20_zero_licence_in_iip76",
    )
    _expect_raises(
        lambda: verify_morning_executive_brief(good_brief + f"\n{inj_zl} claim.\n", w7_doc),
        (RuntimeError,),
        "WAVE-T20_zero_licence_in_brief",
    )
    # Strip Kyoto/CiRA disclosure from OpenTrack.astro Hero Big Number -> MUST FAIL CLOSED!
    mut_hero_no_kyoto = re.sub(
        r"(\*\*Hero Big Number:\*\*[^\n]+)",
        lambda m: m.group(1).replace("Kyoto/CiRA", "academic"),
        website_spec_text,
        count=1,
    )
    require(mut_hero_no_kyoto != website_spec_text, "WAVE-T20 failed to construct stripped OpenTrack hero Kyoto/CiRA fixture")
    _expect_raises(
        lambda: run_gate_w9(mut_hero_no_kyoto, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T20_strip_kyoto_cira_from_opentrack_hero",
    )
    # Strip Kyoto/CiRA disclosure from Odds.astro p4 -> MUST FAIL CLOSED!
    mut_p4_no_kyoto = upd_c13.replace("Kyoto/CiRA licence on X-Open-v2", "academic terms on X-Open-v2")
    _expect_raises(
        lambda: audit_odds_p4_semantic_binding(website_spec_text, mut_p4_no_kyoto, w7_doc),
        (RuntimeError,),
        "WAVE-T20_strip_kyoto_cira_from_odds_p4",
    )
    # Reintroduce unpaired 66.76%-69.72% ATG range into Odds.astro p4 (literal AND interpolated) -> MUST FAIL CLOSED!
    mut_p4_atg_lit = upd_c13.replace(
        "optional 1-day Thymoglobuline and adverse-event downside.",
        "optional 1-day Thymoglobuline (66.76%\u201369.72%).",
    )
    _expect_raises(
        lambda: audit_odds_p4_semantic_binding(website_spec_text, mut_p4_atg_lit, w7_doc),
        (RuntimeError,),
        "WAVE-T20_unpaired_atg_literal_66p76_69p72_in_odds_p4",
    )
    mut_p4_atg_var = upd_c13.replace(
        "optional 1-day Thymoglobuline and adverse-event downside.",
        "optional 1-day Thymoglobuline ({t2v2Core3ArmAtgExact}%\u2013{t2v2Staged5ArmAtgExact}%).",
    )
    _expect_raises(
        lambda: audit_odds_p4_semantic_binding(website_spec_text, mut_p4_atg_var, w7_doc),
        (RuntimeError,),
        "WAVE-T20_unpaired_atg_var_in_odds_p4",
    )
    # Round 06 guardrails: reject hyphenated Kyoto/CiRA-licensed phrasing, stripped Tile 3/4 phi=0.25 G28A bindings,
    # stripped iCasp8/G49-03 holds, & stripped MELD-ATG 3-shift AE disclosures!
    inj_kl_upper = "-".join(("Kyoto/CiRA", "Licensed"))
    inj_kl_lower = "-".join(("Kyoto/CiRA", "licensed"))
    _expect_raises(
        lambda: audit_no_blanket_ip_clearance_language({"IIP_0076.md": f"X-Open-v2 is {inj_kl_upper}."}),
        (RuntimeError,),
        "WAVE-T20_kyoto_cira_licensed_upper_in_iip76",
    )
    _expect_raises(
        lambda: audit_no_blanket_ip_clearance_language({"DEC_157_158.md": f"X-Open-v2 is {inj_kl_lower}."}),
        (RuntimeError,),
        "WAVE-T20_kyoto_cira_licensed_lower_in_dec158",
    )
    _expect_raises(
        lambda: verify_morning_executive_brief(good_brief + f"\nX-Open-v2 {inj_kl_lower}.\n", w7_doc),
        (RuntimeError,),
        "WAVE-T20_kyoto_cira_licensed_in_brief",
    )
    mut_tile3_no_g28a_p25 = website_spec_text.replace(
        "Gate 28-A: {t2v2G28a3ArmAtgPhi025Exact}% nom / {t2v2G28a3ArmAtgAePhi025Exact}% AE",
        "core only",
        1,
    )
    require(mut_tile3_no_g28a_p25 != website_spec_text, "WAVE-T20 failed to construct Tile 3 stripped phi=0.25 G28A fixture")
    _expect_raises(
        lambda: run_gate_w9(mut_tile3_no_g28a_p25, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T20_tile3_missing_g28a_phi025",
    )
    mut_tile4_no_g28a_p25 = website_spec_text.replace(
        "Gate 28-A: {t2v2G28a5ArmAtgPhi025Exact}% nom / {t2v2G28a5ArmAtgAePhi025Exact}% AE",
        "core only",
        1,
    )
    require(mut_tile4_no_g28a_p25 != website_spec_text, "WAVE-T20 failed to construct Tile 4 stripped phi=0.25 G28A fixture")
    _expect_raises(
        lambda: run_gate_w9(mut_tile4_no_g28a_p25, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T20_tile4_missing_g28a_phi025",
    )
    syn_w6_ok = (
        "1-based closed 0-based half-open start=23247305;end=23247806 start=40882329;end=40882830 "
        f"{EXPECTED_OSH2B_3SITE_HOLD_STATUS} evaluate_gate0v_composite_release.py AP1903 "
        f"{EXPECTED_SECOND_DUAL_TRIGGER_HOLD_STATUS} {EXPECTED_ICASP8_EFFECTOR_HOLD_STATUS} "
        f"{EXPECTED_GATE5_MISSING_DENOM_HOLD} :4497 :4507 "
        f"{EXPECTED_GATE0V_STANDALONE_UNREG_HOLD} :6085 :6200 "
        f"{EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD} :3738 <= 2.0% anticipated_expiration 2037-03-29"
    )
    syn_dec155_156_ok = f"## DEC-155\nbody\n\n## DEC-156\n{syn_w6_ok}\n"
    audit_w6_iip74_dec156_tokens(syn_w6_ok, syn_dec155_156_ok)
    _expect_raises(
        lambda: audit_w6_iip74_dec156_tokens(syn_w6_ok.replace(EXPECTED_ICASP8_EFFECTOR_HOLD_STATUS, "REMOVED"), syn_dec155_156_ok),
        (RuntimeError,),
        "WAVE-T20_w6_iip74_missing_icasp8_hold",
    )
    _expect_raises(
        lambda: audit_w6_iip74_dec156_tokens(syn_w6_ok, syn_dec155_156_ok.replace(EXPECTED_ICASP8_EFFECTOR_HOLD_STATUS, "REMOVED")),
        (RuntimeError,),
        "WAVE-T20_w6_dec156_missing_icasp8_hold",
    )
    syn_iip73_ok = (
        f"{EXPECTED_WS6_SLAB_THICKNESS_SCOPE} 80.05 2.9988593 2.9994522 {EXPECTED_WS6_SUBMICRON_PROBE_VERDICT} "
        "Google Patents publication screening "
        "2.9976758 2.9982681 3.0236596 3.0232520 3.1233891 3.1228950 "
        "n2_equilibration_tau_assumption_min 30.0 60.0 14.5124 4.38 tau_n2 non-physiological > 800 m "
        "EP3474911B1 :4357 :4448 formula (VI) aryl-amino US11383008B2 :5760 "
        "method_route_avoidance_establishes_product_claim_13_non_coverage "
        f"EP2225331B1 {EXPECTED_EP2225331B1_HOLD_STATUS} EP2370021B1 2019-11-26 2021-08-31 "
        f"US12559867B2 {EXPECTED_US12559867B2_HOLD_STATUS} "
        f"US12049645B2 Claim 13 EP4194548B1 {EXPECTED_EP4194548B1_HOLD_STATUS} EP4691479A3 "
        "EP3472303B1 US10633635B2 US20240417693A1 US11952591B2 UCN0646 UNC0646 equivalence counsel "
        "US8012500B2 US8444630B2 US9540630B2 separately charted distinct priority chains "
        f"{EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW} {EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION} "
        "reference lateral origin (0, 0) (0.07, 0.07) 3.0000877 2.9995214 8.07 42.75 8.17 67.37 descent-plus-post-landing "
        "54.89 56.30 61.71 "
        f"{EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION} {EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS} "
        f"{EXPECTED_WS6_GROUND_WAVEFORM_SCOPE} {EXPECTED_WS6_GROUND_STATUS} {EXPECTED_WS6_PO2_EXTREMA_PRECISION} "
        f"{EXPECTED_HARVARD_GSIS_CLASSIFICATION} 2034-10-14 14.43710 13.14615 "
        "4.0426 685.5018 689.5444 163.531 160.437 162.166 224.09 228.91 "
        "15 discrete P_atm(t) = P_start + v1.7.8 v1.14.0 v1.16.0 v2.14.0 27/27 WS7-T27 28/28 WAVE-T28 "
        f"{EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE} {EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE} {EXPECTED_WS6_OFF_CENTER_SIZING_STATUS} "
        "US5705583A crosslinking 0.00 mol% pMPC [0.5, 260.0] 260.0 mmHg extrapolation"
    )
    syn_iip74_ok = (
        f"{EXPECTED_GATE5_MISSING_DENOM_HOLD} :4497 :4507 "
        f"{EXPECTED_GATE0V_STANDALONE_UNREG_HOLD} :6085 :6200 "
        f"{EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD} :3738 <= 2.0% anticipated_expiration 2037-03-29 "
        "UCSC LiftOver :110 :679 unverified; 1e-18 tolerance :4560 :4583 :4595 vs independently recomputed <= 1e-8 :4586; "
        "verify_iip0043_wholegraft_gate0v_and_calibration.py:5608 INAPPLICABLE_SILENT_STATE_DENOMINATOR "
        f"{EXPECTED_G48_07_INDIRECT_DENOM_HOLD} oq012_clonogenic_regrowth_pass independent unconditionally regardless of statistical power "
        ":4464 :4576 :5367 decision-eligible Fixture 103 Fixture 104 "
        "evaluate_gate0v_composite_release.py :373 :387 wetlab_contract.py :7693 :7717 :7800 composite whole-product release authority "
        "v1.14.0 v1.16.0 v2.14.0 27/27 WS7-T27 28/28 WAVE-T28 "
        "pre_ap1903_lineage_input_cells_n :7735 :7942 :15852 60-digit 80-digit "
        "monomer iPTM 0.9820-0.9862 vs homodimer iPTM 0.4617-0.6789 "
        "unenumerated extra lineage record inside native 5-lineage block yields HOLD when clean or FAIL_HARD_STOP when adverse. "
        "G48-02 state-matched CDK1_300 EXEMPT cross-state Ki67+ HOLD "
        "G48-03 H0_eq H0_DE mutually exclusive FAIL PASS HOLD "
        "G48-07 U_esc,total <= 1e-4 (total-input) & U_esc,cond <= 1e-3 (infected population at risk) apply strictly to the 10 infected CVB4/HCMV combinations "
        "(15 uninfected have no infection-conditional denominator), HOWEVER ANY supplied adverse observation "
        "[caspase-3/9 < 5.0x OR viable viral-positive survivor vk >= 1] ALWAYS triggers FAIL_HARD_STOP in ANY of the 25 combinations "
        "(both the 10 infected AND any of the 15 uninfected combinations when supplied). "
        "supplemental_hpsc_pre_diff_bank_qc outside the native 5-lineage HOLD_UNRECOGNIZED_LINEAGE_KEY_GATE0V_KILL_* "
        "G48-08 GATE-34 gate5_panlineage_clonogenic_record tested_cells_n clonogenic_fraction_f "
        "spike_in_detection_efficiency_eta effective_clonogenic_trials_n_eff 299,573,228 "
        f"48/48 rather than exact numerical equality {EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS}"
    )
    syn_iip75_ok = (
        f"G49-03 hold: {EXPECTED_G49_03_STAGE0_HOLD_STATUS} {EXPECTED_G49_03_SNV_HOLD_STATUS} "
        "GATE-46 FTO-08 baseline projection Broad Oct 15, 2033 MilliporeSigma US 10,731,181 B2 Dec 5, 2033 (EP3138910 unverified) CVC proposed Stage-0 off-target nomination "
        "US10975393B2 adjusted 2037-11-13 vs US11827900B2 anticipated 2037-08-24 "
        "WO2018039448A1 no verbatim US20240092844A1 (University of Toronto; New York University) 2024-03-21 Claim 1 ONLY 1\u201320 2\u201320 "
        "WO2023097406A1 US20250191685A1 University of Toronto alone declared A1 count 27 Claim 1 ONLY "
        "2026-05-15 2026-06-18 2026-06-24 register no amended provisional "
        "marginal union-bound sufficient condition 190% 94% 97% 91% 93.3488% two-arm risk-difference single-arm "
        "UCB_95 LCB_95 COMPLETELY WITHDRAWN Tier 1 FAIL Tier 2 PASS STRICTLY HELD Tier 3 HOLD "
        "Miettinen\u2013Nurminen Nominal 95% LCB_95(\u0394) Miettinen\u2013Nurminen Nominal 95% UCB_95(\u0394) "
        "Newcombe\u2013Wilson planned Stage-0 concordant cross-check "
        "-0.01017715% -0.00705217% -0.13306089% -0.13876768% "
        "Clopper illustrative diagnostic v1.14.0 v1.16.0 v2.14.0 27/27 WS7-T27 28/28 WAVE-T28"
    )
    syn_iip76_ok = (
        "MELD-ATG AE shifts: +2.5 pp H3, c3=0.952, c4_u_nonO2=0.945, c4_u_base=0.935, -0.015 routes; "
        f"WS7 v2.14.0 27/27 WS7-T27 Wave v1.16.0 28/28 WAVE-T28 WS6 v1.7.8 v1.14.0 "
        f"{EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE} "
        "gate28a_ae_downside_dependence_disclosed_and_labeled ws6_v177_slab_thickness_and_tau_n2_verified "
        "ws6_v178_submicron_swelled_probe_verified single_round_unrounded_deltas_and_strassen_verified "
        "0.9801 [65.40, 71.82] 80.05 2.9988593 2.9994522 UCSC LiftOver 1e-18 private_upstream_foldin "
        "Dinic Strassen coupling footnote d123 d4_mod; Dinic Strassen coupling footnote; Dinic Strassen coupling footnote; "
        "73.950605 73.024355 0.926250 89.549395 90.475645 62.901640 63.336543 0.434903 "
        "64.610671 65.024168 0.413497 66.241958 66.717642 0.475684 67.763200 68.219830 0.456630 "
        "63.538205 63.985843 0.447638 65.129813 65.557516 0.427703 E6_AE_Downside_5Arm_ATG :8948 "
        "Arm-Z 72.476847 73.223551 44.858390 44.795510 45.295012 45.219651 0.062880 0.075361 "
        f"{EXPECTED_WS6_SLAB_THICKNESS_SCOPE} 3.0236596 3.1233891 n2_equilibration_tau_assumption_min 14.5124 4.38 "
        "EP3474911B1 formula (VI) aryl-amino :4357 :4448 "
        f"{EXPECTED_GATE5_MISSING_DENOM_HOLD} :4497 :4507 "
        f"{EXPECTED_GATE0V_STANDALONE_UNREG_HOLD} :6085 :6200 {EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD} :3738 <= 2.0% anticipated_expiration 2037-03-29 "
        "PMAIP1_KD CRISPRi knockdown — not a genetic knockout; "
        "oq012_clonogenic_regrowth_pass independently of statistical power :4464 :4576 :5367 "
        "evaluate_gate0v_composite_release.py wetlab_contract.py UCN0646 UNC0646 "
        f"{EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION} 3.0000877 2.9995214 descent-plus-post-landing "
        f"US12049645B2 Claim 13 EP4194548B1 {EXPECTED_EP4194548B1_HOLD_STATUS} "
        f"{EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW} 54.89 56.30 61.71 :7735 :7942 :15852 "
        f"{EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION} "
        f"{EXPECTED_WS6_FLIGHT_CONVERGENCE_STATUS} {EXPECTED_WS6_GROUND_WAVEFORM_SCOPE} "
        f"{EXPECTED_WS6_GROUND_STATUS} {EXPECTED_WS6_PO2_EXTREMA_PRECISION} {EXPECTED_HARVARD_GSIS_CLASSIFICATION} "
        f"US12559867B2 {EXPECTED_US12559867B2_HOLD_STATUS} {EXPECTED_G48_07_INDIRECT_DENOM_HOLD} "
        "Fixture 103 Fixture 104 decision-eligible total-input infected-population-at-risk "
        "2034-10-14 14.43710 13.14615 4.0426 685.5018 689.5444 163.531 160.437 162.166 224.09 228.91 P_atm(t) = P_start + "
        f"{EXPECTED_WS6_PLACEMENT_GEOMETRY_SCOPE} {EXPECTED_WS6_BRUSH_MODEL_PARAMETER_SCOPE} {EXPECTED_WS6_OFF_CENTER_SIZING_STATUS} "
        f"NKCALM inferred structural MD skipped no cellular; JP7900832B2 {EXPECTED_JP7900832B2_HOLD_STATUS} operative Japanese grant FcR; "
        "U_esc,total <= 1e-4 & U_esc,cond <= 1e-3 apply strictly to the 10 infected CVB4/HCMV combinations, "
        "HOWEVER ANY supplied adverse caspase-3/9 < 5.0x OR vk >= 1 ALWAYS triggers FAIL_HARD_STOP in ANY of the 25 combinations "
        "(both the 10 infected AND any of the 15 uninfected combinations when supplied)."
    )
    syn_dec155_156_v13_ok = f"## DEC-155\n{syn_iip73_ok}\n\n## DEC-156\n{syn_iip74_ok}\n"
    syn_dec158_hdr = (
        "## DEC-158 — Zero-Drug Core / `Gate 28-A`: 63.71%/65.00% & 66.87%/67.77%; "
        "Optional 1-Day Thymoglobuline `MELD-ATG` Core / `Gate 28-A`: 66.76%/68.11% & 69.72%/70.65%"
    )
    syn_dec157_158_ok = f"## DEC-157\n{syn_iip75_ok}\n\n{syn_dec158_hdr}\n{syn_iip76_ok}\n"
    audit_w7_cross_iip_governance_disclosures(
        iip73_text=syn_iip73_ok,
        iip74_text=syn_iip74_ok,
        iip75_text=syn_iip75_ok,
        iip76_text=syn_iip76_ok,
        dec155_156_text=syn_dec155_156_v13_ok,
        dec157_158_text=syn_dec157_158_ok,
    )
    _expect_raises(
        lambda: audit_w7_cross_iip_governance_disclosures(
            iip73_text=syn_iip73_ok + " >= 48.05 mL",
            iip74_text=syn_iip74_ok,
            iip75_text=syn_iip75_ok,
            iip76_text=syn_iip76_ok,
            dec155_156_text=syn_dec155_156_v13_ok,
            dec157_158_text=syn_dec157_158_ok,
        ),
        (RuntimeError,),
        "WAVE-T20_w7_iip73_48p05_ml_forbidden",
    )
    _expect_raises(
        lambda: audit_w7_cross_iip_governance_disclosures(
            iip73_text=syn_iip73_ok + " " + inj_counsel,
            iip74_text=syn_iip74_ok,
            iip75_text=syn_iip75_ok,
            iip76_text=syn_iip76_ok,
            dec155_156_text=syn_dec155_156_v13_ok,
            dec157_158_text=syn_dec157_158_ok,
        ),
        (RuntimeError,),
        "WAVE-T20_w7_iip73_counsel_confirmed_forbidden",
    )
    _expect_raises(
        lambda: audit_w7_cross_iip_governance_disclosures(
            iip73_text=syn_iip73_ok,
            iip74_text=syn_iip74_ok.replace(":5608", ""),
            iip75_text=syn_iip75_ok,
            iip76_text=syn_iip76_ok,
            dec155_156_text=syn_dec155_156_v13_ok,
            dec157_158_text=syn_dec157_158_ok,
        ),
        (RuntimeError,),
        "WAVE-T20_w7_iip74_missing_5608",
    )
    _expect_raises(
        lambda: audit_w7_cross_iip_governance_disclosures(
            iip73_text=syn_iip73_ok,
            iip74_text=syn_iip74_ok,
            iip75_text=syn_iip75_ok.replace(EXPECTED_G49_03_STAGE0_HOLD_STATUS, "REMOVED"),
            iip76_text=syn_iip76_ok,
            dec155_156_text=syn_dec155_156_v13_ok,
            dec157_158_text=syn_dec157_158_ok,
        ),
        (RuntimeError,),
        "WAVE-T20_w7_iip75_missing_g49_03_hold",
    )
    _expect_raises(
        lambda: audit_w7_cross_iip_governance_disclosures(
            iip73_text=syn_iip73_ok,
            iip74_text=syn_iip74_ok,
            iip75_text=syn_iip75_ok,
            iip76_text=syn_iip76_ok,
            dec155_156_text=syn_dec155_156_v13_ok,
            dec157_158_text=syn_dec157_158_ok.replace(EXPECTED_G49_03_SNV_HOLD_STATUS, "REMOVED"),
        ),
        (RuntimeError,),
        "WAVE-T20_w7_dec157_missing_snv_hold",
    )
    for drop_shift in ("+2.5", "0.952", "0.945", "0.935", "c4_u_base"):
        _expect_raises(
            lambda ds=drop_shift: audit_w7_cross_iip_governance_disclosures(
                iip73_text=syn_iip73_ok,
                iip74_text=syn_iip74_ok,
                iip75_text=syn_iip75_ok,
                iip76_text=syn_iip76_ok.replace(ds, "X"),
                dec155_156_text=syn_dec155_156_v13_ok,
                dec157_158_text=syn_dec157_158_ok,
            ),
            (RuntimeError,),
            f"WAVE-T20_w7_iip76_missing_ae_shift_{drop_shift}",
        )
        _expect_raises(
            lambda ds=drop_shift: audit_w7_cross_iip_governance_disclosures(
                iip73_text=syn_iip73_ok,
                iip74_text=syn_iip74_ok,
                iip75_text=syn_iip75_ok,
                iip76_text=syn_iip76_ok,
                dec155_156_text=syn_dec155_156_v13_ok,
                dec157_158_text=syn_dec157_158_ok.replace(ds, "X"),
            ),
            (RuntimeError,),
            f"WAVE-T20_w7_dec158_missing_ae_shift_{drop_shift}",
        )
    cases.append({"test_id": "WAVE-T20", "passed": True, "summary": "W6/W7/W9 & Round 07..12 cross-IIP gate failed closed on unqualified licence-free/hyphenated Kyoto/CiRA phrasing, stripped Kyoto/CiRA or Tile 3/4 phi=0.25 G28A bindings, unpaired ATG in Odds p4, >=48.05 mL, premature counsel-clearance phrase, missing iCasp8/G48-07/G49-03/SNV holds, and stripped coordinated H4 AE shifts"})

    # WAVE-T21: Full End-to-End OpenTrack.astro 31-Variable Source-Key & Receipt Value Verification inside run_gate_w9 (4 negative tamper tests + 1 positive control)
    # Negative 1 (Missing Source Key): Delete "track2V2StagedGate28A5ArmMeldAtgAeDownsidePhi025Pct" from §2.1 JSON (keeping JSON valid 42-key) -> run_gate_w9 MUST FAIL CLOSED!
    mut_t21_missing_key = website_spec_text.replace(
        ',\n  "track2V2StagedGate28A5ArmMeldAtgAeDownsidePhi025Pct": 70.96\n',
        "\n",
        1,
    )
    require(mut_t21_missing_key != website_spec_text, "WAVE-T21 failed to construct Negative 1 missing source key fixture")
    err_t21_n1 = _expect_raises(
        lambda: run_gate_w9(mut_t21_missing_key, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T21_neg1_missing_section2p1_source_key",
    )
    require("W9_SPEC_SECTION2P1_KEY_COUNT_OR_SET_MISMATCH" in err_t21_n1, f"WAVE-T21 Neg 1 unexpected error: {err_t21_n1}")

    # Negative 2 (Tampered Headline Value 97.00): Change "track2V2EarnedCore3ArmZeroDrugModularPct": 63.71 -> 97.00 (both JSON-only AND JSON + inline display comment) -> run_gate_w9 MUST FAIL CLOSED against w7_doc!
    mut_t21_val_only = website_spec_text.replace(
        '"track2V2EarnedCore3ArmZeroDrugModularPct": 63.71,',
        '"track2V2EarnedCore3ArmZeroDrugModularPct": 97.00,',
        1,
    )
    require(mut_t21_val_only != website_spec_text, "WAVE-T21 failed to construct Negative 2 tampered value fixture")
    err_t21_n2a = _expect_raises(
        lambda: run_gate_w9(mut_t21_val_only, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T21_neg2a_tampered_headline_97p00_json_only",
    )
    require("W9_SPEC_SECTION2P1_VALUE_MISMATCH" in err_t21_n2a, f"WAVE-T21 Neg 2a unexpected error: {err_t21_n2a}")
    mut_t21_val_and_comment = mut_t21_val_only.replace(
        "`const t2v2Core3ArmZdExact = oddsPortfolioScenarios.track2V2EarnedCore3ArmZeroDrugModularPct.toFixed(2);` (`63.71`)",
        "`const t2v2Core3ArmZdExact = oddsPortfolioScenarios.track2V2EarnedCore3ArmZeroDrugModularPct.toFixed(2);` (`97.00`)",
        1,
    )
    require(mut_t21_val_and_comment != mut_t21_val_only, "WAVE-T21 failed to construct Negative 2b tampered comment fixture")
    err_t21_n2b = _expect_raises(
        lambda: run_gate_w9(mut_t21_val_and_comment, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T21_neg2b_tampered_headline_97p00_json_and_comment",
    )
    require("W9_SPEC_SECTION2P1_VALUE_MISMATCH" in err_t21_n2b, f"WAVE-T21 Neg 2b unexpected error: {err_t21_n2b}")

    # Negative 3 (Missing Display-Variable Assignment): Delete one `const t2v2... = ...` binding line from §2.3 item 3 -> run_gate_w9 MUST FAIL CLOSED!
    target_t21_del_line = (
        "     * `t2v2G28a5ArmAtgAePhi025Exact`: "
        "`const t2v2G28a5ArmAtgAePhi025Exact = oddsPortfolioScenarios.track2V2StagedGate28A5ArmMeldAtgAeDownsidePhi025Pct.toFixed(2);` (`70.96`)\n"
    )
    mut_t21_missing_assign = website_spec_text.replace(target_t21_del_line, "", 1)
    require(mut_t21_missing_assign != website_spec_text, "WAVE-T21 failed to construct Negative 3 missing display-variable assignment fixture")
    err_t21_n3 = _expect_raises(
        lambda: run_gate_w9(mut_t21_missing_assign, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T21_neg3_missing_display_variable_assignment",
    )
    require("W9_OPENTRACK_31_VARIABLE_COUNT_MISMATCH" in err_t21_n3, f"WAVE-T21 Neg 3 unexpected error: {err_t21_n3}")

    # Negative 4 (Misbound Source Key): Rebind `t2v2Core3ArmZdExact` to `track2V2Staged5ArmZeroDrugModularPct` (both raw & with matching comment 66.87) -> run_gate_w9 MUST FAIL CLOSED!
    mut_t21_misbound = website_spec_text.replace(
        "`const t2v2Core3ArmZdExact = oddsPortfolioScenarios.track2V2EarnedCore3ArmZeroDrugModularPct.toFixed(2);` (`63.71`)",
        "`const t2v2Core3ArmZdExact = oddsPortfolioScenarios.track2V2Staged5ArmZeroDrugModularPct.toFixed(2);` (`66.87`)",
        1,
    )
    require(mut_t21_misbound != website_spec_text, "WAVE-T21 failed to construct Negative 4 misbound source key fixture")
    err_t21_n4 = _expect_raises(
        lambda: run_gate_w9(mut_t21_misbound, ws6_doc, w7_doc),
        (RuntimeError,),
        "WAVE-T21_neg4_misbound_source_key",
    )
    require("W9_OPENTRACK_MISBOUND_SOURCE_KEY_OR_FORMATTER" in err_t21_n4, f"WAVE-T21 Neg 4 unexpected error: {err_t21_n4}")

    # Positive Control: Live unmodified WEBSITE_TRACK2_V2_DELTA_SPEC.md passes with 31/31 display variables & 43/43 §2.1 keys verified against WS7 v2.13.0!
    pos_w9_res, _pos_cur, _pos_upd = run_gate_w9(website_spec_text, ws6_doc, w7_doc)
    require(
        pos_w9_res["passed"] is True
        and pos_w9_res["section_2p1_43_keys_verified_against_ws7"] is True
        and pos_w9_res["section_2p1_43_keys_count"] == 43
        and pos_w9_res["opentrack_31_display_bindings_verified"] is True
        and pos_w9_res["opentrack_31_display_bindings_count"] == 31
        and pos_w9_res["opentrack_31_placeholders_exact_1to1_parity"] is True,
        "WAVE-T21 positive control failed on unmodified WEBSITE_TRACK2_V2_DELTA_SPEC.md",
    )
    cases.append({"test_id": "WAVE-T21", "passed": True, "summary": "Full end-to-end W9 OpenTrack.astro 31-variable & §2.1 43-key WS7 v2.13.0 verifier rejected missing source key, tampered 97.00 headline (with or without comment tamper), missing display-variable assignment, and misbound source key, and passed unmodified live spec (31/31 bindings & 43/43 keys)"})

    # WAVE-T22: Cross-IIP P1 Regression Guard in Gate W7 — proves W7 FAILS CLOSED if MORNING_EXECUTIVE_BRIEF.md, IIP-0076, or DEC-158 narrows vk >= 1 / caspase-3/9 < 5.0x FAIL_HARD_STOP strictly to the 10 infected combinations (dropping universal 25-cell adverse hard-stop), plus Round 08 G48 & WS4 Tier-3 supersession regressions!
    active_brief_t22 = brief_text if brief_text is not None else good_brief
    active_ws4_t3_t22 = (
        ws4_t3_report_text
        if ws4_t3_report_text is not None
        else (
            f"SUPERSESSION NOTICE: IIP-0075 (v1.8.0) {EXPECTED_G49_03_STAGE0_HOLD_STATUS} "
            f"{EXPECTED_G49_03_SNV_HOLD_STATUS}\n# WS4 Tier-3\n"
        )
    )
    # (1) Mutate MORNING_EXECUTIVE_BRIEF.md so vk >= 1 / caspase-3/9 < 5.0x FAIL_HARD_STOP is narrowed strictly to the 10 infected combos -> W7 MUST FAIL CLOSED!
    mut_brief_narrow = re.sub(
        r"in\s+ANY\s+of\s+the\s+`?25`?\s+regime[\u2013-]lineage\s+combinations(?:\*\*)?\s*\[both[^\]]+\]",
        "strictly in the `10` infected CVB4/HCMV combinations** [the `15` uninfected combinations are excluded from FAIL_HARD_STOP]",
        active_brief_t22,
        count=1,
    )
    require(mut_brief_narrow != active_brief_t22, "WAVE-T22 failed to construct narrowed brief fixture")
    err_t22_brief = _expect_raises(
        lambda: run_gate_w7(
            ws6_doc,
            w7_doc,
            iip73_text,
            iip76_text,
            dec155_156_text,
            dec157_158_text,
            website_spec_text,
            iip74_text=iip74_text,
            iip75_text=iip75_text,
            ws7_report_text=ws7_report_text,
            gy041_text=gy041_text,
            brief_text=mut_brief_narrow,
            ws4_t3_report_text=active_ws4_t3_t22,
        ),
        (RuntimeError,),
        "WAVE-T22_brief_narrowed_to_10_infected",
    )
    require(
        "G48_07_ADVERSE_VETO_NARROWED_TO_10_INFECTED" in err_t22_brief
        or "G48_07_MISSING_UNIVERSAL_25_ADVERSE_HARD_STOP" in err_t22_brief,
        f"WAVE-T22 brief unexpected error: {err_t22_brief}",
    )
    # Also verify stripping universal 25-cell clause cleanly (without extra trigger text) still fails closed on BRIEF
    mut_brief_drop25 = re.sub(
        r"in\s+ANY\s+of\s+the\s+`?25`?\s+regime[\u2013-]lineage\s+combinations(?:\*\*)?\s*\[both[^\]]+\]",
        "for infected viral challenges only",
        active_brief_t22,
        count=1,
    )
    require(mut_brief_drop25 != active_brief_t22, "WAVE-T22 failed to construct dropped-25 brief fixture")
    err_t22_brief_d25 = _expect_raises(
        lambda: run_gate_w7(
            ws6_doc,
            w7_doc,
            iip73_text,
            iip76_text,
            dec155_156_text,
            dec157_158_text,
            website_spec_text,
            iip74_text=iip74_text,
            iip75_text=iip75_text,
            ws7_report_text=ws7_report_text,
            gy041_text=gy041_text,
            brief_text=mut_brief_drop25,
            ws4_t3_report_text=active_ws4_t3_t22,
        ),
        (RuntimeError,),
        "WAVE-T22_brief_dropped_universal_25_hard_stop",
    )
    require(
        "G48_07_MISSING_UNIVERSAL_25_ADVERSE_HARD_STOP" in err_t22_brief_d25,
        f"WAVE-T22 brief drop25 unexpected error: {err_t22_brief_d25}",
    )

    # (2) Mutate live IIP-0076 so vk >= 1 / caspase-3/9 < 5.0x FAIL_HARD_STOP is narrowed strictly to the 10 infected combos -> W7 MUST FAIL CLOSED!
    mut_iip76_narrow = re.sub(
        r"in\s+ANY\s+of\s+the\s+`?25`?\s+regime[\u2013-]lineage\s+combinations(?:\*\*)?\s*\(both[^)]+\)",
        "strictly in the `10` infected CVB4/HCMV combinations** (strictly to the 10 infected combinations only)",
        iip76_text,
    )
    require(mut_iip76_narrow != iip76_text, "WAVE-T22 failed to construct narrowed IIP-0076 fixture")
    err_t22_iip76 = _expect_raises(
        lambda: run_gate_w7(
            ws6_doc,
            w7_doc,
            iip73_text,
            mut_iip76_narrow,
            dec155_156_text,
            dec157_158_text,
            website_spec_text,
            iip74_text=iip74_text,
            iip75_text=iip75_text,
            ws7_report_text=ws7_report_text,
            gy041_text=gy041_text,
            brief_text=active_brief_t22,
            ws4_t3_report_text=active_ws4_t3_t22,
        ),
        (RuntimeError,),
        "WAVE-T22_iip0076_narrowed_to_10_infected",
    )
    require(
        "G48_07_ADVERSE_VETO_NARROWED_TO_10_INFECTED" in err_t22_iip76
        or "G48_07_MISSING_UNIVERSAL_25_ADVERSE_HARD_STOP" in err_t22_iip76,
        f"WAVE-T22 IIP-0076 unexpected error: {err_t22_iip76}",
    )

    # (3) Mutate live DEC-158 so vk >= 1 / caspase-3/9 < 5.0x FAIL_HARD_STOP is narrowed strictly to the 10 infected combos -> W7 MUST FAIL CLOSED!
    mut_dec158_narrow = re.sub(
        r"in\s+ANY\s+of\s+the\s+`?25`?\s+regime[\u2013-]lineage\s+combinations(?:\*\*)?\s*\[both[^\]]+\]",
        "strictly in the `10` infected CVB4/HCMV combinations** [excluding uninfected regimes from FAIL_HARD_STOP; :7735, :7942, :15852]",
        dec157_158_text,
    )
    require(mut_dec158_narrow != dec157_158_text, "WAVE-T22 failed to construct narrowed DEC-158 fixture")
    err_t22_dec158 = _expect_raises(
        lambda: run_gate_w7(
            ws6_doc,
            w7_doc,
            iip73_text,
            iip76_text,
            dec155_156_text,
            mut_dec158_narrow,
            website_spec_text,
            iip74_text=iip74_text,
            iip75_text=iip75_text,
            ws7_report_text=ws7_report_text,
            gy041_text=gy041_text,
            brief_text=active_brief_t22,
            ws4_t3_report_text=active_ws4_t3_t22,
        ),
        (RuntimeError,),
        "WAVE-T22_dec158_narrowed_to_10_infected",
    )
    require(
        "G48_07_ADVERSE_VETO_NARROWED_TO_10_INFECTED" in err_t22_dec158
        or "G48_07_MISSING_UNIVERSAL_25_ADVERSE_HARD_STOP" in err_t22_dec158,
        f"WAVE-T22 DEC-158 unexpected error: {err_t22_dec158}",
    )

    # (4) Round 08 G48-02/03/07/08 regression on live IIP-0074 & WS4 Tier-3 supersession regression -> W7 MUST FAIL CLOSED!
    for r8_drop_tok in ("CDK1_300", "H0_eq", "supplemental_hpsc_pre_diff_bank_qc", "gate5_panlineage_clonogenic_record"):
        mut_74 = iip74_text.replace(r8_drop_tok, "REMOVED_TOKEN")
        require(mut_74 != iip74_text, f"WAVE-T22 failed to drop {r8_drop_tok} from IIP-0074")
        _expect_raises(
            lambda m74=mut_74: run_gate_w7(
                ws6_doc,
                w7_doc,
                iip73_text,
                iip76_text,
                dec155_156_text,
                dec157_158_text,
                website_spec_text,
                iip74_text=m74,
                iip75_text=iip75_text,
                ws7_report_text=ws7_report_text,
                gy041_text=gy041_text,
                brief_text=active_brief_t22,
                ws4_t3_report_text=active_ws4_t3_t22,
            ),
            (RuntimeError,),
            f"WAVE-T22_iip74_missing_{r8_drop_tok}",
        )
    mut_ws4_t3_stale = active_ws4_t3_t22.replace("v1.8.0", "v1.7.0")
    require(mut_ws4_t3_stale != active_ws4_t3_t22, "WAVE-T22 failed to construct stale WS4 Tier-3 supersession fixture")
    _expect_raises(
        lambda: run_gate_w7(
            ws6_doc,
            w7_doc,
            iip73_text,
            iip76_text,
            dec155_156_text,
            dec157_158_text,
            website_spec_text,
            iip74_text=iip74_text,
            iip75_text=iip75_text,
            ws7_report_text=ws7_report_text,
            gy041_text=gy041_text,
            brief_text=active_brief_t22,
            ws4_t3_report_text=mut_ws4_t3_stale,
        ),
        (RuntimeError,),
        "WAVE-T22_ws4_t3_stale_v1p7_0_supersession",
    )

    # (5) Positive control: unmodified live inputs pass run_gate_w7 cleanly with universal 25-cell adverse hard-stop verified
    pos_w7_res = run_gate_w7(
        ws6_doc,
        w7_doc,
        iip73_text,
        iip76_text,
        dec155_156_text,
        dec157_158_text,
        website_spec_text,
        iip74_text=iip74_text,
        iip75_text=iip75_text,
        ws7_report_text=ws7_report_text,
        gy041_text=gy041_text,
        brief_text=active_brief_t22,
        ws4_t3_report_text=active_ws4_t3_t22,
    )
    require(
        pos_w7_res["passed"] is True
        and pos_w7_res["cross_iip_governance_audit"]["g48_07_universal_25_adverse_hard_stop_verified"] is True,
        "WAVE-T22 positive control failed on unmodified live documents",
    )
    cases.append({"test_id": "WAVE-T22", "passed": True, "summary": "Cross-IIP P1 Regression Guard in W7 failed closed when MORNING_EXECUTIVE_BRIEF.md, IIP-0076, or DEC-158 narrowed vk >= 1 / caspase-3/9 < 5.0x FAIL_HARD_STOP strictly to the 10 infected combinations (or dropped universal 25-cell hard-stop), rejected missing Round 08 G48-02/03/07/08 & stale WS4 Tier-3 supersession tokens, and passed unmodified live documents"})

    # WAVE-T23: Round 09 Fail-Closed Regression Guard in Gate W7 (in-memory, 0 disk writes; works identically in staged & installed modes!)
    def _run_w7_mut(**overrides: Any) -> dict[str, Any]:
        kw: dict[str, Any] = {
            "ws6_doc": ws6_doc,
            "w7_doc": w7_doc,
            "iip73_text": iip73_text,
            "iip76_text": iip76_text,
            "dec155_156_text": dec155_156_text,
            "dec157_158_text": dec157_158_text,
            "website_spec_text": website_spec_text,
            "iip74_text": iip74_text,
            "iip75_text": iip75_text,
            "ws7_report_text": ws7_report_text,
            "gy041_text": gy041_text,
            "brief_text": active_brief_t22,
            "ws4_t3_report_text": active_ws4_t3_t22,
        }
        kw.update(overrides)
        return run_gate_w7(**kw)

    # (1) Removing linear-ramp ground waveform scope, reverting to unconstrained monotonic ground wording, OR injecting stale 0.7707 gap in IIP-0073 / DEC-155 / IIP-0076 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip73_text", iip73_text, "iip73"),
        ("dec155_156_text", dec155_156_text, "dec155"),
        ("iip76_text", iip76_text, "iip76"),
    ):
        mut_drop_wf = orig_txt.replace(EXPECTED_WS6_GROUND_WAVEFORM_SCOPE, "UNSCOPED_GROUND_WAVEFORM")
        require(mut_drop_wf != orig_txt, f"WAVE-T23 failed to strip waveform scope in {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_wf: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T23_{lbl_tag}_missing_linear_ramp_waveform_scope",
        )
        mut_uncon_mono = (
            orig_txt.replace("\n## DEC-156", "\nAny monotonic ground ascent up to 1,000 m passes.\n\n## DEC-156", 1)
            if lbl_tag == "dec155"
            else orig_txt + "\nAny monotonic ground ascent up to 1,000 m passes.\n"
        )
        require(mut_uncon_mono != orig_txt, f"WAVE-T23 failed to inject unconstrained monotonic wording in {lbl_tag}")
        err_mono = _expect_raises(
            lambda fk=field_key, mt=mut_uncon_mono: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T23_{lbl_tag}_unconstrained_monotonic_ground_wording",
        )
        require(
            "UNCONSTRAINED_MONOTONIC_GROUND_WORDING_FORBIDDEN" in err_mono,
            f"WAVE-T23 {lbl_tag} monotonic unexpected error: {err_mono}",
        )
        mut_stale_7707 = orig_txt + "\nStale 0.7707 mmHg gap.\n"
        _expect_raises(
            lambda fk=field_key, mt=mut_stale_7707: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T23_{lbl_tag}_stale_0p7707_gap",
        )
    mut_iip73_arb = iip73_text.replace("NOT arbitrary monotonic waveforms", "arbitrary monotonic waveforms", 1)
    require(mut_iip73_arb != iip73_text, "WAVE-T23 failed to construct unnegated arbitrary monotonic fixture in IIP-0073")
    err_arb = _expect_raises(
        lambda: _run_w7_mut(iip73_text=mut_iip73_arb),
        (RuntimeError,),
        "WAVE-T23_iip73_unnegated_arbitrary_monotonic",
    )
    require(
        "UNNEGATED_ARBITRARY_MONOTONIC_GROUND_WORDING_FORBIDDEN" in err_arb,
        f"WAVE-T23 unnegated arbitrary monotonic unexpected error: {err_arb}",
    )

    # (2) Omitting oq012_clonogenic_regrowth_pass OR INAPPLICABLE_SILENT_STATE_DENOMINATOR in IIP-0074 / DEC-156 -> MUST FAIL CLOSED!
    for tok_74 in ("oq012_clonogenic_regrowth_pass", "INAPPLICABLE_SILENT_STATE_DENOMINATOR"):
        mut_74_drop = iip74_text.replace(tok_74, "REMOVED_R9_TOKEN")
        require(mut_74_drop != iip74_text, f"WAVE-T23 failed to strip {tok_74} from IIP-0074")
        _expect_raises(
            lambda mt=mut_74_drop: _run_w7_mut(iip74_text=mt),
            (RuntimeError,),
            f"WAVE-T23_iip74_missing_{tok_74}",
        )
        mut_d156_drop = dec155_156_text.replace(tok_74, "REMOVED_R9_TOKEN")
        require(mut_d156_drop != dec155_156_text, f"WAVE-T23 failed to strip {tok_74} from DEC-156")
        _expect_raises(
            lambda mt=mut_d156_drop: _run_w7_mut(dec155_156_text=mt),
            (RuntimeError,),
            f"WAVE-T23_dec156_missing_{tok_74}",
        )

    # (3) Omitting Miettinen-Nurminen column label OR Newcombe-Wilson planned-check note in IIP-0075 / DEC-157 -> MUST FAIL CLOSED!
    mut_75_mn_col = iip75_text.replace("Miettinen\u2013Nurminen Nominal 95% LCB_95(\u0394)", "Nominal 95% LCB_95(\u0394)")
    require(mut_75_mn_col != iip75_text, "WAVE-T23 failed to strip Miettinen-Nurminen column label from IIP-0075")
    err_mn_col = _expect_raises(
        lambda: _run_w7_mut(iip75_text=mut_75_mn_col),
        (RuntimeError,),
        "WAVE-T23_iip75_missing_miettinen_col_label",
    )
    require(
        "IIP-0075_MISSING_MIETTINEN_NURMINEN_TABLE_COLUMN_LABELS" in err_mn_col,
        f"WAVE-T23 Miettinen column unexpected error: {err_mn_col}",
    )
    for tok_75 in ("Newcombe\u2013Wilson", "-0.01017715%", "-0.13306089%"):
        mut_75_nw = iip75_text.replace(tok_75, "REMOVED_NW")
        require(mut_75_nw != iip75_text, f"WAVE-T23 failed to strip {tok_75} from IIP-0075")
        _expect_raises(
            lambda mt=mut_75_nw: _run_w7_mut(iip75_text=mt),
            (RuntimeError,),
            f"WAVE-T23_iip75_missing_{tok_75}",
        )
        mut_d157_nw = dec157_158_text.replace(tok_75, "REMOVED_NW")
        require(mut_d157_nw != dec157_158_text, f"WAVE-T23 failed to strip {tok_75} from DEC-157")
        _expect_raises(
            lambda mt=mut_d157_nw: _run_w7_mut(dec157_158_text=mt),
            (RuntimeError,),
            f"WAVE-T23_dec157_missing_{tok_75}",
        )
    mut_d157_mn = dec157_158_text.replace("Miettinen\u2013Nurminen", "Generic Score")
    require(mut_d157_mn != dec157_158_text, "WAVE-T23 failed to strip Miettinen-Nurminen from DEC-157")
    _expect_raises(
        lambda: _run_w7_mut(dec157_158_text=mut_d157_mn),
        (RuntimeError,),
        "WAVE-T23_dec157_missing_miettinen_nurminen",
    )

    # (4) WS1 round9_harvard_gsis_screening_trigger_qualification + round10 closures fail-closed audit (live in staged, synthetic in installed)
    active_ws1_t23: dict[str, Any] = (
        copy.deepcopy(dict(ws1_constraints_doc))
        if ws1_constraints_doc is not None
        else {
            "schema_version": EXPECTED_WS1_SCHEMA_VERSION,
            "round5_ws1_operative_claim_scope_closures": {
                "round9_harvard_gsis_screening_trigger_qualification": {
                    "classification": EXPECTED_HARVARD_GSIS_CLASSIFICATION,
                    "us_commercial_hold_until": "2034-10-14",
                    "earliest_unencumbered_us_date": "2034-10-15",
                    "counsel_review_gate": "GATE-46-FTO-LEGAL",
                    "archived_five_grant_independent_claim_predicates": {
                        gid: {
                            "gsis_predicate": "in vitro glucose-stimulated insulin secretion response",
                            "additional_instrument_specific_predicates": ["pred_a", "pred_b"],
                        }
                        for gid in ("US10030229B2", "US10655106B2", "US11827905B2", "US12049646B2", "US12054745B2")
                    },
                },
                "round10_ws1_us12559867b2_and_wo2018039448_closures": {
                    "cornell_us12559867b2_unresolved_formula_closure": {
                        "patent_id": "US12559867B2",
                        "status": EXPECTED_US12559867B2_HOLD_STATUS,
                        "categorical_exclusion_withdrawn": True,
                        "counsel_review_gates": ["GATE-46-FTO-LEGAL", "GATE-47-FTO-2026"],
                    },
                    "wo2018039448a1_and_us20240092844a1_archived_publication_and_provisional_holds": {
                        "wo2018039448a1_status": EXPECTED_WO2018039448A1_HOLD_STATUS,
                        "us20240092844a1_status": EXPECTED_US20240092844A1_HOLD_STATUS,
                        "operative_legal_holds_preserved": True,
                        "counsel_review_gate": "GATE-46-FTO-LEGAL",
                        "wo2018039448a1_corpus_boundary": "NO verbatim WO2018039448A1 record in frozen corpora.",
                        "us20240092844a1_corpus_boundary": "Archived 2024-03-21 published A1 Claim 1 only and NO amended prosecution claim set.",
                    },
                },
                "round11_ws1_vertex_janssen_betao2_a1_closures": {
                    "vertex_per_claim_independent_predicates_and_regression_examples": {
                        "counsel_review_gate": "GATE-46-FTO-LEGAL",
                        "mandatory_written_counsel_hold_retained": True,
                        "us12049645b2_claim13_cross_grant_size_or_marker_pct_applied": False,
                        "us11992506b2_four_quadrant_rule_preserved": True,
                        "us12049645b2_claim13_independent_regression_counterexample": {
                            "nkx61_neg_isl1_neg_pct": 5,
                            "satisfies_us12049645b2_claim13": True,
                            "misses_size_75_250_um_trigger": True,
                            "misses_other_vertex_marker_percentage_triggers": True,
                        },
                        "charted_vertex_independent_claims": {
                            "US12049645B2_Claim_13": {
                                "patent_id": "US12049645B2",
                                "claim_number": 13,
                                "cluster_size_predicate_recited": False,
                                "isl1_percentage_threshold_recited": False,
                            }
                        },
                    },
                    "janssen_ep4194548b1_unresolved_european_divisional_closure": {
                        "patent_id": "EP4194548B1",
                        "status": EXPECTED_EP4194548B1_HOLD_STATUS,
                        "blanket_janssen_family_clearance_removed": True,
                        "operative_claim_text_in_frozen_corpora": False,
                        "counsel_review_gates": ["GATE-46-FTO-LEGAL", "GATE-47-FTO-2026"],
                    },
                    "beta_o2_separately_charted_grants_distinct_priority_chains_closure": {
                        "us8043271b2_erroneous_same_family_label_removed": True,
                        "us8043271b2_family_anchor": {"patent_id": "US8043271B2"},
                        "separately_charted_expired_beta_o2_grants": {
                            bpid: {"relationship_to_us8043271b2": EXPECTED_BETA_O2_SEPARATE_GRANT_REL}
                            for bpid in ("US8012500B2", "US8444630B2", "US9540630B2")
                        },
                    },
                    "us20240092844a1_archived_claim1_only_and_metadata_closure": {
                        "patent_id": "US20240092844A1",
                        "status": EXPECTED_US20240092844A1_R11_HOLD_STATUS,
                        "operative_legal_holds_preserved": True,
                        "claims_count_declared": 20,
                        "verbatim_claims_retained_in_frozen_archives": [1],
                        "dependent_claims_2_to_20_replayable_verbatim_from_frozen_archives": False,
                        "amended_prosecution_claim_set_in_frozen_archives": False,
                        "later_prosecution_register_event_metadata": [
                            "2026-05-15 RESPONSE",
                            "2026-06-18 COUNTED",
                            "2026-06-24 MAILED",
                        ],
                    },
                },
                "round12_ws1_spelling_assignee_and_a1_count_closures": {
                    "janssen_ucn0646_vs_unc0646_instrument_spelling_closure": {
                        "counsel_review_gates": ["GATE-46-FTO-LEGAL", "GATE-47-FTO-2026"],
                        "chemical_and_legal_equivalence_reserved_for_counsel": True,
                        "preserved_spellings_by_instrument": {
                            "EP3472303B1": {"printed_0646_spelling": "UCN0646"},
                            "WO2017222879A1": {"printed_0646_spelling": "UCN0646"},
                            "US10633635B2": {"printed_0646_spelling": "UNC0646"},
                            "US20240417693A1": {"printed_0646_spelling": "UNC0646"},
                            "US11952591B2": {"printed_0646_spelling": None},
                        },
                    },
                    "sangamo_us10975393b2_vs_us11827900b2_expiry_qualifier_separation": {
                        "conflated_single_date_references_removed": True,
                        "US10975393B2": {
                            "expiration_type": "adjusted_expiration",
                            "adjusted_expiration": "2037-11-13",
                        },
                        "US11827900B2": {
                            "expiration_type": "anticipated_expiration",
                            "anticipated_expiration": "2037-08-24",
                            "adjusted_expiration": None,
                            "no_adjusted_expiration_in_supplemental_archive": True,
                        },
                    },
                    "zfdesign_per_publication_archived_assignee_separation": {
                        "operative_claim_counsel_hold_retained": True,
                        "counsel_review_gate": "GATE-46-FTO-LEGAL",
                        "WO2023097406A1": {
                            "assignee_archived": "University of Toronto",
                            "includes_nyu": False,
                        },
                        "US20250191685A1": {
                            "assignee_archived": "University of Toronto",
                            "includes_nyu": False,
                        },
                        "US20240092844A1": {
                            "assignee_archived": "University of Toronto; New York University",
                            "includes_nyu": True,
                        },
                    },
                    "us20250191685a1_declared_a1_count_and_claim1_only_boundary": {
                        "patent_id": "US20250191685A1",
                        "claims_count_declared_a1_publication": 27,
                        "verbatim_claims_retained_in_archive": [1],
                        "claims_2_to_27_replayable_verbatim_from_archive": False,
                        "register_entries_establish_current_operative_pending_claims": False,
                        "operative_pending_claim_count_and_scope_counsel_gate": "GATE-46-FTO-LEGAL",
                    },
                },
                "round13_ws1_cnrs_ep3474911b1_claim1_vs_claim13_closure": {
                    "counsel_review_gates": ["GATE-46-FTO-LEGAL", "GATE-47-FTO-2026"],
                    "counsel_sign_off_status": EXPECTED_CNRS_COUNSEL_SIGN_OFF_STATUS,
                    "method_and_product_claims_charted_separately": True,
                    "method_route_avoidance_establishes_product_claim_13_non_coverage": False,
                    "ep3474911b1_method_claim_1": {
                        "patent_id": "EP3474911B1",
                        "claim_number": 1,
                        "claim_category": "method",
                        "expiration_type": "anticipated_expiration",
                        "anticipated_expiration": "2037-06-23",
                        "archive_pointers": ["ws1_patent_claim_charts/fetched_patents_delta_r2.json:4357"],
                    },
                    "ep3474911b1_product_claim_13": {
                        "patent_id": "EP3474911B1",
                        "claim_number": 13,
                        "claim_category": "product",
                        "recites_starting_ch_substrate": False,
                        "recites_aryl_azide_precursor_or_irradiation_process": False,
                        "archive_pointers": ["ws1_patent_claim_charts/fetched_patents_delta_r2.json:4448"],
                        "archived_product_predicates": [
                            "final aryl-amino moiety of formula (VI) linkage covalently bound through its nitrogen atom",
                        ],
                    },
                    "us11383008b2_method_claim_1": {
                        "patent_id": "US11383008B2",
                        "claim_number": 1,
                        "claim_category": "method",
                        "contains_independent_product_claim_like_ep3474911b1_claim13": False,
                        "expiration_type": "adjusted_expiration",
                        "adjusted_expiration": "2037-07-29",
                        "archive_pointers": ["ws1_patent_claim_charts/fetched_patents_delta_r2.json:5760"],
                    },
                    "us11788101b2_expiration_qualifier_verification": {
                        "patent_id": "US11788101B2",
                        "expiration_type": "anticipated_expiration",
                        "anticipated_expiration": "2037-03-29",
                        "adjusted_expiration_occurrences_found_in_constraints_json": 0,
                    },
                },
                "us11788101b2_table2_verbatim_source_excerpt": {
                    "expiration_type": "anticipated_expiration",
                    "anticipated_expiration": "2037-03-29",
                },
            },
        }
    )
    ws1_pos = audit_ws1_claim_chart_constraints(active_ws1_t23)
    require(ws1_pos["harvard_gsis_not_blanket_coverage_verified"] is True, "WAVE-T23 WS1 positive control failed")
    bad_ws1_cls = copy.deepcopy(active_ws1_t23)
    bad_ws1_cls["round5_ws1_operative_claim_scope_closures"]["round9_harvard_gsis_screening_trigger_qualification"]["classification"] = "BLANKET_COVERAGE"
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_cls),
        (RuntimeError,),
        "WAVE-T23_ws1_harvard_gsis_blanket_coverage",
    )
    bad_ws1_hold = copy.deepcopy(active_ws1_t23)
    bad_ws1_hold["round5_ws1_operative_claim_scope_closures"]["round9_harvard_gsis_screening_trigger_qualification"]["us_commercial_hold_until"] = "2027-03-02"
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_hold),
        (RuntimeError,),
        "WAVE-T23_ws1_harvard_us_hold_weakened",
    )

    # (5) Positive control: live unmodified documents pass W7 cleanly
    pos_r9 = _run_w7_mut(ws1_constraints_doc=active_ws1_t23)
    require(
        pos_r9["passed"] is True
        and pos_r9["cross_iip_governance_audit"]["iip0073_dec155_slab_tau_n2_cnrs_and_ucn0646_verified"] is True
        and pos_r9["cross_iip_governance_audit"]["iip0074_dec156_gate5_missing_denom_gate0v_unreg_cross_act_and_us11788_verified"] is True
        and pos_r9["cross_iip_governance_audit"]["iip0075_dec157_proposed_zfn_protocol_gate46_crispr_terms_and_g49_03_verified"] is True
        and pos_r9["cross_iip_governance_audit"]["iip0076_dec158_gy041_webspec_6cell_g28a_armz_and_pmaip1_kd_verified"] is True,
        "WAVE-T23 positive control failed on unmodified live documents",
    )
    cases.append({"test_id": "WAVE-T23", "passed": True, "summary": "Round 09 fail-closed regression guard rejected removed discrete-linear ground waveform scope, unconstrained monotonic ground wording, & stale 0.7707 gap in IIP-0073/DEC-155/IIP-0076; rejected omitted oq012_clonogenic_regrowth_pass & INAPPLICABLE_SILENT_STATE_DENOMINATOR in IIP-0074/DEC-156; rejected omitted Miettinen-Nurminen column label & Newcombe-Wilson planned-check note in IIP-0075/DEC-157; rejected tampered WS1 Harvard GSIS screening-trigger qualification; and passed unmodified live documents"})

    # WAVE-T24: Round 10 Fail-Closed Regression Guard in Gate W7 (in-memory, 0 disk writes; runs identically in staged, installed-private, & installed-public layouts!)
    # (1) Strip WHOLE_CLUSTER_MAX_OF_VOXEL_CENTERS_AND_RECONSTRUCTED_FV_INTERFACE_FACES or US12559867B2 unresolved status, OR reintroduce mixed 760 - ΔP / 760 - 85.9 sign convention in IIP-0073 / DEC-155 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip73_text", iip73_text, "iip73"),
        ("dec155_156_text", dec155_156_text, "dec155"),
    ):
        mut_drop_wc = orig_txt.replace(EXPECTED_WS6_CLUSTER_MAX_PO2_DEFINITION, "VOXEL_CENTERS_ONLY")
        require(mut_drop_wc != orig_txt, f"WAVE-T24 failed to strip whole-cluster max def in {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_wc: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T24_{lbl_tag}_strip_whole_cluster_max_def",
        )
        mut_drop_cornell = orig_txt.replace(EXPECTED_US12559867B2_HOLD_STATUS, "CATEGORICALLY_EXCLUDED")
        require(mut_drop_cornell != orig_txt, f"WAVE-T24 failed to strip US12559867B2 unresolved status in {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_cornell: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T24_{lbl_tag}_strip_us12559867b2_unresolved",
        )
        for bad_sign in ("760 - ΔP*(t/T)", "760 - 85.9*(t/90)^2"):
            mut_sign = (
                orig_txt.replace("\n## DEC-156", f"\n{bad_sign}\n\n## DEC-156", 1)
                if lbl_tag == "dec155"
                else orig_txt + f"\n{bad_sign}\n"
            )
            err_sign = _expect_raises(
                lambda fk=field_key, mt=mut_sign: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T24_{lbl_tag}_mixed_sign_{bad_sign}",
            )
            require(
                "MIXED_PRESSURE_RAMP_SIGN_CONVENTION_FORBIDDEN" in err_sign,
                f"WAVE-T24 {lbl_tag} mixed sign unexpected error: {err_sign}",
            )
    # Also test WS1 round10 Cornell & WO2018039448/US20240092844 tamper rejection
    bad_ws1_cornell = copy.deepcopy(active_ws1_t23)
    bad_ws1_cornell["round5_ws1_operative_claim_scope_closures"]["round10_ws1_us12559867b2_and_wo2018039448_closures"]["cornell_us12559867b2_unresolved_formula_closure"]["status"] = "EXCLUDED"
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_cornell),
        (RuntimeError,),
        "WAVE-T24_ws1_cornell_status_tamper",
    )
    bad_ws1_wo = copy.deepcopy(active_ws1_t23)
    bad_ws1_wo["round5_ws1_operative_claim_scope_closures"]["round10_ws1_us12559867b2_and_wo2018039448_closures"]["wo2018039448a1_and_us20240092844a1_archived_publication_and_provisional_holds"]["us20240092844a1_status"] = "ALL_PENDING_CLAIMS_CLEARED"
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_wo),
        (RuntimeError,),
        "WAVE-T24_ws1_us2024_status_tamper",
    )

    # (2) Strip indirect-denominator HOLD or Fixture 103 distinction from IIP-0074 / DEC-156 -> MUST FAIL CLOSED!
    for drop_74 in (EXPECTED_G48_07_INDIRECT_DENOM_HOLD, "Fixture 103"):
        mut_74 = iip74_text.replace(drop_74, "REMOVED_R10_74")
        require(mut_74 != iip74_text, f"WAVE-T24 failed to strip {drop_74} from IIP-0074")
        _expect_raises(
            lambda mt=mut_74: _run_w7_mut(iip74_text=mt),
            (RuntimeError,),
            f"WAVE-T24_iip74_strip_{drop_74}",
        )
        mut_d156 = dec155_156_text.replace(drop_74, "REMOVED_R10_74")
        require(mut_d156 != dec155_156_text, f"WAVE-T24 failed to strip {drop_74} from DEC-156")
        _expect_raises(
            lambda mt=mut_d156: _run_w7_mut(dec155_156_text=mt),
            (RuntimeError,),
            f"WAVE-T24_dec156_strip_{drop_74}",
        )

    # (3) Reintroduce "all pending claims" OR strip 93.3488% marginal-coverage qualification from IIP-0075 / DEC-157 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip75_text", iip75_text, "iip75"),
        ("dec157_158_text", dec157_158_text, "dec157"),
    ):
        mut_apc = (
            orig_txt.replace("\n## DEC-158", "\nAvoids all pending claims.\n\n## DEC-158", 1)
            if lbl_tag == "dec157"
            else orig_txt + "\nAvoids all pending claims.\n"
        )
        err_apc = _expect_raises(
            lambda fk=field_key, mt=mut_apc: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T24_{lbl_tag}_all_pending_claims_reintroduced",
        )
        require(
            "ALL_PENDING_CLAIMS_OVERCLAIM_FORBIDDEN" in err_apc
            or "GLOBAL_ALL_PENDING_CLAIMS_OVERCLAIM_DETECTED" in err_apc,
            f"WAVE-T24 {lbl_tag} all-pending-claims unexpected error: {err_apc}",
        )
        mut_drop_93 = orig_txt.replace("93.3488%", "95.0000%")
        require(mut_drop_93 != orig_txt, f"WAVE-T24 failed to strip 93.3488% from {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_93: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T24_{lbl_tag}_strip_93p3488_marginal_coverage",
        )

    # (4) Reintroduce ambiguous unlabeled "Zero-Drug vs Optional" 63.71%/65.00% heading in DEC_157_158_ENTRIES.md -> MUST FAIL CLOSED!
    dec158_orig_hdr_m = re.search(r"^## DEC-158[^\n]*", dec157_158_text, re.M)
    require(dec158_orig_hdr_m is not None, "WAVE-T24 failed to locate DEC-158 heading line")
    dec158_orig_hdr = dec158_orig_hdr_m.group(0) if dec158_orig_hdr_m is not None else ""
    ambig_hdr = (
        "## DEC-158 — Fold-In of Track 2 v2 `IIP-0076` (`v1.14.0`): "
        "Zero-Drug vs Optional `63.71%`/`65.00%` & `66.87%`/`67.77%` Portfolio Side-by-Side (2026-12-08)"
    )
    mut_ambig_dec158 = dec157_158_text.replace(dec158_orig_hdr, ambig_hdr, 1)
    require(mut_ambig_dec158 != dec157_158_text, "WAVE-T24 failed to construct ambiguous DEC-158 heading fixture")
    err_hdr = _expect_raises(
        lambda: _run_w7_mut(dec157_158_text=mut_ambig_dec158),
        (RuntimeError,),
        "WAVE-T24_dec158_ambiguous_zero_drug_vs_optional_heading",
    )
    require(
        "DEC158_HEADING_AMBIGUOUS_ZERO_DRUG_VS_OPTIONAL_FORBIDDEN" in err_hdr,
        f"WAVE-T24 ambiguous DEC-158 heading unexpected error: {err_hdr}",
    )
    # Also reject stripping Optional Thymoglobuline 66.76%/68.11% from DEC-158 heading
    mut_half_hdr = dec157_158_text.replace(
        dec158_orig_hdr,
        "## DEC-158 — Fold-In of Track 2 v2 `IIP-0076`: Zero-Drug Core / `Gate 28-A`: `63.71%`/`65.00%` & `66.87%`/`67.77%` (2026-12-08)",
        1,
    )
    err_half = _expect_raises(
        lambda: _run_w7_mut(dec157_158_text=mut_half_hdr),
        (RuntimeError,),
        "WAVE-T24_dec158_heading_missing_optional_thymoglobuline_rates",
    )
    require(
        "DEC158_HEADING_MISSING_EXPLICIT_REGIMEN_TOKEN" in err_half,
        f"WAVE-T24 half DEC-158 heading unexpected error: {err_half}",
    )

    # (5) Positive control: live unmodified v1.13.0 documents pass W7 cleanly across all layouts
    pos_r10 = _run_w7_mut(ws1_constraints_doc=active_ws1_t23)
    require(
        pos_r10["passed"] is True
        and pos_r10["ws1_claim_chart_constraints_audit"]["round10_ws1_closures_verified"] is True
        and pos_r10["ws1_claim_chart_constraints_audit"]["round11_ws1_closures_verified"] is True
        and pos_r10["ws1_claim_chart_constraints_audit"]["spelling_assignee_and_a1_count_closures_verified"] is True
        and pos_r10["ws1_claim_chart_constraints_audit"]["cnrs_ep3474911b1_claim1_vs_claim13_and_us11383008b2_separated_verified"] is True
        and pos_r10["cross_iip_governance_audit"]["zero_stale_pre_v1p13_version_extrema_and_regressions_verified"] is True,
        "WAVE-T24 positive control failed on unmodified live documents",
    )
    cases.append({"test_id": "WAVE-T24", "passed": True, "summary": "Round 10 fail-closed regression guard rejected stripped whole-cluster interface-max pO2, stripped US12559867B2 unresolved status, & reintroduced mixed 760-DeltaP / 760-85.9 sign in IIP-0073/DEC-155; rejected stripped indirect-denominator HOLD & Fixture 103 distinction in IIP-0074/DEC-156; rejected reintroduced 'all pending claims' & stripped 93.3488% marginal-coverage qualification in IIP-0075/DEC-157; rejected ambiguous 'Zero-Drug vs Optional' / incomplete DEC-158 headings; rejected tampered WS1 Round 10 closures; and passed unmodified live documents identically across staged/installed layouts"})

    # WAVE-T25: Round 11 Fail-Closed Regression Guard — Table 2 Honest Direct-Replay vs Source-Free Attestation (BOTH layouts!),
    # Higher-Precision Billing Inequalities, IIP-0074/0075/0073 Round 11 Governance Guards, WS1 Round 11 Closures, & WS6 v1.7.5 Cruise-Phase Window
    # (0 disk writes; runs cleanly and identically in staged, installed-private, AND installed-public layouts!)

    # (0) Table 2 replay separation: BOTH present (direct=37/37) AND source-free absent (direct=0/37, upstream_attested=37/37, NEVER 'T2 37/37')
    t2_present = build_table2_replay_result(
        excerpt_present_and_replayed=True,
        replayed_audit={
            "table2_rows_directly_replayed": 37,
            "table3_35row_contrast_provenance": EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
            "hg19_to_grch38_liftover_provenance": EXPECTED_UPSTREAM_NOT_REPLAYED_STATUS,
        },
        is_installed_layout=False,
    )
    require(
        t2_present["current_run_table2_rows_directly_replayed"] == 37
        and t2_present["current_run_table2_replay_mode"] == TABLE2_REPLAY_MODE_DIRECT
        and format_table2_replay_summary_tag(t2_present["current_run_table2_rows_directly_replayed"]) == "T2 direct=37/37",
        f"WAVE-T25 Table 2 present direct-replay check failed: {t2_present!r}",
    )
    t2_absent_inst = evaluate_current_run_table2_replay(None, ws3_public_doc, is_installed_layout=True)
    t2_absent_stg = evaluate_current_run_table2_replay(
        Path("/nonexistent_source_free_dir_wave_t25/us11788101b2_table2_verbatim_excerpt.json"),
        ws3_public_doc,
        is_installed_layout=False,
    )
    for t2_sf_lbl, t2_sf in (("installed_source_free", t2_absent_inst), ("staged_excerpt_absent", t2_absent_stg)):
        att = t2_sf["pinned_upstream_table2_replay_attestation"]
        require(
            t2_sf["current_run_table2_rows_directly_replayed"] == 0
            and t2_sf["current_run_table2_replay_mode"] == TABLE2_REPLAY_MODE_SOURCE_FREE
            and att["pinned_upstream_rows_verified"] == 37
            and att["source_free_layout_note"] == TABLE2_UPSTREAM_ATTESTATION_NOTE
            and att["excerpt_sha256"] == EXPECTED_US11788101_TABLE2_EXCERPT_SHA256
            and format_table2_replay_summary_tag(t2_sf["current_run_table2_rows_directly_replayed"])
            == "T2 direct=0/37 (upstream_attested=37/37)",
            f"WAVE-T25 {t2_sf_lbl} source-free check failed: {t2_sf!r}",
        )
    # Fail-closed guard: claiming excerpt_present_and_replayed=True without a verified 37-row audit MUST raise!
    _expect_raises(
        lambda: build_table2_replay_result(
            excerpt_present_and_replayed=True,
            replayed_audit=None,
            is_installed_layout=False,
        ),
        (RuntimeError,),
        "WAVE-T25_table2_present_without_audit_payload",
    )
    # Verify actual rendered summary lines for BOTH layouts (staged present=37 vs installed/source-free=0)!
    syn_summary_gates = {
        "W1_governance_decollision_gy041_and_pubmed_cache": {
            "mode": "staged",
            "installed_projection_mode": "public_filtered_projection",
            "decollision": {"live_max_iip": 72, "live_max_dec": 154, "live_max_gate": 46, "live_max_gy": 40},
            "in_memory_merged_guardrails_count": 30,
        },
        "W2_public_rule_c3_hygiene_and_ws3_schema": {
            "total_public_files_scanned_including_receipt": 19,
            "deployed_public_files_scanned_count": 15,
            "pinned_upstream_table2_replay_attestation": t2_absent_inst["pinned_upstream_table2_replay_attestation"],
        },
        "W3_public_export_leaks_lf_and_ast_hygiene": {
            "total_public_files_scanned_including_receipt": 19,
            "deployed_public_files_scanned_count": 15,
        },
        "W4_cross_workstream_and_embedded_sha256_audit": {
            "primary_workstream_artifacts_verified_count": 28,
            "deployed_tracked_artifacts_verified_count": 15,
            "embedded_sha256_audit": {"unique_digests_verified": 60, "total_occurrences_verified": 200},
        },
        "W5_ws4_openfoki_het_v1_primary_393_900_and_fusions": {},
        "W6_ws3_diploid_ucsc_public_and_ws5a_openswitch2": {},
        "W7_ws6_v1p7_8_and_ws7_v2p14_two_tier_earned_parity": {
            "ws7_zero_credit_audit": {"tier1_3arm_e3_zd_phi050_pct": 63.71, "tier2_5arm_e3_zd_phi050_pct": 66.87},
        },
        "W8_option_c_negative_data_and_reconstructed_billing": {
            "inequality_discipline_audit": {"billing_inequality_docs_verified_count": 4},
            "modal_billing_reconciliation": {
                "reconstructed_9_campaign_subtotal_upper_bound_exact_usd": 38.761059,
                "reconstructed_9_campaign_subtotal_upper_bound_4dp_ceil_usd": 38.7611,
                "unattributed_residual_lower_bound_exact_usd": 0.077641,
                "unattributed_residual_lower_bound_4dp_floor_usd": 0.0776,
                "builder_reported_provider_total_usd": 38.8387,
            },
        },
        "W9_website_fixture_pinned_plain_english_audit": {
            "odds_p4_updated_stripped_chars": 459,
            "odds_p4_headroom_chars": 11,
            "section_2p6_render_exempt_docs_count": 8,
            "section_2p6_tracked_artifacts_count": 15,
        },
        "W10_fail_closed_self_tests": {"passed_tests": 28, "total_tests": 28},
    }
    sum_present_txt = "\n".join(
        _render_summary_lines(
            {"mode": "staged", "gates": syn_summary_gates, "portable_payload_sha256": "0" * 64},
            "0" * 64,
            check_mode=True,
            runtime_diagnostics={
                "current_run_table2_rows_directly_replayed": 37,
                "current_run_table2_replay_mode": TABLE2_REPLAY_MODE_DIRECT,
            },
        )
    )
    w2_line_pres = next(ln for ln in sum_present_txt.splitlines() if "[W2 " in ln)
    w6_line_pres = next(ln for ln in sum_present_txt.splitlines() if "[W6 " in ln)
    require(
        "T2 direct=37/37" in w2_line_pres
        and "T2 direct=37/37" in w6_line_pres
        and "T2 37/37" not in sum_present_txt
        and "37/37 T2" not in sum_present_txt,
        f"WAVE-T25 staged summary Table 2 formatting mismatch: W2={w2_line_pres!r}, W6={w6_line_pres!r}",
    )
    for sf_mode in ("installed", "staged"):
        sum_sf_txt = "\n".join(
            _render_summary_lines(
                {"mode": sf_mode, "gates": syn_summary_gates, "portable_payload_sha256": "0" * 64},
                "0" * 64,
                check_mode=True,
                runtime_diagnostics={
                    "current_run_table2_rows_directly_replayed": 0,
                    "current_run_table2_replay_mode": TABLE2_REPLAY_MODE_SOURCE_FREE,
                },
            )
        )
        w2_line_sf = next(ln for ln in sum_sf_txt.splitlines() if "[W2 " in ln)
        w6_line_sf = next(ln for ln in sum_sf_txt.splitlines() if "[W6 " in ln)
        require(
            "T2 direct=0/37 (upstream_attested=37/37)" in w2_line_sf
            and "T2 direct=0/37 (upstream_attested=37/37)" in w6_line_sf
            and "T2 37/37" not in sum_sf_txt
            and "37/37 T2" not in sum_sf_txt
            and "T2 direct=37/37" not in sum_sf_txt,
            f"WAVE-T25 source-free ({sf_mode}) summary leaked 37/37 direct claim: W2={w2_line_sf!r}, W6={w6_line_sf!r}",
        )

    # (1) Reintroducing `total_cells_n`, omitting `FAIL_HARD_STOP` extra-lineage precedence (`:7735` / `pre_ap1903_lineage_input_cells_n`),
    #     attaching `75-digit` to `G48-07`, or stripping monomer/homodimer iPTM separation in IIP-0074 / DEC-156 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip74_text", iip74_text, "iip74"),
        ("dec155_156_text", dec155_156_text, "dec156"),
    ):
        mut_tcn = orig_txt + "\nLegacy total_cells_n denominator.\n"
        err_tcn = _expect_raises(
            lambda fk=field_key, mt=mut_tcn: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T25_{lbl_tag}_reintroduce_total_cells_n",
        )
        require(
            "TOTAL_CELLS_N" in err_tcn,
            f"WAVE-T25 {lbl_tag} total_cells_n unexpected error: {err_tcn}",
        )
        mut_drop_prec = orig_txt.replace(":7735", ":0000")
        require(mut_drop_prec != orig_txt, f"WAVE-T25 failed to strip :7735 from {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_prec: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T25_{lbl_tag}_omit_extra_lineage_7735",
        )
        mut_drop_extra_fhs = re.sub(
            r"unenumerated\s+extra\s+lineage",
            "unenumerated omitted key",
            orig_txt,
            flags=re.I,
        )
        require(mut_drop_extra_fhs != orig_txt, f"WAVE-T25 failed to strip extra-lineage clause in {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_extra_fhs: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T25_{lbl_tag}_omit_extra_lineage_fail_hard_stop_precedence",
        )
        mut_75_g4807 = orig_txt + "\nG48-07 U_esc uses 75-digit Decimal precision.\n"
        _expect_raises(
            lambda fk=field_key, mt=mut_75_g4807: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T25_{lbl_tag}_wrong_75_digit_on_g48_07",
        )
        mut_drop_iptm = orig_txt.replace("0.4617", "0.9800")
        require(mut_drop_iptm != orig_txt, f"WAVE-T25 failed to tamper 0.4617 homodimer iPTM in {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_iptm: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T25_{lbl_tag}_strip_homodimer_iptm_0p4617",
        )

    # (2) Reintroducing "20 published A1 claims" OR "ONLY IF both marginal" OR "requires each marginal to achieve at least 95%" in IIP-0075 / DEC-157 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip75_text", iip75_text, "iip75"),
        ("dec157_158_text", dec157_158_text, "dec157"),
    ):
        for bad_tag, bad_phrase in (
            ("20_published_a1_claims", "Covers all 20 published A1 claims verbatim."),
            ("only_if_both_marginal", "Holds ONLY IF both marginal bounds achieve 95%."),
            ("req_each_marginal_95", "Bonferroni requires each marginal to achieve at least 95%."),
        ):
            mut_75 = (
                orig_txt.replace("\n## DEC-158", f"\n{bad_phrase}\n\n## DEC-158", 1)
                if lbl_tag == "dec157"
                else orig_txt + f"\n{bad_phrase}\n"
            )
            _expect_raises(
                lambda fk=field_key, mt=mut_75: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T25_{lbl_tag}_{bad_tag}",
            )

    # (3) Reintroducing stale `<= $38.7610` (without `59`) OR `>= $0.0777` strict billing inequalities in IIP-0076 / Brief -> MUST FAIL CLOSED!
    for bad_bill_lbl, bad_bill_txt in (
        ("iip76_stale_le_38p7610", iip76_text.replace("<= $38.761059", "<= $38.7610", 1)),
        ("iip76_stale_ge_0p0777", iip76_text.replace(">= $0.077641", ">= $0.0777", 1)),
        ("brief_stale_le_38p7610", active_brief_t22.replace("<= $38.761059", "<= $38.7610", 1)),
        ("brief_stale_ge_0p0777", active_brief_t22.replace(">= $0.077641", ">= $0.0777", 1)),
    ):
        err_bill = _expect_raises(
            lambda bt=bad_bill_txt, bl=bad_bill_lbl: audit_billing_inequality_discipline({bl: bt}),
            (RuntimeError,),
            f"WAVE-T25_billing_{bad_bill_lbl}",
        )
        require("BILLING_INEQUALITY" in err_bill, f"WAVE-T25 billing unexpected error: {err_bill}")
    _expect_raises(
        lambda: verify_morning_executive_brief(
            active_brief_t22.replace("<= $38.761059", "<= $38.7610", 1),
            w7_doc,
        ),
        (RuntimeError,),
        "WAVE-T25_brief_verifier_stale_le_38p7610",
    )
    _expect_raises(
        lambda: verify_morning_executive_brief(
            active_brief_t22.replace(">= $0.077641", ">= $0.0777", 1),
            w7_doc,
        ),
        (RuntimeError,),
        "WAVE-T25_brief_verifier_stale_ge_0p0777",
    )

    # (4) Tampering with WS1 Round 11 closures (`EP4194548B1`, `US12049645B2` Claim 13, Beta-O2 separate grants, `US20240092844A1`)
    #     OR reintroducing `"US siblings"` / `"89.56–90.97"` in IIP-0073 / DEC-155 -> MUST FAIL CLOSED!
    bad_ws1_ep = copy.deepcopy(active_ws1_t23)
    bad_ws1_ep["round5_ws1_operative_claim_scope_closures"]["round11_ws1_vertex_janssen_betao2_a1_closures"]["janssen_ep4194548b1_unresolved_european_divisional_closure"]["status"] = "CLEARED"
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_ep),
        (RuntimeError,),
        "WAVE-T25_ws1_ep4194548b1_status_tamper",
    )
    bad_ws1_vtx = copy.deepcopy(active_ws1_t23)
    bad_ws1_vtx["round5_ws1_operative_claim_scope_closures"]["round11_ws1_vertex_janssen_betao2_a1_closures"]["vertex_per_claim_independent_predicates_and_regression_examples"]["us12049645b2_claim13_cross_grant_size_or_marker_pct_applied"] = True
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_vtx),
        (RuntimeError,),
        "WAVE-T25_ws1_us12049645b2_claim13_cross_grant_tamper",
    )
    bad_ws1_bo2 = copy.deepcopy(active_ws1_t23)
    bad_ws1_bo2["round5_ws1_operative_claim_scope_closures"]["round11_ws1_vertex_janssen_betao2_a1_closures"]["beta_o2_separately_charted_grants_distinct_priority_chains_closure"]["us8043271b2_erroneous_same_family_label_removed"] = False
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_bo2),
        (RuntimeError,),
        "WAVE-T25_ws1_beta_o2_same_family_tamper",
    )
    bad_ws1_a1 = copy.deepcopy(active_ws1_t23)
    bad_ws1_a1["round5_ws1_operative_claim_scope_closures"]["round11_ws1_vertex_janssen_betao2_a1_closures"]["us20240092844a1_archived_claim1_only_and_metadata_closure"]["verbatim_claims_retained_in_frozen_archives"] = list(range(1, 21))
    _expect_raises(
        lambda: audit_ws1_claim_chart_constraints(bad_ws1_a1),
        (RuntimeError,),
        "WAVE-T25_ws1_us2024_all_20_verbatim_tamper",
    )
    for bad_73_lbl, bad_73_inj in (
        ("us_siblings", "\nBeta-O2 US siblings US8012500B2.\n"),
        ("stale_ambient_cruise_89_90", "\nAmbient-only cruise peak 89.56\u201390.97 mmHg.\n"),
    ):
        _expect_raises(
            lambda inj=bad_73_inj: _run_w7_mut(iip73_text=iip73_text + inj),
            (RuntimeError,),
            f"WAVE-T25_iip73_{bad_73_lbl}",
        )

    # (5) Tampering with WS6 v1.7.7 `cruise_phase_extrema_window`, ambient core/cluster ranges, or an ambient row's cruise peak -> MUST FAIL CLOSED!
    bad_ws6_win = copy.deepcopy(dict(ws6_doc))
    bad_ws6_win["cruise_phase_extrema_window"] = "INCLUDE_T0_AND_CLIMB"
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_win),
        (RuntimeError,),
        "WAVE-T25_ws6_cruise_phase_extrema_window_tamper",
    )
    bad_ws6_amb_row = copy.deepcopy(dict(ws6_doc))
    for r_amb in bad_ws6_amb_row["engineering_plenum_and_transient_checks"]["commercial_aviation_8000ft_climb"]["aviation_full_cycle_rows"]:
        if str(r_amb.get("regulator_mode", "")).startswith("Ambient_"):
            r_amb["cruise_fvm_max_cluster_po2_mmhg"] = 89.56
            break
    _expect_raises(
        lambda: audit_ws6_v1p7_8(bad_ws6_amb_row),
        (RuntimeError,),
        "WAVE-T25_ws6_ambient_row_stale_89p56_tamper",
    )

    # (6) Positive control: live unmodified v1.13.0 documents, billing discipline, WS1, WS6 v1.7.7, & WS7 v2.13.0 pass cleanly across all layouts!
    pos_r11 = _run_w7_mut(ws1_constraints_doc=active_ws1_t23)
    pos_bill = audit_billing_inequality_discipline({"IIP-0076": iip76_text, "BRIEF": active_brief_t22})
    require(
        pos_r11["passed"] is True
        and pos_r11["ws6_cruise_phase_extrema_window"] == EXPECTED_WS6_CRUISE_PHASE_EXTREMA_WINDOW
        and pos_r11["ws6_ambient_only_6_rows_cruise_bounds_verified"] is True
        and pos_r11["ws7_zero_credit_audit"]["ws7_t24_verified"] is True
        and pos_r11["ws1_claim_chart_constraints_audit"]["round11_ws1_closures_verified"] is True
        and pos_bill["exact_le_38p761059_and_ge_0p077641_enforced"] is True,
        "WAVE-T25 positive control failed on unmodified live artifacts",
    )
    cases.append({"test_id": "WAVE-T25", "passed": True, "summary": "Table 2 replay & cross-IIP regression guard verified BOTH Table 2 replay layouts (present direct=37/37 vs source-free direct=0/37 with pinned upstream attestation and zero unqualified 37-of-37 direct-replay leak on W2/W6), rejected total_cells_n / omitted extra-lineage FAIL_HARD_STOP precedence / G48-07 75-digit / homodimer iPTM conflation in IIP-0074/DEC-156, rejected '20 published A1 claims' & 'ONLY IF both marginal' / 'requires each marginal >= 95%' in IIP-0075/DEC-157, rejected stale <=$38.7610 & >=$0.0777 billing inequalities in IIP-0076/Brief, rejected tampered WS1 closures (EP4194548B1/US12049645B2/Beta-O2/US20240092844A1), rejected US siblings & stale 89.56-90.97 ambient cruise peak, rejected tampered WS6 v1.7.7 cruise_phase_extrema_window / ambient rows, and passed unmodified live artifacts identically across staged/installed layouts"})

    # WAVE-T26: Fail-Closed Regression Guard — Gate 28-A Shared-Gate Dependence Disclosure,
    # Independent Unconditional oq012_clonogenic_regrowth_pass Evaluation, Janssen UCN0646 vs UNC0646 /
    # Reference Lateral Origin (0, 0) / Descent-Plus-Post-Landing Partition, First-Trigger vs Composite
    # Release Authority, Sangamo '393/'900 Expiry Separation, Per-Publication ZFDesign Assignees &
    # US20250191685A1 Declared A1 Count 27, & WS1/WS6 v1.7.7/WS7 v2.13.0 Tamper Rejection
    # (0 disk writes; runs identically in staged, installed-private, AND installed-public layouts!)

    # (1) Removing Gate 28-A shared-gate c1_psc: 0.88 -> 0.90 dependence disclosure from IIP-0076, DEC-158,
    #     WEBSITE_TRACK2_V2_DELTA_SPEC.md, GY-041, or MORNING_EXECUTIVE_BRIEF.md -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip76_text", iip76_text, "iip76"),
        ("dec157_158_text", dec157_158_text, "dec158"),
        ("website_spec_text", website_spec_text, "webspec"),
        ("gy041_text", gy041_text, "gy041"),
        ("brief_text", active_brief_t22, "brief"),
    ):
        mut_drop_g28_tok = orig_txt.replace(EXPECTED_WS7_GATE28A_DEPENDENCE_COMPARISON_TYPE, "ISOLATED_ELIGIBLE_ONLY")
        require(mut_drop_g28_tok != orig_txt, f"WAVE-T26 failed to strip Gate 28-A dependence token in {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_g28_tok: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T26_{lbl_tag}_strip_gate28a_dependence_comparison_type",
        )
        mut_drop_g28_num = orig_txt.replace("62.901640", "60.000000")
        require(mut_drop_g28_num != orig_txt, f"WAVE-T26 failed to strip 62.901640 in {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_g28_num: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T26_{lbl_tag}_strip_gate28a_62p901640",
        )

    # (2) Reintroducing `decision-eligible branch (oq012_clonogenic_regrowth_pass` OR omitting independent
    #     regrowth precedence (`:4464` / `independently of statistical power`) across IIP-0074, DEC-156,
    #     IIP-0076, DEC-158, GY-041, & Brief -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip74_text", iip74_text, "iip74"),
        ("dec155_156_text", dec155_156_text, "dec156"),
        ("iip76_text", iip76_text, "iip76"),
        ("dec157_158_text", dec157_158_text, "dec158"),
        ("gy041_text", gy041_text, "gy041"),
        ("brief_text", active_brief_t22, "brief"),
    ):
        mut_restrict_oq = orig_txt + "\nRestricted to decision-eligible branch (oq012_clonogenic_regrowth_pass).\n"
        err_oq_res = _expect_raises(
            lambda fk=field_key, mt=mut_restrict_oq: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T26_{lbl_tag}_restrict_oq012_in_de_paren",
        )
        require("OQ012_REGROWTH_RESTRICTED_TO_DECISION_ELIGIBLE" in err_oq_res, f"WAVE-T26 {lbl_tag} oq012 restrict unexpected error: {err_oq_res}")
        mut_drop_4464 = orig_txt.replace(":4464", ":0000")
        require(mut_drop_4464 != orig_txt, f"WAVE-T26 failed to strip :4464 from {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_4464: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T26_{lbl_tag}_omit_oq012_4464_precedence",
        )
        if lbl_tag in ("iip76", "dec158", "gy041", "brief"):
            mut_drop_indep = re.sub(r"independently\s+of\s+statistical\s+power", "only when statistically powered", orig_txt, flags=re.I)
            require(mut_drop_indep != orig_txt, f"WAVE-T26 failed to strip independent regrowth wording in {lbl_tag}")
            _expect_raises(
                lambda fk=field_key, mt=mut_drop_indep: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T26_{lbl_tag}_strip_independent_regrowth_wording",
            )

    # (3) Cross-IIP closures in IIP-0073/DEC-155, IIP-0074/DEC-156, IIP-0075/DEC-157, & stale 24/24 self-test ban -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip73_text", iip73_text, "iip73"),
        ("dec155_156_text", dec155_156_text, "dec155"),
    ):
        for drop_tok, tag_s in (
            ("UCN0646", "ucn0646"),
            ("(0, 0)", "ref_origin_0_0"),
            ("descent-plus-post-landing", "descent_plus_post_landing"),
        ):
            mut_73 = orig_txt.replace(drop_tok, "REMOVED_73_TOK")
            require(mut_73 != orig_txt, f"WAVE-T26 failed to strip {drop_tok} from {lbl_tag}")
            _expect_raises(
                lambda fk=field_key, mt=mut_73: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T26_{lbl_tag}_strip_{tag_s}",
            )
    for field_key, orig_txt, lbl_tag in (
        ("iip74_text", iip74_text, "iip74"),
        ("dec155_156_text", dec155_156_text, "dec156"),
    ):
        for drop_tok, tag_s in (
            ("evaluate_gate0v_composite_release.py", "composite_release_script"),
            ("wetlab_contract.py", "wetlab_contract_script"),
        ):
            mut_74 = orig_txt.replace(drop_tok, "REMOVED_74_TOK")
            require(mut_74 != orig_txt, f"WAVE-T26 failed to strip {drop_tok} from {lbl_tag}")
            _expect_raises(
                lambda fk=field_key, mt=mut_74: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T26_{lbl_tag}_strip_{tag_s}",
            )
    for field_key, orig_txt, lbl_tag in (
        ("iip75_text", iip75_text, "iip75"),
        ("dec157_158_text", dec157_158_text, "dec157"),
    ):
        for bad_tag, bad_phrase in (
            ("pending_across_27_claims", "US20250191685A1 is pending across 27 claims."),
            ("conflate_us2025_with_nyu", "US20250191685A1 assigned to NYU + University of Toronto."),
            ("conflate_wo2023_with_nyu", "WO2023097406A1 filed by University of Toronto; New York University."),
        ):
            mut_75 = (
                orig_txt.replace("\n## DEC-158", f"\n{bad_phrase}\n\n## DEC-158", 1)
                if lbl_tag == "dec157"
                else orig_txt + f"\n{bad_phrase}\n"
            )
            _expect_raises(
                lambda fk=field_key, mt=mut_75: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T26_{lbl_tag}_{bad_tag}",
            )
        mut_drop_900_exp = orig_txt.replace("2037-08-24", "2037-11-13")
        require(mut_drop_900_exp != orig_txt, f"WAVE-T26 failed to strip 2037-08-24 from {lbl_tag}")
        _expect_raises(
            lambda fk=field_key, mt=mut_drop_900_exp: _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T26_{lbl_tag}_conflate_393_900_expiry",
        )
    # Stale "24/24 self-tests PASS" rejected globally while legitimate 24/24 X-ray/flight counts remain valid!
    _expect_raises(
        lambda: _run_w7_mut(iip76_text=iip76_text + "\nWS7 passed 24/24 self-tests.\n"),
        (RuntimeError,),
        "WAVE-T26_stale_24_of_24_selftests_rejected",
    )

    # (4) Tampering with WS1 spelling/assignee/A1-27 closures, WS6 v1.7.7 post-cruise partition / shifted probe / Host40 audit,
    #     OR WS7 v2.13.0 Gate 28-A dependence disclosure & 5 audit flags -> MUST FAIL CLOSED!
    bad_ws1_ucn = copy.deepcopy(active_ws1_t23)
    bad_ws1_ucn["round5_ws1_operative_claim_scope_closures"]["round12_ws1_spelling_assignee_and_a1_count_closures"]["janssen_ucn0646_vs_unc0646_instrument_spelling_closure"]["preserved_spellings_by_instrument"]["EP3472303B1"]["printed_0646_spelling"] = "UNC0646"
    _expect_raises(lambda: audit_ws1_claim_chart_constraints(bad_ws1_ucn), (RuntimeError,), "WAVE-T26_ws1_ucn0646_tamper")

    bad_ws1_exp = copy.deepcopy(active_ws1_t23)
    bad_ws1_exp["round5_ws1_operative_claim_scope_closures"]["round12_ws1_spelling_assignee_and_a1_count_closures"]["sangamo_us10975393b2_vs_us11827900b2_expiry_qualifier_separation"]["US11827900B2"]["anticipated_expiration"] = "2037-11-13"
    _expect_raises(lambda: audit_ws1_claim_chart_constraints(bad_ws1_exp), (RuntimeError,), "WAVE-T26_ws1_900_expiry_tamper")

    bad_ws1_nyu = copy.deepcopy(active_ws1_t23)
    bad_ws1_nyu["round5_ws1_operative_claim_scope_closures"]["round12_ws1_spelling_assignee_and_a1_count_closures"]["zfdesign_per_publication_archived_assignee_separation"]["US20250191685A1"]["includes_nyu"] = True
    _expect_raises(lambda: audit_ws1_claim_chart_constraints(bad_ws1_nyu), (RuntimeError,), "WAVE-T26_ws1_us2025_nyu_tamper")

    bad_ws1_a27 = copy.deepcopy(active_ws1_t23)
    bad_ws1_a27["round5_ws1_operative_claim_scope_closures"]["round12_ws1_spelling_assignee_and_a1_count_closures"]["us20250191685a1_declared_a1_count_and_claim1_only_boundary"]["claims_2_to_27_replayable_verbatim_from_archive"] = True
    _expect_raises(lambda: audit_ws1_claim_chart_constraints(bad_ws1_a27), (RuntimeError,), "WAVE-T26_ws1_us2025_2_to_27_verbatim_tamper")

    bad_ws6_pcp = copy.deepcopy(dict(ws6_doc))
    bad_ws6_pcp["post_cruise_phase_partition"] = "UNSEPARATED_DESCENT_POST_LANDING"
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_pcp), (RuntimeError,), "WAVE-T26_ws6_v1p7_7_post_cruise_partition_tamper")

    bad_ws6_shift = copy.deepcopy(dict(ws6_doc))
    bad_ws6_shift["b0_13p58_lateral_origin_qualification"]["shifted_0p07_voxel_64p0um_probe"]["coarse_18x18x24_passes_unrounded"] = True
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_shift), (RuntimeError,), "WAVE-T26_ws6_v1p7_7_shifted_coarse_pass_tamper")

    bad_ws6_h40 = copy.deepcopy(dict(ws6_doc))
    for pf_r in bad_ws6_h40["engineering_plenum_and_transient_checks"]["commercial_aviation_8000ft_climb"]["post_flight_descent_and_post_landing_audit"]:
        if pf_r.get("scenario") == "After_685mmHg_Cruise" and abs(float(pf_r.get("plenum_h_mm", 0.0)) - 0.5) < 1e-6:
            pf_r["descent_only_time_cluster_above_160mmhg_min"] = 50.82
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_h40), (RuntimeError,), "WAVE-T26_ws6_v1p7_7_host40_descent_audit_tamper")

    for dep_flag in (
        "gate28a_shared_gate_dependence_disclosed",
        "h4_builders_reject_boolean_probabilities",
        "ws6_provenance_value_and_alias_consistency_verified",
        "governed_post_g48_route_declaration_required",
        "earned_policy_mode_coupled_entry_point_verified",
    ):
        bad_w7_f = copy.deepcopy(dict(w7_doc))
        bad_w7_f["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"][dep_flag] = False
        _expect_raises(lambda bw=bad_w7_f: audit_ws7_earned_zero_credit(bw), (RuntimeError,), f"WAVE-T26_ws7_{dep_flag}_false")

    bad_w7_g28 = copy.deepcopy(dict(w7_doc))
    bad_w7_g28["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"]["ineligible_dz_h1_joint_dependence_shift"]["p_d_or_z_h1_c1_0p90_pct"] = 89.549395
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_g28), (RuntimeError,), "WAVE-T26_ws7_gate28a_dz_h1_tamper")

    bad_w7_t25 = copy.deepcopy(dict(w7_doc))
    for tc in bad_w7_t25["fail_closed_self_tests"]["cases"]:
        if tc.get("test_id") == "WS7-T25":
            tc["passed"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_t25), (RuntimeError,), "WAVE-T26_ws7_t25_failed")

    # (5) Positive control: live unmodified v1.13.0 documents, WS1, WS6 v1.7.7, & WS7 v2.13.0 pass identically across staged & installed layouts!
    pos_t26 = _run_w7_mut(ws1_constraints_doc=active_ws1_t23)
    require(
        pos_t26["passed"] is True
        and pos_t26["ws6_post_cruise_phase_partition"] == EXPECTED_WS6_POST_CRUISE_PHASE_PARTITION
        and pos_t26["ws6_b0_13p58_lateral_origin_qualification_verified"] is True
        and pos_t26["ws6_post_flight_descent_and_post_landing_audit_verified"] is True
        and pos_t26["ws7_zero_credit_audit"]["ws7_t25_verified"] is True
        and pos_t26["ws7_zero_credit_audit"]["gate28a_shared_gate_dependence_disclosed"] is True
        and pos_t26["ws7_zero_credit_audit"]["gate28a_shared_gate_dependence_6cells_verified"] is True
        and pos_t26["ws1_claim_chart_constraints_audit"]["spelling_assignee_and_a1_count_closures_verified"] is True
        and pos_t26["cross_iip_governance_audit"]["zero_stale_pre_v1p13_version_extrema_and_regressions_verified"] is True,
        "WAVE-T26 positive control failed on unmodified live v1.13.0 artifacts",
    )
    cases.append({"test_id": "WAVE-T26", "passed": True, "summary": "Shared-gate & cross-IIP fail-closed regression guard rejected stripped Gate 28-A shared-gate c1_psc dependence disclosure across IIP-0076/DEC-158/website spec/GY-041/Brief; rejected decision-eligible-branch restriction or omitted :4464 independent regrowth precedence across IIP-0074/DEC-156/IIP-0076/DEC-158/GY-041/Brief; rejected stripped UCN0646 / reference origin (0, 0) / descent-plus-post-landing in IIP-0073/DEC-155, stripped evaluate_gate0v_composite_release.py / wetlab_contract.py in IIP-0074/DEC-156, reintroduced 'pending across 27 claims' / WO2023/US2025 NYU conflation / conflated '393/'900 expiry in IIP-0075/DEC-157, and stale '24/24 self-tests'; rejected tampered WS1 spelling/assignee/A1-27 closures, WS6 v1.7.7 post-cruise partition / shifted-probe / Host40 audit, and WS7 v2.13.0 audit flags / Gate 28-A dependence / WS7-T25; and passed unmodified live v1.13.0 artifacts identically across staged/installed layouts"})

    # WAVE-T27: v1.15.0 / v1.13.0 Fail-Closed Regression Guard — WS6 v1.7.7 Nominal 80.0 um Slab-Thickness Scope &
    # tau_n2 = 30.0 min / Illustrative 60.0 min Sensitivity, CNRS EP3474911B1 Claim 1 vs Product Claim 13 (formula (VI)),
    # US 11,788,101 B2 anticipated_expiration (zero 'adjusted' qualifier), Gate 5 :4497/:4507 Missing-Denominator-With-Survivor
    # Hold, Standalone (:6085/:6200) vs Composite (:3738) Unregistered-ID Holds, <= 2.0% Cross-Activation (zero 'zero cross-activation'),
    # IIP-0075/DEC-157 Proposed Stage-0 ZFN Protocol & GATE-46 Baseline CRISPR Terms, Website Two-Sentence Trial-vs-Graft-Model
    # Separation, WS7 v2.13.0 6-Cell Shared-Gate AE Disclosure & E6_AE Label, IIP-0076 Arm-Z Overlap, & PMAIP1_KD Knockdown
    # (0 disk writes; runs identically in staged, installed-private, AND installed-public layouts!)

    # (1) Tampering WS6 v1.7.7 slab_thickness_scope, 81/85 um swelling audit, tau_n2 assumption, or is_physiological_estimate -> MUST FAIL CLOSED!
    bad_ws6_slab = copy.deepcopy(dict(ws6_doc))
    bad_ws6_slab["slab_thickness_scope"] = "UNSCOPED_SLAB_80_TO_85UM"
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_slab), (RuntimeError,), "WAVE-T27_ws6_slab_thickness_scope_tamper")

    bad_ws6_81 = copy.deepcopy(dict(ws6_doc))
    for sc_case in bad_ws6_81["slab_thickness_swelling_sensitivity_audit"]["cases"]:
        if abs(float(sc_case.get("slab_h_um", 0.0)) - 81.0) < 1e-6:
            sc_case["passes_both_18x18x24_and_24x24x32"] = True
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_81), (RuntimeError,), "WAVE-T27_ws6_81um_swelling_pass_tamper")

    bad_ws6_tau = copy.deepcopy(dict(ws6_doc))
    bad_ws6_tau["n2_equilibration_tau_assumption_min"] = 60.0
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_tau), (RuntimeError,), "WAVE-T27_ws6_tau_n2_assumption_tamper")

    bad_ws6_phys = copy.deepcopy(dict(ws6_doc))
    bad_ws6_phys["n2_equilibration_tau_sensitivity_900m_40min"]["is_physiological_estimate"] = True
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_phys), (RuntimeError,), "WAVE-T27_ws6_tau_n2_phys_estimate_true")

    # (2) Tampering WS1 CNRS Claim 1 vs Product Claim 13 closure or injecting US11788101B2 'adjusted' qualifier into WS1 / WS3 -> MUST FAIL CLOSED!
    bad_ws1_cnrs = copy.deepcopy(active_ws1_t23)
    bad_ws1_cnrs["round5_ws1_operative_claim_scope_closures"]["round13_ws1_cnrs_ep3474911b1_claim1_vs_claim13_closure"]["method_route_avoidance_establishes_product_claim_13_non_coverage"] = True
    _expect_raises(lambda: audit_ws1_claim_chart_constraints(bad_ws1_cnrs), (RuntimeError,), "WAVE-T27_ws1_cnrs_method_establishes_product_non_coverage")

    bad_ws1_c13 = copy.deepcopy(active_ws1_t23)
    bad_ws1_c13["round5_ws1_operative_claim_scope_closures"]["round13_ws1_cnrs_ep3474911b1_claim1_vs_claim13_closure"]["ep3474911b1_product_claim_13"]["recites_starting_ch_substrate"] = True
    _expect_raises(lambda: audit_ws1_claim_chart_constraints(bad_ws1_c13), (RuntimeError,), "WAVE-T27_ws1_cnrs_claim13_ch_substrate_tamper")

    bad_ws1_adj = copy.deepcopy(active_ws1_t23)
    bad_ws1_adj["round5_ws1_operative_claim_scope_closures"]["us11788101b2_table2_verbatim_source_excerpt"]["expiration_type"] = "adjusted_expiration"
    _expect_raises(lambda: audit_ws1_claim_chart_constraints(bad_ws1_adj), (RuntimeError,), "WAVE-T27_ws1_us11788_adjusted_expiry_tamper")

    bad_ws3_adj = copy.deepcopy(dict(ws3_public_doc))
    bad_ws3_adj["pd4_insulators"]["verbatim_patent_fto_clearance"]["US11788101B2_Claims_1_and_10_exp_2037_03_29"] = (
        "US 11,788,101 B2 adjusted expiration 2037-03-29 cleared."
    )
    _expect_raises(lambda: audit_ws3_public_metadata_governance(bad_ws3_adj), (RuntimeError,), "WAVE-T27_ws3_us11788_adjusted_expiry_tamper")

    # (3) Stripping slab/tau_n2/CNRS tokens from IIP-0073 / DEC-155 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip73_text", iip73_text, "iip73"),
        ("dec155_156_text", dec155_156_text, "dec155"),
    ):
        for drop_tok, tag_s in (
            (EXPECTED_WS6_SLAB_THICKNESS_SCOPE, "slab_scope"),
            ("14.5124", "tau_n2_60min_14p5124"),
            ("formula (VI)", "cnrs_formula_vi"),
            (":4448", "cnrs_claim13_4448"),
        ):
            mut_73 = orig_txt.replace(drop_tok, "REMOVED_V15_73")
            require(mut_73 != orig_txt, f"WAVE-T27 failed to strip {drop_tok} from {lbl_tag}")
            _expect_raises(
                lambda fk=field_key, mt=mut_73: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T27_{lbl_tag}_strip_{tag_s}",
            )

    # (4) Stripping Gate 5 :4497/:4507 hold, standalone vs composite unregistered-ID holds, <= 2.0%, OR reintroducing 'zero cross-activation' / US11788101B2 adjusted expiry in IIP-0074 / DEC-156 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip74_text", iip74_text, "iip74"),
        ("dec155_156_text", dec155_156_text, "dec156"),
    ):
        for drop_tok, tag_s in (
            (EXPECTED_GATE5_MISSING_DENOM_HOLD, "gate5_missing_denom_hold"),
            (EXPECTED_GATE0V_STANDALONE_UNREG_HOLD, "gate0v_standalone_unreg_hold"),
            (EXPECTED_GATE0V_COMPOSITE_UNREG_HOLD, "gate0v_composite_unreg_hold"),
            ("<= 2.0%", "cross_activation_2pct"),
        ):
            mut_74 = orig_txt.replace(drop_tok, "REMOVED_V15_74")
            require(mut_74 != orig_txt, f"WAVE-T27 failed to strip {drop_tok} from {lbl_tag}")
            _expect_raises(
                lambda fk=field_key, mt=mut_74: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T27_{lbl_tag}_strip_{tag_s}",
            )
        for bad_tag, bad_inj in (
            ("zero_cross_activation", "OpenSwitch-2 has zero cross-activation."),
            ("us11788_adjusted_exp", "US 11,788,101 B2 adjusted expiration 2037-03-29."),
        ):
            mut_74_bad = orig_txt + f"\n{bad_inj}\n"
            _expect_raises(
                lambda fk=field_key, mt=mut_74_bad: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T27_{lbl_tag}_{bad_tag}",
            )
    _expect_raises(
        lambda: audit_w6_iip74_dec156_tokens(iip74_text + "\nzero cross-activation\n", dec155_156_text),
        (RuntimeError,),
        "WAVE-T27_w6_iip74_zero_cross_activation",
    )

    # (5) Reintroducing 'ZFN-Validated' / 'ZFN-validated' or 'remain in force until late 2033' in IIP-0075 / DEC-157 -> MUST FAIL CLOSED!
    for field_key, orig_txt, lbl_tag in (
        ("iip75_text", iip75_text, "iip75"),
        ("dec157_158_text", dec157_158_text, "dec157"),
    ):
        for bad_tag, bad_inj in (
            ("zfn_validated_cap", "GATE-49 uses ZFN-Validated off-target assays."),
            ("zfn_validated_low", "GATE-49 uses ZFN-validated off-target assays."),
            ("remain_in_force_2033", "Broad patents remain in force until late 2033."),
        ):
            mut_75_bad = (
                orig_txt.replace("\n## DEC-158", f"\n{bad_inj}\n\n## DEC-158", 1)
                if lbl_tag == "dec157"
                else orig_txt + f"\n{bad_inj}\n"
            )
            _expect_raises(
                lambda fk=field_key, mt=mut_75_bad: _run_w7_mut(**{fk: mt}),
                (RuntimeError,),
                f"WAVE-T27_{lbl_tag}_{bad_tag}",
            )

    # (6) Collapsing two-sentence trial-vs-graft-model separation on WEBSITE_TRACK2_V2_DELTA_SPEC.md L174 or L180 -> BOTH W7 AND W9 MUST FAIL CLOSED!
    sep_anchor = "neither measured graft outcomes nor clinical trial confidence intervals. Separately, the cited"
    require(website_spec_text.count(sep_anchor) == 2, "WAVE-T27 expected exactly 2 two-sentence separation anchors in WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    mut_ws_l174 = website_spec_text.replace(sep_anchor, "neither measured graft outcomes nor trial CIs; the cited", 1)
    _expect_raises(lambda: _run_w7_mut(website_spec_text=mut_ws_l174), (RuntimeError,), "WAVE-T27_w7_webspec_l174_sep_removed")
    _expect_raises(lambda: run_gate_w9(mut_ws_l174, ws6_doc, w7_doc), (RuntimeError,), "WAVE-T27_w9_webspec_l174_sep_removed")
    idx_first_sep = website_spec_text.index(sep_anchor)
    idx_second_sep = website_spec_text.index(sep_anchor, idx_first_sep + len(sep_anchor))
    mut_ws_l180 = (
        website_spec_text[:idx_second_sep]
        + "neither measured graft outcomes nor trial CIs; the cited"
        + website_spec_text[idx_second_sep + len(sep_anchor) :]
    )
    _expect_raises(lambda: _run_w7_mut(website_spec_text=mut_ws_l180), (RuntimeError,), "WAVE-T27_w7_webspec_l180_sep_removed")
    _expect_raises(lambda: run_gate_w9(mut_ws_l180, ws6_doc, w7_doc), (RuntimeError,), "WAVE-T27_w9_webspec_l180_sep_removed")

    # (7) Tampering WS7 v2.13.0 6-cell AE shared-gate disclosure, E6_AE label, WS7-T26, Arm-Z overlap, PMAIP1_KD knockdown, or injecting stale v1.14.0/v1.7.6/v2.12.0/25/25/WAVE-T26 -> MUST FAIL CLOSED!
    bad_w7_e6_lbl = copy.deepcopy(dict(w7_doc))
    bad_w7_e6_lbl["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["sensitivities"]["E6_AE_Downside_5Arm_ATG"]["label"] = "5-Arm AE Downside (Eligible-Only)"
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_e6_lbl), (RuntimeError,), "WAVE-T27_ws7_e6_ae_eligible_only_label_tamper")

    bad_w7_6cell = copy.deepcopy(dict(w7_doc))
    bad_w7_6cell["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"]["five_arm_ineligible_dz_full_success_by_regimen_and_phi"].pop("optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50")
    bad_w7_6cell["earned_track2_v2_iip0073_0076"]["gate28a_shared_gate_dependence_sensitivity_disclosure"]["five_arm_ineligible_dz_full_success_by_regimen_and_phi"].pop("optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50")
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_6cell), (RuntimeError,), "WAVE-T27_ws7_drop_ae_6cell_disclosure")

    for v13_flag in ("gate28a_ae_downside_dependence_disclosed_and_labeled", "ws6_v177_slab_thickness_and_tau_n2_verified"):
        bad_w7_v13f = copy.deepcopy(dict(w7_doc))
        bad_w7_v13f["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"][v13_flag] = False
        _expect_raises(lambda bw=bad_w7_v13f: audit_ws7_earned_zero_credit(bw), (RuntimeError,), f"WAVE-T27_ws7_{v13_flag}_false")

    bad_w7_t26 = copy.deepcopy(dict(w7_doc))
    for tc in bad_w7_t26["fail_closed_self_tests"]["cases"]:
        if tc.get("test_id") == "WS7-T26":
            tc["passed"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_t26), (RuntimeError,), "WAVE-T27_ws7_t26_failed")

    for drop_76, tag_76 in (
        ("0.447638", "ae_dz_0p447638"),
        ("72.476847", "armz_h3_72p476847"),
        ("0.062880", "armz_full_0p062880"),
        ("PMAIP1_KD", "pmaip1_kd"),
    ):
        mut_76 = iip76_text.replace(drop_76, "REMOVED_V15_76")
        require(mut_76 != iip76_text, f"WAVE-T27 failed to strip {drop_76} from IIP-0076")
        _expect_raises(lambda mt=mut_76: _run_w7_mut(iip76_text=mt), (RuntimeError,), f"WAVE-T27_iip76_strip_{tag_76}")

    mut_gy_kd = re.sub(r"not\s+a\s+genetic\s+knockout", "a genetic knockout", gy041_text, flags=re.I)
    require(mut_gy_kd != gy041_text, "WAVE-T27 failed to mutate PMAIP1_KD knockdown wording in GY-041")
    _expect_raises(lambda: _run_w7_mut(gy041_text=mut_gy_kd), (RuntimeError,), "WAVE-T27_gy041_pmaip1_kd_knockout_conflation")

    for stale_inj_tag, stale_inj_tok in (
        ("v1130", "v1.13.0"),
        ("v176", "v1.7.6"),
        ("v2120", "v2.12.0"),
        ("25of25", "25/25"),
        ("wave_t26", "WAVE-T26"),
    ):
        _expect_raises(
            lambda st=stale_inj_tok: _run_w7_mut(iip76_text=iip76_text + f"\nStale {st}\n"),
            (RuntimeError,),
            f"WAVE-T27_stale_{stale_inj_tag}_rejected",
        )

    # (8) Positive control: live unmodified v1.14.0 / WS1 / WS6 v1.7.8 / WS7 v2.14.0 artifacts pass W7 & W9 cleanly across all layouts!
    pos_t27 = _run_w7_mut(ws1_constraints_doc=active_ws1_t23)
    pos_w9_t27, _, _ = run_gate_w9(website_spec_text, ws6_doc, w7_doc)
    require(
        pos_t27["passed"] is True
        and pos_t27["ws6_slab_thickness_scope"] == EXPECTED_WS6_SLAB_THICKNESS_SCOPE
        and pos_t27["ws6_slab_thickness_swelling_sensitivity_audit_verified"] is True
        and pos_t27["ws6_n2_equilibration_tau_sensitivity_900m_40min_verified"] is True
        and pos_t27["ws7_zero_credit_audit"]["ws7_t26_verified"] is True
        and pos_t27["ws7_zero_credit_audit"]["gate28a_ae_downside_dependence_disclosed_and_labeled"] is True
        and pos_t27["ws7_zero_credit_audit"]["gate28a_shared_gate_dependence_6cells_verified"] is True
        and pos_t27["ws7_zero_credit_audit"]["ws6_v177_slab_thickness_and_tau_n2_verified"] is True
        and pos_t27["ws1_claim_chart_constraints_audit"]["cnrs_ep3474911b1_claim1_vs_claim13_and_us11383008b2_separated_verified"] is True
        and pos_t27["ws1_claim_chart_constraints_audit"]["us11788101b2_anticipated_expiration_2037_03_29_zero_adjusted_verified"] is True
        and pos_t27["cross_iip_governance_audit"]["website_two_sentence_trial_vs_graft_model_separation_verified"] is True
        and pos_w9_t27["two_sentence_trial_vs_graft_model_separation_verified"] is True,
        "WAVE-T27 positive control failed on unmodified live v1.14.0 artifacts",
    )
    cases.append({"test_id": "WAVE-T27", "passed": True, "summary": "v1.15.0 regression guard rejected tampered WS6 slab_thickness_scope / 81 um swelling / tau_n2=30 min assumption / physiological-estimate flag; rejected tampered WS1 CNRS EP3474911B1 Claim 1 vs Product Claim 13 closure & US 11,788,101 B2 'adjusted' qualifier in WS1/WS3/IIP-0074/DEC-156; rejected stripped slab/tau_n2/CNRS tokens in IIP-0073/DEC-155, stripped Gate 5 :4497/:4507 hold / standalone vs composite unregistered-ID holds / <=2.0% cross-activation & reintroduced 'zero cross-activation' in IIP-0074/DEC-156; rejected reintroduced 'ZFN-Validated'/'ZFN-validated' & 'remain in force until late 2033' in IIP-0075/DEC-157; rejected collapsed two-sentence trial-vs-graft-model separation on WEBSITE_TRACK2_V2_DELTA_SPEC.md L174/L180 in BOTH W7 and W9; rejected tampered WS7 6-cell AE shared-gate disclosure / E6_AE label / WS7-T26, stripped Arm-Z overlap & PMAIP1_KD knockdown wording, and stale v1.13.0/v1.7.6/v2.12.0/25-of-25/WAVE-T26 tokens; and passed unmodified live v1.14.0 artifacts identically across staged/installed layouts"})

    # WAVE-T28: v1.16.0 / v1.14.0 Fail-Closed Regression Guard — WS6 v1.7.8 80.05 um Sub-Micron Swelled Probe
    # (`PASS_SUBMICRON_PROBE_STILL_HELD_ABOVE_NOMINAL_80P0_UM_G47_02_G47_03`) & WS7 v2.14.0 (`WS7-T27`,
    # `ws6_v178_submicron_swelled_probe_verified`, `single_round_unrounded_deltas_and_strassen_verified`),
    # IIP-0073 Google Patents Publication Screening (zero 'Primary-Register'), IIP-0074/DEC-156/GY-041/Brief
    # UCSC LiftOver `:110/:679` Unverified Attribution (zero 'Ensembl REST'), Gate 5 Submitted `u95_exact` `1e-18`
    # Absolute Tolerance Separated From `<= 1e-8` Cutoff on Independently Recomputed 75-Digit Decimal Bound,
    # IIP-0075/DEC-157 `EP3138910` Unverified Qualifier Scoped Separately From US `US 10,731,181 B2`,
    # Single-Rounded Unrounded Deltas (`0.9801`, `[65.40, 71.82]`) & Dinic Strassen Coupling Footnotes (`d123`, `d4_mod`),
    # Mandatory Step 4A Private-Root `private_upstream_foldin` Verification Before Step 4B Public Bundle Check in W7 & W9,
    # and Stale Pre-v1.16.0/v1.14.0 Token Bans (0 disk writes; runs identically in staged, installed-private, AND installed-public layouts!)

    # (1) WS6 v1.7.8 80.05 um sub-micron swelled probe tamper & WS7 v2.14.0 flags/T27/single-round deltas/Strassen tamper -> MUST FAIL CLOSED!
    bad_ws6_drop_8005 = copy.deepcopy(dict(ws6_doc))
    bad_ws6_drop_8005["slab_thickness_swelling_sensitivity_audit"]["cases"] = [
        c for c in bad_ws6_drop_8005["slab_thickness_swelling_sensitivity_audit"]["cases"]
        if abs(float(c.get("slab_h_um", 0.0)) - 80.05) > 1e-6
    ]
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_drop_8005), (RuntimeError,), "WAVE-T28_ws6_drop_80p05um_submicron_probe")

    bad_ws6_8005_verdict = copy.deepcopy(dict(ws6_doc))
    for sc_case in bad_ws6_8005_verdict["slab_thickness_swelling_sensitivity_audit"]["cases"]:
        if abs(float(sc_case.get("slab_h_um", 0.0)) - 80.05) < 1e-6:
            sc_case["verdict"] = "PASS_RELEASED_ABOVE_NOMINAL"
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_8005_verdict), (RuntimeError,), "WAVE-T28_ws6_80p05um_verdict_tamper")

    bad_ws6_8005_fail = copy.deepcopy(dict(ws6_doc))
    for sc_case in bad_ws6_8005_fail["slab_thickness_swelling_sensitivity_audit"]["cases"]:
        if abs(float(sc_case.get("slab_h_um", 0.0)) - 80.05) < 1e-6:
            sc_case["passes_both_18x18x24_and_24x24x32"] = False
    _expect_raises(lambda: audit_ws6_v1p7_8(bad_ws6_8005_fail), (RuntimeError,), "WAVE-T28_ws6_80p05um_pass_flag_false")

    for v14_flag in ("ws6_v178_submicron_swelled_probe_verified", "single_round_unrounded_deltas_and_strassen_verified"):
        bad_w7_v14f = copy.deepcopy(dict(w7_doc))
        bad_w7_v14f["earned_track2_v2_iip0073_0076"]["zero_unearned_biologic_credit_audit"][v14_flag] = False
        _expect_raises(lambda bw=bad_w7_v14f: audit_ws7_earned_zero_credit(bw), (RuntimeError,), f"WAVE-T28_ws7_{v14_flag}_false")

    bad_w7_t27 = copy.deepcopy(dict(w7_doc))
    for tc in bad_w7_t27["fail_closed_self_tests"]["cases"]:
        if tc.get("test_id") == "WS7-T27":
            tc["passed"] = False
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_t27), (RuntimeError,), "WAVE-T28_ws7_t27_failed")

    bad_w7_09802 = copy.deepcopy(dict(w7_doc))
    bad_w7_09802["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"]["five_arm_ineligible_dz_full_success_by_regimen_and_phi"]["zero_drug_c3_0p942__phi_0p25"]["full_5arm_delta_pp"] = 0.9802
    bad_w7_09802["earned_track2_v2_iip0073_0076"]["gate28a_shared_gate_dependence_sensitivity_disclosure"]["five_arm_ineligible_dz_full_success_by_regimen_and_phi"]["zero_drug_c3_0p942__phi_0p25"]["full_5arm_delta_pp"] = 0.9802
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_09802), (RuntimeError,), "WAVE-T28_ws7_double_rounded_0p9802_tamper")

    bad_w7_6541 = copy.deepcopy(dict(w7_doc))
    bad_w7_6541["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"]["E5_Staged_G28A_EligOnly_5Arm_ZD"]["model_1b_central"]["phi_0p50"]["strassen_min_2dp_pct"] = 65.41
    _expect_raises(lambda: audit_ws7_earned_zero_credit(bad_w7_6541), (RuntimeError,), "WAVE-T28_ws7_double_rounded_strassen_65p41_tamper")

    # (2) IIP-0073 & DEC-155: reintroducing 'Primary-Register', stripping 'Google Patents publication screening', or stripping 80.05 um probe -> MUST FAIL CLOSED!
    _expect_raises(
        lambda: _run_w7_mut(iip73_text=iip73_text + "\nPrimary-Register FTO Audit.\n"),
        (RuntimeError,),
        "WAVE-T28_iip73_reintroduce_primary_register",
    )
    mut_73_gpat = iip73_text.replace("Google Patents publication screening", "Generic Web Screening")
    require(mut_73_gpat != iip73_text, "WAVE-T28 failed to strip Google Patents publication screening from IIP-0073")
    _expect_raises(lambda: _run_w7_mut(iip73_text=mut_73_gpat), (RuntimeError,), "WAVE-T28_iip73_strip_google_patents_screening")
    for fk_73, orig_73, tag_73 in (("iip73_text", iip73_text, "iip73"), ("dec155_156_text", dec155_156_text, "dec155")):
        mut_8005 = orig_73.replace(EXPECTED_WS6_SUBMICRON_PROBE_VERDICT, "REMOVED_SUBMICRON_VERDICT")
        require(mut_8005 != orig_73, f"WAVE-T28 failed to strip submicron verdict from {tag_73}")
        _expect_raises(lambda fk=fk_73, mt=mut_8005: _run_w7_mut(**{fk: mt}), (RuntimeError,), f"WAVE-T28_{tag_73}_strip_80p05_verdict")

    # (3) IIP-0074, DEC-156, GY-041, Brief: reintroducing 'Ensembl REST' OR stripping 'UCSC LiftOver' / ':110' / '1e-18' / ':4560' -> MUST FAIL CLOSED!
    for fk_en, orig_en, tag_en in (
        ("iip74_text", iip74_text, "iip74"),
        ("dec155_156_text", dec155_156_text, "dec156"),
        ("gy041_text", gy041_text, "gy041"),
        ("brief_text", active_brief_t22, "brief"),
    ):
        _expect_raises(
            lambda fk=fk_en, mt=(orig_en + "\nConverted via Ensembl REST API.\n"): _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T28_{tag_en}_reintroduce_ensembl_rest",
        )
    for fk_74, orig_74, tag_74 in (("iip74_text", iip74_text, "iip74"), ("dec155_156_text", dec155_156_text, "dec156")):
        for drop_74, dt_tag in (("UCSC LiftOver", "ucsc_liftover"), ("1e-18", "gate5_1e18_tol"), (":4586", "gate5_4586_cutoff")):
            mut_74 = orig_74.replace(drop_74, "REMOVED_V16_74")
            require(mut_74 != orig_74, f"WAVE-T28 failed to strip {drop_74} from {tag_74}")
            _expect_raises(lambda fk=fk_74, mt=mut_74: _run_w7_mut(**{fk: mt}), (RuntimeError,), f"WAVE-T28_{tag_74}_strip_{dt_tag}")

    # (4) IIP-0075 & DEC-157: stripping EP3138910 or removing 'unverified' qualification near EP3138910 -> MUST FAIL CLOSED!
    for fk_75, orig_75, tag_75 in (("iip75_text", iip75_text, "iip75"), ("dec157_158_text", dec157_158_text, "dec157")):
        mut_ep_drop = orig_75.replace("EP3138910", "REMOVED_EP_ID")
        require(mut_ep_drop != orig_75, f"WAVE-T28 failed to strip EP3138910 from {tag_75}")
        _expect_raises(lambda fk=fk_75, mt=mut_ep_drop: _run_w7_mut(**{fk: mt}), (RuntimeError,), f"WAVE-T28_{tag_75}_strip_ep3138910")
        mut_ep_unq = (
            orig_75.replace("\n## DEC-158", "\nEP3138910 expires Dec 5, 2033 in Europe.\n\n## DEC-158", 1)
            if tag_75 == "dec157"
            else orig_75 + "\nEP3138910 expires Dec 5, 2033 in Europe.\n"
        )
        _expect_raises(lambda fk=fk_75, mt=mut_ep_unq: _run_w7_mut(**{fk: mt}), (RuntimeError,), f"WAVE-T28_{tag_75}_unqualified_ep3138910")

    # (5) IIP-0076, WS7 Report, Website Spec, Brief: reintroducing double-rounded '0.9802' / '[65.41, 71.82]', stripping '0.9801' / '[65.40, 71.82]' / Dinic Strassen footnotes -> MUST FAIL CLOSED!
    for fk_dr, orig_dr, tag_dr in (
        ("iip76_text", iip76_text, "iip76"),
        ("website_spec_text", website_spec_text, "webspec"),
        ("brief_text", active_brief_t22, "brief"),
    ):
        _expect_raises(
            lambda fk=fk_dr, mt=(orig_dr + "\nDelta +0.9802 pp.\n"): _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T28_{tag_dr}_reintroduce_0p9802",
        )
        _expect_raises(
            lambda fk=fk_dr, mt=(orig_dr + "\nStrassen [65.41, 71.82].\n"): _run_w7_mut(**{fk: mt}),
            (RuntimeError,),
            f"WAVE-T28_{tag_dr}_reintroduce_65p41",
        )
    for drop_76_r14, tag_76_r14 in (
        ("0.9801", "single_round_0p9801"),
        ("[65.40, 71.82]", "single_round_strassen_65p40"),
        ("Dinic Strassen coupling footnote", "dinic_strassen_footnotes"),
        ("d123", "dinic_d123"),
    ):
        mut_76_r14 = iip76_text.replace(drop_76_r14, "REMOVED_V16_76")
        require(mut_76_r14 != iip76_text, f"WAVE-T28 failed to strip {drop_76_r14} from IIP-0076")
        _expect_raises(lambda mt=mut_76_r14: _run_w7_mut(iip76_text=mt), (RuntimeError,), f"WAVE-T28_iip76_strip_{tag_76_r14}")
    mut_ws7rep_fn = ws7_report_text.replace("Dinic Strassen Coupling Scope Footnote", "REMOVED_STRASSEN_FN")
    require(mut_ws7rep_fn != ws7_report_text, "WAVE-T28 failed to strip Dinic Strassen footnote from WS7_PORTFOLIO_VERIFIER_REPORT.md")
    _expect_raises(lambda: _run_w7_mut(ws7_report_text=mut_ws7rep_fn), (RuntimeError,), "WAVE-T28_ws7_report_strip_strassen_footnote")

    # (6) WEBSITE_TRACK2_V2_DELTA_SPEC.md: stripping Step 4A / private_upstream_foldin OR ordering Step 4B before Step 4A -> BOTH W7 AND W9 MUST FAIL CLOSED!
    mut_ws_no_4a = website_spec_text.replace("Step 4A", "Step 4X")
    require(mut_ws_no_4a != website_spec_text, "WAVE-T28 failed to strip Step 4A from WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    _expect_raises(lambda: _run_w7_mut(website_spec_text=mut_ws_no_4a), (RuntimeError,), "WAVE-T28_w7_webspec_strip_step4a")
    _expect_raises(lambda: run_gate_w9(mut_ws_no_4a, ws6_doc, w7_doc), (RuntimeError,), "WAVE-T28_w9_webspec_strip_step4a")
    mut_ws_no_puf = website_spec_text.replace("private_upstream_foldin", "public_only_projection")
    require(mut_ws_no_puf != website_spec_text, "WAVE-T28 failed to strip private_upstream_foldin from WEBSITE_TRACK2_V2_DELTA_SPEC.md")
    _expect_raises(lambda: _run_w7_mut(website_spec_text=mut_ws_no_puf), (RuntimeError,), "WAVE-T28_w7_webspec_strip_private_upstream_foldin")
    _expect_raises(lambda: run_gate_w9(mut_ws_no_puf, ws6_doc, w7_doc), (RuntimeError,), "WAVE-T28_w9_webspec_strip_private_upstream_foldin")
    mut_ws_swap_4a4b = (
        website_spec_text
        .replace("**Step 4A", "__TMP_STEP4A__", 1)
        .replace("**Step 4B", "**Step 4A", 1)
        .replace("__TMP_STEP4A__", "**Step 4B", 1)
    )
    _expect_raises(lambda: _run_w7_mut(website_spec_text=mut_ws_swap_4a4b), (RuntimeError,), "WAVE-T28_w7_webspec_step4b_before_step4a")
    _expect_raises(lambda: run_gate_w9(mut_ws_swap_4a4b, ws6_doc, w7_doc), (RuntimeError,), "WAVE-T28_w9_webspec_step4b_before_step4a")

    # (7) Stale pre-v1.16.0 / pre-v1.14.0 version & line-citation tokens rejected globally
    for stale16_tag, stale16_tok in (
        ("v1150", "v1.15.0"),
        ("wave_v1140", "Wave v1.14.0"),
        ("v177", "v1.7.7"),
        ("v2130", "v2.13.0"),
        ("26of26", "26/26"),
        ("wave_t27", "WAVE-T27"),
        ("line_8841", ":8841"),
    ):
        _expect_raises(
            lambda st=stale16_tok: _run_w7_mut(iip76_text=iip76_text + f"\nStale {st}\n"),
            (RuntimeError,),
            f"WAVE-T28_stale_{stale16_tag}_rejected",
        )

    # (8) Positive control: live unmodified v1.14.0 / WS1 / WS6 v1.7.8 / WS7 v2.14.0 artifacts pass W7 & W9 cleanly across ALL layouts!
    pos_t28 = _run_w7_mut(ws1_constraints_doc=active_ws1_t23)
    pos_w9_t28, _, _ = run_gate_w9(website_spec_text, ws6_doc, w7_doc)
    require(
        pos_t28["passed"] is True
        and pos_t28["ws6_v178_submicron_swelled_probe_verified"] is True
        and pos_t28["ws7_zero_credit_audit"]["ws7_t27_verified"] is True
        and pos_t28["ws7_zero_credit_audit"]["ws6_v178_submicron_swelled_probe_verified"] is True
        and pos_t28["ws7_zero_credit_audit"]["single_round_unrounded_deltas_and_strassen_verified"] is True
        and pos_t28["cross_iip_governance_audit"]["iip0073_submicron_80p05um_and_google_patents_screening_verified"] is True
        and pos_t28["cross_iip_governance_audit"]["iip0074_dec156_ucsc_liftover_unverified_and_gate5_1e18_tolerance_verified"] is True
        and pos_t28["cross_iip_governance_audit"]["iip0075_dec157_ep3138910_unverified_and_us10731181_scoped_verified"] is True
        and pos_t28["cross_iip_governance_audit"]["iip0076_single_round_0p9801_65p40_and_dinic_strassen_footnotes_verified"] is True
        and pos_t28["cross_iip_governance_audit"]["website_step4a_private_foldin_before_step4b_verified"] is True
        and pos_t28["cross_iip_governance_audit"]["zero_stale_pre_v1p14_version_extrema_and_polish_regressions_verified"] is True
        and pos_w9_t28["section_2p6_step4a_private_foldin_before_step4b_verified"] is True,
        "WAVE-T28 positive control failed on unmodified live v1.14.0 artifacts",
    )
    cases.append({"test_id": "WAVE-T28", "passed": True, "summary": "v1.16.0 fail-closed regression guard rejected dropped/tampered WS6 v1.7.8 80.05 um sub-micron swelled probe & WS7 v2.14.0 WS7-T27 / single-round delta (`0.9802`) / 2-dp Strassen (`65.41`) flags; rejected reintroduced 'Primary-Register' & stripped 'Google Patents publication screening' in IIP-0073; rejected reintroduced 'Ensembl REST' & stripped 'UCSC LiftOver' / Gate 5 `1e-18` tolerance / `:4586` cutoff in IIP-0074/DEC-156/GY-041/Brief; rejected stripped or unqualified `EP3138910` in IIP-0075/DEC-157; rejected reintroduced `0.9802`/`[65.41, 71.82]` & stripped `0.9801`/`[65.40, 71.82]`/Dinic Strassen coupling footnotes (`d123`, `d4_mod`) in IIP-0076 & WS7 Report; rejected stripped or reordered Step 4A (`private_upstream_foldin`) before Step 4B (`--verify-public-bundle`) in WEBSITE_TRACK2_V2_DELTA_SPEC.md across BOTH W7 and W9; rejected stale `v1.15.0`/`Wave v1.14.0`/`v1.7.7`/`v2.13.0`/`26/26`/`WAVE-T27`/`:8841` tokens; and passed unmodified live v1.14.0 / WS6 v1.7.8 / WS7 v2.14.0 artifacts identically across staged/installed layouts"})

    require(len(cases) == 28 and all(c["passed"] for c in cases), "Not all 28 self-tests passed")
    return {
        "passed": True,
        "total_tests": len(cases),
        "passed_tests": sum(1 for c in cases if c["passed"]),
        "disk_writes": 0,
        "cases": cases,
    }


# ---------------------------------------------------------------------------
# Main Wave Orchestrators (Staged 10-Gate & Public 15-Target Installed Mode)
# ---------------------------------------------------------------------------

def execute_wave_verification(
    *,
    openislet_root: Path,
    website_root: Path | None,
    out_receipt: Path,
    check_mode: bool,
    mode: str = "staged",
    check_live_website: bool = False,
) -> tuple[dict[str, Any], str, dict[str, Any]]:
    if mode == "installed":
        return execute_installed_public_verification(
            openislet_root=openislet_root,
            website_root=website_root,
            receipt_path=out_receipt,
            check_live_website=check_live_website,
        )

    # Load all 8 staged files raw bytes (enforcing UTF-8 LF-only & pinned v1.13.0 SHA-256)
    draft_raw_bytes: dict[str, bytes] = {}
    draft_texts: dict[str, str] = {}
    staged_file_hashes: dict[str, str] = {}
    for fname in STAGED_WAVE_FILES:
        p = DRAFT_DIR / fname
        require(p.is_file(), f"Missing staged wave file: iip_wave_drafts/{fname}")
        raw = p.read_bytes()
        txt = check_lf_only_utf8(raw, f"iip_wave_drafts/{fname}")
        rel_key = f"iip_wave_drafts/{fname}"
        dig = sha256_bytes(raw)
        if rel_key in EXPECTED_STAGED_WAVE_SHA256:
            require(
                dig == EXPECTED_STAGED_WAVE_SHA256[rel_key],
                f"PINNED_STAGED_SHA256_MISMATCH for {rel_key}: observed={dig} != expected={EXPECTED_STAGED_WAVE_SHA256[rel_key]}",
            )
        draft_raw_bytes[fname] = raw
        draft_texts[fname] = txt
        staged_file_hashes[rel_key] = dig

    ws3_pub_path = DRAFT_DIR / "ws3_public_section9p1_metadata.json"
    require(ws3_pub_path.is_file(), "Missing iip_wave_drafts/ws3_public_section9p1_metadata.json")
    ws3_pub_raw = ws3_pub_path.read_bytes()
    ws3_pub_text = check_lf_only_utf8(ws3_pub_raw, "iip_wave_drafts/ws3_public_section9p1_metadata.json")
    ws3_pub_obj_w2 = strict_json_loads(ws3_pub_raw)

    pubmed_cache_path = DRAFT_DIR / "pubmed_14_verified_esummary.json"
    require(pubmed_cache_path.is_file(), "Missing iip_wave_drafts/pubmed_14_verified_esummary.json")
    pubmed_cache_raw = pubmed_cache_path.read_bytes()
    check_lf_only_utf8(pubmed_cache_raw, "iip_wave_drafts/pubmed_14_verified_esummary.json")

    brief_path = DRAFT_DIR / "MORNING_EXECUTIVE_BRIEF.md"
    require(brief_path.is_file(), "Missing iip_wave_drafts/MORNING_EXECUTIVE_BRIEF.md")
    brief_text = check_lf_only_utf8(brief_path.read_bytes(), "iip_wave_drafts/MORNING_EXECUTIVE_BRIEF.md")

    # Gate W1: Live OpenIslet governance ID de-collision, GY-041 merge, & pinned NCBI PubMed cache
    gate_w1, pubmed_records = run_gate_w1(
        openislet_root,
        draft_texts,
        draft_raw_bytes,
        ws3_pub_text,
        pubmed_cache_raw,
        mode="staged",
    )

    # Load optional live export-public.mjs LEAKS rules (never alters portable_payload_sha256!)
    live_export_rules = load_live_export_public_leaks(website_root)
    verifier_rel = f"iip_wave_drafts/{Path(__file__).name}"
    verifier_raw = Path(__file__).read_bytes()
    check_lf_only_utf8(verifier_raw, verifier_rel)

    receipt_resolved = out_receipt.resolve()
    default_receipt_resolved = DEFAULT_RECEIPT_OUT.resolve()
    draft_dir_all_texts: dict[str, str] = {}
    for p in sorted(DRAFT_DIR.rglob("*")):
        if not p.is_file():
            continue
        if p.name == "__pycache__" or p.suffix == ".pyc":
            continue
        p_res = p.resolve()
        if p_res == receipt_resolved or p_res == default_receipt_resolved:
            continue
        rel = p.relative_to(TRACK2_V2_ROOT).as_posix()
        raw = p.read_bytes()
        draft_dir_all_texts[rel] = check_lf_only_utf8(raw, rel)

    # Full public export allowlist pre-receipt (18 files: 12 iip_wave_drafts/* + 6 PUBLIC_UPSTREAM_ARTIFACTS; + receipt = 19 total)
    full_public_scan_texts: dict[str, str] = dict(draft_dir_all_texts)
    for up_rel in PUBLIC_UPSTREAM_ARTIFACTS:
        up_abs = TRACK2_V2_ROOT / up_rel
        require(up_abs.is_file(), f"Missing public upstream artifact for Gates W2/W3 scan: {up_rel}")
        full_public_scan_texts[up_rel] = check_lf_only_utf8(up_abs.read_bytes(), up_rel)

    # Gate W2: Public Rule C3 scanner + zero private quarantined archive fingerprints across ALL 19 public files (18 pre-receipt + post-serialization receipt)!
    private_ws3_quarantined_digests = collect_local_quarantined_ws3_digests(TRACK2_V2_ROOT)
    w2_files_scanned: list[str] = sorted(full_public_scan_texts.keys())
    require(len(w2_files_scanned) == 18, f"Expected 18 pre-receipt public files (19 total with receipt), got {len(w2_files_scanned)}: {w2_files_scanned}")
    w2_hits: list[dict[str, Any]] = []
    for rel in w2_files_scanned:
        w2_hits.extend(scan_rule_c3_leaks(full_public_scan_texts[rel], rel))
    require(len(w2_hits) == 0, f"RULE_C3_LEAK_DETECTED: {w2_hits[:5]}")
    w2_priv_fp_hits = scan_quarantined_private_fingerprints(
        full_public_scan_texts,
        quarantined_digests=private_ws3_quarantined_digests,
    )
    require(len(w2_priv_fp_hits) == 0, f"QUARANTINED_PRIVATE_ARCHIVE_FINGERPRINT_LEAK_DETECTED: {w2_priv_fp_hits[:5]}")
    ws3_pub_schema_audit = audit_ws3_public_json_rule_c3_schema(ws3_pub_obj_w2)
    table2_excerpt_path = TRACK2_V2_ROOT / STAGING_US11788101_TABLE2_EXCERPT_REL
    t2_replay = evaluate_current_run_table2_replay(
        table2_excerpt_path,
        ws3_pub_obj_w2,
        is_installed_layout=False,
    )
    gate_w2: dict[str, Any] = {
        "passed": True,
        "modality_and_schema_regex_patterns_enforced": len(RULE_C3_PATTERNS),
        "zero_protected_derived_fingerprints_in_public_verifier": True,
        "zero_hardcoded_ag2_numbers_in_verifier": True,
        "zero_private_quarantined_archive_fingerprints_enforced": True,
        "quarantined_table_row_hash_ban_enforced": True,
        "private_quarantined_hashes_found": 0,
        "private_exact_value_prepub_audit_decoupled_to": "ws3_alphagenome2_safe_harbors/private_rule_c3_prepub_audit.py",
        "ws3_public_json_schema_audit": ws3_pub_schema_audit,
        "pinned_upstream_table2_replay_attestation": t2_replay["pinned_upstream_table2_replay_attestation"],
        "table3_35row_contrast_provenance": t2_replay["table3_35row_contrast_provenance"],
        "hg19_to_grch38_liftover_provenance": t2_replay["hg19_to_grch38_liftover_provenance"],
        "public_files_scanned_pre_receipt_count": len(w2_files_scanned),
        "total_public_files_scanned_including_receipt": len(w2_files_scanned) + 1,
        "public_files_scanned_pre_receipt": w2_files_scanned,
        "receipt_scanned_post_serialization": True,
        "leak_hits": 0,
    }

    # Gate W3: Public export LEAKS across ALL 19 public files, LF-only UTF-8, .pyc, AST hygiene
    pycache_items = [
        p.relative_to(TRACK2_V2_ROOT).as_posix()
        for p in sorted(TRACK2_V2_ROOT.rglob("*"))
        if p.name == "__pycache__" or p.suffix == ".pyc"
    ]
    require(len(pycache_items) == 0, f"PYCACHE_OR_PYC_DETECTED_IN_OPEN80: {pycache_items}")

    ast_hygiene = ast_audit_python_files(DRAFT_DIR)
    w3_files_scanned: list[str] = list(w2_files_scanned)
    w3_hits: list[dict[str, Any]] = []
    for rel in w3_files_scanned:
        w3_hits.extend(scan_export_leaks(full_public_scan_texts[rel], rel, extra_live_rules=live_export_rules))
    require(len(w3_hits) == 0, f"EXPORT_LEAK_OR_PMID_DETECTED: {w3_hits[:5]}")
    gate_w3: dict[str, Any] = {
        "passed": True,
        "portable_export_leak_patterns_enforced": len(EXPORT_LEAK_PATTERNS),
        "public_upstream_artifacts_scanned": list(PUBLIC_UPSTREAM_ARTIFACTS),
        "files_scanned_pre_receipt_count": len(w3_files_scanned),
        "total_public_files_scanned_including_receipt": len(w3_files_scanned) + 1,
        "files_scanned_pre_receipt": w3_files_scanned,
        "receipt_scanned_post_serialization": True,
        "lf_only_utf8_verified": True,
        "crlf_hits": 0,
        "export_leak_hits": 0,
        "hallucinated_pmid_hits": 0,
        "pycache_or_pyc_count_entire_open80": 0,
        "ast_hygiene": ast_hygiene,
    }

    # Load all 28 primary workstream artifacts & compute ground-truth hashes
    primary_hashes: dict[str, dict[str, str]] = {}
    parsed_json_artifacts: dict[str, Any] = {}
    ground_truth_registry: dict[str, list[str]] = {}

    def _reg(label: str, digest: str) -> None:
        require(len(digest) == 64 and all(c in "0123456789abcdef" for c in digest), f"Invalid digest for {label}")
        ground_truth_registry.setdefault(digest, []).append(label)

    for ws_tag, rel_path, is_json in PRIMARY_WORKSTREAM_ARTIFACTS:
        abs_p = TRACK2_V2_ROOT / rel_path
        require(abs_p.is_file(), f"Missing primary workstream artifact: {rel_path}")
        raw = abs_p.read_bytes()
        digest = sha256_bytes(raw)
        if rel_path in EXPECTED_PINNED_SHA256:
            require(
                digest == EXPECTED_PINNED_SHA256[rel_path],
                f"PINNED_SHA256_MISMATCH for {rel_path}: observed={digest} != expected={EXPECTED_PINNED_SHA256[rel_path]}",
            )
        primary_hashes[rel_path] = {"workstream": ws_tag, "sha256": digest}
        _reg(f"file:{rel_path}", digest)
        if is_json:
            parsed_json_artifacts[rel_path] = strict_json_loads(raw)

    require(len(primary_hashes) == 28, f"Expected 28 primary workstream artifacts, verified {len(primary_hashes)}")

    fetched_patents_r3 = parsed_json_artifacts["ws1_patent_claim_charts/fetched_patents_supplemental_r3.json"]
    ws1_constraints_doc = parsed_json_artifacts["ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json"]
    ws2_doc = parsed_json_artifacts["ws2_cellgemma_local/ws2_cellgemma_local_results.json"]
    ws3_public_doc = parsed_json_artifacts["iip_wave_drafts/ws3_public_section9p1_metadata.json"]
    ws4_t1 = parsed_json_artifacts["phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/ws4_tier1_results.json"]
    ws4_t3 = parsed_json_artifacts["phase2_modal_gpu_runs/ws4_tier3_consensus/ws4_tier3_results.json"]
    ws4_cat = parsed_json_artifacts["phase2_modal_gpu_runs/ws4_tier3_consensus/inputs/ws4_tier3_catalog.json"]
    ws5_t1_ledger = parsed_json_artifacts["phase2_modal_gpu_runs/ws5_open_biologics/gpu_cost_ledger.json"]
    ws5a_ledger = parsed_json_artifacts["phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/gpu_cost_ledger.json"]
    ws5a_res = parsed_json_artifacts["phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/ws5a_tier3_results.json"]
    ws5a_man = parsed_json_artifacts["phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/inputs/ws5a_tier3_manifest.json"]
    ws5b_ledger = parsed_json_artifacts["phase2_modal_gpu_runs/ws5b_tier3_fccap_nkcalm_donteat/gpu_cost_ledger.json"]
    shield_doc = parsed_json_artifacts["phase2_modal_gpu_runs/ws5c_tier4_shield_v3/ws5c_shield_results.json"]
    donteat_doc = parsed_json_artifacts["phase2_modal_gpu_runs/ws5c_tier4_donteat/ws5c_donteat_results.json"]
    fccap_doc = parsed_json_artifacts["phase2_modal_gpu_runs/ws5c_tier4_fccap/ws5c_fccap_results.json"]
    nkcalm_doc = parsed_json_artifacts["phase2_modal_gpu_runs/ws5c_tier4_nkcalm/ws5c_nkcalm_results.json"]
    ws6_doc = parsed_json_artifacts["ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json"]
    ws7_doc = parsed_json_artifacts["ws7_portfolio_verifier/ws7_open80_receipt.json"]

    # Gate W5: WS4 OpenFokI-Het-v1 primary + programmatic verbatim R3 33-mutation audit + 8 ZFPs + 8 full-length fusions
    gate_w5 = run_gate_w5(
        draft_texts["IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"],
        ws4_cat,
        ws4_t1,
        fetched_patents_r3,
    )
    for k, v in gate_w5["foki_verified"].items():
        _reg(f"ws4_foki:{k}", v["sha256"])
    for k, v in gate_w5["zfp_verified"].items():
        _reg(f"ws4_zfp:{k}", v["sha256"])
    for k, v in gate_w5["full_length_fusions_verified"].items():
        _reg(f"ws4_full_length_fusion:{k}", v["sha256"])

    # Gate W6: WS3 clean-room public metadata (12-key zero-private-hash, UCSC digests + 1-based vs 0-based API coords + OpenFokI-Het-v1 + 4-site diploid + 7+1 donors + Table 2 metadata clearance) & WS5A OpenSwitch-2 AA lock
    gate_w6 = run_gate_w6(
        draft_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        ws3_public_doc,
        ws5a_res,
        ws5a_man,
        dec155_156_text=draft_texts["DEC_155_156_ENTRIES.md"],
    )
    for lid, lrec in ws3_public_doc["safe_harbors"].items():
        _reg(f"ws3_locus_window:{lid}", str(lrec["window_sha256"]))
    for iname, irec in gate_w6["insulators_verified"].items():
        _reg(f"ws3_insulator:{iname}", irec["sha256"])
    left_plus_sha = ws3_public_doc["pd4_insulators"]["left_insulator"].get("sha256_canonical_plus")
    if isinstance(left_plus_sha, str):
        _reg("ws3_insulator_canonical_plus:PD_CTCF_L_HBB5HS5_80_DIV", left_plus_sha)
    for did, drec in gate_w6["donors_verified"].items():
        _reg(f"ws3_donor_payload:{did}", drec["payload_sha256"])
        _reg(f"ws3_donor_itr:{did}", drec["itr_to_itr_sha256"])
    for sk, srec in gate_w6["openswitch2_aa_lock"].items():
        _reg(f"ws5a_switch2_aa:{sk}", srec["aa_sha256"])

    # Gate W7: WS1, WS6 v1.7.7 & WS7 v2.13.0 two-tier Earned-Only parity, v1.13.0 cross-IIP consistency, zero blanket IP wording, & Website 43-key spec
    ws4_t3_report_path = TRACK2_V2_ROOT / "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md"
    ws4_t3_report_text = check_lf_only_utf8(
        ws4_t3_report_path.read_bytes(),
        "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md",
    )
    staged_blanket_ip_texts: dict[str, str] = {
        **draft_texts,
        "MORNING_EXECUTIVE_BRIEF.md": brief_text,
        "ws7_portfolio_verifier/verify_track2_v2_open80.py": full_public_scan_texts["ws7_portfolio_verifier/verify_track2_v2_open80.py"],
        "ws7_portfolio_verifier/ws7_open80_receipt.json": full_public_scan_texts["ws7_portfolio_verifier/ws7_open80_receipt.json"],
        "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md": full_public_scan_texts["ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md"],
    }
    gate_w7 = run_gate_w7(
        ws6_doc,
        ws7_doc,
        draft_texts["IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md"],
        draft_texts["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"],
        draft_texts["DEC_155_156_ENTRIES.md"],
        draft_texts["DEC_157_158_ENTRIES.md"],
        draft_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
        ws1_constraints_doc=ws1_constraints_doc,
        iip74_text=draft_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        iip75_text=draft_texts["IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"],
        ws7_report_text=full_public_scan_texts["ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md"],
        gy041_text=draft_texts["GRAVEYARD_ENTRY_GY041.json"],
        brief_text=brief_text,
        ws4_t3_report_text=ws4_t3_report_text,
        blanket_ip_audit_texts=staged_blanket_ip_texts,
        retired_odds_baseline_file="WEBSITE_TRACK2_V2_DELTA_SPEC.md",
    )
    _reg("ws7:portable_payload_sha256", gate_w7["ws7_portable_payload_sha256"])
    _reg("ws6:ws7_h4_c4u_impact_canonical_sha256", sha256_bytes(canonical_json_bytes(ws6_doc["ws7_h4_c4u_impact"])))

    # Register pinned private US 11,788,101 B2 Table 2 verbatim excerpt digests (audited in Gate W2 above when present)
    _reg(f"ws1_table2_excerpt_file:{STAGING_US11788101_TABLE2_EXCERPT_REL}", EXPECTED_US11788101_TABLE2_EXCERPT_SHA256)
    _reg("ws1_table2_excerpt:raw_html_sha256", EXPECTED_US11788101_RAW_HTML_SHA256)
    _reg("ws1_table2_excerpt:verbatim_table2_html_sha256", EXPECTED_US11788101_TABLE2_HTML_SHA256)
    _reg("ws1_table2_excerpt:verbatim_table2_text_sha256", EXPECTED_US11788101_TABLE2_TEXT_SHA256)

    # Gate W4: Complete embedded 64-hex SHA-256 verification across all 8 staged files + exact GY-041 provenance binding
    embedded_audit = audit_embedded_sha256s(draft_texts, ground_truth_registry)
    gy041 = strict_json_loads(draft_raw_bytes["GRAVEYARD_ENTRY_GY041.json"])
    gy041_prov = gy041.get("artifact_provenance_sha256", {})
    expected_gy041_bindings = {
        "verify_track2_v2_open80_py": primary_hashes["ws7_portfolio_verifier/verify_track2_v2_open80.py"]["sha256"],
        "ws7_open80_receipt_portable_payload_sha256": gate_w7["ws7_portable_payload_sha256"],
        "ws7_open80_receipt_file_sha256": primary_hashes["ws7_portfolio_verifier/ws7_open80_receipt.json"]["sha256"],
        "ws7_portfolio_verifier_report_md": primary_hashes["ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md"]["sha256"],
        "run_ws6_4a_openv3_redesign_py": primary_hashes["ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py"]["sha256"],
        "ws6_4a_openv3_results_json": primary_hashes["ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json"]["sha256"],
        "track2_v2_claim_chart_constraints_json": primary_hashes["ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json"]["sha256"],
        "ws3_public_section9p1_metadata_json": primary_hashes["iip_wave_drafts/ws3_public_section9p1_metadata.json"]["sha256"],
        "ws4_tier3_consensus_report_md": primary_hashes["phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md"]["sha256"],
        "ws5c_shield_results_json": primary_hashes["phase2_modal_gpu_runs/ws5c_tier4_shield_v3/ws5c_shield_results.json"]["sha256"],
        "ws5c_donteat_results_json": primary_hashes["phase2_modal_gpu_runs/ws5c_tier4_donteat/ws5c_donteat_results.json"]["sha256"],
        "ws5c_fccap_results_json": primary_hashes["phase2_modal_gpu_runs/ws5c_tier4_fccap/ws5c_fccap_results.json"]["sha256"],
        "ws5c_nkcalm_results_json": primary_hashes["phase2_modal_gpu_runs/ws5c_tier4_nkcalm/ws5c_nkcalm_results.json"]["sha256"],
        "ws2_cellgemma_local_results_json": primary_hashes["ws2_cellgemma_local/ws2_cellgemma_local_results.json"]["sha256"],
    }
    for bk, exp_h in expected_gy041_bindings.items():
        require(gy041_prov.get(bk) == exp_h, f"GY-041 artifact_provenance_sha256 mismatch for {bk}")
    require(
        "ws3_pd4_final_lock_results_json" not in gy041_prov,
        "GY-041 artifact_provenance_sha256 must not reference quarantined private ws3_pd4_final_lock_results_json",
    )
    gy041_subrule_artifacts_checked = 0
    for sr in gy041["sub_rules"]:
        ev_map = sr.get("evidence_artifacts")
        require(
            isinstance(ev_map, dict) and len(ev_map) >= 1,
            f"GY-041 sub_rule {sr['sub_rule_id']} must provide non-empty evidence_artifacts dict",
        )
        for art_path, art_sha in ev_map.items():
            require(
                "ws3_pd4_final_lock_results.json" not in art_path,
                f"GY-041 sub_rule {sr['sub_rule_id']} must not cite quarantined private ws3 JSON",
            )
            require(art_path in primary_hashes, f"GY-041 sub_rule {sr['sub_rule_id']} unknown artifact {art_path!r}")
            require(
                art_sha == primary_hashes[art_path]["sha256"],
                f"GY-041 sub_rule {sr['sub_rule_id']} SHA-256 mismatch for {art_path}",
            )
            gy041_subrule_artifacts_checked += 1

    iip_provenance_row_checks: tuple[tuple[str, str, str], ...] = (
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws1_patent_claim_charts/fetched_patents_raw.json", "ws1_patent_claim_charts/fetched_patents_raw.json"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws1_patent_claim_charts/fetched_patents_delta_r2.json", "ws1_patent_claim_charts/fetched_patents_delta_r2.json"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json", "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py", "ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json", "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws7_portfolio_verifier/verify_track2_v2_open80.py", "ws7_portfolio_verifier/verify_track2_v2_open80.py"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws7_portfolio_verifier/ws7_open80_receipt.json", "ws7_portfolio_verifier/ws7_open80_receipt.json"),
        ("IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md", "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md"),
        ("IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", "iip_wave_drafts/ws3_public_section9p1_metadata.json", "iip_wave_drafts/ws3_public_section9p1_metadata.json"),
        ("IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json"),
        ("IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", "phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/ws5a_tier3_results.json", "phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/ws5a_tier3_results.json"),
        ("IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", "ws7_portfolio_verifier/ws7_open80_receipt.json", "ws7_portfolio_verifier/ws7_open80_receipt.json"),
        ("IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json"),
        ("IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json", "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json"),
        ("IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/ws4_tier1_results.json", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/ws4_tier1_results.json"),
        ("IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/WS4_TIER1_STRUCTURAL_REPORT.md", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/WS4_TIER1_STRUCTURAL_REPORT.md"),
        ("IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "phase2_modal_gpu_runs/ws4_tier3_consensus/ws4_tier3_results.json", "phase2_modal_gpu_runs/ws4_tier3_consensus/ws4_tier3_results.json"),
        ("IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md", "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json", "ws1_patent_claim_charts/track2_v2_claim_chart_constraints.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json", "ws1_patent_claim_charts/fetched_patents_supplemental_r3.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws2_cellgemma_local/ws2_cellgemma_local_results.json", "ws2_cellgemma_local/ws2_cellgemma_local_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "iip_wave_drafts/ws3_public_section9p1_metadata.json", "iip_wave_drafts/ws3_public_section9p1_metadata.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/WS4_TIER1_STRUCTURAL_REPORT.md", "phase2_modal_gpu_runs/ws4_crispr_free_zfp_foki/WS4_TIER1_STRUCTURAL_REPORT.md"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws4_tier3_consensus/ws4_tier3_results.json", "phase2_modal_gpu_runs/ws4_tier3_consensus/ws4_tier3_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md", "phase2_modal_gpu_runs/ws4_tier3_consensus/WS4_TIER3_CONSENSUS_REPORT.md"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/ws5a_tier3_results.json", "phase2_modal_gpu_runs/ws5a_tier3_shield_switch2/ws5a_tier3_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws5c_tier4_shield_v3/ws5c_shield_results.json", "phase2_modal_gpu_runs/ws5c_tier4_shield_v3/ws5c_shield_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws5c_tier4_donteat/ws5c_donteat_results.json", "phase2_modal_gpu_runs/ws5c_tier4_donteat/ws5c_donteat_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws5c_tier4_fccap/ws5c_fccap_results.json", "phase2_modal_gpu_runs/ws5c_tier4_fccap/ws5c_fccap_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "phase2_modal_gpu_runs/ws5c_tier4_nkcalm/ws5c_nkcalm_results.json", "phase2_modal_gpu_runs/ws5c_tier4_nkcalm/ws5c_nkcalm_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py", "ws6_3d_fvm_h4_biophysics/run_ws6_4a_openv3_redesign.py"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json", "ws6_3d_fvm_h4_biophysics/ws6_4a_openv3_results.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws7_portfolio_verifier/verify_track2_v2_open80.py", "ws7_portfolio_verifier/verify_track2_v2_open80.py"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws7_portfolio_verifier/ws7_open80_receipt.json", "ws7_portfolio_verifier/ws7_open80_receipt.json"),
        ("IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md", "ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md"),
    )
    for fname, row_key, art_key in iip_provenance_row_checks:
        _verify_markdown_table_row_binding(
            draft_texts[fname],
            f"`{row_key}`",
            (f"`{primary_hashes[art_key]['sha256']}`",),
            f"{fname} provenance table",
        )
    _verify_markdown_table_row_binding(
        draft_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        f"`{STAGING_US11788101_TABLE2_EXCERPT_REL}`",
        (f"`{EXPECTED_US11788101_TABLE2_EXCERPT_SHA256}`",),
        "IIP-0074 US 11,788,101 B2 Table 2 verbatim excerpt row",
    )
    _verify_markdown_table_row_binding(
        draft_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        f"`{OPTIONAL_PRIVATE_WS3_JSON_REL}`",
        ("`QUARANTINED_PRIVATE_RND_PER_RULE_C3`",),
        "IIP-0074 quarantined private archive row (zero hash)",
    )

    gate_w4: dict[str, Any] = {
        "passed": True,
        "pinned_digests_verified_count": len(EXPECTED_PINNED_SHA256),
        "primary_workstream_artifacts_verified_count": len(primary_hashes),
        "primary_workstream_artifacts": primary_hashes,
        "private_ws3_archive_required": False,
        "ground_truth_digest_registry_size": len(ground_truth_registry),
        "embedded_sha256_audit": embedded_audit,
        "gy041_exact_provenance_bindings_verified": len(expected_gy041_bindings),
        "gy041_subrule_evidence_artifacts_verified": gy041_subrule_artifacts_checked,
        "iip_provenance_table_row_bindings_verified": len(iip_provenance_row_checks),
    }

    # Gate W8: Option-C negative data & honest reconstructed billing inequality audit across all 5 docs
    billing_docs_map = {
        "IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md": draft_texts["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"],
        "DEC_157_158_ENTRIES.md": draft_texts["DEC_157_158_ENTRIES.md"],
        "GRAVEYARD_ENTRY_GY041.json": draft_texts["GRAVEYARD_ENTRY_GY041.json"],
        "WEBSITE_TRACK2_V2_DELTA_SPEC.md": draft_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
        "MORNING_EXECUTIVE_BRIEF.md": brief_text,
    }
    gate_w8 = run_gate_w8(
        ws2_doc,
        ws4_t1,
        ws4_t3,
        ws5_t1_ledger,
        ws5a_ledger,
        ws5a_res,
        ws5b_ledger,
        shield_doc,
        donteat_doc,
        fccap_doc,
        nkcalm_doc,
        billing_docs_map,
    )

    # Gate W9: Deterministic fixture-pinned website spec audit + CLI/--verify-public-bundle & RENDER_EXEMPT_DOCS check (ZERO live Astro reads in portable mode)
    gate_w9, w9_cur_clause, w9_upd_clause = run_gate_w9(
        draft_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
        ws6_doc,
        ws7_doc,
        dec157_158_text=draft_texts["DEC_157_158_ENTRIES.md"],
        brief_text=brief_text,
        release_manifest_script_path=openislet_root / "scripts" / "generate_release_manifest.py",
    )
    live_website_status = "skipped_portable_default"
    if check_live_website:
        require(website_root is not None, "--check-live-website requires a valid website checkout")
        live_website_status = check_live_website_astro_optional(
            website_root if website_root is not None else Path("."),
            w9_cur_clause,
            w9_upd_clause,
            w7_doc=ws7_doc,
        )

    # Gate W10: 27 in-memory fail-closed self-tests (zero disk writes)
    gate_w10 = run_gate_w10_self_tests(
        foki_wt_seq=ws4_cat["foki_seqs"]["WT"]["seq_WT"],
        foki_v1_l_seq=ws4_cat["foki_seqs"]["Het_v1"]["seq_L"],
        foki_v1_r_seq=ws4_cat["foki_seqs"]["Het_v1"]["seq_R"],
        foki_v2_r_seq=ws4_cat["foki_seqs"]["Het_v2"]["seq_R"],
        w7_doc=ws7_doc,
        ws6_doc=ws6_doc,
        ws3_public_doc=ws3_public_doc,
        website_spec_text=draft_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
        pubmed_records=pubmed_records,
        ground_truth_hashes=ground_truth_registry,
        iip73_text=draft_texts["IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md"],
        iip74_text=draft_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        iip75_text=draft_texts["IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"],
        iip76_text=draft_texts["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"],
        dec155_156_text=draft_texts["DEC_155_156_ENTRIES.md"],
        dec157_158_text=draft_texts["DEC_157_158_ENTRIES.md"],
        ws7_report_text=full_public_scan_texts["ws7_portfolio_verifier/WS7_PORTFOLIO_VERIFIER_REPORT.md"],
        gy041_text=draft_texts["GRAVEYARD_ENTRY_GY041.json"],
        brief_text=brief_text,
        ws4_t3_report_text=ws4_t3_report_text,
        ws1_constraints_doc=ws1_constraints_doc,
    )

    # Assemble strictly portable deterministic receipt body (100% reproducible in sandboxed read-only mode!)
    receipt_body: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "verifier_version": VERIFIER_VERSION,
        "mode": mode,
        "audit_date_utc": AUDIT_DATE_UTC,
        "release_authorizing": False,
        "openislet_and_website_strictly_read_only": True,
        "staged_wave_files_sha256": staged_file_hashes,
        "verifier_script_sha256": {
            "repo_relative_path": verifier_rel,
            "sha256": sha256_bytes(verifier_raw),
        },
        "gates": {
            "W1_governance_decollision_gy041_and_pubmed_cache": gate_w1,
            "W2_public_rule_c3_hygiene_and_ws3_schema": gate_w2,
            "W3_public_export_leaks_lf_and_ast_hygiene": gate_w3,
            "W4_cross_workstream_and_embedded_sha256_audit": gate_w4,
            "W5_ws4_openfoki_het_v1_primary_393_900_and_fusions": gate_w5,
            "W6_ws3_diploid_ucsc_public_and_ws5a_openswitch2": gate_w6,
            "W7_ws6_v1p7_8_and_ws7_v2p14_two_tier_earned_parity": gate_w7,
            "W8_option_c_negative_data_and_reconstructed_billing": gate_w8,
            "W9_website_fixture_pinned_plain_english_audit": gate_w9,
            "W10_fail_closed_self_tests": gate_w10,
        },
        "all_10_gates_passed": True,
    }

    portable_sha = sha256_bytes(canonical_json_bytes(receipt_body))
    final_receipt = dict(receipt_body)
    final_receipt["portable_payload_sha256"] = portable_sha
    final_bytes = render_canonical_receipt_bytes(final_receipt)
    final_text = check_lf_only_utf8(final_bytes, "iip_wave_drafts/receipt_iip0073_0076_wave.json")

    # Post-serialization fail-closed Rule C3 + Zero Private Quarantined Fingerprint + Export LEAKS + integrity check on receipt itself!
    receipt_c3_hits = scan_rule_c3_leaks(final_text, "iip_wave_drafts/receipt_iip0073_0076_wave.json")
    require(len(receipt_c3_hits) == 0, f"RECEIPT_RULE_C3_LEAK_DETECTED: {receipt_c3_hits[:5]}")
    receipt_priv_fp_hits = scan_quarantined_private_fingerprints(
        {"iip_wave_drafts/receipt_iip0073_0076_wave.json": final_text},
        quarantined_digests=private_ws3_quarantined_digests,
    )
    require(len(receipt_priv_fp_hits) == 0, f"RECEIPT_QUARANTINED_PRIVATE_FINGERPRINT_LEAK_DETECTED: {receipt_priv_fp_hits[:5]}")
    receipt_leak_hits = scan_export_leaks(
        final_text,
        "iip_wave_drafts/receipt_iip0073_0076_wave.json",
        extra_live_rules=live_export_rules,
    )
    require(len(receipt_leak_hits) == 0, f"RECEIPT_EXPORT_LEAK_DETECTED: {receipt_leak_hits[:5]}")
    verify_receipt_payload_integrity(strict_json_loads(final_bytes), final_receipt, raw_disk_bytes=final_bytes)

    tampered_final = copy.deepcopy(final_receipt)
    tampered_final["all_10_gates_passed"] = False
    tamper_rejected = False
    try:
        verify_receipt_payload_integrity(tampered_final, final_receipt)
    except RuntimeError:
        tamper_rejected = True
    require(tamper_rejected, "Live final receipt tamper test failed to reject mutation")

    if check_mode:
        require(out_receipt.is_file(), f"Receipt missing on disk for --check: {out_receipt.name}")
        disk_bytes = out_receipt.read_bytes()
        disk_text = check_lf_only_utf8(disk_bytes, out_receipt.name)
        require(len(scan_rule_c3_leaks(disk_text, out_receipt.name)) == 0, "On-disk receipt failed Rule C3 scan")
        require(
            len(
                scan_quarantined_private_fingerprints(
                    {out_receipt.name: disk_text},
                    quarantined_digests=private_ws3_quarantined_digests,
                )
            )
            == 0,
            "On-disk receipt failed zero-quarantined-private-fingerprint scan",
        )
        require(
            len(scan_export_leaks(disk_text, out_receipt.name, extra_live_rules=live_export_rules)) == 0,
            "On-disk receipt failed export LEAKS scan",
        )
        disk_obj = strict_json_loads(disk_bytes)
        verify_receipt_payload_integrity(disk_obj, final_receipt, raw_disk_bytes=disk_bytes)
        file_sha = sha256_bytes(disk_bytes)
    else:
        out_receipt.write_bytes(final_bytes)
        file_sha = sha256_bytes(final_bytes)

    # Non-circular semantic row-by-row table & factual integrity audit on MORNING_EXECUTIVE_BRIEF.md
    verify_morning_executive_brief(
        brief_text,
        ws7_doc,
        check_receipt_hashes=(
            (portable_sha, file_sha)
            if (check_mode and mode == "staged" and out_receipt.resolve() == DEFAULT_RECEIPT_OUT.resolve())
            else None
        ),
    )

    runtime_diagnostics: dict[str, Any] = {
        "current_run_table2_rows_directly_replayed": int(t2_replay["current_run_table2_rows_directly_replayed"]),
        "current_run_table2_replay_mode": str(t2_replay["current_run_table2_replay_mode"]),
        "optional_staging_us11788101_table2_excerpt": str(t2_replay["optional_staging_us11788101_table2_excerpt"]),
        "optional_private_ws3": (
            f"zero_hits_across_19_public_files_vs_{len(private_ws3_quarantined_digests)}_local_quarantined_files"
            if private_ws3_quarantined_digests
            else "absent_public_clone_ok"
        ),
        "live_export_public_mjs_rules": f"loaded_{len(live_export_rules)}_rules_passed" if live_export_rules else "absent_portable_builtin_only",
        "optional_live_website_check": live_website_status,
    }
    return final_receipt, file_sha, runtime_diagnostics


def execute_installed_public_verification(
    *,
    openislet_root: Path,
    website_root: Path | None,
    receipt_path: Path,
    check_live_website: bool = False,
) -> tuple[dict[str, Any], str, dict[str, Any]]:
    """
    Self-contained public-installed verification mode (`--mode installed --check`).
    Verifies all 15 deployed public tracked artifacts directly inside an installed
    `OpenIslet` repository (`docs/`, `scripts/`, `data/extracted/`, `data/graveyard/`)
    with ZERO private R&D files required and ZERO disk writes.
    """
    require(openislet_root.is_dir(), f"OpenIslet root directory not found: {openislet_root.name}")
    docs_dir = openislet_root / "docs"
    scripts_dir = openislet_root / "scripts"
    extracted_dir = openislet_root / "data" / "extracted"
    require(docs_dir.is_dir(), "Installed OpenIslet repo missing docs/")
    require(scripts_dir.is_dir(), "Installed OpenIslet repo missing scripts/")
    require(extracted_dir.is_dir(), "Installed OpenIslet repo missing data/extracted/")

    # 1. Verify all 15/15 deployed public tracked files exist and are LF-only UTF-8
    deployed_raw_bytes: dict[str, bytes] = {}
    deployed_texts: dict[str, str] = {}
    deployed_sha256: dict[str, str] = {}
    for rel_path in EXPECTED_MANIFEST_15_TRACKED_ARTIFACTS:
        abs_p = (
            receipt_path
            if rel_path == "data/extracted/receipt_iip0073_0076_wave.json"
            else openislet_root / rel_path
        )
        require(abs_p.is_file(), f"INSTALLED_MISSING_PUBLIC_TRACKED_ARTIFACT:{rel_path}")
        raw = abs_p.read_bytes()
        txt = check_lf_only_utf8(raw, rel_path)
        deployed_raw_bytes[rel_path] = raw
        deployed_texts[rel_path] = txt
        deployed_sha256[rel_path] = sha256_bytes(raw)

    require(len(deployed_sha256) == 15, f"Expected 15 deployed public tracked artifacts, got {len(deployed_sha256)}")

    # Verify zero .pyc/__pycache__ under deployed directories (docs, scripts, data/extracted)
    pycache_items: list[str] = []
    for sub in (docs_dir, scripts_dir, extracted_dir):
        for p in sorted(sub.rglob("*")):
            if p.name == "__pycache__" or p.suffix == ".pyc":
                pycache_items.append(p.relative_to(openislet_root).as_posix())
    require(len(pycache_items) == 0, f"PYCACHE_OR_PYC_DETECTED_IN_INSTALLED_REPO:{pycache_items}")

    # Load deployed wave docs & public JSONs
    wave_doc_texts: dict[str, str] = {
        fname: deployed_texts[f"docs/{fname}"] for fname in PUBLIC_INSTALLED_WAVE_DOC_FILES
    }
    wave_doc_raw: dict[str, bytes] = {
        fname: deployed_raw_bytes[f"docs/{fname}"] for fname in PUBLIC_INSTALLED_WAVE_DOC_FILES
    }
    ws3_pub_raw = deployed_raw_bytes["data/extracted/ws3_public_section9p1_metadata.json"]
    ws3_pub_text = deployed_texts["data/extracted/ws3_public_section9p1_metadata.json"]
    ws3_public_doc = strict_json_loads(ws3_pub_raw)
    ws6_doc = strict_json_loads(deployed_raw_bytes["data/extracted/ws6_4a_openv3_results.json"])
    ws7_doc = strict_json_loads(deployed_raw_bytes["data/extracted/ws7_open80_receipt.json"])
    pubmed_cache_raw = deployed_raw_bytes["data/extracted/pubmed_14_verified_esummary.json"]

    # Gate W1: Installed governance uniqueness, GY-041 from idea_graveyard_v0.5.json, & 14/14 PubMed cache
    gate_w1, pubmed_records = run_gate_w1(
        openislet_root,
        wave_doc_texts,
        wave_doc_raw,
        ws3_pub_text,
        pubmed_cache_raw,
        mode="installed",
    )

    # Gate W2: Public Rule C3 + zero private quarantined archive fingerprint scan across ALL 15/15 deployed public tracked files + WS3 public JSON 12-key schema
    w2_hits: list[dict[str, Any]] = []
    for rel_path in EXPECTED_MANIFEST_15_TRACKED_ARTIFACTS:
        w2_hits.extend(scan_rule_c3_leaks(deployed_texts[rel_path], rel_path))
    require(len(w2_hits) == 0, f"INSTALLED_RULE_C3_LEAK_DETECTED:{w2_hits[:5]}")
    w2_priv_fp_hits = scan_quarantined_private_fingerprints(deployed_texts)
    require(len(w2_priv_fp_hits) == 0, f"INSTALLED_QUARANTINED_PRIVATE_FINGERPRINT_LEAK_DETECTED:{w2_priv_fp_hits[:5]}")
    ws3_pub_schema_audit = audit_ws3_public_json_rule_c3_schema(ws3_public_doc)
    t2_replay = evaluate_current_run_table2_replay(
        None,
        ws3_public_doc,
        is_installed_layout=True,
    )
    require(
        int(t2_replay["current_run_table2_rows_directly_replayed"]) == 0
        and t2_replay["current_run_table2_replay_mode"] == TABLE2_REPLAY_MODE_SOURCE_FREE,
        "INSTALLED_LAYOUT_MUST_REPORT_ZERO_DIRECT_TABLE2_ROWS_REPLAYED",
    )
    gate_w2: dict[str, Any] = {
        "passed": True,
        "modality_and_schema_regex_patterns_enforced": len(RULE_C3_PATTERNS),
        "zero_protected_derived_fingerprints_in_public_verifier": True,
        "zero_hardcoded_ag2_numbers_in_verifier": True,
        "zero_private_quarantined_archive_fingerprints_enforced": True,
        "quarantined_table_row_hash_ban_enforced": True,
        "private_quarantined_hashes_found": 0,
        "ws3_public_json_schema_audit": ws3_pub_schema_audit,
        "pinned_upstream_table2_replay_attestation": t2_replay["pinned_upstream_table2_replay_attestation"],
        "table3_35row_contrast_provenance": t2_replay["table3_35row_contrast_provenance"],
        "hg19_to_grch38_liftover_provenance": t2_replay["hg19_to_grch38_liftover_provenance"],
        "deployed_public_files_scanned_count": len(EXPECTED_MANIFEST_15_TRACKED_ARTIFACTS),
        "leak_hits": 0,
    }

    # Gate W3: Public export LEAKS across ALL 15/15 deployed files & AST hygiene scoped strictly to our 2 deployed scripts
    live_export_rules = load_live_export_public_leaks(website_root)
    w3_hits: list[dict[str, Any]] = []
    for rel_path in EXPECTED_MANIFEST_15_TRACKED_ARTIFACTS:
        w3_hits.extend(scan_export_leaks(deployed_texts[rel_path], rel_path, extra_live_rules=live_export_rules))
    require(len(w3_hits) == 0, f"INSTALLED_EXPORT_LEAK_OR_PMID_DETECTED:{w3_hits[:5]}")
    deployed_two_scripts = (
        openislet_root / "scripts" / "verify_iip0073_0076_wave.py",
        openislet_root / "scripts" / "verify_track2_v2_open80.py",
    )
    ast_hygiene = ast_audit_python_file_list(deployed_two_scripts, openislet_root)
    gate_w3: dict[str, Any] = {
        "passed": True,
        "portable_export_leak_patterns_enforced": len(EXPORT_LEAK_PATTERNS),
        "deployed_public_files_scanned_count": len(EXPECTED_MANIFEST_15_TRACKED_ARTIFACTS),
        "lf_only_utf8_verified": True,
        "crlf_hits": 0,
        "export_leak_hits": 0,
        "hallucinated_pmid_hits": 0,
        "pycache_or_pyc_count": 0,
        "ast_hygiene": ast_hygiene,
    }

    # Gate W5_public: Self-contained FokI / ZFP / 8 full-length fusion verification from deployed IIP-0075
    gate_w5 = run_gate_w5(
        wave_doc_texts["IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"],
        ws4_catalog=None,
        ws4_tier1=None,
        fetched_patents_r3=None,
    )

    # Gate W6: Clean-room 12-key ws3_public_section9p1_metadata.json + deployed IIP-0074 + DEC-156 + translated OpenSwitch-2 AA lock
    gate_w6 = run_gate_w6(
        wave_doc_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        ws3_public_doc,
        ws5a_results=None,
        ws5a_manifest=None,
        dec155_156_text=wave_doc_texts["DEC_155_156_ENTRIES.md"],
    )

    # Read spliced GY-041 from idea_graveyard_v0.5.json for blanket-IP, embedded hash, & billing inequality audits
    gy_doc_inst = strict_json_loads((openislet_root / "data" / "graveyard" / "idea_graveyard_v0.5.json").read_bytes())
    gy041_inst_row = next(
        g for g in gy_doc_inst["off_grid_molecular_dead_end_guardrails"]["guardrails"]
        if g.get("graveyard_card_id") == "GY-041"
    )
    gy041_inst_json_str = json.dumps(gy041_inst_row, sort_keys=True, ensure_ascii=True, allow_nan=False)

    # Gate W7: WS6 v1.7.7 + WS7 v2.13.0 + v1.13.0 cross-IIP consistency + zero blanket IP wording + 43/43 website spec parity
    installed_blanket_ip_texts: dict[str, str] = {
        **wave_doc_texts,
        "GY-041_in_idea_graveyard_v0.5.json": gy041_inst_json_str,
        "scripts/verify_track2_v2_open80.py": deployed_texts["scripts/verify_track2_v2_open80.py"],
        "data/extracted/ws7_open80_receipt.json": deployed_texts["data/extracted/ws7_open80_receipt.json"],
        "docs/WS7_PORTFOLIO_VERIFIER_REPORT.md": deployed_texts["docs/WS7_PORTFOLIO_VERIFIER_REPORT.md"],
    }
    gate_w7 = run_gate_w7(
        ws6_doc,
        ws7_doc,
        wave_doc_texts["IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md"],
        wave_doc_texts["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"],
        wave_doc_texts["DEC_155_156_ENTRIES.md"],
        wave_doc_texts["DEC_157_158_ENTRIES.md"],
        wave_doc_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
        iip74_text=wave_doc_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        iip75_text=wave_doc_texts["IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"],
        ws7_report_text=deployed_texts["docs/WS7_PORTFOLIO_VERIFIER_REPORT.md"],
        gy041_text=gy041_inst_json_str,
        blanket_ip_audit_texts=installed_blanket_ip_texts,
        retired_odds_baseline_file="WEBSITE_TRACK2_V2_DELTA_SPEC.md",
    )

    # Gate W4_public: Verify deployed receipt_iip0073_0076_wave.json self-integrity & all 15/15 public artifact SHA-256s
    receipt_raw = deployed_raw_bytes["data/extracted/receipt_iip0073_0076_wave.json"]
    deployed_receipt = strict_json_loads(receipt_raw)
    require(isinstance(deployed_receipt, dict), "Deployed receipt_iip0073_0076_wave.json must be a JSON object")
    require(
        deployed_receipt.get("schema_version") == SCHEMA_VERSION
        and deployed_receipt.get("verifier_version") == VERIFIER_VERSION
        and deployed_receipt.get("all_10_gates_passed") is True,
        "Deployed receipt schema_version / verifier_version / all_10_gates_passed mismatch",
    )
    rec_claimed_portable = deployed_receipt.get("portable_payload_sha256")
    rec_body = {k: v for k, v in deployed_receipt.items() if k != "portable_payload_sha256"}
    rec_recomputed_portable = sha256_bytes(canonical_json_bytes(rec_body))
    require(
        rec_claimed_portable == rec_recomputed_portable,
        f"DEPLOYED_RECEIPT_PORTABLE_SHA256_TAMPER: claimed={rec_claimed_portable} != recomputed={rec_recomputed_portable}",
    )
    require(
        receipt_raw == render_canonical_receipt_bytes(deployed_receipt),
        "DEPLOYED_RECEIPT_BYTE_DRIFT_DETECTED",
    )
    receipt_file_sha = deployed_sha256["data/extracted/receipt_iip0073_0076_wave.json"]

    # The original amendment stays in the authenticated parent, verbatim.
    # Do not treat an old receipt as evidence for a newer publication.
    revision = rec_body.pop("installed_revision", None)
    deployed_verifier = deployed_sha256["scripts/verify_iip0073_0076_wave.py"]
    require(deployed_verifier == sha256_bytes(Path(__file__).read_bytes()),
            "INSTALLED_VERIFIER_RUNTIME_MISMATCH")
    expected_revision = {
        "version": INSTALLED_PUBLICATION_REVISION,
        "parent_receipt_sha256": DEC167_RECEIPT_SHA256,
        "installed_verifier_sha256": deployed_verifier,
        "installed_documents": PUBLICATION_DOC_PINS,
        "release_authorizing": False,
    }
    require(canonical_json_bytes(revision) == canonical_json_bytes(expected_revision),
            "INSTALLED_REVISION_PIN_MISMATCH")
    parent = dict(rec_body, portable_payload_sha256=sha256_bytes(canonical_json_bytes(rec_body)))
    require(sha256_bytes(render_canonical_receipt_bytes(parent)) == DEC167_RECEIPT_SHA256,
            "DEC167_PARENT_RECEIPT_CHANGED")
    amendment = rec_body.pop("installed_amendment", None)
    require(isinstance(amendment, dict) and amendment["decision"] == "DEC-167"
            and amendment["installed_documents"] == DEC167_INSTALLED_PINS
            and amendment["installed_upstream_artifacts"] == DEC167_INSTALLED_UPSTREAM_PINS,
            "INSTALLED_AMENDMENT_PIN_MISMATCH")
    effective_document_pins = {**DEC167_INSTALLED_PINS, **PUBLICATION_DOC_PINS}
    require(sha256_bytes(canonical_json_bytes(rec_body)) == ARCHIVED_PORTABLE_SHA256,
            "ARCHIVED_STAGE_RECEIPT_CHANGED")
    staged_hashes_in_rec = deployed_receipt["staged_wave_files_sha256"]
    for fname in PUBLIC_INSTALLED_WAVE_DOC_FILES:
        inst_rel = f"docs/{fname}"
        stg_rel = f"iip_wave_drafts/{fname}"
        staged = EXPECTED_STAGED_WAVE_SHA256[stg_rel]
        require(staged == staged_hashes_in_rec[stg_rel] and
                deployed_sha256[inst_rel] == effective_document_pins.get(inst_rel, staged),
                f"INSTALLED_DOC_SHA256_MISMATCH_VS_RECEIPT_OR_PIN:{inst_rel}")
    rec_primary = deployed_receipt["gates"]["W4_cross_workstream_and_embedded_sha256_audit"]["primary_workstream_artifacts"]
    for inst_rel, stg_rel in INSTALLED_TO_STAGING_PIN_MAP.items():
        staged_up = EXPECTED_PINNED_SHA256[stg_rel]
        require(
            staged_up == rec_primary[stg_rel]["sha256"]
            and deployed_sha256[inst_rel] == DEC167_INSTALLED_UPSTREAM_PINS.get(inst_rel, staged_up),
            f"INSTALLED_UPSTREAM_PINNED_SHA256_MISMATCH:{inst_rel}",
        )
    rec_w2 = deployed_receipt["gates"]["W2_public_rule_c3_hygiene_and_ws3_schema"]
    require(
        "table2_rows_directly_replayed" not in rec_w2
        and rec_w2.get("pinned_upstream_table2_replay_attestation") == t2_replay["pinned_upstream_table2_replay_attestation"],
        "INSTALLED_RECEIPT_TABLE2_ATTESTATION_SCHEMA_MISMATCH",
    )
    rec_w1 = deployed_receipt["gates"]["W1_governance_decollision_gy041_and_pubmed_cache"]
    require(
        gate_w1["gy041_canonical_sha256"] == rec_w1["gy041_canonical_sha256"],
        "INSTALLED_GY041_CANONICAL_SHA256_MISMATCH_VS_RECEIPT",
    )

    # Build ground-truth registry for embedded SHA-256 check across deployed public docs
    public_gt_registry: dict[str, list[str]] = {}

    def _reg_pub(label: str, digest: str) -> None:
        require(len(digest) == 64 and all(c in "0123456789abcdef" for c in digest), f"Invalid digest for {label}")
        public_gt_registry.setdefault(digest, []).append(label)

    for rel_p, dig in deployed_sha256.items():
        _reg_pub(f"deployed:{rel_p}", dig)
    for stg_p, meta in rec_primary.items():
        _reg_pub(f"receipt_verified_primary:{stg_p}", str(meta["sha256"]))
    _reg_pub(f"ws1_table2_excerpt_file:{STAGING_US11788101_TABLE2_EXCERPT_REL}", EXPECTED_US11788101_TABLE2_EXCERPT_SHA256)
    _reg_pub("ws1_table2_excerpt:raw_html_sha256", EXPECTED_US11788101_RAW_HTML_SHA256)
    _reg_pub("ws1_table2_excerpt:verbatim_table2_html_sha256", EXPECTED_US11788101_TABLE2_HTML_SHA256)
    _reg_pub("ws1_table2_excerpt:verbatim_table2_text_sha256", EXPECTED_US11788101_TABLE2_TEXT_SHA256)
    _reg_pub("ws7:portable_payload_sha256", gate_w7["ws7_portable_payload_sha256"])
    _reg_pub("ws6:ws7_h4_c4u_impact_canonical_sha256", sha256_bytes(canonical_json_bytes(ws6_doc["ws7_h4_c4u_impact"])))
    for k, v in gate_w5["foki_verified"].items():
        _reg_pub(f"ws4_foki:{k}", v["sha256"])
    for k, v in gate_w5["zfp_verified"].items():
        _reg_pub(f"ws4_zfp:{k}", v["sha256"])
    for k, v in gate_w5["full_length_fusions_verified"].items():
        _reg_pub(f"ws4_full_length_fusion:{k}", v["sha256"])
    for lid, lrec in ws3_public_doc["safe_harbors"].items():
        _reg_pub(f"ws3_locus_window:{lid}", str(lrec["window_sha256"]))
    for iname, irec in gate_w6["insulators_verified"].items():
        _reg_pub(f"ws3_insulator:{iname}", irec["sha256"])
    left_plus_sha = ws3_public_doc["pd4_insulators"]["left_insulator"].get("sha256_canonical_plus")
    if isinstance(left_plus_sha, str):
        _reg_pub("ws3_insulator_canonical_plus:PD_CTCF_L_HBB5HS5_80_DIV", left_plus_sha)
    for did, drec in gate_w6["donors_verified"].items():
        _reg_pub(f"ws3_donor_payload:{did}", drec["payload_sha256"])
        _reg_pub(f"ws3_donor_itr:{did}", drec["itr_to_itr_sha256"])
    for sk, srec in gate_w6["openswitch2_aa_lock"].items():
        _reg_pub(f"ws5a_switch2_aa:{sk}", srec["aa_sha256"])

    embedded_check_map = dict(wave_doc_texts)
    embedded_check_map["GY-041_in_idea_graveyard_v0.5.json"] = gy041_inst_json_str
    embedded_audit = audit_embedded_sha256s(embedded_check_map, public_gt_registry)

    gate_w4_public: dict[str, Any] = {
        "passed": True,
        "scope": "public_installed_15_tracked_artifacts",
        "deployed_tracked_artifacts_verified_count": len(deployed_sha256),
        "deployed_receipt_portable_payload_sha256": rec_recomputed_portable,
        "deployed_receipt_file_sha256": receipt_file_sha,
        "publication_revision": INSTALLED_PUBLICATION_REVISION,
        "parent_receipt_sha256": DEC167_RECEIPT_SHA256,
        "release_authorizing": False,
        "gy041_canonical_sha256_matched_receipt": True,
        "embedded_sha256_audit": embedded_audit,
    }

    # Gate W8_public: Billing inequality discipline across deployed public docs + spliced GY-041
    public_billing_audit = audit_billing_inequality_discipline(
        {
            "docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md": wave_doc_texts["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"],
            "docs/DEC_157_158_ENTRIES.md": wave_doc_texts["DEC_157_158_ENTRIES.md"],
            "docs/WEBSITE_TRACK2_V2_DELTA_SPEC.md": wave_doc_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
            "GY-041_in_idea_graveyard_v0.5.json": gy041_inst_json_str,
        }
    )
    gate_w8_public: dict[str, Any] = {
        "passed": True,
        "scope": "public_installed_billing_inequality_discipline",
        "inequality_discipline_audit": public_billing_audit,
    }

    # Gate W9: Semantic website spec + 15-target manifest + --verify-public-bundle CLI + RENDER_EXEMPT_DOCS + 5 distinct arms
    gate_w9, w9_cur_clause, w9_upd_clause = run_gate_w9(
        wave_doc_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
        ws6_doc,
        ws7_doc,
        dec157_158_text=wave_doc_texts["DEC_157_158_ENTRIES.md"],
        release_manifest_script_path=openislet_root / "scripts" / "generate_release_manifest.py",
        render_docs_script_path=openislet_root / "scripts" / "render_documentation.py",
        enforce_installed_render_exempt=True,
    )
    live_website_status = "skipped_portable_default"
    if check_live_website:
        require(website_root is not None, "--check-live-website requires a valid website checkout")
        live_website_status = _verify_installed_publication_site(
            website_root if website_root is not None else Path("."), openislet_root, ws7_doc,
        )

    # Gate W10: 27 in-memory fail-closed self-tests (zero disk writes; using parsed IIP-0075 FokI seqs)
    parsed_iip75_seqs = _parse_fenced_fasta_blocks(
        wave_doc_texts["IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"], "text"
    )
    gate_w10 = run_gate_w10_self_tests(
        foki_wt_seq=parsed_iip75_seqs["FokI_WT"]["sequence"],
        foki_v1_l_seq=parsed_iip75_seqs["OpenFokI-Het-v1_L"]["sequence"],
        foki_v1_r_seq=parsed_iip75_seqs["OpenFokI-Het-v1_R"]["sequence"],
        foki_v2_r_seq=parsed_iip75_seqs["OpenFokI-Het-v2_R"]["sequence"],
        w7_doc=ws7_doc,
        ws6_doc=ws6_doc,
        ws3_public_doc=ws3_public_doc,
        website_spec_text=wave_doc_texts["WEBSITE_TRACK2_V2_DELTA_SPEC.md"],
        pubmed_records=pubmed_records,
        ground_truth_hashes=public_gt_registry,
        iip73_text=wave_doc_texts["IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md"],
        iip74_text=wave_doc_texts["IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"],
        iip75_text=wave_doc_texts["IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"],
        iip76_text=wave_doc_texts["IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"],
        dec155_156_text=wave_doc_texts["DEC_155_156_ENTRIES.md"],
        dec157_158_text=wave_doc_texts["DEC_157_158_ENTRIES.md"],
        ws7_report_text=deployed_texts["docs/WS7_PORTFOLIO_VERIFIER_REPORT.md"],
        gy041_text=gy041_inst_json_str,
        brief_text=None,
        ws4_t3_report_text=None,
        ws1_constraints_doc=None,
    )

    runtime_diagnostics: dict[str, Any] = {
        "current_run_table2_rows_directly_replayed": int(t2_replay["current_run_table2_rows_directly_replayed"]),
        "current_run_table2_replay_mode": str(t2_replay["current_run_table2_replay_mode"]),
        "optional_staging_us11788101_table2_excerpt": str(t2_replay["optional_staging_us11788101_table2_excerpt"]),
        "installed_projection_mode": str(gate_w1.get("installed_projection_mode", "unknown")),
        "installed_public_targets_verified": "15/15 (0 private R&D files required)",
        "live_export_public_mjs_rules": f"loaded_{len(live_export_rules)}_rules_passed" if live_export_rules else "absent_portable_builtin_only",
        "optional_live_website_check": live_website_status,
    }
    installed_summary_receipt: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "verifier_version": VERIFIER_VERSION,
        "mode": "installed",
        "audit_date_utc": AUDIT_DATE_UTC,
        "portable_payload_sha256": rec_recomputed_portable,
        "runtime_execution_metadata": dict(runtime_diagnostics),
        "gates": {
            "W1_governance_decollision_gy041_and_pubmed_cache": gate_w1,
            "W2_public_rule_c3_hygiene_and_ws3_schema": gate_w2,
            "W3_public_export_leaks_lf_and_ast_hygiene": gate_w3,
            "W4_cross_workstream_and_embedded_sha256_audit": gate_w4_public,
            "W5_ws4_openfoki_het_v1_primary_393_900_and_fusions": gate_w5,
            "W6_ws3_diploid_ucsc_public_and_ws5a_openswitch2": gate_w6,
            "W7_ws6_v1p7_8_and_ws7_v2p14_two_tier_earned_parity": gate_w7,
            "W8_option_c_negative_data_and_reconstructed_billing": gate_w8_public,
            "W9_website_fixture_pinned_plain_english_audit": gate_w9,
            "W10_fail_closed_self_tests": gate_w10,
        },
        "all_10_gates_passed": True,
    }
    return installed_summary_receipt, receipt_file_sha, runtime_diagnostics


def _render_summary_lines(
    receipt: Mapping[str, Any],
    file_sha: str,
    *,
    check_mode: bool,
    runtime_diagnostics: Mapping[str, Any],
) -> list[str]:
    g = receipt["gates"]
    is_installed = receipt["mode"] == "installed"
    mode_lbl = "CHECK (READ-ONLY, 0 DISK WRITES)" if (check_mode or is_installed) else "GENERATE"
    w1 = g["W1_governance_decollision_gy041_and_pubmed_cache"]
    w2 = g["W2_public_rule_c3_hygiene_and_ws3_schema"]
    w3 = g["W3_public_export_leaks_lf_and_ast_hygiene"]
    w4 = g["W4_cross_workstream_and_embedded_sha256_audit"]
    w5 = g["W5_ws4_openfoki_het_v1_primary_393_900_and_fusions"]
    w6 = g["W6_ws3_diploid_ucsc_public_and_ws5a_openswitch2"]
    w7 = g["W7_ws6_v1p7_8_and_ws7_v2p14_two_tier_earned_parity"]
    w8 = g["W8_option_c_negative_data_and_reconstructed_billing"]
    w9 = g["W9_website_fixture_pinned_plain_english_audit"]
    w10 = g["W10_fail_closed_self_tests"]
    t2_summary_tag = format_table2_replay_summary_tag(
        int(runtime_diagnostics.get("current_run_table2_rows_directly_replayed", 0)),
    )
    lines: list[str] = [
        f"Track 2 v2 Wave Verifier v{VERIFIER_VERSION} [{mode_lbl}, mode={receipt['mode']}] — ALL 10 GATES PASS"
    ]
    if is_installed:
        w1_proj = f"; proj={w1.get('installed_projection_mode', 'unknown')}"
        w2_detail = f"{w2['deployed_public_files_scanned_count']}/15 deployed public files; 0 quarantined hashes; 0 leaks; WS3 12-key JSON clean; {t2_summary_tag}"
        w3_detail = f"{w3['deployed_public_files_scanned_count']}/15 deployed public files; 2/2 scripts AST clean; 0 CRLF, 0 leaks, 0 pyc"
        w4_detail = f"{w4['deployed_tracked_artifacts_verified_count']}/15 deployed tracked artifacts + receipt integrity; {w4['embedded_sha256_audit']['unique_digests_verified']} unique 64-hex verified"
        w5_detail = f"Het-v1 primary (0/8 '790, 0/33 '393/'900, 0/3 triad); Het-v2 US_HELD (Q531R); 8 ZFP + 8 fusions exact (public)"
        w8_detail = f"billing inequality discipline <= $38.761059 (<= $38.7611) / >= $0.077641 (>= $0.0776) verified across {w8['inequality_discipline_audit']['billing_inequality_docs_verified_count']} deployed public docs"
    else:
        w1_proj = ""
        w2_detail = f"{w2['total_public_files_scanned_including_receipt']}/19 public files; 0 quarantined hashes; 0 leaks; WS3 12-key JSON clean; {t2_summary_tag}"
        w3_detail = f"{w3['total_public_files_scanned_including_receipt']}/19 public files; 0 CRLF, 0 leaks, 0 pyc, 0 assert, 0 bare except"
        w4_detail = f"{w4['primary_workstream_artifacts_verified_count']} artifacts (v1.16.0 pinned); {w4['embedded_sha256_audit']['unique_digests_verified']} unique ({w4['embedded_sha256_audit']['total_occurrences_verified']} occ) 64-hex verified"
        w5_detail = f"Het-v1 primary (0/8 '790, 0/33 '393/'900 verbatim R3); Het-v2 US_HELD (Q531R); US12766298B2 HTTP-404 prelim; 8 ZFP + 8 fusions"
        br = w8["modal_billing_reconciliation"]
        w8_detail = (
            f"0 promoted leads (0/6, MD False, 0/3, 0/5); "
            f"<= ${br['reconstructed_9_campaign_subtotal_upper_bound_exact_usd']:.6f} (<= ${br['reconstructed_9_campaign_subtotal_upper_bound_4dp_ceil_usd']:.4f}) + "
            f">= ${br['unattributed_residual_lower_bound_exact_usd']:.6f} (>= ${br['unattributed_residual_lower_bound_4dp_floor_usd']:.4f}) = "
            f"${br['builder_reported_provider_total_usd']:.4f} (5 docs)"
        )

    t1_pct = w7["ws7_zero_credit_audit"]["tier1_3arm_e3_zd_phi050_pct"]
    t2_pct = w7["ws7_zero_credit_audit"]["tier2_5arm_e3_zd_phi050_pct"]
    rows = (
        ("W1", "Governance, GY-041 & PubMed Cache", f"mode={w1['mode']}{w1_proj}; IIP<={w1['decollision']['live_max_iip']}, DEC<={w1['decollision']['live_max_dec']}, GATE<={w1['decollision']['live_max_gate']}, GY<={w1['decollision']['live_max_gy']}; {w1['in_memory_merged_guardrails_count']} guardrails (parent meta verified); 14/14 NCBI PMID cache"),
        ("W2", "Public Rule C3 & WS3 Schema Hygiene", w2_detail),
        ("W3", "Public Export LEAKS, LF & AST", w3_detail),
        ("W4", "Cross-Workstream & Embedded SHA-256", w4_detail),
        ("W5", "WS4 OpenFokI-Het-v1 Primary & Fusions", w5_detail),
        ("W6", "WS3 UCSC/Het-v1/Diploid & OpenSwitch-2", f"UCSC 1b->0b 501bp pinned; OpenFokI-Het-v1; 0 inv-rep>=10bp; 4-site diploid (3-site HELD); AP1903-only + iCasp8 hold; 7+1 donors; {t2_summary_tag}; 2/2 Sw2 translation identities. Public replay excludes private WS5A per-sample predictions, MD trajectories and reported crystal centre distances."),
        ("W7", "WS6 v1.7.8 & WS7 v2.14.0 Two-Tier", f"80um+80.05um slab scope/tau_n2=30m/4-phase post-cruise/ref-origin (0,0) B0 13.58um/off-center HELD; 27/27 WS7 (WS7-T27, single-round 0.9801/[65.40,71.82], 6-cell G28A dep, 32 keys, 91/85 GY-041); T1 {t1_pct:.2f}%/T2 {t2_pct:.2f}%; v1.14.0 cross-IIP; 43/43 spec"),
        ("W8", "Option-C Negative Data & Billing", w8_detail + ". DONTEAT 0/4 reported upstream. Public W8 checks billing arithmetic only."),
        ("W9", "Website Fixture-Pinned Spec Audit", f"43/43 §2.1 JSON; 31/31 OpenTrack vars; Odds p4={w9['odds_p4_updated_stripped_chars']}/470 (+{w9['odds_p4_headroom_chars']}, ZD+Kyoto/CiRA); hero 64%+Tiles 3/4 phi0.25 G28A; --verify-public-bundle; {w9['section_2p6_render_exempt_docs_count']} RENDER_EXEMPT_DOCS; {w9['section_2p6_tracked_artifacts_count']} files; 5/5 arms"),
        ("W10", "Fail-Closed In-Memory Self-Tests", f"{w10['passed_tests']}/{w10['total_tests']} PASS (0 disk writes)"),
    )
    for gid, title, detail in rows:
        lines.append(f"  [{gid:3s}] PASS | {title:38s} | {detail}")
    lines.append(f"  portable_payload_sha256       = {receipt['portable_payload_sha256']}")
    lines.append(f"  file_sha256                   = {file_sha}")
    for k, v in runtime_diagnostics.items():
        lines.append(f"  {k:44s} = {v}")
    return lines


def _print_summary(
    receipt: Mapping[str, Any],
    file_sha: str,
    check_mode: bool,
    runtime_diagnostics: Mapping[str, Any],
) -> None:
    for line in _render_summary_lines(
        receipt,
        file_sha,
        check_mode=check_mode,
        runtime_diagnostics=runtime_diagnostics,
    ):
        print(line)


def _auto_detect_installed_repo_root() -> Path | None:
    """Detect installed OpenIslet repo layout when script lives at <repo>/scripts/verify_iip0073_0076_wave.py."""
    here = Path(__file__).resolve()
    if here.parent.name == "scripts":
        cand = here.parent.parent
        if (cand / "docs").is_dir() and (cand / "data" / "extracted").is_dir():
            return cand
    return None


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Unified fail-closed verifier for OpenIslet Track 2 v2 wave (IIP-0073..0076).",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Read-only verification mode (0 disk writes); verifies on-disk receipt byte-for-byte.",
    )
    parser.add_argument(
        "--write-receipt",
        action="store_true",
        help="Explicitly write canonical deterministic receipt JSON in staged mode (mutually exclusive with --check and forbidden in --mode installed).",
    )
    parser.add_argument(
        "--mode",
        choices=("staged", "installed"),
        default="staged",
        help="Verification mode: 'staged' (pre-fold-in, full 28-artifact audit) or 'installed' (post-fold-in, self-contained 15-target public repo audit).",
    )
    parser.add_argument(
        "--openislet-root",
        type=Path,
        default=None,
        help="Path to read-only OpenIslet repository (auto-detected in installed mode when running from <repo>/scripts/; otherwise defaults to <home>/Developer/OpenIslet).",
    )
    parser.add_argument(
        "--website-root",
        type=Path,
        default=None,
        help="Optional explicit path to OpenIslet-Website checkout (reads ONLY scripts/export/export-public.mjs unless --check-live-website is set; fail-closed if explicit path is invalid).",
    )
    parser.add_argument(
        "--check-live-website",
        action="store_true",
        help="Optional read-only check of live Odds.astro & OpenTrack.astro against spec targets (never affects portable_payload_sha256).",
    )
    parser.add_argument(
        "--out-receipt",
        type=Path,
        default=None,
        help="Output/check path for deterministic receipt JSON (auto-resolved per --mode when omitted).",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    mode = str(args.mode)
    require(
        not (bool(args.check) and bool(args.write_receipt)),
        "CLI_CONFLICT: --check and --write-receipt are mutually exclusive",
    )
    require(
        not (bool(args.write_receipt) and mode == "installed"),
        "CLI_CONFLICT: --write-receipt is forbidden in --mode installed (installed mode is strictly read-only)",
    )
    if args.openislet_root is not None:
        openislet_root = args.openislet_root
    elif mode == "installed":
        detected = _auto_detect_installed_repo_root()
        openislet_root = detected if detected is not None else (Path.home() / "Developer" / "OpenIslet")
    else:
        openislet_root = Path.home() / "Developer" / "OpenIslet"

    if args.out_receipt is not None:
        out_receipt = args.out_receipt
    elif mode == "installed":
        out_receipt = openislet_root / "data" / "extracted" / "receipt_iip0073_0076_wave.json"
    else:
        out_receipt = DEFAULT_RECEIPT_OUT

    default_website = Path.home() / "Developer" / "OpenIslet-Website"
    website_root = resolve_website_root(
        args.website_root,
        default_website,
        require_live_astro=bool(args.check_live_website),
    )
    receipt, file_sha, runtime_diagnostics = execute_wave_verification(
        openislet_root=openislet_root,
        website_root=website_root,
        out_receipt=out_receipt,
        check_mode=bool(args.check),
        mode=mode,
        check_live_website=bool(args.check_live_website),
    )
    _print_summary(receipt, file_sha, check_mode=bool(args.check), runtime_diagnostics=runtime_diagnostics)
    return 0


if __name__ == "__main__":
    sys.exit(main())
