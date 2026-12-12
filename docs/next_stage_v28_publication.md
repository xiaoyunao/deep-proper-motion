# v2.8 publication-completion task

## Scientific objective and fixed scope

Use the completed science release f4aaecac9132249feac98791d3d1bb8593521cc4 on experiment-a-v2.7-unified-main, preserving later documentation and user changes. Read AGENTS.md, docs/current_task.md, reports/review_v28_20261212.md and docs/paper_figure_style.md.

The catalogue, same-master validation and calibration decisions are complete. Keep quality-repaired C0, the accepted galaxy reference selection, the morphology-neutral source parent and one adopted main catalogue. The latest stage integrated 254,942 motion solutions and delivered 518,650,953 finite PMs. The DCR endpoint is complete; retain its positive conditional evidence and exact global non-adoption criterion.

This is one bounded scientific completion stage. Its outcomes are an interpretable high-motion validation, correctly labelled diagnostics, final scientific figure inputs and a usable release description. Real science remains on NERSC Slurm, with private rows and detections kept on NERSC.

The assistant owns paper/manuscript.md, its scientific narrative, references and final captions. Codex supplies processing, validation, reusable tables, scientific figures, schema/provenance and a factual change manifest. Do not write or revise the manuscript.

## 1. Reuse resources and preserve the release

The last reconciled ledger records 8.161351996527777 of 24.0 regular stage node-hours, leaving about 15.838648 under the recorded authorization. The separate 24-hour conditional calibration allowance remains tied to calibration adoption, and its use is zero. Reconcile actual parents and live quota before submitting work. Routine follow-through inside the remaining approved regular allowance needs no renewed budget permission.

Verified prior cleanup reclaimed 919.45 GiB, including ended-stage workspace. Preserve the original main Parquets, current amendments/aliases, all physical-member evidence, adopted reference/draws, private validation pairs and retained control candidates. Continue removing verified unreferenced terminal temporary files after their replacement outputs are signed.

Price the final control expansion and readout from retained job/partition timing, native input bytes and expected scratch use. Include delivery and figures. Use one fixed resource plan; if a necessary component exceeds the actual approved remaining allowance, report that exact priced component after completing useful authorized work. Avoid reopening a global reference or all-source fit.

## 2. Settle control power for 300–1,000 mas/yr

### Current evidence

Both shifted and year-incoherent negative controls produced zero passing tracks. The 1/16 sampling rate yields upper false-association fractions of 1.654% for 3,569 ground-route candidates and 3.222% for 1,832 assisted-route candidates. The scientific adoption requirement is 1%.

For zero passes the Poisson 97.5% upper count is 3.688879. At fixed candidate count N and control sampling fraction q, the upper fraction is 3.688879/(qN). Ground q=1/8 and assisted q=1/4 would yield 0.827% and 0.805% if no new controls pass.

### Required work

Register one adequately powered fixed control exposure before reading additional outcomes. Use the existing positive candidates, data/quality rules, independent-year test, two negative-control mechanisms and 1% adoption criterion. Choose a sufficiently informative exposure from the stated calculation and measured cost; the fractions above are the minimum convenient zero-event examples. Do not use repeated outcome-dependent increases or stop when the limit first passes.

The acceptance code bins by refitted speed, while some descriptive control plots bin by input seed speed. Preserve migrations. Uniform nested-hash expansion by proposal route is straightforward and reuses the original controls. Restricting extra searches solely to seed speed≥300 would require a separate inclusion-probability argument.

Replace the hard-coded factor 16 with the actual registered inclusion probability in the affected control calculation. Keep the full denominator and weighting provenance. Preserve prior control results and distinguish conditional control-model bounds from total astrophysical contamination.

Run only the additional control searches/refits and required assessment. Native I/O may touch many origins; reuse existing acquisition and indexes. Reuse all positive/source/reference fits whose dependencies are unchanged.

If 300–1,000 meets the fixed criterion, close physical-member competition for the newly supported candidates, refit only changes that need it, and integrate accepted updates into the sole main entry point. Verify aliases, unchanged-source reuse and final independent validation before switching the release pointer. Otherwise freeze the current accepted range with the measured control result.

For 1,000–2,000 mas/yr, N=14 and 25 gives upper fractions of 26.35% and 14.76% even with one full zero-event control realization. Preserve that rare-source evidence and its limited scope. Keep the parent catalogue and existing source solutions; this task concerns the supported amendment domain.

## 3. Give the HPM recovery denominators their exact meaning

The current Gaia held opportunity table uses distinguishable searchable hits, both surveys and at least three years. The ground_hits SQL in motion_truth_v28.py does not apply native fatal flags at that point; those flags enter the adopted fit later.

From saved edges and native flags, give:
- the original searchable-opportunity denominator;
- the subset with fit-eligible native detections satisfying the stated survey/year conditions;
- old and adopted recovery on the same denominator in each case.

Choose any revised denominator using metadata only and preserve the original reported statistics. Keep Gaia proposal identities disjoint from its held-control identities. Record the Gaia cache coverage, 17,768/18,110 origins, separately from the complete ground search.

Use retained rejection and lineage evidence to summarize why distinct held targets remain unrecovered. In particular, distinguish missing/weak initial tracklets, missing independent year, native quality, partial existing ownership, prediction failure and the control-power gate. The 322,816 partial-existing-ownership and 40,968 independent-year rejections count proposals and need a target-level mapping before a completeness interpretation.

The implemented method merges/replaces complete older memberships. Record contaminated-old-association splitting as a defined algorithmic limitation. An open-ended redesign of source association is outside this completion stage.

## 4. Reanalyse faint external motion agreement with uncertainty

Preserve the current positional matching and original fixed-vector statistic:
    |delta_mu| <= max(10 mas/yr, 0.15 * external_speed).

Name it fixed-tolerance vector agreement. It is separate from positional identity recovery and error-aware compatibility.

Rejoin existing external PM uncertainties by frozen identity:
- GPS1+ cached e_pmxRA/e_pmxDE, mode/Flag/Nobs and relevant alternative-PM provenance;
- HLC se_e/se_n from the retained original external-pair table;
- ground covariance and observing mode from the adopted master or narrow retained projection.

Verify units, PM convention and native mode/quality semantics from the existing validated catalogue metadata. No new catalogue acquisition is needed.

Report the broad sample and external-only significance/quality strata, fixing those definitions before comparing adopted residuals. Explicitly account for selection on the noisy external PM modulus. Avoid selecting a truth subset by agreement with our catalogue.

For vector residuals, use
    C_delta = C_ground + C_external - C_cross - transpose(C_cross).
Shared SDSS input makes cross covariance relevant. If the exact cross term is unavailable, report an explicitly conditional independent-error calculation and a physically justified sensitivity or limit. Neither assumption automatically identifies an intrinsic error of one catalogue.

Provide position recovery, the original vector tolerance, normalized residual distributions, offsets and tails by external magnitude, credible motion/significance, measurement mode and ground temporal support. Use meaningful supported strata, not an exhaustive grid of empty cells.

This should explain why GPS1+ can have 96–98% positional recovery but very low fixed-vector agreement in its high-motion-selected faint sample. Identify what the data distinguish among external uncertainty/selection, ground support and association failure. Preserve the measured S82 gain and the actual lack of deepest-bin stellar statistics.

## 5. Correct diagnostic semantics and current documentation

In residual_conditions_v28.py, numeric morphology thresholds treat SDSS TYPE=3 galaxies as point-like. Implement a survey-aware diagnostic interpretation and retain the original native values. Check counts and grouping on the already saved residual table. If the all-TYPE3 SDSS subset merely changes label, record unchanged coefficients. Recompute only affected residual aggregates if membership/grouping changes.

The current magnitude test concerns an SDSS r linear term along the zenith. Preserve that scope. Its negative adoption decision does not establish that all magnitude-dependent centroid effects vanish. Keep conditional regression coefficients distinct from marginal residual trends in figures/captions.

Retain the completed DCR numbers and original-reference scope. The r=22–23 north-zero upper bound +0.273 exceeds the +0.10 rule, while its median improves and the scatter/tail guards pass. No new global DCR, generic colour or magnitude model is authorized by this task.

Update the active README/current-task/schema evidence to the final release. Verify field names against the actual main view, including east/north PM names, covariance order/units, role flags and null semantics. Preserve historical records under an explicit history heading.

## 6. Finish the scientific figures and release description

Follow docs/paper_figure_style.md and the Xiao2025 visual conventions. Use PDF and ≥300 dpi PNG, with compact machine-readable source/selection/statistic metadata.

Required figure adjustments:
- Replace the main-paper whole-parent J2015.5 baseline map with a supported joint-multi-epoch baseline map inside the actual observed support, using retained narrow columns. The current extrapolation map can remain a diagnostic.
- Present HPM recovery using supported continuous speed/magnitude bins or a compact two-dimensional recovery representation from the retained held-source table. Show opportunity density and uncertainty. Sparse highest-speed limits belong in a table.
- Keep actual galaxy/QSO spatial maps, PM density comparisons, faint-star residual distributions and informative real trajectories. Refresh only inputs affected by an accepted amendment.
- Clearly distinguish group-centred marginal magnitude residuals from multivariable conditional fits. Any fitted line must match the quantity displayed.

Provide a final field dictionary and reader-facing use examples for the single main catalogue, aliases and actual observed-epoch access. Explain how stable positions are obtained for weak-baseline sources. Describe a compact portable export layout without live legacy-directory dependencies; use existing signed partitions/metadata to estimate its size. Do not make a second full wide-table copy merely for packaging. Public distribution of private rows requires the user's chosen archive/release arrangement.

## 7. Final deliverable and stopping point

Deliver one consolidated scientific handoff containing:
1. the adopted main entry point, counts/modes and release/dependency receipt;
2. control exposure, weighted upper bounds and accepted HPM domain;
3. exact searchable/fit-eligible opportunity and target-level failure accounting;
4. uncertainty-aware external-star readout beside the original metrics;
5. corrected diagnostic semantics, final tables and selected figure files;
6. schema, stable-coordinate/access and portable-release specification;
7. final resource/cleanup ledger;
8. a factual numerical/figure change manifest for the assistant's manuscript.

Keep all unchanged C0/reference/source work. Proceed through this entire authorized stage. If additional controls retain the existing domain, that measured outcome completes the control question. Future source splitting, rare extreme-motion confirmation, deeper external stellar truth and a new chromatic calibration should be separate science proposals with their own evidence.
