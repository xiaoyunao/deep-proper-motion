# Next integrated science stage — 2026-12-12

## Mission and authority

Work on experiment-a-v2.7-unified-main from the completed science release b0ea1fc5f9ba93094310e4bc66386bb797c091de, preserving subsequent documentation and user changes. Read AGENTS.md, docs/current_task.md, reports/review_20261212.md, docs/current_method_and_samples.md and docs/paper_figure_style.md first.

Deliver one scientifically assessed main catalogue that includes accepted high-proper-motion sources, an interpretable decision about residual DCR/colour/magnitude effects, and a substantially reduced obsolete storage footprint. Organize this as one integrated stage, with a consolidated report and the required data/figure products.

The user has authorized:
- systematic motion-aware recovery and inclusion in the main catalogue;
- deletion of verified obsolete outputs belonging to this project;
- continuation of the accepted reference-galaxy selection;
- one morphology-neutral source parent and one adopted source solution;
- data processing, scientific diagnostics and paper figures by Codex.

The assistant writes the paper. Codex supplies evidence and figures. Gaia DR4, full pixel/PSF remeasurement, new colour–colour galaxy purification, and repeated external-catalogue acquisition remain outside this stage.

The high-motion authorization supersedes the older instruction pausing new footprint-wide HPM discovery. The cleanup authorization supersedes older blanket read-only wording for obsolete outputs of this project. Preserve other projects, unique inputs, current dependencies and useful completed scientific work.

All real science remains on NERSC Slurm in the existing personal project scratch area. Keep private per-detection/per-source data on NERSC. GitHub receives code, documentation, approved aggregates and figures.

## A. Recover storage and establish one resource plan

### A1. Inspect and protect actual dependencies

Record actual quota use, allocated bytes, inode use, headroom, running/pending jobs, and a bounded directory inventory. Respect NERSC metadata and login-node policy. Derive a protected-path manifest from the current release receipt, persistent database view definitions, source/reference receipts, runtime configuration, and the planned HPM/DCR consumers.

The released database main-production/closure/master.duckdb is approximately 87.5 GB and contains views over approximately 318.0 GB of live origin Parquets. Protect those dependencies. A database checksum alone does not make the release portable.

Explicitly resolve and protect:

- v2.7/main-production/closure/master.duckdb and its current manifests, receipts and retained physical-membership/ownership partitions;
- v2.7/main-production/origins source Parquets, ledgers and receipt files;
- current closure/science-readback, private paired QSO/HLC/GPS1+ data, aggregates and paper-figure manifests;
- v2.7/main-production/adopted_reference.json, dcr_decision.json, complete adopted reference components and all 48 synchronized draws;
- adopted small components under v2.7/reference-cost/reference/component-* and current v2.7/reference-flags inputs;
- v2.4/joint/registration/private_full_coordinate_plan.json and every actually resolved source/geometry/error/flag input;
- v2.4/joint/graph/reference.duckdb and the maps used by current consumers;
- v2.4/joint/sources/*/private_standard_motion.json.gz, required receipts, v2.6/incremental and v2.6/boundary inputs used by source_files();
- existing ordinary/challenge motion members and both v2.7/main-production/motion and motion-physical paths until the alias/receipt audit closes;
- current private spectroscopy, S82/GPS1+ validation and observation-opportunity inputs, including v2.4/joint/assessment/qso, v2.4/joint/assessment/s82, v2.6/private_spectra, v2.6/private_gps1_verified, the HLC opportunity files and required v2.5/private_s82_exit definitions;
- v2.4/runtime24.sh and other actual runtime dependencies;
- the complete frozen DCR parent, reference candidate, model-fit shards and partial receipts.

This is a starting dependency list. The runtime-resolved manifest determines the protected closure.

### A2. Delete verified obsolete files

The worker TMPDIR is v2.7/tmp/<SLURM_JOB_ID>. Failed readout 63006528 generated approximately 600 GiB of temporary spill; inspect what remains. Prioritize terminal-job temporary files with no consumers, abandoned partial writes with signed replacements, redundant intermediate indexes, and superseded detached/partial readouts absent from the protected manifest.

Build exact-path deletion records containing allocated size/inodes, reason, terminal-job/replacement evidence, and existing checksums where relevant. Resolve symlinks and verify project-root containment. Delete qualifying files in bounded batches without seeking routine reconfirmation. The user already authorized this cleanup.

Directory version names are not evidence of obsolescence. Check each legacy consumer before deleting v2.4/v2.6 products. Preserve cheap logs, decision records, failed-test summaries and scientific negative results. A rename to another directory on the same filesystem does not reclaim space; avoid large backup copies on the nearly full filesystem.

Record actual reclaimed bytes/inodes and remaining headroom. Verify database dependencies and required HPM/DCR inputs after cleanup. Reuse the signed database checksum and unchanged metadata where appropriate; avoid another full-file hash or full scientific reread solely for bookkeeping. Any substantial validation computation belongs in Slurm and the resource plan.

### A3. Price the complete science stage

The recorded cumulative charge is 45.73357421875 of 45.75 authorized billed CPU node-hours, leaving approximately 0.016426. Reconcile the live parent ledger. Use existing timing, retained partitions and lightweight metadata to price:

1. closure of the saved DCR readout and residual diagnostics;
2. the systematic HPM association and affected-source update;
3. one final same-master validation and required figures;
4. the conditional reference/source update if a new calibration is scientifically adopted;
5. required memory, scratch peak, I/O and delivery reserve.

Produce one consolidated resource request with the deliverable, reusable completed work, cost drivers and a concrete upper bound. Fresh scientific allocations require a recorded extension. Do all authorized cleanup and useful preparation possible before that boundary. Once the extension is recorded, execute the complete stage autonomously, checkpointing by real dependencies. Do not replace a priced complete experiment with repeated arbitrary short runs that leave its endpoint unread.

## B. Close the saved DCR question and diagnose remaining chromatic/magnitude terms

### B1. Recover the exact endpoint denominator before fitting more

Current production is the quality-repaired base C0. The final SDSS/APO r + DECam g/r candidate reached 771/787 origin receipts and 74,670 model-fit rows, with status missing_faint_bin. Preserve all these products.

Read the frozen parent and saved shards once. For each r=21–22 and 22–23 bin, record counts and physical-group support after:

1. registered validation parent and completed/missing origin;
2. physical identity and reference-component compatibility;
3. valid observed source r and colour/covariance support;
4. native measurements and time rank;
5. successful base and DCR fits;
6. one-to-one pairing on the actual keys;
7. joint multi-epoch mode;
8. chromatic_visits > 0;
9. QSO identity and the held physical-SDSS-run fold.

Retain counts by origin, sample, filter/instrument and exclusion reason. The existing partial summary discards intermediate population tables; repair that reporting.

Determine whether missing origins, schema/metadata, pairing, or intrinsic support causes the empty endpoint. Resume only required missing work and repair demonstrated defects. Use frozen models, seeds, identities and endpoints whenever their scientific meaning is intact.

If a demonstrable protocol/metadata defect makes the frozen endpoint structurally empty, record it explicitly. Define a deterministic availability/geometry-based repair before looking at PM outcomes, preserve the original result, and label the amended comparison. Assess the legacy reference-SE ≤12 mas support condition as a possible source of limited calibration overlap; keep it distinct from the accepted galaxy definition and broad target policy. Avoid outcome-driven reselection or repeated new candidates.

### B2. Evaluate the physical candidate at the PM level

The saved experiment is anchored to v2.4 C0 plus subset native-quality adjustments; production uses the rebuilt full reference. Complete the original frozen comparison, then verify any adoption against the actual production reference and adopted source measurements. Price and reuse this representative check; an older-reference candidate cannot be applied silently to a new frame.

Use real altitude/zenith direction, actual observation time/site, observed colour and instrument×filter coefficients. Keep SDSS r in the test as a residual term on its already-calibrated positions. Dereddened colours serve classification, whereas atmospheric response uses observed colours.

Complete the registered paired base/DCR PM comparison and physical-group uncertainty calculation. Report both faint bins, independent physical groups, zero points, NMAD, radial P68 and tails. Centre predictors consistently with the reference gauge. Carry coefficient, reference and shared source-colour uncertainty consistently, including correlations between visits that use the same source colour.

Interpret held-position slopes and PM efficacy separately. Report the exact existing adoption thresholds and their outcome. The existing endpoint asks for an average reduction of absolute north zero point of at least 0.1 mas/yr, with an upper 95% bound below zero and bounded degradation of both components, scatter and tails. Verify the implementation when reporting the inequalities. Do not label an empty-bin result a scientific rejection.

### B3. One residual colour/magnitude investigation

Use existing per-visit residuals and validation objects. At matched sky, instrument/filter, observing group, epoch support and source class, diagnose:

- residual parallel and perpendicular to the zenith direction versus observed colour×tan(z);
- residual colour dependence after conditioning on zenith geometry;
- magnitude dependence after conditioning on colour and observing conditions, using the actual per-visit band magnitude and its documented photometric system for instrumental response;
- seeing/blend/morphology differences where existing columns provide support;
- QSO–held-galaxy transfer in their common observational support, coefficient stability across nights/airmass, and QSO redshift dependence where existing metadata permit.

Work on the position residuals and propagate predicted displacements through the actual PM time leverage. Make the early SDSS versus later NSC contribution explicit. A pooled PM–magnitude trend alone is insufficient to identify a magnitude-dependent centroid bias.

The 2025 method included separate empirical colour and magnitude corrections; the current adopted base has neither added term. If the residual evidence identifies a repeatable supported effect, construct at most one low-complexity residual candidate alongside the physical DCR model. Fit calibration coefficients on strict training references with held physical groups and independent evaluation objects. Keep the user's accepted reference-galaxy selection fixed. Declare functional form, support, regularization and practical adoption thresholds before evaluation. Avoid high-order polynomial fishing and extrapolation past the training magnitude/colour support.

Evaluate whether one candidate improves independent frame transfer and preserves precision/tails. If QSO information is used in training, reserve disjoint QSO identities and physical groups for validation and label that change. Prefer retaining the current independent-QSO role.

Check parameter identifiability before adding terms; report colour–airmass–magnitude degeneracies and unsupported extrapolation explicitly. Freeze one adopted model at the end of this investigation. If an added calibration is adopted, update complete affected reference components, synchronized uncertainties and dependent source fits consistently, using the priced branch of the resource plan. If the supported evidence retains base, deliver that scientifically explained decision and proceed to the remaining stage. Colour or magnitude missingness must produce a documented correction-support status; preserve the broad parent.

## C. Integrate high-motion recovery throughout the eligible footprint

### C1. Audit current candidate-to-master lineage

The current 2,205 finite and two null bounded-motion labels describe provenance. Count actual PM and significance distributions before calling them HPM sources.

The membership producer writes main-production/motion-physical/private_candidates.parquet while challenge_inputs reads main-production/motion/private_candidates.parquet. Resolve actual runtime aliases/copies and receipt checksums. Trace all 564 recovered archived trajectories, plus the ordinary-field candidates, through native detection identity, final master source identity, and accepted/merged/replaced/conflicting/null outcome. Explain every case. Use counts separately for trajectories, detections and final physical sources.

### C2. Motion-aware association

Extend beyond the earlier small challenge cones to the full registered footprint with actual multi-epoch opportunity.

Use time-supported NSC or SDSS tracklets and their covariance to predict positions at actual counterpart epochs. Use observed/pivot-epoch positions for spatial search. A formal annual slope fitted over minutes is weak evidence for a fast-star trajectory.

Build covariance-aware search corridors, including the existing measurement floor and appropriate reference uncertainty. Query neighbouring origins out to the actual motion displacement; a fixed narrow spatial halo is insufficient for fast objects. Use indexing, propagated queries and adaptive partitioning rather than extrapolating the earlier quadratic seed-pair implementation across the whole parent.

Retain a ground-only route for faint sources. Gaia DR3 may provide a separately labelled proposal route and held controls; final accepted PMs are free ground-position fits. Record upstream Gaia DR2 reference ancestry and distinguish seeded recovery from independent validation.

Let proposed trajectories compete with existing static and short-track associations for native detections. Accepted changes can add, replace, merge or split source identities. Enforce unique adopted measurement ownership, preserve aliases and ambiguity evidence, and refit only affected sources under the adopted calibration. Resolve boundary ownership consistently. Keep unchanged fits when dependencies agree.

Expose the union of unchanged rows and accepted updates through one main master entry point, with replaced rows excluded and alias lineage available. A small incremental table behind that entry point is acceptable. Keep the current adopted release available until updated competition, lineage and scientific readback are verified. Issue a new closure/release receipt, confirm unchanged-source partitions, and switch the single main pointer after success. A second separately advertised HPM catalogue is not the requested deliverable.

### C3. Scientific acceptance and coverage

Before evaluation, freeze the motion search domain, supported information requirements, competition rule and practical false-association tolerance using the existing representative real controls. Report results versus speed, r, time baseline and density. Suggested reporting bins are <50, 50–100, 100–300, 300–1,000 and >1,000 mas/yr, with the actual upper search bound explicit.

Use real independent high-motion opportunities, the directed challenge, and suitable held Gaia DR3 controls. Add catalogue-level injected trajectories with real detection times/uncertainties where they distinguish failure mechanisms. Label their result as association recovery conditional on detections. Reuse QSO/held-galaxy null-motion controls to examine spurious high-motion tails.

A common displacement applied to all early measurements can mimic a physical motion. Supplement such a control with incoherent-time or trajectory-inconsistent controls. Address dense fields with bounded chunking and an explicit coverage ledger; a complexity cap must not silently turn a region into a zero-recovery result.

For nearby fast sources, inspect season/parallax sensitivity using existing times and geometry. Fit an additional parallax nuisance term only where identifiable and scientifically justified, or retain an explicit limitation/quality flag. Keep the main work focused on reliable associations and ground-based PM.

Accept scientifically supported trajectories into the main table; preserve uncertain claims in the conflict ledger. Do not impose a new morphology cut or a universal PM-significance cut on the broad parent.

## D. Catalogue usability and one final scientific readout

Keep the existing target policy: fatal flags, valid native measurements and known observed r<23.5, unknown r retained; large valid errors propagate. Preserve source-level photometry independently of astrometric membership.

Provide usable observed/pivot-epoch coordinates, their epoch and covariance, or an equivalent stable access path, alongside J2015.5. Make temporal-information, association confidence, extrapolation, unknown-r reason, reference role and calibration support explicit. This addresses 24.39 million subday finite slopes and 5.67 million formal reference-epoch positions outside the footprint while preserving the parent.

After adopted calibration and HPM membership are fixed, update affected summaries from the same master:

- total/finite/null counts, modes, known/unknown r and unchanged/add/merge/replace counts;
- HPM opportunity, recovery, spurious-association and speed distributions;
- whole-footprint held-galaxy/QSO zero points, scatter, tails and conditional error coverage;
- strict same-object Xiao2025/NSC comparison by mode and source r, including absolute component zero points alongside NMAD, radial P68 and tails;
- HLC/GPS1+ recovery and residuals with the same opportunity and quality denominators;
- mode-dependent error budget, retaining actual SDSS/NSC/floor/reference contributions;
- remaining class/sky/colour/magnitude zero-point structure and evidence for the adopted correction.

Reuse existing all-footprint aggregates, paired tables and uncertainty draws when unaffected. Match pre/post denominators before attributing a change to calibration or association. Preserve the deepest stellar validation limitation: HLC has two r=23–23.5 opportunities and GPS1+ none in the current setup.

Keep actual training members flagged and independent held identities separate. Interpret training-source self-inclusion covariance and dominant-group map intervals according to their documented approximations.

## E. Paper products and finish condition

Follow docs/paper_figure_style.md and the actual Xiao2025 figures. Retain RA=270° centring, decreasing RA to the right, the original Mollweide-style coloured cell-centre scatter, white background, purple Galactic plane, shared colour limits and clear units. Keep PDF and ≥300 dpi PNG with a compact scientific manifest.

Select approximately six to eight main-paper figure groups from actual scientific content: coverage/time support; QSO precision/comparison; held-galaxy/QSO spatial zero points; faint-star PM and recovery; chromatic/magnitude mechanism; HPM tracks/recovery; conditional error limits. Use existing figures where their scientific inputs remain unchanged. Fine magnitude bins are useful where population support allows; a few coefficients, counters or statuses belong in tables.

Provide:
1. one queryable main-catalogue entry point and dependency manifest;
2. deletion/reclaimed-space records and an updated resource ledger;
3. motion trajectory-to-source lineage, supported recovery and contamination summaries;
4. completed DCR denominator/endpoint evidence and a residual colour/magnitude decision;
5. updated same-master science summaries, reusable table data and final figure files;
6. one concise consolidated report answering the user's questions, including what is correctable now and what the available observations limit;
7. updated PROJECT_CONTEXT, PLAN, WORKLOG, current-task status and meaningful commits.

Codex supplies factual methods and numerical provenance; the assistant prepares the manuscript. Continue through the complete authorized stage. A resource or access blocker must identify the exact remaining deliverable, preserved completed work and a priced resolution.
