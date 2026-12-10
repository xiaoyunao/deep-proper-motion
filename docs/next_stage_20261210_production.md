# Next integrated task: one adopted catalogue and scientific evaluation

Date: 2026-12-10. Repository: xiaoyunao/deep-proper-motion.
Audited scientific/code head: a2d030b4c6643c80c374a5aa879752f934f4db20, branch experiment-a-v2.7-unified-main.
Current adopted all-footprint science remains v2.6 / 7db7a8f216ec17397c4c6a791f8694bfd71ba4ba.
Read this task, AGENTS.md, and reports/review_v27_20261210.md before execution. This task supersedes the earlier colour-purification/adoption and trial-only stopping instructions. Preserve historical protocols and outcomes.

## Scientific objective and end point

Deliver one morphology-neutral, galaxy-referenced ground-based proper-motion master catalogue, with one adopted solution per resolved physical source. Quantify faint-source recovery, conditional precision relative to Xiao2025, chromatic/spatial zero points, and uncertainty by observing mode. The next milestone is the completed table and its scientific evaluation.

Execute the integrated stage autonomously within the authorized resource ceiling. Ordinary implementation choices, failed exploratory criteria, and completion of a few test fields are handled within this stage. If the final bounded DCR experiment is inconclusive, freeze the quality-corrected base model and continue production. Record a concrete resource/access blocker with completed reusable outputs if the resource ceiling prevents completion.

## 1. Decisions now frozen

- The user accepts the existing reference-galaxy selection. Keep its current morphology, deblending, isolation, photometric/astrometric-quality and external-veto definition. Close the Pal 5 colour–colour cut branch. No further colour-threshold scan, classifier, or alternative reference-population search in this stage.
- Keep the full native bad-measurement repair as a distinct correctness change. The audit identified 376,411 training measurements; all four reference components are affected. Retain a reference identity if its valid remaining support permits it. Preserve reference/held-out physical identities and document any unavoidable support loss.
- Keep one target parent population throughout. Use verified native bad flags, valid position/time/error inputs, and source-level observed r < 23.5. Preserve unknown-r rows and their available solutions with explicit status. Known r >= 23.5 belongs in the internal exclusion ledger.
- Target morphology, large finite astrometric errors, proximity, fit residuals, PM error, time baseline and calibration role are columns. They do not impose additional global target cuts. Sources with inadequate time rank keep a row, a null PM and the actual reason.
- Gaia DR4, PSF/pixel remeasurement, a new external-survey acquisition campaign, and blind all-footprint high-motion searching remain outside this stage. Reuse Matterhorn QSO, HLC S82, GPS1+, held galaxies, and the existing high-motion challenge.
- All real science remains on NERSC Slurm in the established PScratch workspace. Public GitHub/local artifacts contain code, documentation, approved de-identified aggregates and paper figures.

## 2. Finish the actual main-table path

Integrate the v2.7 target policy into the production path, rather than maintaining a separate trial endpoint.

1. Connect the actual selection-ticket/signature helper to production checkpoints: raw-input receipts, target policy, source photometry rule, physical membership/ownership, reference component, adopted model, implementation and covariance convention must determine reuse.
2. Separate source photometric availability from the astrometric-member subset. Reuse quality-valid cached NSC measurement r photometry and SDSS native modelMag r whose association to the same resolved source is established. Prefer NSC MAG_AUTO r, then SDSS modelMag r; preserve system, count, source and uncertainty. Avoid inferring absent r from the absence of an admitted r astrometric member. Current caches do not establish a native NSC object-coadded-r table, so do not assume one exists.
3. In production accounting distinguish genuinely absent r, unusable photometry, identity ambiguity, and photometry excluded only by astrometric eligibility. Report unknown-r counts for all records and finite-PM records. Keep the source-level photometry rule frozen once established.
4. Preserve member and status ledgers for unmapped groups, unresolved neighbours, shared detections, split/merged historical identities, core-boundary crossings and rank failure. The four-core counters are insufficient for global closure. Transfer boundary candidates to their final J2015.5 owner, and close identity using actual detection membership.
5. Fill the documented physical-source ID, owner, member lineage, native integer flag provenance, observing mode, time leverage, full covariance, reference/model/policy signatures, colour applicability and actual calibration-role fields. Join calibration roles to the final adopted reference membership.
6. Reuse exact unchanged members only when reference and adopted-model dependencies also match. The 36,021 exact-member parity examples validate that case. The 59,939 one-to-one sources with changed members require updated fits.
7. The existing high-motion candidates may enter the same identity/fit/covariance path when their ground detections support them. Keep the static-association selection function and challenge denominator explicit. A new global motion-discovery campaign is a separate scientific stage.

## 3. One final, bounded DCR decision

Scientific hypothesis: residual chromatic shifts at the early SDSS r epoch contribute to the remaining proper-motion zero point; a model including that early contribution and supported DECam g/r terms can improve the adopted faint long-baseline population.

The v2.7 final-PM candidate explicitly included DECam g/r/VR only. APO/r's held position slope, -23.844 to -0.081 mas per colour–geometry unit, came from a separate all-band diagnostic. It is the main unresolved part of the user's SDSS/DCR question.

### Fixed physical model

- Use released positions and actual observing time/site/source direction. Retain the model beta_(instrument,filter) * (C_obs-C0) * tan(z) in the projected zenith direction, with the proper coordinate Jacobian.
- Fit residual terms relative to the existing published astrometry; SDSS DR9+ already applies its own DCR model.
- Use observed r-i for SDSS r and the already verified observed-colour proxy for NSC. Dereddened colour is a classification quantity, separate from the colour of photons reaching the atmosphere.
- Use one primary candidate: quality-corrected base plus SDSS/APO r and DECam g/r terms where the preregistered training support exists. Current VR has five held nights; leave it at the base term for this decision. Preserve northern-instrument negative results and their base terms. Missing colour or unsupported geometry keeps the source and base prediction, with applicability/uncertainty fields.
- Fit coefficients using the reference training data. QSO means and external stellar PMs remain validation quantities. Apply an adopted term to single-epoch positions, with joint reference/coefficient uncertainty and shared target-colour errors propagated through the fit; a posteriori PM offsets would change the tested method.
- A single SDSS-only attribution calculation may reuse the same factorization/influence response. It is an internal diagnostic; it does not become another released catalogue or a parameter-search loop.

### Validation population and independence

Before evaluating new candidate outcomes, freeze a single parent-definition validation manifest. Combine old and incremental source identities through physical-ID deduplication and a consistent observed-r definition. Preserve mode, instrument, colour support, time leverage, magnitude origin, and legacy lineage as fields.

Primary scientific validation uses the intended joint multi-epoch faint population, with a physically applicable stratum and the full parent population both reported. Select by observable support, independently of candidate residuals. Use existing caches to obtain representative 21–22 and 22–23 samples across SDSS runs/NSC nights, northern/southern instruments and ordinary/S82 conditions. Use 10,000 independent QSO identities per main faint bin as a cached-opportunity target, with broad run support; publish actual object/group denominators and paired uncertainty. This target does not extend the one-hour experiment allowance.

Preserve inspected v2.7 objects as exploratory evidence. Fresh independent validation using previously uninspected physical identities and held observing groups is required for adoption; record overlap explicitly. If the caches cannot supply it within the allowance, classify the result as exploratory and finish production with the quality-corrected base. Actual training and mixed-reference objects are excluded from independent validation. Geometry checks use object- and run/night-held measurements with the already corrected local-noon night convention.

Select the HLC/GPS1+ validation deliberately from their existing usable footprints. Use the available faint-star sample and held identities; a restriction to the 128 new generic origins produced only 9 HLC and 17 GPS1+ stars at 22–23. Record the real independent-group support and external shared-SDSS covariance. An unavailable stellar faint bin remains a quantified support limitation and does not initiate another acquisition campaign.

### Prospective decision rule

Keep the v2.7 registered non-adoption result unchanged. Its 5% relative-tail condition permitted only about 0.047 percentage points at a 0.94% baseline, with 28 tail objects. Its all-band conjunction let a five-night VR test govern the entire candidate.

For this final fresh evaluation, freeze the following operational rule before inspecting new outcomes:

- In the supported joint multi-epoch domain, define the primary statistic as Delta = 0.5 * sum over the 21–22 and 22–23 bins of [absolute north median(candidate) - absolute north median(base)]. Compute each median from the individual objects in that bin with the fixed population weights. This gives equal scientific weight to both bins while preserving their separate signs. Require Delta <= -0.10 mas/yr and a paired 95% upper bound below zero.
- Bootstrap complete physical observing groups with common paired object weights for both models, recomputing both within-bin medians and Delta in every draw. Retain correlations between the bins and shared reference modes. Opposite signed zero points must not cancel through a pooled signed median. Historical old/new cohort medians or confidence limits do not substitute for recomputing the unified within-bin distributions.
- In each of the two faint bins, require upper bounds on deterioration in either axis's absolute zero point <= 0.10 mas/yr, and on relative NMAD and radial P68 deterioration <= 5%.
- For the >20 mas/yr QSO tail, use an absolute deterioration tolerance of 0.002 in fraction, i.e. 0.2 percentage points or two additional outliers per thousand, on the paired 95% upper bound. This is an explicit prospective contamination tolerance for this stage. Retain the relative-tail result as a reported diagnostic. Use the same fixed tail definition and object set throughout.
- Treat 0.3 mas/yr as the scientific residual-zero target and report distance from it; distinguish it from an improvement/noninferiority decision.
- Show held position residual trends for each active term, their group support and uncertainties. Test whether the observed direction is consistent with the physical model and whether any active term exhibits statistically supported worsening. Underpopulated inactive bands do not veto supported active terms.
- HLC/GPS1+ provide stellar transfer, bias, scatter, tail and shared-input evidence. Report their actual precision; avoid converting an external PM difference into the catalogue's intrinsic single-source error.
- End with one adopted coefficient/applicability manifest. If these fixed conditions are unresolved or fail, retain the quality-corrected base for production and close this stage's DCR branch. Archive both outcomes on the subset for reproducibility.

Cap additional DCR-specific fitting/validation at 1.0 billed CPU node-hour within the existing total, including failures and its validation aggregation. Reuse all existing computations. If available support cannot certify the candidate within that allowance, finish the base-model catalogue and state the measured residual limitation. The final rule is prospective; existing favourable subset statistics do not by themselves authorize adoption.

## 4. One consistent reference/model and one source update

- Reuse raw downloads, normalized detections, verified times, observation geometry and the three completed small-component rebuilds when their signatures match the chosen model.
- Rebuild the affected main reference component after the known native bad-measurement removal. Solve the same physical connected graph and gauge, then generate the final 48 synchronized reference draws for the adopted model.
- Model selection may reuse provisional point/factorization products; compute the final expensive covariance realization for the chosen model. Apply one internally consistent reference/model version to every dependent target within each component.
- Preserve native local-axis covariance plus the established 50 mas floor exactly once, complete projection Jacobians, robust two-dimensional residual weighting and the standard J2015.5 ICRS state/covariance transformation.
- Keep stored common draws centred as perturbations around the point solution. The deliberately wrong-centering diagnostic is not a measured production PM bias.
- For training reference objects, propagate the computable self-inclusion cross terms consistently with the fitted graph or explicitly label the covariance approximation. Preserve their one main-table solution and actual role. The 21-object variance ratios 0.9950/0.9944 are a conditional test, not universal rescaling factors. Avoid a new all-target 48-times robust-bootstrap campaign.
- Complete global membership/owner closure and read back the adopted table before changing the primary product pointer. Preserve old snapshots as provenance.

## 5. Full science readout from the same master

Read once from the final master and established external tables:

1. Counts, exclusion/status ledger, mode-resolved counts, known/unknown r, native-catalogue lineage, actual footprint and time-support area. Separate all finite PM, joint two-epoch, joint multi-epoch, NSC-only, SDSS-only and null-PM rows within the same table. The old 12,411.9733 deg2 mask is a historical common-support mask; calculate the new policy's actual support.
2. Whole-footprint held-galaxy and QSO two-axis zero-point and NMAD maps, group support, errors on local zero points, and normalized residual coverage. Use actual held identities. Common-mode calibration uncertainty matters for ensemble science.
3. Strict same-object comparison with Xiao2025 and official NSC, in the same magnitude/observing-mode strata. Report radial P68 as a two-dimensional statistic including zero point; distinguish it from per-axis sigma.
4. HLC S82 and GPS1+ recovery on the same external opportunity denominators, joint candidate competition, two-axis bias, scatter, tails and false-association control. Preserve reference catalogue versions and shared input assumptions. Include 23 <= r < 23.5 where actual support exists, with its measured denominator.
5. One stratified analytic variance budget from real adopted fits, separating SDSS measurement, NSC measurement, adopted floor and common-reference contributions, plus colour-model terms when active. Cover joint and NSC-only modes and the new population. Use the fitted covariance and existing influence matrices; a variance decomposition needs no repeated catalogue production.
6. High-motion challenge counts and integration status, static-association completeness versus time baseline/known motion, and genuine identity ambiguities. Additional parallax-sensitive/strongly crowded populations retain scoped quality information.
7. Explain remaining physical limits: early single-scan leverage, short-baseline NSC-only precision, source-dependent chromatic/structural centroid effects, shared-input external uncertainty and the measured support of the deepest bin. Report observed results and evidence.

## 6. Paper figures and durable memory

Follow docs/paper_figure_style.md and the actual Xiao2025 figures. Update one final science figure set from the adopted master: coverage/time information; held-galaxy and QSO zero/scatter; QSO magnitude/colour distributions and strict comparisons; S82/GPS1+ PM/recovery; a well-supported DCR mechanism panel; mode-resolved error information.

For the coloured sky scatter maps: RA=270 degrees centred, RA decreasing to the right, seam at 90 degrees; use the established Mollweide implementation matching the 2025 paper's visual geometry. Actual statistic-cell centres, small fixed opaque circles, white gaps/background, a thin purple Galactic plane, light dashed grid, horizontal colour bar with units, and fixed shared colour limits. Show missing support as blank. Preserve actual HEALPix indexing, N thresholds and area accounting.

Use real 2D distributions with binned median/scatter for QSO and S82, following the stored Fig. 8/Fig. 10 templates. Save PDF and >=300 dpi PNG with a manifest giving selection, denominator, physical groups, model and uncertainty meaning. Sparse five-night VR results and a handful of coefficients belong in the evidence table. Counts, budgets and processing status remain text/tables. Reuse completed colour-purity evidence without regenerating it.

## 7. Resource execution and completion

Authorized ceiling remains 40 billed CPU node-hours. At the audited head actual cumulative use is 23.3180186632, leaving 16.6819813368, including at least 2 for final identity closure, science aggregation and readback. Reconcile live parent-allocation accounting first. Count failed/timeout jobs and avoid double-counting steps.

The proposed +7 hours is an unapproved planning extension. Its 21.860-hour comparator used the historical 85.86-million-source fit and 44 draws; the widened source/identity workload requires actual measurement.

Use the first sparse, dense and high-cadence production partitions as retained outputs to measure wall time, billed allocation, I/O, peak memory and identity-closure cost. Include reference/draw cost and delivery reserve in the remaining forecast. Continue these same partitions within the authorized ceiling. Successful outputs are resumed by their actual signature.

If a priced complete run exceeds the remaining ceiling, finish the already authorized reusable work and prepare one concrete request stating completed fraction, remaining partitions, measured throughput, total additional billed hours and what that completes. Explain that the existing 40-hour authorization is the source of the stop. Do not reinterpret the proposed 47-hour cap as permission.

Final delivery consists of the one queryable master product, its method/selection/model manifest, full scientific report answering the user's questions, paper figures, aggregate evidence, actual cost, reproducible commands and updated AGENTS/PROJECT_CONTEXT/PLAN/WORKLOG. Summarize what scientific claims the final evidence supports. Routine code fixes and intermediate diagnostics are completed inside this stage.
