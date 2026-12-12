# Manuscript and evidence record

## Writing ownership

[manuscript.md](manuscript.md) is the assistant-authored first scientific draft, about 4,700 words including tables and references. It contains the Abstract, Introduction, Data, Methods, calibration tests, measured Results, Discussion and Conclusions. It is anchored to science commit **f4aaecac9132249feac98791d3d1bb8593521cc4**, 12 December 2026.

**The assistant writes and revises the paper, including its interpretation and final captions. Codex supplies data processing, validation, factual tables, figures and a numerical change manifest. Codex must not write or edit manuscript prose.**

The working title is *Galaxy-referenced Multi-epoch Proper Motions from SDSS and the NOIRLab Source Catalog*. Author list, affiliations, corresponding-author details and acknowledgements will be supplied by the authors. No author or funding information has been inferred.

The first target is **AJ**, with **ApJS** an alternative for a longer reference-catalogue presentation. This choice follows the [official AAS scope statements](https://journals.aas.org/scope-statements/). A separate major astrophysical application is optional scientific work.

## Fixed scientific story

The central contribution combines individual-epoch, galaxy-referenced motion fitting; a broad morphology-neutral parent; covariance and observing-support information; and motion-aware identity recovery in one main catalogue. The strongest precision statement is the controlled joint multi-epoch QSO comparison. The measured source-class/spatial offsets, the faint NSC-only behaviour and the selection limits accompany that statement.

Current numbers:
- 902,927,408 parent rows, 518,650,953 finite PMs.
- 263,366,746 joint multi-epoch rows; 12,779.81 deg² of corresponding observing support.
- 254,942 adopted motion changes, principally fragment mergers.
- 8.5%, 14.5%, 10.3% same-QSO P68 gains versus Xiao2025 at r=21–22, 22–23, 23–23.5.
- North QSO medians −0.715, −0.613, −0.585 mas/yr in those joint samples.
- C0 adopted. The completed trial DCR test has a positive mean zero-point response; its faint-bin +0.273 mas/yr upper deterioration bound exceeds the registered +0.10 limit.
- The SDSS zenith-directed magnitude candidate lacks independent positional support.

## Evidence mapping

All linked science files below refer to the immutable release.

| Draft material | Evidence |
|---|---|
| Counts, modes, unknown r, motion adoption | [release receipt](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/results/summary/v28_release.json), [science report](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md) |
| Same-QSO precision, north offsets, tails, mode dependence | [same-master science tables](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/v28_same_master_science_tables.md) |
| C0 equations, selection, uncertainty propagation | [production kernel](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/src/deep_pm/production_targets_v27.py), [method/sample inventory](../docs/current_method_and_samples.md) |
| DCR endpoint and magnitude scope | [calibration report](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md), [magnitude protocol](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/docs/residual_magnitude_test_v28.md) |
| HPM acceptance, aliases and epoch access | [membership protocol](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/docs/motion_acceptance_v28.md), [adoption implementation](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/src/deep_pm/motion_adoption_v28.py) |
| Faint-star position and vector statistics | [faint-motion aggregates](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/results/summary/v28_faint_motion.json), [science tables](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/v28_same_master_science_tables.md) |
| Figures and exact plotted populations | [figure-source manifest](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/figures/v28_production/figure_sources.json) |
| Current interpretation and bounded remaining work | [scientific review](../reports/review_v28_20261212.md), [publication-completion task](../docs/next_stage_v28_publication.md) |

## Main figure sequence and draft caption requirements

The final manuscript should use about six coherent figure groups. Existing scientifically useful panels can be reused.

1. **Observing footprint and time baseline.** Use the actual joint opportunity panel from [finite_motion_baseline.pdf](../figures/v28_production/finite_motion_baseline.pdf); replace its full-parent J2015.5 baseline panel with a joint-multi-epoch map inside actual observing support. Caption: actual geometric support, mode, statistic and threshold. Keep formal-extrapolation sky maps as diagnostics.
2. **QSO precision and controlled comparison.** [qso_magnitude_pm.pdf](../figures/v28_production/qso_magnitude_pm.pdf) and [qso_same_object_improvement.pdf](../figures/v28_production/qso_same_object_improvement.pdf). Caption: source observed r, exact mode and common identities, P68 measured from zero, NMAD definition, tail definition, NSIDE=32 and ≥30 common objects where relevant. Define improvement as 100[1−P68(new)/P68(reference)]; the Xiao and NSC columns have separate colour scales.
3. **Frame accuracy across source classes.** [held_galaxy_zero_scatter.pdf](../figures/v28_production/held_galaxy_zero_scatter.pdf) with [qso_zero_scatter_22_22p5.pdf](../figures/v28_production/qso_zero_scatter_22_22p5.pdf). Caption: galaxies excluded from reference training, ≥30 objects and ≥5 dominant groups, same-quantity colour limits, median versus NMAD, and equal-cell versus object-weighted summaries.
4. **Faint stellar comparison.** [hlc_pm.pdf](../figures/v28_production/hlc_pm.pdf) plus a supported recovery/residual panel. Caption: external magnitude, opportunity definition, uniqueness, residual direction, external errors and shared SDSS covariance. The uncertainty-aware readout is part of the final Codex stage.
5. **Motion-aware identity recovery.** [ground_motion_trajectories.pdf](../figures/v28_production/ground_motion_trajectories.pdf) plus a supported continuous recovery representation from the retained held sample. Caption: actual measured epochs, adopted membership, held opportunity and confidence intervals. Rare fastest-bin limits belong in a table.
6. **Residual calibration mechanism, if it adds information.** [held_galaxy_magnitude_residual.pdf](../figures/v28_production/held_galaxy_magnitude_residual.pdf). Caption: instrument/filter, physical zenith, group centring, real residual distribution, and distinction between marginal trends and multivariable conditional slopes. The DCR paired endpoint can be a compact table.

The mode-dependent variance budget can remain a table or an additional figure if it sharpens the scientific interpretation. Full auxiliary figures can be supplementary material. Follow [the permanent figure standard](../docs/paper_figure_style.md).

## Items to resolve while the assistant revises the paper

- Receive one completed control-power experiment and update affected HPM counts, recovery tables and catalogue receipt if the fixed gate supports more amendments.
- Receive the native-quality opportunity readout and error-aware external-star comparison. Preserve the current results and distinguish changed definitions.
- Check the survey-aware residual morphology label. Revise numerical statements only if its correction changes a fitted grouping.
- Verify final schema against the actual main view, including PM names, covariance order/units, stable epoch access, aliases and null meanings.
- Finalize the improved footprint/baseline and HPM recovery panels using retained data.
- Confirm the precise citations and provenance of the spectral catalogue editions, including the retained DESI/Matterhorn input. Use its actual status and quality definition.
- Complete a concise description of software dependencies and the portable catalogue export. Assign public access, archive identifier and licence through the authors' release arrangement.
- Add authors, affiliations, survey/facility acknowledgements and funding. Then convert to the selected journal template and perform an integrated scientific/editorial pass.

No global calibration or all-source refit is a prerequisite for writing this draft. A future chromatic correction is a separate adoption decision, with its own production-frame and independent-source evidence. The assistant will incorporate the final factual handoff; Codex will leave manuscript prose to the assistant.
