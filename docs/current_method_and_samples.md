# v2.9 · 2026-12-13

唯一入口为 [chromatic_stage_v29.open_master](chromatic_release_v29.md)。主表保留原生坏标志修复、形态中性选择、C0 星系参考与同步协方差。额外颜色、二维星等和残余 DCR 只用于检验。主表更新来自相同物理源的高自行成员核对，包含旧修订及 3,843 条新修订。针对 23–23.5 等，主表模式混合与联合多历元共同样本的方向不同。

[标定决定和主表统计](../reports/experiment_A_v2.9_chromatic.md) · [科学图口径](../reports/v29_figure_facts.md)。下方为历史方法记录，其中 v2.8 的入口、统计及旧参考试验均保留以备比较。

# Adopted method and sample hierarchy — v2.8 review, 12 December 2026

本轮已补齐 787 个旧试验来源，并按原规则得到 5,142 和 3,367 个留出 QSO 的配对值。SDSS/APO r 与 DECam g/r 的物理 DCR 候选未通过最暗档的绝对北向零点上界。独立 SDSS 扫描也未确认增加经验星等项。采用校准保持 C0。[配对端点与源类传递检验](../reports/experiment_A_v2.8_calibration_and_motion.md)

The signed v2.8 release integrates accepted motion memberships with the complete b0ea1fc parent on branch experiment-a-v2.7-unified-main. Query the single master via [the adopted entry point](motion_acceptance_v28.md). Reproduction requires the [release receipt](../results/summary/v28_release.json) and its private dependencies.

## 1. Scientific measurement

The catalogue estimates a free, four-parameter ground-based state: two positions and two proper motions, reported at J2015.5 in ICRS with a full 4×4 covariance. The source fit uses SDSS DR17 r positions from actual physical runs and qualified NSC DR2 single-exposure positions in the available bands, with their actual observation times. The galaxy reference model treats reference galaxies as stationary and solves their positions together with two-component observing-group translations across complete connected components.

For an adopted source measurement, the implemented position is:

    tangent-plane(released position) − adopted observing-group translation.

The production context requires the adopted model to equal base. The base contains no added physical DCR coefficient, generic residual colour term, or magnitude-dependent positional correction. Survey calibrations already embedded in released positions remain present.

Sources: [production kernel](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/src/deep_pm/production_targets_v27.py), [selection policy](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/configs/target_selection_v27.toml), [adopted-model decision](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/results/summary/v27_production_model_decision_summary.json).

## 2. Position, association, and uncertainty operations

| Operation | Current treatment | Interpretation |
|---|---|---|
| Survey WCS | Inherited from released SDSS and NSC positions | Includes upstream astrometric calibration |
| Known bad native detections | Verified fatal flags removed; valid native uncertainties restored where an earlier normalized cache lost them | Data-quality repair |
| Reference zero points | Two-component SDSS run/camcol and NSC exposure offsets solved on connected galaxy graphs and subtracted | Observing-group mean positional-bias correction |
| Measurement uncertainty | Native east/north variances plus a 50 mas per-axis floor, added once; full projection Jacobians | Conditional random-error model |
| Source fit | Robust four-parameter position plus linear-PM fit | Suppresses individual outlier influence; preserves finite large measurement errors |
| Shared calibration uncertainty | 48 synchronized reference-object draws per component | Propagates common reference modes into source-state covariance |
| Reference gauge | Adopted NSC-group median convention and component conventions retained | Frame definition |
| Source identity | Physical detection membership, aliases, boundary competition, and unique ownership | Association/identity control |
| Residual physical DCR | Candidate tested; base remains adopted | 8,509 independent QSO; faint north zero-point upper bound +0.273 mas/yr exceeds the +0.10 limit |
| Generic colour-dependent position | No added term in adopted base | Residual may survive the group mean subtraction |
| Magnitude-dependent position | No added term in adopted base | Production-frame residuals measured; the specific SDSS r zenith-directed candidate lacks independent support |
| Additional detector-position surface | No added high-order field model | Uses survey WCS and adopted group translations |
| Seeing, blending, morphology-dependent centroid | Quality/diagnostic treatment; no explicit new correction | Class-dependent residuals remain possible |
| Parallax or acceleration | No term in the four-parameter source fit | Relevant to a subset of nearby/fast sources |
| Universal empirical error rescaling | None | Held galaxies and QSO have different conditional coverage |
| Training-source self-inclusion covariance | Explicit conditional approximation; omitted cross-covariance labelled | Training galaxies require separate uncertainty interpretation |

The term random-error correction should refer to uncertainty propagation or noise reduction by combining epochs. Random realization errors are not individually known offsets.

NSC chip astrometry is tied to Gaia DR2, propagated to the observation epoch. SDSS DR9+ includes its published colour/DCR treatment, including r−i in r. Gaia DR3 can provide bright-source consistency tests and motion proposals, with the upstream Gaia dependence recorded. Final source PMs remain free fits to ground positions.

Primary survey documentation: [NOIRLab NSC](https://datalab.noirlab.edu/data/nsc), [SDSS DR17 astrometry](https://www.sdss4.org/dr17/algorithms/astrometry/).

## 3. Full target parent

The source-selection policy is morphology-neutral.

- Use finite native coordinates and times, valid declinations, and positive finite native positional covariance.
- SDSS fatal conditions: EDGE, SATURATED, or the combination CR and INTERP_CENTER. NSC fatal mask: 252.
- Define source observed r from quality-valid physically associated photometry: median valid NSC r MAG_AUTO first, then median valid SDSS r modelMag.
- Retain sources with known observed r < 23.5. Retain unknown-r sources with an explicit missing-photometry reason.
- Photometric association is separate from membership in the astrometric fit. A photometric detection can define source r without being an adopted astrometric measurement.
- Require an adopted finite reference solution for a calibrated PM. Retain sources without sufficient information as position/status rows.
- At least two distinct times and a full-rank fit are required for a finite linear motion.
- Morphology, large valid positional errors, reference SE, photometric S/N, crowding, baseline, reference-training role, and historical quality are diagnostic columns rather than parent-sample cuts.
- The ordinary association uses a 1.0 arcsec static radius. Ground-only and independently labelled DR3-assisted proposals supplement the ordinary association. Accepted motion amendments have three-year support, held-year recovery and globally compatible detections. A 0.7 arcsec shared-epoch neighbour diagnostic does not by itself exclude every close pair.
- The parent inherits the detection and footprint limits of its input surveys and saved inputs.

The adopted master contains 902,927,408 rows, with 518,650,953 finite PMs and 384,276,455 position/null-PM rows. Its 350,052,263 unknown-r rows include 93,690,302 finite NSC-only PMs.

Finite modes are 263,366,746 joint multi-epoch, 8,092,187 joint two-epoch, 241,717,020 NSC-only and 5,475,000 SDSS-only. There are 24,378,148 finite subday fits and 5,674,424 formal reference-epoch positions outside the footprint. The observation-epoch access path, diagnostics and sample limits are in [the membership protocol](motion_acceptance_v28.md).

Prior parent provenance follows. Source: [complete closure](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/results/summary/v27_production_closure_complete_summary.json).

## 4. Galaxy sample defining the reference frame

Keep the galaxy classification and quality selection accepted by the user. The Pal 5 colour–colour purification branch is closed.

The implemented stricter reference selection includes:

- native positional error ≤200 mas per axis;
- NSC object identity, measurement magnitude 15–23, and median r CLASS_STAR ≤0.85;
- SDSS TYPE=3, NCHILD=0, 16<r<22, and r error ≤0.15 mag;
- isolation ≥1.2 arcsec and a cross-survey association radius ≤0.5 arcsec;
- the existing Gaia/spectroscopic veto;
- a fixed physical-identity hash holdout, approximately 30%;
- existing reference-graph support requirements, including ≥10 references per observing group and ≥2 groups per retained reference.

Endpoint inclusivity follows the implementation. The numbers above summarize the recorded reference definition; do not create a fresh selection implementation from prose.

The repaired main component has 31,646,415 training identities, 609,329,132 measurements, and 166,106 observing groups. It removed 376,257 verified bad measurements, with 1,912 further measurement exits after support loss. Three repaired small components bring the adopted frame to four components and 166,458 groups, each with 48 synchronized draws. The main-table training-role count is 31,687,616 and uses final source identities; it has a different denominator from the main-component input count.

Sources: [reference and scientific report](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/reports/experiment_A_v2.7_integrated_production.md), [schema and role semantics](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/docs/main_table_layout_v27.md).

## 5. DCR training and validation subsets

The saved final experiment is anchored to the older v2.4 C0 reference with subset native-quality adjustments. The completed production master uses the newly rebuilt full reference. Any adoption requires a check against that actual production reference and its adopted members.

The final candidate has three instrument/filter terms: SDSS/APO r and DECam g/r. It uses actual epoch/site geometry and observed colours:

    displacement = coefficient[instrument, band] × (observed colour − reference colour)
                   × tan(zenith distance) × projected zenith direction.

APO r uses observed r−i. DECam g/r use the verified available observed SDSS g−i proxy. The additional SDSS term models the residual in released positions after upstream calibration.

Its calibration subset is much narrower than the full reference graph: main-component support; native quality; colour and colour-covariance availability; object and physical observing-group holdouts; the legacy reference-SE ≤12 mas condition; cos(z)>0.2; the training colour 1st–99th percentile domain; minimum identities/conditions per coefficient. The recorded fit used 7,401 training reference identities and 197,405 measurements, with 6,701 colour-covariance identities.

The ≤12 mas condition belongs to this experiment's calibration support. It is not a universal full-target cut or the definition of all C0 reference galaxies.

Held-position slope point estimates improve for APO r and DECam g. All three group-resampled 95% intervals for the change in absolute position slope cross zero. The recovered signed experiment contains all 787 origins. Two independent source-r bins contribute 5,142 and 3,367 QSO. Their mean change in absolute north PM zero point is −0.293 mas/yr. The faint-bin upper bound is +0.273 mas/yr. This exceeds the registered +0.10 tolerance. The separate APO r magnitude test also lacks independent support; see the [scientific decision](../reports/experiment_A_v2.8_calibration_and_motion.md).

## 6. Evaluation populations

| Population | Role | Main independence/support condition |
|---|---|---|
| Held reference-like galaxies | Spatial zero point, scatter, error coverage | Physical identities excluded from reference training |
| Reliable spectroscopic QSO | Frame transfer, faint PM scatter, tails | Exclude direct training overlap and ambiguous associations; preserve spectral provenance |
| Strict three-catalogue QSO | Xiao2025/NSC comparison | Same physical objects with finite motions in all three |
| HLC and GPS1+ stars | Faint-star recovery and external residuals | Frozen actual observation opportunity, two-way uniqueness, competition and shifted controls |
| Motion challenges and suitable Gaia DR3 controls | Association recovery | Real detections/epoch opportunity; keep seeded and independent validation roles separate |
| Training-reference source rows | Released objects with a role flag | Excluded from independent zero-point validation |

There are 13,583,730 held galaxies with finite PM and 2,753,187 reliable spectral QSO matches, including 24,312 without source r. Supported galaxy maps have 1,261 NSIDE=16 cells, each with ≥30 objects and ≥5 dominant observing groups. Group-resampled map intervals and the synchronized source covariance answer related but different questions.

HLC/GPS1+ differences include external errors and shared-data covariance. Their opportunity-conditioned recovery fractions describe the adopted parent and matching protocol. Every comparison must state its magnitude definition, observing mode, and denominator.

## 7. Release dependencies

The 87.5 GB master DuckDB contains persistent views over origin Parquet inputs. Its database checksum alone does not make the release self-contained. The source Parquets, reference solutions, physical-membership/closure evidence, validation pairs, and manifests form its dependency closure. Some active inputs and runtime files remain in v2.4 and v2.6 directories.

Cleanup must follow actual dependencies and current user authorization, as specified in [the current publication-completion task](next_stage_v28_publication.md).


## 8. Publication-review clarifications

The complete scientific interpretation is in [the v2.8 review](../reports/review_v28_20261212.md). The assistant-authored manuscript is [here](../paper/manuscript.md).

- The DCR experiment's r=22–23 north-zero upper bound +0.273 mas/yr exceeds the +0.10 criterion. Its median improves and its scatter/tail guards pass. Keep trial-frame and final production-frame medians separate.
- The extra magnitude model is SDSS r displacement parallel to the zenith. Production-frame galaxy diagnostics show other conditional magnitude dependences; that specific non-adoption result does not remove their scientific relevance.
- The residual diagnostic uses mixed native morphology semantics: SDSS TYPE and NSC CLASS_STAR. A survey-aware label is required before morphology-conditioned interpretation. The C0 reference/source catalogue is separate from that diagnostic label.
- The bright HPM denominator currently describes searchable detections. Give its native-fit-eligible subset separately while retaining the original old/new comparison.
- Faint external fixed-vector agreement currently excludes external PM uncertainties from its statistic. Rejoin retained HLC/GPS1+ errors/modes for error-aware interpretation, retaining shared-SDSS covariance qualifications.
- One main master remains. HPM restrictions govern proposed association amendments; they do not impose a new global speed, three-year or morphology cut on every source.
- Ordinary matches retain any finite rank-supported slope. Observed-epoch access is available through the membership/epoch API. The full master stores the standard reference epoch; no population-wide stable-pivot-coordinate column is claimed.
