# Adopted method and sample hierarchy — review of 2026-12-12

本轮已补齐 787 个旧试验来源，并按原规则得到 5,142 和 3,367 个留出 QSO 的配对值。SDSS/APO r 与 DECam g/r 的物理 DCR 候选未通过最暗档的绝对北向零点上界。独立 SDSS 扫描也未确认增加经验星等项。采用校准保持 C0。[配对端点与源类传递检验](../reports/experiment_A_v2.8_calibration_and_motion.md)

Science snapshot: b0ea1fc5f9ba93094310e4bc66386bb797c091de, branch experiment-a-v2.7-unified-main. This inventory describes the implemented, released model. Proposed work is in [the next-stage task](next_stage_20261212.md).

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
| Residual physical DCR | Candidate tested; base remains adopted | Separate scientific test remains incomplete at its PM endpoint |
| Generic colour-dependent position | No added term in adopted base | Residual may survive the group mean subtraction |
| Magnitude-dependent position | No added term in adopted base | Residual diagnostic required |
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
- The ordinary association uses a 1.0 arcsec static radius. The existing bounded-motion route supplements association. A 0.7 arcsec shared-epoch neighbour diagnostic does not by itself exclude every close pair.
- The parent inherits the detection and footprint limits of its input surveys and saved inputs.

Current master: 903,202,532 rows; 518,854,970 finite PM; 384,347,562 position/null-PM rows. Unknown r: 350,078,267 rows, including 93,709,044 finite PM, all in the NSC-only category. These numbers describe the current association and ownership solution. Systematic motion-aware association can merge previously separated tracks.

The finite-PM modes are 263,217,964 joint multi-epoch, 8,098,106 joint two-epoch, 241,978,087 NSC-only, and 5,560,813 SDSS-only. Subday finite slopes number 24,385,895. Preserve these in the parent with information/quality columns; precision statements must state the observing mode and time support.

Source: [complete closure](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/results/summary/v27_production_closure_complete_summary.json).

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

Final held-position slope point estimates improve for APO r and DECam g. All three group-resampled 95% intervals for the change in absolute slope cross zero. The PM experiment has 771/787 origin receipts and 74,670 model-fit records. The endpoint code selects paired base/DCR fits, joint multi-epoch mode, chromatic visits, QSO identity, held SDSS-run hash, and both r=21–22 and 22–23 bins. At least one endpoint bin is empty; the public receipt reports missing_faint_bin. The saved public partial readout does not identify the stage at which support disappears.

The scientifically useful next step is a denominator trace and completion of this saved experiment. The production decision is base; the final independent PM efficacy of this candidate remains unresolved.

Sources: [final DCR evidence](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/results/summary/v27_final_dcr_summary.json), [endpoint implementation](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/src/deep_pm/final_dcr_v27.py).

## 6. Evaluation populations

| Population | Role | Main independence/support condition |
|---|---|---|
| Held reference-like galaxies | Spatial zero point, scatter, error coverage | Physical identities excluded from reference training |
| Reliable spectroscopic QSO | Frame transfer, faint PM scatter, tails | Exclude direct training overlap and ambiguous associations; preserve spectral provenance |
| Strict three-catalogue QSO | Xiao2025/NSC comparison | Same physical objects with finite motions in all three |
| HLC and GPS1+ stars | Faint-star recovery and external residuals | Frozen actual observation opportunity, two-way uniqueness, competition and shifted controls |
| Motion challenges and suitable Gaia DR3 controls | Association recovery | Real detections/epoch opportunity; keep seeded and independent validation roles separate |
| Training-reference source rows | Released objects with a role flag | Excluded from independent zero-point validation |

There are 13,583,759 held galaxies with finite PM and 2,753,185 reliable spectral QSO matches, including 24,313 without source r. Supported galaxy maps have 1,261 NSIDE=16 cells, each with ≥30 objects and ≥5 dominant observing groups. Group-resampled map intervals and the synchronized source covariance answer related but different questions.

HLC/GPS1+ differences include external errors and shared-data covariance. Their opportunity-conditioned recovery fractions describe the adopted parent and matching protocol. Every comparison must state its magnitude definition, observing mode, and denominator.

## 7. Release dependencies

The 87.5 GB master DuckDB contains persistent views over origin Parquet inputs. Its database checksum alone does not make the release self-contained. The source Parquets, reference solutions, physical-membership/closure evidence, validation pairs, and manifests form its dependency closure. Some active inputs and runtime files remain in v2.4 and v2.6 directories.

Cleanup must follow actual dependencies and current user authorization, as specified in [the next-stage task](next_stage_20261212.md).
