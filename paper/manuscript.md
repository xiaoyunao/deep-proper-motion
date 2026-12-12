# Galaxy-referenced Multi-epoch Proper Motions from SDSS and the NOIRLab Source Catalog

**First scientific manuscript draft — 12 December 2026.** Results are anchored to science commit **f4aaecac9132249feac98791d3d1bb8593521cc4**. The assistant owns this manuscript. Author information, final figure numbering, archive details and the bounded publication-completion readout are tracked in [the editorial record](README.md).

## Abstract

We construct a galaxy-referenced proper-motion catalogue from individual SDSS \(r\)-band observations and NOIRLab Source Catalog DR2 single-exposure astrometry. A connected reference solution determines two-component offsets for SDSS run/camcol groups and NSC exposures. We fit source positions and linear motions using actual observation times, native positional uncertainties, a 50 mas positional floor, and synchronized reference realizations. The morphology-neutral parent contains 902,927,408 records, including 518,650,953 finite motions. Joint multi-epoch solutions account for 263,366,746 records, with an observational support area of 12,779.81 deg². On identical spectroscopic quasars, the joint multi-epoch radial \(P_{68}\) is 7.06, 10.67 and 14.30 mas yr\(^{-1}\) at \(r=21\)–22, 22–23 and 23–23.5, improving by 8.5%, 14.5% and 10.3% over Xiao et al. (2025). Corresponding per-component robust scatters are approximately 4.3, 6.5 and 8.7 mas yr\(^{-1}\). Residual north-component medians are \(-0.71\), \(-0.61\) and \(-0.59\) mas yr\(^{-1}\). Motion-aware association incorporates 254,942 updated solutions, predominantly mergers of fragmented tracks; independent bright-source recovery at 100–300 mas yr\(^{-1}\) rises from 7.26% to 62.14% on a fixed searchable-opportunity sample. Tests of residual differential chromatic refraction show a conditional zero-point improvement, with insufficient faint-bin confidence for adoption under the registered criterion. The adopted catalogue uses the achromatic galaxy reference. Independent galaxies, quasars and Stripe 82 stars quantify the dependence of performance on observing mode, temporal support and source class. The catalogue provides a broad parent with explicit measurement and selection information for studies of faint-source kinematics.

## 1. Introduction

Proper motions supply the transverse component of stellar kinematics and help connect the spatial structures of the Milky Way to their dynamical histories. Their scientific value depends on the precision of individual measurements, the reference frame of population averages, and the probability that a moving source remains associated across epochs. These requirements become particularly demanding for faint sources: positional noise grows, source classification becomes less reliable, and a long time separation can turn a genuine moving object into several catalogue identities.

Gaia provides an exceptionally useful astrometric reference and bright-source comparison sample ([Gaia Collaboration et al. 2023](https://doi.org/10.1051/0004-6361/202243940)). Ground-based imaging adds a different combination of depth, angular coverage and time baseline. Existing examples include the repeated Stripe 82 measurements of [Bramich et al. (2008)](https://doi.org/10.1111/j.1365-2966.2008.13053.x) and the multi-survey GPS1+ catalogue of [Tian et al. (2020)](https://doi.org/10.3847/1538-4365/ab8d27). These data also provide valuable external comparisons, subject to their measurement uncertainties and shared input observations.

[Xiao et al. (2025)](https://doi.org/10.3847/1538-3881/adb72c) combined SDSS and DESI imaging to derive motions for 223.7 million sources without Gaia proper motions over 12,589 deg². Their two-epoch analysis used a typical baseline of approximately 13 yr and treated spatial, colour and magnitude dependence. That study supplies a direct benchmark for the present work. Comparisons here use the same objects within each stated magnitude and observing-mode selection, so that a change in the catalogue population does not masquerade as improved precision.

The NOIRLab Source Catalog DR2, described by [Nidever et al. (2021)](https://doi.org/10.3847/1538-3881/abd6e1), supplies individual measurements from a large collection of exposures. Combined with physically distinct SDSS scans, these measurements allow source motion to be fitted to its actual time sampling. Multiple epochs can reduce random errors, identify inconsistent detections, and support motion-aware recovery of fragmented associations. Their usefulness also depends on treating common calibration errors: many sources share an exposure or scan, and additional measurements within one group do not create independent information about its astrometric offset.

We address three connected questions. First, how much precision can individual SDSS and NSC epochs deliver relative to existing catalogues on a controlled faint-source sample? Second, how reliably can a single broad catalogue retain moving objects while preserving transparent source identities and uncertainties? Third, which residual calibration effects limit the transfer of a galaxy-defined frame to quasars and stars?

The resulting catalogue retains a broad source population and carries the information needed for application-specific selection. A galaxy subset defines the reference frame; separate held galaxies and spectroscopic quasars measure its behaviour. We evaluate a physically directed chromatic-refraction model and a restricted magnitude-dependent model using independent observing groups. The measured outcomes determine the adopted calibration and the scope of the scientific claims.

## 2. Observations and sample definitions

### 2.1. Input astrometry and observing footprint

The SDSS input uses released \(r\)-band positions from actual physical observing runs in the DR17 archive ([Abdurro'uf et al. 2022](https://doi.org/10.3847/1538-4365/ac4414)). The NSC input uses qualified single-exposure DR2 measurements in the available passbands. Measurements retain their physical exposure or scan identities and actual observation times; times entering the motion fits use the recorded TT convention.

These coordinates inherit their survey calibrations. NSC chip astrometry is calibrated against Gaia DR2 positions propagated to the exposure epoch ([NOIRLab NSC documentation](https://datalab.noirlab.edu/data/nsc)). SDSS has its own astrometric solution and published chromatic-refraction treatment, including an \(r-i\) dependence for \(r\)-band astrometry ([Pier et al. 2003](https://doi.org/10.1086/346138); [SDSS DR17 astrometry documentation](https://www.sdss4.org/dr17/algorithms/astrometry/)). Consequently, comparison to Gaia includes an upstream reference-frame connection. Our source motions are free fits to ground-based positions.

The processing covers 18,110 registered acquisition regions. Intersecting actual survey coverage, calibrated observing groups and temporal support gives 12,821.13 deg² of joint motion opportunity, of which 12,779.81 deg² supports the joint multi-epoch mode. These areas describe observing geometry. Magnitude-dependent detection completeness and motion-dependent association recovery require their own denominators.

### 2.2. The full source parent

The parent selection is morphology-neutral. We require valid native coordinates, times and positive finite positional errors, and remove verified fatal measurements. The SDSS fatal conditions are EDGE, SATURATED, or the joint occurrence of CR and INTERP_CENTER; the NSC fatal bit mask is 252. Source observed \(r\) is defined using the median valid associated NSC \(r\)-band MAG_AUTO, with SDSS \(r\)-band modelMag as the fallback. Sources with known \(r<23.5\) are retained. Sources lacking valid \(r\) remain with an explicit photometric status.

Photometric membership and astrometric membership have distinct roles. A physically associated photometric measurement can determine source \(r\) without contributing to the adopted position fit. Large finite positional errors enter the weighted fit. Morphology, temporal support, reference role, crowding and association diagnostics remain source properties.

A finite four-parameter motion requires at least two distinct times and a full-rank fit. Sources with insufficient information retain position or null-motion records and a reason code. The input surveys' detection limits and saved acquisition coverage remain part of the parent selection function.

### 2.3. Reference and evaluation samples

The reference galaxies have stricter requirements than the target parent. These include native positional uncertainties no greater than 200 mas in either component, NSC measurement magnitudes between 15 and 23, and median NSC \(r\)-band CLASS_STAR no greater than 0.85. The SDSS criteria include TYPE=3, NCHILD=0, \(16<r<22\), and \(r\)-band uncertainty no greater than 0.15 mag. Isolation of at least 1.2 arcsec, cross-survey association within 0.5 arcsec, and the adopted Gaia and spectroscopic vetoes further define the sample. Exact endpoint conventions follow the versioned implementation.

Approximately 30% of physical reference identities are held out by a fixed hash. Reference groups require at least ten retained objects, and retained reference identities require at least two observing groups. The largest adopted component contains 31,646,415 training identities and 609,329,132 measurements. Four connected components together contain 166,458 observing groups. The accepted reference selection is held fixed throughout this release.

| Population | Scientific role | Relation to the parent |
|---|---|---|
| All retained sources | Position and proper-motion measurement | Morphology-neutral magnitude and native-quality policy |
| Training galaxies | Solve observing-group offsets | Strict photometric, astrometric and association requirements |
| Held galaxies | Spatial zero point, scatter and uncertainty coverage | Physical identities excluded from reference training |
| Spectroscopic quasars | Frame transfer, faint scatter and tails | Reliable identities, unique association, direct training overlap excluded |
| HLC and GPS1+ stars | Stellar identity recovery and external PM comparison | Frozen opportunities and matching rules, external errors retained |
| Held Gaia DR3 sources | Bright motion-association validation | Identity partition disjoint from Gaia-seeded proposals |

The reliable spectroscopic evaluation contains 2,753,187 QSO matches, including 24,312 without source \(r\). The retained spectral inputs include SDSS and DESI/Matterhorn provenance. Independent galaxy evaluation contains 13,583,730 finite-motion identities. Faint stellar comparisons use the existing Stripe 82 HLC and GPS1+ samples. Their differences from our catalogue contain both measurement errors and contributions from shared survey data.

## 3. Astrometric method

### 3.1. Connected galaxy reference

Within each connected reference component, we solve stationary galaxy positions together with two-dimensional observing-group offsets. The groups correspond to SDSS run/camcol combinations and NSC exposures. For projected released position \(\boldsymbol y_{ij}\), the adopted corrected position is

\[
\boldsymbol u_{ij}
=
\boldsymbol y_{ij}-\widehat{\boldsymbol b}_{g(j)},
\]

where \(\widehat{\boldsymbol b}_{g(j)}\) is the corresponding group offset. The adopted gauge uses the recorded NSC-group median convention. We refer to this quality-repaired achromatic reference as C0.

The group offsets remove the fitted mean displacement of the reference galaxies in each observing group. A component that varies with source colour, magnitude, morphology or detector location can remain relative to that mean. Survey-level optical and atmospheric corrections already present in the released coordinates are inherited.

### 3.2. Source state and covariance

We fit

\[
\boldsymbol u_{ij}
=
\boldsymbol p_{i,0}
+
\boldsymbol\mu_i(t_{ij}-t_0)
+
\boldsymbol\epsilon_{ij},
\qquad t_0={\rm J2015.5}.
\]

Robust weights reduce the influence of discrepant measurements. Before projection, native east/north variances and a per-axis floor \(s_0=50\) mas define the positional covariance. With projection Jacobian \(\boldsymbol J_{ij}\),

\[
\boldsymbol C_{ij}
=
\boldsymbol J_{ij}
\left[
\begin{pmatrix}
\sigma_{\alpha *,ij}^{2}&0\\
0&\sigma_{\delta,ij}^{2}
\end{pmatrix}
+
s_0^2\boldsymbol I
\right]
\boldsymbol J_{ij}^{\mathsf T}.
\]

The floor is added once. It represents a conditional noise allowance. The full covariance transformation to ICRS retains position–motion cross terms and the derivatives relating the tangent-plane state to the final coordinate convention.

Reference uncertainty is propagated using 48 synchronized reference-object realizations per component. The influence matrix of a fitted source maps each reference realization into a source-state response. The centred sample covariance of these responses is added to the conditional fit covariance. Synchronization preserves common reference modes across a source's observations. Those modes can also correlate different sources.

The internal state ordering is position-east, motion-east, position-north, motion-north; position units are mas and motion units are mas yr\(^{-1}\) for covariance interpretation. The exact catalogue field names and coordinate-unit representation are defined by the released schema. The statistical covariance is conditional on the adopted memberships, reference model and fit weights. For sources directly used to train the reference, the measurement–reference self-inclusion cross-covariance is omitted and this approximation is recorded. Held-source empirical tests provide complementary information about the uncertainty model.

The fitted state contains linear motion. Parallax and acceleration are outside its parameterization. Nearby or rapid sources therefore require attention to seasonal sampling and the catalogue's corresponding diagnostic flags.

### 3.3. Ordinary and motion-aware association

The ordinary association uses a 1.0 arcsec static radius. Motion-aware proposals supplement it using the same C0 positions and uncertainty convention.

Ground proposals require \(50\leq\mu\leq2,000\) mas yr\(^{-1}\), a baseline of at least 0.8 yr, either two SDSS runs or three NSC nights, two-dimensional motion significance of at least five, and component PM uncertainties no greater than 100 mas yr\(^{-1}\). Gaia DR3 provides a separately labelled proposal route with \(G<20\), RUWE below 1.4 and component PM uncertainties below 2 mas yr\(^{-1}\). A fixed identity partition separates Gaia-seeded sources from its independent validation objects.

Proposals are propagated to the actual detection epochs, including position–motion covariance. Searches use spherical geometry and retain competing detections. Candidate links require a two-dimensional prediction statistic no greater than 16. Within an exposure, the preferred detection must differ from the next candidate by at least nine in this statistic.

Accepted changes require at least four valid measurements, both surveys, three distinct calendar years and an independently predicted year. For ground proposals, the held year contributes no measurement to the original seed state. A fit excluding that year must predict its detections with maximum two-dimensional statistic no greater than 9.21, with reference uncertainty included. Every adopted detection of each touched earlier source must be retained. Competing tracks sharing detections are resolved before adoption.

Shifted-position and year-incoherent controls evaluate the specified false-association mechanisms. The release uses a fixed one-in-sixteen control sample and a 1% upper-bound adoption criterion by route and fitted-speed interval. All adopted source states are freely fitted to the ground positions. Changes enter the same main catalogue, with prior identities retained as aliases.

## 4. Tests of residual calibration

### 4.1. Differential chromatic refraction

We tested an additional residual DCR model,

\[
\Delta\boldsymbol\theta_{ij}
=
k_{I,b}(c_i-c_{0,I,b})
\tan z_{ij}\,
\widehat{\boldsymbol z}_{ij}.
\]

Here \(I,b\) identify instrument and band, \(c_i\) is observed colour, \(z_{ij}\) is the actual zenith distance, and \(\widehat{\boldsymbol z}_{ij}\) is the projected zenith direction. The candidate contains SDSS/APO \(r\) and DECam \(g/r\) terms. SDSS uses observed \(r-i\); the DECam terms use the verified observed SDSS \(g-i\) proxy. The SDSS term describes chromatic dependence remaining after its upstream calibration.

This registered experiment uses a frozen earlier C0 reference with its recorded native-quality adjustments. Its paired result applies to that trial frame. The final production reference was rebuilt subsequently. The experiment preserves the registered identities, physical-run folds, models and criteria. Its 787 origins are fully accounted for, producing paired model fits for 113,008 eligible identities. The independent QSO endpoint contains 5,142 objects at \(21\leq r<22\) and 3,367 at \(22\leq r<23\), spanning 106 physical SDSS runs.

Uncertainties use 800 paired physical-run bootstrap realizations. Adoption requires an equally weighted reduction of at least 0.10 mas yr\(^{-1}\) in absolute north median with a negative upper confidence bound. Each bin must also satisfy the registered limits on component-zero-point deterioration, scatter and tails.

| Trial QSO bin | Number | C0 north median | DCR north median | Change in absolute north median | Upper bound on that change |
|---|---:|---:|---:|---:|---:|
| \(21\leq r<22\) | 5,142 | −0.419 | −0.104 | −0.315 | −0.209 |
| \(22\leq r<23\) | 3,367 | −0.317 | +0.047 | −0.270 | +0.273 |

All motion quantities are mas yr\(^{-1}\); upper bounds are the registered 97.5th percentiles. The equally weighted reduction in absolute north median is 0.293 mas yr\(^{-1}\). Radial \(P_{68}\) changes from 5.405 to 5.310 and from 7.409 to 7.440 mas yr\(^{-1}\), respectively. The scatter and tail criteria pass. The faint-bin zero-point upper bound exceeds the allowed +0.10 mas yr\(^{-1}\), so C0 remains adopted.

The result identifies a chromatic response and the limits of its demonstrated transfer. Future production-frame adoption requires validation against the actual production reference, along with adequate independent-run support in the faint bin.

### 4.2. Magnitude and source-class dependence

Using the production reference, we predict held-night galaxy positions from other nights and examine residuals parallel and perpendicular to the actual zenith. Multivariable diagnostics include observing group, colour, colour multiplied by \(\tan z\), per-visit band magnitude and seeing. The held parallel magnitude coefficients are \(-1.97\pm0.87\), \(+6.21\pm1.00\), \(-3.07\pm0.85\) and \(-0.53\pm0.51\) mas mag\(^{-1}\) for APO \(r\), DECam \(g\), \(r\) and \(i\), respectively. These coefficients describe conditional galaxy residuals. Marginal magnitude trends can differ because the predictors covary.

A separately registered candidate adds an SDSS \(r\) term of the form

\[
\Delta\boldsymbol u=b(m-m_0)\widehat{\boldsymbol z}.
\]

Disjoint physical identities and observing runs provide training and independent samples. Parallel slopes are \(-5.00\pm1.78\) and \(-1.79\pm0.92\) mas mag\(^{-1}\), respectively. The independent interval includes zero, and the registered directional evidence is insufficient. The samples have a 95th-percentile magnitude near \(r=21.94\), which also bounds direct faint-end support. This specific candidate stops at the positional-validation stage. The adopted model contains no additional magnitude term.

A local QSO–galaxy transfer comparison retains 48 QSO visits after requiring matched observing conditions, colours, magnitudes and nearby held galaxies. Its APO \(r\) subset contains 40 QSO and 46 visits across 19 nights. The median parallel offset is approximately +49 mas, with a night-resampled 16th–84th percentile range of approximately −7 to +97 mas. The limited independent support leaves source-class transfer uncertain. Broad-band colour alone may incompletely describe atmospheric response across galaxies and quasars with different spectra; morphology and wavelength-dependent centroids provide additional possible contributions.

## 5. Catalogue properties and validation

### 5.1. Counts and observing modes

The catalogue contains 902,927,408 source records, with 518,650,953 finite motions and 384,276,455 position or null-motion records.

| Finite-motion mode | Number |
|---|---:|
| Joint multi-epoch | 263,366,746 |
| Joint two-epoch | 8,092,187 |
| NSC only | 241,717,020 |
| SDSS only | 5,475,000 |
| Total | 518,650,953 |

There are 350,052,263 unknown-\(r\) records, including 93,690,302 finite motions. Extended sources remain part of the parent. The finite count therefore describes measured source motions under the stated policy.

The motion update inserts 254,942 adopted solutions: 249,264 mergers of earlier identities, 5,630 single-identity replacements and 48 records without an earlier predecessor. It replaces 530,066 earlier identities and increases joint multi-epoch solutions by 148,782. The lower total row count follows from joining fragmented associations. Unchanged source solutions are reused.

### 5.2. Matched-quasar precision

For zero-motion quasars, we define radial \(P_{68}\) as the 68th percentile of \(\sqrt{\mu_{\alpha *}^2+\mu_\delta^2}\), measured about zero. It includes the zero-point contribution. We also report component medians, NMAD \(=1.4826\,{\rm median}|x-{\rm median}(x)|\), and the fraction beyond 20 mas yr\(^{-1}\).

The strict comparison requires the same physical QSO identities with finite motions in our catalogue, Xiao et al. (2025) and NSC DR2. For the joint multi-epoch subset:

| Source \(r\) | Number | Our \(P_{68}\) | Xiao2025 \(P_{68}\) | NSC \(P_{68}\) | Gain relative to Xiao2025 |
|---|---:|---:|---:|---:|---:|
| 21–22 | 836,054 | 7.06 | 7.71 | 36.35 | 8.5% |
| 22–23 | 496,144 | 10.67 | 12.49 | 47.24 | 14.5% |
| 23–23.5 | 43,593 | 14.30 | 15.95 | 82.72 | 10.3% |

Units are mas yr\(^{-1}\). Per-component east/north NMADs are 4.31/4.37, 6.51/6.50 and 8.72/8.72 mas yr\(^{-1}\). Tail fractions above 20 mas yr\(^{-1}\) are 1.86%, 7.64% and 15.95%, compared with 3.23%, 12.26% and 20.71% in Xiao et al. (2025).

The north medians of the same objects are \(-0.715\), \(-0.613\) and \(-0.585\) mas yr\(^{-1}\). Xiao et al. (2025) gives \(+0.326\), \(+0.314\) and \(+0.455\) mas yr\(^{-1}\). The precision gain accompanies a larger absolute north-component offset in each bin.

Mode selection matters especially at the faint limit. Combining all modes at \(r=23\)–23.5 gives \(P_{68}=21.48\) mas yr\(^{-1}\), compared with 17.32 in Xiao et al. (2025). The 18,841 common NSC-only quasars in this bin give 73.91 and 20.79 mas yr\(^{-1}\), respectively. In the full finite parent at these magnitudes, 45,225,934 sources have NSC-only motions and 8,210,257 have joint multi-epoch motions. Scientific samples require an explicit observing-mode and temporal-support definition.

### 5.3. Spatial accuracy and uncertainty coverage

At NSIDE=16, 1,261 galaxy sky cells contain at least 30 held objects and five dominant observing groups. Giving cells equal weight, the medians of local east/north zero points are \(-0.018/+0.071\) mas yr\(^{-1}\). The 90th percentiles of absolute local zero points are 0.843/0.702 mas yr\(^{-1}\), and median local NMADs are 5.66/5.62 mas yr\(^{-1}\). Median nominal \(1\sigma\) coverages are 65.7%/65.6%.

For quasars at \(r=22\)–22.5, 1,040 supported cells give median local zero points of \(-0.286/-0.512\) mas yr\(^{-1}\), with 90th percentiles of absolute local zero points of 1.39/1.95 mas yr\(^{-1}\). These equal-cell spatial summaries differ from object-weighted medians in the broad magnitude bins. The contrast between galaxies and quasars demonstrates the importance of source class and observing conditions when transferring the reference frame.

### 5.4. Motion-association recovery

Independent bright-source evaluation uses 402,911 held Gaia DR3 objects. Of these, 275,079 have distinguishable searchable ground detections in both surveys and at least three calendar years. Recovery requires a unique ground source containing at least 80% of those detections, the same survey/year support, and a vector difference within \(\max[10\ {\rm mas\,yr^{-1}},0.15\mu_{\rm DR3}]\).

| Gaia reference speed, mas yr\(^{-1}\) | Opportunities | Previous recovery | Adopted recovery |
|---|---:|---:|---:|
| 50–100 | 231,245 | 159,725 (69.07%) | 192,158 (83.10%) |
| 100–300 | 42,252 | 3,066 (7.26%) | 26,254 (62.14%) |
| 300–1,000 | 1,557 | 1 (0.06%) | 28 (1.80%) |
| 1,000–2,000 | 25 | 0 | 0 |

This denominator describes searchable detections. Native fatal flags are applied later to fitted measurements; a fit-eligible opportunity readout is tracked as a final validation item.

Both negative-control mechanisms have zero passing trajectories. At the sampled exposure, the upper false-association fractions for 300–1,000 mas yr\(^{-1}\) are 1.65% and 3.22% for the ground and Gaia-assisted routes. They exceed the registered 1% criterion. This result bounds the statistical sensitivity of the current control sample. A fixed additional control exposure can assess the already fitted candidates.

Of the adopted changes, 33,624 have known \(21\leq r<23.5\); 32,076 of these originate from the ground-only proposal route. All 1,246 changes at \(23\leq r<23.5\) are ground-only. The improvement therefore reaches a faint population beyond the Gaia-assisted proposal selection.

### 5.5. External stellar evidence

Within registered opportunities, the catalogue uniquely associates 285,824 of 286,418 HLC stars at external \(r=21\)–22, giving 99.79% positional recovery. Recovery is 98.87% at 22–22.5 and 98.62% at 22.5–23. Radial PM-difference \(P_{68}\) values are 12.85, 21.56 and 21.02 mas yr\(^{-1}\), respectively. GPS1+ gives 98.91% recovery and \(P_{68}=33.39\) mas yr\(^{-1}\) at external \(r=21\)–22.

The motion update has a clear Stripe 82 effect. For 131 HLC sources at external \(r=21\)–22 and 100–300 mas yr\(^{-1}\), matches satisfying the fixed vector-tolerance statistic increase from 9 to 97. GPS1+ gives 13 to 21 among 6,277 objects in the corresponding externally selected interval, while positional recovery is 6,070/6,277.

The fixed vector statistic does not use external PM errors. Selection on a noisy external speed can populate an apparently high-motion bin with uncertain measurements. Error-aware interpretation requires external precision, measurement mode and selection to be retained. For residual vector \(\Delta\boldsymbol\mu\),

\[
\boldsymbol C_\Delta =
\boldsymbol C_{\rm ground}+\boldsymbol C_{\rm external}
-\boldsymbol C_{\rm cross}-\boldsymbol C_{\rm cross}^{\mathsf T}.
\]

Shared SDSS observations make the cross term relevant. The existing aggregate differences provide a combined-error comparison; an intrinsic uncertainty for either catalogue requires additional assumptions. At \(r=23\)–23.5, HLC supplies two registered opportunities and GPS1+ supplies none. The substantial precision statistics at this depth come from quasars.

### 5.6. Conditional information budget

At \(r=23\)–23.5, the separate median eastward variance shares in joint multi-epoch solutions are 61.0% for native SDSS errors, 21.8% for native NSC errors and 15.0% for the positional floor. In joint two-epoch solutions, the native SDSS and NSC shares are 42.3% and 44.6%. In NSC-only solutions, native NSC uncertainty contributes 85.7%. These are medians of source-level fractions and need not sum exactly to unity.

For long-baseline joint sources, the early SDSS measurement is therefore the largest reported random-variance contribution at the faint limit. NSC-only measurements have a different limitation. Reference-draw variances describe conditional statistical uncertainty; empirical regional offsets measure additional frame behaviour.

## 6. Discussion

### 6.1. Scientific scope of the catalogue

The catalogue's principal contribution is the combination of a broad source parent, individual-epoch motion fitting, a connected extragalactic reference, and motion-aware identity recovery in one accessible result. The controlled QSO comparison establishes improved faint joint-mode precision. The independent HPM and Stripe 82 tests establish recovery of previously fragmented tracks. The observing-mode and covariance information allows users to select the subset appropriate to their scientific measurement.

A finite slope can carry little useful velocity information when its time baseline is very short. The catalogue retains 24,378,148 finite subday fits. There are also 5,674,424 formal J2015.5 positions outside the observed footprint, arising from extrapolation of weakly constrained motions. Actual observed-epoch access and covariance propagation are therefore relevant to positional selection. The publication footprint must follow observing support; a map of formal reference-epoch positions serves a different diagnostic purpose.

Individual faint-source precision and ensemble frame accuracy set different scientific scales. For example, 0.7 mas yr\(^{-1}\) corresponds to about 66 km s\(^{-1}\) at 20 kpc. Regional offsets of this size matter for the mean motion of a distant halo structure. Increasing the number of stars reduces independent random errors while shared frame terms persist. Applications should evaluate local held-galaxy and QSO evidence, source colour and magnitude, and the number of independent observing groups. Nearby faint fast-moving populations and statistical motion measurements offer complementary uses.

### 6.2. Residual systematics and their interpretation

C0 subtracts mean reference-galaxy offsets by observing group. The measured QSO residuals show that transferring this frame across source classes requires further characterization. DCR has a physically specified direction and zenith-distance dependence; the registered trial shows an average QSO zero-point improvement. Its faint-bin confidence and its earlier reference frame delimit the present adoption evidence.

Magnitude-dependent galaxy residuals also remain measurable. Their interpretation includes instrumental centroid effects, profile-dependent positions, seeing, correlations with colour, and differing magnitude estimators. A universal correction learned from galaxies requires validation on the point-source population and the actual production frame. The SDSS zenith-directed test provides a decision about one explicit model. Further calibration work can target a supported instrument/filter and physical dependence with a prospectively defined stellar or QSO endpoint.

The inherited survey astrometric solutions, finite exposure sampling, single-epoch centroid quality and accessible external reference data set the practical limit of this catalogue-level analysis. New pixel-level astrometry would constitute a substantial additional measurement programme. The current mode-dependent error budget identifies where such work could contribute.

### 6.3. Association and external-validation limits

Motion-aware recovery depends on an initial proposal, a sufficiently long and diverse temporal sequence, and unambiguous member detections. The current complete-membership requirement supports mergers and replacements of earlier sources. Splitting an earlier contaminated association requires a further association model. The control experiments quantify specified shifted and incoherent mechanisms; real blends or correlated centroid errors can produce additional failure patterns.

The shallowest and faintest validation regimes also differ. Gaia provides extensive bright motion controls with an upstream frame connection. Stripe 82 supplies valuable faint stellar evidence over its available area. GPS1+ provides a broader comparison with mode-dependent external precision. At the deepest catalogue limit, QSO statistics currently supply the quantitative scatter measurement. The source-class and temporal-support qualifications should accompany applications at that depth.

## 7. Conclusions

We have produced a morphology-neutral SDSS–NSC parent with 902,927,408 records and 518,650,953 finite proper motions. A connected galaxy reference removes observing-group offsets, and individual-epoch fits propagate native errors, a positional floor and synchronized reference uncertainty.

On identical joint multi-epoch quasars, radial \(P_{68}\) improves by 8.5%–14.5% over Xiao et al. (2025) across the examined faint bins. Residual north offsets of approximately 0.6–0.7 mas yr\(^{-1}\), spatial source-class differences, and the poorer deepest NSC-only performance define important application limits.

The adopted motion update incorporates 254,942 revised solutions, largely by merging fragmented identities. Independent bright recovery at 100–300 mas yr\(^{-1}\) rises from 7.26% to 62.14%, and the Stripe 82 faint-star comparison shows a corresponding gain. Faster amendments are limited by the present control exposure and association support.

Residual DCR produces an encouraging conditional zero-point response, while its registered faint-bin confidence criterion retains C0 as the adopted calibration. The tested SDSS magnitude-directed form lacks independent support. The catalogue and its validation describe both the measured gains and the remaining colour-, magnitude-, source-class- and time-dependent limitations.

## Data and software availability

Versioned code, aggregate validation products, scientific figures and the release/dependency receipt are available in the [project repository](https://github.com/xiaoyunao/deep-proper-motion/tree/f4aaecac9132249feac98791d3d1bb8593521cc4). The scientific numbers in this draft refer to that immutable commit. Per-source, per-detection and private validation data are retained on the project computing system. Public catalogue access, archival identifier and distribution format will be specified in the final data-availability statement following the authors' release arrangement.

## References

- Abdurro'uf et al. 2022, *The Seventeenth Data Release of the Sloan Digital Sky Surveys: Complete Release of MaNGA, MaStar, and APOGEE-2 Data*, ApJS, 259, 35. [doi:10.3847/1538-4365/ac4414](https://doi.org/10.3847/1538-4365/ac4414).
- Bramich, D. M., et al. 2008, *Light and motion in SDSS Stripe 82: the catalogues*, MNRAS, 386, 887–902. [doi:10.1111/j.1365-2966.2008.13053.x](https://doi.org/10.1111/j.1365-2966.2008.13053.x).
- Gaia Collaboration, Vallenari, A., et al. 2023, *Gaia Data Release 3: Summary of the content and survey properties*, A&A, 674, A1. [doi:10.1051/0004-6361/202243940](https://doi.org/10.1051/0004-6361/202243940).
- Nidever, D. L., et al. 2021, *Second Data Release of the All-sky NOIRLab Source Catalog*, AJ, 161, 192. [doi:10.3847/1538-3881/abd6e1](https://doi.org/10.3847/1538-3881/abd6e1).
- Pier, J. R., et al. 2003, *Astrometric Calibration of the Sloan Digital Sky Survey*, AJ, 125, 1559–1579. [doi:10.1086/346138](https://doi.org/10.1086/346138).
- Tian, H.-J., et al. 2020, *The Extended Gaia–PS1–SDSS (GPS1+) Proper Motion Catalog*, ApJS, 248, 28. [doi:10.3847/1538-4365/ab8d27](https://doi.org/10.3847/1538-4365/ab8d27).
- Xiao, Y.-A., et al. 2025, *Star Proper Motions Based on Two-epoch Observations from the SDSS and DESI Imaging Surveys*, AJ, 169, 195. [doi:10.3847/1538-3881/adb72c](https://doi.org/10.3847/1538-3881/adb72c).
