# Paper preparation plan — assistant responsibility, 2026-12-12

## Scientific focus

Working title: **Multi-epoch Proper Motions from SDSS and the NOIRLab Source Catalog**

The central question is how much useful faint-source motion information can be recovered by combining individual ground-based epochs over the SDSS–NSC baseline, while controlling association, extragalactic frame transfer and correlated uncertainty.

Current evidence supports a catalogue/method paper. The strongest quantified gain is in the joint multi-epoch population: strict same-QSO P68 improves over Xiao2025 by approximately 8.5%, 14.5% and 10.3% in observed r=21–22, 22–23 and 23–23.5. The completed master has 518,854,970 finite PMs within a broader 903,202,532-row source/status table. These counts will be updated once systematic high-motion associations are integrated.

## Responsibilities

The assistant writes and revises the manuscript, develops the scientific narrative, interprets evidence and selects the journal. Codex processes data, generates figures and table inputs, records factual methods, supplies validation and maintains provenance. Manuscript-writing tasks do not belong in the Codex execution brief.

## Start now

| Section | Argument and material ready now | Material to insert after the integrated stage |
|---|---|---|
| Introduction | Faint motion information for Galactic structure; relation to two-epoch work; long-baseline individual-epoch approach | Final concise novelty statement including supported HPM recovery |
| Data | SDSS DR17 physical-run r, NSC DR2 single exposures, actual epochs, native flags, magnitude and footprint definitions | Any final support/selection metadata corrections |
| Astrometric method | Connected galaxy reference; group offsets; four-parameter ground fit; native covariance, floor, synchronized reference uncertainty | Adopted residual calibration decision and systematic HPM association |
| Catalogue | One morphology-neutral parent; null-status rows; modes, reference roles, photometric and astrometric membership | Final unique identities/counts, alias policy, pivot-epoch coordinates and quality flags |
| Validation | Same-object QSO comparisons; independent held galaxies; HLC/GPS1+ opportunity-conditioned recovery | Final calibrated/motion-updated readout and frozen figure manifests |
| Discussion | Early-epoch and baseline limits; class-dependent zero points; conditional errors and shared inputs | Scientific interpretation of completed DCR/colour/magnitude test and HPM failure modes |
| Summary and release | Main measured gains and scope of use | Final counts, supported-domain statements and stable data-access instructions |

The Introduction, Data and adopted-method prose can be drafted from the audited inventory now. Current results can populate working tables. Freeze the abstract and headline source counts after the final main-catalogue update.

## Evidence and claims

1. **Broad population:** report finite motions, informative observational support and null-status reasons separately. The master includes extended objects and unknown-r sources.
2. **Precision improvement:** use strict common identities and observing-mode strata. P68 is a radial percentile including zero-point contribution; per-axis NMAD and tails complement it.
3. **Absolute frame:** show held-galaxy spatial residuals and QSO transfer. The current faint QSO north offset is approximately −0.6 to −0.7 mas/yr and is material to halo applications. On the matched joint QSO in 21–22 and 22–23, Xiao2025 has +0.326 and +0.314 mas/yr, compared with −0.715 and −0.613 here. The measured gain in scatter must accompany this absolute-accuracy comparison.
4. **Completeness:** report association/retention conditional on actual detection and time opportunity. Provide HPM recovery versus speed and support.
5. **Error model:** describe native position uncertainty, fixed floor, robust fit and common reference propagation. State the training-member self-inclusion approximation.
6. **Scientific limits:** explain weak single-survey baselines, missing usable early astrometry, sparse deepest stellar truth, and remaining chromatic/morphological transfer uncertainty.

Use [the scientific review](../reports/review_20261212.md) and [method/sample inventory](current_method_and_samples.md) as factual sources, linked to the immutable science snapshot. Claims about changes between releases require matched membership, magnitude and observational conditions.

## Proposed main figures

Aim for six to eight coherent figure groups, using the established Xiao2025 style and existing final products where possible.

1. Footprint, useful time baseline and observational support, with shared sky geometry.
2. QSO PM–magnitude distributions and strict same-object precision/tail comparison.
3. Held-galaxy and QSO full-footprint zero points, clearly distinguishing source class and magnitude.
4. Faint-star PM–PM density/residuals and recovery versus magnitude from HLC/GPS1+.
5. Residual colour×zenith geometry, colour/magnitude response and independent PM transfer of the adopted/candidate correction.
6. High-motion trajectory examples plus supported recovery/false-association distributions versus speed and magnitude.
7. A compact error/information figure only if it explains a scientific limitation better than the existing variance table.
8. Additional spatial precision or support panels only where required by the argument.

Tables carry catalogue counts/schema, sparse coefficients, reference sample definitions and computational provenance. Keep full supplementary distributions available. Caption drafts must state the source parent, r definition, magnitude/quality mode, actual N, independent group support, units and uncertainty meaning.

## Submission milestones

- Accepted HPM associations are part of the single master with complete detection-to-source lineage.
- The saved DCR endpoint has a documented denominator and an interpretable result; residual colour and magnitude scope is established.
- The adopted calibration, uncertainty convention and one-source-one-solution rule are frozen.
- Weak temporal information, unknown r, training role and extrapolation are accessible quality fields.
- Final same-master plots/tables and a stable release manifest are available.
- Data-access and reproducibility arrangements are adequate for readers; prepare a compact portable release description before any space-intensive export.

A supported negative or domain-limited calibration result can be part of the paper. Submission depends on resolving the scientific interpretation and delivery, rather than requiring a successful new correction.

## Journal

**First target: The Astronomical Journal (AJ).** Its observational and methodological scope suits this work and provides a natural setting for the new catalogue and comparison to the earlier study.

**Alternative: ApJS.** Choose this if the final manuscript is an extensive reference-catalogue release with substantial schema, selection-function and validation documentation.

**ApJ:** reconsider if a new astrophysical result becomes the central contribution. A major new halo application need not be added solely to change journal category.

Official scope source: https://journals.aas.org/scope-statements/

Journal choice is an editorial recommendation. Final acceptance depends on the completed scientific contribution and review.
