"""Describe published morphology values without changing frozen selection."""
import numpy as np


def morphology_state(values, threshold=.8):
    values=np.asarray(values,float)
    finite=np.isfinite(values)
    valid=finite&(values>=0)&(values<=1)
    invalid=finite&~valid
    legacy=np.median(values) if len(values) else np.nan
    median=np.median(values[valid]) if valid.any() else None
    if invalid.any():state='finite_out_of_range'
    elif not finite.any():state='all_missing'
    elif not finite.all():state='mixed_valid_missing'
    else:state='valid_pointlike' if median>=threshold else 'valid_below_threshold'
    return dict(state=state,total_count=len(values),valid_count=int(valid.sum()),
        missing_count=int((~finite).sum()),invalid_count=int(invalid.sum()),
        unknown_fraction=float((~valid).mean()) if len(values) else 1.,
        legacy_median=float(legacy) if np.isfinite(legacy) else None,
        valid_median=float(median) if median is not None else None,
        legacy_pass=bool(not legacy<threshold),valid_only_pass=bool(median is not None and median>=threshold))


def survey_shapes(survey, values):
    """Summarize the NSC classifier and the discrete SDSS TYPE separately."""
    survey = np.asarray(survey)
    values = np.asarray(values, dtype=float)
    if values.shape != survey.shape or not np.isin(survey, ["SDSS", "NSC"]).all():
        raise ValueError("Need aligned SDSS or NSC measurements")
    sdss = values[survey == "SDSS"]
    legal = np.isfinite(sdss) & (sdss == np.trunc(sdss)) & (sdss >= 0) & (sdss <= 9)
    types, count = np.unique(sdss[legal].astype(int), return_counts=True)
    return dict(nsc_class_star=morphology_state(values[survey == "NSC"]),
                sdss_type_counts={str(t):int(n) for t,n in zip(types,count)},
                sdss_missing=int((~np.isfinite(sdss)).sum()),
                sdss_invalid=int((np.isfinite(sdss) & ~legal).sum()))


def time_exit(surveys, exposure_ids, times, allow_sdss_only):
    """Classify support after the native reference-SE cut, before fitting."""
    times = np.asarray(times,float)
    if not len(times):
        return "no_reference"
    if len(times) == 1:
        return "one_supported_detection"
    if not np.isfinite(times).all():
        return "missing_epoch"
    if np.ptp(times) == 0:
        return "one_distinct_epoch"
    if np.all(np.asarray(surveys) == "SDSS"):
        if len(set(exposure_ids)) < 2:
            return "single_sdss_run"
        if not allow_sdss_only:
            return "sdss_only_policy"
    return None
