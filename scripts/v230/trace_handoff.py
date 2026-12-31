"""Build the public aggregate dictionary, never consumes private data."""
import json,sys,hashlib
from pathlib import Path
import pandas as pd
out=Path(sys.argv[1])
rows={
 'frame':'Registered RING8 region × role × observed external r bin × opportunity category before sampling, N identities with and without unique source core.',
 'sampling':'Actual selected frame; pi1 uniform within source core stratum, pi2 conditional within core and category; w=1/(pi1*pi2). n_seen_core and n_seen_id match any old trace target, not just early failures.',
 'epoch_regions':'Earlier 147 selected onlyX/SINGLE_NSC subjects. Sampling probabilities from v2.29. First-order inclusions only. No region-wide extrapolation.',
 'epoch_loss':'Earlier 191 physical SDSS members. Mutually exclusive first_loss; overlapping diagnostic flags. ref_r iff both raw r offsets exactly zero; epoch_* iff raw TAI seconds from MJD 0 in [4e9,6e9]. valid_tai is r. A missing TT value is distinct from an absent scale label. restorable tests whether the original r gate could be met. nref counts bands with zero offsets.',
 'epoch_band':'Previous physical members grouped by the unique band with both offsets zero or none/multiple. offset_r_median is hypot of archived offsets in stored units, used only for zero tests. Not interpreted as a separation or a corrected epoch.',
 'epoch_control':'Fits to ROWC_r predict TAI_r of hidden, successful fit_ids in the same run/camera/field, nearest PSF r within 0.5 mag (external r for unusable target PSF). Controls counted once. Require >=20 other reference peers, |slope|=0.001..0.2 s/pix and training abs residual P99<=0.5s. Sign prediction minus archived TAI. wrong_band counts predictions nearest a different observed time in ugriz, conditional one-sided 95% Clopper-Pearson limit. motion1000 multiplies by 1000/(365.25*86400), normalized by quadrature archived positional errors, descriptive only. The rejected_r_stamp columns test an r timestamp, not the reference-band identity.',
 'stage':'Per-arm conditional flow; prefix det=any normalized detection in 0.5 arcsec, has_stamp=archived SDSS r TAI in range or NSC valid TT, refstamp=add SDSS both r offsets zero, ok_epoch=finite TT, finite=position and positive finite errors, flagged=pass native flags, usable=also component support. All prior requirements apply to the same visit. Count external identities once at each step. Unknown = unavailable geometry with no detection, never inferred from a PM quality gate.',
 'exposures':'Rows and distinct external objects, run/exposure and physical night keys per instrument and actual band. Panels polygon=at least one available detector, visits=normalized 0.5 arcsec candidates, usable=native flags, TT, valid position/errors and reference support. n_target_nights counts records with a known night. Per-object and per-exposure counts are non-additive across groups.',
 'support':'Actual number of run/exposure and physical night keys, including zero. SDSS uses independent physical runs, NSC uses site-local observing nights. Level bins inclusive.',
 'rates':'First-order weighted opportunity fractions, counts, effective support and paired intervals. Per region × external magnitude × denominator panel × metric. No rate implicitly conditioned on a successful association.',
 'depth':'Availability of independent r measurements. Compare 0.5 arcsec hits and failures versus best observed r depth proxy minus external reference_r. Panels s_depth, n_depth. Missing separate.',
 'difference':'Signed percentage-point decomposition of sparse D=100*(Tgood-Xgood)/N. Region HL,band=0 is H22-L22-H21+L21. Signed common transitions + T-only good - X-only good partitioned by first measured condition. Paired draws, overlapping flags do not enter twice. This sampled contrast includes all real cells. Use the full yield data for the main C and standardized causal gate.',
 'nsctime':'Independent raw NSC archive check in one deterministic core per region/role (lowest SHA256). UTC MJD and leap seconds applied to TT, chip, exposure-qualified serial, band, flag, and physical support; no extrapolation.',
 'no_history':'Exact H22 NO_HIST cross-table by set arithmetic on rates.csv, subject to tested intersection equalities. No identification or attribution to a specific lost image. The groups are complementary and their weights add back to the parent.',
 'sdss_code':'Function-level SHA256 for the original normalize.sdss body from each signed source commit. Optional local git history argument to trace_handoff.py.',
 'source_versions':'Recorded input run_manifest commit groups over the union of old and new sampled source cores.',
}
diag={
 'v':'v2.30 P1',
 'units':{'band':'external observed reference_r [21,22), [22,23), [23,23.5) mag except exposures.csv where r_bin indexes those intervals and band is actual filter','rate':'frac, lo and hi dimensionless, except difference.csv percentages in pp', 'qso':'hypot(E,N) <= 20 mas/yr inclusive, both finite components required', 'time':'SDSS TAI seconds from MJD zero; NSC raw UTC MJD; normalized TT MJD; a year is 365.25 days', 'exposure':'SDSS count by physical run; NSC by actual exposure. Area fractions are not inferred from the identity sample.'},
 'population':'v229 external opportunity mask (wherebits & 11)==11, all real RING8 cells. H northern Galactic cap and centre dec >=35 deg, L remaining northern cap, S southern cap. Even dev, odd internal held. Existing aggregate outcomes known. Without replacement, 10 cores per region/role where available. Conditional caps by band and category as in design_v230.json. Coordinates and identifiers private.',
 'bands':'SDSS DR17 r versus NSC DR2 single-visit all bands. Instrument codes remain as stored. No reddening adjustment added.',
 'interval':'Stratified sampled-core multinomial bootstrap, 5000 with replacement, seed 230, full sample weights retained, same draw across stages, outcomes and bins. Cluster intervals conditional on selected histories; no within-core Poisson model. Weighted ratio of sums. neff_core by role/core weight mass and neff_id by individual mass, both (sum w)^2/sum(w^2). Missing where no denominator or fewer than two units for interval. No hard upper bound from no events.',
 'release':'No physical rows, identifiers, absolute positions, group labels or spectral metadata. Only large sky regions and aggregate counts. Selected subpanels under 10 identities omitted from rates/depth; category denominators retained in sampling. Null gives unavailable measure. Summary stats never confer an identity.',
 'panels':{'all':'all selected v230 opportunities','onlyX_pass':'X-only Xgood','joint_pass':'both good','samp':'dev or internal held','quad':'finite PM quadrants; none means neither','kind':'X-only by frozen v229 first loss category, otherX=remaining X-only','disjoint':'no observed overlap with previously sampled identity or core, or old 147 scans or opposite role scans'},
 'metric':{'s_':'SDSS','n_':'NSC','geom':'detector polygon at external coordinate. SDSS DR17 rerun 301 window, NSC chip cells within two-degree guard of candidates. No pixel masks.','det':'at least one normalized detection within 0.5 arcsec at the external position','good':'at least one physically usable detection in that cone','multi':'>=2 exposures/runs','nights2':'>=2 physical nights (SDSS runs)','year':'endpoint span >=365.25 days', 'proxy':'at least one detection 3–120 arcsec in that core','edge':'at least one detector edge within ~3 arcsec', 'off':'no indexed geometric opportunity and no detection','geo_miss':'detection despite no retrieved polygon','unknown':'geometry unavailable with no polygon','blank':'geometric opportunity but no detection','rejected':'detections all ineligible','notime':'no acceptable TT','badflag':'no acceptable flag','nonet':'no component support','noerr':'no acceptable errors','s_r_mismatch':'SDSS detections but no confirmed r reference','s_r_only_failure':'all SDSS candidates ineligible but at least one would pass if unconfirmed r were assumed, never authorized','time_withheld_x_only':'X-only good AND s_r_only_failure', 'saw_prior':'geometric blank plus nearby proxy','old_scan':'SDSS run overlapping prior 147; limited to registered polygons', 'old_core':'any v229 sampled core', 'shared_scan':'same scan assigned to both roles','old_identity':'any v229 sampled object','off_overlap':'disjoint sensitivity','no_geo_or_time':'lack geometry on either arm or no repeated admissible visits on either arm','near_both':'candidate on each arm', 'good_both':'usable candidate on each arm', 'joint_track':'both local visits in one historical physical track', 'joint_fit':'both in that same fit_ids', 'multiple_tracks':'more than one historical track in cone, no causal classification', 'touch_bad':'ledger excluded_bad_or_unusable_position','touch_mag':'ledger r_at_least_23_5', 'touch_conflict':'ledger conflict or track competition', 'touch_unknown':'unlinked visit in the cone', 'kept':'admitted T', 'dual_known':'both finite PM', 'origin_missing':'no previous external link','xok':'Xgood','tok':'Tgood','one_sided_x':'onlyX and Xgood','common_pass':'both good'},
 'depth':'An annular, same-exposure diagnostic. In 3–120 arcsec, use r-band detections 12<=mag<=31 and 0.10857362<=magerr<=0.36191207 (nominal S/N about 3–10). Median mag + 2.5 log10(0.21714724/magerr) in runs/exposures with >=10 such records. Take maximum over exposures before subtracting external r. Bins [-inf,-0.5),[-0.5,0),[0,0.5),[0.5,inf); missing separate. No common-filter transformation; proxy only. Validation against external geometric and detection rates, not used to set a threshold.',
 'priority':'X-only good receives the first item: s_off; s_blank; s_band=s_r_only_failure; s_other=remaining s_rejected; n_off; n_blank; n_other=n_rejected; not_multi=neither endpoint with two usable visits; fit_track=joint fit_ids; unresolved. Conditions are descriptive, not recoverable PMs.',
 'tables':rows,
}
(out/'definition.json').write_text(json.dumps(diag,ensure_ascii=False,indent=2)+'\n')
print('trace definitions',len(rows))
if len(sys.argv)>2:
    import subprocess,ast
    versions=pd.read_csv(out/'source_versions.csv')
    def source_id(rev):
        data=subprocess.check_output(['git','-C',sys.argv[2],'show',rev+':src/deep_pm/normalize.py']).decode()
        node=next(p for p in ast.parse(data).body if isinstance(p,ast.FunctionDef) and p.name=='sdss')
        body=ast.get_source_segment(data,node)
        for s in ['tai_r.between(4e9, 6e9)','offsetra_r.eq(0) & t.offsetdec_r.eq(0)','tai.where(has_r)','sdss_tai_to_tt']:
            assert s in body
        return hashlib.sha256(body.encode()).hexdigest()
    versions['sdss_function_sha256']=[source_id(c) for c in versions['commit']]
    assert versions.sdss_function_sha256.nunique()==1
    print('archived SDSS function',versions.sdss_function_sha256.iloc[0])
    versions.to_csv(out/'sdss_code.csv',index=False)
# Exact set identities for H 22 NO_HIST from published marginals.
# Valid ONLY under these empirical equalities; refuse reinterpretation on new data.
u=pd.read_csv(out/'rates.csv')
g=u[u.region.eq('H')&u.band.eq(22)]
p=g[g.panel.eq('kind')&g.level.eq('NO_HIST')].set_index('metric')
h=g[g.panel.eq('onlyX_pass')].set_index('metric')
q=p.n_true
assert p.n.nunique()==1 and p.n.iloc[0]==75
assert q.s_geom==q.n_geom==75 and q.n_good==q.n_det==q.near_both==11 and q.good_both==0
assert q.s_r_only_failure==q.s_det-q.s_good and q.joint_fit==q.multiple_tracks==0
assert h.loc['s_det','n']==h.loc['s_det','n_true']
# For this realized cohort each NSC hit has an SDSS hit but no good SDSS.
table=[]
for s,n,k in [('good','blank',{'s_good':1}),('blank','blank',{'s_blank':1}),('unconfirmed','blank',{'s_r_only_failure':1,'n_det':-1}),('unconfirmed','good',{'n_det':1})]:
    table.append(dict(region='H',band=22,kind='NO_HIST',sample=75,sdss=s,nsc=n,objects=sum(q[z]*v for z,v in k.items()),
                      weight=sum(p.loc[z,'wt_true']*v for z,v in k.items()),weight_total=p.wt_sum.iloc[0]))
assert sum(d['objects'] for d in table)==75
assert abs(sum(d['weight'] for d in table)-p.wt_sum.iloc[0])<1.e-6
pd.DataFrame(table).to_csv(out/'no_history.csv',index=False)
