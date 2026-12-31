"""v2.29 portable, table-only numeric audit. No catalogue, site services or graphics."""
import csv
import gzip
import io
import json
import re
import sys
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd

PIN = '2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
EXTERNAL = {21:(923519,830456,25397,36441,31225,820875,851746),
            22:(795854,473690,132885,28382,160897,514615,462557),
            23:(141848,24167,32361,3966,81354,41788,22999)}
BANNED = {'physical_id','detection_id','measid','objectid','source_id','targetid','specobjid',
          'external_id','key_sha256','matched_id','gaia_id','gid','designation','member_sha',
          'obsid','raw_id','exposure_id','private_path','plate_mjd_fiberid'}
LEAK = re.compile(r'/(?:Users|pscratch|global/(?:u|homes|cfs)|private/tmp|home)/|'
                  r'(?:gh[pousr]_|github_pat_)[A-Za-z0-9_]{22,}|-----BEGIN .*PRIVATE KEY-----|'
                  r'\b(?:ssh-rsa|ssh-ed25519) [A-Za-z0-9+/]{20,}|@perlmutter[.]nersc[.]gov')

def check(ok,where):
    if not ok:raise ValueError('v2.29 readback failed at '+str(where))

def eq(x,y,key):
    np.testing.assert_allclose(x,y,atol=1.e-9,rtol=1.e-8,err_msg=key)

def unique(t,cols):
    check(not t.duplicated(cols.split()).any(),'duplicate key '+cols)

def json_check(obj,name):
    if isinstance(obj,dict):
        for k,val in obj.items():
            check(k.lower() not in BANNED,name+' private field')
            json_check(val,name)
    elif isinstance(obj,list):
        for val in obj:json_check(val,name)
    elif isinstance(obj,float):
        check(np.isfinite(obj),name+' non-finite JSON')

def decode(path):
    raw=path.read_bytes()
    text=(gzip.decompress(raw) if path.name.endswith('.gz') else raw).decode('utf-8-sig')
    check(not LEAK.search(text),path.name+' disclosure marker')
    if path.name.endswith(('.json','.json.gz')):
        value=json.loads(text)
        json_check(value,path.name)
        return value,None
    if path.name.endswith(('.csv','.csv.gz')):
        buf=io.StringIO(text,newline='')
        rows=csv.reader(buf,strict=True)
        hdr=next(rows)
        check(len(set(hdr))==len(hdr) and all(hdr) and not (BANNED & {k.lower().strip() for k in hdr}),
              path.name+' header')
        n=0
        for row in rows:
            n+=1
            check(len(hdr)==len(row),path.name+' column width')
        buf.seek(0)
        df=pd.read_csv(buf,low_memory=False,float_precision='round_trip')
        check(len(df)==n and n>0,path.name+' parse')
        check(not np.isinf(df.select_dtypes(include=[np.number]).to_numpy()).any(),path.name+' nonfinite')
        return df,n
    check(path.suffix=='.md' and text.strip(),path.name+' format')
    return None,None

def load(folder):
    check(folder.is_dir(),'handoff directory')
    paths={}
    for p in folder.rglob('*'):
        check(not p.is_symlink(),p.name+' symlink')
        if p.is_dir():continue
        key=p.relative_to(folder).as_posix()
        check(key.endswith(('.csv','.csv.gz','.json','.json.gz','.md')),key+' forbidden format')
        paths[key]=p
    manifest,_=decode(paths['manifest.json'])
    check('README.md' in paths,'README')
    decode(paths['README.md'])
    listed=set()
    data={}
    for z in manifest['files']:
        k=z['path']
        check(k not in listed and k in paths and k!='manifest.json','manifest path '+k)
        listed.add(k)
        p=paths[k]
        check(p.stat().st_size==z['bytes'] and sha256(p.read_bytes()).hexdigest()==z['sha256'],k+' integrity')
        result,n=decode(p)
        if n is not None:check(type(z['rows']) is int and z['rows']==n,k+' rows')
        data[k]=result
    check(listed-{'README.md'}==set(paths)-{'README.md','manifest.json'},'manifest file set')
    for i in range(1,7):
        check(any(k.startswith('%02d_'%i) for k in listed),'series '+str(i))
    return data

def attrition(d):
    a=d['01_attrition_flow.csv']
    unique(a,'band quad first_reason')
    check(a.first_reason.notna().all(),'mutually exclusive reasons')
    check(set(a.band)==set(EXTERNAL),'external r strata')
    cols='n X T xok tok xtail ttail patch newtail delta_ok'.split()
    check((a[cols]>=0).all().all() and a[cols].le(a.n,axis=0).all().all(),'count support')
    eq(a.X,a.xok+a.xtail,'X tails')
    eq(a['T'],a.tok+a.ttail,'T tails')
    eq(a.patch,a.delta_ok+a.newtail,'relinked tails')
    check((a.patch+a['T']<=a.n).all(),'existing links not reused')
    order=['both','onlyX','onlyT','none']
    for band,expected in EXTERNAL.items():
        g=a[a.band==band].groupby('quad').sum(numeric_only=True).reindex(order)
        eq([g.n.sum(),*g.n,g.xok.sum(),g.tok.sum()],expected,'opportunity '+str(band))
        eq(g.X,g.n*[1,1,0,0],'X quadrants');eq(g['T'],g.n*[1,0,1,0],'T quadrants')
    s=a.groupby(['band','quad'])[cols].sum().sort_index()
    for kind in ['strata','spatial']:
        t=d['01_attrition_'+kind+'.csv.gz']
        unique(t,'by band quad value')
        for by,g in t.groupby('by'):
            p=g.groupby(['band','quad'])[cols].sum().sort_index()
            check(p.index.equals(s.index),'quadrants '+by)
            eq(p,s,'cross-aggregation '+by)

def trace(d):
    a=d['01_attrition_trace.csv']
    key=d['01_attrition_trace_interval.csv']
    unique(key,'quad metric')
    check((key.rate.between(0,1+1.e-12)).all() and (key.lo<=key.hi).all(),'survey trace rates')
    b=d['01_attrition_support.json']
    check(b['eligible']==132885,'private reversal parent')
    counts=d['01_attrition_flow.csv'].groupby(['band','quad'])[['n','patch']].sum().sort_index()
    for what,g in d['01_attrition_reconcile.csv'].groupby('by'):
        t=g.groupby(['band','quad'])[['n','patch']].sum().sort_index()
        check(t.index.equals(counts.index),'linkage key '+what)
        eq(t,counts,'linkage marginal '+what)
    for what,g in a.groupby('by'):
        check(g.n.sum()==b['rows'],'trace margin '+what)
        for quad,q in g.groupby('quad'):
            z=key[key.quad==quad]
            check(len(z)>0 and (z.parent==counts.at[(22,quad),'n']).all(),'traced parent')
            eq(z.n,q.n.sum(),'sampled trace')
            eq(z.weight,q.weight.sum(),'weighted trace')
            eq(z.num,[q[c].sum() for c in z.metric],'raw trace numbers')
    hist=a[a['by']=='where'].pivot(index='quad',columns='value',values='weight').fillna(0)
    check(hist.values.min()>=0,'trace inclusion weights')

def trial(d):
    t=d['01_attrition_trial_rates.csv'].copy()
    t['band']=t.band.astype(str)
    unique(t,'band role')
    check(set(t.role)=={'all','held','dev'} and set(t.band)=={'21','22','23','21_23'} and len(t)==12,'P1 roles')
    eq(t.opp,t.both+t.onlyX+t.onlyT+t.none,'trial parent')
    eq(t.both,t.Xout_Tin+t.Xin_Tout+t.in_both+t.out_both,'original paired tail migration')
    eq(t.onlyX_link,t.new_Xout_Tin+t.new_Xin_Tout+t.new_in_both+t.new_out_both,'linked migration')
    eq(t.new_label,t.new_label_good+t.new_label_bad,'quality transfer')
    eq(t.new_label,t.none_link+t.onlyX_link,'label sources')
    eq(t.replay,t['T']+t.new_label,'replay')
    eq(t.replay_good,t.Tgood+t.new_label_good,'replay tail')
    eq(t.delta_good_pp,100*t.new_label_good/t.opp,'good pp')
    eq(t.before_good_pp+t.delta_good_pp,t.after_good_pp,'rate conservation')
    eq(t.replay_bad,t.Tbad+t.new_label_bad,'bad conservation')
    eq(t.delta_tail_pp,100*(t.replay_bad/t.replay-t.Tbad/t['T']),'tail pp')
    check((t[['removed','transferred','physical_added']]==0).all().all(),'no physical membership change')
    cols='opp both onlyX onlyT none Xgood Tgood new_label new_label_good neg'.split()
    a=d['01_attrition_flow.csv']
    for band,g in t.groupby('band'):
        u=g.set_index('role')[cols]
        eq(u.loc['all'],u.loc['held']+u.loc['dev'],'role conservation')
        if band!='21_23':
            eq(u.loc['all'].values[:7],EXTERNAL[int(band)],'trial external counts')
            eq(u.loc['all',['new_label','new_label_good']].values,a[a.band==int(band)][['patch','delta_ok']].sum().values,'trial vs flow')
    for role,g in t.groupby('role'):
        u=g.set_index('band')[cols]
        eq(u.loc['21_23'],u.loc['21']+u.loc['22'],'merged counts')
    m=d['01_attrition_trial_motion.csv']
    unique(m,'role band sample')
    check(m.loc[m.n<30,['E','N','P68','P95']].isna().all().all(),'small motion groups')
    for key,w in m.groupby(['role','band']):
        h=w.set_index('sample').drop(columns=['role','band'])
        eq(h.loc['fixed_T'].to_numpy(float),h.loc['fixed_T_replay'].to_numpy(float),'fixed trial')
        eq(h.at['fixed_X','n'],h.at['fixed_T','n'],'common denominator')
        eq(h.at['added_label','n']+h.at['old_T','n'],h.at['replay_T','n'],'replay total')
    z=d['01_attrition_trial_intervals.csv']
    unique(z,'role band metric')
    check((z.dropna(subset=['lo']).valid>=1900).all(),'sufficient resamples')
    w=z.dropna(subset=['lo','one_sided_hi','hi'])
    check(((w.lo<=w.one_sided_hi)&(w.one_sided_hi<=w.hi)).all(),'interval ordering')
    eq(w.loc[w.metric.str.startswith('replay_minus_old_'),'estimate'],0.,'fixed sample changes')
    u=d['01_attrition_trial_strata.csv']
    for name,g in u.groupby('by'):
        cols='opp T X both onlyX none eligible new_label new_label_good new_label_bad Tbad'.split()
        a=g.groupby(['band','role'])[cols].sum().sort_index()
        b=t[t.band!='21_23'].copy();b['band']=b.band.astype(int)
        eq(a,b.set_index(['band','role']).sort_index()[cols],'trial margins '+name)

def selection(d):
    a=d['02_zero_selection_check.json']
    check(a['release']==PIN and a['first_flow']==[25595,22244,6412,4603],'QSO baseline')
    q=a['counts'];z=a['redshift']
    check(q['all']==2325668==sum(z['provenance_A'])==sum(q['role_'+r] for r in ('control','dev','test','excluded')),'roles')
    m=d['02_zero_selection_moments.csv.gz']
    unique(m,'role band arm method')
    check((m.n>=10).all() and (m.n<=m.parent).all(),'moments support')
    eq(m.n20/m.n,m.frac20,'tail threshold')
    check((m.p95>=m.p68).all() and (m.centered95>=m.centered68).all(),'radii')
    for _,g in m.groupby(['role','band','arm']):
        p=g.set_index('method')
        for ref in ['X','J']:
            if ref in p.index and 'T' in p.index:
                check(p.at[ref,'n']==p.at['T','n'],'same subjects')
                eq(p.at[ref,'n20']+p.at[ref,'in20']-p.at[ref,'out20'],p.at['T','n20'],'paired tails')
    counts=m[m.method.eq('T')].pivot(index=['role','band'],columns='arm',values='n')
    valid=counts[['B','extra','noStar']].dropna()
    eq(valid.B+valid.extra,valid.noStar,'star switch')
    eq(counts.loc[('first','22'),['parent','B','extra','noStar']].values,[25595,4603,9670,14273],'first')
    eq([counts.at[('Xcommon',b),'parent'] for b in ['21','22','23']],[840852,505907,44213],'J r X common')
    a=d['02_zero_selection_intervals.csv']
    check(((a.sim_lo<=a.lo)&(a.lo<=a.hi)&(a.hi<=a.sim_hi)).all(),'paired intervals')
    z=d['02_zero_selection_density.json']
    for name,ent in z['groups'].items():
        x=z['x'][name.split('_')[-2]]
        hist=np.asarray(ent['hist'])
        check(hist.shape==(len(x)-1,len(z['y'])-1) and (np.diff(x)>0).all() and
              (np.diff(z['y'])>0).all(),name+' orientation')
        check(ent['n']==ent['finite']+ent['missing'] and
              np.maximum(hist,0).sum()+ent['hidden']+ent['out']==ent['finite'],name+' mass')
    obs=d['02_zero_selection_trends.csv.gz']
    check((obs.n>=10).all() and (obs.n20<=obs.n).all(),'trend bins')
    o=d['02_zero_selection_overlap.csv']
    eq(o.fraction,o.n/o.parent,'support fraction')
    check((o.shared<=o.cells).all(),'support intersections')
    ext=d['02_zero_selection_independent.csv']
    for k,u in ext.groupby('role'):
        check(u.n.sum()==q[k],'independent role link '+k)
    check((ext.star_disagree==0).all(),'stellar quality identity')
    check((d['02_zero_selection_decam.csv'].n>=10).all(),'identifiability threshold')

def sky(d):
    grid=d['03_geometry_sky_grid.csv.gz']
    unique(grid,'pop ring32')
    check((grid[['n21','n22']]>=10).all().all() and grid.ring32.between(0,12287).all()
          and grid.ring8.between(0,767).all() and grid.nested8.between(0,767).all(),'sky bins')
    check(grid.groupby('ring32').ring8.nunique().max()==1,'HEALPix parent')
    check((grid.A_multi_opp_deg2>=0).all(),'opportunity area')
    for r in d['03_geometry_sky_covariance.csv'].itertuples(index=False):
        z=grid[(grid.n21>=r.threshold)&(grid.n22>=r.threshold)]
        if r.matched_cells:z=z[z.ring32.duplicated(keep=False)]
        z=z[z['pop']==r.pop]
        eq([len(z),z.n21.sum(),z.n22.sum(),z.nested8.nunique()],[r.cells,r.n21,r.n22,r.blocks],'field matching')
        v=[]
        for k in ['E','N']:
            p=[r.method+'_'+k+s for s in ('21','22')]
            e=z[p].to_numpy(float)
            v.append(np.prod(e-e.mean(0),axis=1).mean())
        eq([*v,sum(v)],[r.E,r.N,r.trace],'trace')
        if r.trace>0:eq(r.root,np.sqrt(r.trace),'root')
        else:check(pd.isna(r.root),'negative trace')
        check(r.trace_lo<=r.trace_hi and r.draws>=2000,'interval')
    layers=d['03_geometry_sky_selection.csv.gz']
    unique(layers,'cell layer band')
    check((layers.n>=10).all(),'role layer privacy')
    split=d['03_geometry_sky_split.csv']
    eq(split.E+split.N,split.trace,'selection trace')
    for r in split[~split.matched_cells].itertuples(index=False):
        a=layers[(layers.band==21)&(layers.layer==r.layer21)].set_index('cell')
        b=layers[(layers.band==22)&(layers.layer==r.layer22)].set_index('cell')
        i=a.index.intersection(b.index)
        x=a.loc[i,['E','N']].values;y=b.loc[i,['E','N']].values
        check(len(x)==r.cells,'equal-sky join')
        eq(((x-x.mean(0))*(y-y.mean(0))).mean(0),[r.E,r.N],'paired role cross-covariance')
    q=d['03_geometry_sky_contrast.csv']
    eq(q.left-q.right,q.difference,'contrast signs')
    check('03_geometry_sky_observations.json' in d,'geometry ledger')
    if '03_geometry_sky_observations.json' in d:
        info=d['03_geometry_sky_observations.json']
        check(info['release']==PIN,'visit release')
        for r in info['density']:
            h=np.asarray(r['count'])
            check(h.shape==(len(r['xe'])-1,len(r['ye'])-1),'visit orientation')
            check(np.maximum(h,0).sum()+r['missing']+r['outside']+r['hidden']==r['n'],'visit density')
        a=d['03_geometry_sky_positions.csv.gz']
        check((a.n_id>=10).all() and (a.n>=a.n_id).all(),'unique input support')
        early=a[a.kind=='APO/r']
        check(len(early)>0 and early[['dcr','static','mag']].sum().sum()==0,'SDSS residual terms')
        h=d['03_geometry_sky_groups.csv.gz']
        check((h.supported<=h.groups).all() and (h.used<=h.measurements).all(),'position support')

def matrix(t,k):
    cols=[k+j for j in ('EE','EN','EN','NN')]
    return np.asarray(t[cols],float).reshape(-1,2,2)

def clusters(d):
    g=d['04_clusters_gates.csv']
    unique(g,'cluster layer')
    check(g.cluster.nunique()==15 and len(g)==45,'15 plans')
    eq(g.area_on/g.area_off,g.alpha,'areas')
    eq(g.n_on-g.alpha*g.n_off,g.net_n,'net excess')
    eq(g.n_on+g.alpha**2*g.n_off,g.poisson_noise**2,'Poisson noise')
    eq(g.net_n/g.poisson_noise,g.Z,'significance')
    keep=(g.n_on>=30)&(g.n_off>0)&(g.coverage_on>=.5)&(g.coverage_off>=.5)&(g.Z>4)
    check(np.array_equal(keep,g.passed),'gates')
    check(g.groupby('layer').passed.sum().to_dict()==dict(common=7,native=13,point=10),'retained')
    agg=g.groupby('layer')[['n_on','n_off']].sum()
    eq(agg.loc[['native','common']].values,[[11808,2815],[3890,2171]],'parent and matched')
    sector=d['04_clusters_sector.csv']
    unique(sector,'cluster layer quadrant')
    k=['n_on','n_off','area_on','area_off']
    eq(sector.groupby(['cluster','layer'])[k].sum(),g.set_index(['cluster','layer']).sort_index()[k],'sector totals')
    c=d['04_clusters_cmd.json']
    for r in c['rows']:
        a=np.asarray(r['counts'])
        check(a.shape==(len(c['r_edges'])-1,len(c['colour_edges'])-1),'CMD axes')
        check(np.maximum(a,0).sum()==r['visible'] and r['visible']+r['suppressed']==r['n'],'CMD area')
    m=d['04_clusters_motion.csv']
    unique(m,'cluster layer variant')
    check(m.n_nonzero.min()>=5,'small member group')
    eq(matrix(m,'T_full_'),matrix(m,'T_independent_')+matrix(m,'T_shared_'),'shared reference')
    for who in ['J','T','X']:
        r=m[m[who+'_E'].notna()]
        eq(r[who+'_norm'],np.hypot(r[who+'_bias_E'],r[who+'_bias_N']),'vector norm '+who)
    for _,z in g.iterrows():
        block=m[(m.cluster==z.cluster)&(m.layer==z.layer)].set_index('variant')
        if {'net','target','side'}.issubset(block.index):
            for k in ['T_E','T_N','J_E','J_N']:
                eq(block.at['net',k]*z.net_n,z.n_on*block.at['target',k]-z.alpha*z.n_off*block.at['side',k],
                   'signed net '+k)
    p=d['04_clusters_paired.csv']
    eq(100*(1-p.after/p.before),p.gain,'median/RMS gain')
    check((p.lo<=p.hi).all() and (p.draws>=2000).all(),'cluster intervals')
    z=d['05_ngc5466_support.csv']
    eq(z.groupby('on')[['bright','faint']].sum().values,[[29,59],[818,700]],'NGC support')
    gr=d['05_ngc5466_geometry.json']
    check(gr['baseline_rows']==1606 and gr['groups']==48,'NGC lineage')
    ext=np.asarray(gr['external_cov'])
    f=d['05_ngc5466_models.csv']
    unique(f,'model arm')
    eq(f.T_sigma_E**2,f.total_EE,'E sigma')
    eq(f.T_sigma_N**2,f.total_NN,'N sigma')
    for name,u in f.groupby('model'):
        t=u.set_index('arm')
        a,b,z=(t.loc[i] for i in ['bright','faint','difference'])
        eq([b.T_E-a.T_E,b.T_N-a.T_N],[z.T_E,z.T_N],'faint minus bright')
        w=z[['cross_EE','cross_EN','cross_NE','cross_NN']].values.astype(float).reshape(2,2)
        eq(matrix(a,'total_')+matrix(b,'total_')-2*ext-w-w.T,matrix(z,'total_'),'signed covariance')
        if name=='matched1':
            check(abs(z.T_N-1.073)<.001 and abs(z.T_E-.067)<.001,'NGC matched1')
    r=d['05_ngc5466_leave.csv']
    for k in 'EN':eq(r['faint_'+k]-r['bright_'+k],r['difference_'+k],'leave-out sign')

def field_checks(d):
    a=d['06_field_errors.csv']
    unique(a,'pop field')
    check((a.n>=10).all() and a.fold.between(0,4).all(),'minimum field support')
    eq(matrix(a,'V'),matrix(a,'I')+matrix(a,'R')+matrix(a,'X'),'V0 components')
    w=d['06_curves.csv'];v=d['06_scores.csv']
    b=d['06_single.csv']
    g=b[(b['pop']=='Gaia')&(b['sample']=='all')]
    eq(g[['n','inside68','inside95']].values,[[42629,38446,41649]],'Gaia source readback')
    for name,u in a.groupby('pop'):
        rec=w[(w['pop']==name)&(w['sample']=='full')].iloc[0]
        eq([len(u),u.n.sum()],[rec.fields,rec.sources],name+' full')
        if name=='Gaia':
            eq([len(u),u.n.sum(),rec.inside68,rec.inside95],[221,42534,57,118],'Gaia held fields')
        for p in [68,95]:
            m=np.linalg.cholesky(matrix(u,'V'))
            y=np.linalg.solve(m,u[['E','N']].values[...,None])[...,0]
            eq(((y*y).sum(1)<=-2*np.log1p(-p/100)).sum(),rec['inside'+str(p)],'field coverage')
        z=u.dropna(subset=['SEE','SEN','SNN'])
        if len(z)<5:continue
        S=matrix(z,'S')
        check(np.linalg.eigvalsh(S).min()>=-1e-9,'PSD')
        item=v[(v['pop']==name)&(v['method']=='primary')&(v['subset']=='all')].iloc[0]
        eq((z.plus_nll-z.base_nll).mean(),item.delta,'paired score')
        for tag in ['base','plus']:
            for p in [68,95]:
                k=tag+'_inside'+str(p)
                eq(z[k].sum(),item[k+'_num'],'covered fields')
    h=d['06_halves.csv']
    eq(h.fields+h.unavailable,h.eligible,'disjoint halves')
    r=d['06_repeat.csv']
    eq(r.groupby(['pop','scans','rlo']).sampled.first().sum(),6144,'historical controls')
    t=r.loc[r.unit=='row']
    for k in ['in68','in95','Dgt5']:eq(t['p_'+k],t['count_'+k]/t.residuals,'repeated visit rates')

def shared_inputs(d):
    stars=d['02_zero_selection_stars.csv']
    check(stars.loc[stars.n<5,['medianE','medianN','p68','p95']].isna().all().all(),'small stellar results')
    s=stars[(stars.cohort=='all')&(stars.arm=='parent')]
    for tag,rows in s.groupby('external'):
        name={'DR3_apparent':'Gaia','HLC':'HLC','GPS1+':'GPS1+'}.get(tag)
        if name is None:continue
        t=d['06_single.csv']
        u=t[(t['pop']==name)&(t['sample']=='all')].iloc[0]
        eq(rows.n.sum(),u.n,'same external roster '+name)
        if name=='Gaia':
            v=rows.iloc[0]
            eq([v.p68,v.p95,v.meanE,v.meanN,v.cover_ellipse68*u.n,v.cover_ellipse95*u.n],
               [u.p68,u.p95,u.E_mean,u.N_mean,u.inside68,u.inside95],'Gaia 02 vs 06')
    cmd=d['02_zero_selection_cmd.csv']
    gates=d['04_clusters_gates.csv']
    for r in cmd.itertuples(index=False):
        g=gates[gates.layer==r.layer]
        if r.set=='original_gate':g=g[g.passed==1]
        check(len(g)==r.clusters,'selection vs cluster gates')
        def count(k):
            return {'B':g[k+'_B'],'noStar':g[k+'_dropstar'],'extra':g[k+'_dropstar']-g[k+'_B']}[r.arm]
        on,off=count('on'),count('off')
        eq([on.sum(),off.sum(),(g.alpha*off).sum(),on.sum()-(g.alpha*off).sum()],
           [r.on,r.off,r.weighted_off,r.net],'paired CMD counts')
    if '03_geometry_sky_roles.csv' in d:
        roles=d['03_geometry_sky_roles.csv']
        check((roles.ids>=10).all() and (roles.ids<=roles.n).all(),'aggregate exposure support')
        check((roles.max_component_error_mas<1.e-3).all(),'position terms close')

def components(d):
    t=d['01_attrition_native.csv']
    check(t.n.sum()==1569,'historic sample')
    check((t.badflag+t.no_net+t.no_position+t.fitted==t.nmeas).all(),'historic measurement eligibility')
    a=t[(t.quad=='onlyX')&(t.first_reason=='SINGLE_NSC')]
    check(a.n.sum()==147 and a.fitted.sum()==0,'failed early')
    g=a[a.cause=='time_or_position']
    y=d['01_attrition_components.csv'].set_index('failure')
    check(y.loc['bad_time','sources']==g.n.sum()==140 and y.loc['bad_time','rows']==g.no_position.sum()==191,'time membership')
    check(not y.drop('bad_time').to_numpy().any(),'other failures')
    z=d['00_resources.json']
    j=z['close']['jobs']
    check(len(j)==len(set(r[0] for r in j))==12 and all(r[1] in ('COMPLETED','FAILED') for r in j),'terminal')
    eq([row[-1] for row in j],[r[2]*r[3]/921600 for r in j],'allocation charges')
    eq(sum(r[-1] for r in j),z['close']['spent'],'all allocations')
    eq(z['close']['spent']+z['close']['remaining'],z['opening_ordinary'],'internal book')
    check(z['close']['remaining']>=2 and z['close']['spent']<z['close']['cap'],'reserve')

def main(path):
    d=load(path)
    attrition(d);trial(d);trace(d);components(d);selection(d);sky(d);clusters(d);field_checks(d);shared_inputs(d)
    print('Verified v2.29 aggregate handoff',len(d),'listed files;',
          sum(len(t) for t in d.values() if isinstance(t,pd.DataFrame)),'CSV rows')
if __name__=='__main__':main(Path(sys.argv[1]))
