"""Verify v2.30 cluster tables from public numerics only, with pinned v2.29 inputs."""
import argparse
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
from statistics import NormalDist

ANCHOR='da1519f080340b0168bf461ea493b9e39edebf58'
K=['cluster','layer']

def read(p):
    return json.loads(p.read_text(encoding='utf-8'))

def verify(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-8,atol=1e-8)

def historical(p):
    m=pd.read_csv(p/'04_clusters_motion.csv')
    g=pd.read_csv(p/'04_clusters_gates.csv')
    h=read(p/'04_clusters_profile.json')
    profiles={f['name']:f for f in h['profiles']}
    assert len(g)==45 and len(profiles)==15 and not g.duplicated(K).any()
    alpha=g.area_on/g.area_off
    z=(g.n_on-g.n_off*alpha)/np.sqrt(g.n_on+g.n_off*alpha**2)
    verify(g.Z,z)
    accepted=(g.coverage_on>=.50)&(g.coverage_off>=.50)&(g.n_on>=30)&(g.n_off>0)&(z>4.)
    np.testing.assert_array_equal(accepted,g.passed)
    m0=g.loc[accepted].merge(m[m.variant=='net'],on=K,validate='one_to_one')
    counts={}
    for k,rows in m0.groupby('layer'):
        old=np.array([np.linalg.norm(np.subtract(profiles[c]['published'],profiles[c]['gaia']))
                      for c in rows.cluster]) if k=='native' else np.hypot(rows.X_bias_E,rows.X_bias_N)
        t=np.hypot(rows.T_bias_E,rows.T_bias_N)
        n95=0
        for _,e in rows.iterrows():
            r=np.subtract(vec(e),profiles[e.cluster]['gaia'])
            cov=C(e,'T_full')+np.diag(np.square(profiles[e.cluster]['sigma']))
            verify(r@np.linalg.solve(cov,r),e.T_chi2)
            n95+=int(e.T_chi2<=-2*np.log(.05))
        counts[k]=dict(n=int(len(rows)),X='paper' if k=='native' else 'same',rms_X=float(np.sqrt(np.mean(old**2))),
                       rms_T=float(np.sqrt(np.mean(t**2))),smaller=int((t<old).sum()),inside95=n95)
    assert [counts[k]['n'] for k in ('native','common','point')]==[13,7,10]
    assert [counts[k]['inside95'] for k in ('native','common')]==[5,3]
    verify(np.round([counts[k][a] for k in ('native','common') for a in ('rms_X','rms_T')],3),
                     [2.390,1.516,4.525,2.037])
    files={}
    for pattern in ['04_clusters_*','05_ngc5466_*']:
        for q in sorted(p.glob(pattern)):
            name='results/plot_data/v229/'+q.name
            files[name]=dict(bytes=q.stat().st_size,sha256=hashlib.sha256(q.read_bytes()).hexdigest(),
                             rows=(len(pd.read_csv(q)) if q.suffix=='.csv' else None))
    return dict(commit=ANCHOR,profiles=counts,files=files),g,m

def vec(e,p='T'):
    return np.array([e[p+'_E'],e[p+'_N']],float)
def C(e,p='total',asym=False):
    return np.array([e[p+'_'+i] for i in ['EE','EN','NE' if asym else 'EN','NN']],float).reshape(2,2)
def get(m,**where):
    for k,v in where.items():m=m.loc[m[k]==v]
    assert len(m)==1,where
    return m.iloc[0]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=Path('results/plot_data/v230/clusters'))
    parser.add_argument('--v229',type=Path,default=Path('results/plot_data/v229'))
    parser.add_argument('--pin-only',action='store_true',help='first registration only, before delivery')
    a=parser.parse_args()
    assert __debug__
    rec,prev,marks=historical(a.v229)
    p=a.data
    cap=p/'v229_history.json'
    if a.pin_only:
        p.mkdir(parents=True,exist_ok=True)
        with cap.open('x') as f:json.dump(rec,f,indent=2,sort_keys=True);f.write('\n')
        print('prior only',rec['profiles'])
        return
    old=read(cap)
    for k,v in old['files'].items():assert rec['files'][k]==v
    assert rec['commit']==old['commit']
    for k,r in rec['profiles'].items():
        for name,z in r.items():
            if isinstance(z,str):assert z==old['profiles'][k][name]
            else:verify(z,old['profiles'][k][name])
    geo=read(p/'geometry.json')
    ngc=geo['ngc']
    cc={x['cluster']:x for k,x in geo.items() if k!='ngc'}
    gates=pd.read_csv(p/'gates.csv')
    motions=pd.read_csv(p/'motion.csv')
    moves=pd.read_csv(p/'paired.csv')
    support=pd.read_csv(p/'arm_support.csv')
    blank=pd.read_csv(p/'blank.csv')
    special=pd.read_csv(p/'ngc_contrast.csv')
    previous=pd.read_csv(a.v229/'05_ngc5466_models.csv')
    assert len(gates)==28 and len(support)==70 and len(blank)==56
    assert not gates.duplicated(K+['side']).any()
    for item in read(p/'bins.json')['rows']:
        verify(np.sum(item['counts'])+item['outside'],item['n'])
        verify(item['n'],get(support,**{k:item[k] for k in K+['arm']}).n)
    for _,r in gates.iterrows():
        key={k:r[k] for k in K}
        m=get(support,**key,arm='on')
        b=get(support,**key,arm=r.side)
        beta=m.area/b.area
        net=m.n-beta*b.n
        z=net/np.sqrt(m.n+beta**2*b.n)
        verify([m.n,b.n,beta,net,z],[r.n_on,r.n_off,r.alpha,r.net_n,r.Z])
        assert bool(r.passed)==(min(m.coverage,b.coverage)>=.5 and m.n>=30 and b.n>0 and z>4)
        if r.side=='old' and r.layer not in ('bright','faint'):
            ref=get(prev,**key)
            for j in ['n_on','n_off','alpha','passed','Z']:verify(ref[j],r[j])
    for _,r in blank.iterrows():
        key={k:r[k] for k in K}
        pct=r.area_B/r.area_A
        verify(r.n_B-r.n_A*pct,r.count_difference)
        back=get(blank,**key,predictor=r.observed,observed=r.predictor)
        verify(r.count_difference,-back.count_difference*pct)
        if np.isfinite(r.T_E):
            verify(vec(r),vec(r,'sum_B')-pct*vec(r,'sum_A'))
            verify(vec(r),-pct*vec(back))
            verify(C(r),C(back)*pct**2)
    for _,e in pd.concat([motions,moves,special],ignore_index=True).iterrows():
        ref=ngc if pd.isna(e.cluster) or e.layer in ('bright','faint') else cc[e.cluster]
        cov=np.array(ref['external']) if e.external_added else 0.
        verify(C(e),C(e,'independent')+C(e,'shared')+cov)
        assert np.linalg.eigvalsh(C(e)).min()>-1e-10
        h=NormalDist().inv_cdf(1-.025/e.family)*np.sqrt(np.diag(C(e)))
        verify(vec(e,'delta')-h,vec(e,'lo'));verify(vec(e,'delta')+h,vec(e,'hi'))
        verify(vec(e,'delta'),vec(e)-np.array(ref['reference']) if e.external_added else vec(e))
    for _,r in motions.iterrows():
        key={k:r[k] for k in K}
        if r.model.startswith('net_'):
            side=r.model[4:]
            u=get(gates,**key,side=side)
            on=get(motions,**key,model='target')
            off=get(motions,**key,model='side_'+side)
            numerator=u.n_on*vec(on)-u.alpha*u.n_off*vec(off)
            verify(numerator,vec(u,'numerator'))
            verify(numerator/u.net_n,vec(r))
            verify(r.effective,u.Z**2)
            if side=='old' and r.layer not in ('bright','faint'):
                ref=get(marks,**key,variant='net')
                verify(vec(r),vec(ref))
                verify(C(r),C(ref,'T_full')+C(ref,'external'))
    pub=pd.read_csv(p/'paired_status.csv')
    assert len(pub)==9
    assert len(pub[~pub.layer.isin(['bright','faint'])])==7
    for _,s in pub.iterrows():
        key={k:s[k] for k in K}
        assert min(get(gates,**key,side=k).passed for k in ('old','new'))==1
        if s.published:
            entry=get(moves,**key,comparison='new_minus_old')
            for axis in 'EN':
                assert int(entry['lo_'+axis]*entry['hi_'+axis]>0)==s[axis+'_excludes_zero']
        else:
            assert min(get(gates,**key,side=k).n_off for k in ('old','new'))<5
    for _,r in moves.iterrows():
        key={k:r[k] for k in K}
        a1,a2=r.comparison.split('_minus_')
        e1=get(motions,**key,model='net_'+a1)
        e2=get(motions,**key,model='target' if a2=='target' else 'net_'+a2)
        verify(vec(r),vec(e1)-vec(e2))
        cross=C(r,'cross',True)
        verify(C(r),C(e1,'independent')+C(e2,'independent')+
                        C(e1,'shared')+C(e2,'shared')-cross-cross.T)
    for model,u in special.groupby('model'):
        b=get(u,arm='bright');f=get(u,arm='faint');d=get(u,arm='faint_minus_bright')
        verify(vec(d),vec(f)-vec(b))
        cross=C(d,'cross_BF',True)
        verify(C(d),C(b)+C(f)-cross-cross.T-2*np.array(ngc['external'])*int(b.external_added))
        for r in (b,f,d):
            if model in ['matched1','target','old']:
                oldmodel=dict(matched1='matched1',target='matched1_target',old='matched1_area')[model]
                q=get(previous,model=oldmodel,arm=r.arm if r.arm!='faint_minus_bright' else 'difference')
                verify(vec(q),vec(r));verify(C(q),C(r))
            if '_minus_' in model:
                i,j=model.split('_minus_')
                verify(vec(r),vec(get(special,model=i,arm=r.arm))-vec(get(special,model=j,arm=r.arm)))
    double=pd.read_csv(p/'ngc_double.csv')
    for _,r in double.iterrows():
        verify(vec(r),vec(r,'on')-vec(r,'off'))
        cross=C(r,'cross',True)
        verify(C(r),C(r,'on')+C(r,'off')-cross-cross.T)
        if r['group']=='all':
            verify(vec(r,'on'),vec(get(special,model='target',arm='faint_minus_bright')))
            verify(vec(r,'off'),vec(get(special,model='side_'+r.side,arm='faint_minus_bright')))
    vv=pd.read_csv(p/'ngc_visits.csv')
    np.testing.assert_array_equal(vv.shared_all,vv.iloc[:,3:].min(1)>0)
    assert vv.groupby('axis').shared_all.sum().to_dict()==dict(scan=4,night=9,exposure=12)
    replay=read(p/'ngc_replay.json')
    assert replay['parity']<1.e-5 and replay['n']==1606 and replay['visits']==14461
    cases=pd.read_csv(p/'ngc_leave.csv')
    assert len(cases)==9 and not cases.duplicated(['axis','test']).any()
    drop=pd.read_csv(a.v229/'05_ngc5466_leave.csv')
    for _,r in cases.iterrows():
        q=get(vv,axis=r.axis,rank=r['rank'])
        assert q.shared_all and q.on_bright+q.on_faint==r.n_exposed
        assert r.baseline_target==1518
        retained=r.eligible_bright+r.eligible_faint
        if r.test=='delete_members':
            verify(retained,1518-r.n_exposed)
            oldgroup=dict(scan='SDSS_scan',night='NSC_night',exposure='NSC_frame')[r.axis]
            u=get(drop,group=oldgroup,rank=r['rank'])
            verify(vec(r,'before_difference'),vec(u,'difference'))
            verify(vec(r,'change_difference'),[0,0])
        else:verify(retained,(1518 if r.test=='refit_retained' else r.n_exposed)-r.lost_after_removal)
        for tag in ('bright','faint','difference'):
            verify(vec(r,'change_'+tag),vec(r,'after_'+tag)-vec(r,'before_'+tag))
        for label in ('before','after','change'):
            verify(vec(r,label+'_difference'),vec(r,label+'_faint')-vec(r,label+'_bright'))
    print('v230 clusters verified',rec['profiles'],dict(gates=len(gates),blank=len(blank),pairs=len(moves),
          ngc_models=special.model.nunique(),private=read(p/'verification.json')['private_contrasts']))
if __name__=='__main__':main()
