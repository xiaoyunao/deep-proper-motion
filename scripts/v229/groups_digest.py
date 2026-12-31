"""v2.29 public-only readback and exact paired seven-cluster bootstrap. No private dependencies."""
import argparse
from collections import Counter
from itertools import combinations_with_replacement
import json
from math import factorial, prod
from pathlib import Path

import numpy as np
import pandas as pd

OLD7=['NGC 4147','NGC 5024','NGC 5053','NGC 5466','NGC 7078','NGC 7089','Palomar 5']
LAYERS=['native','common','point']
METHODS=['X','J','T','literature']


def agree(u,v,atol=1.e-8):
    np.testing.assert_allclose(u,v,atol=atol,rtol=1.e-9)


def vec(r,k):
    return np.array([r[k+'_E'],r[k+'_N']])


def cov(r,k):
    return np.array([[r[k+'_EE'],r[k+'_EN']],[r[k+'_EN'],r[k+'_NN']]])


def ellipse(f):
    return {str(x):int((f<=-2*np.log(1-x/100)).sum()) for x in (68,95)}


def exact(baseline,new):
    # Symmetry of the two statistics collapses 823543 sequences to 1716 multisets.
    n=len(baseline)
    assert n==7
    vectors=list(combinations_with_replacement(range(n),n))
    weight=[factorial(n)//prod(factorial(c) for c in Counter(v).values()) for v in vectors]
    assert sum(weight)==n**n
    def describe(v):
        full=np.repeat(v,weight)
        lo,hi=np.quantile(full,[.025,.975])
        return dict(lo=lo,hi=hi,positive=int(np.sum(full>0)))
    out={'draws':sum(weight),'distinct_multisets':len(weight)}
    for op,m in [('median',lambda x:np.median(x,axis=-1)),('RMS',lambda x:np.sqrt(np.mean(x*x,axis=-1)))]:
        a=m(baseline[np.array(vectors)])
        b=m(new[np.array(vectors)])
        out[op+'_improvement']=describe(100*(1-b/a))
        out[op+'_before_minus_after']=describe(a-b)
    return out


def readout(root):
    def tab(k):return pd.read_csv(root/(k+'.csv'))
    def meta(k):return json.loads((root/(k+'.json')).read_bytes())
    a=tab('04_clusters_gates')
    flow=tab('04_clusters_flow')
    cnt=tab('04_clusters_counts')
    sect=tab('04_clusters_sector')
    pm=tab('04_clusters_motion')
    prof=meta('04_clusters_profile')
    q={f['name']:f for f in prof['profiles']}
    assert len(a)==45 and len(q)==15 and len(flow)==15*2*9
    assert a.groupby('layer').passed.sum().to_dict()=={'common':7,'point':10,'native':13}
    assert a[(a.layer=='common')&(a.passed==1)].cluster.tolist()==OLD7
    assert not a.duplicated(['cluster','layer']).any()
    assert not pm.duplicated(['cluster','layer','variant']).any()
    d=meta('04_clusters_cmd')
    assert len(d['rows'])==120
    for row in d['rows']:
        h=np.asarray(row['counts'])
        assert h.shape==(len(d['r_edges'])-1,len(d['colour_edges'])-1)
        assert (h>=-1).all() and (h[h>0]>=5).all()
        assert h[h>=0].sum()==row['visible'] and row['suppressed']+row['visible']==row['n']
        assert (h==-1).sum()<=row['suppressed']<=4*(h==-1).sum()
    net={}
    groups={}
    for layer in LAYERS:
        u=a[a.layer==layer].set_index('cluster')
        ix=u.index[u.passed==1]
        groups[layer]=list(ix)
        f=pm[pm.layer==layer]
        for name,r in u.iterrows():
            nm=r.n_on-r.alpha*r.n_off
            agree(r.Z,nm/np.sqrt(r.n_on+r.alpha**2*r.n_off))
            assert (min(r.coverage_on,r.coverage_off)>=.5 and r.n_on>=30 and r.n_off>0 and r.Z>4)==bool(r.passed)
            s=sect[(sect.cluster==name)&(sect.layer==layer)]
            assert len(s)==4
            c=cnt[(cnt.cluster==name)&(cnt.layer==layer)]
            for arm in ['on','off']:
                n=r['n_'+arm]
                assert s['n_'+arm].sum()==n and (c.groupby('group')['n_'+arm].sum()==n).all()
                agree(s['area_'+arm].sum(),r['area_'+arm])
                y=flow[(flow.cluster==name)&(flow.arm==arm)]
                assert y[y.stage==('CMD' if layer=='native' else layer)].n.iloc[0]==n
            if r.passed:
                sign=1/(r.n_on+r.alpha**2*r.n_off)
                m=f[(f.cluster==name)&(f.variant=='net')].iloc[0]
                agree(m.effective,sign*nm*nm)
                agree(cov(m,'T_full'),cov(m,'T_independent')+cov(m,'T_shared'))
                obs=vec(m,'T')-q[name]['gaia']
                agree(obs,vec(m,'T_bias'))
                agree(m.T_norm,np.linalg.norm(obs))
                agree(m.T_chi2,obs@np.linalg.solve(cov(m,'T_full')+cov(m,'external'),obs))
        base=f[f.variant=='net'].set_index('cluster').loc[ix].copy()
        base['literature_norm']=[np.linalg.norm(np.subtract(q[k]['published'],q[k]['gaia'])) for k in ix]
        for j,label in enumerate('EN'):
            base['literature_bias_'+label]=[q[k]['published'][j]-q[k]['gaia'][j] for k in ix]
        net[layer]=base
    def summary(layer,names):
        z=net[layer].loc[names]
        res=dict(n=len(z),clusters=list(names),T_ellipse=ellipse(z.T_chi2))
        b=z.T_norm.values
        if layer!='native':
            xcov=[]
            for _,row in z.iterrows():
                d=vec(row,'X_bias')
                xcov.append(d@np.linalg.solve(cov(row,'X_diagonal')+cov(row,'external'),d))
            res['X_diagonal_ellipse_only']=ellipse(np.array(xcov))
        for m in METHODS:
            if m=='X' and layer=='native':continue
            d=z[m+'_norm'].values
            one=dict(median=float(np.median(d)),RMS=float(np.sqrt(np.mean(d*d))))
            for label in 'EN':
                v=z[m+'_bias_'+label].values
                one['mean_'+label]=float(np.mean(v))
                one['median_'+label]=float(np.median(v))
            if m!='T':
                one.update(smaller_T=int((b<d).sum()),
                  median_gain=100*(1-np.median(b)/np.median(d)),
                  RMS_gain=100*(1-np.sqrt(np.mean(b*b)/np.mean(d*d))))
                if layer=='common' and names==OLD7:one['paired_exact']=exact(d,b)
            res[m]=one
        return res
    sample={}
    for layer in LAYERS:
        sample[layer]={'own':summary(layer,groups[layer])}
        for right in LAYERS:
            if right!=layer:
                common=[x for x in groups[layer] if x in groups[right]]
                sample[layer]['same_as_'+right]=summary(layer,common)
        sample[layer]['all_three']=summary(layer,[x for x in q if all(x in g for g in groups.values())])
        others=[x for x in groups[layer] if x not in OLD7]
        if others:sample[layer]['added']=summary(layer,others)
    j=sample['common']['own']
    agree([j[k]['median'] for k in ['X','T','literature']],[4.533,1.569,1.930],atol=.001)
    agree([j[k]['RMS'] for k in ['X','T','literature']],[4.525,2.037,2.520],atol=.001)
    loo={k:summary('common',[x for x in OLD7 if x!=k]) for k in OLD7}
    shared=a[a.layer=='common'].set_index('cluster')
    ng=pm[(pm.cluster=='NGC 5466')&(pm.layer=='common')].set_index('variant')
    x=shared.loc['NGC 5466']
    assert x.n_on==251 and x.n_off==75
    scale=x.alpha*x.n_off/x.net_n
    result=dict(on=int(x.n_on),off=int(x.n_off),area_ratio=x.alpha,off_share=x.alpha*x.n_off/x.n_on,
                normalization=x.n_on/x.net_n,side_factor=scale)
    for k in METHODS[:3]:
        u=vec(ng.loc['target'],k)
        b=vec(ng.loc['side'],k)
        diff=scale*(u-b)
        agree(u+diff,vec(ng.loc['net'],k))
        result[k]=dict(target=u.tolist(),side=b.tolist(),bias_before=vec(ng.loc['target'],k+'_bias').tolist(),
            net=(u+diff).tolist(),shift=diff.tolist(),bias_after=vec(ng.loc['net'],k+'_bias').tolist())
    frames=tab('05_ngc5466_models')
    geo=meta('05_ngc5466_geometry')
    records={}
    for name,f in frames.groupby('model'):
        bright,faint,d=[r for _,r in f.iterrows()]
        delta=vec(faint,'T')-vec(bright,'T')
        agree(delta,vec(d,'T'))
        fb=np.array([d['cross_'+t] for t in ['EE','EN','NE','NN']]).reshape(2,2)
        calc=cov(faint,'total')+cov(bright,'total')-2*np.asarray(geo['external_cov'])-fb-fb.T
        agree(calc,cov(d,'total'))
        agree(np.sqrt(np.diag(calc)),vec(d,'T_sigma'))
        records[name]=dict(difference=delta.tolist(),bright_E=bright.T_residual_E,faint_E=faint.T_residual_E,
              bright_E_pass=bool(abs(bright.T_residual_E)<1),faint_E_pass=bool(abs(faint.T_residual_E)<1),
              difference_N_pass=bool(abs(delta[1])<.5))
    checks=tab('05_ngc5466_leave')
    meaning={}
    for name,f in checks.groupby('group'):
        h=f.dropna(subset=['difference_N'])
        fields={k:[float(h[k].min()),float(h[k].max())] for k in ['difference_N','bright_E','faint_E']} if len(h) else {}
        meaning[name]=dict(n=len(f),supported=len(h),ranges=fields)
    return dict(samples=sample,leave_out=loo,ngc_uniform=result,ngc_contrasts=records,ngc_leave=meaning)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('directory',type=Path)
    p.add_argument('--emit',action='store_true')
    args=p.parse_args()
    stats=readout(args.directory)
    dest=args.directory/'04_clusters_comparison.json'
    value=json.dumps(stats,allow_nan=False,sort_keys=True,indent=2)+'\n'
    if args.emit and not dest.exists():
        with dest.open('x') as fp:fp.write(value)
    other=json.loads(dest.read_bytes())
    def check(x,y):
        if isinstance(x,dict):
            assert x.keys()==y.keys()
            for k,v in x.items():check(v,y[k])
        elif isinstance(x,(int,float)):agree(x,y)
        else:assert x==y
    check(stats,other)
    print('P2b public check passed',stats['samples']['common']['own']['T'])


if __name__=='__main__':main()
