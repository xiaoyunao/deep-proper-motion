"""P2b supplementary grouped sensitivities and independent readback from aggregate files only."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from groups_digest import readout,agree,vec,cov,LAYERS,OLD7


def evaluate(root):
    summary=readout(root)
    def read(name):return pd.read_csv(root/(name+'.csv'))
    a=read('04_clusters_gates')
    b=read('04_clusters_motion')
    c=read('04_clusters_flow')
    d=read('05_ngc5466_models')
    f=read('05_ngc5466_leave')
    s=read('05_ngc5466_support')
    assert tuple(s.groupby('on')[['bright','faint']].sum().to_numpy().ravel())==(29,59,818,700)
    loc=json.loads((root/'05_ngc5466_geometry.json').read_bytes())
    alpha=loc['alpha']
    agree(alpha,loc['area'][0][1]/loc['area'][1][1])
    assert len(f)+sum(loc['omitted_n_lt5'].values())==loc['groups']
    for _,row in f.iterrows():
        if np.isfinite(row.difference_N):
            agree(vec(row,'faint')-vec(row,'bright'),vec(row,'difference'))
    for _,row in d.iterrows():
        cc=cov(row,'independent')+cov(row,'shared')
        if row.arm!='difference':
            cc+=loc['external_cov']
        agree(cc,cov(row,'total'))
        agree(np.sqrt(np.diag(cc)),vec(row,'T_sigma'))
        observed=vec(row,'T_residual')
        agree(vec(row,'T')-observed,loc['external'] if row.arm!='difference' else [0,0])
        agree(observed,(vec(row,'lower_joint')+vec(row,'upper_joint'))/2)
        agree(vec(row,'upper_joint')-observed,2.3939797998185104*vec(row,'T_sigma'))
    for arm in ['bright','faint']:
        h=d[d.arm==arm].set_index('model')
        u,v=h.loc['matched1_target'],h.loc['side']
        agree((u.n_on*vec(u,'T')-alpha*v.n_off*vec(v,'T'))/(u.n_on-alpha*v.n_off),vec(h.loc['matched1_area'],'T'))
    for _,r in a.iterrows():
        rows=c[c.cluster==r.cluster]
        for arm in ['on','off']:
            v=rows[rows.arm==arm].set_index('stage')
            assert (np.diff(v.n)<=0).all()
            link={'native':'CMD','common':'common','point':'point'}[r.layer]
            assert v.loc[link,'n']==r['n_'+arm]
        z=b[(b.cluster==r.cluster)&(b.layer==r.layer)].set_index('variant')
        if not {'target','side','net'}<=set(z.index):continue
        on,side,net=z.loc['target'],z.loc['side'],z.loc['net']
        for k in (['J','T'] if r.layer=='native' else ['X','J','T']):
            agree((r.n_on*vec(on,k)-r.alpha*r.n_off*vec(side,k))/r.net_n,vec(net,k))
    req=summary['samples']
    records=[]
    for layer in LAYERS:
        fit=b[(b.layer==layer)&(b.variant=='net')].set_index('cluster')
        for label in ['own','all_three','added']:
            if label not in req[layer]:continue
            g=fit.loc[req[layer][label]['clusters']]
            n=len(g)
            order=np.random.default_rng(229).integers(n,size=(2000,n))
            for method in ['J','X']:
                if layer=='native' and method=='X':continue
                x=g[method+'_norm'].values
                t=g.T_norm.values
                for metric,ag in [('median',lambda v:np.median(v,axis=-1)),('RMS',lambda v:np.sqrt(np.mean(v*v,axis=-1)))]:
                    points=np.array([ag(x),ag(t)])
                    gain=100*(1-points[1]/points[0])
                    agree(points[0],req[layer][label][method][metric])
                    draws=100*(1-ag(t[order])/ag(x[order]))
                    lo,hi=np.quantile(draws,[.025,.975])
                    records.append(dict(layer=layer,sample=label,baseline=method,n=n,point_smaller_T=int((t<x).sum()),
                        metric=metric,before=points[0],after=points[1],gain=gain,lo=lo,hi=hi,positive=int((draws>0).sum()),
                        draws=len(order),seed=229))
    return pd.DataFrame(records)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('path',type=Path)
    p.add_argument('--emit',action='store_true')
    a=p.parse_args()
    data=evaluate(a.path)
    d=a.path/'04_clusters_paired.csv'
    if a.emit and not d.exists():
        with d.open('x') as f:data.to_csv(f,index=False)
    pd.testing.assert_frame_equal(data,pd.read_csv(d),check_exact=False,rtol=1.e-9,atol=1.e-9)
    print('P2b supplementary aggregate readback passed:',len(data))
