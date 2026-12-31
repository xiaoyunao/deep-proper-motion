"""Validate public P2a tables in a clean process; derive cluster membership-excess contrasts."""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd

def cluster(frame):
    out=[]
    for layer,t in frame.groupby('layer'):
        assert len(t)==15 and t.cluster.is_unique
        for tag,u in [('planned',t),('original_gate',t[t.passed==1])]:
            for arm in ('B','noStar','extra'):
                a,b=((u.on_dropstar-u.on_B,u.off_dropstar-u.off_B) if arm=='extra' else
                        (u.on_B,u.off_B) if arm=='B' else (u.on_dropstar,u.off_dropstar))
                assert (a>=0).all() and (b>=0).all()
                net=a-u.alpha*b
                out.append(dict(layer=layer,set=tag,clusters=len(u),arm=arm,on=int(a.sum()),off=int(b.sum()),weighted_off=(u.alpha*b).sum(),
                    net=net.sum(),poisson=np.sqrt((a+u.alpha**2*b).sum()),nonpositive=(net<=0).sum()))
    return pd.DataFrame(out)
def check_hist(a):
    counts=np.asarray(a.get('hist',a.get('count')))
    assert (counts>=-1).all() and np.all((counts<1)|(counts>=10))
    assert np.maximum(counts,0).sum()+a['missing']+a['hidden']+a.get('out',a.get('outside'))==a['n']
    assert (counts==-1).sum()<=a['hidden']<=9*(counts==-1).sum()
def run(root,prepare):
    assert __debug__
    required=['02_zero_selection_moments.csv.gz','02_zero_selection_intervals.csv','02_zero_selection_trends.csv.gz',
        '02_zero_selection_density.json','03_geometry_sky_grid.csv.gz','03_geometry_sky_covariance.csv','04_clusters_gates.csv']
    for p in required:assert (root/p).exists(),p
    c=cluster(pd.read_csv(root/required[6]))
    if prepare:c.to_csv(root/'02_zero_selection_cmd.csv',index=False)
    pd.testing.assert_frame_equal(c,pd.read_csv(root/'02_zero_selection_cmd.csv'),check_dtype=False)
    f=pd.read_csv(root/required[0],dtype={'band':str})
    t=f.set_index(['role','band','method','arm'],verify_integrity=True)
    assert t.loc[('first','22','T','B'),'n']==4603 and t.loc[('first','22','T','parent'),'n']==25595
    assert t.loc[('Xcommon','21_23','T','parent'),'n']==1346759
    x=f[f.role.isin(['first','control','all','Xcommon']) & f.band.isin(['lt21','21','22','23','21_23'])]
    n=0
    for (role,band,m),group in x.groupby(['role','band','method']):
        u=group.set_index('arm')
        if {'B','noStar','extra'}.issubset(u.index):
            for col in ['n','n20','n1E','n1N','in20','out20']:
                if u[col].notna().all():assert u.loc['B',col]+u.loc['extra',col]==u.loc['noStar',col]
            for col in ['meanE','meanN']:
                np.testing.assert_allclose(u.loc['B',col]*u.loc['B','n']+u.loc['extra',col]*u.loc['extra','n'],u.loc['noStar',col]*u.loc['noStar','n'],atol=1e-6)
        if m in ('X','J'):
            for arm,row in u.iterrows():
                assert row.n20+row.in20-row.out20==t.loc[(role,band,'T',arm),'n20']
                n+=1
    assert n>90
    a=pd.read_csv(root/required[1],dtype={'band':str})
    for layer in ['first','control']:
        sel=a[(a.role==layer)&(a.arm=='noStar')&(a.metric.isin(['TE','TN']))&(a.band.isin(['21','22']))]
        assert len(sel)==4 and sel.sim_lo.ge(-.30).all() and sel.sim_hi.le(.30).all()
        z=a[(a.role==layer)&(a.arm=='noStar-B')&(a.band.isin(['21','22']))]
        for var in ('p68','frac20'):assert z[z.metric==var].lo.gt(0).all()
        assert z[z.metric=='absTN'].hi.lt(0).all()
    assert not pd.read_csv(root/required[2]).axis.str.startswith('decam_').any()
    d=json.loads((root/required[3]).read_text())
    for record in d['groups'].values():check_hist(record)
    sky=pd.read_csv(root/required[4])
    stats=pd.read_csv(root/required[5])
    for _,r in stats.iterrows():
        subset=sky[(sky.n21>=r.threshold)&(sky.n22>=r.threshold)]
        h=subset[subset['pop']==r['pop']]
        if r.matched_cells:h=h[h.ring32.isin(subset[subset['pop']!=r['pop']].ring32)]
        assert len(h)==r.cells and h.ring8.nunique()==r.blocks
        for axis in 'EN':
            key=r.method+'_'+axis
            signed=np.cov(h[key+'21'],h[key+'22'],ddof=0)[0,1]
            np.testing.assert_allclose(signed,r[axis],rtol=1e-10,atol=1e-10)
    if not prepare:
        d=json.loads((root/'03_geometry_sky_observations.json').read_text())
        for row in d['density']:check_hist(row)
        v=pd.read_csv(root/'03_geometry_sky_positions.csv.gz')
        assert v.query('cut=="full"').n.sum()==d['visits']
        z=pd.read_csv(root/'03_geometry_sky_roles.csv')
        assert z.n.sum()==d['visits'] and z.max_component_error_mas.max()<.001
        assert (z.dcr_on.sum(),z.static_on.sum(),z.mag_on.sum())==(183358,147825,149465)
        assert z.loc[~z.pointlike,['mag_on','static_on']].sum().sum()==0
        assert v[v.kind.eq('APO/r')].dcr.sum()==0
        rows=pd.read_csv(root/'03_geometry_sky_selection.csv.gz')
        for _,s in pd.read_csv(root/'03_geometry_sky_split.csv').iterrows():
            if s.matched_cells:continue
            x=rows[(rows.band==21)&(rows.layer==s.layer21)]
            y=rows[(rows.band==22)&(rows.layer==s.layer22)]
            m=x.merge(y,on='cell',validate='one_to_one')
            assert len(m)==s.cells
            np.testing.assert_allclose(sum(np.cov(m[k+'_x'],m[k+'_y'],ddof=0)[0,1] for k in 'EN'),s.trace,atol=1e-10)
    print('P2a public closure',n,'paired tail tests',len(stats),'sky checks',len(c),'CMD selections')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--prepare',action='store_true')
    args=p.parse_args();run(args.root,args.prepare)
