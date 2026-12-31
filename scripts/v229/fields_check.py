"""Independent public P2c table-only tests; no inputs, plotting or fitting required."""
from pathlib import Path
from hashlib import sha256
import sys
import pandas as pd
import numpy as np

def cov(a,name):
    e,m,n=(a[name+s].to_numpy(float) for s in ['EE','EN','NN'])
    return np.stack([e,m,m,n],axis=1).reshape(-1,2,2)
def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-10)
def check(root):
    root=Path(root)
    def read(name):
        return pd.read_csv(root/('06_'+name+'.csv'),float_precision='round_trip')
    src=read('single');curves=read('curves');fields=read('field_errors')
    splits=read('halves');train=read('training');scores=read('scores')
    gal=read('galaxy_selection')
    assert (gal.B+gal.extra==gal.without_star).all() and (gal.without_star<=gal.parent).all()
    assert (splits.fields+splits.unavailable==splits.eligible).all()
    assert (fields.n>=10).all() and (fields.block.between(0,767)).all()
    assert (fields.fold==fields.block.map(lambda n:int(sha256(('229fold:'+str(n)).encode()).hexdigest(),16)%5)).all()
    s=src[(src['pop']=='Gaia')&(src['sample']=='all')].iloc[0]
    c=curves[(curves['pop']=='Gaia')&(curves['sample']=='full')].iloc[0]
    assert s.n==42629 and s.inside68==38446 and s.inside95==41649
    assert c.fields==221 and c.sources==42534 and c.inside68==57 and c.inside95==118
    close([c.E_nmad,c.N_nmad,c.E_medSE,c.N_medSE,c.rms],
          [.4798442872495722,.44113693314316904,.25385687319678263,.257860379897843,.7270984163865418])
    assert not fields[['pop','field']].duplicated().any()
    for name,d in fields.groupby('pop'):
        a=curves[curves['pop']==name].set_index('sample')
        full=a.loc['full']
        assert full.fields==len(d) and full.sources==d.n.sum()
        for n in [5,10,20,50,100]:
            assert (d.n>=n).sum()==a.loc['avail_'+str(n),'fields']
            assert (d.n>=100).sum()==a.loc['fixed100_'+str(n),'fields']
        assert len(set(a.loc[['paired_0.1','paired_0.2','paired_0.5','paired_1.0'],'fields']))==1
        x=d[['E','N']].to_numpy(float)
        close(x.mean(0),np.array([full.E_mean,full.N_mean]))
        close(np.quantile(np.hypot(*x.T),[.68,.95]),[full.p68,full.p95])
        v=cov(d,'V');close(v,cov(d,'I')+cov(d,'R')+cov(d,'X'))
        assert (np.linalg.eigvalsh(v)>0).all()
        assert not (np.linalg.eigvalsh(cov(d,'R')) < -1.e-9).any()
        out=d.SEE.notna().values
        for i,g in d.groupby('fold'):
            t=(d.fold!=i).to_numpy()
            ev=train.loc[(train['pop']==name)&(train.fold==i)&(train.method=='primary')].iloc[0]
            assert ev.train==t.sum() and ev.held==len(g)
            if ev.status=='lowSupport':
                assert g.SEE.isna().all()
                continue
            vals,vec=np.linalg.eigh(np.cov(x[t],rowvar=False)-v[t].mean(0))
            S=vec@np.diag(np.maximum(0,vals))@vec.T
            close(cov(g,'S'),np.repeat(S[None],len(g),axis=0))
            short=g[['E','N']].to_numpy(float)
            for header,test in [('base_',v[~t]),('plus_',v[~t]+S)]:
                y=np.linalg.solve(np.linalg.cholesky(test),short[...,None])[...,0]
                q2=(y*y).sum(axis=1)
                close(g[header+'D'],np.sqrt(q2))
                close(g[header+'nll'],np.log(2*np.pi)+.5*(np.log(np.linalg.det(test))+q2))
                for p in [68,95]:
                    q=-2*np.log(1-p/100)
                    close(g[header+'area'+str(p)],q*np.pi*np.sqrt(np.linalg.det(test)))
                    assert np.array_equal(g[header+'inside'+str(p)],q2<=q)
        if out.sum()<5:continue
        h=d[out]
        records=scores[(scores['pop']==name)&(scores['method']=='primary')&(scores['subset']=='all')]
        assert len(records)==1
        p=records.iloc[0]
        assert p.fields==len(h)
        cell=h.block.values
        u,j,n=np.unique(cell,return_inverse=True,return_counts=True)
        assert p.blocks==len(u)
        draws=np.random.default_rng(229).multinomial(len(u),np.ones(len(u))/len(u),2000)
        num=draws@n
        for key in ['delta','base_inside68','base_inside95','plus_inside68','plus_inside95']:
            delta=h.plus_nll-h.base_nll if key=='delta' else h[key]
            bs=draws@np.bincount(j,weights=delta)/num
            close(p[key],delta.mean());close([p[key+'_lo'],p[key+'_hi']],np.percentile(bs,[2.5,97.5]))
        assert p.scorePass==(p.delta_hi<0)
        for r in [68,95]:
            k='inside'+str(r)
            w=r/100
            assert (p['pass'+str(r)]==1)==(abs(p['plus_'+k]-w)<abs(p['base_'+k]-w)
              or p['plus_'+k+'_lo']<=w<=p['plus_'+k+'_hi'])
    print('P2c public-only: Gaia 42629/42534/221; fields, signatures, draws and fold predictions verified:',len(fields))
if __name__=='__main__':check(sys.argv[1])
