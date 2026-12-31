"""Cross-check the P2c pressure tests from released P2b and repeated-measurement rows."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

def stress(path):
    path=Path(path)
    test=pd.read_csv(path/'06_repeat.csv')
    assert not test.duplicated(['pop','rlo','scans','test','unit']).any()
    assert (test.used<=test.sampled).all() and (test.sampled<=test.parent).all()
    assert (test.groupby(['pop','rlo','scans']).sampled.first().sum()==6144)
    q=test.loc[(test['pop']=='star')&(test.rlo==22.5)&(test.unit=='source')]
    for k,t,inside,n in [('one','late',312,370),('many','late',303,363),('many','both',347,363)]:
        f=q[(q.scans==k)&(q.test==t)].iloc[0]
        assert f.used==f.residuals==n and f.count_in95==inside
        np.testing.assert_allclose(f.p_in95,inside/n,atol=1.e-9)
    d=test[test.unit=='row']
    for kind in ['in68','in95','Dgt5']:
        np.testing.assert_allclose(d['p_'+kind],d['count_'+kind]/d.residuals,atol=1.e-9)
    g=pd.read_csv(path/'04_clusters_gates.csv')
    m=pd.read_csv(path/'04_clusters_motion.csv')
    assert len(g)==45 and g.cluster.nunique()==15
    a=g[g.passed==1].merge(m[m.variant=='net'],on=['cluster','layer'],validate='1:1')
    assert len(a)==g.passed.sum()
    for label,f in a.groupby('layer'):
        x=f[['T_bias_E','T_bias_N']].values
        def v(p):
            return f[[p+j for j in ['EE','EN','EN','NN']]].values.reshape(-1,2,2)
        np.testing.assert_allclose(v('T_full_'),v('T_independent_')+v('T_shared_'),atol=1e-10)
        C=v('T_full_')+v('external_')
        z=np.linalg.solve(np.linalg.cholesky(C),x[...,None])
        chi2=(z*z).sum(axis=(1,2))
        np.testing.assert_allclose(chi2,f.T_chi2,atol=1e-9)
        inc=[int((chi2<=-2*np.log(prob)).sum()) for prob in [.32,.05]]
        assert [len(x),*inc]==dict(common=[7,0,3],native=[13,4,5],point=[10,4,6])[label]
        print(label,len(x),inc,np.sqrt((x*x).sum()/len(f)),np.median(np.sqrt(np.diagonal(C,axis1=1,axis2=2)),axis=0))

if __name__=='__main__':stress(sys.argv[1])
