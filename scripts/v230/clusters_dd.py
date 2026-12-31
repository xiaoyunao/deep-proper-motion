"""Descriptive NGC 5466 target-minus-side difference of faint-minus-bright means."""
import numpy as np
import pandas as pd
from clusters import ROOT, PUB, g, Signed, field, xy

def main():
    m=g.read(ROOT/'seal.json')
    t,d=field('ngc',m)
    reference=Signed(t,d)
    q=pd.read_parquet(ROOT/'ngc_visits.parquet')
    q=q[q.physical_id.isin(t.physical_id)].copy()
    q['scan']=q.group.astype(str).str.rsplit(':',n=1).str[0]
    by={}
    for tag,col in [('scan','scan'),('night','night'),('exposure','exposure_id')]:
        u=q[q.survey.eq('SDSS')==(tag=='scan')]
        by[tag]={i:set(a) for i,a in u.groupby(col)['physical_id']}
    out=[]
    arm=np.array([~t.faint,t.faint],bool)
    def contrast(pair):
        return pair[1]/pair[1].sum()-pair[0]/pair[0].sum()
    for name,sel in [('old',t.off),('new',~(t.on|t.off))]:
        g1=arm&t.on.to_numpy();g2=arm&sel.to_numpy()
        a,b=contrast(g1),contrast(g2)
        for tag,keys in [('all',{}),*by.items()]:
            if tag=='all':i,j=a,b;count=1
            else:
                # Common target and side support. Equal vote per qualifying visit group.
                pairs=[]
                for ids in keys.values():
                    x=t.physical_id.isin(ids).to_numpy()
                    if min(np.vstack([g1,g2])@x.astype(int))>=5:
                        pairs.append([contrast(g1&x),contrast(g2&x)])
                if not pairs:continue
                i,j=np.mean(pairs,axis=0)
                count=len(pairs)
            diff=i-j
            e=reference.row(diff)
            pm,measurement,ref=g.conditional(t,diff,d['center'])
            np.testing.assert_allclose(pm,[e['T_E'],e['T_N']],atol=1e-8)
            np.testing.assert_allclose((measurement+ref)[np.triu_indices(2)],
                                       [e['total_EE'],e['total_EN'],e['total_NN']],atol=1e-8)
            r=dict(side=name,group=tag,accepted=count,n_on=np.count_nonzero(i),n_off=np.count_nonzero(j),
                **g.v2('on',i@reference.y),**g.v2('off',j@reference.y),
                **g.mat('on',sum(reference.cross(i,i))),**g.mat('off',sum(reference.cross(j,j))),
                **xy('cross',sum(reference.cross(i,j))),**e)
            out.append(r)
    g.PUBLIC=PUB
    g.emit('ngc_double',out)
    print('bright/faint on-side covariance',len(out),flush=True)
if __name__=='__main__':main()
