"""Public paired spatial contrast on identical supported cells. No graphics."""
from pathlib import Path
import argparse
import pandas as pd,numpy as np

def compare(grids,left,right,desc):
    keys=sorted(set(sum((list(pair) for pair in left+right),[])))
    cells=grids[keys[0]].index
    for key in keys:cells=cells.intersection(grids[key].index)
    if len(cells)<20:return []
    blocks=grids[keys[0]].loc[cells,'ring8']
    l,idx,counts=np.unique(blocks,return_inverse=True,return_counts=True)
    if len(l)<10:return []
    bag=np.random.default_rng(229).multinomial(len(l),np.full(len(l),1/len(l)),2000)
    bag=np.vstack([np.ones(len(l)),bag])
    def moments(p):
        x,y=[grids[u].loc[cells,['E','N']].values for u in p]
        a=np.zeros((len(l),6));np.add.at(a,idx,np.column_stack([x,y,x*y]))
        vals=(bag@a)/(bag@counts[:,None])
        return vals[:,4:]-vals[:,:2]*vals[:,2:4]
    a=np.mean([moments(pair) for pair in left],axis=0)
    b=np.mean([moments(pair) for pair in right],axis=0)
    delta=a-b
    results=[]
    for tag,x in [('E',delta[:,0]),('N',delta[:,1]),('trace',delta.sum(1))]:
        lo,hi=np.quantile(x[1:],[.025,.975])
        results.append(dict(comparison=desc,term=tag,n_cell=len(cells),blocks=len(l),
            effective=len(cells)**2/(counts@counts),max_share=counts.max()/len(cells),
            left=a[0].sum() if tag=='trace' else a[0,'EN'.index(tag)],right=b[0].sum() if tag=='trace' else b[0,'EN'.index(tag)],
            difference=x[0],lo=lo,hi=hi,nonpositive_draws=sum(x[1:]<=0)))
    return results

def main(path,prepare):
    assert __debug__
    grid=pd.read_csv(path/'03_geometry_sky_grid.csv.gz')
    g={}
    for pop,t in grid.groupby('pop'):
        for m in (21,22):
            s=t.set_index('ring32')[['ring8','T_E'+str(m),'T_N'+str(m)]]
            s.columns=['ring8','E','N']
            g[pop,m]=s
    out=compare(g,[(('first',21),('first',22))],[(('paired',21),('paired',22))],'first-paired')
    s=pd.read_csv(path/'03_geometry_sky_selection.csv.gz')
    for (pop,m),a in s.groupby(['layer','band']):g[pop,m]=a.set_index('cell')
    for l,r in [('noStar','B'),('point','nonpoint'),('multi','single')]:
        out+=compare(g,[((l,21),(l,22))],[((r,21),(r,22))],l+'-'+r)
    out+=compare(g,[(('run0',21),('run0',22)),(('run1',21),('run1',22))],
            [(('run0',21),('run1',22)),(('run1',21),('run0',22))],'within-cross_run_split')
    f=pd.DataFrame(out)
    dest=path/'03_geometry_sky_contrast.csv'
    if prepare:f.to_csv(dest,index=False)
    pd.testing.assert_frame_equal(pd.read_csv(dest),f,check_exact=False,rtol=1e-10,atol=1e-10)
    print(f[f.term=='trace'].round(4).to_string(index=False))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('path',type=Path);a.add_argument('--prepare',action='store_true')
    opts=a.parse_args();main(opts.path,opts.prepare)
