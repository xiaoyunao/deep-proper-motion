"""Physical support and within-group gradients of independent validation visits."""
from .stellar_early_v216 import (B,V,W,O,OUT,D,BASE,ker,pd,np,pq,digest,read_summary,save_json,clean)
from .stellar_network_v215 import prod
import os

def counts(f):
    sd=f.kind.eq('APO/r')
    return dict(sources=f.sid.nunique(),origins=f.origin.nunique(),production=f.component.nunique(),
        sdss=f.group[sd].nunique(),runs=f.night[sd].nunique(),late=f.group[~sd].nunique(),nights=f.night[~sd].nunique())
def gradients(f):
    # Median center the stationary sky point per source in the original plane for each network.
    # The same pointings and the same weights are used on both sides.
    values=[]
    for key,g in f.groupby('group'):
        if len(g)<25:continue
        r=np.deg2rad(g.ra_deg.to_numpy())
        x=np.angle(np.exp(1j*r)/np.exp(1j*r).mean())
        z=np.c_[np.rad2deg(x)*np.cos(np.deg2rad(g.dec_deg.median())),g.dec_deg]
        z-=z.mean(0)
        d,v=np.linalg.eigh(z.T@z)
        if d[-1]/len(g)<.01:continue
        a=z@v[:,-1]
        h=np.percentile(a,[25,75])
        y=g[['Je','Jn','Le','Ln']].to_numpy()
        diff=(np.median(y[a>=h[1]],0)-np.median(y[a<=h[0]],0))/(np.median(a[a>=h[1]])-np.median(a[a<=h[0]]))
        values.append([len(g),np.ptp(a),d[0]/d[1],*np.linalg.norm(diff.reshape(2,2),axis=1)])
    if not values:return dict(groups=0)
    v=np.array(values)
    return dict(groups=len(v),p16_50_84=np.percentile(v,[16,50,84],axis=0),drop=np.median(v[:,4]-v[:,3]),
                unit=['n','major_deg','axis_variance_ratio','J_mas_deg','L_mas_deg'])
def run(stage):
    assert digest(B/'v2.12/release.json')==BASE and os.environ['SLURM_JOB_ID']
    src=(O/'expanded' if stage=='dev' else OUT)/'private_join.parquet'
    net=pd.read_parquet(D/('private_'+stage+'_net.parquet'))
    sid=pd.read_parquet(D/('private_'+stage+'_fit.parquet'),columns=['sid','indep','triplet','sample'])
    fields='sid physical_id sample origin kind group night component gi0 a0 a1 a2 a3 jx jy dxe dxn ra_deg dec_deg'.split()
    f=pd.read_parquet(src,columns=fields,filters=[('sample','in',['test','held','QSO','GPS1+','HLC','cluster'])])
    f=f[f.sid.isin(sid.sid)].reset_index(drop=True)
    out={m:dict(all=counts(g),independent=counts(g[g.sid.isin(sid.sid[sid.indep])]),
                matched=counts(g[g.sid.isin(sid.sid[sid.triplet])])) for m,g in f.groupby('sample')}
    g=f[f['sample'].isin(['held','test','QSO'])].reset_index(drop=True)
    del f
    j=ker.xy(g,'j')
    diff=-net.reindex(g.group)[['Lx','Ly']].to_numpy()
    for k,i in g.groupby('component').indices.items():
        h=g.gi0.to_numpy(int)[i]
        diff[i]+=prod.CTX[1][k][2][h]-prod.CTX[-1][k][2][h]
    star=g['sample'].eq('test')
    for m,y in [('J',j),('L',j+diff)]:
        z=pd.DataFrame(y).groupby(g.sid).transform('median').to_numpy()
        z[star]=g.loc[star,['dxe','dxn']].to_numpy()
        g[[m+'e',m+'n']]=ker.local(g,y-z)
    for label,v in g.groupby('sample'):
        out[label]['gradients']={k:gradients(a) for k,a in v.groupby('kind')}
        ns=v[v.kind.ne('APO/r')]
        out[label]['overlap']=int((ns.groupby(['sid','night']).group.nunique()>1).sum())
    if stage=='new':
        a=set(pd.read_parquet(src,columns=['physical_id'],filters=[('sample','=','ref')]).physical_id)
        seen=set()
        for w in [W,V,O/'expanded']:
            for batch in pq.ParquetFile(w/'private_join.parquet').iter_batches(columns=['physical_id'],batch_size=500000):
                seen.update(a.intersection(batch.column(0).unique().to_pylist()))
        out['reference']=dict(n=len(a),historical=len(seen))
    save_json(D/('conditions_'+stage+'.json'),clean(out))
if __name__=='__main__':
    prod.setup(B)
    run('dev')
    run('new')
