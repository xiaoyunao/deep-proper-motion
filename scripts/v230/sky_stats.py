"""Only public tables. Same spatial multiplicities across methods, magnitudes and cuts."""
import sys,os
from pathlib import Path
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
import pandas as pd
import numpy as np
import healpy as hp
from scipy.sparse import csr_matrix
base=Path(sys.argv[1])
out=Path(sys.argv[2])/'sky'
def save(d,name):
    pd.DataFrame(d).to_csv(out/(name+'.csv.gz'),index=False,compression=dict(method='gzip',mtime=0))
grid=pd.read_csv(base/'results/summary/v228/area/area32.csv.gz',usecols=['cell','opportunity','opportunity_multi','scan','registered'])
assert len(grid)==grid.cell.nunique()==12288
grid['ra'],grid['dec']=hp.pix2ang(32,grid.cell.values,lonlat=True)
grid['nominal']=hp.nside2pixarea(32,degrees=True)
grid['tile']=hp.ang2pix(8,grid.ra.values,grid.dec.values,lonlat=True)
centres=pd.read_csv(Path(__file__).parent/'kit/ring8_centres.csv')
centres['zone']=np.where(centres.b<0,'S',np.where(centres.dec>=35,'H','L'))
grid=grid.merge(centres.rename(columns=dict(ra='ra8',dec='dec8')),on='tile',validate='m:1')
for pop,path in [('pair','pair/paired_sky32_pm'),('qso','qso/sky32_pm'),('galaxy','galaxy/sky32_pm')]:
    if not (out/(path+'.csv.gz')).exists(): continue
    table=pd.read_csv(out/(path+'.csv.gz'),dtype={'band':str})
    if pop=='pair':table=table[table.method=='T']
    for band,d in table.groupby('band'):
        n=grid.cell.map(d.set_index('cell').n)
        grid[pop+'_'+band]=n.astype('Int64')
save(grid,'grid')
if '--grid' in sys.argv:sys.exit()
a=pd.read_csv(out/'paired_gain32.csv.gz',dtype={'band':str}).merge(grid,on='cell',validate='m:1')
keys=['G2','Gsigma_E','Gsigma_N','Gm_E','Gm_N','GNMAD_E','GNMAD_N','Gjoint_E','Gjoint_N','Gsigma_pct_E','Gsigma_pct_N']
a['all3']=a[['G2','Gsigma_E','Gsigma_N']].min(axis=1)
for k in 'EN':a['both_'+k]=a[['Gm_'+k,'Gsigma_'+k]].min(axis=1)
allkeys=keys+['all3','both_E','both_N']
rows=[];rng=np.random.default_rng(230)
regions=dict(all='HLS',N='HL',S='S',H='H',L='L')
def quant(x,w):
    ix=np.argsort(x)
    return x[ix[np.searchsorted(np.cumsum(w[ix]),np.array([.16,.5,.84])*w.sum())]]
for z,group in regions.items():
    t=a[a.zone.isin(list(group))]
    tiles=sorted(t.tile.unique());p=len(tiles)
    count=rng.multinomial(p,np.full(p,1/p),size=2000)
    for band,sub in t.groupby('band'):
        for n in (10,30,50,100):
            f=sub[sub.n>=n]
            for name in allkeys:
                g=f[f[name].notna()]
                x=g[name].to_numpy()
                w0=np.stack([np.ones(len(g)),g.n.to_numpy(),g.opportunity_multi.to_numpy()])
                c=pd.Index(tiles).get_indexer(g.tile)
                A=csr_matrix((np.ones(len(c)),(np.arange(len(c)),c)),shape=(len(c),p))
                values=A.T@np.concatenate([w0.T,w0.T*(x>0)[:,None],w0.T*x[:,None]],axis=1)
                w=values[:,:3]
                bs=count@values
                rate=bs[:,3:6]/bs[:,:3];mean=bs[:,6:]/bs[:,:3]
                lim=np.quantile(np.column_stack([rate,mean]),[.025,.975],axis=0)
                for j,kind in enumerate(['cell','object','area']):
                    v=w0[j]
                    row=dict(zone=z,band=band,min_n=n,metric=name,weight=kind,blocks=int((w[:,j]>0).sum()),parent8=p,
                             maxshare=w[:,j].max()/v.sum(),neff=v.sum()**2/(w[:,j]@w[:,j]),total=v.sum(),
                             better=v[x>0].sum(),tie=v[x==0].sum(),worse=v[x<0].sum(),omitted=len(f)-len(g),
                             fraction=v[x>0].sum()/v.sum(),lo=lim[0,j],hi=lim[1,j],mean=np.average(x,weights=v),
                             mean_lo=lim[0,j+3],mean_hi=lim[1,j+3])
                    row.update(zip(['p16','p50','p84'],quant(x,v)))
                    rows.append(row)
    print('zone',z,p)
save(rows,'regional')
