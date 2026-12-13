"""Aggregate on physical observing units without publishing individual positions."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import duckdb
from astropy.io import fits
from .io import digest,save_json,read_summary
from .closure_readout_v210 import sky
from .production_science_v27 import density
from .footprint_raster_v24 import sdss_window_mask

def boundaries(b,requested):
    out={}
    path=b/'v2.4/geometry/private_late_20.json'
    files=set()
    for folder in read_summary(path)['directories']:
        files.update(read_summary(Path(folder)/'receipt.json')['ticket']['files'])
    exp=[x[4:] for x in requested if x.startswith('NSC:')]
    names=[tag+str(j) for tag in ['vertex_ra','vertex_dec'] for j in range(1,5)]
    with duckdb.connect() as db:
        db.execute("SET threads=24")
        db.read_parquet(sorted(files)).create_view('chips')
        db.register('wanted',pd.DataFrame({'token':exp}))
        f=db.sql('SELECT DISTINCT token,'+','.join(names)+' FROM chips JOIN wanted ON exposure::VARCHAR=token').fetchdf()
        for e,g in f.groupby('token'):
            coords=g[names].dropna().to_numpy().reshape(-1,2,4).transpose(0,2,1)
            out['NSC:'+str(e)]=coords
    with fits.open(b/'cache/window_flist.fits') as h:
        f=h[1].data
        ix=sdss_window_mask(f,301)
        for group in requested:
            if not group.startswith('SDSS:'):continue
            _,r,c=group.split(':')
            q=f[ix & (f['RUN']==int(r)) & (f['CAMCOL']==int(c))]
            node,inc=np.deg2rad([q['NODE'].astype(float),q['INCL'].astype(float)])
            u=np.array([np.cos(node),np.sin(node),np.zeros_like(node)]).T
            v=np.array([-np.sin(node)*np.cos(inc),np.cos(node)*np.cos(inc),np.sin(inc)]).T
            edges=[]
            for x,y in [('START','START'),('END','START'),('END','END'),('START','END')]:
                a=(np.deg2rad(q['MU_'+x].astype(float))-node)[:,None]
                d=np.deg2rad(q['NU_'+y].astype(float))[:,None]
                xyz=(u*np.cos(a)+v*np.sin(a))*np.cos(d)+np.cross(u,v)*np.sin(d)
                edges.append(np.rad2deg(np.c_[np.arctan2(xyz[:,1],xyz[:,0]),np.arcsin(xyz[:,2])]))
            out[group]=np.stack(edges,axis=1)
    return out

def local(b,f):
    # Select two non-overlapping two-degree windows by joint sampling alone.
    g=f[f.role=='held'].copy()
    g['tile']=(g.ra_deg//2)*100+(g.dec_deg+90)//2
    by=g.groupby(['tile','kind','group']).size().rename('support').reset_index()
    kinds=['APO/r','DECam/g','DECam/r']
    best=by.loc[by.groupby(['tile','kind']).support.idxmax()]
    common=best.pivot(index='tile',columns='kind',values='support')[kinds].dropna()
    print('joint tiles',len(common),flush=True)
    keys=common.min(axis=1).nlargest(2).index
    targets=best[best.tile.isin(keys)&best.kind.isin(kinds)]
    edges=boundaries(b,targets.group.unique())
    rows=[]
    for s in keys:
        a=s//100*2+1
        d=s%100*2-89
        for k in kinds:
            token=targets.loc[(targets.tile==s)&(targets.kind==k),'group'].iloc[0]
            h=g[(g.tile==s)&(g.group==token)].copy()
            h['i']=np.floor((h.ra_deg-a)*16)
            h['j']=np.floor((h.dec_deg-d)*16)
            fields=[t+c for t in ['pre','raw','new'] for c in 'en']
            groups=h.groupby(['i','j'])
            bins=groups[fields].median().join(groups.size().rename('n')).reset_index()
            bins=bins[bins.n>=3]
            border=edges.get(token,np.empty((0,4,2))).copy()
            border[:,:,0]=(border[:,:,0]-a+180)%360-180+a
            border=border[(abs(border[:,:,0]-a).min(1)<1.5)&(abs(border[:,:,1]-d).min(1)<1.5)]
            rows.append(dict(ra=a,dec=d,kind=k,mjd_tt=float(h.observation_time.median()),
                   n=len(h),ng=len(bins),boundary=border,bins=bins.to_numpy(),median=h[fields].median().to_numpy()))
    return rows

def run(b,trial=None):
    w=trial or b/'v2.10'
    hist=density
    if trial:
        from .final_pairs_v211 import hist
    p=w/'private_positions.parquet'
    assert digest(p)==read_summary(w/('decision.json' if trial else 'diagnostics.json'))['positions']
    data=pd.read_parquet(p)
    q=pd.read_parquet(w/'private_result.parquet')
    choice=read_summary(w/'selection.json')['choice']
    q=q[(q.refmag>=21)&(q.refmag<23.5)&(q.zone==3)].copy()
    q['dominant_group']=q.run
    for c in 'en':
        q['pm_'+c]=q['base'+c]
        q['trial_'+c]=q[choice+c]
        q['delta_'+c]=q['trial_'+c]-q['pm_'+c]
    paired=[sky(q,n,['pm','trial']) for n in [64,128]]
    deltas=[hist(q,'obs_gi','delta_'+ax,np.linspace(-1,4,101),np.linspace(-3,3,121)) for ax in 'en']
    rows=[]
    for (role,k),g in data.groupby(['role','kind']):
        if len(g)<50:continue
        dep=g.groupby('group')
        a=dep[['pree','pren','rawe','rawn','newe','newn']].median().join(dep.size().rename('n'))
        a=a[a.n>=10]
        raw=dict(role=role,kind=k,n=len(g),groups=len(a))
        if len(a):
            raw.update(positions=np.percentile(a.to_numpy()[:,:6],[16,50,84],axis=0))
        if k in ('APO/r','DECam/g','DECam/r','DECam/z' if trial else 'DECam/u'):
            g=g.copy()
            g['cbin']=pd.cut(g.dc,np.linspace(-1,2,25),labels=False)
            g['mbin']=pd.cut(g.r,np.arange(15,23.6,.25),labels=False)
            z=g.groupby(['cbin','mbin'])
            m=z[['rawpar','newpar']].median().join(z.size().rename('n')).reset_index()
            raw['surface']=m[m.n>=20].to_numpy()
            curves=[]
            for x,t in g.groupby(pd.cut(g.predictor,np.arange(-1.5,2.01,.4 if trial else .2)),observed=True):
                means=t.groupby('night')[['rawpar','rawperp','newpar','newperp']].median()
                if len(means)>=5 and len(t)>=30:
                    curves.append([float(x.mid),len(t),len(means),*means.median().to_numpy()])
            raw['direction']=curves
        rows.append(raw)
    save_json(w/'panels.json',dict(positions=digest(p),paired=paired,delta=deltas,curves=rows,local=[] if trial else local(b,data)))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
