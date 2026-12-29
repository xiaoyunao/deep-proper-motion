"""Finish the pre-specified joint injection and common field diagnostics, without new models."""
from .supplement_v225 import *
from .fields_v224 import SCALES

def fields(g,v,sync):
    out=[]
    for use in ('gaia','validate','held','HLC','GPS1+'):
        f=g[g.use.eq(use)].copy()
        order=pd.util.hash_pandas_object(f.physical_id,index=False).values
        unit=xyz(f.ra_deg,f.dec_deg)
        for rad,ns in SCALES:
            cell=hp.ang2pix(ns,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True)
            inside=(unit*np.array(hp.pix2vec(ns,cell)).T).sum(1)>=np.cos(np.deg2rad(rad))
            idx=np.flatnonzero(inside)
            idx=idx[np.lexsort((order[idx],cell[idx]))]
            _,start,count=np.unique(cell[idx],return_index=True,return_counts=True)
            for minimum in [5,10,20,40]:
                start0=start[count>=minimum]
                base={'role':use,'radius':rad,'floor':minimum,'fields':len(start0),'samples':{}}
                out.append(base)
                if len(start0)<5:continue
                for n in [5,10,20,40]:
                    if n>minimum:continue
                    sub=idx[start0[:,None]+np.arange(n)]
                    rec={}
                    for i,k in enumerate(FOUR):
                        p=pm(f,k)[sub]
                        y=p.mean(1)
                        cut=n//2
                        z=(p[:,:cut].mean(1)-p[:,cut:].mean(1))*np.sqrt(cut*(n-cut))/n
                        rep=sync[f.index.to_numpy()[sub],i].mean(1)
                        share=rep.var(1,ddof=1)
                        ind=f[[k+'ue',k+'un']].values[sub].mean(1)/n
                        rec[k]=dict(mean=y.mean(0),rms=np.sqrt((y*y).sum(1).mean()),
                            half=np.sqrt((z*z).sum(1).mean()),common=np.sqrt(share.mean(0)),
                            ind=np.sqrt(ind.mean(0)),excess=(y*y-share-ind).mean(0))
                    base['samples'][n]=rec
    return out
def inject(g):
    # Perturb visits before eliminating each stationary training source. Use physical scan coordinates.
    dev=g[g.use.eq('development')].copy()
    z=dev[dev.kind.eq('APO/r')]
    dx=np.zeros((len(dev),2))
    dev=dev.reset_index(drop=True)
    sd=dev.kind.eq('APO/r')
    for group,h in dev[sd].groupby('group'):
        p=xyz(h.ra_deg,h.dec_deg)
        h0=p-p.mean(0)
        b=np.linalg.svd(h0,full_matrices=False)[2][:2].T
        if b.shape[1]==2:dx[h.index]=20*np.degrees(h0@b)
    delta=np.where(dev.kind.isin(['DECam/i','DECam/g']),4.,-4.)*dev.dm.to_numpy()*(~sd).values
    mag=np.column_stack([delta,-delta])
    inv=np.empty((len(dev),2,2))
    for _,h in dev.groupby('component'):inv[h.index]=native(h)
    rows={}
    for label,change in [('zero',0*mag),('M',mag),('gradient',dx),('joint',mag+dx)]:
        h=dev.copy()
        h[['jx','jy']]+=vec(inv,change)
        v=diff(h)
        model=coeff(v[v.pointlike&v.magok&v.r.between(17,23,inclusive='left')&v.kind.isin(BANDS)])
        rows[label]=np.vstack([model[b][0]['beta'][0] for b in BANDS])
    expected=np.array([4,-4,4,-4])[:,None]*np.array([1,-1])
    rows['recovery']=(rows['M']-rows['zero'])/expected
    rows['leakage']=(rows['gradient']-rows['zero'])/expected
    rows['joint_residual']=rows['joint']-rows['M']-rows['gradient']+rows['zero']
    return rows

def scans(v,g):
    # Existing signed sky frames. Each image row is a physical group; bins never move across groups.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    a=v[v.sd].copy()
    widths=a.groupby('group').sid.size()
    out={}
    with PdfPages(D/'private_scans.pdf') as pdf:
        for axis in ('along','across'):
            keys=sorted(widths.index)
            i=a.groupby('group')[axis]
            a['slot']=((a[axis]-i.transform('min'))/(i.transform('max')-i.transform('min'))*10).clip(0,9)
            a['slot']=a.slot.fillna(-1).astype(int)
            d=a[a.slot>=0].copy()
            d['de']=d.re-d.te-d.se
            d['dn']=d.rn-d.tn-d.sn
            labels='re rn te tn de dn'.split()
            z=d.groupby(['group','slot'])[labels].median().unstack().reindex(keys)
            out[axis]=dict(groups=len(keys),positions=len(d),defined=z.re.notna().any(axis=1).sum())
            for lo in range(0,len(keys),80):
                fig,axes=plt.subplots(1,6,figsize=(11,8))
                for ax,c in zip(axes,labels):
                    im=ax.imshow(z[c].reindex(columns=range(10)).iloc[lo:lo+80],aspect='auto',vmin=-40,vmax=40,cmap='RdBu_r')
                    ax.set_title(c)
                    ax.set_xlabel(axis)
                fig.colorbar(im,ax=list(axes),label='mas',shrink=.5,extend='both')
                pdf.savefig(fig)
                plt.close(fig)
    a[['group','along','across','se','sn','te','tn','re','rn']].to_parquet(D/'private_scan_index.parquet',index=False)
    return out

def main():
    f,v,s=collect()
    assert len(v[v.use.eq('gaia')])==42591
    g=data()
    print('loaded',len(g),flush=True)
    out={'fields':fields(f,v,s),'inject':inject(g),'scan':scans(v,g)}
    out['gaia']=dict(nights=v.night[v.use.eq('gaia')].nunique(),visits=len(v[v.use.eq('gaia')]))
    out['input']=digest(D/'fits.json')
    save_json(D/'public/closure.json',clean(out))
    print('closure',out['scan'],out['inject']['recovery'],flush=True)
if __name__=='__main__':main()
