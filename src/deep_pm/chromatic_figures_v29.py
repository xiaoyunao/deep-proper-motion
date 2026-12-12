"""Scientific panels from signed, paired outcomes. Slurm only; no identity export."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.stats import binned_statistic_2d
from matplotlib.colors import LogNorm,Normalize
from .paper_figures_v25 import STYLE,plt,save,sky,bar
from .io import read_summary,digest,save_json

def trend(ax,x,y,edges,groups=None):
    rng=np.random.default_rng(2710)
    x,y=np.asarray(x),np.asarray(y)
    for a,b in zip(edges[:-1],edges[1:]):
        use=(x>=a)&(x<b)&np.isfinite(y)
        if use.sum()<30:
            continue
        c=(a+b)/2
        if groups is None:
            lo,m,hi=np.percentile(y[use],[16,50,84])
        else:
            m=pd.Series(y[use]).groupby(np.asarray(groups)[use]).median().to_numpy()
            if len(m)<5:
                continue
            lo,hi=np.quantile(np.median(rng.choice(m,(199,len(m))),axis=1),[.16,.84])
            m=np.median(m)
        ax.vlines(c,lo,hi,color='k',lw=.8,zorder=3)
        ax.scatter(c,m,s=14,marker='^',c='#c92018',edgecolors='white',linewidths=.2,zorder=4)

def density(ax,x,y,xb,yb,norm):
    n=np.histogram2d(x,y,bins=[xb,yb])[0]
    return ax.pcolormesh(xb,yb,np.ma.masked_less(n.T,1),cmap='Spectral_r',norm=norm,rasterized=True)

def zenith(data,dest):
    kinds=['APO/r','DECam/g','DECam/r','DECam/i']
    f=data.loc[data.role.eq('final')]
    fig,axes=plt.subplots(2,4,figsize=(7.7,4.4),sharex=True,sharey=True,layout='constrained')
    support=[]
    for j,k in enumerate(kinds):
        g=f.loc[f.kind==k]
        support.append(dict(kind=k,visits=len(g),nights=g.night.nunique()))
        for i,axis in enumerate(['par','perp']):
            ax=axes[i,j]
            im=density(ax,g.predictor,g['raw'+axis],np.linspace(-1,1.5,65),np.linspace(-300,300,97),LogNorm(1,300))
            trend(ax,g.predictor,g['raw'+axis],np.arange(-1,1.51,.2),g.night)
            ax.axhline(0,c='.2',lw=.5,ls='--')
            if not i: ax.set_title(k)
            if not j: ax.set_ylabel(('Zenith' if not i else 'Transverse')+' residual (mas)')
    fig.supxlabel(r'$(c-c_0)\tan z$ (mag)',fontsize=10)
    fig.colorbar(im,ax=axes.ravel().tolist(),label='Visits per bin',extend='max',shrink=.76)
    save(fig,dest,'zenith_components')
    return dict(sample='Final QSO; observed PSF r−i−0.3 at APO, g−i−0.7 elsewhere. C0 minus other-night mean.',
        support=support,limits=[[-1,1.5],[-300,300],[1,300]],summary='Red median of run or night medians; central 68% cluster bootstrap with 199 draws. N≥30, groups≥5.')

def response(data,dest):
    meta={}
    for kind in ['APO/r','DECam/g','DECam/r']:
        roles=['held','train','final','transfer']
        fig,ax=plt.subplots(3,4,figsize=(7.7,6.15),layout='constrained',sharex='col')
        n=[]
        for j,(role,label) in enumerate(zip(roles,['Galaxies','Training QSOs','Held QSOs','DR3 stars'])):
            g=data.loc[(data.role==role)&(data.kind==kind)]
            n.append(len(g))
            xx=np.linspace(-1,1.75,19)
            yy=np.linspace(15,23.5,18)
            for i,t in enumerate(['raw','new']):
                r=binned_statistic_2d(g.dc,g.r,g[t+'par'],'median',bins=[xx,yy])[0]
                count=np.histogram2d(g.dc,g.r,[xx,yy])[0]
                r[count<20]=np.nan
                image=ax[i,j].pcolormesh(xx,yy,r.T,norm=Normalize(-60,60),cmap='RdBu_r',rasterized=True)
                ax[i,j].set_ylim(23.5,15)
                if not j: ax[i,j].set_ylabel(('C0' if i==0 else 'Trial')+r'   $r$ (mag)')
            ax[0,j].set_title(label,fontsize=9)
            for tag,col,marker in [('raw','#163e75','o'),('new','#ba412a','^')]:
                group=g.groupby(pd.cut(g.dc,xx),observed=True)[tag+'par']
                tt=group.agg(['size','median']).query('size>=30')
                ax[2,j].plot([k.mid for k in tt.index],tt['median'],marker=marker,color=col,ms=3,lw=.8,label='C0' if tag=='raw' else 'Trial')
            ax[2,j].axhline(0,ls='--',lw=.55,c='0.4')
            ax[2,j].set_ylim(-70,70)
            if not j:
                ax[2,j].set_ylabel('Median (mas)')
                ax[2,j].legend(frameon=False,fontsize=7)
        fig.suptitle(kind,fontsize=11)
        fig.supxlabel(r'Observed colour relative to pivot (mag)',fontsize=10)
        fig.colorbar(image,ax=ax[:2,:].ravel().tolist(),label='Zenith residual (mas)',extend='both',shrink=.8)
        name='colour_magnitude_'+kind.replace('/','_')
        save(fig,dest,name)
        meta[name]=dict(visits=n,roles=roles,r=[15,23.5],colour=[-1,1.75],limits=[-60,60],threshold=20,
            definition='Per-visit median; marginal median trend ≥30 visits. DR3 external epoch prediction; other samples compared to mean on other nights.')
    return meta

def vector(f,v,dest):
    q=f.loc[(f['sample']=='QSO')&f.ok&f.refmag.ge(21)&f.refmag.lt(23.5)]
    fig,axes=plt.subplots(2,2,figsize=(6.5,5.55),layout='constrained',sharex=True,sharey='row')
    for j,d in enumerate('en'):
        z=q[v+d]-q['base'+d]
        x=q[v+'_pred_'+d]
        edges=np.linspace(-4,4,101)
        ax=axes[0,j]
        im=density(ax,x,z,edges,edges,LogNorm(1,400))
        ax.plot([-4,4],[-4,4],lw=.7,ls='--',c='k')
        trend(ax,x,z,np.linspace(-4,4,22))
        ax.set_title(['East','North'][j])
        ax=axes[1,j]
        benefit=abs(q['base'+d])-abs(q[v+d])
        density(ax,x,benefit,edges,edges,LogNorm(1,400))
        trend(ax,x,benefit,np.linspace(-4,4,22))
        ax.axhline(0,c='.2',ls='--',lw=.65)
    axes[0,0].set_ylabel('Refitted change (mas/yr)')
    axes[1,0].set_ylabel('Decrease in |PM| (mas/yr)')
    fig.supxlabel(r'Influence prediction $-H\Delta y$ (mas yr$^{-1}$)',fontsize=10)
    fig.colorbar(im,ax=axes.ravel().tolist(),label='QSOs per bin',extend='max',shrink=.8)
    save(fig,dest,'motion_response')
    return dict(n=len(q),sample='Held QSO, 21≤r<23.5 with colour and geometry',limits=[-4,4],
       summary='Component change and reduction in absolute component; triangles median, bars p16–84, ≥30 sources.')

def sky_change(data,v,dest):
    import healpy as hp
    f=data.loc[data['sample'].eq('QSO')&data.ok&data.refmag.ge(21)&data.refmag.lt(23)].copy()
    f['pixel']=hp.ang2pix(8,f.ra.to_numpy(),f.dec.to_numpy(),lonlat=True)
    cols=['basee','basen',v+'e',v+'n']
    # Fixed colour x magnitude cells, with the same empirical mix in every pixel.
    f['bin']=(f.refmag.ge(22).astype(int)*2+f.obs_gi.ge(.7).astype(int))
    count=f.groupby(['pixel','bin']).size().unstack(fill_value=0)
    centers=f.groupby(['pixel','bin'])[cols].median()
    prop=f.bin.value_counts(normalize=True)
    use=count.index[(count.min(axis=1)>=5)&(count.sum(axis=1)>=30)]
    centers=centers.loc[centers.index.get_level_values(0).isin(use)]
    x=centers.mul(prop.reindex(centers.index.get_level_values('bin')).to_numpy(),axis=0).groupby('pixel').sum()
    ra,dec=hp.pix2ang(8,x.index.to_numpy(int),lonlat=True)
    fig,axes=plt.subplots(2,2,figsize=(7.4,5),subplot_kw=dict(projection='mollweide'),layout='constrained')
    for i in range(2):
        for j in range(2):
            ax=axes[i,j]
            im=sky(ax,ra,dec,x.iloc[:,i*2+j].to_numpy(),Normalize(-5,5),'jet',size=5,label_lat=-.65,paper_labels=True)
            ax.set_title(('C0' if i==0 else 'Trial')+'  '+('East' if j==0 else 'North'),fontsize=9,loc='left')
            bar(fig,im,ax,'Mean of bin medians (mas/yr)','both')
    save(fig,dest,'standardized_sky')
    return dict(sample='Paired final QSO, 21≤r<23. HEALPix RING NSIDE=8; weighted mean of four medians using global bin weights.',
       n=int(count.loc[use].to_numpy().sum()),pixels=len(use),minimum=30,minimum_per_bin=5,limits=[-5,5])

def run(b):
    root=b/'v2.9'
    dest=root/'figures'
    dest.mkdir(exist_ok=True)
    plt.rcParams.update(STYLE)
    d=read_summary(root/'decision.json')
    pos=root/'private_positions.parquet'
    q=root/'private_final.parquet'
    assert digest(pos)==d['positions_sha'] and digest(q)==read_summary(root/'paired.json')['sha']
    f=pd.read_parquet(pos)
    p=pd.read_parquet(q)
    visits=pd.read_parquet(root/'private_pilot.parquet',columns=['physical_id','ra_deg','dec_deg'])
    s=visits.groupby('physical_id')[['ra_deg','dec_deg']].first().rename(columns={'ra_deg':'ra','dec_deg':'dec'})
    p=p.join(s,on='physical_id')
    meta=dict(zenith_components=zenith(f,dest),motion_response=vector(p,d['choice'],dest),
              standardized_sky=sky_change(p,d['choice'],dest))
    meta.update(response(f,dest))
    save_json(root/'panels.json',dict(decision=digest(root/'decision.json'),positions=digest(pos),pairs=digest(q),
        figures=meta,files={p.name:digest(p) for p in dest.glob('*') if p.suffix in ('.pdf','.png')}))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
