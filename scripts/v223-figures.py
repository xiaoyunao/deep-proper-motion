"""Rebuild the footprint, cadence and cluster figures from small signed aggregates."""
import json
from pathlib import Path
from matplotlib.colors import LogNorm,Normalize
import numpy as np
import pandas as pd
from deep_pm.paper_figures_v25 import sky,plt,save,STYLE,UNIT,bar

root=Path(__file__).resolve().parents[1]
D=root/'results/summary'
F=root/'figures/v223'
F.mkdir(exist_ok=True,parents=True)
plt.rcParams.update(STYLE)
CELL=4*np.pi*(180/np.pi)**2/43200

def atlas(t,panels,name):
    ra=t.index.values%360+.5
    dec=np.degrees(np.arcsin((t.index.values//360+.5)/60-1))
    fig,axs=plt.subplots(2,2,figsize=(8.4,5.65),subplot_kw={'projection':'mollweide'},layout='constrained')
    for ax,(q,norm,cmap,label,extend) in zip(axs.flat,panels):
        value=np.asarray(q,dtype=float)
        pts=sky(ax,ra,dec,value,norm,cmap,size=2.,paper_labels=True)
        bar(fig,pts,ax,label,extend)
    save(fig,F,name)

def distribution():
    x=pd.read_csv(D/'v223_sky.csv.gz').set_index('cell')
    meta=json.loads((D/'v223_cameras.json').read_text())
    confirm=meta['targets']
    assert all(x[k].sum()+meta["withheld"][k]==v>0 for k,v in confirm.items())
    assert x.nprim.sum()==262680024 and x.nhq.sum()==73920227
    a=pd.read_csv(D/'v223_area.csv.gz').set_index('cell')
    t=a.join(x)
    n=t.nprim.where(t.nprim>=10)
    rate=Normalize(0,100)
    atlas(t,[
        (t.scan40.where(t.scan40>0)/CELL*100,rate,'viridis','SDSS scan within registered area (%)','neither'),
        (t.opportunity_multi20.where(t.opportunity_multi20>0)/CELL*100,rate,'viridis','Joint multi-epoch opportunity (%)','neither'),
        (t.nhq/CELL,LogNorm(200,20000),'viridis',r'Candidate density (deg$^{-2}$)','both'),
        (100*(1-t.nhq/n),Normalize(40,100),'magma','Joint sample lost to candidate cuts (%)','min')],'01_footprint')
    atlas(t,[
        (t.span/n,Normalize(5,22),'jet_r','Mean time baseline (yr)','both'),
        (100*t.single_n/n,rate,'viridis','One SDSS run (%)','neither'),
        (t.runs/n,LogNorm(1,12),'viridis','Mean SDSS runs','max'),
        (t.nights/n,LogNorm(1,30),'viridis','Mean NSC observing nights','max')],'02a_sampling')
    atlas(t,[(100*v/n,rate,'viridis',label,'neither') for v,label in
        [(t.decam,'Including DECam (%)'),(t.k,'DCR support (%)'),(t.l,'Static colour response L (%)'),
        (t.m,'Magnitude response M (%)')]],'02b_terms')

def cluster():
    data=json.loads((D/'v223_cluster.json').read_text())
    fig,axs=plt.subplots(1,3,figsize=(8.25,3.1),layout='constrained')
    ref=np.array(data['reference'])
    for j,name in enumerate(['bright','faint','diff']):
        ax=axs[j]
        ax.axhline(0,lw=.55,ls=':',color='.35')
        ax.axvline(0,lw=.55,ls=':',color='.35')
        ax.plot(0,0,'+',c='black',ms=9)
        for sel,mode,label,colour,m in [('all','raw1','Unweighted','#555555','s'),
             ('all','matched1','Matched','#00539a','o'),('all','background1','Control field','#ae3622','^'),
             ('recommended','matched1','Candidates','#00785f','D')]:
            row=data['sets'][sel].get(mode,{}).get(name)
            if not row:continue
            v=np.array(row['offset'])
            ci=np.array(row['ci'])-np.array(row['pm'])
            ax.errorbar(*v,xerr=np.abs(ci[:,0,None]),yerr=np.abs(ci[:,1,None]),fmt=m,
                        color=colour,lw=.9,ms=4,label=label,alpha=.9)
        ax.set_title(['Bright $-$ reference','Faint $-$ reference','Faint $-$ bright'][j],fontsize=10)
        ax.tick_params(top=True,right=True)
        ax.set_xlabel(r'$\Delta\mu_{\alpha *}$ '+UNIT)
        if not j:ax.set_ylabel(r'$\Delta\mu_\delta$ '+UNIT)
    bounds=np.array([ax.get_xlim()+ax.get_ylim() for ax in axs[:2]])
    for ax in axs[:2]:
        ax.set_xlim(bounds[:,0].min(),bounds[:,1].max())
        ax.set_ylim(bounds[:,2].min(),bounds[:,3].max())
    axs[-1].legend(fontsize=7,loc='best',frameon=False)
    save(fig,F,'08_cluster')
if __name__=='__main__':
    distribution()
    cluster()
