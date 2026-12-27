"""P0 selection, spatial contrasts, and fixed-stratum sensitivity. Aggregate inputs only."""
from pathlib import Path
import os
import sys
import numpy as np
from matplotlib.colors import LogNorm,Normalize

from deep_pm.paper_figures_v25 import plt,STYLE,sky,AXES,UNIT,save,hp
from deep_pm.io import digest,read_summary,save_json

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'
F=ROOT/'figures/v224'
INK='#124a77'
RED='#b43249'
GREEN='#097b64'
# Fixed PDF metadata across redraws.
os.environ['SOURCE_DATE_EPOCH']='1798329600'
plt.rcParams.update(STYLE)


def spatial(a):
    x=np.array(a['map'])
    ra,dec=hp.pix2ang(32,x[:,0].astype(int),lonlat=True)
    fig,ax=plt.subplots(3,2,figsize=(7.45,6.55),layout='constrained',subplot_kw={'projection':'mollweide'})
    for i,label in enumerate(['QSO','Galaxy','QSO − galaxy']):
        for j,k in enumerate(AXES):
            im=sky(ax[i,j],ra,dec,x[:,5+2*i+j],Normalize(-5,5),'jet',2.5,paper_labels=True)
            ax[i,j].set_title(label+r'   $\Delta '+k+'$',size=10,pad=3)
    fig.colorbar(im,ax=ax.ravel().tolist(),orientation='horizontal',shrink=.825,pad=.025,aspect=48,
                 extend='both',label='Faint minus bright cell median  '+UNIT)
    save(fig,F,'02a_spatial_contrast')


def medline(a,trend,j,style,*,shift=0):
    x=np.array([.5*(d['lo']+d['hi']) for d in trend])
    n=np.array([d['n'] for d in trend])
    v=np.array([d['med'][j] if d['n']>=10 else np.nan for d in trend])
    ci=np.array([(d['ci'] if d.get('ci') is not None else [[None]*2]*2) for d in trend],float)[:,:,j]
    ok=np.isfinite(ci).all(axis=1)&(n>=30)
    pix,colour,label=style
    a.vlines((x+shift)[ok],*ci[ok].T,lw=.9,color=colour,zorder=2)
    a.plot(x+shift,np.where(ok,v,np.nan),pix+'-',ms=3.8,lw=.8,color=colour,mec='white',mew=.3,label=label)
    sparse=(n>=10)&~ok
    a.plot(x[sparse]+shift,v[sparse],pix,ms=3,mfc='white',mec=colour,mew=.7)
    a.tick_params(top=True,right=True)


def selection(h,series):
    fig,ax=plt.subplots(3,2,figsize=(7.2,5.7),sharex=True,sharey='row',layout='constrained',
           gridspec_kw={'height_ratios':[2.4,1.4,1.]})
    vmax=np.max(h['density'])
    for j,k in enumerate(AXES):
        z=np.ma.masked_less(np.array(h['density'][j]).T,1)
        a=ax[0,j]
        im=a.pcolormesh(h['x'],h['y'],z,norm=LogNorm(1,vmax),cmap='Spectral_r',rasterized=True)
        v=series['all']['r']
        u=np.array([[(w['lo']+w['hi'])/2,w['med'][j],w['nmad'][j]] for w in v if w['n']>=30])
        a.errorbar(*u.T,fmt='^',ms=4.5,mew=.3,mec='white',color=RED,ecolor='black',elinewidth=.7)
        a.set_title('Confirmed QSOs    $'+k+'$')
        a.tick_params(top=True,right=True)
        a.set_ylim(-30,30)
        ax[1,j].axhspan(-.30,.30,color='#eef1f3',zorder=-3)
        ax[1,j].axhline(0,c='.3',ls=':',lw=.75)
        for name,style,dx in [('all',('^',RED,'Parent'),-.04),
                              ('recommended',('o',INK,'Recommended'),.04)]:
            v=series[name]['r']
            medline(ax[1,j],v,j,style,shift=dx)
            for row in v:
                if row['n']>=30 and row['ci'] and row['ci'][0][j] is not None and row['ci'][0][j]<-1.65:
                    ax[1,j].plot(.5*(row['hi']+row['lo'])+dx,-1.55,'v',ms=3.1,color=style[1])
            x=np.array([.5*(r['lo']+r['hi']) for r in v])
            y=np.array([r['nmad'][j] if r['n']>=30 else np.nan for r in v])
            ax[2,j].plot(x+dx,y,style[0]+'-',ms=3.4,color=style[1],lw=.85,mew=.2,mec='white')
        ax[1,j].set_ylim(-1.65,1.65)
        ax[2,j].set_xlim(16,23.5)
        ax[2,j].set_ylim(bottom=0)
        ax[2,j].set_xlabel('Observed $r$ (mag)')
        ax[2,j].tick_params(top=True,right=True)
    ax[2,0].legend(*ax[1,0].get_legend_handles_labels(),frameon=False,fontsize=8,loc='upper left')
    for i,s in enumerate(['PM','Median','NMAD']):
        ax[i,0].set_ylabel(s+'\n'+UNIT)
    fig.colorbar(im,ax=ax.ravel().tolist(),aspect=40,shrink=.89,label='Parent QSOs per bin')
    save(fig,F,'01a_qso_selection')


def conditions(series):
    fig,ax=plt.subplots(2,2,figsize=(7.3,4.7),sharex='col',sharey=True,layout='constrained')
    for j,(key,label,step) in enumerate([('obs_gi','Observed $g-i$ (mag)',.5),('star','NSC median CLASS_STAR',.1)]):
        for i,k in enumerate(AXES):
            a=ax[i,j]
            a.axhspan(-.30,.30,color='#eef1f3',zorder=-3)
            a.axhline(0,color='.3',ls=':',lw=.75)
            for lo,(mk,col,side) in zip(('21','22'),[('s',GREEN,-1),('o',INK,1)]):
                medline(a,series[lo]['all'][key],i,(mk,col,'$'+lo+r'\leq r<'+str(int(lo)+1)+'$'),shift=step*side*.10)
            a.set_ylim(-6.,6.)
            a.tick_params(top=True,right=True)
            if j==0:a.set_ylabel('Median $'+k+'$ '+UNIT)
        ax[1,j].set_xlabel(label)
    ax[0,0].legend(frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.5,1.20),fontsize=8.2,handletextpad=.3,columnspacing=1)
    save(fig,F,'01b_qso_conditions')


def matching(data):
    rows=[('effective','Equal counts'),('mag',r' + $r$ within bin'),('colour',r' + $g-i$'),
          ('time',' + Time support'),('camera',' + Instrument'),('bands',' + Filters'),
          ('shape',' + Profile class'),('scan','Early run'),('night','Late night'),('same_pair','Run and night')]
    fig,ax=plt.subplots(1,2,figsize=(7.4,3.85),sharex=True,sharey=True,layout='constrained')
    labels=[]
    for j,a in enumerate(ax):
        a.set_title(r'$\Delta\Delta '+AXES[j]+'$ '+UNIT)
        a.axvline(0,color='.3',lw=.8,ls='--')
        a.axhline(6.5,color='.6',lw=.6)
        a.tick_params(top=True,direction='in',axis='x')
        a.tick_params(axis='y',length=0)
        for y,(key,title) in enumerate(rows):
            entry=data[key]
            if j==0:
                x=entry['ge10']
                labels.append(title+'   '+str(x['cells'])+'  /  '+f"{x['counts'][0]:,}")
            for k,label,col,mk,dy in [(entry.get('before_10'),'Before',RED,'o',-.12),
                                     (entry,'Balanced',INK,'s',.12)]:
                d=k.get('ge10',{}) if k else {}
                if 'ci' not in d:
                    continue
                a.hlines(y+dy,*np.array(d['ci'],float)[:,j],color=col,lw=1.15)
                a.plot(d['value'][j],y+dy,mk,color=col,mec='white',mew=.45,ms=4.75,label=label if y==0 else None)
    ax[0].set_yticks(range(len(rows)),labels,fontsize=8.8)
    ax[0].text(-.02,1.025,'Condition     Cells  /  Sources',transform=ax[0].transAxes,ha='right',fontsize=8.8)
    ax[0].set_ylim(len(rows)-.3,-.7)
    ax[0].legend(frameon=False,loc='upper center',ncol=2,bbox_to_anchor=(.5,-.08),fontsize=8)
    save(fig,F,'02b_matching')


def main():
    F.mkdir(parents=True,exist_ok=True)
    cells=read_summary(D/'v224_cells.json')['confirmations']['10']
    spatial(cells)
    if '--spatial' in sys.argv:return
    sel=read_summary(D/'v224_selection.json')['results']
    series=sel['confirmation']['bins']
    q=read_summary(D/'v223_quality_qso.json')['data']
    selection(q['hist']['r'],series['trend'])
    conditions(series['conditions'])
    matching(sel['matching']['both'])
    p=[D/n for n in ('v224_cells.json','v224_selection.json','v223_quality_qso.json')]
    info=dict(inputs={x.name:digest(x) for x in p},code=digest(Path(__file__)),style=digest(Path(__file__).parents[1]/'src/deep_pm/paper_figures_v25.py'),
              release='J/W/E0 v2.23 finite joint_multi_epoch scan_zone=3',
              axes='E=pmra incl cos(dec); N=pmdec; mas/yr; project observed r left closed, right open',
              median='v224_selection.results.confirmation.bins.trend / conditions. Filled n>=30, vertical 95% envelope delete RING16, representative early run, late night. Hollow n>=10 sparse or missing interval. n<10 blank.',
              density='v223_quality_qso.data.hist.r logarithmic; vertical black NMAD on parent. ±30 display.',
              spatial='v224_cells.confirmations.10.map NSIDE 32 RING; all four counts>=10; fainter minus brighter; fixed +/-5; jets saturate; unsupported blank',
              counts=cells['counts'],balance='v224_selection.results.matching.both. RING 32, at least 10/class per cell. RING 8 paired delete-group 95% t. Counts per group among displayed cells.',
              n_magnitude={k:[v['n'] for v in a['r']] for k,a in series['trend'].items()},
              colors_n={k:{key:[p['n'] for p in t['all'][key]] for key in ['star','obs_gi']} for k,t in series['conditions'].items()},
              display='01a density ±30, medians ±1.65 (down triangles on clipped CI); 01b medians ±6. All computed before display cuts.',
              command='PYTHONPATH=src python scripts/v224-selection-figures.py')
    save_json(D/'v224_selection_figures.json',info)


if __name__=='__main__':
    main()
