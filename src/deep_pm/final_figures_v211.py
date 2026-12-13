"""v2.11 aggregate science panels. No access to member records."""
from pathlib import Path
import sys
from functools import lru_cache
import numpy as np
from matplotlib.colors import LogNorm,Normalize
from . import closure_figures_v210 as common
from .paper_figures_v25 import plt,save,STYLE,sky,hp,UNIT,AXES
from .paper_production_v27 import variance_panels
from .io import read_summary
OUT=Path('figures/v211_production')

@lru_cache(maxsize=5)
def read(k):
    p=Path('results/summary')/('v211_'+k+'.json')
    return read_summary(p if p.exists() else p.with_suffix('.json.gz'))

def external():
    samples=read('external')['samples']
    common.stars({k:v['plots'] for k,v in samples.items()})
    fig,axes=plt.subplots(1,2,figsize=(7.15,3.7),layout='constrained',sharex=True,sharey=True)
    tab={r['label']:r for r in samples['GPS1+']['stats']}
    for i,(ax,k) in enumerate(zip(axes,'en')):
        ax.plot([-20,20],[-20,20],'--',lw=.8,c='.35')
        for tag,label,col,marker in [('inputs=PS1','PS1 only','#b54329','o'),('inputs=SDSS','With SDSS, no Gaia','#194f89','^'),
                    ('inputs=SDSS+Gaia','With SDSS and Gaia','#258053','s'),('main','All inputs','#272329','D')]:
            z=tab[tag]['axes'][k]['y_x']
            x,y,_=np.array(z['bins']).T
            ax.plot(x,y,marker+'-',color=col,ms=3,lw=1,markeredgecolor='white',mew=.32,label=label)
        ax.set(xlim=(-20,20),ylim=(-22,22),xlabel='This work '+UNIT,title='$'+AXES[i]+'$')
        ax.set_aspect('equal',adjustable='box')
        ax.tick_params(top=True,right=True)
    axes[0].set_ylabel('Median GPS1+ '+UNIT)
    axes[0].legend(frameon=False,fontsize=7.4,loc='upper left',handlelength=1.6)
    save(fig,OUT,'gps_inputs')

def conditions():
    p=read('panels')
    common.evidence(p,read('science')['partial'],['APO/r','DECam/g','DECam/r','DECam/z'])
    common.fig3(read('fig3'))
    common.paired_sky(p['paired'][0])
    for axis in [0,1]:common.native(read('native')['local'],axis)

def comparisons():
    fig,axes=plt.subplots(3,1,figsize=(5.9,9.7),subplot_kw={'projection':'mollweide'},layout='constrained')
    for ax,(k,title,lim) in zip(axes,[('xiao_multi','Joint multi-epoch vs. Xiao et al. (2025)',50),
                           ('nsc_joint','Joint vs. NSC DR2',80),('nsc_nsc_only','NSC only vs. NSC DR2',80)]):
        z=np.asarray(read('sky')[k]['rows'])
        z=z[(z[:,-1]>0)&(z[:,11:15].max(1)<=4)]
        a,d=hp.pix2ang(64,z[:,0].astype(int),lonlat=True)
        im=sky(ax,a,d,100*(1-z[:,-2]/z[:,-1]),Normalize(-lim,lim),'RdBu',size=3,paper_labels=True)
        ax.set_title(title,fontsize=10)
        fig.colorbar(im,ax=ax,orientation='horizontal',shrink=.68,aspect=42,pad=.04,extend='both',label=r'$P_{68}$ improvement (%)')
        print(k,len(z),int(z[:,1].sum()))
    save(fig,OUT,'joint_improvement')

def magnitude():
    variance_panels(read('variance')['rows'],OUT,include_sdss=True,width=1.)
    fig,axes=plt.subplots(1,2,figsize=(7.3,2.95),sharey=True,layout='constrained')
    for ax,tag,h in zip(axes,AXES,read('support')['qso']):
        im=ax.pcolormesh(h['x_edges'],h['y_edges'],np.ma.masked_less(np.array(h['density']).T,1),
                        norm=LogNorm(1,5000),cmap='Spectral_r',rasterized=True)
        x,y,e,n=np.asarray(h['trend']).T
        ax.axhline(0,ls='--',color='k',lw=.65)
        ax.errorbar(x,y,yerr=e,fmt='^',color='#a3201a',mec='white',mew=.25,ecolor='black',ms=3.3,elinewidth=.55)
        ax.set(xlabel='Observed source '+r'$r$ (mag)',title='$'+tag+'$',xlim=(20,23.5),ylim=(-40,40))
        ax.tick_params(top=True,right=True)
    axes[0].set_ylabel('Joint multi-epoch PM '+UNIT)
    fig.colorbar(im,ax=axes.tolist(),pad=.02,aspect=26,label='QSOs per bin',extend='max')
    save(fig,OUT,'qso_precision')

if __name__=='__main__':
    common.OUT=OUT
    OUT.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update(STYLE)
    for name in sys.argv[1:] or ['external','conditions','comparisons','magnitude']:
        globals()[name]()
