"""Re-render only calibration-sensitive science panels from the public aggregates."""
from pathlib import Path
import sys
import numpy as np
from matplotlib.colors import LogNorm,Normalize
from .paper_figures_v25 import plt,STYLE,save,hp,sky,AXES,UNIT
from .io import read_summary
from . import final_figures_v211 as legacy
from . import closure_figures_v210 as common

OUT=Path('figures/v212_production')

def read(name):
    p=Path('results/summary')/('v212_'+name+'.json')
    return read_summary(p if p.exists() else p.with_suffix('.json.gz'))

def paired(ax,old,new,limit,ymax):
    values=np.ma.masked_less(np.asarray(new['density']).T,1)
    image=ax.pcolormesh(new['x_edges'],new['y_edges'],values,norm=LogNorm(1,ymax),
                       cmap='Spectral_r',rasterized=True)
    ax.axhline(0,color='0.2',ls='--',lw=.6)
    for series,color,label,fmt in [(old,'#212121','C0','o--'),(new,'#a50026','J','^-')]:
        if not series['trend']:continue
        x,y,m,n=np.array(series['trend']).T
        # Keep the before/after tracks readable on the highest-density cells.
        ax.plot(x,y,fmt,color='white',lw=2.2,ms=5.,mec='white',zorder=3)
        ax.errorbar(x,y,yerr=1.2533*m/np.sqrt(n),color=color,fmt=fmt,mec='white',mew=.3,
                    ms=4.2,lw=1.,elinewidth=.75,label=label,zorder=4)
    ax.tick_params(top=True,right=True)
    ax.set_ylim(-limit,limit)
    return image

def directions():
    data=read('directions_final')
    for label,title in [('QSO','QSOs'),('galaxy','Held galaxies'),('star','Gaia DR3 stars')]:
        fig,axes=plt.subplots(2,3,figsize=(7.35,4.55),sharex=True,sharey=True,layout='constrained')
        for j,band in enumerate('grz'):
            h=data[label]['DECam/'+band]
            for i,k in enumerate(['par','perp']):
                ax=axes[i,j]
                im=paired(ax,h['raw'+k],h['new'+k],100,{'QSO':6000,'galaxy':1000,'star':400}[label])
                if not i:ax.set_title('DECam '+r'$'+band+'$',size=10)
                if j==0:ax.set_ylabel(('Zenith' if i==0 else 'Transverse')+' residual (mas)')
                if i:ax.set_xlabel(r'$(g-i-0.7)\tan z$ (mag)')
                ax.set_xticks([-1,0,1,2])
                ax.set_xlim(-1.5,2.5)
        axes[0,0].legend(frameon=True,facecolor='white',edgecolor='none',framealpha=.93,loc='upper right',ncol=2,fontsize=7,handletextpad=.2,columnspacing=.55)
        fig.colorbar(im,ax=axes.ravel().tolist(),aspect=34,pad=.02,label=title+' · J measurements per bin',extend='max')
        save(fig,OUT,label.lower()+'_directions')

def trends():
    curves=read('support')['curves']
    fig,axes=plt.subplots(2,2,figsize=(7.25,5.2),sharex='col',sharey=True,layout='constrained')
    for j,k in enumerate(['obs_gi','r']):
        for i,a in enumerate('en'):
            ax=axes[i,j]
            h=curves[k]
            im=paired(ax,h['base'+a],h['pm_'+a],8,12000)
            if not j:ax.set_ylabel('$'+AXES[i]+'$ '+UNIT)
            if i:ax.set_xlabel(['Observed '+r'$g-i$ (mag)','Observed source '+r'$r$ (mag)'][j])
    axes[0,0].legend(frameon=True,facecolor='white',edgecolor='none',framealpha=.93,loc='upper left',ncol=2,fontsize=8)
    fig.colorbar(im,ax=axes.ravel().tolist(),aspect=36,pad=.02,label='Joint multi-epoch QSOs per J bin',extend='max')
    save(fig,OUT,'qso_colour_magnitude')

def sky_change():
    m=read('maps')['before_after']
    z=np.array(m['rows'])
    z=z[z[:,11:15].max(1)<=2]
    a,d=hp.pix2ang(m['nside'],z[:,0].astype(int),lonlat=True)
    fig,axes=plt.subplots(2,2,figsize=(7.4,5.1),subplot_kw={'projection':'mollweide'},layout='constrained')
    for i,title in enumerate(['C0','J']):
        for j,ax in enumerate(axes[i]):
            im=sky(ax,a,d,z[:,3+2*i+j],Normalize(-4,4),'jet',size=1.6,paper_labels=True)
            ax.set_title(title+'    Median $'+AXES[j]+'$',fontsize=10,pad=3)
    fig.colorbar(im,ax=axes.ravel().tolist(),orientation='horizontal',shrink=.61,aspect=45,pad=.05,extend='both',label=UNIT)
    print('paired sky',len(z),int(z[:,1].sum()))
    save(fig,OUT,'qso_sky_change')

def science():
    common.sky_maps(read('maps'),read('gmaps')['cells'],False)
    sky_change()
    common.stars({name:obj['plots'] for name,obj in read('external')['samples'].items()})
    legacy.comparisons()
    legacy.magnitude()
    trends()

if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update(STYLE)
    common.OUT=legacy.OUT=OUT
    legacy.read=read
    for name in sys.argv[1:] or ['directions','science']:globals()[name]()
