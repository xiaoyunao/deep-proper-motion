"""Only v2.24 aggregate histograms. No member, visit or prediction files."""
import os
from pathlib import Path

import numpy as np
from matplotlib.colors import LogNorm

from deep_pm.paper_figures_v25 import plt, STYLE, save
from deep_pm.io import digest, read_summary, save_json

os.environ['SOURCE_DATE_EPOCH']='1798329600'
plt.rcParams.update(STYLE)
plt.rcParams.update({'xtick.top':True,'ytick.right':True,'axes.titlesize':10})
BASE=Path(__file__).resolve().parents[1]
F=BASE/'figures/v224'
D=BASE/'results/summary'
I=D/'v224_physics_support.json'


def raw(ax,p,norm,tag,small=False):
    ax.axhline(0,color='#333333',ls=(0,(3,3)),lw=.6,zorder=3)
    if p is None:
        ax.text(.5,.6,'Insufficient support',va='center',ha='center',transform=ax.transAxes,fontsize=8)
        return
    z=np.ma.masked_less(np.array(p['hist']).T,1)
    im=ax.pcolormesh(p['x'],p['y'],z,norm=norm,cmap='Spectral_r',rasterized=True)
    rows=np.asarray(p['medians'],float)
    if len(rows):
        x,y,n,scale=rows[:,:4].T
        ax.vlines(x,y-scale,y+scale,color='#131313',lw=.7,zorder=4)
        ax.plot(x,y,ls='none',marker='^',ms=4.8,mew=.45,mfc='#d52b2b',mec='white',zorder=5)
    ax.text(.04,.955,tag,transform=ax.transAxes,fontsize=8.5,va='top',ha='left',zorder=6,
            bbox={'facecolor':'white','alpha':.92,'linewidth':0,'pad':.8})
    return im


def compose(data,order,rows,cols,size,stem,meta):
    fig,axes=plt.subplots(rows,cols,sharex=True,sharey=True,figsize=size,layout='constrained')
    amax=max(np.amax(data[k]['hist']) for row in order for k in row if k in data)
    norm=LogNorm(1,max(2,amax))
    info=[]
    im=None
    for row,keys in zip(axes,order):
        for ax,k in zip(row,keys):
            p=data.get(k)
            m=raw(ax,p,norm,k[0])
            if m is not None:im=m
            info.append(dict(key=k,measurements=p['n'],sources=p.get('objects',p['n']),
                             plotted=int(np.sum(p['hist']))) if p else dict(key=k,support=False))
    meta[stem]=dict(panels=info,normalization=['log',1,int(max(2,amax))])
    fig.colorbar(im,ax=axes.ravel().tolist(),location='bottom',shrink=.74,pad=.035,
                 aspect=52,label='Measurements per bin' if stem.startswith('03a') else 'Sources per bin')
    return fig,axes


def draw():
    F.mkdir(exist_ok=True,parents=True)
    q=read_summary(I)
    meta=dict(input=I.name,sha256=digest(I),script=digest(Path(__file__)),key='v2.20 dev QSO. J v2.12. Physical members frozen.',
        rules='pointlike is the signed response branch. Same colour, magnitude and geometry support for zenith and orthogonal components. Empty means no panel with 15 distinct sources. Red triangles show medians, black bars show NMAD. All members in medians, panel clipping only.',
        units='Single positions mas, E/N motion mas/yr. x is observed SDSS g-i minus 0.7 times tan(z) or observed project r. No dereddening.',
        bins='03a count bins on saved 48 x 72 mesh, min 30 visits per 0.3 mag trend bin. 03b 56 x 64, min 20 sources per 0.5 mag. Source components sum before median.')
    hist={(p['kind'],p['point'],p['coordinate']):p for p in q['histograms'] if p['role']=='QSO'}
    ns=['APO/r','DECam/g','DECam/r',"DECam/z","DECam/i","90Prime/g",'90Prime/r','Mosaic3/z']
    names=[u for u in ns if max([len(p['medians']) for (k,_,_),p in hist.items() if k==u] or [0])>=3]
    order=[[(n,k,c) for k in [True,False] for c in ['parallel','cross']] for n in names]
    stem='03a_zenith'
    fig,axes=compose(hist,order,len(order),4,(7.22,1.33*len(order)+.93),stem,meta)
    for ax,text in zip(axes[0],['Point','Point','Non-point','Non-point']):
        angle=r'\parallel' if ax in axes[0,::2] else r'\perp'
        ax.set_title(text+r'  $\Delta_{'+angle+r'}$')
    for ax in axes[:,0]:
        ax.set_ylim(-180,180)
        ax.set_yticks([-120,-60,0,60,120])
        ax.set_ylabel('Offset (mas)')
    for ax in axes[-1]:
        ax.set_xticks([-1,0,1])
        ax.set_xlim(-1.5,1.5)
        ax.set_xlabel(r'$[(g-i)-0.7]\ \tan z$')
    save(fig,F,stem)
    density={(p['field'],p['point']):p for p in q['density'] if p['role']=='QSO'}
    labels={'se':'SDSS','sn':'SDSS','le':'NSC','ln':'NSC','e':'Joint','n':'Joint'}
    order=[[(tag+axis,k) for k in [True,False] for axis in 'en'] for tag in ['s','l','']]
    stem='03b_early_late'
    palette={(labels[f],f,p):x for (f,p),x in density.items()}
    keys=[[(labels[f],f,k) for f,k in row] for row in order]
    fig,axes=compose(palette,keys,3,4,(7.22,5.14),stem,meta)
    for j,ax in enumerate(axes[0]):
        ax.set_title(('Point' if j<2 else 'Non-point')+[r'  $\mu_{\alpha*}$',r'  $\mu_\delta$'][j%2])
    for ax in axes[:,0]:
        ax.set_yticks([-10,-5,0,5,10])
        ax.set_ylim(-16,16)
        ax.set_ylabel(r'Contribution (mas yr$^{-1}$)',fontsize=8.6)
    for ax in axes[-1]:
        ax.set_xlim(16.5,23.5)
        ax.set_xticks([17,19,21,23])
        ax.set_xlabel(r'Observed $r$ (mag)')
    save(fig,F,stem)
    for k in ['03a_zenith','03b_early_late']:
        meta[k]['sha256']={ext:digest(F/(k+'.'+ext)) for ext in ['png','pdf']}
    save_json(D/'v224_physics_figure.json',meta)


if __name__=='__main__':
    draw()
