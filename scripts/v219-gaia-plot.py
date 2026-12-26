"""Render P2c differential response from public aggregate histograms only."""
import argparse
from pathlib import Path

import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from deep_pm.paper_figures_v25 import STYLE, plt, save, read
from deep_pm.io import digest, save_json


LINES = {0:('J', '#61507e', '--'), 2:('T + Gaia', '#1265a0','-'),
         3:('T + shuffled Gaia', '#bf4f2f', ':')}
STEM = '30_gaia_differential'


def _cdf(row):
    counts=np.asarray(row['counts'])
    np.testing.assert_array_equal(counts.sum(axis=1)+row['overflow'],np.repeat(row['n'],4))
    curves=np.cumsum(counts,axis=1)*100./row['n']
    return np.asarray(row['radial_edges'])[1:],curves-curves[1]


def render(source,out):
    data=read(source)
    stages=[k for k in ('fresh','extra') if data[k].get('pm',{}).get('n',0)>=20]
    if not stages:
        print('Insufficient tracks for distributions.')
        return
    out.mkdir(exist_ok=True,parents=True)
    meta=dict(input=source.name,input_sha=digest(source),script_sha=digest(Path(__file__)),
              rows=stages,y_axis='signed logarithmic outside ±1 percentage point',comparison='Paired fraction enclosed minus T, percentage points. '
              'Unshown overflow remains in every denominator. Positive means a smaller residual.',
              injection='North response to 5 mas/yr times normalized east offset, concurrent '
              '5 mas/yr east bulk injection. Density is number of tracks per cell.',
              support={},columns=['held DECam visits','PM of affected joint tracks','injected PM difference'])
    maximum=max(2,max(np.max(data[k]['pm']['injection']['histogram']) for k in stages))
    limits=[]
    for section in ('position','pm'):
        span=max(np.max(abs(_cdf(data[k][section])[1])) for k in stages)
        limits.append(max(.2,1.15*span))
    n=len(stages)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(n,3,figsize=(7.35,2.00*n+.72),squeeze=False,sharex='col')
        fig.subplots_adjust(left=.097,right=.892,top=1-.50/fig.get_figheight(),
                            bottom=.43/fig.get_figheight(),wspace=.29,hspace=.12)
        for i,key in enumerate(stages):
            entry=data[key]
            obs=entry['position']
            pm=entry['pm']
            inj=pm['injection']
            meta['support'][key]=dict(visits=obs['n'],tracks=pm['n'],nights=entry['nights'],
                origins=pm['means']['origins'],exposures=entry['observed'],
                peak_nights=pm['paired']['peak_night']['groups'],
                injection_beyond_range=pm['n']-int(np.sum(inj['histogram'])))
            for j,rec in enumerate((obs,pm)):
                ax=axes[i,j]
                x,d=_cdf(rec)
                ax.axhline(0,color='.35',lw=.65)
                for k in [0,3,2]:
                    name,color,ls=LINES[k]
                    ax.step(np.r_[0,x],np.r_[0,d[k]],where='post',lw=1.12,c=color,ls=ls)
                ax.set_xlim(0,x[-1])
                ax.set_yscale('symlog',linthresh=1,linscale=.52)
                ax.set_yticks([-30,-10,-3,-1,0,1,3])
                ax.set_yticklabels(['−30','−10','−3','−1','0','1','3'])
                ax.set_ylim(-limits[j],max(4.,max(np.max(_cdf(data[k][('position','pm')[j]])[1]) for k in stages)*1.2))
                ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
            axes[i,0].set_ylabel(r'$F-F_{\rm T}$ (pp)')
            axes[i,0].text(.96,.93,key.capitalize(),ha='right',va='top',transform=axes[i,0].transAxes,
                    fontsize=8.5,bbox=dict(facecolor='white',edgecolor='none',pad=.5))
            ax=axes[i,2]
            mesh=ax.pcolormesh(inj['injection_edges'],inj['recovery_edges'],
                      np.array(inj['histogram']).T,cmap='viridis',norm=LogNorm(1,maximum))
            ax.plot([-5,5],[-5,5],color='.15',lw=.65,ls='--')
            ax.set_xticks([-4,-2,0,2,4])
            ax.set_yticks([-4,-2,0,2,4])
            ax.set_ylabel(r'Recovered $\Delta\mu_\delta$ (mas yr$^{-1}$)',labelpad=1.5,fontsize=8.8)
            for ax in axes[i]:
                ax.tick_params(axis='both',top=True,right=True,labelsize=8,direction='in')
        for j,title in enumerate(['Held DECam positions','Joint proper motions','Gradient transfer']):
            axes[0,j].set_title(title,pad=4,fontsize=10)
        axes[-1,0].set_xlabel(r'$|\Delta\mathbf{x}|$ (mas)')
        axes[-1,1].set_xlabel(r'$|\Delta\mathbf{\mu}|$ (mas yr$^{-1}$)')
        axes[-1,2].set_xlabel(r'Injected $\Delta\mu_\delta$ (mas yr$^{-1}$)')
        a=axes[-1,2].get_position()
        cax=fig.add_axes([a.x1+.012,a.y0,.012,axes[0,2].get_position().y1-a.y0])
        cb=fig.colorbar(mesh,cax=cax)
        cb.set_label('Stars per cell',fontsize=9)
        cb.ax.tick_params(labelsize=8,direction='in')
        fig.legend(handles=[Line2D([],[],lw=1.2,ls=l,color=c,label=n) for n,c,l in LINES.values()],
                   loc='upper center',ncol=3,frameon=False,fontsize=9)
        save(fig,out,STEM)
    save_json(out/(STEM+'.json'),meta)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=Path('results/summary/v219_gaia.json'))
    parser.add_argument('--output',type=Path,default=Path('figures/v219'))
    args=parser.parse_args()
    render(args.source,args.output)
