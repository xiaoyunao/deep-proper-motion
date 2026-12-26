"""Comparison of three physically supported reference networks from aggregate bins."""
import argparse
from pathlib import Path
from matplotlib.colors import LogNorm
from matplotlib.ticker import MaxNLocator
from .paper_figures_v25 import np,plt,STYLE,save,read

OUTPUT=Path('figures/v216')
METHODS={'G':(r'$G_J$   Galaxies','#245992','s-'),
         'A':(r'$A_J$   Gaia anchors','#077762','o--'),
         'H':(r'$H_J$   Joint','#b5272a','^-'),
         'J':('J   Production','#333333','x:')}


def render(report,output=OUTPUT):
    sources=['QSO','HLC','GPS1+']
    modes=report['modes']
    k=modes.index('H')
    good=[p for p in sources if len(report['density'].get(p,{}).get('trend',[]))>=4]
    if not good:raise ValueError("No supported strict intersection to display")
    rows=len(good)
    fig=plt.figure(figsize=(7.6,3.6*rows+.68))
    grid=fig.add_gridspec(rows,2,wspace=.075,hspace=.17,left=.12,right=.97,
                          top=1-.35/(3.6*rows+.68),bottom=.52/(3.6*rows+.68))
    norm=LogNorm(1,max(2,max(np.max(report['density'][p]['h'][k]) for p in good)))
    axes=[]
    for i,p in enumerate(good):
        s=report['density'][p]
        d=np.asarray(s['h'][k])
        x=np.array([r['r'] for r in s['trend']])
        y=np.array([r['pct'] for r in s['trend']])
        w=.5*(y[:,2]-y[:,0])
        # Zero-centred median scale, common to both axes within the sample.
        medbound=max(1.,np.ceil(1.14*np.abs(y[:,1]).max()*2)/2)
        sigbound=max(3.,np.ceil(1.14*w.max()))
        for c in range(2):
            gs=grid[i,c].subgridspec(3,1,height_ratios=[2.7,1,1],hspace=.04)
            top,mid,bot=[fig.add_subplot(cell) for cell in gs]
            axes.append(top)
            im=top.pcolormesh(s['x'],s['y'],d[c].T,norm=norm,cmap='Spectral_r',rasterized=True)
            top.axhline(0,ls='--',lw=.6,color='0.35')
            top.vlines(x,y[:,0,k,c],y[:,2,k,c],lw=.8,color='black')
            top.scatter(x,y[:,1,k,c],marker='^',color='#ba1425',edgecolor='white',lw=.4,s=22)
            top.set_ylim(-24,24)
            top.set_yticks([-20,-10,0,10,20])
            top.set_title([r'$\mu_{\alpha *}$',r'$\mu_\delta$'][c] if i==0 else '',pad=4)
            text=p if p=='QSO' else r'$\Delta$ wrt '+p
            top.text(.028,.93,text+'   '+r'$H_J$',transform=top.transAxes,va='top',
                     bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2))
            mid.axhline(0,ls='--',lw=.65,color='0.48')
            # Line breaks for empty/low-count bins; the retained support may be interrupted.
            xx=np.arange(20.125,23.5,.25)
            loc=np.searchsorted(xx,x)
            for name,(label,color,style) in METHODS.items():
                j=modes.index(name)
                vals=np.full((2,len(xx)),np.nan)
                vals[:,loc]=np.vstack([y[:,1,j,c],w[:,j,c]])
                for ax,t in zip([mid,bot],vals):
                    ax.plot(xx,t,style,color=color,label=label,ms=3.4,lw=1.15,mew=.72)
            mid.set_ylim(-medbound,medbound)
            bot.set_ylim(0,sigbound)
            for a in (top,mid,bot):
                a.set_xlim(20,23.5)
                a.tick_params(which='both',top=True,right=True,labelsize=8)
                a.tick_params(axis='x',labelbottom=a==bot and i==rows-1)
                if c==1:a.tick_params(axis='y',labelleft=False)
                if a!=top:a.yaxis.set_major_locator(MaxNLocator(nbins=3,prune='both',min_n_ticks=2))
            if c==0:
                top.set_ylabel('PM residual\n'+r'(mas yr$^{-1}$)',fontsize=9)
                mid.set_ylabel('Median',fontsize=9)
                bot.set_ylabel(r'$\sigma_{68}$',fontsize=9)
            if i==rows-1:bot.set_xlabel(r'Observed source $r$ (mag)')
    cb=fig.add_axes([.991,.36,.015,.31])
    fig.colorbar(im,cax=cb,label=r'$H_J$ sources per bin')
    fig.legend(*bot.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.54,1.02),
               ncol=4,frameon=False,fontsize=9)
    output.mkdir(exist_ok=True,parents=True)
    save(fig,output,'04_frames')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stage',choices=['new3','dev3'],default='new3')
    args=p.parse_args()
    with plt.rc_context(STYLE):
        render(read(Path('results/summary')/f'v216_metrics_{args.stage}.json'))
