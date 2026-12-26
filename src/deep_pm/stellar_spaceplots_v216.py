"""Render paired P1 estimates from anonymous summaries only."""
import argparse
from pathlib import Path

from matplotlib import patheffects
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator, FixedFormatter
from .paper_figures_v25 import np, plt, STYLE, save, sky, read

ROOT=Path('results/summary')
OUTPUT=Path('figures/v216')
COLOURS=['#202020','#00669f','#b82738','#9c6300','#00a073']

def maps(report,output):
    fields=report['fields']['Q']['rows']
    ra,dec=np.asarray([[r['ra'],r['dec']] for r in fields]).T
    v=np.array([r['med'] for r in fields])
    k=len(report['methods'])
    fig,axes=plt.subplots(k,2,figsize=(8.5,2.42*k+.15),subplot_kw=dict(projection='mollweide'),squeeze=False)
    fig.subplots_adjust(left=.046,right=.976,bottom=.45/(2.42*k+.15),top=1-.21/(2.42*k+.15),hspace=.25,wspace=.14)
    for j,m in enumerate(report['methods']):
        for b,name in enumerate((r'$\mu_{\alpha *}$',r'$\mu_\delta$')):
            ax=axes[j,b]
            obj=sky(ax,ra,dec,v[:,j,b],Normalize(-5,5),'jet',size=4,label_lat=.96)
            ax.tick_params(axis='x',labelbottom=False)
            ax.tick_params(axis='y',pad=1,labelsize=6)
            for x in np.arange(-150,151,30):
                a=ax.text(np.deg2rad(x),np.deg2rad(-22),str((270-x)%360),fontsize=6.4,
                          ha='center',va='center',zorder=6)
                a.set_path_effects([patheffects.withStroke(linewidth=1.7,foreground='white')])
            ax.set_title(f'{m}   {name}',pad=4,fontsize=10)
    cb=fig.add_axes([.115,.25/(2.42*k+.15),.77,.09/(2.42*k+.15)])
    c=fig.colorbar(obj,cax=cb,orientation='horizontal',extend='both',
                    label=r'QSO median proper motion (mas yr$^{-1}$)')
    c.ax.tick_params(labelsize=7)
    save(fig,output,'02_spatial')

def angular(report,output):
    chosen=[(k,t) for k,t in [('QQ','QSO × QSO'),('Qgal','QSO × Galaxies'),('QGaia','QSO × Gaia stars')]
            if report['pairs'][k]['possible']]
    if not chosen:return
    edges=np.array(report['edges'])
    x=np.sqrt(edges[1:]*edges[:-1])
    x[0]=edges[1]/2
    modes=report['methods']
    fig,axes=plt.subplots(2,len(chosen),figsize=(max(5.4,2.88*len(chosen)),4.4),squeeze=False,sharex=True)
    fig.subplots_adjust(left=.095,right=.975,top=.92,bottom=.20,wspace=.25,hspace=.075)
    for col,(tag,label) in enumerate(chosen):
        a,b=axes[:,col]
        data=report['pairs'][tag]
        raw=np.array(data['raw'][:-1],float)
        err=data['errors']['origin']['bins']
        ok=(np.array(data['n'][:-1])>=50)&(np.array(err['groups'])>=5)
        a.set_title(label,fontsize=10)
        for ax in a,b:
            ax.set_xscale('log')
            ax.axvspan(*report['primary'],color='#f0eee7',lw=0)
            ax.axhline(0,color='.5',ls='--',lw=.6)
            ax.xaxis.set_major_locator(FixedLocator([.03,.1,.3,1,3,10]))
            ax.xaxis.set_major_formatter(FixedFormatter(['0.03','0.1','0.3','1','3','10']))
            ax.tick_params(labelsize=8,right=True,top=True)
            ax.set_xlim(.018,11.)
        for j,m in enumerate(modes):
            for ax,y,ci in [(a,raw[:,j],'ci'),(b,raw[:,j]-raw[:,0],'delta')]:
                if ax is b and j==0:continue
                z=np.asarray(err[ci],float)[:,j]
                dx=x*(1.09**(j-.5*(len(modes)-1)))
                lower=np.where(ok,z[:,0],np.nan)
                upper=np.where(ok,z[:,1],np.nan)
                y=np.where(ok,y,np.nan)
                c=COLOURS[j]
                ax.vlines(dx,lower,upper,color=c,lw=.75)
                ax.plot(dx,y,'-',marker=['o','^','s','v','+'][j],ms=4,color=c,label=m,lw=1.15)
        b.set_xlabel(r'$\theta$ (deg)')
        if not col:
            a.set_ylabel(r'$C(\theta)$ (mas$^2$ yr$^{-2}$)')
            b.set_ylabel(r'$C - C_{\rm J}$ (mas$^2$ yr$^{-2}$)')
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',fontsize=9,ncol=len(modes),frameon=False)
    save(fig,output,'02_angular')

def draw(report,output=OUTPUT):
    output.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(STYLE):
        if report['fields'].get('Q',{}).get('cells'):maps(report,output)
        angular(report,output)

if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--stage',default='new')
    args=arg.parse_args()
    draw(read(ROOT/f'v216_spatial_{args.stage}.json'))
