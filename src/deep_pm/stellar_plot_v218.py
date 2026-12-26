"""Fixed T: compare one-axis conditional coverage from public summaries."""
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from .paper_figures_v25 import STYLE, plt, np, save, read
from .io import digest,save_json

BINS=['20','21','22','23']
POSITIONS=np.array([20.5,21.5,22.5,23.25])
MODES=dict(W=('#292929','o','-','W  ·  50 mas'),
           F=('#227399','s','--','F  ·  survey floors'),
           N=('#b03125','^',':','N  ·  F + night covariance'))
COLUMNS=[('pm','QSO','QSO proper motion'),('sdss','pooled','SDSS run withheld'),
         ('nsc','pooled','NSC night withheld')]


def render(source=Path('results/summary/v218_scores_extra.json'),out=Path('figures/v218')):
    data=read(source)
    tasks=data['tasks']
    manifest=dict(code=digest(Path(__file__)),source=digest(source),positions=POSITIONS.tolist(),
                  bands=BINS,level=68.27,tolerance_pp=3,min_origins=5,min_sources=20,
                  error='95% origins, conditional on sample and fitted scales',
                  coverage='pointlike response only. QSO PM, pooled pointlike predictions.',
                  support={})
    out.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,3,figsize=(7.4,4.28),sharex=True,sharey=True)
        fig.subplots_adjust(left=.093,right=.984,top=.824,bottom=.131,wspace=.08,hspace=.12)
        for j,(task,label,title) in enumerate(COLUMNS):
            sample=tasks[task][label]
            rows=[sample.get(b,{}).get('point' if label=='QSO' else 'all',{}) for b in BINS]
            valid=np.array([row.get('n',0)>=20 and 'ci_origin' in row for row in rows])
            manifest['support'][task]=[dict(n=row.get('n',0),groups=row.get('groups',{}),shown=bool(v)) for row,v in zip(rows,valid)]
            axes[0,j].set_title(title,fontsize=10,pad=5)
            for i,ax in enumerate(axes[:,j]):
                ax.axhspan(65.27,71.27,facecolor='#eeeae0',lw=0)
                ax.axhline(68.27,ls='--',lw=.68,color='.40')
                for k,(mode,(color,marker,line,_)) in enumerate(MODES.items()):
                    x=POSITIONS+(k-1)*.068
                    y=np.array([100*a[mode]['c1'][i] if v else np.nan for a,v in zip(rows,valid)])
                    ci=np.array([100*np.asarray(a['ci_origin'][mode]['c1'])[:,i] if v else
                                 [np.nan,np.nan] for a,v in zip(rows,valid)])
                    ax.vlines(x[valid],*ci[valid].T,colors=color,lw=.9)
                    ax.plot(x,y,ls=line,color=color,marker=marker,mec='white',mew=.38,ms=4.7,lw=1.)
                if j==0:ax.set_ylabel(('East' if i==0 else 'North')+r'  $1\sigma$ coverage (%)')
                ax.set_xlim(20,23.5)
                ax.set_xticks([20,21,22,23])
                ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
                ax.tick_params(labelsize=8.5,top=True,right=True)
        for ax in axes[1]:ax.set_xlabel(r'Observed $r$ (mag)')
        lo,hi=axes[0,0].get_ylim()
        axes[0,0].set_ylim(max(lo-1,0),min(hi+1,101))
        handles=[Line2D([],[],color=c,marker=m,ls=l,lw=1.,ms=4.,label=txt) for c,m,l,txt in MODES.values()]
        fig.legend(handles=handles,loc='upper center',ncol=3,frameon=False,columnspacing=1.9)
        save(fig,out,'01_coverage')
    save_json(out/'01_coverage.json',manifest)


if __name__=='__main__':render()
