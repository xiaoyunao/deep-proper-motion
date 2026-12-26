"""J versus T in identical magnitude bins. Retain all cross-bin results in tables."""
from pathlib import Path
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator,MaxNLocator
from .io import digest,save_json
from .paper_figures_v25 import STYLE,UNIT,np,plt,read,save

BINS={'20':[20,21],'21':[21,22],'22a':[22,22.5],'22b':[22.5,23],'23':[23,23.5]}
CENTERS=np.mean(list(BINS.values()),axis=1)
STYLES={'QSO':('#222222','o',':'),'HLC':('#bd302a','^','-'),'GPS1+':('#136a9d','s','--')}


def series(data,label):
    if data['modes']!='JT' or any(list(data['bins'][k])!=v for k,v in BINS.items()):
        raise ValueError('Unexpected mode order or observed-r bins')
    if data['levels'][:3]!=['med_e','med_n','p68'] or data['changes'][:3]!=['dabs_e','dabs_n','dP68_pct']:
        raise ValueError('Unexpected score definitions')
    vals=np.full((6,len(BINS),3),np.nan)
    mask={}
    for i,key in enumerate(BINS):
        d=(data['samples'][label][key]['raw'] if label=='QSO'
           else data['external_mag'][label]['both'][key])
        valid=d['n']>=20 and d.get('origin',0)>=5
        mask[key]=dict(n=d['n'],origins=d.get('origin',0),shown=valid)
        if valid:
            vals[[0,1,4],i,0]=[*d['T']['bias'],d['T']['p68']]
            vals[[2,3,5],i,0]=d['paired']['JT'][:3]
            vals[[0,1,4],i,1:]=np.asarray(d['level_origin'])[1,:,:3].T
            vals[[2,3,5],i,1:]=np.asarray(d['ci_origin']['JT'])[:,:3].T
    return vals,mask


def render(root=Path('results/summary'),output=Path('figures/v218')):
    output.mkdir(parents=True,exist_ok=True)
    file=root/'v218_faint_extra.json'
    data=read(file)
    assert data['stage']=='extra'
    manifest=dict(source=digest(file),code=digest(Path(__file__)),support={},bins=BINS,
                  selection='extra; QSO observed r, external stars observed AND external r in bin; n>=20 and >=5 origins',
                  series='T median E,N; |median T| minus |median J| E,N; P68(T); 100*(P68(T)/P68(J)-1)',
                  intervals='95% paired origin resampling; empty and under-supported bins omitted')
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(3,2,figsize=(7.2,6.35),sharex=True)
        fig.subplots_adjust(left=.128,right=.985,top=.905,bottom=.085,wspace=.29,hspace=.21)
        handles=[]
        for k,(key,(c,marker,ls)) in enumerate(STYLES.items()):
            y,manifest['support'][key]=series(data,key)
            label='QSO  (zero)' if key=='QSO' else 'Stars − '+key
            handles.append(Line2D([],[],ls=ls,color=c,marker=marker,ms=4.5,lw=1.05,label=label))
            x=CENTERS+.059*(k-1)
            for ax,values in zip(axes.flat,y):
                ok=np.isfinite(values).all(1)
                ax.vlines(x[ok],*values[ok,1:].T,color=c,lw=.94)
                ax.plot(x,values[:,0],ls=ls,color=c,marker=marker,ms=4.7,mec='white',mew=.4,lw=1.1)
        fig.legend(handles=handles,loc='upper center',frameon=False,ncol=3,
                   columnspacing=1.7,handletextpad=.55,fontsize=9.5)
        for j,label in enumerate((r'$\mu_{\alpha *}$',r'$\mu_\delta$')):
            axes[0,j].set_title(label,fontsize=12,pad=4)
            for i in range(2):
                ax=axes[i,j]
                if i==0:ax.axhspan(-.3,.3,color='#eeeae0',lw=0)
                if i==1:ax.axhline(.30,color='#ba7a52',ls=':',lw=.8)
                ax.axhline(0,color='.42',lw=.63,ls='--',zorder=1)
        for pair in axes[:2]:
            lim=max(abs(v) for ax in pair for v in ax.get_ylim())
            for ax in pair:ax.set_ylim(-lim,lim)
        axes[0,0].set_ylabel('T median\n'+UNIT)
        axes[1,0].set_ylabel(r'$|b_{\rm T}| - |b_{\rm J}|$'+'\n'+UNIT)
        axes[2,0].set_ylim(bottom=0)
        axes[2,0].set_ylabel(r'T radial $P_{68}$'+'\n'+UNIT)
        axes[2,1].axhline(0,color='.42',lw=.63,ls='--')
        axes[2,1].set_ylabel(r'$P_{68}$ change'+'\nvs. J (%)')
        for ax in axes.flat:
            ax.tick_params(which='both',labelsize=8.5,top=True,right=True)
            ax.set_xlim(20.,23.)
            ax.xaxis.set_major_locator(FixedLocator(np.arange(20.,23.1,.5)))
            ax.yaxis.set_major_locator(MaxNLocator(5,prune='both'))
        for ax in axes[-1]:ax.set_xlabel(r'Observed $r$ (mag)')
        save(fig,output,'03_faint')
    save_json(output/'03_faint.json',manifest)


if __name__=='__main__':render()
