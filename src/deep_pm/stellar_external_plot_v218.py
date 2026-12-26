"""Faint external differences and matched-field contrasts from aggregate data only."""
import argparse
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, MaxNLocator

from .io import digest, save_json
from .paper_figures_v25 import STYLE, UNIT, np, plt, read, save

STAGES=('extra','fresh','new','dev')
YEAR=dict(extra='2.18',fresh='2.17',new='2.16',dev='2.15')
BINS={'20':[20,21],'21':[21,22],'22a':[22,22.5],'22b':[22.5,23],'23':[23,23.5]}
CENTERS=np.mean(list(BINS.values()),axis=1)
STYLES={'QSO':('#222222','o',':'),'HLC':('#bd302a','^','-'),'GPS1+':('#136a9d','s','--')}
NMIN=20
GROUP_MIN=5


def read_series(data,label):
    """Each row has an estimate and two CI endpoints. Missing bins remain NaN."""
    if data['modes']!='JT' or any(list(data['bins'][k])!=v for k,v in BINS.items()):
        raise ValueError('Unexpected mode order or observed-r bins')
    if data['levels'][:3]!=['med_e','med_n','p68'] or data['changes'][2]!='dP68_pct':
        raise ValueError('Unexpected score definitions')
    source=data['samples'].get(label,{})
    levels=np.full((len(BINS),4,3),np.nan)
    contrast=np.full((len(BINS),2,3),np.nan)
    details=[]
    for i,key in enumerate(BINS):
        row=source.get(key,{})
        raw=row.get('raw',{})
        pair=row.get('contrasts',{}).get('vs_QSO',{})
        n,ng=raw.get('n',0),raw.get('origin',0)
        a,b=pair.get('n',[0,0])
        nb=pair.get('blocks',0)
        if n>=NMIN and ng>=GROUP_MIN:
            ci=np.asarray(raw['level_origin'],float)[1,:,:3]
            p=np.asarray(raw['ci_origin']['JT'],float)[:,2]
            y=np.r_[raw['T']['bias'],raw['T']['p68'],raw['paired']['JT'][2]]
            levels[i]=np.column_stack([y,np.column_stack([ci,p]).T])
        if min(a,b)>=NMIN and nb>=GROUP_MIN and 'delta_ci' in pair['origin']:
            contrast[i]=np.column_stack([pair['delta'],np.asarray(pair['origin']['delta_ci']).T])
        details.append(dict(n=n,origins=ng,common_blocks=nb,matched_n=[a,b]))
    return levels,contrast,details


def draw(ax,x,y,style,history=False):
    c,marker,ls=style
    ok=np.isfinite(y).all(axis=1)
    if not ok.any():return
    if (y[ok,1]>y[ok,2]).any():raise ValueError('Reversed interval')
    # No joining across missing support or between independent batches.
    if not history:
        ax.vlines(x[ok],y[ok,1],y[ok,2],color=c,linewidth=.84,zorder=3)
        ax.plot(x,np.where(ok,y[:,0],np.nan),ls,color=c,linewidth=1.07,zorder=4)
    ax.plot(x[ok],y[ok,0],ls='none',marker=marker,ms=3.5 if history else 5,
            mfc='white' if history else c,mec=c if history else 'white',
            mew=.7 if history else .4,alpha=.68 if history else 1,zorder=2 if history else 5)


def plot(data,output):
    series={(s,k):read_series(data[s],k) for s in STAGES for k in STYLES}
    shown={}
    for key in STYLES:
        # External support differs by footprint. Use the latest supported
        # cohort for an entire series, never switch cohorts between bins.
        for s in (STAGES if key!='QSO' else ('extra',)):
            y=series[s,key][0]
            if np.isfinite(y).all(axis=(1,2)).sum()>=2:
                shown[key]=s
                break
    if 'QSO' not in shown or len(shown)<2:
        raise ValueError('Insufficient new QSO or external-star support')
    history_used=False
    matched=False
    fig,axes=plt.subplots(3,2,figsize=(7.2,6.55),sharex=True,
                         gridspec_kw={'height_ratios':[1.05,1,1]})
    fig.subplots_adjust(left=.12,right=.985,top=.905,bottom=.089,wspace=.29,hspace=.23)
    handles=[]
    masks={}
    for k,(key,s) in enumerate(shown.items()):
        y,_,_=series[s,key]
        style=STYLES[key]
        c,marker,ls=style
        handles.append(Line2D([],[],ls=ls,color=c,marker=marker,ms=4.5,lw=1.05,
                              label=f'{key}  (v{YEAR[s]})'))
        x=CENTERS+.052*(k-(len(shown)-1)/2)
        for j in range(2):
            draw(axes[0,j],x,y[:,j],style)
            draw(axes[2,j],x,y[:,2+j],style)
        for tag in STAGES:
            levels,z,rows=series[tag,key]
            common=np.isfinite(z).all(axis=(1,2))
            if common.any():
                matched=True
                hist=tag!=s
                history_used|=hist
                dx=.04 if not hist else .10+.058*[x for x in STAGES if x!=s].index(tag)
                at=CENTERS+(dx if key=='GPS1+' else -dx)
                for j in range(2):draw(axes[1,j],at,z[:,j],style,hist)
            masks[f'{tag}_{key}']=dict(support=rows,contrast=common.tolist(),
                raw=(np.isfinite(levels).all(axis=(1,2))&(s==tag)).tolist())
    if not matched:raise ValueError('No supported multi-field contrast')
    if history_used:
        handles.append(Line2D([],[],ls='none',marker='o',mfc='white',mec='.4',ms=4,
                              label='Other fields'))
    fig.legend(handles=handles,loc='upper center',frameon=False,ncol=len(handles),
               columnspacing=1.35,handletextpad=.48,fontsize=9)
    for j,label in enumerate((r'$\mu_{\alpha *}$',r'$\mu_\delta$')):
        axes[0,j].set_title(label,fontsize=12,pad=4)
        for i in range(2):
            ax=axes[i,j]
            if i==0:ax.axhspan(-.3,.3,color='#f0eee7',lw=0)
            ax.axhline(0,color='.42',lw=.63,ls='--',zorder=1)
    # Both components use the same bounds for a given statistic.
    for a,b in axes[:2]:
        lim=max(abs(v) for ax in [a,b] for v in ax.get_ylim())
        for ax in [a,b]:ax.set_ylim(-lim,lim)
    axes[0,0].set_ylabel('T median\n'+UNIT)
    axes[1,0].set_ylabel(r'$\Delta_{\rm T-J}$(stars $-$ QSO)'+'\n'+UNIT)
    axes[2,0].set_ylim(bottom=0)
    axes[2,0].set_ylabel(r'T radial $P_{68}$'+'\n'+UNIT)
    axes[2,1].axhline(0,color='.42',lw=.63,ls='--')
    axes[2,1].set_ylabel(r'$P_{68}$ change'+'\nvs. J (%)')
    for ax in axes.flat:
        ax.tick_params(which='both',labelsize=8.5,top=True,right=True)
        ax.set_xlim(20.,23.5)
        ax.xaxis.set_major_locator(FixedLocator(np.arange(20.,23.6,.5)))
        ax.yaxis.set_major_locator(MaxNLocator(5,prune='both'))
    for ax in axes[-1]:ax.set_xlabel(r'Observed source $r$ (mag)')
    limits=[list(ax.get_ylim()) for ax in axes.flat]
    save(fig,output,'03_faint')
    return dict(main_cohorts=shown,bin_edges=BINS,units='mas/yr except P68 percentage',
                observed_r='joint_multi_epoch; zone 3; SDSS and NSC both used',
                plotted='T median E/N, paired T minus J change of matched star minus QSO differences E/N, '
                        'T radial P68, 100*(P68_T/P68_J - 1). Negative percentage denotes improvement.',
                residual='QSO vs zero; HLC and GPS1+ vs their external PM, not intrinsic precision. '
                         'External errors and shared inputs can affect the differences.',
                conditional='Equal-origin mean of stellar minus QSO medians at common observed r; '
                            'at least three per population per origin. Historical contrasts open, unconnected.',
                bars='Raw 95% paired origin bootstrap, matched differences 95% delete-origin intervals. '
                     'Horizontal offsets for clarity. Shading +/-0.30 mas/yr.',
                limits=limits,min_objects=NMIN,min_origins=GROUP_MIN,
                rule='Most recent cohort with >=2 supported bins per external catalogue. QSO always v2.18. '
                     'Matched_n ordered stars, QSO. All bins left closed and right open.',
                masks=masks)


def render(root=Path('results/summary'),output=Path('figures/v218')):
    output.mkdir(parents=True,exist_ok=True)
    files={k:root/f'v218_faint_{k}.json' for k in STAGES}
    data={k:read(v) for k,v in files.items()}
    if any(k!=v['stage'] for k,v in data.items()):raise ValueError('Batch mismatch')
    with plt.rc_context(STYLE):
        manifest=plot(data,output)
    manifest.update(code=digest(Path(__file__)),inputs={k:digest(v) for k,v in files.items()})
    save_json(output/'03_faint.json',manifest)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('results/summary'))
    p.add_argument('--output',type=Path,default=Path('figures/v218'))
    render(**vars(p.parse_args()))
