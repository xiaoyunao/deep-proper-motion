"""P2 figures from de-identified v219 outputs. Run from the repository root."""
from pathlib import Path
import json
import numpy as np
from matplotlib.lines import Line2D
from deep_pm.paper_figures_v25 import STYLE, save, plt, digest

ROOT = Path('results/summary')
OUT = Path('figures/v219')
COL = {'J':'#244877','L':'#17866f','T':'#bc3e27'}
UNIT = r'(mas yr$^{-1}$)'
CHI = -2*np.log(1-.6827)


def angular(data):
    refs = ['fresh']+[s for s in ('seal',) if s in data and len(data[s]['pairs'])==2]
    fig, axs = plt.subplots(len(refs),2,figsize=(7.2,2.42*len(refs)+.46),squeeze=False,
                            sharey='row',sharex=True, layout='constrained')
    for i,tag in enumerate(refs):
        entry = data[tag]
        pairs = entry['clean_pairs'] if isinstance(entry.get('clean_pairs'),dict) else entry['pairs']
        edges = np.array(entry['edges'])
        x = np.sqrt(edges[1:]*edges[:-1])
        x[0] = .025
        for j,(name,label) in enumerate([('QQ','QSO × QSO'),('Qgal','QSO × held galaxies')]):
            ax = axs[i,j]
            q = pairs[name]
            ax.set_xscale('log')
            ax.axvspan(.05,.5,color='.94')
            ax.axhline(0,lw=.65,color='.35',zorder=0)
            for mode,mk in [('J','o'),('T','^')]:
                m = entry['modes'].index(mode)
                y = np.asarray(q['raw'][:-1],float)[:,m]
                ci = np.asarray(q['errors']['origin']['bins']['ci'],float)[:,m]
                ax.fill_between(x,*ci.T,color=COL[mode],lw=0,alpha=.14)
                ax.plot(x,y,marker=mk,ms=3.8,color=COL[mode],lw=1,label=mode)
                ax.plot(x,np.asarray(q['centered'][:-1],float)[:,m],
                        color=COL[mode],lw=.9,ls='--')
            ax.set_xlim(.017,10.)
            if not j:
                ax.set_ylabel(r'$\langle\mu_1\cdot\mu_2\rangle$   (mas$^2$ yr$^{-2}$)')
            if i==len(refs)-1:
                ax.set_xlabel('Angular separation (deg)')
            who = 'v2.17' if tag=='fresh' else 'v2.19'
            ax.set_title(f'{who}    {label}', fontsize=10)
            if not j and not i:
                ax.legend(frameon=False,loc='upper right',ncol=2,columnspacing=1)
            ax.margins(y=.09)
    save(fig,OUT,'20_angular')


def apertures(data):
    cohorts = [s for s in ('dev','new','fresh','extra','seal') if s in data]
    markers = ['o','D','s','v','^']
    fig,axs = plt.subplots(2,2,figsize=(7.2,4.90),sharey='row',layout='constrained')
    panels = [('Q21',.21,r'QSO, $21\leq r<22$'),('Q22',.21,r'QSO, $22\leq r<23$'),
              ('held',.145,'Held galaxies'),('held',.21,'Held galaxies')]
    for ax,(role,rad,label) in zip(axs.ravel(),panels):
        ax.set_title(label+rf'     $R={rad:g}^\circ$',fontsize=10)
        ax.set_xscale('log',base=2)
        ticks = [5,10] if role!='held' else [5,10,20,40]
        ax.set_xticks(ticks,labels=[str(t) for t in ticks])
        ax.set_xlim(4,ticks[-1]*1.23)
        for s,tag in enumerate(cohorts):
            cells = data[tag]['apertures'][role]
            offset = 2**((s-2)*.065)
            if role != 'held':
                pair = cells['fixed_fields'].get('circle_0.210_5-circle_0.210_10')
                if not pair or pair['fields']<5:
                    continue
                xx = np.array([5,10])*offset
                yy = np.asarray(pair['rms']).T
            else:
                xx,yy,zz = [],[],[]
                for n in ticks:
                    r = cells.get(f'circle_{rad:.3f}_{n}')
                    if r and r['fields']>=5:
                        xx.append(n*offset)
                        yy.append(r['rms'])
                        zz.append(r['conditional'])
                if not xx:
                    continue
                ax.plot(xx,[y[0] for y in zz],color='.25',lw=.7,ls='--',alpha=.7)
            for mode,m in (('J',0),('T',-1)):
                ax.plot(xx,[y[m] for y in yy],color=COL[mode],lw=.85,ms=4.4,alpha=.9,
                        marker=markers[s],markeredgewidth=.3,mec='white')
    for ax in axs[1]:
        ax.set_xlabel('Sources per aperture')
    for ax in axs[:,0]:
        ax.set_ylabel('RMS of mean  '+UNIT)
        ax.set_ylim(bottom=0)
    handles = [Line2D([],[],lw=1.2,color=COL[m],label=m) for m in ('J','T')]
    handles.append(Line2D([],[],lw=.8,ls='--',color='.25',label='J forecast'))
    for s,tag in enumerate(cohorts):
        handles.append(Line2D([],[],ls='',color='.15',marker=markers[s],ms=4,label=tag))
    # Space at the bottom is reserved for a single shared key.
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,.003),
               frameon=False,fontsize=8.4,ncol=len(handles),columnspacing=1.2,handletextpad=.4)
    save(fig,OUT,'21_apertures')


def cluster(a):
    # Mean vector ellipses are conditional predictions, not empirical
    # uncertainties in the absence of foreground contamination.
    fig,axs = plt.subplots(1,2,figsize=(7.2,3.35),layout='constrained')
    t = np.linspace(0,2*np.pi,240)
    circ = np.sqrt(CHI)*np.array([np.cos(t),np.sin(t)])
    for ax in axs:
        ax.axhline(0,ls=':',color='0.55',lw=.65)
        ax.axvline(0,ls=':',color='0.55',lw=.65)
        ax.plot(0,0,marker='*',ms=8,color='k',zorder=6)
        ax.set_aspect('equal',adjustable='box')
        ax.set_xlabel(r'$\Delta\mu_{\alpha*}$  '+UNIT)
        ax.set_ylabel(r'$\Delta\mu_\delta$  '+UNIT)
    for m,color in COL.items():
        i = a['modes'].index(m)
        for label,mk,ls in [('bright','o','-'),('faint','^','--'),('delta','s','-')]:
            ax = axs[int(label=='delta')]
            z = a['matched'][label]
            point = np.asarray(z['residual'][i])
            moment = z['moments'][m]
            cov = moment['cov'] if label=='delta' else moment['difference_cov'][1]
            ellipse = point[:,None]+np.linalg.cholesky(cov)@circ
            ax.plot(*ellipse,color=color,lw=1.05,ls=ls)
            ax.plot(*point,color=color,marker=mk,ms=4.9,mec='white',mew=.4,zorder=5)
        v = a['matched']['delta']['residual'][i]
        axs[1].annotate('',xy=v,xytext=(0.,0.),arrowprops={'arrowstyle':'->','lw':1.,'color':color})
    axs[0].set(xlim=(-3.7,.42),ylim=(-2.65,1.47))
    axs[1].set(xlim=(-1.22,1.18),ylim=(-.3,2.10))
    axs[0].set_title('NGC 5466   /   Relative to external PM',fontsize=10)
    axs[1].set_title('Faint minus bright',fontsize=10)
    axs[0].legend(handles=[Line2D([],[],marker=m,color='k',ls=ls,lw=.8,ms=4,label=label)
        for m,ls,label in [('o','-',r'$19\leq r_0<21$'),('^','--',r'$21\leq r_0<23$')]],
        loc='lower right',frameon=False,fontsize=8)
    axs[1].legend(handles=[Line2D([],[],lw=1.25,color=COL[m],label=m) for m in 'JLT'],
                  loc='upper right',frameon=False,fontsize=8.5)
    save(fig,OUT,'22_ngc5466')


def main():
    plt.rcParams.update({**STYLE,'xtick.top':True,'ytick.right':True})
    OUT.mkdir(exist_ok=True,parents=True)
    paths = {p.stem.split('_')[-1]:p for p in ROOT.glob('v219_groups_*.json')}
    data = {key:json.loads(p.read_text()) for key,p in paths.items()}
    angular(data)
    apertures(data)
    paths['cluster'] = ROOT/'v219_cluster.json'
    cluster(json.loads(paths['cluster'].read_text()))
    manifest = {p.name:digest(p) for p in [Path(__file__),*paths.values(),*sorted(OUT.glob('2[0-2]_*'))]}
    (ROOT/'v219_group_figure_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    main()
