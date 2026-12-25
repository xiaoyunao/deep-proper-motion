"""Figures only from anonymous histograms and paired quantiles."""
from .paper_figures_v25 import np,plt,STYLE,save,read
from pathlib import Path
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogLocator
D=Path('figures/v215')
C=['#303030','#d33c35','#3879af','#008575','#90539a','#de8c2b']
def render(s):
    d=s['direction'].get('test',{})
    if d.get('trends'):
        hist=d['density']
        norm=LogNorm(1,max(np.max(hist['counts']),2))
        fig,axes=plt.subplots(2,2,figsize=(7.5,4.1),gridspec_kw=dict(height_ratios=[3,1],hspace=.03,wspace=.08),sharex=True,sharey='row')
        for j,(ax,base) in enumerate(zip(*axes)):
            im=ax.pcolormesh(hist['x'],hist['y'],np.asarray(hist['counts'][j]).T,cmap='Spectral_r',norm=norm,rasterized=True)
            ax.text(.04,.92,['J','J + '+r'$D_i$'][j],transform=ax.transAxes,va='top',bbox=dict(facecolor='white',edgecolor='none',alpha=.93,pad=2))
            x=np.array([a['mid'] for a in d['trends']])
            q=np.array([a['pct'] for a in d['trends']])[:,:,j].T
            for a in (ax,base):a.axhline(0,color='0.5',lw=.7,ls='--')
            ax.vlines(x,q[0],q[2],color='k',lw=.75)
            ax.scatter(x,q[1],marker='^',color='#d52626',edgecolor='white',lw=.4,s=22)
            base.plot(x,q[1],'^-',color=C[1],ms=3,lw=1)
            base.set_xlabel(r'Observed $i-z$ (mag)')
        axes[0,0].set_ylabel(r'$\Delta\theta_\parallel$ (mas)')
        axes[1,0].set_ylabel('Median\n(mas)')
        fig.colorbar(im,ax=axes.ravel().tolist(),pad=.027,aspect=26,label='Measurements per bin')
        save(fig,D,'01_zenith')
    labels={'test':'Gaia DR3','QSO':'QSO','held':'Galaxies','HLC':'Stripe 82','GPS1+':'GPS1+'}
    show=[(k,v) for k,v in labels.items() if 'use' in s['results'][k+'_0']['delta']]
    if show:
        fig,axes=plt.subplots(1,len(show),figsize=(max(5,2.30*len(show)),2.9),sharex=True,sharey=True,squeeze=False)
        for a,(k,name) in zip(axes.flat,show):
            z=s['results'][k+'_0']['delta']['use']
            for j,(pair,text) in enumerate(zip(['JL','LR','JI','XG','JG'],
                                 ['Local network','Reference law',r'$D_i$ on J',r'$D_i$ on G','Full G'])):
                a.semilogx(z['r'],z['cdf'][s['comparisons'].index(pair)],color=C[j],label=text,
                         lw=[2.7,1.5,2.7,1.4,1.4][j],ls=['-','-','-','--','--'][j])
            a.set_title(name,fontsize=11)
            a.set_xlim(1e-4,5)
            a.xaxis.set_major_locator(LogLocator(numticks=5))
            a.set_ylim(0,1.01)
            a.axhline(.68,ls=':',lw=.6,color='.5')
        axes[0,0].set_ylabel('Cumulative fraction')
        fig.subplots_adjust(wspace=.07,bottom=.23)
        fig.text(.51,.025,r'$|\Delta\mu|$ (mas yr$^{-1}$)',ha='center')
        fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.52,-.155),ncol=5,fontsize=9,frameon=False)
        save(fig,D,'02_motion')
    show=[(k,v) for k,v in labels.items() if k in ['HLC','GPS1+','QSO'] and len(s['results'][k+'_0']['mag'])>=4]
    if show:
        fig,axes=plt.subplots(3,len(show),figsize=(max(4,2.85*len(show)),5.5),sharex='col',squeeze=False)
        for j,(k,name) in enumerate(show):
            z=s['results'][k+'_0']['mag']
            x=[a['mid'] for a in z]
            for h,ax in enumerate(axes[:,j]):
                for c,(m,label) in enumerate(zip('ILRG',[r'J + $D_i$','Local J','G ref.','Full G']),1):
                    i=s['models'].index(m)
                    y=[a['pct'][1][i][h]-a['pct'][1][0][h] if h<2 else 100*(1-a['p68'][i]/a['p68'][0]) for a in z]
                    ax.plot(x,y,ls=['-','--',':','-.','-'][c],color=C[c],label=label,ms=3,marker=['o','s','v','x','+'][c],lw=1.25)
                ax.axhline(0,color='.6',ls='--',lw=.65,zorder=-1)
                if h==2:ax.set_xlabel(r'Observed $r$ (mag)')
                if j==0:ax.set_ylabel(([r'$\Delta$ median $\mu_{\alpha *}$',r'$\Delta$ median $\mu_\delta$'][h]+'\n'+r'(mas yr$^{-1}$)') if h<2 else r'$P_{68}$ gain (%)')
            axes[0,j].set_title(name,fontsize=11)
        fig.subplots_adjust(wspace=.24,hspace=.08)
        fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.51,-.065),ncol=5,fontsize=9,frameon=False)
        save(fig,D,'03_transfer')

if __name__=='__main__':
    D.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(STYLE):render(read(Path('results/summary/v215_science.json')))
