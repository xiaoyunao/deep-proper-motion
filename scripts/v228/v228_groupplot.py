"""Publication figures from aggregate v2.28 readout. No private catalogue required."""
import argparse
from pathlib import Path
import os
import json
from hashlib import sha256

os.environ.setdefault('SOURCE_DATE_EPOCH','1798675200')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

STYLE={'font.family':'serif','font.serif':['Times New Roman','STIXGeneral','DejaVu Serif'],
        'font.size':10,'axes.labelsize':10,'axes.titlesize':10.5,'legend.fontsize':8.5,
        'axes.linewidth':.8,'axes.grid':False,'xtick.direction':'in','ytick.direction':'in',
        'xtick.top':True,'ytick.right':True,'xtick.labelsize':9,'ytick.labelsize':9,
        'xtick.minor.visible':True,'pdf.fonttype':42,'mathtext.fontset':'stix'}
UNIT=r'(mas yr$^{-1}$)'
SYM=[r'\mu_{\alpha *}',r'\mu_\delta']
PALETTE=['#B54B19','#79559A','#135C8A','#555555']
LABELS=['Xiao, matched','J, matched','T, matched','Xiao, Table 2']
GLYPHS=['s','^','o','x']


def write(fig,dest,name):
    for ext in ('pdf','png'):
        fig.savefig(dest/(name+'.'+ext),dpi=340,facecolor='white')
    plt.close(fig)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def clusters(res,direct,dest,side=None):
    fig=plt.figure(figsize=(7.2,7.5))
    gs=fig.add_gridspec(2,2,left=.151,bottom=.079,right=.978,top=.908,
                        hspace=.355,wspace=.19,height_ratios=[2.2,1])
    names=list(res['table']['norm_by_cluster'])
    names=sorted(names,key=lambda name:res['clusters'][name]['profile']['center'][0])
    y=np.arange(len(names))
    top=[fig.add_subplot(gs[0,k]) for k in range(2)]
    valid={}
    extent=[]
    for i,name in enumerate(names):
        g=res['clusters'][name]
        p=g['profile']
        old=np.array(p['published'])-p['gaia']
        extent.extend(abs(old))
        for k,ax in enumerate(top):
            ax.plot(old[k],i,marker=GLYPHS[3],color=PALETTE[3],ls='none',ms=4,mew=.88)
        if not g['qualified']:
            continue
        m=g['common']['subtracted']
        valid[name]=[g['common'][key]['n'] for key in ['on','off']]
        d=np.asarray(m['bias'])
        se=np.sqrt(np.diag(np.array(m['T']['full'])+m['external_cov']))
        extent.extend(abs(d[2])+se)
        extent.extend(abs(d[:2]).ravel())
        for k,ax in enumerate(top):
            ax.plot(d[:,k],i+np.array([-.24,0,.24]),lw=.7,color='.65',zorder=1)
            for j in range(3):
                ax.errorbar(d[j,k],i+.24*(j-1),xerr=se[k] if j==2 else None,
                     fmt=GLYPHS[j],ms=4,elinewidth=.9,capsize=1.4,color=PALETTE[j],
                     markerfacecolor=PALETTE[j] if j==2 else 'white',mew=.9,zorder=4-j)
    extent=np.ceil(max(extent)*1.10)
    for k,ax in enumerate(top):
        ax.axvline(0,color='.33',lw=.75,ls='--',zorder=0)
        ax.set(ylim=(len(names)-.4,-.65),xlim=(-extent,extent),
               xlabel=r'$\Delta '+SYM[k]+'$ '+UNIT)
        ax.set_title(['(a)    East','(b)    North'][k],loc='left')
        ax.set_yticks(y,names if not k else [])
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.tick_params(axis='y',length=2.)
        for i,txt in enumerate(ax.get_yticklabels()):
            if names[i] not in valid:
                txt.set_color('.38')
    handles=[Line2D([],[],ls='none',marker=GLYPHS[i],ms=4.4,color=PALETTE[i],
                mfc=PALETTE[i] if i==2 else 'white',label=LABELS[i]) for i in [0,1,2,3]]
    fig.legend(handles=handles,frameon=False,ncol=4,loc='upper center',bbox_to_anchor=(.55,.992),
               columnspacing=1.8,handletextpad=.25)
    obs=direct['transported']['sets']['matched1']
    common=res.get('ngc',{}).get('matched')
    full=np.vstack([obs['bias'],obs['motion'][2]])
    if common:
        d=np.vstack([common['bias'],np.array(common['motion'])[2:]])
        err=np.array([r['se'] for r in common['T_prediction']])
    if side is not None:
        correction=side['paired']['full']
        adjusted=np.vstack([np.asarray(correction['bias'])[:,2],correction['motion'][2][2]])
        se_adjusted=np.array([obj['se'] for obj in correction['T_prediction']])
    n=np.arange(3)
    bot=[fig.add_subplot(gs[1,k]) for k in range(2)]
    for k,ax in enumerate(bot):
        ax.axhline(0,color='.35',lw=.75,ls='--')
        if common:
            for j in range(3):
                ax.errorbar(n+.15*(j-2.),d[:,j,k],yerr=err[:,k] if j==2 else None,
                            fmt=GLYPHS[j],ms=4.5,elinewidth=.9,capsize=2,color=PALETTE[j],
                            markerfacecolor=PALETTE[j] if j==2 else 'white',mew=.9,zorder=3)
        ax.errorbar(n+.15,full[:,k],yerr=np.array(obs['se'])[:,k],fmt='o',ms=4.5,
                    color=PALETTE[2],mfc='white',mew=.9,capsize=2,elinewidth=.9,label='T, all recovered CMD targets')
        if side is not None:
            ax.errorbar(n+.30,adjusted[:,k],yerr=se_adjusted[:,k],fmt='D',ms=4.,
                      color='#087965',mfc='white',mew=.9,capsize=2,elinewidth=.9,
                      label='T, matched with field subtraction')
        ax.set_xticks(n,['Bright','Faint','Faint − bright'])
        ax.set(xlim=(-.55,2.55))
        ax.set_title(['(c)    NGC 5466  ·  East','(d)    NGC 5466  ·  North'][k],loc='left')
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.margins(y=.20)
    bot[0].set_ylabel(r'$\Delta\mu$ '+UNIT)
    fig.legend(*bot[0].get_legend_handles_labels(),frameon=False,loc='lower center',bbox_to_anchor=(.55,.004),ncol=2)
    write(fig,dest,'06a_cluster_motion')
    return dict(order=names,qualified=valid,trial_count=len(valid),
         n_on=sum(x[0] for x in valid.values()),n_side=sum(x[1] for x in valid.values()),
         support='CMD odd ID, 19<=observed r<23, exposure >=50% in each annulus, >=30 on, >4 sigma net',
         independence='Cluster resampling. Network connections between clusters possible.',
         n_networks_in_ngc=len(direct['network_counts']),axis_limit=float(extent),historical='Xiao Table 2 minus table Gaia',
         estimand='Signed area-subtracted, unweighted CMD common IDs. T 1-sigma includes Table 2 Gaia diagonal above only.',
         ngc=dict(denominator=direct['denominator'],matched=direct['matched'],legacy_counts=direct['found'],
         common=[res.get('ngc',{}).get(key,{}).get('X') for key in ['on_bright','on_faint']],
         reference=direct['reference'],comparison='transported, eight-sector CMD weights, no background subtraction',
         errors='T conditional 1-sigma, shared 48 draws included, no external reference error'))


def stars(res,dest):
    # One shared reference sample. Exclude extrapolation beyond its surviving support.
    density=res['stellar_density']['HLC']
    if 'axes' not in density:
        return {'reason':'fewer than five common HLC stars'}
    maximum=max(np.max(a[f]) for a in density['axes'] for f in ['xy','resid'])
    minimum=density['floor']
    norm=LogNorm(vmin=minimum,vmax=max(maximum,minimum+1))
    fig=plt.figure(figsize=(7.2,5.48))
    gs=fig.add_gridspec(2,2,left=.102,right=.978,bottom=.225,top=.932,
                        hspace=.018,wspace=.125,height_ratios=[3,1.28])
    hist=[]
    for k,g in enumerate(density['axes']):
        x=density['pm_edges']
        y=density['residual_edges']
        top=fig.add_subplot(gs[0,k])
        bot=fig.add_subplot(gs[1,k],sharex=top)
        for ax,bins,field in [(top,x,'xy'),(bot,y,'resid')]:
            counts=np.array(g[field])
            plot=ax.pcolormesh(x,bins,np.ma.masked_less(counts.T,minimum),cmap='Spectral_r',
                              norm=norm,shading='flat',rasterized=True)
            ax.set(ylim=(bins[0],bins[-1]),xlim=(x[0],x[-1]))
            ax.set_xticks(np.arange(-40,41,20))
            if k:
                ax.tick_params(labelleft=False)
        top.tick_params(labelbottom=False)
        top.set_yticks(np.arange(-40,41,20))
        bot.set_yticks([-20,0,20])
        top.plot(x,x,color='k',lw=.8,ls='--')
        bot.axhline(0,color='k',lw=.8,ls='--')
        values=np.asarray(g['median_rows'])
        if values.size:
            bot.errorbar(values[:,0],values[:,2],yerr=values[:,3],fmt='^',ms=5.3,color='#D42F1F',
                     markeredgecolor='white',mew=.45,ecolor='black',elinewidth=.8,zorder=4)
        top.set_title(['(a)    East','(b)    North'][k],loc='left')
        bot.set_xlabel('$'+SYM[k]+'$  T '+UNIT)
        if k==0:
            top.set_ylabel(r'$\mu$  Stripe 82 HLC '+UNIT)
            bot.set_ylabel('T − HLC '+UNIT)
        hist.append({name:int(np.sum(g[name])) for name in ['xy','resid']})
    cb=fig.colorbar(plot,cax=fig.add_axes([.196,.087,.689,.025]),orientation='horizontal')
    ticks=sorted(set(int(t) for t in [5,10,20,50,100,200,500,1000,2000,5000] if minimum<=t<=maximum))
    if len(ticks)<2:
        ticks=sorted(set([minimum,int(maximum)]))
    cb.set_ticks(ticks,labels=list(map(str,ticks)))
    cb.set_label('N per bin')
    cb.ax.minorticks_off()
    write(fig,dest,'06b_hlc_motion')
    return dict(n=density['n'],origins=density['origins'],sample='v2.26 HLC history physically paired to T and Xiao DESI',
         counts_retained_in_image=hist,bin_widths=[3,3,2],xmin=x[0],xmax=x[-1],scale='Spectral_r logarithmic',
         minimum_occupancy=minimum,max_occupancy=int(maximum),
         marks='Median of T minus HLC by 10 mas/yr of T, black +/- NMAD, N >= 20, all common data incl tails.',
         limitations='HLC uncertainties and shared SDSS observations enter this comparison. No fit to binned data.')


def draw(groups,direct,path):
    res,ngc=read(groups),read(direct)
    if ngc['release']!=res['baseline_T'] or len(res['clusters'])!=15:
        raise ValueError('release or scope mismatch')
    path.mkdir(parents=True,exist_ok=True)
    meta=dict(code_sha=digest(Path(__file__)),units='mas/yr',version='v2.27 T, W0, repeat',groups_sha=digest(groups),direct_sha=digest(direct))
    sidefile=groups.with_name('ngc5466_side.json')
    side=read(sidefile) if sidefile.exists() else None
    if side:
        if side['anchor']!=ngc['release'] or side['mask']!=res['mask']:
            raise ValueError('incompatible side estimate')
        meta.update(side_sha=digest(sidefile),ngc_side=dict(alpha=side['alpha'],targets=side['paired']['target'],
                   background=side['paired']['side'],origins=side['paired']['origins'],
                   method='T using signed area weights only, same CMD common stars, no spatial balancing'))
    with plt.rc_context(STYLE):
        meta['cluster']=clusters(res,ngc,path,side)
        meta['HLC']=stars(res,path)
    (path/'06_groups.json').write_text(json.dumps(meta,sort_keys=True,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--groups',type=Path,required=True)
    ap.add_argument('--direct',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    draw(a.groups,a.direct,a.out)
