"""Paper panels for the NGC 5466 application from aggregate statistics only."""
import argparse
from pathlib import Path
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
from .paper_figures_v25 import plt,np,LogNorm,STYLE,save,read

INK=['#212121','#00669f','#b82738','#9c6300','#00a073']
UNIT=r'(mas yr$^{-1}$)'


def motion(ax,t,marker,color):
    # 68.27% joint Gaussian ellipse
    q,p=np.linalg.eigh(t['cov'])
    b,a=2*np.sqrt(-2*np.log(1-.6827)*np.maximum(0,q))
    angle=np.rad2deg(np.arctan2(p[1,1],p[0,1]))
    x,y=t['mean']
    ax.add_patch(Ellipse((x,y),a,b,angle=angle,edgecolor=color,lw=.9,facecolor='none'))
    ax.plot(x,y,marker,ms=5,color=color)


def cmd(s,output):
    o=s['optical']
    norm=LogNorm(1,max([2]+[np.max(o[name]['density']) for name in ('target','field')]))
    fig,axes=plt.subplots(2,2,figsize=(7.3,7.5),gridspec_kw=dict(hspace=.62,wspace=.29))
    for i,(k,name) in enumerate([('target','NGC 5466'),('field','Control field')]):
        ax=axes[0,i]
        density=np.asarray(o[k]['density']).T
        im=ax.pcolormesh(o['x'],o['y'],np.ma.masked_equal(density,0),
            norm=norm,cmap='Spectral_r',rasterized=True)
        for d in (-.105,.105):
            ridge=np.asarray(o['ridge'],float)+d
            ax.plot(np.repeat(ridge,2),np.repeat(o['bins'],2)[1:-1],color='black',lw=.9)
        ax.set(xlim=(-.2,1.4),ylim=(23,18),xlabel=r'$(g-r)_0$',ylabel=r'$r_0$')
        ax.text(.97,.96,name,transform=ax.transAxes,ha='right',va='top',
            bbox=dict(facecolor='white',alpha=.9,lw=0,pad=1))
        ax.axhline(21,lw=.65,ls='--',color='.25')
        ax.minorticks_on()
        ax.tick_params(which='both',right=True,top=True)
    c=fig.colorbar(im,ax=list(axes[0]),orientation='horizontal',fraction=.06,aspect=45,pad=.18)
    c.set_label('N per bin',labelpad=1)
    c.set_ticks([n for n in [1,2,5,10,20,50,100,200,500] if n<=norm.vmax])
    c.ax.xaxis.set_major_formatter(ScalarFormatter())
    c.ax.minorticks_off()
    methods=list(s['modes'])
    for j,kind in enumerate(['bright','faint']):
        ax=axes[1,j]
        pop=s['population'][kind]
        ax.plot(*s['external'],marker='*',ms=10,color='#b82738',zorder=5)
        for m,color in zip(methods,INK):
            for region,marker in [('inner','o'),('outer','^')]:
                if m in pop[region]:motion(ax,pop[region][m],marker,color)
        ax.set(title=[r'$18 \leq r_0 < 21$',r'$21 \leq r_0 < 23$'][j],
               xlabel=r'$\langle\mu_{\alpha *}\rangle$ '+UNIT,ylabel=r'$\langle\mu_\delta\rangle$ '+UNIT)
        ax.minorticks_on()
        ax.tick_params(which='both',right=True,top=True)
    # Align absolute axes across magnitude ranges. Keep the angular distance scale square.
    limits=np.array([[*a.get_xlim(),*a.get_ylim()] for a in axes[1]])
    x0,y0=limits.min(0)[::2]
    x1,y1=limits.max(0)[1::2]
    size=max(x1-x0,y1-y0)
    for a in axes[1]:
        a.set_xlim((x0+x1)/2+size*np.array([-.5,.5]))
        a.set_ylim((y0+y1)/2+size*np.array([-.5,.5]))
        a.set_aspect('equal')
    handles=[Line2D([],[],color=color,label=m) for m,color in zip(methods,INK)]
    handles.extend(Line2D([],[],color=color,label=lab,marker=sym,ls='none')
        for lab,sym,color in [('Inner','o','k'),('Outer','^','k'),('External mean','*','#b82738')])
    fig.legend(handles=handles,frameon=False,loc='lower center',ncol=len(handles),bbox_to_anchor=(.5,-.005))
    save(fig,output,'05_cluster')


def curves(s,output):
    rows=s['growth']
    if not rows:return
    fig,axes=plt.subplots(2,2,figsize=(7.3,5.7),sharey=True,sharex='col')
    fig.subplots_adjust(hspace=.14,wspace=.08,bottom=.22)
    styles=[(0,':',None,'Independent'),(1,'-.',None,'Shared'),
            (2,'-',None,'Total'),(3,'--','o','Split model'),(4,'-','^','Split observed')]
    for j,faint in enumerate([False,True]):
        for i,x in enumerate(['n','radius']):
            a=axes[j,i]
            subset=[z for z in rows if z['faint']==faint and
                    (z['radius']==.21 if x=='n' else z['n']==10)]
            coords=np.array([z[x] for z in subset])
            for m,color in zip(s['modes'],INK):
                if not len(subset):continue
                y=np.stack([z[m]['radial_rms'] for z in subset])
                for h,style,symbol,_ in styles:
                    a.plot(coords,y[:,h],color=color,ms=4,lw=.9,ls=style,marker=symbol,
                           mfc='white' if h==3 else color)
                interval=np.stack([z[m]['common_scatter'] for z in subset])
                a.fill_between(coords,interval[:,0],interval[:,1],color=color,lw=0,alpha=.10)
            if i==0:
                if subset:
                    f=subset[0][s['modes'][0]]['radial_rms'][2]
                    a.plot(coords,f*np.sqrt(coords[0]/coords),ls='--',lw=1,color='.55')
                a.set_xscale('log')
                a.set_ylabel('Radial RMS '+UNIT)
            a.set_yscale('log')
            a.tick_params(which='both',top=True,right=True)
            a.text(.95,.52 if i else .93,[r'$18 \leq r_0 < 21$',r'$21 \leq r_0 < 23$'][j],transform=a.transAxes,
                ha='right',va='top',bbox=dict(fc='white',alpha=.9,lw=0,pad=1))
    axes[1,0].set_xticks(sorted({z['n'] for z in rows}),labels=sorted({z['n'] for z in rows}))
    axes[1,0].set_xlabel(r'$N$ per half ($R_{\rm max}=0.21^\circ$)')
    axes[1,1].set_xticks([.11,.145,.18,.21])
    axes[1,1].set_xlabel(r'$R_{\rm max}$ (deg; $N=10$ per half)')
    handles=[Line2D([],[],color=color,label=m) for m,color in zip(s['modes'],INK)]
    handles.extend(Line2D([],[],color='k',ls=style,marker=symbol,label=name,lw=1,ms=4,
                   mfc='white' if h==3 else 'k') for h,style,symbol,name in styles)
    handles.append(Line2D([],[],ls='--',color='.55',label=r'$N^{-1/2}$'))
    fig.legend(handles=handles,frameon=False,loc='lower center',ncol=4)
    save(fig,output,'06_cluster_means')


def render(s,output):
    output=Path(output)
    output.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(STYLE):
        cmd(s,output)
        curves(s,output)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path,nargs='?',default='results/summary/v216_cluster.json')
    p.add_argument('output',type=Path,nargs='?',default='figures/v216')
    args=p.parse_args()
    render(read(args.input),args.output)
