"""Article figures 4 & 6. Read only de-identified, sealed Tables."""
import os
from pathlib import Path
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator
from deep_pm.paper_figures_v25 import STYLE,plt,save,sky,hp
from deep_pm.io import save_json,read_summary,digest

os.environ['SOURCE_DATE_EPOCH']='1798329600'
plt.rcParams.update(STYLE)
root=Path(__file__).resolve().parents[1]
D=root/'results/summary';F=root/'figures/v224'
files=[D/f'v224_{s}.json' for s in ['evaluate','fields','dependence']]
scores,fields,noise=map(read_summary,files)
unit=r' (mas yr$^{-1}$)'
C=['#1a2430','#b8582f','#116099','#14846c','#865c88']
M=['J','low','z'];names=['J','Linear','Local']
def decor(ax):
    ax.tick_params(which='both',right=True,top=True)
    ax.minorticks_on()
def draw(ax,x,y,a,b,c,label=None,s='o',lw=1.1):
    x,y,a,b=map(np.asarray,[x,y,a,b])
    ax.plot(x,y,marker=s,color=c,label=label,ms=3.2,lw=lw)
    ax.fill_between(x,a,b,color=c,lw=0,alpha=.135)
    decor(ax)
def trends():
    fig,ax=plt.subplots(2,2,figsize=(7.3,5.2),sharex=True,layout='constrained')
    trend=scores['trend']['r']
    x=np.array(sorted(map(float,trend)))
    for j,a in enumerate(ax.ravel()):
        a.axhline(0,ls=':',c='.40',lw=.8)
        if j<2:a.axhspan(-.3,.3,color='.94',lw=0)
        for i,k in enumerate(M):
            col=[0,1,6,7][j]
            def stat(r,q):
                val=trend[str(r)]['intervals'][k]
                return val[q][col]*(100 if col>5 else 1) if val['valid'] else np.nan
            if i==0 and j>1:continue
            draw(a,x+.25,*[[stat(r,q) for r in x] for q in ['point','lo','hi']],C[i],names[i],'os^'[i])
        a.set_ylabel([r'Median $\mu_{\alpha *}$'+unit,r'Median $\mu_\delta$'+unit,
                         r'Change in $P_{68}$ (%)',r'Change in $>20$ tail (pp)'][j])
        a.set_xticks([18,19,20,21,22,23]);a.set_xlim(18,23.5)
        if j>1:a.set_xlabel(r'Observed $r$ (mag)')
    ax[0,1].legend(loc='best',frameon=False,ncol=3,fontsize=8,handlelength=1.4,columnspacing=1.)
    save(fig,F,'04a_crossfit')
def maps():
    z=scores['coverage'];v=np.array(z['maps']['32'])
    ra,dec=hp.pix2ang(32,v[:,0].astype(int),lonlat=True)
    fig,ax=plt.subplots(1,2,figsize=(7.4,2.84),subplot_kw={'projection':'mollweide'},layout='constrained')
    for j,a in enumerate(ax):
        p=sky(a,ra,dec,v[:,j+2]/v[:,1],Normalize(0,1),'viridis',3.4,paper_labels=True)
        a.set_title(['Low-order support','Local support'][j],fontsize=10,pad=8)
    fig.colorbar(p,ax=ax,orientation='horizontal',aspect=42,shrink=.74,pad=.08,
                 label='Fraction of sampled high-quality candidates')
    save(fig,F,'04b_support')
def domains():
    fig,axes=plt.subplots(1,2,figsize=(7.4,3.4),sharex=True,layout='constrained')
    for a,key,title in zip(axes,['colour','cam'],['Observed $g-i$ (mag)','Camera tags']):
        data=scores['coverage'][key]
        keys=[k for k,v in data.items() if v[0]>=100]
        labels=['≤0','0–0.5','0.5–1','1–1.5','1.5–2','>2','Missing'] if key=='colour' else [
            k.replace('|nan','').replace('|',' + ') for k in keys]
        y=np.arange(len(keys))[::-1]
        for j,k in enumerate(keys):
            v=data[k]
            a.plot(100*np.array(v[4]),[y[j]]*2,c='.82',lw=1,zorder=1)
            for t in range(2):
                a.errorbar(100*v[4][t],y[j]+.085*(1-2*t),xerr=100*v[5][t],fmt=['o','^'][t],ms=4,
                    lw=1,color=C[t+1],label=names[t+1] if j==0 else None)
        a.set_yticks(y,labels,fontsize=8)
        a.set_title(title,fontsize=10)
        a.set_xlim(-3,103)
        a.set_xticks([0,25,50,75,100])
        a.grid(axis='x',lw=.4,c='.9')
        a.set_ylim(-1.5,len(keys)-.5)
        a.set_xlabel('Candidate support (%)')
    axes[0].legend(loc='lower center',ncol=2,fontsize=8,frameon=False)
    save(fig,F,'04d_domains')
def transfer():
    fig,ax=plt.subplots(1,3,figsize=(7.4,3.45),layout='constrained')
    panels=scores['samples']
    a=ax[0];a.axvline(0,c='.65',ls=':',lw=.7)
    for i,key in enumerate(['all21','all22','hq21','hq22']):
        v=panels[key]['spatial']
        for j,id in enumerate([9,10,11]):
            # 8 estimators; percentage gain in cell RMS wrt J
            x,l,h=[100*v[k][id] for k in ('point','lo','hi')]
            a.errorbar(x,3-i+.19*(1-j),xerr=[[x-l],[h-x]],fmt='os^'[j],ms=4,c=C[j+1],lw=1,
                       label=['Linear','Local','Shuffled'][j] if not i else None)
    a.set_yticks([3,2,1,0],['All 21–22','All 22–23','HQ 21–22','HQ 22–23'])
    a.set_xlabel('Spatial RMS gain (%)')
    a.set_ylim(-1.55,3.6);a.legend(ncol=1,fontsize=8,loc='lower left',frameon=False,handletextpad=.3,borderpad=.15,labelspacing=.2)
    decor(a)
    g=fields['gaia']
    tests=[g['total'],g['slices']['local']]+[fields[w][m]['same'] for w in ['HLC','GPS1+'] for m in ['21','22']]
    for axis,b in enumerate(ax[1:]):
        b.axvspan(-.30,.30,color='.93',zorder=-1)
        b.axvline(0,c='.65',ls=':',lw=.7)
        for j,k in enumerate(M):
            for i,t in enumerate(tests):
                v=t['intervals'][k]
                x,l,h=[v[key][axis] for key in ['point','lo','hi']]
                b.errorbar(x,5-i+.2*(1-j),xerr=[[x-l],[h-x]],fmt='os^'[j],ms=3.4,c=C[j],lw=1,
                           label=names[j] if not i else None)
        b.set_yticks(range(5,-1,-1),['Gaia','Gaia local','HLC 21–22','HLC 22–23','GPS1+ 21–22','GPS1+ 22–23'] if not axis else ['']*6,fontsize=8)
        b.set_ylim(-1.5,5.6)
        b.set_xlabel([r'$\Delta\mu_{\alpha *}$',r'$\Delta\mu_\delta$'][axis]+unit)
        if axis:b.legend(loc='lower right',ncol=3,frameon=False,fontsize=7.5,columnspacing=.5,handletextpad=.1,handlelength=1)
        decor(b)
    save(fig,F,'04c_transfer')
def averaging():
    fig,axs=plt.subplots(2,3,figsize=(7.35,5.1),layout='constrained',sharey=False)
    for j,(deg,limit) in enumerate(zip([.1,.21,.50,1,2],[10,20,40,40,40])):
        a=axs.flat[j]
        choices=[v for v in fields['historical'] if v['radius']==deg and v['sample']]
        if not choices:continue
        rec=next((v for v in choices if v['minimum']==limit),choices[-1])
        # Every point within a line uses exactly the same field centres.
        t=rec['sample'];x=np.array(sorted(map(int,t)))
        def band(name,key):return np.array([t[str(n)]['J'][name].get(key,[np.nan]*3)[2] for n in x])
        for i,name in enumerate(['rms','half']):
            draw(a,x,*[band(name,k) for k in ['point','lo','hi']],C[i],['Observed','Split'][i],'os'[i])
        a.plot(x,[np.linalg.norm(t[str(n)]['ind']) for n in x],'^--',lw=1,c=C[2],ms=3.8,label='Independent')
        a.plot(x,[np.sqrt(max(0,sum(t[str(n)]['J']['product']['point'][::3]))) for n in x],'d:',c=C[3],
               ms=4,label='Split cross-term')
        a.set_title(f'{deg:.2f}°   ({rec["n"]:,} fields)',fontsize=10,pad=4)
        a.set_xscale('log',base=2);a.set_xlim(4,46);a.set_xticks([5,10,20,40],[5,10,20,40])
        if not j%3:a.set_ylabel('Vector RMS'+unit)
        a.set_ylim(0,6.6)
    a=axs.flat[5]
    v=np.array([x[:2]+x[3:] for x in noise['noise'] if x[1]])
    for i,(name,c) in enumerate([('Shared controls',C[4]),('Diagonal only',C[1])]):
        a.plot(v[:,0],v[:,2+i],marker='os'[i],c=c,lw=1,ms=3.5,label=name)
    a.set_title('Control noise, 0.21°',fontsize=10,pad=4)
    a.set_xticks([5,10,20]);a.set_xlim(3,22);a.set_ylim(0,1.55);a.set_ylabel("Noise"+unit);decor(a)
    a.legend(fontsize=8,loc='upper right',frameon=False,handlelength=1.2)
    axs[0,0].legend(loc='lower right',fontsize=7.5,frameon=False,handlelength=1.3)
    fig.supxlabel('Number of quasars per field',fontsize=10)
    save(fig,F,'06a_field_error')
def byscale():
    fig,ax=plt.subplots(1,2,figsize=(7.2,3.2),layout='constrained')
    for j,a in enumerate(ax):
        for i,quantity in enumerate(['rms','half']):
            for t,k in enumerate(['J','z']):
                r=[v for v in fields['test' if j==0 else 'recommended'] if v['minimum']==10 and v['sample']]
                x=[v['radius'] for v in r]
                def series(s):return [v['sample']['10'][k][quantity].get(s,[np.nan]*3)[2] for v in r]
                draw(a,x,series('point'),series('lo'),series('hi'),C[i*2+t],['J','Local'][t]+[' RMS',' split'][i],'os^d'[i*2+t])
        a.set_xscale('log');a.set_xticks([.1,.21,.5,1,2],['0.10','0.21','0.50','1','2'])
        a.set_xlabel('Aperture radius (deg)');a.set_title(['All held-out QSOs','High-quality subset'][j],fontsize=10)
        if not j:a.set_ylabel('Vector RMS'+unit)
        if j:a.legend(frameon=False,loc='best',fontsize=8)
    save(fig,F,'06b_radius')
if __name__=='__main__':
    for fn in [trends,maps,transfer,domains,averaging,byscale]:fn()
    save_json(D/'v224_validation_figures.json',dict(source=digest(Path(__file__)),inputs={p.name:digest(p) for p in files},
      outputs={p.name:digest(p) for p in sorted(F.glob('0[46]*'))}))
