"""Version 2.27. Original equal-area cells and correlated proper-motion summaries."""
import os
from pathlib import Path
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
from deep_pm.paper_figures_v25 import STYLE, plt, np, sky, save, sky_lon

PAL=('#24436b','#bb4c28','#008271','#784796')
UNIT=r'(mas yr$^{-1}$)'


def _footprint(prod,out):
    p=prod['cells']
    covered=[int(k) for b in prod['batches'] for k in b['cells']]
    number=np.asarray([q['cell'] for q in p],int)
    assert len(covered)==len(set(covered)) and len(number)==len(set(number))
    assert set(covered)==set(number)
    n,area,single=np.asarray([[r['n'],r['area'],r['single']] for r in p],float).T
    assert np.all((single>=0)&(single<=n)) and np.all(area>=0)
    if 'n' in prod:
        assert int(n.sum())==prod['n']
    ra=(number%360)+.5
    dec=np.rad2deg(np.arcsin((number//360+.5)/60.-1))
    fraction=100*area/(180/np.pi/60)
    density=np.divide(n,1000*area,where=area>0,out=np.full(len(area),np.nan))
    early=np.divide(single*100,n,where=n>0,out=np.full(len(area),np.nan))
    # Show each occupied cell exactly once; the position of the cell is not refit.
    f=plt.figure(figsize=(7.2,6.9))
    x0,y0=ra.min()-1.,dec.min()-1.
    x1,y1=ra.max()+1.,dec.max()+1.
    ax=f.add_axes([.048,.627,.404,.21],projection='mollweide')
    sky(ax,ra,dec,np.ones(len(ra)),Normalize(0,1),'Blues',size=1.0,paper_labels=True,label_lat=-.65)
    # Keep the locator and Galactic-plane label clear of equatorial longitudes.
    from matplotlib.transforms import ScaledTranslation
    for tick in ax.get_xticklabels():
        tick.set_transform(tick.get_transform()+ScaledTranslation(0,-8/72,f.dpi_scale_trans))
    for label in list(ax.texts):
        if label.get_text()=='Galactic Plane':
            label.remove()
    for line in ax.lines:
        x,y=line.get_data()
        if len(y)<3:
            continue
        i=np.argmin(np.hypot(x+1.8,y-.75))
        if np.hypot(x[i]+1.8,y[i]-.75)<.6 and 0<i<len(y)-1:
            f.canvas.draw()
            left,right=ax.transData.transform([(x[i-1],y[i-1]),(x[i+1],y[i+1])])
            angle=(np.degrees(np.arctan2(*(right-left)[::-1]))+90)%180-90
            ax.annotate('Galactic Plane',(x[i],y[i]),xytext=(0,-8),textcoords='offset points',
                        color='#8347a0',rotation=angle,rotation_mode='anchor',ha='center',
                        va='center',fontsize=6.5)
            break
    ax.annotate('A',xy=(sky_lon(ra.mean()),np.deg2rad(dec.mean())),xytext=(13,16),fontsize=10,
                textcoords='offset points',arrowprops={'arrowstyle':'-','color':PAL[0],'lw':.8},
                color=PAL[0],zorder=8)
    ax.text(.5,1.17,'SDSS × NSC   ·   joint multi-epoch',fontsize=10,transform=ax.transAxes,ha='center')
    ax.text(.5,-.22,r'$%.1f^\circ \leq \alpha < %.1f^\circ$'%(ra.min()-.5,ra.max()+.5)+
            '\n'+r'$%.1f^\circ \leq \delta < %.1f^\circ$'%(
                np.rad2deg(np.arcsin((number//360).min()/60.-1)),
                np.rad2deg(np.arcsin(((number//360).max()+1)/60.-1))),
            ha='center',va='top',fontsize=9,transform=ax.transAxes)
    # A zero in the support map is a real zero; do not assign a density to a hole.
    dtop=max(5.,5*np.ceil(np.percentile(density[np.isfinite(density)],99)/5)) if np.isfinite(density).any() else 5.
    floor=min(95.,max(0,5*np.floor(np.percentile(fraction,2)/5)))
    maps=[(.585,.626,fraction,'Area supported (%)',floor,100,'viridis'),
          (.092,.146,density,r'A density ($10^3$ deg$^{-2}$)',0,dtop,'Spectral_r'),
          (.585,.146,early,'Single SDSS run (%)',0,100,'viridis')]
    for x,y,v,label,lo,hi,cmap in maps:
        a=f.add_axes([x,y,.355,.328])
        a.set(xlim=(x1,x0),ylim=(y0,y1),xlabel=r'RA (deg)',ylabel=r'Dec (deg)')
        for axis in (a.xaxis,a.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=5,integer=True))
        a.tick_params(top=True,right=True,labelsize=9)
        # Equal-scale, east to the left. Determine a common diameter in points from cell pitch.
        a.set_aspect(1/np.cos(np.deg2rad(dec.mean())),adjustable='box')
        good=np.isfinite(v)
        diam=min(12.,124./max(x1-x0,y1-y0))
        image=a.scatter(ra[good],dec[good],s=diam**2,c=v[good],cmap=cmap,
                        edgecolors='none',norm=Normalize(lo,hi))
        if not good.all():
            a.scatter(ra[~good],dec[~good],s=diam**2,facecolors='none',edgecolors='.5',lw=.6)
        extend=('both' if np.any(v>hi) else 'min') if np.any(v<lo) else ('max' if np.any(v>hi) else 'neither')
        c=f.colorbar(image,cax=f.add_axes([x+.033,y-.089,.289,.013]),orientation='horizontal',
                     extend=extend,label=label)
        c.ax.tick_params(labelsize=8,length=2)
        c.set_ticks(np.linspace(lo,hi,5 if hi-lo==100 else 6))
    save(f,out,'01_footprint')


def _groups(groups,out):
    cl=groups['history']['cluster']
    f,ax=plt.subplots(2,2,figsize=(7.2,5.55),layout='constrained')
    x=np.arange(3.)
    for a in ax.flat:
        a.tick_params(top=True,right=True,labelsize=9)
    for k,a in enumerate(ax[0]):
        a.axhline(0,color='0.4',ls=':',lw=.8)
        for i,key in enumerate(('matched1','background1')):
            s=cl[key]
            resid=np.vstack([s['bias'],s['motion'][2]])[:,k]
            e=np.asarray(s['se'])[:,k]
            a.errorbar(x+(i-.5)*.18,resid,yerr=e,fmt='os'[i],ms=4.5,capsize=3,elinewidth=1,
                       color=PAL[i],mfc='white' if i else PAL[i],
                       label=['Matched','Field-subtracted'][i])
        a.set(title='NGC 5466   ·   '+['East','North'][k],xlim=(-.5,2.5),ylim=(-1.85,1.85),
              ylabel=r'$\Delta\mu$ '+UNIT)
        a.set_xticks(x,['Bright − ref.','Faint − ref.','Faint − bright'])
    ax[0,0].legend(frameon=False,loc='upper left',fontsize=8)
    a=ax[1,0]
    a.set(title='Stellar fields   ·   conditional errors',ylabel=r'Standard error '+UNIT)
    entries=[(key,item,label) for key,title in [('ordinary','Local'),('cross','Seam')]
             for item,label in [('mean',title),('contrast',title+' Δ')]
             if item in groups['production'].get(key,{})]
    for k,axis in enumerate(['East','North']):
        for j,rule in enumerate(['naive_se','se']):
            u=np.array([groups['production'][t][entry][rule][k] for t,entry,name in entries])
            a.plot(np.arange(len(u))+.18*(k-.5),u,marker='os'[j],mfc=PAL[k] if j else 'white',ms=4.5,
                   color=PAL[k],ls='',label=axis+[' · naive',' · full'][j],zorder=3-j)
        for i,(key,item,_) in enumerate(entries):
            v=groups['production'][key][item]
            a.vlines(i+.18*(k-.5),v['naive_se'][k],v['se'][k],lw=.8,color=PAL[k])
    a.set_xticks(range(len(entries)),[r[-1] for r in entries])
    a.set_xlim(-.5,max(.5,len(entries)-.5))
    a.set_ylim(0,1.45*a.get_ylim()[1])
    a.legend(loc='upper left',fontsize=7.8,ncol=2,frameon=False,columnspacing=.8,handletextpad=.35)
    a=ax[1,1]
    a.set(title='QSO fields   ·   fixed membership',xlabel='QSOs per field',
          ylabel='Radial RMS '+UNIT,xlim=(3.8,21.2))
    support=[]
    for i,r in enumerate(['21','22']):
        t=groups['fields'].get(r,{})
        if not t.get('nfield'):
            continue
        support.append(t['nfield'])
        xx=[5,10,20]
        for k,label in [('rms','Mean'),('split','Split')]:
            a.plot(xx,[t[str(n)][k] for n in xx],lw=1,ms=4,color=PAL[i],marker='os'[i],
                   mfc=PAL[i] if k=='rms' else 'white',ls='-' if k=='rms' else '--',
                   label=f'{label} · {r}–{int(r)+1}')
    a.set_xticks([5,10,20])
    a.set_ylim(0,1.55*a.get_ylim()[1])
    if support:
        a.legend(loc='upper right',ncol=2,frameon=False,fontsize=7.8,columnspacing=.8,handletextpad=.4)
    else:
        a.text(.5,.5,'No test field with 20 QSOs',ha='center',va='center',transform=a.transAxes)
    save(f,out,'05_groups')


def draw(prod,groups,outdir):
    """The caller supplies the public summaries; reads no private tables."""
    os.environ.setdefault('SOURCE_DATE_EPOCH','1798502400')
    outdir=Path(outdir)
    outdir.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({**STYLE,'legend.fontsize':8,'axes.labelsize':9,'axes.titlesize':10}):
        _footprint(prod,outdir)
        _groups(groups,outdir)
