"""Three publication plates from score_v227 aggregate arrays. No catalogue access."""
from pathlib import Path
from deep_pm.paper_figures_v25 import STYLE,save,plt,np,LogNorm

PAL=('#24436b','#bb4c28','#008271','#784796')
UNIT=r'mas yr$^{-1}$'
PM=[r'$\mu_{\alpha *}$',r'$\mu_\delta$']
X=np.arange(21.25,23,.5)
MAG=r'Observed $r$ (mag)'
RUN=('single','multi')
RUNTEXT=('One SDSS run','Multiple runs')


def _line(a,x,y,i,label,dash=False):
    a.plot(x,y,marker='osD^'[i],color=PAL[i],lw=1,ms=4,mfc='white' if dash else PAL[i],
           ls='--' if dash else '-',label=label)


def _get(d,k,i=None):
    if k not in d:return np.nan
    return d[k] if i is None else d[k][i]


def _half(q,key='fresh'):
    return [q['summary'][f'{key}/h{h-.25}'].get('T',{}) for h in X]


def _axes(n,m,height,**kwargs):
    f,ax=plt.subplots(n,m,figsize=(7.2,height),layout='constrained',squeeze=False,**kwargs)
    for a in ax.flat:
        a.tick_params(top=True,right=True)
    return f,ax


def _legend(a):
    h,l=a.get_legend_handles_labels()
    if h:a.legend(frameon=False,fontsize=8,loc='best')


def _runs(q,h,d):
    f,ax=_axes(2,2,5.25)
    steps=q['curves']['steps']
    profiles=q['curves']['profiles']
    for j,m in enumerate(('21','22')):
        a=ax[0,j]
        total=q['summary']['fresh/'+m]['n']
        a.set(title=f'{m} ≤ r < {int(m)+1}   ·   {total:,} QSOs',xlim=(0,40),ylim=(.05,130),
              xlabel=r'$|\mu|$ ('+UNIT+')',ylabel='Exceedance (%)',yscale='log')
        a.axvline(20,c='.5',ls=':',lw=.8)
        for i,v in enumerate(RUN):
            s=profiles.get(m+'/'+v)
            if not s:continue
            for k in ('J','T'):
                y=np.asarray(s[k])*100./s['n']
                a.step(steps,np.where(y>0,y,np.nan),where='post',color=PAL[i],lw=1.1 if k=='T' else .85,
                      ls='-' if k=='T' else '--',label=k+' · '+RUNTEXT[i])
        if not a.lines[1:]:
            a.text(.5,.5,'Insufficient independent QSOs',transform=a.transAxes,ha='center')
        else:
            a.legend(loc='upper right',fontsize=7.3,frameon=False)
    for j,key in enumerate(('p68','over20')):
        a=ax[1,j]
        for i,k in enumerate(RUN):
            t=[q['summary'][f'fresh/h{x-.25}/{k}'].get('T',{}) for x in X]
            scale=100 if j else 1
            _line(a,X,[_get(v,key)*scale for v in t],i,RUNTEXT[i])
            a.plot([21.5,22.5],[h['fixed'][m][k]['T'][key]*scale for m in ('21','22')],
                   color=PAL[i],mfc='white',marker='os'[i],lw=.8,ls=':',ms=4,
                   label=('v2.26 · '+RUNTEXT[i]))
        a.set(xlabel=MAG,ylabel=(r'$P_{68}$ ('+UNIT+')' if not j else r'$|\mu|>20$ fraction (%)'),
              xlim=(21,23),ylim=(0,max(.01,a.get_ylim()[1]*1.40)))
        a.legend(fontsize=7.5,loc='upper left',frameon=False)
    save(f,d,'02_runs')


def _coverage(q,h,d):
    f,ax=_axes(2,2,5.2)
    u=_half(q)
    z=[h['half'][str(x-.25)] for x in X]
    for j in range(2):
        a=ax[0,j]
        for i,(key,label) in enumerate([('cov1',r'$1\sigma$'),('cov2',r'$2\sigma$')]):
            _line(a,X,[100*_get(v,key,j) for v in u],i,label+' · T')
            _line(a,X,[100*_get(v,key,j) for v in z],i,label+' · v2.26',True)
            a.axhline([68.26895,95.44997][i],c='.5',ls=':',lw=.8)
        a.set(xlabel=MAG,ylabel='Marginal coverage (%)',title=PM[j],xlim=(21,23),ylim=(0,103))
        a.legend(fontsize=8,loc='lower left',ncol=2,frameon=False)
        b=ax[1,j]
        m=str(21+j)
        y=100*(1-np.exp(-np.array(q['curves']['sigma'])**2/2))
        b.plot([0,100],[0,100],c='.4',ls=':',lw=.8,label='Nominal')
        for i,k in enumerate(RUN):
            row=q['curves']['profiles'].get(m+'/'+k)
            if not row:continue
            b.plot(y,100*np.array(row['inside'])/row['n'],color=PAL[i],lw=1.2,
                   label=f"{RUNTEXT[i]}  {row['n']:,}")
        b.set(xlim=(0,100),ylim=(0,103),xlabel='Nominal ellipse probability (%)',
              ylabel='Observed coverage (%)',title=f'{m} ≤ r < {int(m)+1}')
        b.legend(loc='lower right',frameon=False,fontsize=7.5)
    save(f,d,'03_coverage')


def _zero(q,h,d):
    f,ax=_axes(4,2,8.4,height_ratios=[1.8,1.,.8,1.75])
    a=q['curves']
    u=_half(q)
    v=_half(q,'point_B')
    z=[h['half'][str(x-.25)] for x in X]
    peak=max([2]+[np.max(t) for t in a['density']])
    img=None
    x=np.asarray(h['common_t'])
    rows=[np.asarray(q['maps'][k]['values']).reshape(-1,7) for k in ('21','22')]
    _,i0,i1=np.intersect1d(rows[0][:,0],rows[1][:,0],return_indices=True)
    y=np.c_[rows[0][i0,3:5],rows[1][i1,3:5]]
    assert len(y)==q['common']['cells']
    lim=max(1.,np.ceil(np.percentile(abs(np.vstack((x,y))),99.5)))
    for j in range(2):
        p,b,c,t=ax[:,j]
        if a['density']:
            img=p.pcolormesh(a['mag'],a['pm'],np.asarray(a['density'][j]).T,
                             cmap='Spectral_r',norm=LogNorm(vmin=1,vmax=peak),rasterized=True)
        p.errorbar(X,[_get(k,'median',j) for k in u],yerr=[_get(k,'nmad',j) for k in u],
                   fmt='^',ms=4,color='#dc2424',ecolor='black',elinewidth=.85,linewidth=0)
        p.set(ylabel=PM[j]+' ('+UNIT+')',ylim=(-25,25),title=f"Point QSOs   ·   {a['n']:,}")
        b.axhspan(-.30,.30,color='.92',zorder=-2)
        b.axhline(0,c='.4',ls=':',lw=.8,zorder=-1)
        for k,(s,lbl) in enumerate([(u,'T'),(v,'T · original B'),(z,'v2.26')]):
            _line(b,X,[_get(o,'median',j) for o in s],k,lbl,k==2)
            _line(c,X,[_get(o,'nmad',j) for o in s],k,lbl,k==2)
        for center in X:
            iv=q['interval'].get(f'fresh/h{center-.25}',{})
            if iv.get('permission'):
                lo,hi=np.asarray(iv['median_ci'])[:,j]
                b.vlines(center,lo,hi,colors=PAL[0],linewidth=.9)
        for aa in (p,b,c):aa.set_xlim((21,23))
        for aa in (p,b):aa.tick_params(labelbottom=False)
        b.set_ylabel('Median ('+UNIT+')')
        c.set(xlabel=MAG,ylabel='NMAD ('+UNIT+')',ylim=(0,max(7,c.get_ylim()[1]*1.2)))
        if j==0:c.legend(frameon=False,loc='lower left',ncol=3,fontsize=7)
        t.plot([-lim,lim],[-lim,lim],c='.5',ls=':',lw=.8)
        t.axhline(0,c='.8',lw=.6)
        t.axvline(0,c='.8',lw=.6)
        t.scatter(x[:,j],x[:,2+j],color='.68',s=5,alpha=.62,edgecolors='none',label=f'v2.26   {len(x)} cells')
        if len(y):
            t.scatter(y[:,j],y[:,2+j],color=PAL[j],s=13,alpha=.85,edgecolors='none',label=f'New   {len(y)} cells')
        t.set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel=PM[j]+'  21–22 ('+UNIT+')',
              ylabel=PM[j]+'  22–23 ('+UNIT+')')
        t.legend(frameon=False,loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2,fontsize=7.5)
    if img is not None:
        f.colorbar(img,ax=list(ax[0]),orientation='horizontal',location='top',
                   fraction=.085,aspect=45,pad=.03,shrink=.75,label='QSOs per bin')
    save(f,d,'04_zero')


def draw(score,history,outdir):
    outdir=Path(outdir)
    outdir.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({**STYLE,'legend.fontsize':8, 'axes.labelsize':9,'axes.titlesize':10}):
        _runs(score,history,outdir)
        _coverage(score,history,outdir)
        _zero(score,history,outdir)
