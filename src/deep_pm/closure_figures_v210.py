"""Render aggregate publication panels only, with a fixed angular convention."""
from pathlib import Path
import sys
import numpy as np
from matplotlib.colors import Normalize,LogNorm
from .paper_figures_v25 import plt,STYLE,save,hp,sky,AXES,UNIT
from .io import read_summary,digest,save_json

S=Path('results/summary')
OUT=Path('figures/v210_production')
def read(k):
    p=S/('v210_'+k+'.json')
    return read_summary(p if p.exists() else p.with_suffix('.json.gz'))

def stars(sets=None):
    for name,axes in (sets or read('stars')).items():
        fig=plt.figure(figsize=(7.25,4.3))
        gs=fig.add_gridspec(2,3,height_ratios=(1,.225),width_ratios=(1,1,.04),
               left=.09,right=.92,bottom=.13,top=.935,wspace=.152,hspace=.065)
        for j,(axname,tag) in enumerate(zip('en',AXES)):
            ax=fig.add_subplot(gs[0,j])
            rb=fig.add_subplot(gs[1,j],sharex=ax)
            t=axes[axname]
            for a,key in [(ax,'paired'),(rb,'residual')]:
                h=t[key]
                counts=np.array(h['density'])
                if key=='paired':assert h['n']-counts.sum()==t['outside120']
                im=a.pcolormesh(h['x_edges'],h['y_edges'],np.ma.masked_less(counts.T,1),
                      norm=LogNorm(1,800),cmap='Spectral_r',rasterized=True)
                x,y,e,_=np.asarray(h['trend'])[::4].T
                a.errorbar(x,y,yerr=e,color='#a3201a',fmt='^',markeredgecolor='white',
                           ecolor='black',markeredgewidth=.28,ms=3.4,lw=.55,elinewidth=.6)
                a.tick_params(top=True,right=True,labelleft=not j)
                a.set_xticks(np.arange(-120,121,40))
            ax.plot([-120,120],[-120,120],'k--',lw=.85)
            ax.set_title('$'+tag+'$',pad=4)
            ax.set_yticks(np.arange(-120,121,40))
            ax.tick_params(labelbottom=False)
            rb.axhline(0,color='k',lw=.8,ls='--')
            rb.set_ylim(-27,27)
            rb.set_yticks([-20,0,20])
            ax.set(xlim=(-120,120),ylim=(-120,120))
            ax.set_aspect('equal',adjustable='box')
            rb.set_box_aspect(.225)
            if not j:
                ax.set_ylabel(('S82 HLC' if name=='HLC' else name)+' '+UNIT)
                rb.set_ylabel(r'$\Delta\mu$')
        fig.supxlabel('This work '+UNIT,y=.02,fontsize=10)
        fig.colorbar(im,cax=fig.add_subplot(gs[:,2]),label='Stars per bin',extend='max')
        save(fig,OUT,'hlc' if name=='HLC' else 'gps1_plus')

def fig3(data=None):
    data=data or read_summary(S/'v28_held_residual_density.json')
    xe,ye=map(np.array,(data['magnitude_edges'],data['residual_edges']))
    fig,axes=plt.subplots(1,4,figsize=(7.2,2.03),sharey=True,sharex=True,layout='constrained')
    norm=LogNorm(1,max(np.max(x['hist']) for x in data['rows']))
    for ax,r in zip(axes,data['rows']):
        n=np.array(r['hist']).T
        assert n.sum()==r['plotted']
        im=ax.pcolormesh(xe,ye,np.ma.masked_equal(n,0),norm=norm,cmap='Spectral_r',rasterized=True)
        edges=xe[::(len(xe)-1)//len(r['trend'])]
        mid=(edges[:-1]+edges[1:])/2
        band=np.array([s['quantiles'] or [np.nan]*3 for s in r['trend']])
        ax.axhline(0,color='.3',lw=.5,ls='--')
        for a in [0,1,2]:ax.plot(mid,band[:,a],color='black',lw=1.2 if a==1 else .7,ls='-' if a==1 else ':')
        ax.set_title(r['kind'].replace('/',' '),fontsize=9,pad=3)
        ax.tick_params(top=True,right=True)
        ax.set_xticks([16,18,20,22,24])
        ax.set_yticks([-150,-75,0,75,150])
        ax.set_xlim(16,24)
    axes[0].set_ylabel(r'$\Delta x_{\rm zen}$ (mas)')
    fig.supxlabel('Observed single-visit band magnitude',fontsize=9)
    fig.colorbar(im,ax=axes.tolist(),label='Visits per bin',pad=.015,aspect=18)
    save(fig,OUT,'galaxy_magnitude')

def sky_maps(maps=None,galaxies=None,comparison=True):
    if maps is None:maps=read('qmaps')
    if galaxies is None:galaxies=read('gmaps')['cells']
    for tag,layer in [('joint',maps['joint']),('galaxies',galaxies)]:
        for zoom in (0,1):
            m=layer[zoom]
            z=np.asarray(m['rows'])
            good=z[:,7:9].max(1)<=2
            z=z[good]
            a,d=hp.pix2ang(m['nside'],z[:,0].astype(int),lonlat=True)
            if zoom:
                # Most supported cells, selected without reading signed medians.
                block=(a//20)*10+(90+d)//15
                centre=np.argmax(np.bincount(block.astype(int)))
                lo,bt=20*(centre//10),15*(centre%10)-90
                keep=block==centre
                a,d,z=a[keep],d[keep],z[keep]
            if zoom and not len(z):continue
            print(tag,zoom,len(z),z[:,1].sum(),(lo,bt) if zoom else '',flush=True)
            fig,axes=plt.subplots(2,2,figsize=(7.35,5 if not zoom else 5.8),layout='constrained',
                     subplot_kw={} if zoom else dict(projection='mollweide'))
            for i,(vmin,vmax) in enumerate([(-4,4),(0,16)]):
                for j,ax in enumerate(axes[i]):
                    data=z[:,3+2*i+j]
                    if not zoom:im=sky(ax,a,d,data,Normalize(vmin,vmax),'jet',size=1.6,paper_labels=True)
                    else:
                        im=ax.scatter(a,d,c=data,cmap='jet',vmin=vmin,vmax=vmax,s=11,lw=0,rasterized=True)
                        ax.set(xlim=(lo+20,lo),ylim=(bt,bt+15))
                        ax.tick_params(top=True,right=True)
                        if i:ax.set_xlabel('RA (deg)')
                        if not j:ax.set_ylabel('Dec (deg)')
                    ax.set_title(('Median' if not i else 'NMAD')+r'  $'+AXES[j]+'$',fontsize=10,pad=3)
                fig.colorbar(im,ax=axes[i].tolist(),orientation='horizontal',shrink=.6,aspect=40,
                           pad=.045,extend='max' if i else 'both',label=UNIT)
            save(fig,OUT,tag+('_zoom' if zoom else '_sky'))
    if not comparison:return
    fig,axes=plt.subplots(1,2,figsize=(7.4,2.75),subplot_kw={'projection':'mollweide'},layout='constrained')
    for ax,k,label,lim in zip(axes,['xiao','nsc'],['Xiao et al. (2025)','NSC DR2'],[50,80]):
        m=maps[k][0]
        z=np.asarray(m['rows'])
        z=z[(z[:,-1]>0)&(z[:,11:15].max(1)<=4)]
        a,d=hp.pix2ang(64,z[:,0].astype(int),lonlat=True)
        im=sky(ax,a,d,100*(1-z[:,-2]/z[:,-1]),Normalize(-lim,lim),'RdBu',size=1.6,paper_labels=True)
        ax.set_title(label,fontsize=10)
        fig.colorbar(im,ax=ax,orientation='horizontal',shrink=.8,aspect=32,pad=.06,extend='both',
                label=r'$P_{68}$ improvement (%)')
        print(k,len(z),z[:,1].sum(),flush=True)
    save(fig,OUT,'pair_improvement')


def native(rows=None,axis=1):
    from matplotlib.collections import LineCollection
    from matplotlib.ticker import MaxNLocator
    rows=rows or read('native')['local']
    for idx in range(len(rows)//3):
        section=rows[idx*3:idx*3+3]
        fig,axes=plt.subplots(3,3,figsize=(7.25,6.85),sharex=True,sharey=True,layout='constrained')
        for j,g in enumerate(section):
            a,d=g['ra'],g['dec']
            bins=np.asarray(g['bins'])
            border=np.asarray(g['boundary'])
            for i,(name,col) in enumerate([('Published',3),('C0',5),('Trial',7)]):
                ax=axes[i,j]
                if len(border):
                    edges=np.concatenate((border,border[:,:1]),axis=1)
                    ax.add_collection(LineCollection(edges,colors='.55',linewidths=.4,zorder=1))
                if len(bins):
                    im=ax.scatter(a+(bins[:,0]+.5)/16,d+(bins[:,1]+.5)/16,c=bins[:,col+axis-1],
                          s=14,lw=0,cmap='jet',vmin=-100,vmax=100,rasterized=True,zorder=2)
                ax.set(xlim=(a+1,a-1),ylim=(d-1,d+1))
                ax.set_box_aspect(1)
                ax.tick_params(top=True,right=True,labelsize=8)
                ax.xaxis.set_major_locator(MaxNLocator(4,prune='both'))
                if i==0:ax.set_title(g['kind']+'   MJD '+str(int(g['mjd_tt'])),fontsize=9,pad=4)
                if i==2:ax.set_xlabel('RA (deg)')
                if not j:ax.set_ylabel(name+'   Dec (deg)')
            print(g['kind'],a,d,g['mjd_tt'],g['n'],len(bins),len(border))
        fig.colorbar(im,ax=axes.flatten().tolist(),orientation='horizontal',pad=.018,shrink=.62,aspect=40,
                     label=['East','North'][axis]+' residual relative to other nights (mas)',extend='both')
        save(fig,OUT,'native_'+str(idx+1)+('' if axis else '_east'))

def evidence(panels=None,table=None,sel=None):
    panels=panels or read('panels')
    table=table or read('diagnostics')['partial']
    raw_colours=sel is not None
    sel=sel or ['APO/r','DECam/u','DECam/g','DECam/r']
    pairs=[('#99412c','C0'),('#145c93','Trial')]
    fig,axes=plt.subplots(2,4,figsize=(7.35,3.95),sharex=True,sharey=True,layout='constrained')
    for j,k in enumerate(sel):
        row=next(v for v in panels['curves'] if v['kind']==k and v['role']=='fresh')
        g=np.asarray(row['surface'])
        for i in range(2):
            ax=axes[i,j]
            a=np.full((34,24),np.nan)
            if len(g):a[g[:,1].astype(int),g[:,0].astype(int)]=g[:,2+i]
            im=ax.imshow(a,origin='lower',extent=(-1,2,15,23.5),cmap='jet',vmin=-60,vmax=60,aspect='auto',interpolation='nearest')
            ax.set_ylim(23.5,18)
            ax.set_yticks([19,20,21,22,23])
            if not j:ax.set_ylabel(pairs[i][1]+r'   $r$ (mag)')
            if not i:ax.set_title(k)
            if i:
                if raw_colours:ax.set_xlabel(r'$(r-i)-0.3$' if not j else r'$(g-i)-0.7$')
                else:ax.set_xlabel(r'$\widehat{(r-i)}-0.3$' if not j else r'$\widehat{(g-i)}-0.7$')
    fig.colorbar(im,ax=axes.ravel().tolist(),orientation='horizontal',shrink=.58,aspect=40,pad=.02,
                 label='Median zenith residual (mas)',extend='both')
    save(fig,OUT,'colour_magnitude')
    fig,axes=plt.subplots(2,4,figsize=(7.4,3.9),sharex=True,sharey=True,layout='constrained')
    for j,k in enumerate(sel):
        row=next(v for v in panels['curves'] if v['kind']==k and v['role']=='fresh')
        g=np.asarray(row['direction'])
        for i in range(2):
            ax=axes[i,j]
            ax.axhline(0,color='.55',lw=.6,ls='--')
            if len(g):
                for t,(col,name) in enumerate(pairs):
                    ax.plot(g[:,0],g[:,3+i+2*t],color=col,label=name,lw=1,marker=['o','^'][t],ms=3)
            ax.set(xlim=(-1.4,1.85),ylim=(-85,85))
            if not j:ax.set_ylabel(['Zenith','Transverse'][i]+' (mas)')
            if not i:ax.set_title(k)
    axes[0,0].legend(fontsize=8,frameon=False)
    fig.supxlabel(r'$(c-c_0)\tan z$ (mag)',fontsize=10)
    save(fig,OUT,'directions')
    fig,axes=plt.subplots(2,4,figsize=(7.4,3.9),sharex='row',sharey=True,layout='constrained')
    for j,k in enumerate(sel):
        row=next(v for v in table if v['kind']==k and v['role']=='fresh')
        for i in range(2):
            ax=axes[i,j]
            ax.axhline(0,color='.55',lw=.6,ls='--')
            bins=row['partial'][i]['bins']
            x=[u['mid'] for u in bins]
            for t,(col,name) in enumerate(pairs):
                ax.plot(x,[u['median'][2*t+1] for u in bins],color=col,label=name,lw=1,marker=['o','^'][t],ms=3)
            ax.fill_between(x,[u['interval'][0][3] for u in bins],[u['interval'][1][3] for u in bins],color=col,alpha=.16)
            ax.set(xlim=[(-1.5,1.5),(-3,3)][i],ylim=(-36,36))
            if not i:ax.set_title(k)
            if not j:ax.set_ylabel('North (mas)')
            ax.set_xlabel(['Partial colour','Partial '+r'$r$'][i]+' (mag)',fontsize=8)
    axes[0,0].legend(fontsize=8,frameon=False)
    save(fig,OUT,'partial_response')
    fig,axes=plt.subplots(1,2,figsize=(7.25,2.85),sharey=True,layout='constrained')
    for j,(ax,h) in enumerate(zip(axes,panels['delta'])):
        im=ax.pcolormesh(h['x_edges'],h['y_edges'],np.ma.masked_less(np.array(h['density']).T,1),
             cmap='Spectral_r',norm=LogNorm(1,150),rasterized=True)
        x,m,e,n=np.array(h['trend'])[::2].T
        ax.errorbar(x,m,e,color='#ae1e10',ecolor='k',lw=.6,fmt='^',ms=3)
        ax.axhline(0,color='.35',ls='--',lw=.6)
        ax.set(xlim=(-1,3),ylim=(-3,3),title=r'$\Delta '+AXES[j]+'$',xlabel=r'Observed $g-i$ (mag)')
    axes[0].set_ylabel('Trial − C0 '+UNIT)
    fig.colorbar(im,ax=axes.tolist(),label='QSOs per bin',extend='max')
    save(fig,OUT,'paired_change')


def paired_sky(h=None):
    h=h or read('panels')['paired'][0]
    z=np.array(h['rows'])
    z=z[z[:,11:15].max(axis=1)<=2]
    a,d=hp.pix2ang(64,z[:,0].astype(int),lonlat=True)
    print('paired',len(z),int(z[:,1].sum()))
    fig,axes=plt.subplots(4,2,figsize=(7.35,8.8),layout='constrained',subplot_kw={'projection':'mollweide'})
    for i in range(4):
        for j in range(2):
            t=['C0','Trial'][j]
            im=sky(axes[i,j],a,d,z[:,3+(i//2)*4+(i%2)+2*j],
                   Normalize(-4,4) if i<2 else Normalize(0,16),'jet',size=7,paper_labels=True)
            axes[i,j].set_title(t+'    '+('Median' if i<2 else 'NMAD')+'  $'+AXES[i%2]+'$',fontsize=9,pad=2)
        if i%2:
            fig.colorbar(im,ax=axes[i].tolist(),orientation='horizontal',shrink=.6,aspect=45,
                pad=.04,extend='both' if i==1 else 'max',label=UNIT)
    save(fig,OUT,'confirmation_sky')

if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update(STYLE)
    for key in sys.argv[1:]:
        globals()[key]()
