"""Figure 5a/b from the NGC 5466 aggregate receipt. No source rows."""
from pathlib import Path
import argparse
import json

import numpy as np
from matplotlib import patheffects
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

from deep_pm.io import digest
from deep_pm.paper_figures_v25 import plt, STYLE, UNIT, AXES

ROOT = Path(__file__).resolve().parents[1]
CYAN, BRICK, PURPLE = '#097a76', '#a03828', '#68438b'
plt.rcParams.update(STYLE)
plt.rcParams.update({'xtick.top':True,'ytick.right':True,'legend.fontsize':8,
                     'xtick.labelsize':8,'ytick.labelsize':8,'savefig.pad_inches':.042})


def save(fig, path, stem):
    for kind in ['png','pdf']:
        meta = {'CreationDate':None,'ModDate':None} if kind=='pdf' else {}
        fig.savefig(path/f'{stem}.{kind}',bbox_inches='tight',dpi=300,metadata=meta)
    plt.close(fig)


def segments(cells, step):
    """Edges around actually occupied bins. Never interpolate to chip footprints."""
    edges = set()
    for x,y in cells:
        pix = tuple(np.rint(np.array([x,y])/step-.5).astype(int))
        a,b = pix
        poly = [(a,b),(a,b+1),(a+1,b+1),(a+1,b),(a,b)]
        for l,r in zip(poly,poly[1:]):
            side = tuple(sorted([l,r]))
            if side in edges:
                edges.remove(side)
            else:
                edges.add(side)
    return np.asarray(sorted(edges),dtype=float).reshape(-1,2,2)*step


def panel(ax, sheet, name, axis, cell):
    width,step = sheet['size'],sheet['step']
    wide = width>1
    if wide:
        ax.plot(*np.asarray(cell).T,'--',lw=.65,color=PURPLE,zorder=1)
    # Actual visits only. Higher group leverage gives heavier contour lines.
    for row in sheet['support']:
        if row['centres']:
            edge = CYAN if row['early'] else BRICK
            seg = segments(row['centres'],step*.5)
            ax.add_collection(LineCollection(seg,lw=.26+row['leverage']*1.3,colors=edge,
                                             alpha=.37 if row['early'] else .18,zorder=1))
    for r in [.075,.21,.40,np.sqrt(.4**2+.21**2-.075**2)]:
        ax.add_artist(plt.Circle((0,0),r,fill=False,lw=.35,ec='0.20',zorder=2))
    cohort = sheet['points'][name]
    t = np.asarray(cohort['table'])
    im = None
    if len(t):
        im = ax.scatter(t[:,0],t[:,1],c=t[:,axis+3],s=47 if wide else 43,
                        cmap='jet',norm=Normalize(-5,5),ec='white',lw=.25,zorder=3)
    elif cohort['n']:
        ax.text(.5,.85,r'$n_{\rm cell}<10$',size=7.5,ha='center',va='top',
                transform=ax.transAxes,path_effects=[patheffects.withStroke(linewidth=2,foreground='white')])
    ax.set(xlim=(width,-width),ylim=(-width,width),aspect='equal')
    ticks = [-1,0,1] if wide else [-.4,0,.4]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.tick_params(length=2.9,pad=2)
    return im


def sky(data,path):
    fig,axes = plt.subplots(5,4,figsize=(7.2,9.25))
    fig.subplots_adjust(wspace=.12,hspace=.13,left=.118,bottom=.135,right=.99,top=.96)
    s = data['spatial']
    roles = [('CMD','Cluster CMD'),('Gaia','Gaia DR3'),('confirmed','Confirmed QSOs'),
             ('other','Other QSOs'),('held','Held galaxies')]
    m = None
    for i,(key,label) in enumerate(roles):
        for j,a in enumerate(axes[i]):
            sky_key = 'wide' if j<2 else 'zoom'
            im = panel(a,s[sky_key],key,j%2,s['cell_edge'])
            if im is not None:
                m = im
            if i==0:
                a.set_title(('Field' if j<2 else 'Detail')+'   $\\Delta '+AXES[j%2]+'$',fontsize=9.5)
            if not j:
                a.set_ylabel(label,fontsize=9.4,labelpad=3)
            a.tick_params(labelbottom=i==4,labelleft=j%2==0)
    fig.text(.025,.54,'North (deg)',ha='center',va='center',rotation=90,size=10)
    fig.text(.55,.101,'East (deg)',ha='center',va='center',size=10)
    legend = [Line2D([],[],color=CYAN,lw=1,label='SDSS run / camcol'),
              Line2D([],[],color=BRICK,lw=1,label='NSC exposure'),
              Line2D([],[],color='0.15',lw=.65,label='CMD annuli'),
              Line2D([],[],color=PURPLE,ls='--',lw=.9,label='RING cell 3211')]
    fig.legend(handles=legend,ncol=4,loc='lower center',bbox_to_anchor=(.55,.063),frameon=False)
    cb = fig.colorbar(m,cax=fig.add_axes([.21,.047,.68,.012]),orientation='horizontal',extend='both')
    cb.ax.tick_params(top=False,direction='out',length=2,pad=1)
    cb.set_label('Median residual '+UNIT,labelpad=2)
    save(fig,path,'05a_cluster_sky')


def contrast(data,path):
    """J, low-order and local paired biases; Gaia projection and signed delete-group response."""
    rows = [(name,q) for name,q in data['groups'].items()
            if name.startswith(('S','N')) and name[1:].isdigit()]
    rows = sorted(rows,key=lambda r:int(r[0][1:]))
    ring=np.array([bool(q['bright']['hit']+q['faint']['hit']) for _,q in rows])
    rows=[r for r,use in zip(rows,ring) if use]
    short=sum(k.startswith('S') for k,_ in rows)
    x = np.arange(len(rows))
    fig,axes = plt.subplots(3,2,figsize=(7.2,7.1),gridspec_kw={'height_ratios':[1.07,1.,1.15]})
    fig.subplots_adjust(left=.105,right=.985,top=.92,bottom=.091,hspace=.32,wspace=.23)
    for col in range(2):
        for i,ax in enumerate(axes[:,col]):
            ax.axhline(0,lw=.65,ls='--',color='0.45')
            if i<2:
                ax.axvline(short-.5,color='0.65',lw=.6)
                ax.set_xlim(-.7,len(rows)-.3)
                ax.set_xticks(x,[k for k,_ in rows],fontsize=7.2,rotation=65)
                ax.tick_params(labelbottom=i==1)
        axes[0,col].set_title('$\\Delta '+AXES[col]+'$',fontsize=11,pad=4)
        for i,(key,label,marker,c) in enumerate([('bright','Bright','o',CYAN),('faint','Faint','^',BRICK)]):
            for region,txt in [('inner',r'$<0.5^\circ$'),('outer',r'$\geq0.5^\circ$')]:
                pred=data['prediction'][region]
                valid=np.asarray(pred['used'],bool)[ring]
                y=np.asarray(pred[key]['group_prediction'])[ring,col]
                axis=axes[0,col]
                axis.scatter(x[valid]+(i-.5)*.27,y[valid],s=15,marker=marker,ec=c,
                             fc=c if region=='inner' else 'white',lw=.86,label=label+' '+txt,zorder=3)
            for j,(_,z) in enumerate(rows):
                if 'fixed_refit' in z[key]:
                    v=z[key]['fixed_refit']
                    a=j+(i-.5)*.22
                    axes[1,col].plot([a,a],[v[col],v[col+2]],color=c,lw=.8)
                    axes[1,col].plot(a,v[col],'_',color=c,ms=6)
                    axes[1,col].plot(a,v[col+2],marker,color=c,mfc=c if i else 'white',ms=3.9)
        if not col:
            axes[0,col].legend(loc='upper right',ncol=2,frameon=False,fontsize=7.5,columnspacing=.75,handletextpad=.2)
            axes[0,col].set_ylabel('DR3 projection\n'+UNIT,labelpad=3)
            axes[1,col].set_ylabel('Delete group\n'+UNIT,labelpad=3)
            axes[2,col].set_ylabel('Offset '+UNIT)
        ax=axes[2,col]
        group=data['sets']['all']
        tags=[('matched1','bright'),('matched1','faint'),('matched1','diff'),
              ('off','bright'),('off','faint'),('off','diff')]
        ax.axvline(2.5,color='0.65',lw=.6)
        ax.axhspan(-.3,.3,color='0.92',zorder=0)
        for i,(model,label,c,m) in enumerate([('J','J','black','o'),('low','Low order',PURPLE,'s'),
                                             ('local','Local trial',BRICK,'^')]):
            for j,(name,key) in enumerate(tags):
                value=group[name][key][model]
                a=j+(i-1)*.215
                ax.vlines(a,*np.array(value['offset_ci'])[:,col],color=c,lw=.85)
                ax.plot(a,value['offset'][col],m,color=c,mfc=c if i!=1 else 'white',
                        ms=4,label=label if j==0 else None)
        ax.set_xticks(range(len(tags)),['B','F','F−B','B','F','F−B'])
        ax.set_xlim(-.55,5.55)
        ax.text(.25,-.19,'Cluster',ha='center',va='top',transform=ax.transAxes)
        ax.text(.75,-.19,'Off field',ha='center',va='top',transform=ax.transAxes)
    for k,row in enumerate(axes):
        if k==0:
            for a in row:
                bound=max(map(abs,a.get_ylim()))
                a.set_ylim(-bound,bound)
            continue
        lo=min(a.get_ylim()[0] for a in row)
        hi=max(a.get_ylim()[1] for a in row)
        lim=max(abs(lo),abs(hi)) if k<2 else None
        for a in row:
            a.set_ylim((-lim,lim) if k<2 else (lo,hi))
    fig.legend(*axes[2,0].get_legend_handles_labels(),ncol=3,loc='upper center',bbox_to_anchor=(.55,1.002),frameon=False)
    save(fig,path,'05b_cluster_response')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=ROOT/'results/summary/v224_cluster.json')
    p.add_argument('--output',type=Path,default=ROOT/'figures/v224')
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    d=json.loads(a.input.read_text())
    more=a.input.with_name('v224_cluster_controls.json')
    supplement=json.loads(more.read_text())
    assert supplement['base']==digest(a.input)
    d.update(supplement)
    sky(d,a.output)
    contrast(d,a.output)
    if a.output.resolve()==ROOT/'figures/v224':
        receipt={'source':digest(Path(__file__)),
                 'inputs':{p.name:digest(p) for p in [a.input,more]},
                 'style':digest(ROOT/'src/deep_pm/paper_figures_v25.py'),
                 'outputs':{p.name:digest(p) for p in sorted(a.output.glob('05?_cluster_*.*'))},
                 'units':'ICRS J2015.5 E,N in mas/yr; east includes cos(dec); east left on map',
                 'map':'Azimuthal equidistant field and detail, 0.5/0.125 deg bins, >=10 objects, saturation only at ±5. Occupied visit cells >=5, size half the PM bins.',
                 'contrast':'Only ring groups. Gaia position projection needs >=5 test stars, deletion requires >=5 affected surviving members. Signed offset errors are conditional 95%.'}
        (a.input.parent/'v224_cluster_figures.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('reproduced figure 5 from',digest(a.input),digest(more))


if __name__=='__main__':
    main()

