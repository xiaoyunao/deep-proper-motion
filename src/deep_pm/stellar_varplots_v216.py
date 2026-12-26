"""Render anonymous paired variance budgets and new-field coverage only."""
from pathlib import Path
import argparse
from matplotlib.ticker import MaxNLocator
from .paper_figures_v25 import np, plt, STYLE, read, save
from .io import digest, save_json

ROOT=Path('results/summary')
OUTPUT=Path('figures/v216')
COLOURS=['#3164a0','#68acbf','#efbd69','#aa443d']
MODES=(('J','base'),('L','base'),('J','alternate'),('L','alternate'))
MIN=30

def draw(dev,new,output=OUTPUT):
    # Pairs with known r. Do not pool development and transfer targets.
    chosen={}
    for name,label in [('test','Gaia DR3'),('QSO','QSOs'),('HLC','Stripe 82 HLC'),('GPS1+','GPS1+')]:
        bins=new['samples'].get(name,{}).get('bins',{})
        pts=[(r,bins['p'+str(r)]) for r in range(15,24) if
             bins.get('p'+str(r),{}).get('J',{}).get('n',0)>=MIN]
        if len(pts)>=2:chosen[label]=pts
    if not chosen:raise ValueError('No supported paired magnitude series')
    k=len(chosen)
    fig,axes=plt.subplots(2,k,figsize=(max(6.8,2*k),4.85),sharex='col',sharey='row',squeeze=False)
    fig.subplots_adjust(left=.087,right=.99,bottom=.213,top=.86,hspace=.06,wspace=.09)
    meta={}
    for i,(label,pts) in enumerate(chosen.items()):
        sky=axes[0,i]
        ax=axes[1,i]
        bins=[q for _,q in pts]
        x=np.array([min(23.25,r+.5) for r,_ in pts])
        raw=np.array([b['J']['terms_mean'] for b in bins])[:,:,[0,2]].sum(-1)
        # Coefficient-reference covariance enters the signed sum exactly once.
        var=np.column_stack([raw[:,0],raw[:,1],raw[:,2],raw[:,3:7].sum(1)])
        frac=100*var/var.sum(1,keepdims=True)
        for ix,(r,b) in enumerate(pts):
            sky.fill_between([r,min(23.5,r+1)],0,0,alpha=0)
            stack=0.
            for j,(colour,title) in enumerate(zip(COLOURS,['SDSS','NSC','50 mas floor','Frame + response'])):
                sky.fill_between([r,min(23.5,r+1)],stack,stack+frac[ix,j],color=colour,
                    lw=0,label=title if ix==0 else None)
                stack+=frac[ix,j]
        sky.set_ylim(0,100)
        sky.set_title(label,fontsize=10,pad=4)
        ax.axhline(68.27,color='.5',ls=':',lw=.95)
        for a,(mode,key) in enumerate(MODES):
            ys=np.array([b[mode][key]['coverage'][4] for b in bins])
            xp=x+(a-1.5)*.048
            color=['#222428','#aa3135'][a%2]
            bars=[]
            for b in bins:
                iv=[u['ci95'][4+(a//2)*6] for u in b[mode]['groups'].values() if 'ci95' in u]
                bars.append(max(iv,key=lambda t:t[1]-t[0]) if iv else [np.nan,np.nan])
            delta=np.abs(np.array(bars).T-ys)
            ax.errorbar(xp,100*ys,yerr=100*delta,fmt='-o' if a<2 else '--s',color=color,
                        markerfacecolor='w' if a>=2 else color,ms=3,lw=1,elinewidth=.6,capsize=1,
                        label=f'{mode}, '+('50 mas' if a<2 else 'repeat floor'))
        ax.set_ylim(0,102)
        ax.set_xlim(x.min()-.6,x.max()+.6)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True,nbins=4,prune='both'))
        for h in (ax,sky):h.tick_params(top=True,right=True,pad=2)
        meta[label]=[dict(r=[r,min(23.5,r+1)],n=b['J']['n'],
                    groups={k:j['groups'] for k,j in b['J']['groups'].items()}) for r,b in pts]
    axes[0,0].set_ylabel('J variance fraction (%)')
    axes[1,0].set_ylabel('Ellipse coverage (%)')
    fig.text(.54,.125,r'Observed $r$ (mag)',ha='center',va='center',fontsize=10)
    for a,y in [(axes[0,0],.97),(axes[1,0],.055)]:
        fig.legend(*a.get_legend_handles_labels(),ncol=4,loc='center',bbox_to_anchor=(.54,y),
                   frameon=False,fontsize=8,columnspacing=1.3)
    output.mkdir(exist_ok=True,parents=True)
    save(fig,output,'03_variance')
    return dict(version='v2.16',training=dev['training'],cohort='new, joint_multi_epoch, zone=3',
                threshold=MIN,ellipse=.6827,interval='widest available 95% block jackknife among origin, early, late',
                budget='trace of paired mean J components excluding external covariance',samples=meta)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--output',type=Path,default=OUTPUT)
    args=parser.parse_args()
    inputs=[args.root/('v216_variance_'+stage+'.json') for stage in ('dev','new')]
    with plt.rc_context(STYLE):
        manifest=draw(*map(read,inputs),args.output)
    manifest.update(input_sha=[digest(path) for path in inputs],code_sha=digest(Path(__file__)))
    save_json(args.output/'03_variance_manifest.json',manifest)

if __name__=='__main__':main()
