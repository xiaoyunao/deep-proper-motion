"""Post-decision partial residuals. No new model choice or fitted PM."""
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from .io import read_summary,digest,save_json
from .paper_figures_v25 import STYLE,plt,save

DATA=None

def partial(q,x,y,w,bin_id,index,run,step=1):
    # Compare visits only within their physical group. Project both response
    # and predictor off other group-centred columns, using equal source mass.
    others=np.delete(x,index,axis=1)
    normal=others.T@(w[:,None]*others)
    target=np.column_stack((x[:,index],y))
    residual=target-others@(np.linalg.pinv(normal)@(others.T@(w[:,None]*target)))
    a=residual[:,0]
    b=residual[:,1:]
    count=np.bincount(run)
    denom=np.sum(w*a*a)
    if denom<1.e-8:
        return None
    beta=(w*a)@b/denom
    score=(b-a[:,None]*beta)*(w*a/denom)[:,None]
    cluster=np.zeros((len(count),score.shape[1]))
    np.add.at(cluster,run,score)
    se=np.linalg.norm(cluster,axis=0)
    edges=np.arange(-2.5,2.51,.25) if index==0 else np.arange(-4,4.01,.4)
    edges=edges[::step]
    g=pd.DataFrame(b,columns=['east','north','trial_e','trial_n'])
    g['unit']=run
    g['obs']=q.physical_id.to_numpy()
    g['bin']=pd.cut(a,edges,right=False)
    records=[]
    for label,t in g.groupby('bin',observed=True):
        if len(t)<50 or t.unit.nunique()<8:
            continue
        values=t.groupby('unit')[['east','north','trial_e','trial_n']].median()
        med=values.median()
        # Independent run/night bootstrap at the level of run/night medians.
        rng=np.random.default_rng(2912)
        z=values.to_numpy()
        boot=np.stack([np.median(z[rng.integers(len(z),size=(20,len(z)))],axis=1) for _ in range(10)])
        records.append(dict(mid=float(label.mid),rows=len(t),sources=t.obs.nunique(),nights=len(z),
            median=med.to_numpy(),interval=np.percentile(boot,[16,84],axis=(0,1))))
    return dict(predictor=bin_id,slope=beta,se=se,bins=records)

def analyse(key,step=1):
    role,kind=key
    g=DATA.loc[(DATA.role==role)&(DATA.kind==kind)].copy()
    g['shape_point']=g['shape'].eq('point').astype(float)
    g['psf']=g.fwhm.where(g.fwhm.between(.3,5))
    g['psf']=g.psf.fillna(g.psf.median()).fillna(0.)
    g['season']=np.cos(2*np.pi*(g.observation_time-51544.5)/365.25)
    g['epoch']=(g.observation_time-57000)/365.25
    g['visit_mag']=g.magnitude.where(g.magnitude.between(12,30))
    g['excursion']=(g.visit_mag-g.groupby('physical_id').visit_mag.transform('median')).fillna(0.)
    predictors=['dc','dm','predictor','shape_point','psf','excursion','epoch','season']
    outcomes=['rawe','rawn','newe','newn']
    keys=predictors+outcomes
    g=g.loc[g.groupby('group').physical_id.transform('nunique')>=3].dropna(subset=keys+['night'])
    if len(g)<50:
        return None
    g[outcomes]=g[outcomes].clip(-600,600)
    values=g[keys]-g.groupby('group')[keys].transform('mean')
    x=values[predictors].to_numpy(float)
    y=values[outcomes].to_numpy(float)
    w=1/g.groupby('physical_id').physical_id.transform('size').to_numpy()
    run=pd.factorize(g.night)[0]
    rows=[partial(g,x,y,w,predictors[j],j,run,step) for j in [0,1]]
    return dict(role=role,kind=kind,visits=len(g),sources=g.physical_id.nunique(),groups=g.group.nunique(),
       nights=int(run.max()+1),rank=np.linalg.matrix_rank(x),partial=rows)


def plot(table,dest):
    labels={'held':'Galaxies','train':'Training QSO','final':'Held QSO','transfer':'DR3'}
    kinds=['APO/r','DECam/g','DECam/r','DECam/i']
    for idx,axis in enumerate(['colour','magnitude']):
        fig,axes=plt.subplots(4,4,figsize=(7.8,7.1),sharex=True,sharey=True,layout='constrained')
        for i,kind in enumerate(kinds):
            for j,role in enumerate(labels):
                ax=axes[i,j]
                ax.axhline(0,color='.45',lw=.5,ls='--')
                ax.set_ylim(-30,30)
                ax.set_xlim((-1.8,1.8) if idx==0 else (-3,3))
                if i==0: ax.set_title(labels[role],fontsize=9)
                if j==0: ax.set_ylabel(kind+' (mas)',fontsize=9)
                row=next((r for r in table if r['role']==role and r['kind']==kind),None)
                if not row or not row['partial'][idx]: continue
                bins=row['partial'][idx]['bins']
                for k,colour in enumerate(['#2869a5','#b83223']):
                    for tag,ls in enumerate(['--','-']):
                        col=2*tag+k
                        x=np.array([r['mid'] for r in bins])
                        y=np.array([r['median'][col] for r in bins])
                        label=('C0','Trial')[tag]+(' E',' N')[k]
                        if tag and len(x):
                            low,high=np.array([np.array(r['interval'])[:,col] for r in bins]).T
                            ax.fill_between(x,low,high,color=colour,alpha=.17,lw=0)
                        ax.plot(x,y,ls=ls,color=colour,marker=('o','^')[k] if tag else '',lw=.78,ms=2.8,label=label)
        fig.legend(*axes[0,1].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,1.04),ncol=4,fontsize=8,frameon=False)
        fig.supxlabel(('Residual observed colour' if idx==0 else 'Residual source r')+' (mag)',fontsize=10)
        save(fig,dest,'partial_'+axis)

def run(b):
    global DATA
    root=b/'v2.9'
    path=root/'private_positions.parquet'
    assert read_summary(root/'decision.json')['positions_sha']==digest(path)
    DATA=pd.read_parquet(path)
    kinds=['APO/r','DECam/g','DECam/r','DECam/i']
    with ProcessPoolExecutor(max_workers=8) as pool:
        table=[r for r in pool.map(analyse,[(role,k) for role in ['held','train','final','transfer'] for k in kinds]) if r]
    DATA=None
    transfer=read_summary(root/'transfer.json')
    regions=transfer['standardized']
    summary={}
    for k in ('raw','common_unweighted','standardized'):
        gap=np.array([np.array(z['sky'][k])-z['other'][k] for z in regions]).reshape(-1,2,2)
        summary[k]=np.sqrt(np.square(gap).sum(2).mean(0))
    folder=root/'figures'
    plt.rcParams.update(STYLE)
    plot(table,folder)
    save_json(root/'conditions.json',dict(decision=digest(root/'decision.json'),transfer=digest(root/'transfer.json'),
        regions=len(regions),rms_vs_complement=summary,response=table,
        columns=['C0 E','C0 N','Trial E','Trial N'],
        definition='Within physical group (≥3 sources). Equal total weight per object after centering; outcomes clipped at ±600 mas. '
        'Partial out the other observed colour/magnitude, colour × tan z, shape, seeing, magnitude excursion, epoch and cos annual phase. '
        'Rank recorded for collinear columns. Slope SE by run/night sandwich. Lines are medians of unit medians for ≥50 visits, ≥8 units. '
        'Shading: 16–84% of 200 cluster draws for trial. Display ±30 mas, colour ±1.8 mag, r ±3 mag. '
        'Spatial RMS uses available paired regions; comparison mixes are cell-specific and not independent.',
        files={p.name:digest(p) for p in folder.glob('partial_*') if p.suffix in ['.png','.pdf']}))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
