"""P0. Shifted / buffered same-member comparisons, development fields only."""
import os
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import numpy as np
import pandas as pd
from .stellar_network_v215 import (B,O,BASE,Original,basis,prod,kernels,connected,
                                  peel,clean,digest,read_summary,save_json)
from .coordinate_metric import sky_basis,unit_distance,fit_vector_motion
from .astrometry import years
from .standard_motion import icrs_motion

ARMS={'core':(.45,0.),'buffer':(.70,0.),'shift':(.45,.12)}
TAGS=['test','QSO','HLC','GPS1+']
SIG='724e4c4b4d0ba55727a8d1d94753212cde4417091aaee525da9049b784eb03dc'
OLD='77afbe18f89b38cc380482ec0628864f6ceb972c8bc62b6b341cb99ad654a6bc'


def angular(a,c,offset=0.):
    """Great-circle offset of window centre in local east, in degrees."""
    frame=sky_basis(*c)
    b=np.deg2rad(offset)
    center=frame[0]*np.cos(b)+frame[1]*np.sin(b)
    return unit_distance(sky_basis(a.ra_deg,a.dec_deg)[:,0],center)/3.6e6


def choose(p):
    """Choose weak/strong coverage from observational support only."""
    meta=pd.read_parquet(p,columns=['sid','origin','component','ra_deg','dec_deg','group','sample'],
                        filters=[('sample','in',['ref','test','QSO'])],use_threads=False)
    t=meta[meta['sample']=='ref']
    src=t.drop_duplicates('sid').copy()
    src['nv']=src.sid.map(t.sid.value_counts())
    pos=meta[meta['sample']!='ref'].drop_duplicates('sid')
    rows=[]
    for (n,k),g in src.groupby(['origin','component']):
        if len(g)<120:continue
        c=(float(g.ra_deg.median()),float(g.dec_deg.median()))
        count=src.loc[src.component.eq(k)]
        count=count.loc[angular(count,c)<.70]
        nv=int(count.nv.sum())
        nt=int((angular(pos[pos.origin.eq(n)],c)<.45).sum())
        if nv<2000 or nv>125000 or nt<40:continue
        use=t[t.sid.isin(count.sid)]
        groups=use.groupby('group').sid.nunique()
        kept=groups[groups>=5]
        if len(kept)<3 or len(kept)>300:continue
        rows.append(dict(n=n,k=int(k),center=c,nref=len(count),nv=nv,nt=nt,groups=len(kept),
                         support=float(np.percentile(kept,20)),r50=float(np.median(angular(g,c)))))
    rows.sort(key=lambda v:(v['support'],v['nv'],v['n']))
    if len(rows)<3:raise ValueError('insufficient preselected development fields')
    ranked=np.linspace(0,len(rows)-1,min(len(rows),4)).round().astype(int)
    chosen=[rows[j] for j in ranked]
    allowed=set()
    for i in chosen:
        keep=src.component.eq(i['k'])&(angular(src,i['center'])<.70)
        allowed.update(src.loc[keep,'origin'].unique())
    return chosen,sorted(allowed),len(rows)


def centered(x,links,is_nsc,baseline):
    """One median shift per physical component, matching the archived L gauge."""
    z=x.copy()
    for code in np.unique(links):
        use=links==code
        near=use&is_nsc
        if not near.any():near=use
        z[use]-=np.median(z[near]-baseline[near],axis=0)
    return z


def group_info(f,names):
    labels=connected(f,names).to_numpy()
    k=int(f.component.iat[0])
    assert f.component.nunique()==1
    ix=prod.CTX[1][k][1].get_indexer(names)
    assert (ix>=0).all()
    j=prod.CTX[1][k][2][ix]-prod.CTX[-1][k][2][ix]
    return labels,names.str.startswith('NSC:'),j


def objective(q):
    """Huber-like radial loss with unit-to-6/(4+q) derivative, q=Mahalanobis^2."""
    return np.where(q>2,2+6*np.log((4+q)/6),q)


class Record(Original):
    def __init__(self,context,nd=0,perturb=None):
        self.context=context
        self.nd=nd
        self.perturb=perturb
        self.steps=[]
        self.history=[]

    def __call__(self,f,corr,noise):
        super().__call__(f,corr,noise)
        if self.perturb is not None:corr[:,0]-=self.perturb

    def step(self,it,offsets,r,w0,weight):
        y=centered(offsets,*self.context)
        q=np.einsum('ni,nij,nj->n',r,w0,r)
        row=dict(update=it,loss_mean=objective(q).mean(),downweight=np.mean(weight<1.))
        if it:
            dx=abs(y-self.steps[-1]).max(axis=1)
            row.update(shift=np.percentile(dx,[50,95,100]),flagged=np.sum(dx>.1))
        self.steps.append(y)
        self.history.append(row)

    def finish(self,f,idx,w0,weight,blocks,apply,r):
        w=w0*weight[:,None,None]
        power=np.trace(w,axis1=1,axis2=2)
        self.eff=np.bincount(idx,weights=power)**2/np.bincount(idx,weights=power**2)
        if not self.nd:return
        # Compare the influence approximation to full IRLS for matched
        # reference-source perturbations only; hold calibration coefficients fixed.
        sums=kernels.sums
        sid,src=pd.factorize(f.sid)
        eta=kernels.phot_noise(np.asarray(src),'ref')[:,:self.nd]
        dy=r[:,:,None]*eta[sid,None,:]
        rhs=sums(idx,w@dy).reshape(-1,self.nd)
        for ii,s,U,inv,t,H,T,h in blocks:
            rhs-=T@sums(s,h.transpose(0,2,1)@dy[ii]).reshape(-1,self.nd)
        self.dy=dy
        self.linear=apply(rhs).reshape(-1,2,self.nd)


def quant(x):
    return np.percentile(x,[16,50,84]) if len(x) else None


def shifted(task):
    rank,key=task
    want=CHOSEN[rank]
    radius,offset=ARMS[key]
    subset=REF[REF.component.eq(want['k'])]
    heads=subset.drop_duplicates('sid')
    ids=heads.sid[angular(heads,want['center'],offset)<radius]
    orig=subset[subset.sid.isin(ids)]
    f=peel(orig).reset_index(drop=True)
    if not len(f):return None
    names=pd.Index(sorted(f.group.unique()))
    context=group_info(f,names)
    idx=names.get_indexer(f.group)
    def execute(effects,updates):
        kernels.solve(f,names,idx,'G',{},draws=False,extra=effects,fixed_updates=updates)
        assert len(effects.steps)==updates+1
    nd=3 if (rank in (0,len(CHOSEN)-1) and key=='core') else 0
    h=Record(context,nd)
    execute(h,15)
    linear=[]
    actual=[]
    for j in range(nd):
        rep=Record(context,0,h.dy[:,:,j])
        execute(rep,15)
        actual.append(rep.steps[-1]-h.steps[-1])
        linear.append(centered(h.steps[-1]+h.linear[:,:,j],*context)-h.steps[-1])
    counts=f.groupby('group').sid.nunique().reindex(names).to_numpy()
    b=f.drop_duplicates('sid')
    info=dict(sources=len(b),visits=len(f),groups=len(names),peel_exits=orig.group.nunique()-len(names),
              components=len(np.unique(context[0])),neff=quant(h.eff),weak=np.sum(h.eff<12),
              refs=quant(counts),history=h.history)
    if nd:
        info.update(perturbations=nd,group_radial_mas=dict(
            direct=quant(np.linalg.norm(actual,axis=2).ravel()),
            linear=quant(np.linalg.norm(linear,axis=2).ravel()),
            difference=quant(np.linalg.norm(np.subtract(actual,linear),axis=2).ravel())))
    print('edge',rank,key,len(f),len(names),flush=True)
    return dict(links=context[0],steps=np.asarray(h.steps),names=names,eff=h.eff,
                info=info,actual=np.asarray(actual),linear=np.asarray(linear))


def measure(f,k,graphs,full):
    """Replay the same uncut physical tracks. Shifts always have the sign of corrected positions."""
    f=f.sort_values(['sid','observation_time']).reset_index(drop=True)
    j=kernels.jac(f)
    cov=(j*(2500.+f[['sigma_east_mas','sigma_north_mas']].to_numpy(float)**2)[:,None,:])@j.transpose(0,2,1)
    time=years(f.observation_time.to_numpy(float))
    y=kernels.xy(f,'j')
    m=prod.CTX[1][k]
    ii=f.gi0.to_numpy(int)
    js=m[2][ii]-prod.CTX[-1][k][2][ii]
    base=y+js
    models=dict(J=y,L=base-full.reindex(f.group)[['Lx','Ly']].to_numpy())
    masks={}
    step={}
    for key,r in graphs.items():
        idx=r['names'].get_indexer(f.group)
        masks[key]=(idx,r['links'][idx],r['eff'][idx])
        step[key]=r['steps'][:,idx]
        for it in [6,15]:
            models[key+str(it)]=base-step[key][it]
    starts=f.drop_duplicates('sid').index
    rows=[]
    for left,right in zip(starts,np.r_[starts[1:],len(f)]):
        sl=slice(left,right)
        if right-left<2 or np.ptp(time[sl])<=0:continue
        row={'sid':f.sid.iat[left],'role':f['sample'].iat[left]}
        for key,s in models.items():
            if key not in ['J','L']:
                arm=key.rstrip('0123456789')
                idx,labels,eff=masks[arm]
                if (idx[sl]<0).any():
                    row[arm+'status']='absent'
                    continue
                if np.ptp(labels[sl])!=0:
                    row[arm+'status']='disconnected'
                    continue
                row[arm+'status']='complete'
                row[arm+'weak']=bool(eff[sl].min()<12)
            if not np.isfinite(s[sl]).all():continue
            fit=fit_vector_motion(s[sl],time[sl],cov[sl],2015.5)
            state=icrs_motion(*fit.coeff,m[0])
            row[key]=state['pm_icrs_masyr']
            if key=='J':
                H=np.einsum('ij,jna->ina',state['state_jacobian'][[1,3]],fit.influence)
                row['archive_error']=np.max(abs(row[key]-f[['je','jn']].iloc[left].to_numpy(float)))
            elif key.endswith('15'):
                update=-np.diff(step[arm][:,sl],axis=0)
                row[arm+'step']=np.linalg.norm(np.einsum('pni,dni->dp',H,update),axis=1)
                r=graphs[arm]
                if len(r['actual']):
                    h=np.einsum('ij,jna->ina',state['state_jacobian'][[1,3]],fit.influence)
                    for tag in ['actual','linear']:
                        row[arm+tag]=-np.einsum('pni,dni->dp',h,r[tag][:,idx[sl]])
        rows.append(row)
    return rows


def stats(d):
    if not len(d):return dict(n=0)
    d=np.asarray(d)
    return dict(n=len(d),median=np.median(d,axis=0),p=np.percentile(np.linalg.norm(d,axis=1),[68,95]),
                nmad=1.4826*np.median(abs(d-np.median(d,axis=0)),axis=0),
                above03=np.mean(abs(d)>.30,axis=0))


def contrast(rows,start,end):
    good=[r for r in rows if end in r and start in r]
    if not len(good):return dict(n=0)
    dx=np.stack([r[end]-r[start] for r in good])
    d=np.asarray([r['edge'] for r in good])
    out=stats(dx)
    out['profiles']=[]
    for lo,hi in zip(np.arange(9)*.05,(np.arange(9)+1)*.05):
        use=(d>=lo)&(d<hi)
        out['profiles'].append(dict(center=(hi+lo)/2,**stats(dx[use])))
    if len(dx)>2 and np.ptp(d)>.01:
        out['slope_per_deg']=np.linalg.lstsq(np.c_[d,np.ones(len(d))],dx,rcond=None)[0][0]
    out['rim']=stats(dx[d<.10])
    out['interior']=stats(dx[d>=.10])
    if (d<.10).any() and (d>=.10).any():
        out['rim_offset']=out['rim']['median']-out['interior']['median']
    weak=np.array([r.get('coreweak',True) for r in good])
    out['weak']=stats(dx[weak])
    out['strong']=stats(dx[~weak])
    return out


PAIRS=[('J','L'),('J','core6'),('L','core6'),('core6','core15'),('shift6','shift15'),
       ('buffer6','buffer15'),('core6','buffer6'),('core15','buffer15'),
       ('core6','shift6'),('core15','shift15')]


def results(rank):
    m=CHOSEN[rank]
    graphs={k:GRAPHS[rank,k] for k in ARMS if GRAPHS[rank,k] is not None}
    f=STAR[STAR.component.eq(m['k'])&STAR.origin.eq(m['n'])]
    src=f.drop_duplicates('sid').copy()
    src['edge']=.45-angular(src,m['center'])
    src=src[src.edge>=0]
    src=src.loc[pd.util.hash_pandas_object(src.sid,index=False).nsmallest(950).index]
    rows=measure(f[f.sid.isin(src.sid)],m['k'],graphs,FULL)
    depths=src.set_index('sid').edge
    for row in rows:row['edge']=depths.at[row['sid']]
    common=[r for r in rows if all(name+'6' in r for name in ARMS)]
    fields=dict(selection={k:v for k,v in m.items() if k not in ('k','n')},n=len(rows),common=len(common),
        archive16_50_84=quant([r['archive_error'] for r in rows]),
        archive_max=max((r['archive_error'] for r in rows),default=None),
        pairwise={a+'_'+b:contrast(rows,a,b) for a,b in PAIRS},arms={})
    for name,v in graphs.items():
        s=fields['arms'][name]=v['info']
        complete=[r for r in rows if r.get(name+'status')=='complete']
        s['status']={status:sum(r.get(name+'status')==status for r in rows)
                     for status in ['absent','disconnected','complete']}
        s['gained']=sum('core6' not in r for r in complete)
        s['lost']=sum('core6' in r and name+'6' not in r for r in rows)
        s['weak_targets']=sum(r[name+'weak'] for r in complete)
        if complete:
            d=np.stack([r[name+'step'] for r in complete])
            for it,tr in enumerate(s['history'][1:]):
                tr['pm68_95']=np.percentile(d[:,it],[68,95])
                tr['pm_above03']=np.sum(d[:,it]>.3)
            if len(v['actual']):
                x,y=(np.concatenate([r[name+u] for r in complete]) for u in ['actual','linear'])
                s['perturbed_target_pm']=dict(perturbed=stats(x),linear=stats(y),difference=stats(x-y))
    print('tracks',rank,len(rows),len(common),flush=True)
    return fields,common


def run():
    global CHOSEN,REF,STAR,FULL,GRAPHS
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    p=O/'expanded/private_join.parquet'
    q=O/'private_network.parquet'
    assert digest(p)==SIG and digest(q)==OLD
    kernels.ND=48
    prod.setup(B)
    CHOSEN,names,count=choose(p)
    print('eligible',count,'selected',CHOSEN,flush=True)
    cols=('sid sample origin component kind gi0 group observation_time a0 a1 a2 a3 '
          'cx cy ra_deg dec_deg sigma_east_mas sigma_north_mas prole').split()
    REF=pd.read_parquet(p,columns=cols+['physical_id','dxe','dxn'],
                        filters=[('sample','==','ref'),('origin','in',names)],use_threads=False)
    heads=REF.drop_duplicates('sid')
    allow=np.zeros(len(heads),bool)
    for m in CHOSEN:
        allow|=(heads.component.eq(m['k']).to_numpy()&(angular(heads,m['center'])<.70))
    REF=REF[REF.sid.isin(heads.sid[allow])].reset_index(drop=True)
    REF['prole']='galaxy'
    print('edges reference',len(REF),flush=True)
    checks=basis(REF)
    STAR=pd.read_parquet(p,columns=cols+['jx','jy','je','jn','mode','zone'],
                    filters=[('sample','in',TAGS),('origin','in',names)],use_threads=False)
    sd=STAR.kind.eq('APO/r')
    split=sd.groupby(STAR.sid).transform('nunique').eq(2)
    STAR=STAR[split&STAR.zone.eq(3)&STAR['mode'].str.startswith('joint',na=False)].reset_index(drop=True)
    FULL=pd.read_parquet(q,columns=['Lx','Ly'])
    jobs=[(i,key) for i in range(len(CHOSEN)) for key in ARMS]
    with ProcessPoolExecutor(len(jobs),mp_context=get_context('fork')) as pool:
        GRAPHS=dict(zip(jobs,pool.map(shifted,jobs)))
    with ProcessPoolExecutor(len(CHOSEN),mp_context=get_context('fork')) as pool:
        pairs=list(pool.map(results,range(len(CHOSEN))))
    rows=[r for w,common in pairs for r in common]
    assert len({r['sid'] for r in rows})==len(rows)
    out=dict(source=SIG,production=BASE,code=digest(Path(__file__)),cached=OLD,eligible=count,
        basis_checks=checks,fields=[a for a,b in pairs],geometry=ARMS,
        common={a+'_'+b:contrast(rows,a,b) for a,b in PAIRS})
    save_json(B/'v2.16/edges.json',clean(out))


def render(s,output):
    from .paper_figures_v25 import plt,STYLE,save
    output=Path(output)
    output.mkdir(parents=True,exist_ok=True)
    styles=[('core6_core15','15 − 6','#666666','o'),
            ('core15_buffer15','Buffer − core','#00669f','^'),
            ('core15_shift15','Shift − core','#b82738','s')]
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,2,figsize=(7.35,5.1),sharex=True)
        fig.subplots_adjust(hspace=.08,wspace=.29,bottom=.23)
        for j,ax in enumerate(axes.ravel()):
            for key,label,col,symbol in styles:
                z=s['common'][key]
                if not z.get('n'):continue
                u=[r for r in z['profiles'] if r['n']>=10]
                if not u:continue
                x=np.array([r['center'] for r in u])
                y=np.array([r['median'][j] if j<2 else r['p'][j-2] for r in u])
                ax.plot(x,y,marker=symbol,color=col,lw=1,ms=4,label=label)
            if j<2:ax.axhline(0,lw=.7,ls='--',color='black')
            else:ax.set_xlabel('Distance inside core boundary (deg)')
            label=[r'Median $\Delta\mu_{\alpha *}$',r'Median $\Delta\mu_\delta$',
                   r'$P_{68}(|\Delta\mu|)$',r'$P_{95}(|\Delta\mu|)$'][j]
            ax.set_ylabel(label+r' (mas yr$^{-1}$)')
            ax.set_xlim(0,.45)
            ax.minorticks_on()
            ax.tick_params(which='both',top=True,right=True)
        handles,labels=axes[0,0].get_legend_handles_labels()
        if not handles:
            plt.close(fig)
            return
        fig.legend(handles,labels,frameon=False,loc='lower center',ncol=3)
        save(fig,output,'01_edges')


if __name__=='__main__':
    if sys.argv[1:2]==['plot']:
        render(read_summary(Path(sys.argv[2])),Path(sys.argv[3]))
    else:run()
