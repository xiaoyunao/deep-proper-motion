"""Compare signed A and its frozen spectroscopic panel. Read-only inputs.

Only writes an aggregate JSON file with exclusive create. Keep this output private
until disclosure checks. Coordinates are the parent positions for blocking.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import time
import resource

if __name__ == '__main__':
    for variable in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[variable] = '1'

import numpy as np
import pandas as pd

RELEASE = '2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
QUALITY = '7f3e6be6c2b11354a42e03eb7a995ffd1f09764e28c8238a3d50341d239f244f'
KEY = 'physical_id'
XY = dict(X=['xiao_pm_e','xiao_pm_n'], J=['pm_e','pm_n'], T=['E','N'])
COLS = [KEY,'ra_deg','dec_deg','r','passes','runs','status','pointlike','role',
        'clean_spec','fresh','fresh_point','spec',*XY['J'],*XY['T']]
BINS = [('all',None,None),('21_23',21.,23.),('lt20',-np.inf,20.),('20',20.,21.),
        ('21',21.,22.),('22',22.,23.),('23',23.,23.5),('ge23.5',23.5,np.inf)]
CHECK = {'21':(840852,422302,6.939,7.718),'22':(505907,55735,10.641,12.487),
         '23':(44213,170,14.312,15.948)}
PAIRS = (('T','X'),('J','X'),('T','J'))

def require(cond, message):
    if not cond:
        raise ValueError(message)

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(8<<20),b''):
            h.update(chunk)
    return h.hexdigest()

def stamp(path):
    s=path.stat()
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns

def align(q, old, full):
    for a in (q,old):
        require(a[KEY].is_unique and a[KEY].notna().all(), 'duplicate or missing physical ID')
    require(q.spec.eq(True).fillna(False).all(),'QSO identity mask')
    if full:
        require(len(q)==len(old)==2325668,'spectroscopic parent count')
    ix=pd.Index(old[KEY]).get_indexer(q[KEY])
    require((ix>=0).all(),'unmatched spectroscopic identity')
    q=q.reset_index(drop=True)
    for col in ['pm_e','pm_n','r','passes']:
        aa=q[col].to_numpy(dtype=float,na_value=np.nan)
        bb=old[col].to_numpy(dtype=float,na_value=np.nan)[ix]
        require(np.allclose(aa,bb,rtol=0,atol=1.e-6,equal_nan=True),'frozen J mismatch in '+col)
    for col in ('ra_deg','dec_deg'):
        if col in q and col in old:
            require(np.allclose(q[col].to_numpy(float),old[col].to_numpy(float)[ix],rtol=0,atol=1e-6),
                    'J disagreement '+col)
    if 'nfit' in old and 'nfit' in q:
        q['J_nfit']=old.nfit.to_numpy()[ix]
    for col in ('night','secz','spec_r','nsc_pm_e','nsc_pm_n','ve','vn','cen'):
        if col in old:
            q['J'+col if col in ('ve','vn','cen') else col]=old[col].to_numpy()[ix]
    for col in XY['X']:
        q[col]=old[col].to_numpy(dtype=float,na_value=np.nan)[ix]
    for col in XY['T']+XY['J']+['ra_deg','dec_deg']:
        require(np.isfinite(q[col].to_numpy(dtype=float)).all(),'nonfinite '+col)
    q['matched']=np.isfinite(q[XY['X']].to_numpy(dtype=float)).all(axis=1)
    if full:
        require([int(q[k].sum()) for k in ('clean_spec','fresh','fresh_point')]==
                [2122404,242061,195889],'role accounting')
    return q

def describe(z):
    r=np.hypot(*z.T)
    med=np.median(z,axis=0)
    c=np.hypot(*(z-med).T)
    return dict(median=med.tolist(),mean=np.mean(z,axis=0).tolist(),
        nmad=(1.4826*np.median(np.abs(z-med),axis=0)).tolist(),
        std_pop=np.std(z,axis=0).tolist(),rms_about_median=np.sqrt(np.mean((z-med)**2,axis=0)).tolist(),
        p68=float(np.quantile(r,.68)),p95=float(np.quantile(r,.95)),
        centered68=float(np.quantile(c,.68)),n20=int((r>20).sum()),frac20=float(np.mean(r>20)))

def draw_rank(x,block,bag,p):
    """Linear empirical quantiles under block multiplicity, no expansion of N by draws."""
    order=np.argsort(x,kind='stable')
    vals,idx=x[order],block[order]
    width=max(64,min(2048,1<<int(np.log2(max(1,len(x)))/2)))
    k=bag.shape[1]
    code=np.arange(len(x))//width*k+idx
    segments=np.bincount(code,minlength=((len(x)+width-1)//width)*k).reshape(-1,k)
    sums=(bag.astype(float)@segments.T.astype(float)).cumsum(1)
    out=np.full(len(bag),np.nan)
    for t,row in enumerate(sums):
        if not row[-1]:
            continue
        rank=(row[-1]-1)*p
        def pick(r):
            j=int(np.searchsorted(row,r,side='right'))
            off=r-(row[j-1] if j else 0)
            before=width*j
            counts=bag[t,idx[before:before+width]].cumsum()
            return vals[before+np.searchsorted(counts,off,side='right')]
        left=pick(np.floor(rank))
        out[t]=left+(rank-np.floor(rank))*(pick(np.ceil(rank))-left)
    return out

# All rank point estimates use the NumPy linear convention. Only finite
# historical ground PM pairs are eligible as X, and similarly for NSC.
NSC = ['nsc_pm_e','nsc_pm_n']
EXTRA = ('origin partition run cam nfit neff nights baseline obs_gi sd6 star '
         'competition reference_used holdout_reference held trained confirmed '
         'seen25 seen26 reserve ve vn en b_J_deg').split()
J_FIELDS = ('pm_e pm_n r passes ra_deg dec_deg nfit ve vn cen night secz spec_r').split()
BITS = {1:'r',2:'sd6',4:'star',8:'isolated',16:'not_training',32:'span10',64:'sigma10'}
MORE = [('lt21',-np.inf,21.),('missing',None,None)] + [
    ('half'+str(i/2),i/2,(i+1)/2) for i in range(40,46)]

def clean(obj):
    if isinstance(obj,dict):
        return {str(k):clean(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple,np.ndarray)):
        return [clean(x) for x in obj]
    if isinstance(obj,(np.integer,np.bool_)):
        return obj.item()
    if isinstance(obj,(float,np.floating)):
        return float(obj) if np.isfinite(obj) else None
    return obj

def trace(*args):
    print(time.strftime('%H:%M:%S'),'peak RSS (native units)',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
          *args,flush=True)

def quant(x,weights):
    order=np.argsort(x)
    return x[order[np.searchsorted(np.cumsum(weights[order]),np.sum(weights)/2)]]

def support(cnt):
    ct=np.asarray(cnt,dtype=float)
    ct=ct[ct>0]
    if not len(ct):
        return dict(blocks=0,effective=0,max_share=None)
    return dict(blocks=len(ct),effective=ct.sum()**2/(ct@ct),max_share=ct.max()/ct.sum())

def coverage(z,a,b,c):
    d=a*b-c*c
    ok=np.isfinite(d)&(a>0)&(b>0)&(d>0)
    e,n=z[ok].T
    a,b,c,d=(x[ok] for x in (a,b,c,d))
    if len(d)<10:
        return dict(n=len(d))
    r2=(b*e*e+a*n*n-2*c*e*n)/d
    sd=np.sqrt(np.column_stack([a,b]))
    zz=z[ok]/sd
    return dict(n=len(d),sigma=np.median(sd,axis=0),
                axis68=(abs(zz)<=1).mean(0),axis2=(abs(zz)<=2).mean(0),
                axis5tail=(abs(zz)>5).mean(0),
                ellipse68=(r2<=-2*np.log(.32)).mean(),ellipse95=(r2<=-2*np.log(.05)).mean())

def delete_rank(x,code,cnt,p):
    """Exact quantiles after deleting each group once, in parallel over groups.

    In sorted sequence the j-th removed position r[j] has r[j]-j kept
    predecessors. The resulting ordered gaps invert the retained rank map.
    """
    n=len(x)
    order=np.argsort(x)
    g=code[order]
    start=np.cumsum(cnt)-cnt
    bygroup=np.argsort(g,kind='stable')
    labels=g[bygroup]
    stride=n+1
    gaps=labels*stride+bygroup-np.arange(n)+start[labels]
    good=(n-cnt)>=10
    target=(n-cnt[good]-1)*p
    def pick(r):
        skip=np.searchsorted(gaps,np.flatnonzero(good)*stride+r,side='right')-start[good]
        return x[order[r+skip]]
    low,high=pick(np.floor(target).astype(int)),pick(np.ceil(target).astype(int))
    return low+(high-low)*(target-np.floor(target))

def leave(panel,idx,keys,methods):
    """A missing first-group key remains a separate group. No row silently lost."""
    n=len(idx)
    if n<11:
        return dict(n=n)
    results={}
    for key in keys:
        code,levels=pd.factorize(panel.cols[key][idx],sort=False)
        missing=(code<0)|(panel.cols[key][idx]<0)
        code[code<0]=len(levels)
        code=code.astype(np.int64,copy=False)
        cnt=np.bincount(code)
        m=n-cnt
        ok=m>=10
        out=results[key]=dict(n=n,missing=missing.sum(),deletions=ok.sum(),**support(cnt))
        if ok.sum()<2:
            continue
        values={}
        def bounds(x):
            return np.stack([np.min(x,axis=0),np.max(x,axis=0)])
        for name in methods:
            z=panel.xy[name][idx]
            r=np.hypot(*z.T)
            tail=r>20
            t=(tail.sum()-np.bincount(code,weights=tail)[ok])/m[ok]
            v=values[name]=np.column_stack([delete_rank(y,code,cnt,p)
                    for y,p in ((z[:,0],.5),(z[:,1],.5),(r,.68))]+[t])
            out[name+'_medianE_medianN_P68_rate20']=bounds(v)
        if 'X' in values and (values['X'][:,2]>0).all():
            out['gain_pct']=bounds(100*(1-values['T'][:,2]/values['X'][:,2]))
            out['tail_delta_pp']=bounds(100*(values['T'][:,3]-values['X'][:,3]))
    return results

def spatial(panel,idx,methods,grids=(16,32,64)):
    """Same cells for every method. Unoccupied or n<10 cells do not vote."""
    out={}
    for scale in grids:
        cell=panel.cols['sky'+str(scale)][idx]
        names=[name+'_'+axis for name in methods for axis in 'EN']
        d=pd.DataFrame(np.column_stack([panel.xy[k][idx] for k in methods]),columns=names)
        work=d.groupby(cell)
        sizes=work.size()
        tab=work.median().loc[sizes>=10]
        n=sizes.loc[tab.index].to_numpy()
        result=out[str(scale)]=dict(occupied=len(sizes),cells=len(n),n=n.sum(),under10=len(idx)-n.sum())
        if not len(n):
            continue
        if scale==32:
            result['columns']=['ring32','n',*names]
            result['values']=np.column_stack([tab.index,n,tab.to_numpy()])
        for name in methods:
            v=tab[[name+'_E',name+'_N']].to_numpy()
            r2=np.sum(v**2,axis=1)
            result[name]=dict(equal_rms=np.sqrt(np.mean(r2)),source_rms=np.sqrt(np.average(r2,weights=n)),
                              equal_bias=v.mean(axis=0),source_bias=np.average(v,weights=n,axis=0))
        for name in methods:
            if name=='T':
                continue
            result['improved_over_'+name]=(np.sum(tab[['T_E','T_N']].to_numpy()**2,axis=1)<
                                           np.sum(tab[[name+'_E',name+'_N']].to_numpy()**2,axis=1)).sum()
    return out

def means(panel,idx,methods):
    """Origin-matched mean and split-half noise curves. Same deterministic ID order as v227."""
    g=panel.cols['origin'][idx]
    codes,groups=pd.factorize(g)
    require(np.all(codes>=0),'null origin')
    cnt=np.bincount(codes)
    start=np.cumsum(cnt)-cnt
    order=np.lexsort((panel.cols['hash'][idx],codes))
    out={}
    for limit in (20,100):
        keep=cnt>=limit
        v=out[str(limit)]=dict(fields=keep.sum(),n=cnt[keep].sum())
        if keep.sum()<5:
            continue
        take=idx[order[start[keep,None]+np.arange(limit)]]
        for n in (5,10,20,50,100):
            if n>limit:
                continue
            h=n//2
            rec=v[str(n)]={}
            for name in methods:
                z=panel.xy[name][take[:,:n]]
                mean=z.mean(1)
                diff=(z[:,:h].mean(1)-z[:,h:].mean(1))*np.sqrt(h*(n-h))/n
                second=np.mean(mean**2,axis=0)
                noise=np.mean(diff**2,axis=0)
                excess=second-noise
                rec[name]=dict(mean=mean.mean(0),rms=np.sqrt(second.sum()),split=np.sqrt(noise.sum()),
                               excess2=excess.sum(),axis_excess2=excess,
                               centered_excess2=np.var(mean,axis=0)-noise)
            if 've' in panel.cols:
                rec['T']['diag_only_var']=np.array(
                    [panel.cols[c][take[:,:n]].sum(axis=1).mean()/n**2 for c in ['ve','vn']])
    return out

class Panel:
    """Immutable NumPy views. Do not repeatedly copy a 2.3M-row mixed DataFrame."""
    def __init__(self,q,draws,seed):
        import healpy as hp
        self.xy={k:q[cols].to_numpy(float) for k,cols in XY.items()}
        if all(k in q for k in NSC):
            self.xy['NSC']=q[NSC].to_numpy(float)
        self.cols=c={}
        for k in q.columns:
            if k not in (KEY,*XY['X'],*XY['J'],*XY['T'],*NSC):
                c[k]=q[k].to_numpy()
        for k in ('origin','partition','cam','night','run'):
            if k in c:
                c[k]=pd.factorize(c[k])[0]
        if 'origin' in c:
            c['hash']=pd.util.hash_pandas_object(q.physical_id,index=False).to_numpy()
        for h in (8,16,32,64):
            c['sky'+str(h)]=hp.ang2pix(h,c['ra_deg'].astype(float),
                                      c['dec_deg'].astype(float),lonlat=True,nest=False)
        self.full=np.arange(len(q))
        self.draws=draws
        self.seed=seed
        c['blocks'],self.bag=self.get_bag(self.full,draws,seed)
        if 'fresh' in c and draws:
            c['replay_blocks'],self.replay=self.get_bag(self.full[c['fresh']],1000,227)
        self.matched=c['matched'].astype(bool)
        self.B=c['passes']==127
        self.nsc=np.isfinite(self.xy['NSC']).all(1) if 'NSC' in self.xy else np.zeros(len(q),bool)

    def get_bag(self,idx,draws,seed):
        levels=pd.Index(np.unique(self.cols['sky8'][idx]))
        k=len(levels)
        code=levels.get_indexer(self.cols['sky8'])
        if k and draws:
            bag=np.random.default_rng(seed).multinomial(k,np.full(k,1/k),size=draws)
            return code,bag
        return code,None

    def stats(self,idx,methods='XJT'):
        c=self.cols
        n=len(idx)
        row=dict(n=n,n_X=self.matched[idx].sum(),n_B=self.B[idx].sum(),n_NSC=self.nsc[idx].sum())
        if n<10:
            return row
        row.update(support(np.bincount(c['blocks'][idx])))
        row['multi']=(c['runs'][idx]>1).sum()
        row['point']=c['pointlike'][idx].sum()
        row['median_support']={k:np.nanmedian(c[k][idx].astype(float)) for k in
                                ('r','baseline','nfit','neff','runs','nights','obs_gi')
                                if k in c and pd.notna(c[k][idx]).any()}
        norm={}
        for name in methods:
            z=self.xy[name][idx]
            row[name]=describe(z)
            norm[name]=np.hypot(*z.T)
            keys={'T':('ve','vn','en'),'J':('Jve','Jvn','Jcen')}.get(name,())
            if keys and all(k in c for k in keys):
                row[name]['coverage']=coverage(z,*(c[k][idx].astype(float) for k in keys))
        for new,base in (*PAIRS,('T','NSC')):
            if base not in norm or new not in norm:
                continue
            u,v=row[new],row[base]
            a,b=norm[new]>20,norm[base]>20
            row[new+'_vs_'+base]=dict(p68_drop=v['p68']-u['p68'],
                    p68_gain_pct=100*(1-u['p68']/v['p68']) if v['p68']>0 else None,
                    tail_drop_pp=100*(v['frac20']-u['frac20']),
                    escaped20=(b&~a).sum(),entered20=(a&~b).sum(),
                    decrease_abs_median=np.abs(v['median'])-np.abs(u['median']))
        if 'T' in norm and 'J' in norm:
            dz=self.xy['T'][idx]-self.xy['J'][idx]
            row['delta_T_J']=dict(median=np.median(dz,axis=0),mean=dz.mean(0),
                                   p68=np.quantile(np.hypot(*dz.T),.68))
        if 'X' in norm:
            err=row['J_vs_X']['p68_drop']+row['T_vs_J']['p68_drop']-row['T_vs_X']['p68_drop']
            require(abs(err)<1.e-9,'P68 additivity')
        return row

    def ci(self,idx,methods='XJT',replay=False):
        """One bag for all magnitude bins and methods, conditional on frozen selection."""
        bag=self.replay if replay else self.bag
        code=self.cols['replay_blocks' if replay else 'blocks'][idx]
        require((code>=0).all(),'unsupported sky block')
        k=bag.shape[1]
        cnt=np.bincount(code,minlength=k)
        result=dict(seed=227 if replay else self.seed,draws=len(bag),pool=k,**support(cnt))
        if result['effective']<5 or len(idx)<10:
            result['support']='sparse'
            return result
        size=bag@cnt
        result['valid']=int((size>0).sum())
        if result['valid']!=len(bag):
            result['support']='missing draws'
            return result
        value={}
        def ci(x,joint=False):
            return np.quantile(x,[.00625,.99375] if joint else [.025,.975],axis=0)
        result['zero']={}
        for name in methods:
            z=self.xy[name][idx]
            r=np.hypot(*z.T)
            ex=bag@np.bincount(code,weights=(r>20),minlength=k)/size
            v=np.column_stack([draw_rank(z[:,j],code,bag,.5) for j in range(2)]+
                              [draw_rank(r,code,bag,.68),ex])
            value[name]=v
            result[name+'_medianE_medianN_P68_rate20']=ci(v)
            sim=ci(v[:,:2],True)
            result['zero'][name]=dict(simultaneous=sim,
                contains0=(sim[0]<=0)&(sim[1]>=0),within_03=np.max(abs(sim),axis=0)<=.3)
        for new,base in PAIRS:
            if base not in value:
                continue
            a,b=value[new],value[base]
            gain=100*(1-a[:,2]/b[:,2]) if (b[:,2]>0).all() else None
            k0=new+'_vs_'+base
            result[k0]=dict(p68_gain_pct=ci(gain) if gain is not None else None,
                p68_drop=ci(b[:,2]-a[:,2]),tail_drop_pp=ci(100*(b[:,3]-a[:,3])),
                decrease_abs_median=ci(np.abs(b[:,:2])-np.abs(a[:,:2])))
            if gain is not None and len(gain)>1000:
                result[k0]['first_1000_gain']=ci(gain[:1000])
                result[k0]['first_1000_tail_drop']=ci(100*(b[:1000,3]-a[:1000,3]))
        return result

    def masks(self,idx):
        c=self.cols
        masks=dict(first_point=c['fresh_point'][idx],pointlike=c['pointlike'][idx],
            clean=c['clean_spec'][idx],single=c['runs'][idx]==1,multi=c['runs'][idx]>1,
            lost_B=~self.B[idx],supported=c['status'][idx]=='processed',
            partial=c['status'][idx]=='partial',no_local=c['status'][idx]=='no_local',
            extended=~c['pointlike'][idx],B_single=self.B[idx]&(c['runs'][idx]==1),
            B_multi=self.B[idx]&(c['runs'][idx]>1),first=c['fresh'][idx])
        for role in ('dev','test','excluded','control'):
            masks[role]=c['role'][idx]==role
        for name in ('reserve','trained','confirmed','seen25','seen26','competition',
                     'reference_used','holdout_reference','held'):
            if name in c:
                masks[name]=c[name][idx]
        if 'baseline' in c:
            good=masks['supported']&masks['multi']
            long=good&(c['baseline'][idx]>=10)
            night=c['nights'][idx]
            masks.update(good_multi=good,long_good_multi=long,
                         two=long&(night>=2),n1=long&(night==1),n2_4=long&(night>=2)&(night<5),n5=long&(night>=5))
        if 'obs_gi' in c:
            gi=c['obs_gi'][idx]
            masks.update(blue=gi<.5,mid=(gi>=.5)&(gi<1.5),red=gi>=1.5,no_colour=~np.isfinite(gi))
        if 'b_J_deg' in c:
            masks.update(b_low=np.abs(c['b_J_deg'][idx])<30,
                         north=c['dec_deg'][idx]>=0,south=c['dec_deg'][idx]<0)
        return masks

    def row(self,params,full,expanded):
        label,lo,hi=params
        c=self.cols
        r=c['r']
        if label=='missing':
            a=np.flatnonzero(~np.isfinite(r))
        elif lo is None:
            a=self.full
        else:
            a=np.flatnonzero((r>=lo)&(r<hi))
        b=a[self.matched[a]]
        first=a[c['fresh_point'][a]]
        row=dict(all_spec=self.stats(a,'JT'),T_first_point=self.stats(first,'JT'),
                 paired=self.stats(b),paired_B=self.stats(b[self.B[b]]),
                 without_X=self.stats(a[~self.matched[a]],'JT'))
        if 'NSC' in self.xy:
            row['with_NSC']=self.stats(b[self.nsc[b]],('X','J','T','NSC'))
        if full and label in CHECK:
            count,hq,j,x=CHECK[label]
            require(len(b)==count and row['paired_B']['n']==hq,'old Xiao count in '+label)
            for k,v in [('J',j),('X',x)]:
                require(abs(row['paired'][k]['p68']-v)<.00051,'old P68 in '+k+' '+label)
        main=label in ('21','22')
        if main and full:
            p68,me,mn={'21':(5.810,-.049,-.076),'22':(9.706,-.131,.013)}[label]
            t=row['T_first_point']['T']
            require(np.allclose([t['p68'],*t['median']],[p68,me,mn],atol=.00051,rtol=0),
                    'v227 point replay '+label)
        if label in ('all','21_23','21','22','23','lt21') or expanded:
            masks=self.masks(b)
            row['paired_subsets']={k:self.stats(b[mask]) for k,mask in masks.items() if
                (main or label in ('all','21_23','lt21')) or k in ('first_point','pointlike',
                'single','multi','supported','partial','no_local','lost_B','B_single','B_multi')}
            row['counts']={k:int(mask.sum()) for k,mask in self.masks(a).items()}
        if self.draws and len(b) and label in ('all','21_23','21','22','23','lt21'):
            row['paired_ci']=self.ci(b)
            gain=row['paired_ci'].get('T_vs_X')
            if gain and gain['p68_gain_pct'] is not None:
                positive=gain['p68_gain_pct'][0]>0
                row['decision']=dict(positive=positive,
                    material=positive and row['paired']['T_vs_X']['p68_gain_pct']>=10,
                    strong=positive and row['paired']['T_vs_X']['p68_gain_pct']>=10 and gain['tail_drop_pp'][0]>=0)
            if main or label=='21_23':
                choices=dict(B=self.B[b],pointlike=c['pointlike'][b],first_point=c['fresh_point'][b],
                    single=c['runs'][b]==1,multi=c['runs'][b]>1,fallback=c['status'][b]!='processed')
                row['by_ci']={name:self.ci(b[mask]) for name,mask in choices.items()}
                row['all_spec_ci']=self.ci(a,'JT')
        if main or label=='lt21':
            firstB=first[self.B[first]]
            row['T_first_B']=self.stats(firstB,'JT')
            row['T_first_B_multi']=self.stats(firstB[c['runs'][firstB]>1],'JT')
            if self.draws and len(first):
                row['T_first_ci']=self.ci(first,'JT',True)
                row['T_first_B_ci']=self.ci(firstB,'JT',True)
            if expanded and 'origin' in c:
                row['map_paired']=spatial(self,b,'XJT')
                row['map_first']=spatial(self,first,'JT',(32,))
                row['field_paired']=means(self,b,'XJT')
                row['field_first']=means(self,first,'JT')
        if expanded and label in ('21_23','21','22'):
            row['delete']=leave(self,b,['sky16','run','night','origin','partition','cam'],'XJT')
        trace('summary',label,len(a),len(b))
        return label,row

    def balance(self,idx):
        """B versus rejected on identical condition strata, pooled supported cell weights."""
        c=self.cols
        n=len(idx)
        if n<20:
            return dict(n=n)
        gi=c['obs_gi'][idx]
        # Integer factorization with an explicit missing-colour state.
        codes=np.column_stack([c['sky8'][idx],np.floor(2*c['r'][idx]),
            np.where(np.isfinite(gi),np.searchsorted([.5,1.5],gi,side='right'),3),
            c['runs'][idx]>1,c['baseline'][idx]>=15,
            np.searchsorted([2,5],c['nights'][idx],side='right'),c['cam'][idx],c['pointlike'][idx]])
        selected=self.B[idx]
        result={}
        for name,l in [('sky_r',2),('all',8)]:
            arr=np.ascontiguousarray(codes[:,:l].astype(np.int64)).view('V'+str(8*l)).reshape(-1)
            _,code=np.unique(arr,return_inverse=True)
            code=code.reshape(-1)
            total=np.bincount(code)
            y=np.bincount(code,weights=selected.astype(float))
            shared=(y>0)&(total-y>0)
            supported=shared[code]
            entry=result[name]=dict(n=n,cells=len(total),shared=shared.sum(),supported=supported.sum())
            for key,count,take in [('B',y,selected),('other',total-y,~selected)]:
                keep=take&supported
                u=entry[key]=dict(n=take.sum(),supported=keep.sum())
                if keep.sum()<10:
                    continue
                j=idx[keep]
                w=total[code[keep]]/count[code[keep]]
                w/=w.sum()
                u.update(effective=1/(w@w),max_share=w.max(),max_relative=w.max()*len(w))
                for k in ('J','T','X'):
                    ok=self.matched[j] if k=='X' else np.ones(len(j),bool)
                    if not ok.all():
                        continue
                    z=self.xy[k][j]
                    u[k]=dict(mean=w@z,median=[quant(a,w) for a in z.T],raw_mean=z.mean(0),
                              raw_median=np.median(z,axis=0))
        return result

    def north(self,params):
        label,mask=params
        c=self.cols
        idx=np.flatnonzero(mask)
        flags=c['passes'][idx].astype(int)
        match=self.matched[idx]
        report=dict(n=len(idx),n_B=self.B[idx].sum())
        if len(idx)<10:
            return label,report
        def both(take):
            return dict(all_spec=self.stats(idx[take],'JT'),paired=self.stats(idx[take&match]))
        report['parent']=both(np.ones(len(idx),bool))
        report['balance']=self.balance(idx)
        report['balance_paired']=self.balance(idx[match])
        report['leave']=leave(self,idx,['sky16','run','night','cam'],'JT')
        bidx=idx[self.B[idx]]
        report['leave_B']=leave(self,bidx,['sky16','run','night','cam'],'JT')
        tests=report['bits']={}
        prior=np.ones(len(idx),bool)
        for bit,name in BITS.items():
            has=(flags&bit)>0
            kept=prior&has
            released=(flags|(bit))==127
            tests[name]=dict(cumulative=both(kept),lost_here=both(prior&~has),
                             omit=both(released),restored=both(released&~has))
            prior=kept
        options=report['combinations']={}
        for bits in (0,2,4,6,64,66,68,70):
            k=127^70|bits
            options[str(k)]=both((flags&k)==k)
        gi=c['obs_gi'][idx]
        sec=c['secz'][idx].astype(float)
        v=c['r'][idx]
        masks=dict(multi=c['runs'][idx]>1,single=c['runs'][idx]==1,
                   blue=gi<.5,mid=(gi>=.5)&(gi<1.5),red=gi>=1.5,missing=~np.isfinite(gi),
                   secz1=sec<1.3,secz2=(sec>=1.3)&(sec<1.6),secz3=sec>=1.6,
                   no_secz=~np.isfinite(sec),north=c['dec_deg'][idx]>=0,south=c['dec_deg'][idx]<0,
                   long=c['baseline'][idx]>=15)
        edges=[-np.inf,18,19,20,20.5,21] if label.endswith('bright') else [22,22.5,23]
        for lo,hi in zip(edges,edges[1:]):
            masks['r_lt_'+str(hi)+'_from_'+str(lo)]=(v>=lo)&(v<hi)
        report['composition']={key:dict(all=both(m),B=both(m&prior)) for key,m in masks.items()}
        return label,report

def summarize(q,full,draws,seed,expanded=False,workers=1):
    p=Panel(q,draws,seed)
    c=p.cols
    result=dict(n=len(q),matched=int(q.matched.sum()),missing_r=int(q.r.isna().sum()),
        intervals='Paired J RING8 multinomial occupied A spec universe, joint four medians Bonferroni, replay seed 227 on fresh universe',
        unit='mas/yr',draws=draws,seed=seed)
    if 'J_nfit' in c:
        result['nfit_disagreement']=int((c['nfit']!=c['J_nfit']).sum())
    with ThreadPoolExecutor(max_workers=workers) as pool:
        result['rows']=dict(pool.map(lambda x:p.row(x,full,expanded),BINS+MORE))
        if expanded:
            cleancontrol=c['clean_spec']&(c['role']=='control')&~(c['seen25']|c['seen26'])&c['pointlike']
            r=c['r']
            tasks=[(name+'_'+tag,mask&band) for name,mask in
                   [('fresh',c['fresh_point']),('control',cleancontrol)]
                   for tag,band in [('bright',r<21),('faint',(r>=22)&(r<23))]]
            result['north']=dict(pool.map(p.north,tasks))
            # Mutually exclusive priority and non-exclusive row counts are both reported.
            g=~np.zeros(len(q),bool)
            flow=result['exclusive']={}
            for label,k in [('competition',c['competition']),('reference',c['reference_used']),
                     ('trained',c['trained']),('reserve',c['reserve']),('other_excluded',~c['clean_spec']),
                     ('historical',c['seen25']|c['seen26']),('control',c['role']=='control'),
                     ('dev',c['role']=='dev'),('fresh_point',c['fresh_point']),
                     ('fresh_extended',c['fresh']&~c['pointlike']),('other',g.copy())]:
                take=g&k
                flow[label]=dict(n=take.sum(),paired=(take&p.matched).sum(),B=(take&p.B).sum())
                g[take]=False
            require(not g.any() and sum(row['n'] for row in flow.values())==len(q),'role partition')
    if full:
        require(result['rows']['21_23']['paired']['n']==1346759,'joint matching count')
        require(result['rows']['21_23']['without_X']['n']==67200,'joint complement')
        require(result['rows']['22']['T_first_B']['n']==4603,'B replay')
    return clean(result)

def load_input(args):
    import pyarrow as pa
    import pyarrow.parquet as pq
    pa.set_cpu_count(args.workers)
    pa.set_io_thread_count(min(4,args.workers))
    root=Path(args.qso_dir)
    qpath=root/'qso.parquet'
    check=json.loads((root/'checks.json').read_text())
    require(check.get('passed') is True and check['release']==RELEASE,'release or checks')
    full=check['pilot'] is False
    require(full or args.pilot,'pilot file requires --pilot')
    other=Path(args.quality)
    before=[stamp(x) for x in (qpath,other)]
    require(sha(qpath)==check['qso_sha256'] and sha(other)==QUALITY,'input SHA256')
    trace('signed inputs OK')
    fields=pq.ParquetFile(qpath).schema_arrow.names
    cols=COLS+EXTRA
    cols=list(dict.fromkeys(k for k in cols if not (k=='neff' and k not in fields)))
    q=pd.read_parquet(qpath,columns=cols)
    require(len(q)==check['n_qso'],'QSO row count')
    for name in ('role','status','origin','partition','run','cam'):
        q[name]=q[name].astype('category')
    trace('QSO identities',len(q))
    fields=[KEY,'scan_zone','mode',*J_FIELDS,*XY['X'],*NSC]
    # Narrow, filtered multi-row-group read. Mode accounting remains visible.
    old=pd.read_parquet(other,columns=fields,filters=[('spec','=',True)])
    require(before==[stamp(x) for x in (qpath,other)],'changed inputs')
    modes={}
    for key,ix in old.groupby(['mode','scan_zone'],observed=True,dropna=False).indices.items():
        modes['/'.join(map(str,key))]=dict(n=len(ix),paired=np.isfinite(old[XY['X']].to_numpy(float)[ix]).all(1).sum())
    old=old.loc[old['mode'].eq('joint_multi_epoch')&old.scan_zone.eq(3)]
    trace('old panel',len(old))
    q=align(q,old,full)
    trace('identity closure',len(q),q.matched.sum())
    return q,check,clean(modes),full

def run(args):
    q,check,modes,full=load_input(args)
    result=summarize(q,full,args.draws,args.seed,not args.priority and full,args.workers)
    result.update(release=RELEASE,quality_sha256=QUALITY,qso_sha256=check['qso_sha256'],
                  pilot=not full,recovered_v223_check=full,script_sha256=sha(__file__),
                  quality_mode=modes,old_only_A_spec_identity=(0 if full else None),T_only_A_spec_identity=0,
                  expanded=not args.priority and full)
    payload=json.dumps(result,separators=(',',':'),allow_nan=False)
    with open(args.out,'x') as f:
        f.write(payload+'\n')
    print('N, matched, pilot, SHA256:',len(q),int(q.matched.sum()),not full,sha(args.out))

def self_test():
    n=96
    x=np.arange(n,dtype=float)+1
    q=pd.DataFrame(dict(physical_id=[str(i) for i in range(n)],r=21.5,passes=127,pm_e=x,pm_n=0.,
        E=.5*x,N=0.,role='test',spec=True,clean_spec=True,fresh=True,fresh_point=True,
        pointlike=True,ra_deg=x*3,dec_deg=20.,runs=1,status='processed'))
    other=q[[KEY,'r','passes','pm_e','pm_n']].copy()
    other['xiao_pm_e']=2*x
    other['xiao_pm_n']=0.
    other.loc[3,'xiao_pm_e']=np.nan
    try:
        align(q,pd.concat([other,other.iloc[:1]]),False)
    except ValueError:
        pass
    else:
        raise AssertionError('non-unique inputs')
    joined=align(q,other.iloc[::-1],False)
    row=summarize(joined,False,30,228)['rows']['21']
    assert row['all_spec']['n']==96 and row['paired']['n']==95
    assert row['paired']['T_vs_X']['p68_gain_pct']==75.
    assert row['paired']['T']['n20']==56
    assert np.allclose(row['paired_ci']['T_vs_X']['p68_gain_pct'],75)
    rng=np.random.default_rng(228)
    for n in (11,4097,9124):
        z=rng.normal(size=n)
        ix=rng.integers(0,8,size=n)
        bag=rng.multinomial(8,np.ones(8)/8,size=33)
        for p in (.5,.68):
            y=draw_rank(z,ix,bag,p)
            brute=[np.quantile(np.repeat(z,w[ix]),p) for w in bag]
            assert np.allclose(y,brute,atol=1.e-12,rtol=0)
    print('paired joins, missing/duplicate IDs, strict tails and paired block quantiles OK')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--qso-dir')
    parser.add_argument('--quality')
    parser.add_argument('--out')
    parser.add_argument('--priority',action='store_true',help='omit spatial, delete-group and north diagnostics')
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--pilot',action='store_true')
    parser.add_argument('--draws',type=int,default=1000)
    parser.add_argument('--seed',type=int,default=228)
    opt=parser.parse_args()
    os.umask(0o077)
    if opt.self_test:
        self_test()
    else:
        if not all((opt.qso_dir,opt.quality,opt.out)) or opt.draws<0 or not 1<=opt.workers<=8:
            parser.error('need --qso-dir --quality --out and nonnegative --draws')
        run(opt)
