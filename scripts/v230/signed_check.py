"""Portable, read-only audit of §4.4. Needs only public CSV/JSON and numpy/pandas."""
from pathlib import Path
import json, sys
from hashlib import sha256
import numpy as np
import pandas as pd

def eq(x, y):
    np.testing.assert_allclose(np.asarray(x, float), np.asarray(y, float), rtol=2e-9, atol=2e-9)

def C(t, k):
    return t[[k+'EE',k+'EN',k+'EN',k+'NN']].to_numpy(float).reshape(-1,2,2)

def score(t):
    u=t[['E','N']].to_numpy(float)
    n=t.n_on.to_numpy();b=t.n_off.to_numpy()
    assert np.all((n>=10)&(b>=10)&(n+b<=t.parent_n)&(t.networks==1))
    a=t.arm_on.to_numpy();h=t.arm_off.to_numpy()
    eq(a+h,1.);eq(t.weight_sum,1.);eq(t.l1,a-h)
    eq(-h/a,t.rho);eq(t.equivalent_alpha,t.rho*n/b)
    eq(t.neff,1/(a*a/n+h*h/b));eq(t.maximum,np.maximum(a/n,-h/b))
    eq(t.independentFactor,a*a+h*h);eq(t.maximumFactor,(a-h)**2)
    eq(u,a[:,None]*t[['onE','onN']].values+h[:,None]*t[['offE','offN']].values)
    cross=t[['crossEE','crossEN','crossNE','crossNN']].to_numpy().reshape(-1,2,2)
    R=a[:,None,None]**2*C(t,'Ron')+h[:,None,None]**2*C(t,'Roff')
    R+=(a*h)[:,None,None]*(cross+cross.transpose(0,2,1))
    eq(R,C(t,'R'))
    v=R+C(t,'I')+C(t,'X')
    eq(v,C(t,'V'))
    assert (np.linalg.eigvalsh(C(t,'S'))>=-1.e-10).all()
    for k,m in [('base_',0.),('plus_',1.),('arms_',a*a+h*h),('upper_',(a-h)**2)]:
        # Explicit two-axis Cholesky, without inverse or det routines used on the worker.
        Q=v+np.broadcast_to(m,len(t))[:,None,None]*C(t,'S')
        x=np.sqrt(Q[:,0,0]); y=Q[:,1,0]/x; z=np.sqrt(Q[:,1,1]-y*y)
        assert np.isfinite(z).all() and (z>0).all()
        q=(u[:,0]/x)**2+((u[:,1]-y*u[:,0]/x)/z)**2
        eq(t[k+'D'],np.sqrt(q))
        eq(t[k+'nll'],.5*q+np.log(2*np.pi*x*z))
        for p in [68,95]:
            lim=-2*np.log(1-p/100)
            eq(t[k+'inside'+str(p)],q<=lim)
            eq(t[k+'area'+str(p)],lim*np.pi*x*z)
    eq(t.delta,t.plus_nll-t.base_nll)
    for v in ['first','early','late','night']:
        u=t if v=='first' else t[t['pop']=='Gaia']
        i=u[v+'_on'];j=u[v+'_off'];k=u[v+'_common']
        assert ((k<=np.minimum(i,j))&(k>=0)).all()
        eq(u[v+'_jaccard'],k/(i+j-k))

def bag(t):
    h=t.groupby('block').size()
    counts=np.asarray(h,dtype=float)
    k=len(h)
    w=np.random.default_rng(230).multinomial(k,np.ones(k)/k,5000)
    return h,w/(w@counts)[:,None]

def check_stat(t,rec):
    h,w=bag(t)
    eq([len(t),len(h),len(t)**2/(h.values**2).sum(),t.fold.nunique()],
       [rec.n,rec.blocks,rec.eff,rec.folds])
    eq(t[['n_on','n_off']].sum(),[rec.n_on,rec.n_off])
    sel=['E','N','delta']+[p+k for p in ('base_','plus_','arms_','upper_')
                           for k in ('nll','area68','area95','inside68','inside95')]
    s=t.groupby('block')[sel].sum()
    eq(t[sel].mean(),rec[sel])
    if len(h)<=1:return
    boot=np.quantile(w@s.to_numpy(float),[.025,.975],axis=0)
    for terms,q in zip(['_lo','_hi'],boot):
        eq(q,rec[[name+terms for name in sel]])
    eq(rec.area_factor,t.plus_area68.sum()/t.base_area68.sum())
    eq(h.idxmax(),rec.omit_block)
    loo=(s.delta.sum()-s.delta)/(len(t)-h)
    eq([rec.omit_delta,rec.omit_delta_min,rec.omit_delta_max],[loo[h.idxmax()],loo.min(),loo.max()])
    enough=len(t)>=30 and len(h)>=10 and t.fold.nunique()==5
    ok=rec.delta_hi<0
    eq([rec.enough,rec.improved],[enough,ok])
    for p in [68,95]:
        x='inside'+str(p)
        a=rec['base_'+x]; b=rec['plus_'+x]; r=p/100
        improves=abs(b-r)<abs(a-r) or rec['plus_'+x+'_lo']<=r<=rec['plus_'+x+'_hi']
        eq(rec['pass'+str(p)],improves)
        ok&=improves
        for k in ['base_','plus_','arms_','upper_']:
            eq(rec[k+x+'_num'],t[k+x].sum())
    eq(rec.meets,int(ok) if enough else np.nan)

def old_check(p):
    f=pd.read_csv(p/'06_field_errors.csv',float_precision='round_trip')
    u=pd.read_csv(p/'06_training.csv',float_precision='round_trip')
    a=f[f['pop']=='Gaia']
    eq([len(a),a.n.sum(),a.block.nunique()],[221,42534,142])
    eq(a[['base_inside68','base_inside95','plus_inside68','plus_inside95']].sum(),[57,118,156,206])
    eq([(a.plus_nll-a.base_nll).mean(),a.plus_area68.sum()/a.base_area68.sum()],
       [-1.7897264286737589,3.1413106194094658])
    for pop in ['Gaia','galaxy','Q_test']:
        g=f[f['pop']==pop]
        k=u[(u['pop']==pop)&(u.method=='primary')].set_index('fold')
        for i in range(5):
            tr=g[g.fold!=i];held=g[g.fold==i]
            assert set(tr.block).isdisjoint(held.block)
            eq([len(tr),len(held)],[k.train.loc[i],k.held.loc[i]])
            pred=k.loc[i,['SEE','SEN','SNN']].to_numpy(float)
            eq(held[['SEE','SEN','SNN']],np.tile(pred,(len(held),1)))
    return f

def check(root,history=None):
    root=Path(root)
    if (root/'fields').is_dir():root=root/'fields'
    read=lambda k:pd.read_csv(root/k,float_precision='round_trip')
    s=read('signed.csv.gz');t=read('templates.csv').set_index('cluster')
    a=read('availability.csv');n=read('support.csv');b=read('blocks.csv')
    y=read('scores.csv')
    verify=json.loads((root/'verified.json').read_text())
    assert len(t)==13 and t.index.is_unique
    eq(t.alpha*t.n_off/t.n_on,t.rho)
    eq((t.n_on-t.alpha*t.n_off)**2/(t.n_on+t.alpha**2*t.n_off),t.effective)
    assert (t.networks==1).all()
    assert not s.duplicated(['pop','field']).any() and not a.duplicated(['pop','field']).any()
    assert not set(s)&{'origin','component','gid','id','physical_id','detection_id','run'}
    assert len(s)==a.available.sum() and set(a['pop'])=={'Gaia','Q_test','galaxy'}
    eq(a.fold,a.block.map(lambda i:int(sha256(f'229fold:{i}'.encode()).hexdigest(),16)%5))
    eq(a.available,a.choices>0)
    key=['pop','field','block','fold','choices','parent_n']
    assert len(s.merge(a[a.available==1],on=key,validate='1:1'))==len(s)
    pi=t.loc[s.cluster]
    eq(s.rho,pi.rho);eq(s.R,pi.R)
    eq(s.ratio,s.neff.to_numpy()/pi.effective.to_numpy())
    eq(s.peak_gap,abs(s.peak.to_numpy()-pi.first_run_peak.to_numpy()))
    eq(s.distance,abs(np.log(s.ratio))+2*s.peak_gap)
    eq(s.comparable,(s.peak_gap<=.25)&s.ratio.between(.5,2.))
    score(s)
    col=b.columns[b.columns.str.startswith('sum_')]
    k=['pop','block','fold']
    g=s.groupby(k)
    eq(b.set_index(k).sort_index()[col],g[[c[4:] for c in col]].sum())
    eq(b.set_index(k).sort_index().fields,g.size())
    assert not s.groupby(['pop','fold'])[['SEE','SEN','SNN']].nunique().gt(1).any().any()
    for pop,z in a.groupby('pop'):
        d=s[s['pop']==pop]
        r=n[n['pop']==pop].set_index('cluster')
        assert len(r)==13 and r.attempted.eq(len(z)).all()
        eq(r.supported.sum(),z.choices.sum())
        eq(r.chosen,d.cluster.value_counts().reindex(r.index,fill_value=0))
        eq(r.comparable,d.groupby('cluster').comparable.sum().reindex(r.index,fill_value=0))
        if not len(d):continue
        assert verify['private_readback'][pop]==dict(fields=len(d),members=d.n_on.sum()+d.n_off.sum())
        criteria={'primary':d.neff>0,'comparable':d.comparable==1,'one':d.singleFrac>=.5,
                  'many':d.singleFrac<.5,'lt20':d.neff<20,'mid20':(d.neff>=20)&(d.neff<50),
                  'mid50':(d.neff>=50)&(d.neff<100),'high100':d.neff>=100,
                  'smallR':d.R<.2,'midR':(d.R>=.2)&(d.R<.35),'largeR':d.R>=.35}
        w=y[y['pop']==pop].set_index('subset')
        assert w.index.is_unique
        for name,mask in criteria.items():
            if mask.sum()>=5 or name=='primary':check_stat(d[mask],w.loc[name])
        print(pop,len(z),'eligible parents,',len(d),'signed fields. delta, lower, upper, meets =',
              w.loc['primary',['delta','delta_lo','delta_hi','meets']].values)
    if history:
        p=Path(history)
        for name,pin in verify['inputs'].items():assert sha256((p/name).read_bytes()).hexdigest()==pin
        prev=old_check(p)
        eq(len(s),len(s.merge(prev,on=['pop','field','block','fold','SEE','SEN','SNN'],validate='1:1')))
    print('signed fields verified',len(s),len(y),'subsets')
if __name__=='__main__':
    assert __debug__
    check(*sys.argv[1:])
