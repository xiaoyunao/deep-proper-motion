"""Population-specific held predictions. No optimization, no velocity clipping."""
import numpy as np
import pandas as pd

def summarise(y,sub):
    y=y.sort_values('field')
    n=len(y)
    ids,j,count=np.unique(y.block,return_counts=True,return_inverse=True)
    k=len(ids)
    p=count/n
    u=y[['E','N']].to_numpy(float)
    r=np.linalg.norm(u,axis=1)
    tab=dict(pop=y['pop'].iat[0],subset=sub,n=n,blocks=k,eff=1/np.dot(p,p),max_share=p.max(),
             folds=y.fold.nunique(),n_on=int(y.n_on.sum()),n_off=int(y.n_off.sum()),
             rms=np.sqrt(np.mean(r*r)),P68=np.quantile(r,.68),P95=np.quantile(r,.95))
    for a,v in zip('EN',u.T):
        tab['nmad'+a]=1.4826*np.median(abs(v-np.median(v)))
        tab['med'+a]=np.median(v)
    for col in ['neff','ratio','peak','peak_gap','R','maximum','l1','rho','singleFrac','first_jaccard',
                'early_jaccard','late_jaccard','night_jaccard','independentFactor','maximumFactor']:
        v=y[col].dropna()
        if len(v):
            for name,q in zip(['min','q25','med','q75','max'],[0,.25,.5,.75,1]):
                tab[col+'_'+name]=np.quantile(v,q)
    q=['E','N','delta']
    for arm in ['base_','plus_','arms_','upper_']:
        q+=[arm+c for c in ['nll','inside68','inside95','area68','area95']]
    t=y[q].to_numpy(float)
    a=np.stack([np.bincount(j,weights=v) for v in t.T],axis=1)
    means=a.sum(0)/n
    draw=np.random.default_rng(230).multinomial(k,np.full(k,1./k),5000)
    boot=(draw@a)/(draw@count)[:,None]
    for i,c in enumerate(q):
        tab[c]=means[i]
        if k>1:
            tab[c+'_lo'],tab[c+'_hi']=np.quantile(boot[:,i],[.025,.975])
        if 'inside' in c:tab[c+'_num']=int(round(t[:,i].sum()))
    tab['area_factor']=tab['plus_area68']/tab['base_area68']
    if k>1:
        drop=(a.sum(0)-a)/(n-count)[:,None]
        z=np.argmax(count)
        tab['omit_block']=int(ids[z]);tab['omit_delta_min']=drop[:,2].min();tab['omit_delta_max']=drop[:,2].max()
        for c in ['delta','base_inside68','base_inside95','plus_inside68','plus_inside95']:tab['omit_'+c]=drop[z,q.index(c)]
    enough=n>=30 and k>=10 and tab['folds']==5
    tab['enough']=int(enough)
    if k>1:
        for nom in [68,95]:
            h='inside'+str(nom)
            v=nom/100
            tab['pass'+str(nom)]=int(abs(tab['plus_'+h]-v)<abs(tab['base_'+h]-v) or
                                    tab['plus_'+h+'_lo']<=v<=tab['plus_'+h+'_hi'])
        tab['improved']=int(tab['delta_hi']<0)
        tab['meets']=int(tab['pass68'] and tab['pass95'] and tab['improved']) if enough else np.nan
    return tab

def evaluate(y,out):
    rows=[]
    for pop,z in y.groupby('pop'):
        masks=dict(primary=z.neff>0,comparable=z.comparable.eq(1),one=z.singleFrac.ge(.5),many=z.singleFrac.lt(.5),
                   lt20=z.neff.lt(20),mid20=z.neff.ge(20)&z.neff.lt(50),mid50=z.neff.ge(50)&z.neff.lt(100),
                   high100=z.neff.ge(100),smallR=z.R.lt(.2),midR=z.R.ge(.2)&z.R.lt(.35),largeR=z.R.ge(.35))
        for name,pick in masks.items():
            if pick.sum()>=5 or (name=='primary' and pick.any()):
                rows.append(summarise(z[pick],name))
    a=pd.DataFrame(rows)
    print(a.loc[a.subset=='primary',['pop','n','blocks','delta','delta_lo','delta_hi','area_factor','meets']].to_string(index=False),flush=True)
    a.to_csv(out/'scores.csv',index=False)
    sel=['E','N','delta']+[h+t for h in ['base_','plus_'] for t in ['nll','inside68','inside95','area68','area95']]
    b=y.groupby(['pop','block','fold'])[sel].sum().rename(columns=lambda x:'sum_'+x)
    b['fields']=y.groupby(['pop','block','fold']).size()
    b.to_csv(out/'blocks.csv')
