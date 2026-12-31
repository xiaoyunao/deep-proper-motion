"""v2.30 fixed target, disjoint comparison annulus and paired background moments."""
from collections import defaultdict
import json
import numpy as np
import pandas as pd
from scipy.stats import norm
from deep_pm.catalogue_v227 import transport
from clusters_freeze import g, IDS, ROOT, PUB, DSHA

ROWS=defaultdict(list)
CHECKS={}
KEY=g.KEY
FAMILY=18 # 9 qualified layers x E/N
COLUMNS='physical_id ra dec E N response cov'.split()

def field(key,manifest):
    rec=manifest['records'][str(key)]
    path=ROOT/('arm_%s.parquet'%key)
    assert rec['hash']==g.sha(path)
    d=rec['meta']
    t=pd.read_parquet(path)
    z=g.load('private_cut_%02d.parquet'%d['origin'],columns=COLUMNS)
    h=t.merge(z,on=KEY,validate='one_to_one')
    assert len(h)==len(t) and h.physical_id.is_unique
    return h,d

def mark(delta,se,family,tol=None):
    h=norm.ppf(1-.025/family)*se
    ans={}
    for j,k in enumerate('EN'):
        l,r=delta[j]-h[j],delta[j]+h[j]
        ans['lo_'+k]=l
        ans['hi_'+k]=r
        if tol is not None:
            ans['point_'+k]=bool(abs(delta[j])<tol)
            ans['joint_'+k]='inside' if -tol<l<=r<tol else 'outside' if l>=tol or r<=-tol else 'cross'
    ans['family']=family
    return ans

def xy(prefix,x):
    return {prefix+'_'+k:v for k,v in zip(['EE','EN','NE','NN'],x.ravel())}

class Signed:
    def __init__(self,t,d):
        self.t=t.reset_index(drop=True)
        r=transport(t.ra.to_numpy(),t.dec.to_numpy(),d['center'])
        self.y=np.einsum('nij,nj->ni',r,t[['E','N']].to_numpy(float))
        self.c=d['center']
        self.ref=np.asarray(d['reference'])
        self.extra=np.array(d['external'])
        self.by=list(t.groupby('component',sort=True).indices.values())
        self.draw=np.stack(t.response).astype(float).reshape(-1,48,4)[:,:,1::2]@r.transpose(0,2,1)
        self.draw-=self.draw.mean(1,keepdims=True)
        c=r@np.stack(t['cov']).astype(float).reshape(-1,4,4)[:,1::2,1::2]@r.transpose(0,2,1)
        self.ind=c-self.draw.transpose(0,2,1)@self.draw/47
        assert sum(map(len,self.by))==len(t) and np.isfinite(self.ind).all()
    def cross(self,w,u):
        common=np.zeros((2,2))
        for ids in self.by:
            a,b=np.einsum('mn,nij->mij',np.array([w[ids],u[ids]]),self.draw[ids])
            common+=a.T@b/47
        ind=np.einsum('n,nij->ij',w*u,self.ind)
        return ind,common
    def row(self,w,family=2,external=False,member=None,tol=None,key=None):
        p=w@self.y
        delta=p-self.ref if external else p
        a,b=self.cross(w,w)
        total=a+b+(self.extra if external else 0.)
        assert np.linalg.eigvalsh(total).min()>-1e-10
        r=dict(**g.v2('T',p),**g.v2('delta',delta),**g.mat('independent',a),**g.mat('shared',b),
               **g.mat('total',total),**mark(delta,np.sqrt(np.maximum(0,np.diag(total))),family,tol),
               **g.wstats(w),external_added=external)
        if key is not None:
            CHECKS[key]=(w.copy(),p,a,b)
        mass=pd.Series(np.abs(w)).groupby(self.t.run.to_numpy()).sum()
        r.update(networks=self.t.loc[w!=0,'component'].nunique(),first_runs=(mass>0).sum(),
                 first_run_peak=mass.max()/mass.sum(),first_runs_eff=mass.sum()**2/(mass@mass))
        if member is not None:
            r.update(g.mat('sampling',member.T@member))
            r.update(max_member_influence=np.linalg.norm(member,axis=1).max())
        return r
    def influence(self,w):
        return w[:,None]*(self.y-w@self.y)

def arms(t):
    a={k:t.arm.eq(k).to_numpy() for k in ('on','old','inner','outer')}
    a['new']=a['inner']|a['outer']
    return a

def support(base,z,d,visits):
    ar=d['area']
    x=arms(z)
    labels={}
    labels['network']=dict((k,set(z.loc[v,'component'])) for k,v in x.items())
    groups=visits[visits[KEY].isin(z[KEY])]
    for survey,axis in [('scan','scan'),('night','night'),('exposure','exposure_id')]:
        q=groups.loc[groups.survey.eq('SDSS')==(survey=='scan')]
        labels[survey]={k:set(q.loc[q[KEY].isin(z.loc[v,KEY]),axis]) for k,v in x.items()}
    for arm,mask in x.items():
        row=dict(base,arm=arm,n=mask.sum(),nominal=ar[arm][0],area=ar[arm][1],
                 coverage=ar[arm][1]/ar[arm][0],density_deg2=mask.sum()/ar[arm][1] if ar[arm][1] else None)
        for tag,values in labels.items():
            row[tag]=len(values[arm])
            row[tag+'_also_old']=len(values[arm]&values['old'])
            row[tag+'_also_on']=len(values[arm]&values['on'])
        t=z.loc[mask]
        special='r0' in t
        mag=t.r0 if special else t.r
        col=t.color if special else t.obs_gi
        if len(t)>=5:
            row.update(mag_med=mag.median(),mag_p90=mag.quantile(.9),colour_med=col.median(),
                 faint_share=t.faint.mean(),competition_share=t.competition.mean(),
                 single_share=t.runs.eq(1).mean(),night_med=t.nights.median())
        ROWS['arm_support'].append(row)
        if arm=='new':continue
        # Publicly reproducible count histograms only, never individual PM.
        for tag,vals,edges in [('radius_deg',t.radius,np.linspace(0,d['limits'][-1],17)),
                               ('magnitude_colour',np.column_stack((mag,col)),
                                [np.arange(18. if special else 19.,23.1,.5),np.linspace(-.4,2.4,15)])]:
            count=np.histogram(vals,bins=edges)[0] if tag=='radius_deg' else np.histogramdd(vals,bins=edges)[0]
            ROWS['bins'].append(dict(base,arm=arm,n=len(t),variable=tag,
                     counts=count.astype(int),edges=edges,outside=int(len(t)-count.sum())))

def blank(base,m,ar):
    """Counts and unnormalised first moments, both directions. No near-zero denominator."""
    a=arms(m.t)
    for i,j in [('inner','outer'),('outer','inner'),('old','new'),('new','old')]:
        alpha=ar[j][1]/ar[i][1] if ar[i][1] else np.nan
        w=a[j].astype(float)-alpha*a[i]
        row=dict(base,predictor=i,observed=j,n_A=a[i].sum(),n_B=a[j].sum(),
                 area_A=ar[i][1],area_B=ar[j][1],B_over_A=alpha,
                 count_difference=w.sum(),count_Poisson=np.linalg.norm(w))
        if min(a[i].sum(),a[j].sum())>=5 and np.isfinite(alpha):
            row.update(m.row(w,member=w[:,None]*m.y))
            row.update(g.v2('sum_A',a[i]@m.y));row.update(g.v2('sum_B',a[j]@m.y))
        ROWS['blank'].append(row)

def comparisons(base,m,d,primary=True):
    t=m.t
    ar=d['area']
    a=arms(t)
    results={}
    for k in ('old','new'):
        ix=a['on']|a[k]
        beta=ar['on'][1]/ar[k][1] if ar[k][1] else np.nan
        gates=g.grade(t[ix],beta,[ar[i][1]/ar[i][0] for i in ['on',k]])
        sign=a['on'].astype(float)-beta*a[k]
        assert np.isclose(sign.sum(),gates['net_n'],equal_nan=True)
        row=dict(base,side=k,alpha=beta,on_area=ar['on'][1],side_area=ar[k][1],
                 area_warning=not .5<=beta<=2,**gates)
        if min(gates['n_on'],gates['n_off'])>=5:
            row.update(g.v2('numerator',sign@m.y))
        ROWS['gates'].append(row)
        if gates['passed']:
            results[k]=sign/sign.sum()
    # Always compute private contrasts. External release requires both sides >=5.
    if 'old' not in results:return {}
    disclose=min(a['old'].sum(),a['new'].sum())>=5
    if disclose:
        weights={'target':a['on']/a['on'].sum()}
        for k in ('old','new'):
            weights['side_'+k]=a[k]/a[k].sum()
            if k in results: weights['net_'+k]=results[k]
        for name,w in weights.items():
            row=m.row(w,external=True,member=m.influence(w),key=(base['cluster'],base['layer'],name))
            ROWS['motion'].append(dict(base,model=name,**row))
        for tag,w,u in [('new_minus_old',results.get('new'),results['old']),
                        ('old_minus_target',results['old'],weights['target']),
                        ('new_minus_target',results.get('new'),weights['target'])]:
            if w is None:continue
            ai,ac=m.cross(w,u)
            row=m.row(w-u,family=FAMILY if tag=='new_minus_old' and primary else 2,
                      member=m.influence(w)-m.influence(u),key=(base['cluster'],base['layer'],tag))
            row.update(xy('cross',ai+ac));row.update(xy('cross_shared',ac))
            ROWS['paired'].append(dict(base,comparison=tag,**row))
    if 'new' in results:
        w=results['new']-results['old']
        row=m.row(w,family=FAMILY if primary else 2)
        ROWS['paired_status'].append(dict(base,published=disclose,
                      E_excludes_zero=int(row['lo_E']*row['hi_E']>0),
                      N_excludes_zero=int(row['lo_N']*row['hi_N']>0)))
    return results

def exposure_sets(h,v,a):
    v=v[v[KEY].isin(h[KEY])]
    result={}
    for tag,frame,col in [('scan',v[v.survey=='SDSS'],'scan'),('night',v[v.survey!='SDSS'],'night'),
                          ('exposure',v[v.survey!='SDSS'],'exposure_id')]:
        labels={}
        for arm in ('on','old','new'):
            for faint,name in [(False,'bright'),(True,'faint')]:
                ids=h.loc[a[arm]&(h.faint==faint),KEY]
                labels[arm+'_'+name]=set(frame.loc[frame[KEY].isin(ids),col])
        shared=set.intersection(*labels.values())
        result[tag]=set(frame.loc[frame[col].isin(shared),KEY])
        for k,key in enumerate(sorted(set.union(*labels.values()),key=str)):
            d=frame[frame[col].eq(key)]
            by_arm={}
            for arm in ('on','old','new'):
                for faint,name in [(False,'bright'),(True,'faint')]:
                    ids=h.loc[a[arm]&(h.faint==faint),KEY]
                    by_arm[arm+'_'+name]=d[KEY].isin(ids).groupby(d[KEY]).max().sum()
            ROWS['ngc_visits'].append(dict(axis=tag,rank=k,shared_all=int(key in shared),**by_arm))
    return result['scan']&result['night']

def ngc(m,d,v):
    h=m.t
    a=arms(h)
    same=exposure_sets(h,v,a)
    y=np.array([~h.faint,h.faint],float)
    ar=d['area']
    answers={}
    for k in ('matched1','target','old','new','side_old','side_new','shared_target','shared_old','shared_new'):
        use=h[KEY].isin(same).to_numpy() if k.startswith('shared_') else np.ones(len(h),bool)
        tag=k.split('_')[-1]
        if k=='matched1':w=g.balance(h,g.CENTER,[h.stratum])
        else:
            if tag=='target':r=a['on'].astype(float)
            elif k.startswith('side_'):r=a[tag].astype(float)
            else:r=a['on'].astype(float)-a[tag]*ar['on'][1]/ar[tag][1]
            w=y*(r*use)[None,:]
            if min(w.sum(axis=1))<=0:continue
            w/=w.sum(axis=1,keepdims=True)
        n=np.count_nonzero(w,axis=1)
        nb=np.count_nonzero(w*(~a['on'])[None,:],axis=1)
        if min(n)<5 or (tag in ('old','new') and min(nb)<5):continue
        answers[k]=w
    for before,after in [('old','new'),('shared_old','shared_new'),('side_old','side_new')]:
        if after in answers and before in answers:
            answers[after+'_minus_'+before]=answers[after]-answers[before]
    for k,w in answers.items():
        cross=sum(m.cross(*w))
        for ix,(arm,u) in enumerate(zip(('bright','faint','faint_minus_bright'),[*w,w[1]-w[0]])):
            total='_minus_' not in k
            row=m.row(u,family=3,external=total and ix<2,tol=(1. if ix<2 else .5),key=('ngc',k,arm))
            if total:
                mu=np.where(h.faint.to_numpy()[:,None],w[1]@m.y,w[0]@m.y)
                mid=u[:,None]*(m.y-mu)
                row.update(g.mat('sampling',mid.T@mid))
            row.update(xy('cross_BF',cross))
            ROWS['ngc_contrast'].append(dict(model=k,arm=arm,n_on=np.count_nonzero(u*a['on']),
                      n_off=np.count_nonzero(u*~a['on']),**row))

def local_controls(z,d,manifest):
    """Hold out both cluster definitions. No fitting or choice based on PM."""
    import pyarrow.parquet as pq
    import pyarrow.compute as pc
    import pyarrow as pa
    b=g.PS
    members=set(z.physical_id)|set(pd.read_parquet(ROOT/'arm_6.parquet',columns=[KEY])[KEY])
    h=g.load('private_cut_06.parquet',columns=COLUMNS+
           'component r obs_gi pointlike run runs spec competition reference_used ra_deg dec_deg'.split())
    h=h.loc[~h[KEY].isin(members)&~h.competition.fillna(True)&~h.reference_used.fillna(True)].copy()
    h=h[h.component.isin(z.component)].reset_index(drop=True)
    assert h.physical_id.is_unique
    def lookup(path,signature,columns):
        assert g.sha(path)==signature
        matches=[]
        ids=pa.array(h.physical_id.tolist())
        for batch in pq.ParquetFile(path).iter_batches(columns=columns,batch_size=65536,use_threads=False):
            a=batch.filter(pc.is_in(batch.column(0),value_set=ids))
            if len(a):matches.append(a.to_pandas(use_threads=False))
        return pd.concat(matches,ignore_index=True) if matches else pd.DataFrame(columns=columns)
    roles=lookup(b/'v2.24/private_roles.parquet','e76e174201b36f8a3484e23a85134a5ca2eeb6787463a1cbb2cb973081053531',
                 [KEY,'role','trained','spec','reserve'])
    master=b/'v2.26/solution.json'
    assert g.sha(master)=='cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24'
    meta=g.read(master)
    seen=set(lookup(b/'v2.26'/meta['index'],meta['sha'][meta['index']],[KEY])[KEY])
    seen.update(lookup(b/'v2.25/roles.parquet','af5d70e6dbc63d0e66b61362d4ac394454d75bd218ebf69f06d8176befbf5085',[KEY])[KEY])
    labels=roles.loc[~roles.trained.fillna(True)&~roles.reserve.fillna(True)&~roles[KEY].isin(seen)]
    path=b/'v2.28/gaia/private_gaia.parquet'
    gaia=lookup(path,g.read(path.with_suffix('.json'))['private_hash'],[KEY,'TgE','TgN'])
    for tag,used in [('Q_test',labels.loc[labels.spec&labels.role.eq('test'),KEY]),
                     ('held_galaxy',labels.loc[~labels.spec&labels.role.eq('galaxy'),KEY]),
                     ('Gaia_historical',gaia[KEY])]:
        t=h.loc[h[KEY].isin(used)].copy()
        if tag=='Q_test':t=t[t.pointlike]
        row=dict(sample=tag,n=len(t),first_run_in_common=t.run.isin(z.run).sum(),
                 networks=t.component.nunique(),window_radius_deg=list(g.fields())[6]['reach'])
        if len(t)>=5:
            M=Signed(t,d)
            w=np.full(len(t),1./len(t))
            if tag=='Gaia_historical':
                r=transport(t.ra.to_numpy(),t.dec.to_numpy(),M.c)
                M.y-=np.einsum('nij,nj->ni',r,gaia.set_index(KEY).loc[t[KEY],['TgE','TgN']].to_numpy())
            row.update(M.row(w,member=M.influence(w)))
            row.update(r_med=t.r.median(),gi_med=t.obs_gi.median(),**g.v2('median',np.median(M.y,axis=0)))
        ROWS['ngc_controls'].append(row)


def run():
    m=g.read(ROOT/'seal.json')
    assert m['design']==DSHA and m['parent']==g.PIN and m['source']==g.sha(g.SEAL)
    path=ROOT/'ngc_visits.parquet'
    assert g.read(path.with_suffix('.json'))['hash']==g.sha(path)
    v=pd.read_parquet(path)
    v['scan']=v.group.astype(str).str.rsplit(':',n=1).str[0]
    for key in (*IDS,'ngc'):
        z,d=field(key,m)
        if key=='ngc':
            layers={'bright':z[~z.faint],'faint':z[z.faint]}
        else:layers=g.layers(z)
        bundles=[]
        for layer,h in layers.items():
            base=dict(cluster=d['cluster'],layer=layer)
            p=Signed(h,d)
            support(base,h,d,v)
            blank(base,p,d['area'])
            bundles.append((base,p))
        for base,p in bundles:
            comparisons(base,p,d,key!='ngc')
        if key=='ngc':
            ngc(Signed(z,d),d,v)
            local_controls(z,d,m)
        print('scored',key,len(z),flush=True)
    assert sum(z['passed'] for z in ROWS['gates'] if z['layer'] in g.ANCHORS and z['side']=='old')==9
    g.PUBLIC=PUB
    g.save(PUB/'bins.json',dict(rows=ROWS.pop('bins')))
    g.save(PUB/'geometry.json',{k:r['meta'] for k,r in m['records'].items()})
    for name,rows in ROWS.items():
        assert pd.DataFrame(rows).select_dtypes('number').apply(np.isinf).sum().sum()==0
        g.emit(name,rows)
    g.save(ROOT/'readout.json',dict(code=g.sha(__file__),seal=g.sha(ROOT/'seal.json'),files=g.COUNTS))

if __name__=='__main__':
    run()
