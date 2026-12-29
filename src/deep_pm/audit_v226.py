"""Materialise a single scoped T index. Verify with a distinct process and archived formulae."""
from .group_v226 import *
from .catalogue_v226 import Research,mean_covariance
from .stellar_work_v222 import cov4
from .verifycluster_v224 import _weights
import sys,json,hashlib

def create():
    check()
    decision=read_summary(P/'decision.json')
    for name,hash0 in decision['inputs'].items():verified(P/(name+'.json'),hash0)
    locked_meta=read_summary(P/'lock.json')
    f=locked()
    pieces={}
    out=[];manifest={}
    def bind(p):
        k=str(p.relative_to(D))
        manifest[k]=digest(p)
        return k
    for name in ['decision','positions','lock','zero','error','coverage','test']:
        bind(P/(name+'.json'))
    for p in [D/'final_roles.parquet',D/'test_open.json',D/'cal.npz',D/'T_positions.json',D/'task.md']:
        bind(p)
    for p in NODE.glob('private_*.npy'):bind(p)
    for d in parts()+[HIST]:
        hist=d==HIST
        root=d/locked_meta['history'] if hist else solution(d)
        if hist:verified(root/'fits.json',locked_meta['histfit'])
        else:assert read_summary(root/'fits.json')==locked_meta['parts'][d.name]
        bind(root/'fits.json')
        spec={k:bind(root/(k+'.parquet')) for k in ['ground','influence','held','splits']}
        panel=d/('panel.parquet' if hist else 'visits.parquet')
        spec['panel']=bind(verified(panel,read_summary(P/'positions.json')['history']['panel'] if hist else read_summary(P/'positions.json')['parts'][d.name]['panel']))
        pieces[d.name]=spec
        v=pd.read_parquet(panel,columns=['detection_id','physical_id','component','kind'])
        g=readfit(root,'ground')
        cols='physical_id ra dec early nfit lever numeric'.split()
        flags=readfit(root,'influence')[['detection_id','e','n','de']]
        if hist:
            cols+=' use pointlike passes origin r'.split()
            flags['de']=np.hypot(flags.e,flags.n)
        sel=g[cols].copy()
        if not hist:
            sel=sel.merge(f[['physical_id','role','stage','pointlike','passes','origin','r','key_id']],on='physical_id',validate='one_to_one')
            sel['revised']=sel.key_id.lt(0)
        else:
            sel['stage']='history'
            sel['role']=sel.use
        v=v.merge(flags,on='detection_id',validate='one_to_one')
        assert len(v)==g.nfit.sum()
        v['supported']=v.de.gt(0)
        v['s']=v.supported&v.kind.eq('APO/r')
        v['l']=v.supported&~v.kind.eq('APO/r')
        by=v.groupby('physical_id',sort=False)
        meta=by.agg(count_visit=('detection_id','size'),component=('component','first'),local_count=('supported','sum'),
                      early_local=('s','sum'),late_local=('l','sum'))
        meta['member_sha']=by.detection_id.agg(lambda x:hashlib.sha256(json.dumps(sorted(map(str,x)),separators=(',',':')).encode()).hexdigest())
        sel=sel.join(meta,on='physical_id')
        assert (sel.nfit==sel.count_visit).all()
        sel['status']=np.select([sel.local_count.eq(0),sel.local_count.lt(sel.nfit)],['no_local','partial'],'processed')
        sel['error_available']=np.isfinite(sel.numeric)
        sel['group_warning']=True
        sel['dominant']=sel.lever>.8
        sel['part']=d.name
        out.append(sel.drop(columns=['key_id','use'],errors='ignore'))
    ix=pd.concat(out,ignore_index=True)
    assert ix.physical_id.is_unique and len(ix)==len(f)+len(out[-1])
    assert not decision['applied']
    pack(ix,D/'research.parquet')
    index=bind(D/'research.parquet')
    ticket=dict(method='T',epoch=2015.5,frame='ICRS',W=decision['W'],E=decision['E'],applied=False,z=decision['z'],
        index=index,domain='signed scoped study + historical replay, no parent fallback',
        axes=['alpha* mas','pmra mas/yr','delta mas','pmdec mas/yr'],zero_variance_included=False,
        parent={p:digest(B/p) for p in ['v2.12/release.json','v2.23/release.json','v2.25/ledger.json']},
        scope=ix.groupby(['part','status']).size().to_dict(),rows=len(ix),files=pieces,sha=manifest)
    save_json(D/'solution.json',clean(ticket))
    (D/'solution.sha256').write_text(digest(D/'solution.json')+'\n')
    trace('scoped catalogue',len(ix),ix.status.value_counts())

from .stellar_groups_v219 import _cluster_sample
def verify():
    base()
    cat=Research(D/'solution.json')
    result=dict(solution=digest(D/'solution.json'),rows=len(cat.index))
    for key,h in cat.meta['parent'].items():verified(B/key,h)
    for key in cat.meta['sha']:cat.bound(key)
    f=locked()
    assert cat.meta['W']=='W0' and cat.meta['E']=='repeat' and not cat.meta['applied']
    assert cat.query(physical_id='ABSENT_v226').status.iat[0]=='not_processed'
    wrap=cat.query(bounds=(358.,2.,-90,90))
    assert np.all((wrap.ra>=358)|(wrap.ra<2)) and (wrap.ra>=358).any() and (wrap.ra<2).any()
    result['wrap']=len(wrap)
    q=pd.concat([f[(f.r>=22)&(f.stage=='test')&(f.key_id>=0)&(f.sdss_runs>=2)&(f.nsc_nights>=2)].head(1),
                 f[f.key_id<0].head(1)])
    assert len(q)==2
    law=read_summary(P/'error.json')['law']
    with Catalogue(W/'release.json') as master:
        assert len(master.fileset)==33
        for file,meta in zip(master.fileset,master.meta['partitions']):
            assert read_summary(file.with_suffix('.json'))==meta
        origin=master.details(q.assign(status='finite'))
        orig=visits(master,origin)
    def rebuild(g,coef=None):
        k=int(g.component.iat[0]);m=prod.CTX[1][k]
        raw,t,c,j,noise,p=fit.apply(g,m,prod.CTX[2])
        # Independent Rodrigues formula for parallel transport from each corner.
        keys,nodes,_=CACHE[k]
        a=grid.sky_basis(g.ra_deg.values,g.dec_deg.values)
        z=np.zeros((len(g),49,2))
        for ident,w in grid.corners(g.ra_deg.values,g.dec_deg.values,g.gi0.to_numpy(int)):
            b=grid.nodes(ident)
            val=nodes[np.searchsorted(keys,ident)]
            vec=val@b[:,1:]
            axis=np.cross(b[:,0],a[:,0])[:,None,:]
            v=vec+np.cross(axis,vec)+np.cross(axis,np.cross(axis,vec))/(1+(a[:,0]*b[:,0]).sum(1)[:,None,None])
            z+=w[:,None,None]*(v@a[:,1:].transpose(0,2,1))
        sd=g.survey.eq('SDSS').values
        assert sd.any() and not sd.all()
        np.testing.assert_allclose(z,field(k,g)[0],atol=1.e-6)
        local=(j@z[:,0,:,None])[...,0]
        n0=m[3][g.gi0.to_numpy(int)]+noise
        u=z[:,1:]@j.transpose(0,2,1)
        for x in (u,local):
            np.testing.assert_array_equal(x,np.where(sd.reshape(len(g),*([1]*(x.ndim-1))),x,0)+np.where(sd.reshape(len(g),*([1]*(x.ndim-1))),0,x))
        cnew=calibrate(c,j,g.kind.to_numpy(),law)
        args=(raw-local,t,cnew if coef else c,j,n0+u,p)
        model=fit_vector_motion(*args[:3],2015.5)
        parts0,draw,motion=cov4(model,m,n0+u,p,cnew,sd)
        return args,m[0],sd,z,parts0,draw,motion
    for tag,pid in zip(('dark','amended'),q.physical_id):
        x=cat.query(physical_id=pid).iloc[0]
        a=cat.members(pid)
        o=orig[orig.physical_id==pid].set_index('detection_id').loc[a.detection_id]
        for key in 'ra_deg dec_deg observation_time sigma_east_mas sigma_north_mas'.split():
            np.testing.assert_array_equal(a[key],o[key])
        args,center,sd,z,parts0,draw,mu=rebuild(a)
        v=parts0.sum(0)
        np.testing.assert_allclose(mu,[x.pmra,x.pmdec],atol=1e-5)
        np.testing.assert_allclose(z[:,0],a[['e','n']],atol=1e-6)
        np.testing.assert_allclose(v,np.reshape(x['cov'],(4,4)),rtol=1e-5,atol=1e-5)
        np.testing.assert_allclose(draw-draw.mean(0),np.reshape(x.response,(48,4)),rtol=1e-5,atol=1e-5)
        g=readfit(SOL/x.part,'ground').set_index('physical_id').loc[pid]
        parent=origin[origin.physical_id==pid].iloc[0]
        d=abs(g[['jE','jN']].to_numpy(float)-[parent.native_e,parent.native_n])
        assert d.max()<1e-5,d
        result[tag]=dict(early=sum(sd),late=sum(~sd),delta_J=d.max(),
             delta_T=abs(np.asarray(mu)-[x.pmra,x.pmdec]).max(),V=abs(v.ravel()-x['cov']).max())
        if tag=='dark':
            night=a.night.astype(str).to_numpy()
            night[sd]=[k.rsplit(':',1)[0] for k in a.group[sd]]
            h,_=pattern(sd,night,args[1],pid)
            assert not set(night[h])&set(night[~h])
            u1,u2=[partial(args,center,r) for r in (h,~h)]
            s=readfit(SOL/x.part,'splits')
            u=s[(s.physical_id==pid)&(s.method=='both')].iloc[0]
            np.testing.assert_allclose(u1[0]-u2[0],[u.de,u.dn],atol=1e-5)
            op=u1[1]-u2[1]
            shared=np.einsum('pna,nda->pd',op,args[4])
            ph=np.einsum('pna,nab->pb',op,args[5])
            ref=np.cov(shared)+ph@ph.T
            for i in [u1,u2]:ref+=sandwich(i[1],args[2]/i[2][:,None,None])
            np.testing.assert_allclose(ref,[[u.ve,u.en],[u.en,u.vn]],atol=1.e-5)
            result['split_v']=abs(ref[0,0]-u.ve)
    trace('reconstructed')
    ca=readfit(DEV/'candidate','ground')
    ba=readfit(DEV/'baseline','ground')
    pid=ca.physical_id[abs(ca.E-ba.E)>1e-5].iat[0]
    a=cat.members(pid)
    state=rebuild(a,True)[-1]
    dif=abs(state-ca.set_index('physical_id').loc[pid,['E','N']].to_numpy(float))
    assert dif.max()<1e-5
    result['W1']=dif.max()
    test=read_summary(P/'test.json')
    astro=joinpm(f[f['sample'].isin(['test','control'])&f.pointlike])
    c=astro.merge(pd.read_parquet(D/'control_weights.parquet'),on='physical_id')
    z=[]
    for k in ('E','N'):
        t=c.sort_values(k)
        z.append(t.loc[t.wt.cumsum()>=t.wt.sum()/2,k].iat[0])
    np.testing.assert_allclose(z,cat.meta['z'],atol=1.e-7)
    for mag in [21,22]:
        a=astro[astro.mag.eq(mag)&astro['sample'].eq('test')]
        np.testing.assert_allclose(centres(pm(a)),test['summary'][f'test/{mag}/point']['T']['median'],atol=1.e-7)
        g=a.groupby('cell')[['E','N']].median()
        pix=a.cell.value_counts().index[0]
        r=np.array(read_summary(P/'spatial.json')['summary'][f'test/{mag}']['values'])
        np.testing.assert_allclose(g.loc[pix],r[r[:,0]==pix,3:5][0],atol=1e-7)
    result['zero']=z
    aa=readfit(HIST/cat.meta['files']['history']['ground'].split('/')[1],'ground')
    b=aa[aa.use=='cluster'].copy()
    m=pd.read_parquet(W/'private_cluster_check.parquet').set_index('physical_id').loc[b.physical_id]
    for name in ['stratum','on','faint']:b[name]=m[name].values
    report=read_summary(P/'cluster.json')
    for key,method in [('matched1','matched'),('background1','background'),('side','raw')]:
        t,bl,fa=_cluster_sample(b if key!='side' else b[~b.on].assign(on=True),method)
        op=np.array([bl,fa,fa-bl])
        np.testing.assert_allclose(op@pm(t),report[key]['motion'],atol=1e-7)
        np.testing.assert_allclose(sum(mean_covariance(t,op[-1])),report[key]['conditional']['full'][2],atol=1e-6)
    ex=read_summary(D/'example_stars22.json')
    t=f[f.stage.eq('stars')&f.mag.eq(22)&f.origin.eq(ex['name'])]
    g=joinpm(t)
    a,b=mean_covariance(g,np.ones(len(g))/len(g))
    np.testing.assert_allclose(ex['motion'][1:5],np.r_[pm(g).mean(0),np.sqrt(np.diag(a+b))],atol=1e-6)
    result['field']=dict(n=len(g),se=np.sqrt(np.diag(a+b)))
    result['files']=len(cat.meta['sha'])
    result['joint']=len(f)
    result['check']='passed'
    seal('audit',result)
    trace('verified')
if __name__=='__main__':
    from .precision_v226 import accounting
    from .checks_v226 import check_parts
    {'create':create,'verify':verify,'detail':accounting,'checks':check_parts}[sys.argv[1]]()
