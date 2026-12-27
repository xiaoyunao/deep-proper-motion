"""Pure numerical checks. SQL tests stay entirely in memory."""
import numpy as np
import pandas as pd
import pytest
from deep_pm import accept_quality_v223 as q


def test_leave_groups():
    rng=np.random.default_rng(78)
    for n in [21,256,525]:
        for p in [.5,.68,.9]:
            c=rng.integers(0,6,n)
            a=rng.normal(size=n)
            got=q.deleted_quantile(a,c,np.bincount(c),p)
            np.testing.assert_allclose(got,[np.quantile(a[c!=j],p) for j in range(max(c)+1)])


def test_covariance():
    e=np.tile([.9,-.9],(20,1))
    a=np.ones(len(e))
    r=q.errors(e,a,.9*a,a)
    assert r['axis'][0][0][0]==20 and r['ellipse'][1][0]==0
    assert q.errors(e,a,1.1*a,a)['excluded']==20
    assert q.wilson(0,50)[4]>0


def sample(n=1280):
    r=np.random.default_rng(55)
    a=np.arange(n)
    return pd.DataFrame(dict(physical_id=a.astype(str),mode=np.where(a%7==0,q.MODES[1],q.MODES[0]),
            status='finite',scan_zone=3,ra_deg=0.1*r.normal(size=n)+a%10*5,
            dec_deg=20.+r.normal(size=n),pm_e=r.normal(size=n),pm_n=r.normal(size=n),
            r=r.uniform(16,23.5,n),obs_gi=r.random(n),ve=1.,cen=0.,vn=1.,ind_e=.9,ind_n=.9,
            component=0,sdss_runs=a%3+1,nsc_nights=a%5+1,span_years=11.,run=a%55,night=a%71,
            competition=False,pointlike=True,high_quality=a%2==0,loose=True,
            dominant_group='SDSS:1',held=a%12==1,k=2,cam='DECam',edge=False,
            holdout_reference=a%12==1,reference_used=False,reference_count=1,
            nfit=14,maximum_group_leverage=.6,passes=127))


def test_memory_join():
    duckdb=pytest.importorskip('duckdb')
    hp=pytest.importorskip('healpy')
    with duckdb.connect() as db:
        ix=sample()
        s=ix[['physical_id','r','mode']].copy()
        s['q']=s.physical_id
        s['reference_r']=s.r
        s['valid']=True
        s['external']=s.physical_id
        for axis in ['pm_e','pm_n']:
            s[axis]=np.arange(len(s))+42.
            s['xiao_'+axis]=ix[axis]*1.2
            s['nsc_'+axis]=ix[axis]*2.
        a=pd.DataFrame(dict(physical_id=['0'],role=['train'],night_test=[False],cell_test=[False],
                               var_ri=.01,var_gi=.04,cov_ri_gi=0.,supported=True,kind='DECam/g'))
        g=ix[['physical_id']].iloc[1:].copy()
        g['kind']='DECam/g'
        g['sec_z']=1.1
        g['primary_instrument']='DECam'

        class Stub:
            def read_parquet(self,x):
                return db.from_df(ix if isinstance(x,list) else x)
            def execute(self,stmt):
                if stmt.startswith('copy ('):
                    stmt='create temp table qa as '+stmt.split('copy (',1)[1].split(')\n       to')[0]
                return db.execute(stmt)
            def sql(self,stmt):return db.sql(stmt.replace("read_parquet('qa')","qa"))
            def table(self,x):return db.table(x)
        o=q.project(Stub(),ix,dict(spectra=s,identities=g,geometry=g,training=a),'qa')
        assert o['train']==1 and o['overlap']==0
        f=q.read_panel(Stub(),'qa','spec')
        assert f.pm_e.max()<10 and len(f)==len(s)
        h=q.contrasts(f)
        assert np.isclose(h[0]['raw']['gain'],100/6)
        q.matched(f)
        q.layered(f,'test')
        q.hists(f)
        q.fields(f)
        from deep_pm import accept_qsafe_v223 as safe
        from pathlib import Path
        class Partition(Stub):
            def read_parquet(self,x):
                if isinstance(x,str):
                    if x=='labels':return db.sql('select * from labels0')
                    if x=='part':return db.sql('select * from part0')
                return db.from_df(x)
            def execute(self,stmt):
                if stmt.startswith('copy labels'):
                    assert "to 'v2.23/private_quality_parts/labels.part'" in stmt
                    return db.execute('create temp table labels0 as select * from labels')
                return super().execute(stmt)
        target=Path('v2.23/private_quality_parts/labels.part')
        for tab in ('labels','admission','val','tr'):db.execute(f'drop table {tab}')
        for tab in ('spectra','identities','geometry','training','ix'):db.execute(f'drop view {tab}')
        db.execute('alter table qa rename to oldqa')
        meta=safe.labels(Partition(),dict(spectra=s,identities=g,geometry=g,training=a),target)
        assert meta==o
        db.execute('drop table labels')
        db.register('part0',ix)
        safe.project_part(Partition(),'part','labels','out')
        assert db.sql('select count(*) from (select * from oldqa except all select * from qa)').fetchone()[0]==0
        assert db.sql('select count(*) from qa').fetchone()[0]==len(s)


def test_external_and_cold_replay():
    import duckdb
    from deep_pm import accept_external_v223 as e,accept_qcheck_v223 as cold
    f=sample(3000)
    f['sky16']=f.index%36
    f['sky32']=f.index%41
    f['nfit']=10
    f['confirmed']=f.index%3==0
    f['trained']=~f.confirmed
    f['spec']=True
    a=pd.DataFrame(dict(ground_id=f.physical_id,matched=True,shifted=False,mode=f['mode'],
            r=f.r,other_e=3.,other_n=.2,error_e=.5,error_n=.5,source_flag='test'))
    a.loc[:3,'matched']=False
    a.loc[:3,'ground_id']=None
    v=e.transfer(a,f[e_columns()].set_index('physical_id'),[])
    assert v['matched']==len(a)-4
    assert v['overlap']['21']['both']['median'][0]<-2
    assert v['overlap']['21']['both']['n']==v['overlap']['21']['external']['n']
    t=f[f['mode'].eq(q.MODES[0])&f.confirmed]
    table=dict(confirm_multi=len(t),confirmations={k:q.diag(t[e.bin_index(t.r)==i]) for i,k in enumerate(q.MAG)})
    with duckdb.connect() as db:
        db.register('frozen',f)
        db.register('confirmation',f.loc[f.confirmed,['physical_id']])
        recovered=cold.derive(db,q.clean(table))
        assert recovered['confirmed']==len(t)


def e_columns():
    return 'physical_id pm_e pm_n ve vn cen mode r scan_zone sky16 sky32 run night nfit sdss_runs high_quality'.split()


def test_signed_group_response_and_single_scan():
    from deep_pm import accept_external_v223 as e
    # Parallel tangent vectors at a coincident centre. Common draws add once;
    # independent terms contract by 1/N and alternating signs must cancel.
    g=pd.DataFrame(dict(role='QSO',origin='cap',ra=35.,dec=12.,r=21.4,runs=1,index_id=np.arange(10)))
    x=dict(state=np.tile([1,1,4.,-3.],(10,1)),response=np.zeros((10,48,4)),cov=np.zeros((10,4,4,4)),
           pred=np.full((10,12),np.nan),halves=np.full((10,6),np.nan))
    x['response'][:,:,1]=np.linspace(0,1,48)
    variance=np.var(x['response'][0,:,1],ddof=1)
    x['cov'][:,2,1,1]=variance
    x['cov'][:,0,1,1]=10.
    t=e.aperture(g,x)['QSO21']['point']
    np.testing.assert_allclose(t,[4,-3,25,0.,1.,variance**.5,(1+variance)**.5,5.])
    x['response'][::2]*=-1.
    r=e.aperture(g,x)['QSO21']['point']
    assert abs(r[5])<1.e-12 and r[6]==1.
    hold=e.repeat(g,x)
    assert hold['run']['one_dropped']==len(g) and hold['run']['available'][0]==0


def test_complete_case_missing_keys():
    from deep_pm.accept_qsafe_v223 import complete_case
    x=np.c_[np.linspace(1,12,12),np.arange(12)]
    night=np.r_[np.nan,np.arange(11)]
    g={'sky16':np.arange(12),'night':night,'run':np.arange(12)}
    result=complete_case(x,None,g)
    np.testing.assert_allclose(result['value'],np.median(x,axis=0))
    assert 'envelope' not in result and result['night']['missing']==1
    assert result['available']['n']==11 and 'envelope' in result['available']
    np.testing.assert_allclose(result['available']['value'],np.median(x[1:],axis=0))



def test_nsc_two_epoch_receipt_preserves_misses():
    from deep_pm.accept_nsc2_v223 import stats
    z=pd.DataFrame(dict(nsc_pm_e=[1002.,0.,30.],nsc_pm_n=[0.,999.,40.],
                        nsc_se_e=2.,nsc_se_n=.2,deltamjd=[1.,np.nan,100.],ndet=[2.,np.nan,10.]))
    a=stats(z)
    assert a['n']==3 and a['archive']==2 and a['two']==1
    assert a['special']==1 and a['over1000_under10d']==1
    assert a['pm'][1]==999.
    assert a['displacement_mas'][1]==pytest.approx((1002.+50.*100)/2/365.25)
    z['deltamjd']=np.nan
    b=stats(z)
    assert b['archive']==0 and b['ndet'] is None and a['pm']==b['pm']

