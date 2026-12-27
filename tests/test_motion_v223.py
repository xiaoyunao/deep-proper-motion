"""Held opportunity tests use synthetic identifiers only."""
import duckdb
import numpy as np
import pandas as pd
import pytest
from deep_pm import accept_motion_v223 as m


def test_floor_epoch_and_tie():
    with duckdb.connect() as db:
        db.execute("""create schema ev; create schema amended;
          create table ev.edges as
          select 'decam' instrument,* from (values
          ('A','actual',51544.5,'SDSS','1','a',2,'gaia_holdout'),
          ('A','actual',51544.5,'SDSS','1','a2',11,'gaia_holdout'),
          ('A','actual',51910.,'NSC','2','b',3,'gaia_holdout'),
          ('A','actual',52275.,'NSC','3','c',4,'gaia_holdout'),
          ('A','actual',56000.,'NSC','4','d',4,'gaia_holdout'),
          ('A','actual',56000.,'NSC','4','e',11,'gaia_holdout'),
          ('A','shifted',56000.,'NSC','4','e',11,'gaia_holdout'))
          q(seed,trial,observation_time,survey,exposure_id,detection_id,chi2_pred,route);
          create table ev.owners as
            select * from (values ('a','before'),('b','fixed'),('c','fixed')) q(id,physical_id);
          create table amended.adopted_members as select 'a' id, 'fixed' physical_id""")
        got=m.rank_members(db)
        x=got[got.trial=='actual'].iloc[0]
        assert x.years==3 and x.possible_hits==x.hits==3 and x.scans==1
        assert got.loc[got.trial=='shifted','ground_id'].isna().all()
        db.execute("""create table amended.rows as
             select 'fixed' physical_id,['route:gaia_seed','route:tracklet'] lineage""")
        db.execute("""create table test as
          select 'fixed' physical_id,-1 key_id,'finite' status,'joint_multi_epoch' AS mode,
                 20.0 pm_e,10.0 pm_n,true main_joint,true high_quality,false competition,
                 1.2 reduced_mahalanobis,1 sdss_runs""")
        class View:
            def read_parquet(self,path):return db.table('test')
            execute=db.execute
            sql=db.sql
        db.register('frozen_dr3',pd.DataFrame({'seed':['A']}))
        assert db.sql("select count(*) from unique_visit semi join frozen_dr3 using(seed) where trial='actual'").fetchone()==(3,)
        a=m.states(View(),'unused',registered=True)
        assert a.route.tolist()==['mixed']


def test_classifier():
    n=8
    data=pd.DataFrame(dict(ground_id=['x']*n,pm_e=50.,pm_n=0.,j_e=60.,j_n=0.,
                           speed=50.,surveys=2,years=3,surveys_found=2,years_found=3,
                           possible_hits=5,hits=4,second=1,status='finite',main_joint=True,
                           high_quality=True))
    data.loc[1,'second']=4
    data.loc[2,'hits']=3
    data.loc[3,'years']=2
    data.loc[4,'j_n']=.01
    data.loc[5,'status']='no_solution'
    data.loc[6,'high_quality']=False
    data.loc[7,['speed','pm_e','j_e']]=[100,100,115]
    x=m.classify(data)
    assert x.pass_J.tolist()==[True,False,False,False,False,False,True,True]
    assert x.pass_high.sum()==2
    assert m.proportion(0,25)['interval'][1] == pytest.approx(.13319,abs=.0001)
    assert m.proportion(0,0)['rate'] is None
    with pytest.raises(ValueError):
        m.proportion(1,0)


def test_missing_rows_stay_in_denominator():
    z=pd.DataFrame(dict(seed=['present'],trial=['actual'],surveys=[2],years=[3],hits=[5],
                        second=[np.nan],surveys_found=[2],years_found=[3],possible_hits=[5],
                        scans=[1],ground_id=['K'],first_run=['x'],late_mjd=[50000],late_instrument=['decam']))
    held=pd.DataFrame(dict(physical_id=['present','missing'],old=[True,False],pre=[True,False],
                           speed=60.,pm_e=60.,pm_n=0.,native=[True,False],opportunity=[True,False],
                           phot_g_mean_mag=17.,density=1e5,ra_deg=360.,dec_deg=0.,span=10.,
                           pm_difference=[3.,np.nan],band=m.BANDS[0])).set_index('physical_id')
    j=pd.DataFrame(dict(ground_id=['K'],j_e=[63.],j_n=0.,status='finite',main_joint=True,
                         revised=False,competition=False,high_quality=True,route='ordinary'))
    scored=m.score(held,z,j,'actual')
    q=m.tabulate(scored)
    assert q['totals']['all']['j']['n']==2
    assert q['totals']['opportunity']['j']['n']==1
    assert q['totals']['all']['j']['rate']==.5
    assert q['totals']['all']['reasons']['not_searchable']==1

def test_held_rank_and_population(monkeypatch):
    a='DR3:7'
    keys=dict(physical_id=[a],opportunity=True,possible_hits=4)
    counts=dict(surveys=2,years=3,hits=4,second=np.nan,surveys_found=2,years_found=3,ground_id='J')
    el=pd.DataFrame(dict(**keys,n=4,surveys=2,comps=1,years=3,native=True)).set_index('physical_id')
    one=pd.DataFrame(dict(**keys,**counts,recovered=True,speed=100.,pm_e=100.,pm_n=0.,
                          density=1e5,ra_deg=1.,dec_deg=1.,span=18.,phot_g_mean_mag=17.,pm_difference=1.))
    held=pd.concat([one.assign(stage='adopted'),one.assign(stage='old')])
    hit=pd.DataFrame(dict(**counts,seed=[a],possible_hits=4,trial='actual',scans=1,first_run='A',late_mjd=55000))
    monkeypatch.setattr(m.pd,'read_parquet',lambda name: {'held':held,'eligible':el}[name])
    monkeypatch.setattr(m,'read_summary',lambda _:dict(rows=[
        dict(stage=stage,condition=scope,dimension='speed_bin',recovery=dict(k=int(n),n=int(n)))
        for stage in ('adopted','old') for scope in ('opportunity','native')
        for n in (False,True,False,False)]))
    records=m.opportunity(dict(native=None,held='held',eligible='eligible'),hit)
    assert records.native.all()
    halo=pd.concat([hit,hit.assign(seed='DR3:14')])
    assert m.opportunity(dict(native=None,held='held',eligible='eligible'),halo).index.tolist()==[a]
    hit.loc[0,'hits']=3
    with pytest.raises(ValueError,match='hit replay'):
        m.opportunity(dict(native=None,held='held',eligible='eligible'),hit)

def test_cold_read_replays_revised_vectors():
    from deep_pm.accept_mcheck_v223 import derive
    a=pd.DataFrame(dict(physical_id=['A','B','C','D','E'],stage='adopted',
        ground_id=['A','B','C',None,'E'],speed=[50,100,300,1000,2000],
        surveys=[2,2,2,0,2],years=[3,3,3,0,3],surveys_found=2,years_found=3,
        possible_hits=5,hits=4,second=1,recovered=True))
    a['pm_e']=a.speed
    a['pm_n']=0.
    q=a[['physical_id','ground_id','speed']].assign(opportunity=a.years==3,native=a.years==3,
           old=True,error=[10.,15.,89.,np.nan,301.],pass_J=[True,True,False,False,False],
           pass_high=False)
    e=a[['physical_id']].assign(n=5,surveys=2,comps=1,years=3)
    s=pd.DataFrame(dict(physical_id=['B','C'],pm_e=[115.,389.],pm_n=0.))
    cold=derive(q,a,e,s)
    assert cold==dict(held=5,searchable=4,native=4,direct_revised=2,direct_revised_pass=1,
                      bins=[[1,1,1,0],[1,1,1,0],[1,1,0,0],[1,1,0,0]])
    s.loc[0,'pm_e']=114.
    with pytest.raises(ValueError,match='vectors'):
        derive(q,a,e,s)

def test_recovery_intervals_require_all_three_keys():
    n=120
    i=np.arange(n)
    a=pd.DataFrame(dict(ground_id=i,pre=False,old=i%7==0,status='finite',pm_e=50.,pm_n=0.,
                        speed=50.,surveys=2,years=3,surveys_found=2,years_found=3,possible_hits=5,hits=5,
                        second=0.,j_e=np.where(i%9==0,50.,79.),j_n=0.,main_joint=True,high_quality=True,
                        route='ordinary',revised=False,competition=False,
                        first_run=i//4,late_night=i//5,sky=i//7))
    q=m.movement(m.classify(a))
    assert q['first_run']['groups']==30 and q['late_night']['groups']==24
    for key in ['rate','paired']:
        intervals=[q[z][key+'_95'] for z in ('first_run','late_night','sky')]
        assert q[key+'_envelope_95']==[min(z[0] for z in intervals),max(z[1] for z in intervals)]
    a['first_run']=1
    assert 'rate_envelope_95' not in m.movement(a)
    a['first_run']=np.where(i==0,np.nan,i//4)
    assert 'paired_envelope_95' not in m.movement(a)
