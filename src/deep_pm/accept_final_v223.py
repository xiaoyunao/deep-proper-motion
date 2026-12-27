"""Bind the accepted J observations to private quality views and independently replay them."""
import os, sys, time, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd

from .catalogue_v223 import Catalogue, J, AMEND, RELEASE, verified, digest, read_summary
from .accept_verify_v223 import state
from .release_p0_v219 import key,audit_cov
from .accept_index_v223 import save
from .unified_model_v212 import clean

def parity(data):
    q=data[data.status=='finite']
    for name,cmp in [('ra_deg','native_ra'),('dec_deg','native_dec'),('pm_e','native_e'),('pm_n','native_n'),('reference_epoch','native_epoch')]:
        np.testing.assert_allclose(data[name].astype(float),data[cmp].astype(float),rtol=0,atol=0,equal_nan=True)
    assert q.reference_sha.notna().all()
    cv=np.stack(q.cov4)
    err,n=audit_cov(q)
    np.testing.assert_array_equal(cv[:,[5,15,7]],q[['ve','vn','cen']].values)
    assert (abs(cv[:,13]-cv[:,7]) <= 1.e-10 * np.sqrt(cv[:,5]*cv[:,15])).all()
    mask=(q.r.lt(23.5).fillna(False).astype(int)+
          2*q.sdss_native_types.map(lambda t:t is not None and list(t)==[6]).astype(int)+
          4*q.star.ge(.8).fillna(False).astype(int)+8*q.competition.eq(False).fillna(False).astype(int)+
          16*q.reference_used.eq(False).astype(int)+32*q.span_years.ge(10).fillna(False).astype(int)+
          64*(err<=10).all(1).astype(int))
    np.testing.assert_array_equal(mask,q.passes)
    seen=set()
    for t in q.itertuples():
        assert key(t.ids)==t.physical_id and key(t.fit_ids)==t.fit_member_sha
        assert len(t.groups)==len(t.fit_ids)==len(set(t.fit_ids))
        assert set(t.fit_ids).issubset(t.ids) and not seen.intersection(t.ids)
        seen.update(t.ids)
    return dict(rows=len(data),pm=len(q),cov_nonzero=n,distinct_members=len(seen),
                components=sorted(q.component.unique()),revised=int((q.key_id<0).sum()),
                edges=int(q.edge.sum()),two=int(q['mode'].eq('joint_two_epoch').sum()),
                selection=int(q.high_quality.sum()),multi=int(q.primary_sample.sum()),
                ordered=hashlib.sha256(str([(t.physical_id,list(t.fit_ids),list(t.groups)) for t in q.itertuples()]).encode()).hexdigest())

def manifest(b):
    d=b/'v2.23'
    identity=read_summary(d/'receipts/identity.json')
    binding=read_summary(verified(d/'private_dependencies.json',identity['binding']))
    files=binding['files']
    assert state(b,files)==binding['stat']
    parts=read_summary(d/'receipts/index.json')['parts']
    m=read_summary(d/'receipts/maps.json')
    n={q['kind']:q for q in m['flow']}
    assert n['multi']['n']==262680024 and n['two']['n']==8054232
    allrows=np.array([q['n'] for q in parts]).sum(axis=0)
    assert sum(q['n'] for q in m['status'])==allrows[0]==902921192
    assert sum(q['known'] for q in m['status'])==552869997
    assert sum(q['n'] for q in m['status'] if q['scan_zone']==3)==739747331
    assert sum(q['n'] for q in m['status'] if q['scan_zone']==3 and q['status']=='finite')==445209089
    assert n['multi']['hq']==allrows[7]
    assert n['multi']['training']+n['two']['training']==31512339
    assert n['multi']['nheld']+n['two']['nheld']==13509188
    cov=read_summary(d/'receipts/verification.json')
    assert cov['n']==allrows[4] and cov['max_asymmetry']<=1.e-10
    assert files[J+'/private_state_manifest.json']==cov['sha']
    q=read_summary(d/'quality_join.json')
    for product in ['qso','held']:
        assert read_summary(d/f'quality_{product}.json')['inputs']==q['inputs']
    assert digest(d/'private_quality_frozen.parquet')==q['sha']
    assert q['inputs']['master']==RELEASE and q['inputs']['index_signature']==files['v2.23/receipts/index.json']
    for role,rel in [('identities','v2.12/private_result.parquet'),('geometry','v2.12/private_confirm.parquet'),
                     ('training','v2.9/private_pilot.parquet'),('spectra',AMEND+'/science/private_spectra.parquet')]:
        expected=q['inputs'][role]
        assert files.get(rel,expected)==expected
        files[rel]=expected
    mot=read_summary(d/'receipts/motion.json')['signed']
    for role,rel in [('held',AMEND+'/science/private_held_dr3.parquet'),('eligible','v2.9/private_eligible.parquet')]:
        files[rel]=mot[role]
    assert digest(d/'sky_catalogue.parquet')==read_summary(d/'receipts/cameras.json')['map']
    for p in ['sky_catalogue.parquet','receipts/cameras.json','receipts/conditions.csv.gz','receipts/verification.json','external_index.json','private_external_j.parquet','sky.parquet','quality_qso.json','quality_held.json','quality_join.json','external.json',
              'private_dependencies.json','private_quality_frozen.parquet','private_cluster_check.parquet',
              'private_cluster_response.npy','private_motion.parquet','private_motion_audit.parquet',
              'private_motion_visits.parquet','receipts/area.json','receipts/area.csv.gz','receipts/cluster.json',
              'receipts/motion.json','receipts/maps.json','receipts/identity.json','receipts/sky.csv.gz']:
        files['v2.23/'+p]=digest(d/p)
    meta=dict(version='2.23',production='2.12',decision='2.22/8bb48aa',entry='deep_pm.catalogue_v223.Catalogue',model='J/W/E0',parent=RELEASE,
              status='signed J; conditional errors; spatial and absolute limits in acceptance report',
              key='physical_id',position='ICRS degrees at reference_epoch, finite solutions J2015.5',
              motion='pm_e=pmra=mu_alpha*,pm_n=pmdec=mu_delta mas/yr',cov4='E,mu_alpha*,N,mu_delta row major',
              counts=allrows.tolist(),hq=n['multi']['hq'],loose=n['multi']['loose_n'],files=files,partitions=parts,
              checks={'identity':identity,'point':'unchanged','full_covariance':J+'/delta','synchronized':J+'/reference'},
              selection='primary_sample and passes=127',bitorder=['r','SDSS_6','NSC_0.8','isolated','nontraining','span10','sigma10'])
    path=d/'release.json'
    if path.exists():
        assert read_summary(path)==meta
    else:save(path,meta)
    sig=path.with_suffix('.sha256')
    if sig.exists():assert sig.read_text().strip()==digest(path)
    else:sig.write_text(digest(path)+'\n')
    print('bound',len(files),allrows,n['multi']['loose_n'],flush=True)

def examples(c):
    d=c.b/'v2.23'
    p=d/'private_queries.json'
    db=c.db
    if not p.exists():
        cases=['high_quality','edge and primary_sample','mode=\'joint_two_epoch\' and main_joint',"status<>'finite'",
            'sdss_runs=1 and primary_sample','sdss_runs>1 and primary_sample','n_core>0 and k=0','primary_sample and obs_gi is null',
            'span_years<1 and status=\'finite\'','star is null','held','primary_sample and competition',
            'primary_sample and reference_used']+['component='+str(i) for i in range(4)]
        db.read_parquet(str(c.fileset[0])).create_view('first')
        # First committed staged bucket, then search all only where necessary.
        ids={}
        for where in cases:
            row=db.sql('select physical_id,0 from first where '+where+' limit 1').fetchone()
            if row is None:row=db.sql('select physical_id,if(key_id<0,32,hash(origin)%32) from catalogue where '+where+' limit 1').fetchone()
            if row:ids[where]=list(row)
        ids['amended']=[db.read_parquet(str(c.fileset[32])).filter('pm_e*pm_e+pm_n*pm_n>10000').project('physical_id').limit(1).fetchone()[0],32]
        for keyname,ordering in [('dense','desc'),('sparse','asc')]:
            coord=db.sql('select cell from sky where nhq>=5 order by nprim '+ordering+',cell limit 1').fetchone()[0]
            from .accept_maps_v223 import CELL
            v=db.sql('select physical_id,if(key_id<0,32,hash(origin)%32) from catalogue where high_quality and '+CELL+'='+str(coord)+' limit 1').fetchone()
            ids[keyname]=list(v)
        save(p,ids)
    ids=list(read_summary(p).values())
    wanted=sorted(set(k for k,_ in ids))
    files=[str(c.fileset[i]) for i in sorted(set(i for _,i in ids))]
    db.read_parquet(files).create_view('selected_parts')
    db.register('ids223',pd.DataFrame({'physical_id':wanted}))
    from .catalogue_v223 import EXTRAS
    selected=db.sql('select * exclude(bad),'+EXTRAS+' from selected_parts semi join ids223 using(physical_id)').df()
    assert sorted(selected.physical_id)==wanted
    data=c.details(selected)
    a=parity(data)
    assert a['components']==[0,1,2,3] and min(a['revised'],a['edges'],a['two'],a['selection'])>0 and a['pm']<a['rows']
    x=d/'private_examples.parquet'
    if not x.exists():data.to_parquet(x,index=False)
    assert parity(pd.read_parquet(x))==a
    return a

def cluster(d):
    p=pd.read_parquet(d/'private_cluster_check.parquet')
    x=np.load(d/'private_cluster_response.npy',allow_pickle=False)
    old=read_summary(d/'receipts/cluster.json')['sets']['all']['matched1']
    z=p[p.on]
    cell=z.groupby(['stratum','faint']).size().unstack(fill_value=0)
    w=z.stratum.map(cell.min(axis=1)).to_numpy()/z.groupby(['stratum','faint']).stratum.transform('size').to_numpy()
    q=[]
    for flag in (False,True):
        v=w*z.faint.eq(flag).to_numpy()
        q.append(v/v.sum())
    answer={}
    for name,h in [('bright',q[0]),('faint',q[1]),('diff',q[1]-q[0])]:
        value=(z[['pm_e','pm_n']].values*h[:,None]).sum(0)
        shared=(x[z.index]*h[:,None,None]).sum(0).std(0,ddof=1)
        np.testing.assert_allclose(value,old[name]['pm'],rtol=0,atol=1e-10)
        np.testing.assert_allclose(shared,old[name]['shared'],rtol=0,atol=1e-10)
        answer[name]=np.round(np.r_[value,shared],10).tolist()
    return answer

def area_read(c):
    from .accept_maps_v223 import CELL
    d=c.b/'v2.23'
    db=c.db
    box=(359.90,.10,-.12,.12)
    sample=c.query('all',bounds=box).order('physical_id').df()
    assert sample.ra_deg.gt(359).any() and sample.ra_deg.lt(.10).any()
    assert sample.physical_id.is_unique
    p=d/'private_wrap.parquet'
    if not p.exists():sample.to_parquet(p,index=False)
    pd.testing.assert_frame_equal(pd.read_parquet(p),sample,check_dtype=False,check_exact=True)
    ngood=int(sample.high_quality.sum())
    assert ngood and sample.primary_sample.sum()>=ngood
    return [len(sample),int(sample.primary_sample.sum()),ngood]

def cold(b,deep=False):
    from .accept_mcheck_v223 import check as motion
    from .accept_qcheck_v223 import check as qso
    d=b/'v2.23'
    with Catalogue(d/'release.json') as c:
        m=c.meta
        bind=read_summary(verified(d/'private_dependencies.json',m['files']['v2.23/private_dependencies.json']))
        assert state(b,bind['files'])==bind['stat']
        subset={k:v for k,v in m['files'].items() if k not in bind['files']}
        state(b,subset,deep=True)
        if deep:
            state(b,bind['files'],deep=True)
            print('full checksum closure',len(m['files']),flush=True)
        db=c.db
        counts=db.sql("""select count(*),count_if(status='finite'),count_if(key_id<0),count_if(main_joint),
                     count_if(primary_sample),count_if(loose),count_if(high_quality),count_if(bad) from quality""").fetchone()
        assert list(counts)==[902921192,518647598,258785,270734256,262680024,m['loose'],m['hq'],0]
        print('counted',counts,flush=True)
        db.read_parquet(str(d/'private_quality_frozen.parquet')).create_view('admitted')
        role=db.sql('''select count_if(held),count_if(held and scan_zone=3),
          count_if(held and scan_zone=3 and spec),count_if(held and scan_zone=1),
          count_if(held and scan_zone=1 and not spec),
          count_if(held and not spec and mode='joint_multi_epoch')
          from admitted''').fetchone()
        assert role[:5]==(13509199,13509188,10963,11,0),role
        print('held closure',role,flush=True)
        a=examples(c)
        print('examples',a,flush=True)
        if deep or not (d/'private_wrap.parquet').exists():
            e=area_read(c)
        else:
            t=pd.read_parquet(d/'private_wrap.parquet')
            e=[len(t),int(t.primary_sample.sum()),int(t.high_quality.sum())]
        if deep:
            from .accept_maps_v223 import CELL
            err=db.sql(f"""with g as (select {CELL} as cell,count(*) n,count_if(high_quality) nhq,count_if(primary_sample) nprim
                from quality group by 1)
                select count(*) from g full outer join sky s using(cell) where g.n is distinct from s.n or
                g.nprim is distinct from s.nprim or g.nhq is distinct from s.nhq""").fetchone()[0]
            assert not err
    out=clean(dict(manifest=digest(d/'release.json'),counts=counts,held_zone=role,examples=a,wrap=e,
                   cluster=cluster(d),qso=qso(b,first=True),motion=motion(b)))
    # Stable across thread counts, even at the last bit of group reductions.
    proof=d/'receipts/cold.json'
    if proof.exists():assert read_summary(proof)==out
    else:save(proof,out)
    if deep:save(d/'receipts/deep.json',dict(files=len(m['files']),sky='equal',sha=digest(proof),bytes=sum(v[2] for v in bind['stat'].values())))
    print('COLD_OK',digest(proof),flush=True)

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID') and __debug__
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    if 'seal' in sys.argv:manifest(base)
    cold(base,'deep' in sys.argv)
