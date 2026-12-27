import duckdb
from deep_pm.accept_index_v223 import cut, select_sql

def test_extract(tmp_path):
    with duckdb.connect() as db:
        db.execute("""create view s as select 'src' physical_id,'a' origin,'a' as owner,'finite' status,'joint_multi_epoch' as mode,22.5 r,1 ra_deg,2 dec_deg,2015.5 reference_epoch,[6] sdss_native_types,0.9 median_nsc_class_star,1 nsc_seasons,['SDSS:88:3','N:1','N:2'] as groups,['a','b','c'] fit_ids,['d','apo'] instruments,['g','r'] bands""")
        db.execute('create view members223 as select a.*, 1 key_id, false reference_used,false holdout_reference,0 reference_count from ('+cut()+'s) a')
        db.execute("create view scope223 as select s.*,3 as zone,11 span_years,1 sdss_runs,1 nsc_nights,false has_neighbour_competition,null held from s")
        db.execute("""create view state223 as select s.*,3 as scan_zone,0 pm_e,0 pm_n,[1,0,0,0,0,4,0,0,0,0,1,0,0,0,0,4] cov4,
            [1,1] sdss_var,[1,1] nsc_var,[1,1] floor_var,[1,1] photometric_var,[0,0] direct_coefficient_var,[0,0] shared_reference_var,[0,0] reference_coefficient_cross,
            1 component,1 obs_gi,1 n_core,1 n_k,1 n_l,1 n_m,true pointlike,'N:2' dominant_group,0.9 maximum_group_leverage,1 reduced_mahalanobis,false cov_roundoff,false reference_used,false holdout_reference from s""")
        db.execute("create view late as select 'N:1' expname,'a:1' night")
        t=db.sql(select_sql()).df().iloc[0]
        assert not t.bad and t.high_quality and t.run=='SDSS:88' and t.night=='a:1'
        from deep_pm import accept_maps_v223 as a
        p=tmp_path/'s.parquet'
        db.sql(select_sql()).to_parquet(str(p))
        a.save(p.with_suffix('.json'),dict(sha=a.digest(p)))
        (tmp_path/'out').mkdir()
        a.aggregate(db,p,tmp_path/'out')
