import duckdb
from deep_pm import identity_buckets_v26 as b


def test_bidirectional_ownership_and_archive_multiplicity(tmp_path,monkeypatch):
    monkeypatch.setattr(b,"NBUCKET",1)
    with duckdb.connect() as db:
        def data(stage,values,columns,by):
            folder=tmp_path/stage/"all"
            folder.mkdir(parents=True)
            b.shards(db,"SELECT * FROM (VALUES "+values+") v("+columns+")",folder/"data",by)
        data("members","('a','one'),('a','one'),('b','two'),('c','two'),('d','three'),('d','four'),('e','five'),('f','six')","member_key,lookup_key","lookup_key")
        data("lookup",",".join(f"({i},'{v}')" for i,v in enumerate(["one","two","three","four","five","six"],1)),"native,lookup_key","lookup_key")
        data("old","(5,55,true),(5,null,false),(6,null,false),(7,77,true)","native,src,exact","native")
        data("parent","(1,false),(2,false),(3,false),(4,false),(5,false),(6,false),(7,false),(8,true),(9,false),(9,false)","native,published","native")
        for name,fn in (("candidate",b.candidate),("per_member",b.per_member),("evidence",b.evidence)):
            dest=tmp_path/name/"0"
            dest.mkdir(parents=True)
            r=fn(db,dest,0,tmp_path)
        assert r==dict(rows=7,exact=1,states=dict(increment_exact=1,competing_members=5,frozen_exact=1,published_nsc_only=1,unresolved=2))
        path=tmp_path/"evidence/0/evidence.parquet"
        assert db.execute("SELECT native_per_ground,ground_per_native FROM read_parquet(?) WHERE member_key='d' AND native=3",[str(path)]).fetchone()==(2,1)
        from deep_pm.bounded_mother_audit_v26 import resolve
        output=tmp_path/"resolution/0"
        output.mkdir(parents=True)
        assert resolve(db,output,0,tmp_path)["counts"]==r["states"]



def test_reference_buckets_preserve_distinct_training_and_withheld_roles(tmp_path,monkeypatch):
    from deep_pm import reference_buckets_v26 as ref
    monkeypatch.setattr(b,"NBUCKET",1)
    with duckdb.connect() as db:
        for name,sql in [
            ("reference","SELECT * FROM (VALUES ('1','g1',false,true),('2','g1',false,true),('3','g2',true,false),('4','g3',false,false)) q(id,reference,is_holdout,trained)"),
            ("frozen","SELECT * FROM (VALUES ('1','a'),('2','a'),('3','b')) q(id,physical_id)"),
            ("extra","SELECT * FROM (VALUES ('1','c'),('3','c'),('4','d'),('0','z')) q(id,physical_id)")]:
            dest=tmp_path/name/"all"
            dest.mkdir(parents=True)
            b.shards(db,sql,dest/"data","id")
        dest=tmp_path/"detection/0"
        dest.mkdir(parents=True)
        ref.by_detection(db,dest,0,tmp_path)
        dest=tmp_path/"source/0"
        dest.mkdir(parents=True)
        counts=ref.by_source(db,dest,0,tmp_path)["counts"]
        assert counts==dict(C0_training_galaxy=1,held_galaxy=1,training_split_unused_in_solution=1,multiple_reference_identities=1)


def test_boundary_audit_checks_original_key_and_source_with_multiplicity(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    import pytest
    from deep_pm.bounded_mother_audit_v26 import lineage
    root=tmp_path/"v2.6"
    entries=[dict(core="a"),dict(core="b")]
    for name in ("incremental","boundary"):
        (root/name).mkdir(parents=True)
    for e in entries:
        name=e["core"]+".parquet"
        pq.write_table(pa.table(dict(member_key=["old","second"],status=["cross_owner_deferred","finite_candidate"])),root/"incremental"/name)
        pq.write_table(pa.table(dict(initial_member_key=["old"])),root/"boundary"/name)
    assert lineage((tmp_path,entries))==2
    pq.write_table(pa.table(dict(initial_member_key=["someone-else"])),root/"boundary/b.parquet")
    with pytest.raises(ValueError,match="initial physical"):
        lineage((tmp_path,entries))
