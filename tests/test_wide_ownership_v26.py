from pathlib import Path

import duckdb
import healpy as hp
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from deep_pm import wide_ownership_v26 as ownership
from deep_pm.wide_ownership_input_v26 import signature


def test_bounded_ownership_crosses_member_prefix_and_sky_boundaries(tmp_path,monkeypatch):
    monkeypatch.setenv("TMPDIR",str(tmp_path/"spill"))
    root=tmp_path/"owned"
    keys=[x+"0"*62 for x in ("aa","bb","cc","dd","ee","ff","ab")]
    positions=[359.99995,0.00004,10.,20.,30.,40.,50.]
    detections=[["n1"],["n2"],["shared"],["shared"],["n5"],["n6"],["n7"]]
    for i,(key,ra,ids) in enumerate(zip(keys,positions,detections)):
        raw=dict(member_key=key,ra=ra,dec=0.,epoch=2015.5,pm_e=1.,pm_n=2.,se_e=1.,se_n=1.,
                 mode="joint_multi_epoch",span=11.,flags=["flag"],graph="graph",ids=ids,filename=f"input/{i}")
        dup=[dict(raw,filename="other",pm_n=(8. if i==6 else 2.))] if i>=5 else []
        directory=root/"input/000/data"/("mb="+key[:2])
        directory.mkdir(parents=True)
        pq.write_table(pa.Table.from_pylist([raw]+dup),directory/"a.parquet")
    original=tmp_path/"baseline.duckdb"
    with duckdb.connect(str(original)) as db:
        db.execute("CREATE TABLE accepted(pixel128 INT, ra_deg DOUBLE, dec_deg DOUBLE)")
        db.execute("INSERT INTO accepted VALUES (?,?,?)",[int(hp.ang2pix(128,30.,0.,lonlat=True)),30.,0.])
    prefixes=[k[:2] for k in keys]

    def run(name,jobs,binding):
        return ownership.process_stage(root,name,jobs,binding,1)
    c,recs=run("canonical",[(k,()) for k in prefixes],"input")
    assert sum(r["count"] for r in recs)==7
    assert sum(r["input_rows"] for r in recs)==9
    ind,_=run("indices",[("000",(prefixes[:4],)),("001",(prefixes[4:],))],c)
    buckets={p.name[7:] for p in (root/"indices").glob("*/members/bucket=*")}
    shared,_=run("shared",[(b,()) for b in buckets],ind)
    pixels=np.unique(hp.ang2pix(16,positions,np.zeros(7),nest=True,lonlat=True)).tolist()
    baseline,_=run("baseline",[("m0",(original,pixels))],ind)
    sky,regions=run("sky",[(str(p),()) for p in pixels],baseline)
    assert sum(r["count"] for r in regions)==7
    flags,_=run("flags",[("all",())],signature([shared,sky]))
    fin,_=run("final",[(k,()) for k in prefixes],flags)
    assert run("final",[(k,()) for k in prefixes],flags)[0]==fin
    state=pd.concat([pd.read_parquet(p) for p in (root/"final").glob("*/part.parquet")]).set_index("member_key")
    assert set(state.index[state.new_near])==set(keys[:2])
    assert set(state.index[state.competing_member])==set(keys[2:4])
    assert set(state.index[state.old_near])=={keys[4]}
    assert set(state.index[state.unique_identity])=={keys[5]}
    assert state.loc[keys[5],"copies"]==2
    assert set(state.index[state.state_conflict])=={keys[6]}


def test_signed_inputs_conserve_boundary_rows_and_original_filename(tmp_path,monkeypatch):
    from deep_pm.io import digest,save_json
    from deep_pm.wide_ownership_input_v26 import inputs_task
    monkeypatch.setenv("TMPDIR",str(tmp_path/"spill"))
    core="origin"
    pf=tmp_path/"incremental"/(core+".parquet")
    bf=tmp_path/"boundary"/pf.name
    for d in (pf.parent,bf.parent):
        d.mkdir()
    pq.write_table(pa.table(dict(member_key=["ab00","ab01","ab02"],status=["finite_candidate",
                   "cross_owner_deferred","cross_owner_deferred"])),pf)
    pq.write_table(pa.table(dict(member_key=["ab01","ab02"],status=["finite_candidate","outside_registered_footprint"],
                   initial_member_key=["old1","old2"],owner=["origin",None])),bf)
    save_json(pf.with_suffix(".json"),dict(sha256=digest(pf),ticket=dict(input="raw"),
                                           counts=dict(finite_candidate=1,cross_owner_deferred=2)))
    save_json(bf.with_suffix(".json"),dict(sha256=digest(bf),ticket=dict(candidates=digest(pf)),deferred=2,with_owner=1))
    task=(tmp_path,"000",[dict(core=core,source_receipt_sha256="raw")],"plan")
    record=inputs_task(task)
    assert record["states"]==dict(finite_candidate=2,cross_owner_deferred=2,outside_registered_footprint=1)
    assert inputs_task(task)==record
    with duckdb.connect() as db:
        files=list((tmp_path/"wide-owners/input/000/data/mb=ab").glob("*.parquet"))
        actual=dict(db.sql("SELECT member_key,filename FROM "+ownership.parquet(files)).fetchall())
    assert actual=={"ab00":str(pf),"ab01":str(bf)}


def test_catalogue_parity_reads_each_nested_view_in_native_namespace(tmp_path,monkeypatch):
    import pytest
    monkeypatch.setenv("TMPDIR",str(tmp_path))
    paths=[tmp_path/(s+".duckdb") for s in ("old","new")]
    for path in paths:
        with duckdb.connect(str(path)) as db:
            db.execute("CREATE TABLE measurements AS SELECT 1 AS pm")
            db.execute("CREATE VIEW new_states AS SELECT * FROM measurements")
            db.execute("CREATE VIEW incremental_solutions AS SELECT * FROM new_states")
    assert ownership.compare_catalogues(*paths)==dict(new_states=1,incremental_solutions=1)
    with duckdb.connect(str(paths[1])) as db:
        db.execute("UPDATE measurements SET pm=2")
    with pytest.raises(ValueError,match="Changed 1"):
        ownership.compare_catalogues(*paths)


def test_density_uses_same_subcell_as_the_area_at_healpix_seams():
    from deep_pm.mother_density_v26 import area_pixels,NSIDE
    ra=np.array([359.9999,0.0001,20.023])
    dec=np.array([0.0001,0.0249,-89.994])
    centres=hp.ang2pix(NSIDE,[359.9875,0.0125,20.0125],[0.0125,0.0125,-89.9875],lonlat=True)
    np.testing.assert_array_equal(area_pixels(ra,dec),centres)
