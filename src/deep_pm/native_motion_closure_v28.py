"""Close signed acquisition differences, preserve legitimate optical memberships and quality."""
import os
from pathlib import Path
import duckdb
import pandas as pd
from .alias_closure_v25 import literal
from .io import digest,read_summary,save_json
from .motion_adoption_v28 import control_gate,install_roles


def native_keys():
    numeric="try_cast(split_part(detection_id,':',2) AS UBIGINT)"
    fields=["((k >> 32) & 65535)","((k >> 29) & 7)","((k >> 16) & 4095)","(k & 65535)"]
    packed="concat_ws('|','SDSS',"+",".join(fields)+")"
    expanded="concat_ws('|','SDSS',"+",".join(f"try_cast(split_part(detection_id,':',{i}) AS BIGINT)" for i in range(2,6))+")"
    return numeric, f"""CASE WHEN survey='NSC' THEN concat_ws('|','NSC',exposure_id,try_cast(detector_id AS BIGINT),split_part(detection_id,'@',1))
       WHEN starts_with(detection_id,'SDSS:') AND len(string_split(detection_id,':'))=5 THEN {expanded}
       WHEN survey='SDSS' AND ((k>>48)&2047)=301 THEN {packed} END"""


def measurement_check(db):
    """One physical record per accepted visit. Attribute each non-identical field."""
    tags=["survey","native_label","exposure_id","detector_id","time_scale","band","instrument","quality_flags"]
    tag_sql=[]
    for tag in tags:
        val=f"trim(cast({tag} AS VARCHAR))"
        if tag in ("time_scale","survey","band","instrument"):
            val=f"lower({val})"
        if tag in ("quality_flags","detector_id"):
            val=f"coalesce(cast(try_cast({val} AS DOUBLE) AS VARCHAR),{val})"
        tag_sql.append(f"count(DISTINCT coalesce({val},'__MISSING__'))>1 AS different_{tag}")
    for tag,tol in (("sigma_east_mas",.001),("sigma_north_mas",.001),("magnitude",1e-6),("magnitude_error",1e-6)):
        tag_sql.append(f"(count({tag}) NOT IN (0,count(*)) OR coalesce(max({tag})-min({tag})>{tol},false)) AS different_{tag}")
    tag_sql+=["(max(observation_time)-min(observation_time))*86400. AS seconds",
             "degrees(sqrt((max(xx)-min(xx))^2+(max(yy)-min(yy))^2+(max(zz)-min(zz))^2))*3600000 AS angular_mas",
             "count(DISTINCT coalesce(cast(morphology AS VARCHAR),'__MISSING__'))>1 AS different_morphology"]
    db.execute("""CREATE TABLE native_differences AS SELECT detection_id,count(*) AS records,"""+",".join(tag_sql)+"""
        FROM (SELECT *,cos(radians(dec_deg))*cos(radians(ra_deg)) AS xx,
             cos(radians(dec_deg))*sin(radians(ra_deg)) AS yy,sin(radians(dec_deg)) AS zz FROM observations) a
        GROUP BY detection_id HAVING count(*)>1""")
    cols=[x[0] for x in db.execute("DESCRIBE native_differences").fetchall() if x[0].startswith("different_")]
    bad=" OR ".join([x for x in cols if x!="different_morphology"]+["angular_mas>0.001","seconds>0.00001"])
    db.execute(f"CREATE TABLE inconsistent_native AS SELECT detection_id FROM native_differences WHERE {bad}")
    rates={key:int(db.sql(f"SELECT count(*) FROM native_differences WHERE {key}").fetchone()[0]) for key in cols}
    for key,exp in (("position","angular_mas>0.001"),("epoch","seconds>0.00001")):
        rates[key]=db.sql("SELECT count(*) FROM native_differences WHERE "+exp).fetchone()[0]
    return rates


def run(b,parts=4):
    out=b/"v2.8/adoption"
    evidence=b/"v2.8/motion-evidence"
    parent=b/"v2.7/main-production"
    root=out/"native"
    baseline=out/"private_pre_native.duckdb"
    if not baseline.exists():
        os.link(out/"amendments.duckdb",baseline)
    parent_sha=digest(baseline)
    previous=read_summary(out/"private_inputs.json")
    if previous["implementation"]!="c64ac702fdc2d818660d1161e9581f53f8de57382dff221b912271634de590aa":
        raise ValueError("Different initial membership solver")
    markers=[read_summary(out/f"native_part_{i}_{parts}.json") for i in range(parts)]
    binding=markers[0]["binding"]
    if binding[:2]!=[parent_sha,digest(out/"private_inputs.json")] or any(m["binding"]!=binding for m in markers):
        raise ValueError("Changed native input registry")
    receipts=sorted(root.glob("*.json"))
    if len(receipts)!=sum(m["origins"] for m in markers):
        raise ValueError("Incomplete native origin shards")
    for marker in receipts:
        r=read_summary(marker)
        if r["inputs"][0]!=binding or r["sha"]!=digest(marker.with_suffix(".parquet")):
            raise ValueError("Changed native measurement projection")
    # The candidate database is immutable; publish only the completed replacement.
    from tempfile import mkdtemp
    scratch=Path(mkdtemp(dir=out,prefix="closure-"))
    target=scratch/"amendments.duckdb"
    db=duckdb.connect(str(target))
    db.execute("SET threads=28")
    db.execute("SET memory_limit='125GB'")
    db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    for name,path in [("prior",baseline),("evidence",evidence/"evidence.duckdb")]:
        db.execute(f"ATTACH {literal(path)} AS {name} (READ_ONLY)")
    db.read_parquet(str(root/"*.parquet")).create_view("observations")
    if db.sql("SELECT count(*) FROM observations").fetchone()[0]!=db.sql("SELECT count(*) FROM prior.member_origins").fetchone()[0]:
        raise ValueError("Native origin membership did not close")
    changes=measurement_check(db)
    db.execute("""CREATE TEMP TABLE known_keys AS SELECT DISTINCT detection_id,native_label FROM observations""")
    db.execute("""CREATE TEMP TABLE duplicate_keys AS SELECT native_label FROM known_keys GROUP BY 1 HAVING count(*)>1""")
    num,key=native_keys()
    db.execute(f"""CREATE TEMP TABLE competing_old AS WITH ids AS (
       SELECT DISTINCT e.detection_id,e.exposure_id,e.detector_id,e.survey,{num} AS k FROM evidence.edges e
       SEMI JOIN evidence.owners o ON o.id=e.detection_id
       ), native AS (SELECT detection_id,{key} AS native_label FROM ids)
       SELECT DISTINCT v.detection_id FROM native o JOIN known_keys v USING(native_label)
       WHERE o.detection_id<>v.detection_id""")
    db.execute("""CREATE TABLE withheld_native AS
       SELECT DISTINCT m.physical_id,'inconsistent_measurement' AS reason FROM prior.adopted_members m
            JOIN inconsistent_native t ON t.detection_id=m.id
       UNION SELECT DISTINCT m.physical_id,'alternate_native_label' FROM prior.adopted_members m
            JOIN known_keys k ON k.detection_id=m.id SEMI JOIN duplicate_keys d USING(native_label)
       UNION SELECT DISTINCT m.physical_id,'alternate_label_existing_owner' FROM prior.adopted_members m
            JOIN competing_old o ON o.detection_id=m.id""")
    refits=evidence/"refits"
    projection=[str(refits/(str(name)+".parquet")) for name in previous["shards"]]
    for name,r in previous["shards"].items():
        if read_summary(refits/(name+".json"))!=r or digest(refits/(name+".evidence.parquet"))!=r["evidence"] or digest(refits/(name+".parquet"))!=r["output"]:
            raise ValueError("Different actual proposal or control")
    db.read_parquet(projection).create_view("offers")
    db.read_parquet(str(refits/"*.evidence.parquet"),union_by_name=True).create_view("trials")
    db.execute("""CREATE TEMP TABLE members AS SELECT physical_id,unnest(any_value(ids)) AS id
       FROM offers GROUP BY physical_id""")
    db.execute("""CREATE TEMP TABLE overlapping_offers AS SELECT DISTINCT physical_id FROM members SEMI JOIN
        (SELECT id FROM members GROUP BY 1 HAVING count(*)>1) s USING(id)""")
    outcomes=db.sql("SELECT seed,route,trial,physical_id,speed,outcome FROM trials").fetchdf()
    eligible=db.sql("""SELECT t.seed,t.route,t.trial,t.physical_id,t.speed,t.outcome FROM trials t
        ANTI JOIN overlapping_offers o USING(physical_id) WHERE outcome='eligible_for_global_competition'""").fetchdf()
    original,pre=control_gate(outcomes,eligible)
    prior_ids=set(db.sql("SELECT physical_id FROM prior.rows").fetchdf().physical_id)
    if pre!=prior_ids:
        raise ValueError("Frozen original candidate set did not reproduce")
    withheld=set(db.sql("SELECT DISTINCT physical_id FROM withheld_native").fetchdf().physical_id)
    audit,keep=control_gate(outcomes,eligible.loc[~eligible.physical_id.isin(withheld)])
    if not keep.issubset(pre-withheld):
        raise ValueError("Native integrity checks promoted a previously ineligible source")
    db.register("keep_frame",pd.DataFrame({"physical_id":pd.Series(sorted(keep),dtype='string')}))
    for name,column in [("adopted_members","physical_id"),("member_origins","physical_id"),("aliases","adopted_id")]:
        db.execute(f"CREATE TABLE {name} AS SELECT p.* FROM prior.{name} p SEMI JOIN keep_frame k ON k.physical_id=p.{column}")
    db.execute("""CREATE TEMP TABLE per_visit AS SELECT o.detection_id,any_value(o.survey) AS survey,
       CASE WHEN bool_or(coalesce(d.different_morphology,false)) THEN NULL ELSE any_value(o.morphology) END AS shape,
       bool_or(coalesce(d.different_morphology,false)) AS uncertain FROM observations o
       LEFT JOIN native_differences d USING(detection_id) GROUP BY o.detection_id""")
    db.execute("""CREATE TABLE rows AS WITH shapes AS (SELECT m.physical_id,
       median(shape) FILTER(WHERE v.survey='NSC' AND shape BETWEEN 0 AND 1) AS nsc_shape,
       list(DISTINCT CAST(shape AS INT) ORDER BY CAST(shape AS INT)) FILTER(WHERE v.survey='SDSS' AND shape IS NOT NULL) AS sdss_types,
       bool_or(uncertain) AS disputed FROM adopted_members m JOIN per_visit v ON m.id=v.detection_id GROUP BY m.physical_id)
       SELECT p.* REPLACE (s.nsc_shape AS median_nsc_class_star,coalesce(s.sdss_types,[]::INTEGER[]) AS sdss_native_types,
          CASE WHEN s.disputed THEN list_append(p.source_flags,'morphology_archive_disagreement') ELSE p.source_flags END AS source_flags)
       FROM prior.rows p JOIN shapes s USING(physical_id)""")
    if db.sql("SELECT count(*) FROM rows").fetchone()[0]!=len(keep):
        raise ValueError("Incomplete native metadata update")
    install_roles(db,b,bool(keep))
    replaced=db.sql("SELECT count(*) FROM aliases").fetchone()[0]
    reasons=db.sql("SELECT reason,count(*) n FROM withheld_native GROUP BY ALL ORDER BY reason").fetchdf().to_dict("records")
    duplicate=db.sql("SELECT count(*) FROM native_differences").fetchone()[0]
    n_geom=db.sql("SELECT count(*) FROM inconsistent_native").fetchone()[0]
    n_overlap=db.sql("SELECT count(*) FROM overlapping_offers").fetchone()[0]
    proposals=db.sql("SELECT count(DISTINCT physical_id) FROM members").fetchone()[0]
    n_shapes=db.sql("SELECT count(*) FROM rows WHERE list_contains(source_flags,'morphology_archive_disagreement')").fetchone()[0]
    db.close()
    native=out/"private_native_inputs.json"
    save_json(native,dict(original_selection_sha=parent_sha,original_inputs=binding[1],native_code=binding[2],
              closure_code=digest(Path(__file__)),readback=[digest(out/f"native_part_{i}_{parts}.json") for i in range(parts)]))
    save_json(out/"assessment.json",dict(inputs=digest(native),routes=audit,unique_proposed=proposals,overlapping_offers=n_overlap,
       frozen_precheck_routes=original,preliminary_sources=len(pre),withdrawn_due_to_native=len(withheld),
       additional_withdrawn_at_control_gate=len(pre)-len(withheld)-len(keep),native_withdrawal_reasons=reasons,
       cross_origin_ids=duplicate,physical_or_input_conflicts=n_geom,field_disagreement=changes,
       accepted_with_morphology_disagreement=n_shapes,adopted=len(keep),replaced=replaced,
       scope="Frozen competition, fixed 1:16 null trials and 1% upper sensitivity; native contradictions revert to the prior master. Morphology-only disagreement is a source flag." ))
    target.replace(out/"amendments.duckdb")
    save_json(out/"staged.json",dict(parent_manifest=previous["master"],amendment_database=digest(out/"amendments.duckdb"),
          input_sha=digest(native),assessment=digest(out/"assessment.json"),pilot=False))
    print("Certified native identities",len(keep),"replacing",replaced,flush=True)


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
