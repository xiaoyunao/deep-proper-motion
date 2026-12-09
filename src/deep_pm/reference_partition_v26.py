"""Spill-bounded recovery of the identical signed holdout selection."""
import json
import os
from pathlib import Path
import duckdb

from .io import digest, save_json
from .paper_readout_v25 import CLOSURE


def run(base):
    import pyarrow.parquet as pq
    work=base/"v2.6"
    root=base/"v2.4/joint"
    graph=root/"graph"
    plan=root/"registration/private_full_coordinate_plan.json"
    valid=dict(closure=CLOSURE,plan=digest(plan),reference_inputs=digest(graph/"private_input_binding.json"),
               graph=digest(graph/"v22_global_graph_summary.json"))
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE or json.loads((graph/"private_input_binding.json").read_text())["plan_sha256"]!=valid["plan"]:
        raise ValueError("Different frozen reference")
    dest=work/"reference-intake"
    if (dest/"receipt.json").exists():
        proof=json.loads((dest/"receipt.json").read_text())
        if not all(proof["ticket"].get(k)==v for k,v in valid.items()) or digest(dest/"checksums.json")!=proof["private_checksums"]:
            raise ValueError("Incompatible completed prior")
        return
    stage=work/"reference-parts-v2"
    stage.mkdir(exist_ok=True)
    raw=stage/"banks"
    with duckdb.connect(str(graph/"reference.duckdb"),read_only=True) as db:
        db.execute("SET threads=4")
        db.execute("SET memory_limit='7GB'")
        db.execute("SET preserve_insertion_order=false")
        db.execute("SET partitioned_write_max_open_files=160")
        db.execute(f"SET temp_directory='{os.environ['TMPDIR']}/refspill'")
        where="""FROM clean c LEFT JOIN group_map g USING ("group") WHERE c.is_holdout
           OR substr(sha256('v26-colour:' || c.reference),1,2) IN ('00','01')"""
        if not (stage/"banks.json").exists():
            incomplete=stage/("banks-"+os.environ["SLURM_JOB_ID"])
            db.execute(f"""COPY (SELECT c.*,coalesce(g.component,-1) AS component,hash(source_core)%128 AS bank {where})
               TO '{incomplete}' (FORMAT PARQUET, PARTITION_BY(bank), COMPRESSION ZSTD, ROW_GROUP_SIZE 16384)""")
            groups=db.sql(f"SELECT is_holdout,component,count(*) n FROM read_parquet('{incomplete}/*/*.parquet') GROUP BY ALL").fetchdf()
            expected=db.sql(f"SELECT count(*) {where}").fetchone()[0]
            if int(groups.n.sum())!=expected:
                raise ValueError("Reference bank counts disagree with frozen clean table")
            incomplete.rename(raw)
            save_json(stage/"banks.json",dict(rows=expected,groups=groups.to_dict("records"),binding=valid))
        banks=json.loads((stage/"banks.json").read_text())
        if banks["binding"]!=valid:
            raise ValueError("Changed archive selection")
        checks={}
        for bank in sorted(raw.glob("bank=*")):
            proof=stage/(bank.name+".json")
            if not proof.exists():
                scratch=stage/(bank.name+"-"+os.environ["SLURM_JOB_ID"])
                db.execute(f"""COPY (SELECT * EXCLUDE(bank) FROM read_parquet('{bank}/*.parquet',hive_partitioning=true))
                     TO '{scratch}' (FORMAT PARQUET, PARTITION_BY(source_core), COMPRESSION ZSTD)""")
                (stage/"cores").mkdir(exist_ok=True)
                saved={}
                for directory in scratch.glob("source_core=*"):
                    target=stage/"cores"/directory.name
                    if target.exists():
                        for f in directory.glob("*.parquet"):
                            if digest(f)!=digest(target/f.name):
                                raise ValueError("Incomplete restart differs")
                    else:
                        directory.rename(target)
                    for f in target.glob("*.parquet"):
                        saved[str(f.relative_to(stage))]=digest(f)
                save_json(proof,saved)
            checks.update(json.loads(proof.read_text()))
        if sum(pq.ParquetFile(stage/p).metadata.num_rows for p in checks)!=banks["rows"]:
            raise ValueError("Final physical shard check failed")
    save_json(stage/"checksums.json",checks)
    result=dict(ticket=dict(valid,code=digest(Path(__file__))),rows=banks["rows"],by_role_component=banks["groups"],
                files=len(checks),private_checksums=digest(stage/"checksums.json"),job=os.environ["SLURM_JOB_ID"])
    save_json(stage/"receipt.json",result)
    stage.rename(dest)
    save_json(work/"public/v26_reference_intake_summary.json",result)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
