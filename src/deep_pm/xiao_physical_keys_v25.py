"""Reconcile encoded SDSS PhotoObj IDs with the DR17 SAS physical tuple."""
import argparse
import json
import os
from pathlib import Path
from time import monotonic

import duckdb

from .alias_closure_v25 import literal, signed_tables
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE

# Retain the photometric rerun; ignore the resolved sky version and segment bit.
# https://www.sdss4.org/dr12/help/glossary/
PHOTOID_MASK = ((1 << 59)-1) ^ (1 << 28)


def xiao_key(col):
    id_value = f"try_cast({col} AS BIGINT)"
    return f"""CASE WHEN {id_value}>0 AND (({id_value}>>32)&65535)>0
                    AND (({id_value}>>29)&7) BETWEEN 1 AND 6
                    THEN {id_value}&{PHOTOID_MASK} END"""


def member_key(col):
    def part(i):
        return f"try_cast(split_part({col},':',{i}) AS BIGINT)"
    run, camcol, field, obj = (part(i) for i in range(1,5))
    return f"""CASE WHEN regexp_full_match({col},'[0-9]+') THEN {xiao_key(col)}
                    WHEN regexp_full_match({col},'[0-9]+:[0-9]+:[0-9]+:[0-9]+')
                    AND {run} BETWEEN 1 AND 65535 AND {camcol} BETWEEN 1 AND 6
                    AND {field} BETWEEN 0 AND 4095 AND {obj} BETWEEN 0 AND 65535
                    THEN (301::BIGINT<<48)|({run}<<32)|({camcol}<<29)|({field}<<16)|{obj} END"""


def run(base, work):
    start=monotonic()
    root=base/"joint"
    close=root/"catalogue/v22_catalogue_ownership_summary.json"
    if digest(close)!=CLOSURE:
        raise ValueError("Wrong frozen science source")
    plan=root/"registration/private_full_coordinate_plan.json"
    registry_sha=digest(plan)
    if registry_sha!=json.loads((root/"catalogue/private_closure_binding.json").read_text())["plan_sha256"]:
        raise ValueError("Wrong source registration")
    links=signed_tables(json.loads(plan.read_text())["cores"],work/"member_links","private_links.parquet","digest")
    public=work/"public/v25_xiao_member_closure_summary.json"
    private=work/"private_xiao_linkage"
    original=private/"private_direct_identifier_readout.json"
    if not original.exists():
        trial=json.loads(public.read_text())
        if trial["closure_sha256"]!=CLOSURE or trial["registration_sha256"]!=registry_sha or trial["exact_baseline_pairs"]!=0:
            raise ValueError("Unexpected prior namespace diagnostic")
        save_json(original,trial)
    trial=json.loads(original.read_text())
    with duckdb.connect(str(private/"comparison.duckdb"),config={"threads":"8","memory_limit":"28GB"}) as db:
        db.execute(f"SET temp_directory={literal(private/'spill')}")
        db.execute(f"ATTACH {literal(root/'catalogue/catalogue.duckdb')} AS frozen (READ_ONLY)")
        db.execute("BEGIN TRANSACTION")
        db.execute(f"""CREATE OR REPLACE TABLE candidate AS
                 SELECT DISTINCT x.index_xiao,m.src
                 FROM (SELECT index_xiao,{xiao_key('alias')} photo_key FROM xiao) x
                 JOIN (SELECT src,{member_key('alias')} photo_key
                       FROM read_parquet({links}) WHERE survey='SDSS') m USING(photo_key)""")
        db.execute("""CREATE OR REPLACE TABLE old_multiple AS
                   SELECT index_xiao FROM candidate GROUP BY index_xiao HAVING count(*)>1""")
        db.execute("""CREATE OR REPLACE TABLE new_multiple AS
                   SELECT src FROM candidate GROUP BY src HAVING count(*)>1""")
        db.execute("""CREATE OR REPLACE TABLE accepted_links AS SELECT c.* FROM candidate c
                   ANTI JOIN old_multiple USING(index_xiao) ANTI JOIN new_multiple USING(src)""")
        counts=db.execute("""SELECT pm_source,desi_shape,r_index,count(*) n,
                 count(*) FILTER(WHERE l.src IS NOT NULL) baseline_exact,
                 count(*) FILTER(WHERE a.index_xiao IS NOT NULL AND l.src IS NULL) ambiguous,
                 count(*) FILTER(WHERE a.index_xiao IS NULL) no_exact_member
                 FROM xiao x LEFT JOIN accepted_links l USING(index_xiao)
                 LEFT JOIN (SELECT DISTINCT index_xiao FROM candidate) a USING(index_xiao)
                 GROUP BY ALL ORDER BY pm_source,desi_shape,r_index""").fetchall()
        n, linked=sum(x[3] for x in counts),sum(x[4] for x in counts)
        if n!=trial["xiao_common_footprint_rows"] or linked<=0 or any(v[3]!=sum(v[4:]) for v in counts):
            raise ValueError("Decoded PhotoObj keys did not produce a closed comparison")
        if db.execute("SELECT count(*) FROM accepted_links ANTI JOIN frozen.accepted USING(src)").fetchone()[0]:
            raise ValueError("Decoded track is absent from the frozen catalogue")
        db.execute("COMMIT")
        db.execute("CHECKPOINT")
    save_json(public,dict(baseline=BASELINE,closure_sha256=CLOSURE,registration_sha256=registry_sha,
        native_geometry_sha256=trial["native_geometry_sha256"],xiao_common_footprint_rows=n,exact_baseline_pairs=linked,
        columns=trial["columns"],r_groups=trial["r_groups"],counts=counts,elapsed_seconds=monotonic()-start,
        sas_rerun=301, implementation_sha256=digest(Path(__file__)), slurm_job=os.environ["SLURM_JOB_ID"],
        scope="Reciprocal unique shared SDSS physical measurement. Xiao PhotoObj IDs and native SAS tuples resolve "
              "to the same run, rerun, camcol, field and object; resolved sky version and first-field metadata "
              "are ignored. Unmatched rows may share a physical source through positions or other SDSS runs."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path)
    p.add_argument("work",type=Path)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use Slurm")
    run(a.base,a.work)
