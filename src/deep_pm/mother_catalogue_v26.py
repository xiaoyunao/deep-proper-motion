"""Open the shape-neutral catalogue with the M0 source states and their origin ledgers."""
from pathlib import Path
import duckdb

from .io import digest
from .paper_readout_v25 import CLOSURE
from .reference_visits_v26 import read


def open_mother(base, scope="all-owners"):
    """Return a read-only science session. Original covariance order is preserved.

    Ground sources use a order-independent hash of their physical member set.
    External archives remain separate identity ledgers until member or epoch
    evidence resolves the physical join. The returned DuckDB connection owns
    only temporary views; its caller should close it.
    """
    base=Path(base)
    frozen=base/"v2.4/joint/catalogue"
    extension=base/"v2.6/closure"/scope
    proof=read(extension/"receipt.json")
    if proof["baseline"]!=CLOSURE or digest(frozen/"v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Ground catalogue baseline differs")
    current=extension/"physical.duckdb"
    if digest(current)!=proof["catalogue_sha256"]:
        raise ValueError("Changed incremental physical states")
    db=duckdb.connect()
    def attach(name,path):
        quoted=str(path).replace("'","''")
        db.execute(f"ATTACH '{quoted}' AS {name} (READ_ONLY)")
    try:
        attach("m0",frozen/"catalogue.duckdb")
        attach("extension",current)
        old_cov=",".join("cov_"+str(min(i,j))+str(max(i,j)) for i in range(4) for j in range(4))
        db.execute(f"""CREATE TEMP VIEW ground AS
            SELECT member_sha256 AS physical_id,'frozen_ground_M0' AS solution_provenance,
                   src AS original_src,owner,core AS source_core,reference_epoch AS epoch,
                   ra_deg AS ra,dec_deg AS dec,pm_e,pm_n,se_e,se_n,[{old_cov}] AS covariance,
                   reference_model_sha256 AS graph,
                   CASE WHEN n_members>2 THEN 'joint_multi_epoch' ELSE 'joint_two_epoch' END AS mode,
                   kind AS anchor_class,joint_span AS span,
                   true AS original_recommended,NULL::BOOLEAN AS incremental_long_joint
            FROM m0.accepted
            UNION ALL
            SELECT member_key,solution_provenance,NULL::BIGINT,
                   {("coalesce(owner,regexp_extract(filename,'([^/]+)[.]parquet$',1))" if proof.get("boundary_supplement") else "regexp_extract(filename,'([^/]+)[.]parquet$',1)")},
                   regexp_extract(filename,'([^/]+)[.]parquet$',1),epoch,ra,dec,pm_e,pm_n,
                   se_e,se_n,covariance,graph,mode,NULL::VARCHAR,span,false,long_joint
            FROM extension.incremental_solutions""")
        db.execute("CREATE TEMP VIEW increment_diagnostics AS SELECT * FROM extension.new_states")
        return db
    except Exception:
        db.close()
        raise
