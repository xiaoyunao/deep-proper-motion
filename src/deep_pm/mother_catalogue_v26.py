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
    db=duckdb.connect(str(current), read_only=True)
    def attach(name,path):
        quoted=str(path).replace("'","''")
        db.execute(f"ATTACH '{quoted}' AS {name} (READ_ONLY)")
    try:
        attach("m0",frozen/"catalogue.duckdb")
        old_cov=",".join("cov_"+str(min(i,j))+str(max(i,j)) for i in range(4) for j in range(4))
        db.execute(f"""CREATE TEMP VIEW ground AS
            SELECT member_sha256 AS physical_id,'frozen_ground_M0' AS solution_provenance,
                   src AS original_src,owner,core AS source_core,reference_epoch AS epoch,
                   ra_deg AS ra,dec_deg AS dec,pm_e,pm_n,se_e,se_n,[{old_cov}] AS covariance,
                   reference_model_sha256 AS graph,
                   CASE WHEN n_members>2 THEN 'joint_multi_epoch' ELSE 'joint_two_epoch' END AS mode,
                   kind AS anchor_class,joint_span AS span,
                   true AS original_recommended,NULL::BOOLEAN AS incremental_long_joint,
                   (n_members>2 AND joint_span>=5 AND greatest(se_e,se_n)<=10) AS recommended_long_joint
            FROM m0.accepted
            UNION ALL
            SELECT member_key,solution_provenance,NULL::BIGINT,
                   {("coalesce(owner,regexp_extract(filename,'([^/]+)[.]parquet$',1))" if proof.get("boundary_supplement") else "regexp_extract(filename,'([^/]+)[.]parquet$',1)")},
                   regexp_extract(filename,'([^/]+)[.]parquet$',1),epoch,ra,dec,pm_e,pm_n,
                   se_e,se_n,covariance,graph,mode,NULL::VARCHAR,span,false,long_joint,long_joint
            FROM incremental_solutions""")
        db.execute("CREATE TEMP VIEW increment_diagnostics AS SELECT * FROM new_states")
        return db
    except Exception:
        db.close()
        raise


def attach_candidate_ledger(db, boundary_supplement):
    """Connect each deferred origin row to its signed terminal ownership."""
    raw_ledger = """SELECT member_key AS candidate_key, regexp_extract(filename,'([^/]+)[.]parquet$',1) AS source_core,
                           ids,status,mode,flags,graph,coordinate.ra,coordinate.dec
                           FROM inputs AS coordinate WHERE status<>'finite_candidate'"""
    if boundary_supplement:
        db.execute("""CREATE TEMP VIEW boundary_lineage AS SELECT
                   regexp_extract(i.filename,'([^/]+)[.]parquet$',1) AS source_core,
                   i.initial_member_key AS candidate_key, i.owner, i.member_key AS fitted_key,
                   CASE WHEN i.status='outside_registered_footprint' THEN 'outside_registered_footprint'
                        WHEN s.unique_identity THEN 'unique_ground'
                        WHEN s.member_key IS NOT NULL THEN 'competing_ground' ELSE 'unresolved' END AS boundary_state
                   FROM inputs i LEFT JOIN new_states s ON i.member_key=s.member_key
                   WHERE i.initial_member_key IS NOT NULL""")
        db.execute(f"""CREATE TEMP VIEW candidate_ledger AS SELECT c.*,
                   CASE WHEN c.status='cross_owner_deferred' THEN coalesce(b.boundary_state,'unresolved')
                        ELSE c.status END AS final_disposition,
                   CASE WHEN b.boundary_state='unique_ground' THEN b.fitted_key END AS final_ground_key
                   FROM ({raw_ledger}) c LEFT JOIN boundary_lineage b
                   ON c.status='cross_owner_deferred' AND c.candidate_key=b.candidate_key
                   AND c.source_core=b.source_core""")
    else:
        db.execute(f"""CREATE TEMP VIEW candidate_ledger AS SELECT c.*,c.status AS final_disposition,
                    NULL::VARCHAR AS final_ground_key FROM ({raw_ledger}) c""")


def open_inventory(base, scope="all-owners"):
    """Expose native input rows, measured ground states and unresolved candidates.

    A published NSC object or Xiao row is an input identity. Only unambiguous
    membership evidence supplies its common physical ground-source key.
    """
    from .alias_closure_v25 import literal
    base=Path(base)
    identity=base/"v2.6/identity"/scope
    source=identity/"ground_external.duckdb"
    binding=read(identity/"receipt.json")
    ground_receipt=read(base/"v2.6/closure"/scope/"receipt.json")
    if binding["ground"]!=ground_receipt["catalogue_sha256"] or digest(source)!=binding["database"]:
        raise ValueError("Changed published identity links")
    db=open_mother(base,scope)
    try:
        old=base/"v2.5"
        for name,path in (("links",source),("nsc",old/"private_alias_closure/private_alias_inventory.duckdb"),
                          ("xiao",old/"private_xiao_linkage/comparison.duckdb")):
            db.execute(f"ATTACH {literal(path)} AS {name} (READ_ONLY)")
        resolution=identity/"resolution.json"
        if resolution.is_file() and read(resolution)["identity"]!=digest(identity/"receipt.json"):
            raise ValueError("Changed native resolution supplement")
        for name, parent, native_key, previous, alias_key, competing, no_solution in [
                ("nsc","nsc.supported","id","nsc.exact_links","alias","nsc.nsc_links",
                 "CASE WHEN p.official_has_finite_pm THEN 'published_nsc_only' ELSE 'unresolved' END"),
                ("xiao","xiao.xiao","index_xiao","xiao.accepted_links","index_xiao","xiao.candidate",
                 "'unresolved'")]:
            if resolution.is_file():
                files=identity/("compiled-"+name)/"resolution/*/resolution.parquet"
                db.execute(f"""CREATE TEMP VIEW {name}_input AS SELECT p.*,m.member_sha256 AS previous_ground_key,
                      s.new_ground_key,CASE WHEN s.state='frozen_exact' THEN m.member_sha256
                       WHEN s.state='increment_exact' THEN s.new_ground_key END AS physical_id,
                      coalesce(s.state,{no_solution}) AS solution_state FROM {parent} p
                      LEFT JOIN read_parquet({literal(files)}) s ON p.{native_key}=s.native
                      LEFT JOIN m0.accepted m ON m.src=s.v24_source""")
                continue
            db.execute(f"""CREATE TEMP VIEW {name}_input AS
                SELECT p.*,m.member_sha256 AS previous_ground_key,e.member_key AS new_ground_key,
                    CASE WHEN a.native IS NOT NULL AND e.native IS NULL THEN NULL
                         WHEN e.native IS NOT NULL THEN e.member_key ELSE m.member_sha256 END AS physical_id,
                    CASE WHEN a.native IS NOT NULL AND e.native IS NULL THEN 'competing_members'
                         WHEN e.native IS NOT NULL THEN 'increment_exact'
                         WHEN m.src IS NOT NULL THEN 'frozen_exact'
                         WHEN b.key IS NOT NULL THEN 'competing_members' ELSE {no_solution} END AS solution_state
                FROM {parent} p
                LEFT JOIN {previous} o ON o.{alias_key}=p.{native_key}
                LEFT JOIN m0.accepted m ON o.src=m.src
                LEFT JOIN (SELECT DISTINCT native FROM links.{name}_evidence) a ON a.native=p.{native_key}
                LEFT JOIN (SELECT native,member_key FROM links.{name}_evidence
                           WHERE ground_per_native=1 AND native_per_ground=1 AND v24_source IS NULL
                             AND old_state NOT LIKE 'competing%') e ON e.native=p.{native_key}
                LEFT JOIN (SELECT DISTINCT {alias_key} AS key FROM {competing}) b ON b.key=p.{native_key}""")
        attach_candidate_ledger(db,ground_receipt.get("boundary_supplement",False))
        return db
    except Exception:
        db.close()
        raise
