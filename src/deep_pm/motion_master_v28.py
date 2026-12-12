"""Single session entry point over the signed original master and accepted amendments."""
from pathlib import Path
import duckdb
from .alias_closure_v25 import literal
from .io import read_summary,digest


def open_master(base, *, staged=False):
    base=Path(base)
    old=base/"v2.7/main-production/closure/master.duckdb"
    w=base/"v2.8/adoption"
    filename="staged.json" if staged else "release.json"
    if not (w/filename).is_file():
        if staged:
            raise FileNotFoundError(w/filename)
        return duckdb.connect(str(old),read_only=True)
    receipt=read_summary(w/filename)
    if digest(base/"v2.7/main-production/master_catalogue.json")!=receipt["parent_manifest"]:
        raise ValueError("Different parent catalogue")
    if digest(w/"amendments.duckdb")!=receipt["amendment_database"]:
        raise ValueError("Different adopted motion amendments")
    db=duckdb.connect()
    db.execute(f"ATTACH {literal(old)} AS parent_cat (READ_ONLY)")
    db.execute(f"ATTACH {literal(w/'amendments.duckdb')} AS changed (READ_ONLY)")
    # The frozen parent views resolve their nested, unqualified names in this catalogue.
    db.execute("SET search_path='memory.main,parent_cat.main'")
    db.execute("""CREATE TEMP VIEW master AS SELECT p.* FROM parent_cat.master p
               ANTI JOIN changed.aliases a ON a.previous_id=p.physical_id WHERE p.key_id>=0
               UNION ALL BY NAME SELECT * FROM changed.additions WHERE key_id<0""")
    db.execute("CREATE TEMP VIEW motion_aliases AS FROM changed.aliases")
    db.execute("CREATE TEMP VIEW motion_member_origins AS FROM changed.member_origins")
    return db

