"""Pinned exporters. Keep a private column projection for independent readback."""
import os, sys, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path("kit/sky").resolve()))
import export_sky as es
import export_pair as ep
import pandas as pd
import pyarrow.parquet as pq
import pyarrow.compute as pc
v=Path(os.environ["v"])
root=Path(os.environ["b"])
assert __debug__ and os.environ["SLURM_JOB_ID"]
sample=sys.argv[1]
out=v/"public/sky"/sample
raw=v/"raw"/(sample+".parquet")

def parallel(root):
    from deep_pm.catalogue_v227 import Catalogue
    from deep_pm.widescore_v227 import _roles
    cat=Catalogue(root/'v2.27/release.json')
    assert cat.signature==es.RELEASE and len(cat.records)==2266
    labels,_=_roles(root)
    assert labels.index.is_unique
    cols=es.BASE+"historical_role spec competition reference_used held".split()
    def part(key):
        f=pq.ParquetFile(cat.bound(key))
        sets=[]
        for b in f.iter_batches(columns=cols,batch_size=65536,use_threads=False):
            q=b.filter(pc.and_(pc.equal(b.column("historical_role"),"galaxy"),pc.invert(b.column("spec"))))
            if q.num_rows:
                a=q.to_pandas(use_threads=False)
                sets.append(a.loc[es.strict_mask(a,labels),es.BASE].copy())
        cat.bound(key)
        return sets
    keys=sorted(cat.records)
    paths=[]
    with ThreadPoolExecutor(min(9,int(os.environ["NCPU"]))) as pool:
        for i in range(0,len(keys),64):
            p=v/'raw'/f'held{i}.parquet'
            ck=p.with_suffix(".sha")
            if ck.exists():
                assert ck.read_text()==es.digest(p)
            else:
                t=[a for batch in pool.map(part,keys[i:i+64]) for a in batch]
                (pd.concat(t,ignore_index=True) if t else pd.DataFrame(columns=es.BASE)).to_parquet(p,index=False)
                ck.write_text(es.digest(p))
            paths.append(p)
            print("signed",min(i+64,len(keys)))
    return pd.concat([pd.read_parquet(p) for p in paths],ignore_index=True)

def remember(loader):
    def wrap(*args):
        ck=raw.with_suffix('.sha')
        if ck.exists():
            assert ck.read_text()==es.digest(raw)
            return pd.read_parquet(raw)
        d=loader(*args)
        d.to_parquet(raw,index=False)
        ck.write_text(es.digest(raw))
        return d
    return wrap
ep.load=remember(ep.load)
es.galaxies=remember(parallel)
es.qso=remember(es.qso)
sys.argv=[sys.argv[0],"--root",str(root),"--repo","frozen","--out",str(out)]
if sample=="pair":
    ep.main()
else:
    sys.argv+=["--sample",sample]
    es.main()
