from pathlib import Path
import os,json,sys,hashlib,importlib.metadata as md
assert os.environ["SLURM_JOB_ID"] and __debug__
b=Path(os.environ['b'])
v=Path(os.environ['v'])
def size(s):return (b/s).stat().st_size
keys=['v2.29/attr/base.parquet','v2.29/attr/classified.parquet','v2.28/census/qso.parquet','v2.23/private_quality_frozen.parquet','v2.28/area/private_opportunity.npy']
from deep_pm.catalogue_v227 import Catalogue
cat=Catalogue(b/'v2.27/release.json')
assert cat.signature=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
c=json.loads(next(v.glob('cold-*.json')).read_bytes())
assert c['cold'] and c['entry']==cat.signature and c['cov_max']<1.e-9
info=dict(python=sys.version.split()[0],packages={pkg:md.version(pkg) for pkg in ('numpy','pandas','scipy','astropy','duckdb','pyarrow','healpy')},read_sizes=[size(k) for k in keys],signed_bytes=sum(a['bytes'] for a in cat.records.values() if isinstance(a['bytes'],int)),cold={k:c[k] for k in ['entry','partitions','files','cov_max','members','bundle']})
print(info)
(v/'public/runtime.json').write_text(json.dumps(info))
