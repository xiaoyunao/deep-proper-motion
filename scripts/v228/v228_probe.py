import sys,os,json
from pathlib import Path
import pyarrow.parquet as pq
from astropy.io import fits
b=Path(os.environ['b'])
f=json.loads((b/'v2.27/release.json').read_bytes())
for m in ['v2.23/private_quality_frozen','v2.23/private_cluster_check','v2.26/research','v2.9/adopted/v2.8/adoption/science/private_spectra','v2.4/joint/native-area/private_supported_points_40','v2.24/private_roles','v2.16/new/private_cluster','v2.27/'+next(iter(f['parts'].values()))['path'][:-8]]:
 p=b/(m+'.parquet')
 if p.exists():
  a=pq.ParquetFile(p)
  print(m,a.metadata.num_rows,','.join(a.schema_arrow.names))
with fits.open(b.parent/'proper_motion/desipm.fits',memmap=True) as h:
 print(h[1].header['NAXIS2'],h[1].columns.names)
print('batches',str(next(iter(f['batches'].values())))[:190])
print('release keys',list(f))
print('part',list(next(iter(f['parts'].values()))))
print('old index',json.loads((b/'v1.7/meeting-2e4a04a/xiao_epoch_index_receipt.json').read_bytes())['output_sha256'])
