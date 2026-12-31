"""Bounded independent read of local masks, snapshot keys and original metadata."""
from pathlib import Path
import json,os,sys,hashlib
import pandas as pd,numpy as np,pyarrow.parquet as pq
import duckdb
from astropy.io import fits
from deep_pm.catalogue_v226 import sha
v=Path(os.environ['v']);b=v.parent
s=json.loads((v/'v3-audit.json').read_text())
assert s['maxdiff']==[0.]*4 and s['data']=='90d2c2d31bab7812ee639ba9bbc8ba03bcdbf68c6433a22cf9ff79863bd01a5f'
for name,k in [('external','hash_X'),('dr16','hash_dr16')]:
 assert sha(v/('private_'+name+'.parquet'))==s[k]
x=pd.read_parquet(v/'private_dr16.parquet')
assert x.q.is_unique and x.external.is_unique and x.desi.all() and x.valid.all()
p=b.parent/'proper_motion/desipm.fits'
dr=Path(os.environ['DR16Q'])
use=x.iloc[np.random.default_rng(228).choice(len(x),500,replace=False)]
from astropy.coordinates import SkyCoord
from astropy import units as u
with fits.open(p,memmap=True,character_as_bytes=True) as h,fits.open(dr,memmap=True) as l:
 r=h[1].data[use.external.to_numpy(int)];q=l[1].data[use.q.to_numpy(int)]
 assert len(r)==len(q)==500
 assert (np.char.strip(r['PM_SOURCE'].astype('U8'))=='DESI').all()
 d=SkyCoord(r['RA']*u.deg,r['DEC']*u.deg).separation(SkyCoord(q['RA']*u.deg,q['DEC']*u.deg)).arcsec
 np.testing.assert_allclose(d,use.separation,atol=1e-8,rtol=0.)
 for name,k in [('pm_e','PMRA'),('pm_n','PMDEC'),('se_e','PMRA_ERR'),('se_n','PMDEC_ERR')]:
  np.testing.assert_array_equal(use[name],r[k])
 epochs={k:np.percentile(r[k],[0,50,100]).tolist() for k in ['MJD_SDSS','MJD_DESI']}
summary=dict(matches=len(r),max_arcsec=float(abs(d-use.separation).max()),epoch_input=epochs,sha_X=s['data'],sha_dr16=sha(dr))
path=v/'raw_identity.json'
with path.open('x') as f:json.dump(summary,f,allow_nan=False)
print('independent',summary)
