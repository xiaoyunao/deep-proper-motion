"""P1 opportunity freeze. Private index and salt never leave PScratch."""
import os,hashlib,secrets,json
from pathlib import Path
import numpy as np
import pandas as pd
import healpy as hp
from test_v228_pairs import footprint,sha
assert __debug__ and os.environ.get('SLURM_JOB_ID')
b=Path(os.environ['b']);u=b/'v2.28';v=b/'v2.29';a=v/'attr';a.mkdir(exist_ok=True)
pub=v/'public';pub.mkdir(exist_ok=True)
files=dict(old='v2.4/joint/assessment/qso/private_final_spectral_pairing',extra='v2.6/private_spectra/incremental_three',nominal='v2.6/private_spectra/matterhorn_nominal',spectra='v2.9/adopted/v2.8/adoption/science/private_spectra',current='v2.28/census/qso',quality='v2.23/private_quality_frozen')
pins=json.loads((u/'paired_audit.json').read_bytes())['hashes']
def read(key,cols):
 p=b/(files[key]+'.parquet')
 assert sha(p)==pins[key],key
 return pd.read_parquet(p,columns=cols.split())
def parent():
 cols='ra dec reference_r xiao_pm_e xiao_pm_n sdss_runs joint_span'
 x=read('old',cols+' q origin nsc_nights')
 y=read('extra',cols+' q ZWARN')
 z=read('nominal','ra dec TARGETID isolated_target prior_nominal_neighbor')
 assert len(z)==2986481 and z.TARGETID.is_unique
 z=z[~z.prior_nominal_neighbor].reset_index(drop=True)
 t=z[z.isolated_target]
 assert (t.index.to_numpy()+len(x)==y.q).all()
 np.testing.assert_array_equal(t[['ra','dec']].values,y[['ra','dec']].values)
 x['raw']=x.q.astype(str);x.q=np.arange(len(x));y['origin']='increment'
 y['raw']=t.TARGETID.astype(str).to_numpy()
 f=pd.concat([x,y],ignore_index=True)
 assert len(f)==3063257 and f.q.is_unique
 f['tile']=hp.ang2pix(8,f.ra.values,f.dec.values,lonlat=True)
 f['wherebits'],area,grid=footprint(f,u/'area')
 print('area',area,'grid',grid,'nominal increment',len(z),len(y))
 return f
def freeze():
 f=parent()
 g=read('spectra','q external mode separation valid ra dec pm_e pm_n').rename(columns={'ra':'gra','dec':'gdec'})
 g=g.loc[g.valid&np.isfinite(g.pm_e+g.pm_n)]
 assert len(g)==2753187 and g.external.is_unique and g.q.is_unique and g.q.isin(f.q).all()
 t=read('current','physical_id E N status runs nights baseline passes pointlike competition edge')
 t=t.merge(g[['external','q']],left_on='physical_id',right_on='external',validate='1:1')
 assert len(t)==2325668
 t['matched']=np.isfinite(f.set_index('q').xiao_pm_e.reindex(t.q).values+f.set_index('q').xiao_pm_n.reindex(t.q).values)
 assert t.matched.sum()==1611231
 t[['physical_id','matched']].to_parquet(a/'signed.parquet',index=False)
 f=f.merge(g,on='q',how='left',validate='1:1').merge(t.drop(columns=['external','physical_id','matched']),on='q',how='left',validate='1:1')
 f['X']=np.isfinite(f.xiao_pm_e+f.xiao_pm_n)
 f['T']=np.isfinite(f.E+f.N)
 f['band']=np.floor(f.reference_r.fillna(-1)).astype(int)
 f['opp']=((f.wherebits&11)==11)&f.reference_r.ge(21)&f.reference_r.lt(23.5)
 f['quad']=np.select([f.X&f['T'],f.X,f['T']],['both','onlyX','onlyT'],'none')
 m=f[f.opp & (f.band==22) & (f.quad=='onlyX')]
 assert len(m)==132885
 salt=a/'salt'
 if not salt.exists():
  with salt.open('xb') as fp:fp.write(secrets.token_bytes(32))
 data=salt.read_bytes()
 keys=[hashlib.sha256(data+('%s:%s:%d'%i).encode()).hexdigest() for i in zip(m.origin,m.raw,m.q)]
 assert len(set(keys))==132885
 target=a/'frozen.csv.gz'
 if target.exists():assert pd.read_csv(target).key_sha256.tolist()==keys
 else:
  pd.DataFrame({'key_sha256':keys}).to_csv(target,index=False)
  target.chmod(0o400)
 f.to_parquet(a/'base.parquet',index=False)
 print('identity freeze',len(keys),f.external.dtype, f[f.opp].groupby(['band','quad']).size().to_dict(),m['mode'].fillna('missing').value_counts().to_dict())
 print('keyed',m.groupby('origin').size().to_dict())
 if not (a/'freeze.json').exists():
  (a/'freeze.json').write_text(json.dumps(dict(frozen=sha(target),base=sha(a/'base.parquet'),grid=sha(u/'area/private_opportunity.npy'),signed=sha(a/'signed.parquet'))))
if __name__=='__main__':freeze()
