"""External evidence from Xiao V3. Freeze to DESI PM_SOURCE, independent of T.

Re-run DR16Q to Xiao positional gates. Compare exact DR16Q/legacy indices in
the old and incremental tables to the original FITS, including uncertainty.
"""
from pathlib import Path
import numpy as np,pandas as pd,os,sys,hashlib,json,collections
from astropy.io import fits
from scipy.spatial import cKDTree
from deep_pm.catalogue_v226 import sha
from deep_pm.footprint_qso_v24 import unique,valid
from v228_pairs import describe
v=Path(os.environ['v']);b=v.parent
xfile=b.parent/'proper_motion/desipm.fits'
dr=Path(os.environ['DR16Q'])
def sky(a,d):
 a,d=np.radians(a),np.radians(d)
 return np.column_stack((np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)))
def coords(t):return sky(t.ra.values,t.dec.values)
def summary(z):
 if len(z)<10:return dict(n=len(z))
 return dict(n=len(z),**describe(z))
def prepare():
 root=b/'v2.4/joint/assessment/qso'
 oldpath=root/'private_final_spectral_pairing.parquet'
 assert sha(oldpath)==json.loads((root/'v24_spectral_pairing_summary.json').read_bytes())['private_pair_sha256']
 p=b/'v2.6/private_spectra/incremental_three.parquet'
 fields=['ra','dec','q','reference_r','xiao_external','xiao_pm_e','xiao_pm_n','xiao_se_e','xiao_se_n']
 f=pd.read_parquet(oldpath,columns=fields+['origin'])
 f['q']=np.arange(len(f))
 add=pd.read_parquet(p,columns=fields)
 add['origin']='increment'
 a=pd.concat([f,add],ignore_index=True)
 assert len(a)==3063257 and a.q.is_unique
 a=a[a.xiao_external.notna()].copy()
 a['xrow']=a.xiao_external.astype('int64')
 a=a.sort_values('xrow').reset_index(drop=True)
 return a
def close(m):
 return float(np.max(m)) if len(m) else None
def scan():
 labels=prepare();print('X archives',len(labels),labels.origin.value_counts().to_dict())
 with fits.open(dr,memmap=True) as h:
  t=h[1].data
  assert len(t)==750414
  u=sky(t['RA'],t['DEC'])
  r=np.asarray(t['PSFFLUX'][:,2],float)
  r=22.5-2.5*np.log10(np.where(r>0,r,np.nan))
  z=np.asarray(t['Z'],float)
 tree=cKDTree(u)
 # Independent matched-row and raw proper-motion checks for all old pairings.
 akey=labels.xrow.to_numpy()
 flags=collections.Counter()
 chunks=[]
 tested=0
 arc=180*3600/np.pi;limit=2*np.sin(.65/arc)
 fields=['PMRA','PMDEC','PMRA_ERR','PMDEC_ERR']
 sourceinfo={}
 ref=labels[['xiao_pm_e','xiao_pm_n','xiao_se_e','xiao_se_n']].to_numpy(float)
 maxdiff=np.zeros(4);rsep=np.zeros(len(akey));mag=np.zeros(len(akey))
 raw=labels[['ra','dec']].to_numpy()
 stats=collections.Counter()
 before=xfile.stat()
 assert before.st_size==46955050560
 with fits.open(xfile,memmap=True,character_as_bytes=True) as h:
  t=h[1].data
  assert len(t)==268314513
  sourceinfo={f:h[1].columns[f].unit for f in fields+['MJD_SDSS','MJD_DESI','MAG_R']}
  for start in range(0,len(t),500000):
   if start%20000000==0:print('V3',start)
   bch=t[start:start+500000]; end=start+len(bch)
   a,d=bch['RA'].astype(float),bch['DEC'].astype(float)
   desi=np.char.strip(bch['PM_SOURCE'].astype('U8'))=='DESI'
   stats['DESI']+=int(desi.sum())
   ij=slice(np.searchsorted(akey,start),np.searchsorted(akey,end))
   rows=akey[ij]-start
   if len(rows):
    p=np.array([bch[f][rows].astype(float) for f in fields]).T
    stats['non_DESI_links']+=int((~desi[rows]).sum())
    stats['nonpositive_errors']+=int((p[:,2:]<=0).any(axis=1).sum())
    flags.update(bch['FLAG'][rows].astype(str).tolist())
    maxdiff=np.maximum(maxdiff,abs(ref[ij]-p).max(axis=0))
    rsep[ij]=2*arc*np.arcsin(np.linalg.norm(sky(*raw[ij].T)-sky(a[rows],d[rows]),axis=1)/2)
    mag[ij]=bch['MAG_R'][rows]
    tested+=len(rows)
   # Retain all candidates up to gate+margin; query around each DR16Q
   # rather than imposing any motion or morphology threshold.
   pos=np.flatnonzero(np.isfinite(a)&np.isfinite(d)&(np.abs(d)<=90))
   xyz=sky(a[pos],d[pos])
   dist,k=tree.query(xyz,distance_upper_bound=limit,k=1,workers=4)
   near=np.flatnonzero(np.isfinite(dist))
   if not len(near):continue
   fromq=tree.query_ball_point(xyz[near],limit,workers=3)
   q=np.fromiter((i for seq in fromq for i in seq),dtype='i8')
   j=np.repeat(near,[len(seq) for seq in fromq])
   take=pos[j]
   delta=2*arc*np.arcsin(np.linalg.norm(xyz[j]-u[q],axis=1)/2)
   chunks.append(pd.DataFrame(dict(q=q,external=take+start,ra=a[take],dec=d[take],desi=desi[take],
    mag=bch['MAG_R'][take].astype(float),separation=delta,
    **{k:bch[f][take].astype(float) for k,f in zip(['pm_e','pm_n','se_e','se_n'],fields)})))
 assert tested==len(labels) and (xfile.stat().st_size,xfile.stat().st_mtime_ns)==(before.st_size,before.st_mtime_ns)
 labels['x_r']=mag
 y=pd.concat(chunks,ignore_index=True)
 y['valid']=valid(y)
 accepted=unique(y[y.desi].copy(),True)
 print('matches',len(accepted),tested,stats,maxdiff,rsep.max())
 assert np.all(maxdiff<1e-5) and stats['non_DESI_links']==0 and stats['nonpositive_errors']==0 and rsep.max()<=1.00001
 y1=y[y.separation<=1]
 summary=dict(rows=len(t),bytes=before.st_size,units=sourceinfo,flags={k:v for k,v in flags.items() if v>=10},
  verified=tested,maxdiff=maxdiff.tolist(),maxsep=float(rsep.max()),dr16q=750414,within1=int(y1.q.nunique()),
  desi_within1=int(y1[y1.desi].q.nunique()),other_within1=int(y1[~y1.desi].q.nunique()),accepted=len(accepted),
  collision=len(labels)-labels.xrow.nunique(),**stats)
 accepted['dr_r']=r[accepted.q];accepted['z']=z[accepted.q]
 labels[['q','origin','xrow','x_r']].to_parquet(v/'private_external.parquet',index=False)
 accepted.to_parquet(v/'private_dr16.parquet',index=False)
 summary['hash_dr16']=sha(v/'private_dr16.parquet');summary['hash_X']=sha(v/'private_external.parquet')
 summary['data']=sha(xfile)
 with (v/'v3-audit.json').open('x') as fp:json.dump(summary,fp,allow_nan=False)
def score():
 s=json.loads((v/'v3-audit.json').read_text())
 assert sha(v/'private_external.parquet')==s['hash_X'] and sha(v/'private_dr16.parquet')==s['hash_dr16']
 x=pd.read_parquet(v/'private_dr16.parquet');lx=pd.read_parquet(v/'private_external.parquet')
 a=pd.read_parquet(b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',columns=['external','q','valid','pm_e','pm_n'])
 q=pd.read_parquet(v/'census/qso.parquet',columns=['physical_id','E','N','pm_e','pm_n','r','sd6','star','span_years','competition','reference_used','passes'])
 old=pd.read_parquet(b/'v2.23/private_quality_frozen.parquet',columns=['physical_id','ve','vn'],filters=[('spec','=',True)])
 proof=q.merge(old,validate='1:1')
 assert len(proof)==len(q)
 bits=[proof.r.lt(23.5),proof.sd6,proof.star.ge(.8),~proof.competition,~proof.reference_used,proof.span_years.ge(10),proof.ve.le(100)&proof.vn.le(100)]
 s['bits']=[int((m.fillna(False).astype(bool)!=proof.passes.astype('int64').floordiv(1<<k).mod(2).astype(bool)).sum()) for k,m in enumerate(bits)]
 j=a.loc[a.valid&np.isfinite(a.pm_e+a.pm_n),['external','q']].merge(q,left_on='external',right_on='physical_id',validate='1:1').merge(lx,on='q',validate='1:1')
 j=j[j.origin.isin(['DR16Q','both'])].copy()
 s['x_duplicate_after_union']=int(j.xrow.duplicated(keep=False).sum())
 j=j.loc[~j.xrow.duplicated(keep=False)]
 m=x.rename(columns=dict(q='drid',pm_e='xe',pm_n='xn',external='xrow')).merge(j,on='xrow',validate='1:1')
 s['A_dr']=len(j);s['common']=len(m)
 for tag,tab in [('allX',x),('same',m)]:
  s[tag]={}
  for fld in ['mag','dr_r']+(['r'] if tag=='same' else []):
   g=tab.loc[tab[fld].gt(16)&tab[fld].lt(21.5)]
   if tag=='allX':s[tag][fld]={'X':summary(g[['pm_e','pm_n']].to_numpy())}
   else:s[tag][fld]={k:summary(g[f].to_numpy()) for k,f in [('X',['xe','xn']),('J',['pm_e','pm_n']),('T',['E','N'])]}
 with (v/'raw.json').open('x') as fp:json.dump(s,fp,allow_nan=False,indent=2)
if __name__=='__main__':
 if sys.argv[1]=='scan':scan()
 else:score()
