"""Read the scoped T research catalogue only; no implicit lookup in the parent."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

def skybox(a,bounds):
    lo,hi,s,n=map(float,bounds)
    if not(0<=lo<=360 and 0<=hi<=360 and lo!=hi and -90<=s<n<=90):
        raise ValueError('Use two distinct longitudes and increasing declination')
    r=a.ra.between(lo,hi,inclusive='left') if lo<hi else (a.ra>=lo)|(a.ra<hi)
    return r&(a.dec>=s)&(a.dec<n)

class Research:
    def __init__(self,entry,verify=True):
        p=Path(entry)
        self.root=p.parent
        if verify and p.with_suffix('.sha256').read_text().strip()!=sha(p):
            raise ValueError('changed receipt')
        self.meta=json.loads(p.read_text())
        self.verify=verify
        self.checked=set()
        if self.meta['method']!='T':raise ValueError('wrong product')
        self.index=pd.read_parquet(self.bound(self.meta['index']))
        if not self.index.physical_id.is_unique:raise ValueError('ambiguous ID')
    def bound(self,name):
        p=self.root/name
        if self.verify and name not in self.checked:
            if sha(p)!=self.meta['sha'][name]:raise ValueError('changed partition')
            self.checked.add(name)
        return p
    def query(self,physical_id=None,bounds=None):
        a=self.index
        if physical_id is None and bounds is None:raise ValueError('supply ID or sky bounds')
        if physical_id is not None:a=a[a.physical_id==physical_id]
        if bounds is not None:a=a[skybox(a,bounds)]
        if a.empty:
            return pd.DataFrame([dict(status='not_processed',physical_id=physical_id)])
        rows=[]
        for name,u in a.groupby('part'):
            f=self.meta['files'][name]['ground']
            b=pd.read_parquet(self.bound(f))
            rows.append(u.merge(b[['physical_id','E','N','cov','response','parts','photo','runs','nights','baseline','neff']],
                                on='physical_id',validate='one_to_one',how='left'))
        r=pd.concat(rows,ignore_index=True)
        if not np.isfinite(r[['E','N']]).all(axis=None):raise ValueError('missing ground fit')
        if self.meta['applied']:raise ValueError('unexpected frame change')
        r['pmra'],r['pmdec']=r.E,r.N
        r['zero_applied']=False
        r['epoch']=2015.5
        r['weight_version']=self.meta['W']
        r['error_version']=self.meta['E']
        return r
    def members(self,physical_id):
        a=self.index[self.index.physical_id==physical_id]
        if a.empty:raise KeyError('not processed')
        spec=self.meta['files'][a.part.iat[0]]
        v=pd.read_parquet(self.bound(spec['panel']),filters=[('physical_id','==',physical_id)])
        h=pd.read_parquet(self.bound(spec['influence']),filters=[('detection_id','in',v.detection_id.tolist())])
        r=v.merge(h,on='detection_id',validate='one_to_one',suffixes=('_input',''))
        if len(r)!=a.count_visit.iat[0]:raise ValueError('member gap')
        return r

def mean_covariance(rows,w):
    """Return [E,N] measurement and shared covariance. Weights can be signed."""
    if not rows.physical_id.is_unique:raise ValueError('combine aliases first')
    w=np.asarray(w,float)
    c=np.stack(rows['parts']).reshape(-1,5,4,4)
    v=np.einsum('n,nij->ij',w*w,c[:,[0,1,2,4]].sum(1))
    r=np.stack(rows.response).reshape(-1,48,4)
    u=np.einsum('n,ndi->di',w,r)
    ix=np.ix_([1,3],[1,3])
    return v[ix],(u.T@u/47)[ix]
