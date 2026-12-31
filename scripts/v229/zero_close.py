"""Independent cold closure of the signed physical replay in native angular units."""
from pathlib import Path
import json,hashlib,os
import pandas as pd,numpy as np
def sha(x):
    h=hashlib.sha256()
    with x.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def main():
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    d=Path(os.environ['v'])/'zero';out=d.parent/'public'
    h=json.loads((d/'visits.json').read_text())
    assert [sha(d/k) for k in ['visits.parquet','pairs.parquet']]==h['hash']
    names='physical_id kind group epoch night detector_id mjd survey pointlike label dcr_on static_on mag_on geom chrom magok active obs_gi r dc dm ze zn'.split()
    terms=['ref','dcr','static','mag','local']
    f=pd.read_parquet(d/'visits.parquet',columns=names+[k+a for k in terms for a in 'EN']+[k+a for k in ('raw','J','T') for a in 'en'])
    assert len(f)==h['visits']
    for name,obs,pivot in [('dc','obs_gi',.7),('dm','r',21.)]:
        sel=f[obs].notna()
        np.testing.assert_allclose(f.loc[sel,name],f.loc[sel,obs]-pivot,rtol=0,atol=1e-5)
    for axis in 'EN':
        a=f['raw'+axis.lower()]-sum(f[k+axis] for k in terms)
        f['close'+axis]=np.abs(a-f['T'+axis.lower()])
        assert f['close'+axis].max()<1.e-3
    p=pd.read_parquet(d/'pairs.parquet',columns=['physical_id','kind','Te','Tn','dt','sigE','sigN','sigEN'])
    assert np.all((p.sigE*p.sigN-p.sigEN**2)>0)
    t=f[f.geom].sort_values('mjd').drop_duplicates(['physical_id','kind','epoch'])
    g=t.groupby(['physical_id','kind'])
    q=p.set_index(['physical_id','kind'])
    assert (g.size()>1).sum()==len(q) and q.index.is_unique
    first=g.first().reindex(q.index);last=g.last().reindex(q.index)
    np.testing.assert_allclose(last.mjd-first.mjd,q.dt,rtol=0,atol=1.e-8)
    rows=[]
    for (point,k),w in f.groupby(['pointlike','kind']):
        row=dict(pointlike=point,kind=k,n=len(w),ids=w.physical_id.nunique(),groups=w.group.nunique(),epochs=w.epoch.nunique(),max_component_error_mas=w[['closeE','closeN']].max().max())
        for tag in ('dcr_on','static_on','mag_on','geom','chrom','magok','active'):row[tag]=w[tag].sum()
        for axis in 'EN':
            for term in terms:
                x=w[term+axis]
                if term in ('dcr','static','mag'):x=x[w[term+'_on']]
                if len(x)>=10:
                    row[term+axis+'_med']=x.median();row[term+axis+'_rms']=np.sqrt((x*x).mean())
        if row['ids']>=10:rows.append(row)
    pd.DataFrame(rows).to_csv(out/'03_geometry_sky_roles.csv',index=False)
    print('Native closure',len(f),len(p),len(rows),max(r['max_component_error_mas'] for r in rows))
if __name__=='__main__':main()
