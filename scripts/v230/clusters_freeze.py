"""v2.30 P2.1–P2.3. Seal metadata-only cluster arms before opening motions."""
import os
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import groups as g
from v228_stars import cache
from deep_pm.stellar_cluster_v216 import _phot, _regions, CMD_SHA, reciprocal

assert os.getenv('SLURM_JOB_ID') and __debug__
ROOT = Path(os.environ['v']) / 'clusters'
PUB = ROOT.parent / 'public/clusters'
DESIGN = Path(__file__).with_name('clusters_design.json')
DSHA = 'a868a6862fc68fe76108b7c16e5ca90d6ba9d174cd0658121bede3ee391b31cf'
assert g.sha(DESIGN)==DSHA
IDS = (2,6,8,10)
META = 'physical_id partition ra_deg dec_deg r obs_gi pointlike runs run nights member_sha component competition'.split()
def required(path):
    assert path.exists() and not path.is_symlink()
    return path

def geometry(mask,c,limits,new):
    # Preserve the old area's exact numerical integration grid.
    old=g.area(mask,c,limits)
    mid=np.sqrt(np.mean(np.square(new)))
    sub=g.area(mask,c,(*new[:1],mid,mid,new[1]))
    return dict(zip(['on','old','inner','outer','new'],[old[0],old[1],sub[0],sub[1],sub.sum(0)]))

def match(t,x):
    u=g.unit(t.ra_deg,t.dec_deg)
    a,j=cKDTree(x).query(u,k=2)
    back,k=cKDTree(u).query(x[j[:,0]],k=2)
    return ((a[:,0]<=g.ARC)&(k[:,0]==np.arange(len(t)))&
            ((a[:,1]-a[:,0])>.3*g.ARC)&((back[:,1]-back[:,0])>.3*g.ARC))

def lock_arm(z,new):
    extension=z.radius.between(*new,inclusive='left')
    assert not ((z.on&z.off)|(extension&(z.on|z.off))).any()
    mid=np.sqrt(np.mean(np.square(new)))
    z['arm']=np.select([z.on,z.off,extension&(z.radius<mid),extension],
                       ['on','old','inner','outer'],default='out')
    return z

def uniform(mask,i,f,x,xtree):
    c=f['center']
    d=g.REPORT['clusters'][f['name']]
    lim=np.asarray(d['limits'])
    new=f['radius']*np.array([1.2,np.sqrt(2.43)])
    ar=geometry(mask,c,lim,new)
    np.testing.assert_allclose([ar['on'],ar['old']],d['area'],atol=1e-10)
    t=g.load('private_cut_%02d.parquet'%i,columns=META)
    assert t.physical_id.is_unique
    t['support']=g.observed(mask,t.ra_deg,t.dec_deg)
    t['common']=match(t,x[xtree.query_ball_point(g.unit(*c),(f['reach']+.03)*np.pi/180)])
    z,selected,bins=g.cmd(t,c,lim,d['alpha'])
    np.testing.assert_allclose(bins,d['mode_bins'])
    original=g.load('private_actors_%02d.parquet'%i,columns=['physical_id','common'])
    for k in original:
        np.testing.assert_array_equal(z[k][selected].to_numpy(),original[k].to_numpy())
    assert hashlib.sha256('\n'.join(sorted(original.physical_id)).encode()).hexdigest()==d['identity_sha']
    ok=(z.support&z.obs_gi.between(-.4,2.4,inclusive='left')&~z.physical_id.str[-1].isin(list('02468ace')))
    grid=np.floor(5*(z.obs_gi.to_numpy(float)+.4))
    keep=np.zeros(len(z),bool)
    for lo,col in bins:
        keep|=(ok&z.r.between(lo,lo+.5,inclusive='left')&(grid==round((col+.4)*5))).to_numpy(bool)
    np.testing.assert_array_equal(selected,keep&(z.on|z.off))
    z=lock_arm(z,new)
    z=z.loc[keep&z.arm.ne('out')].copy()
    return z,dict(cluster=f['name'],limits=lim,new=new,area=ar,reference=f['gaia'],
                  external=np.diag(np.square(f['sigma'])),mode_bins=bins,center=c,
                  EBV_cluster=f['ebv'],origin=i,old_n=len(original))

def ngc(mask):
    # Match optical CMD against the full historical v2.12 parent, before intersecting T.
    p,path=_phot(g.PS)
    assert g.sha(path.parent/'sample_registration.json')==CMD_SHA
    tables=[]
    for part in _regions(g.PS)['cores']:
        path=g.PS/'v2.12/production/delta'/(part+'.parquet')
        assert g.sha(path)==g.read(path.with_suffix('.json'))['sha']
        u=pd.read_parquet(path,columns=['physical_id','ra_deg','dec_deg'])
        tables.append(u[(abs(u.ra_deg-g.OLD[0])<.6)&(abs(u.dec_deg-g.OLD[1])<.5)])
    t=pd.concat(tables,ignore_index=True)
    assert t.physical_id.is_unique
    a,b=reciprocal(g.unit(p.ra,p.dec),g.unit(t.ra_deg,t.dec_deg))
    h=p.iloc[a].copy()
    h['physical_id']=t.physical_id.to_numpy()[b]
    h=h.loc[h.cmd_v20&h.r0.between(18.,23.,inclusive='left')].copy()
    h['on']=h.radius.between(*g.LIMITS[:2],inclusive='left')
    h['off']=h.radius.between(*g.LIMITS[2:],inclusive='left')
    h['stratum']=h.ra.gt(g.OLD[0]).astype(int)+2*h.dec.gt(g.OLD[1]).astype(int)+4*h.radius.ge(.145).astype(int)
    h['faint']=h.r0.ge(21)
    new=(.330,np.sqrt(.330**2+.210**2-.075**2))
    h=lock_arm(h,new)
    h=h.loc[h.arm.ne('out')&g.observed(mask,h.ra,h.dec)].copy()
    u=g.load('private_cut_06.parquet',columns=META)
    z=h.merge(u,on='physical_id',validate='one_to_one')
    base=g.load('private_historical_ngc.parquet',columns=['physical_id','on','faint','stratum'])
    old=z.loc[z.on|z.off].set_index(g.KEY).loc[base.physical_id]
    # Keep exactly the original roster, even if additional parent IDs are present.
    assert len(old)==len(base)==1606
    for k in ('on','faint','stratum'):
        np.testing.assert_array_equal(old[k],base[k])
    z=z.loc[z.physical_id.isin(base.physical_id)|~(z.on|z.off)].copy()
    assert np.array_equal([(z.on&~z.faint).sum(),(z.on&z.faint).sum(),
                           (z.off&~z.faint).sum(),(z.off&z.faint).sum()],[818,700,29,59])
    return z.drop(columns=['ra','dec']),dict(cluster='NGC 5466',limits=g.LIMITS,new=new,origin=6,
          area=geometry(mask,g.OLD,g.LIMITS,new),center=g.CENTER,geometry=g.OLD,reference=g.VALUE,
          external=g.EXTERNAL,old_n=1606,photometric_parent=len(p),recoverable_parent=len(h))

def run():
    for path in [ROOT,PUB]:path.mkdir(mode=0o700,parents=True,exist_ok=True)
    mask,sig=g.selection_mask(g.PS)
    assert sig==g.REPORT['mask']
    x=g.load('private_x.parquet',columns=['xx','xy','xz']).to_numpy()
    tree=cKDTree(x)
    registrations={}
    pool=[]
    for i in (*IDS,'ngc'):
        key=str(i)
        path=ROOT/('arm_'+key+'.parquet')
        def produce():
            return ngc(mask) if i=='ngc' else uniform(mask,i,list(g.fields())[i],x,tree)
        ticket=dict(parent=g.PIN,design=DSHA,input=g.sha(g.SEAL),freeze=g.sha(__file__),key=key)
        z,meta=cache(path,ticket,produce)
        registrations[key]=dict(meta=meta,hash=g.sha(path))
        pool.append(z[['physical_id','partition','member_sha']])
        print('sealed',key,z.arm.value_counts().to_dict(),flush=True)
    g.save(ROOT/'seal.json',dict(design=DSHA,selection=g.sha(__file__),parent=g.PIN,
                                source=g.sha(g.SEAL),records=registrations))
    members=pd.concat(pool).drop_duplicates()
    assert members.physical_id.is_unique
    g.PRIVATE=ROOT
    visits=g.visits(members)
    print('sealed visits',len(members),len(visits),flush=True)
if __name__=='__main__':
    run()
