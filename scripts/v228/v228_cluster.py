"""Read NGC 5466 through the signed release, including physical-ID attrition.

The historical panel is a check after measurement. Historical ratio and fixed
weights are for replay only. Re-estimate effective on/off exposure for other cuts.
"""
import argparse
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd

DIR=Path(__file__).resolve().parent
if not (DIR/'table2.csv').exists():
    DIR=DIR/'kit'
PIN='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
PARENT='fdb7c28ddf349289f12520011c61a8a4456e4ee272a9f53412003f357d3e278b'
KEY='physical_id'
CENTER=(211.38,28.534)
VALUE=np.array([-5.336,-.809])

def require(v,msg):
    if not v:
        raise ValueError(msg)

def baseline():
    # Xiao et al. 2025, https://arxiv.org/html/2405.04016v2 Appendix B Table 2.
    rows=pd.read_csv(DIR/'table2.csv')
    require(len(rows)==15 and rows.cluster.is_unique,'Table 2')
    d=rows[['xiao_E','xiao_N']].to_numpy()-rows[['gaia_table_E','gaia_table_N']].to_numpy()
    z=np.hypot(*d.T)
    return dict(n=len(rows),median_abs_axes=np.median(abs(d),axis=0).tolist(),
                rms_axes=np.sqrt(np.mean(d*d,axis=0)).tolist(),median_norm=float(np.median(z)),
                rms_norm=float(np.sqrt(np.mean(z*z))),over1=int((z>1).sum()),
                norm_by_cluster=dict(zip(rows.cluster,z.tolist())))

def numbers(frame):
    return {str(k):int(v) for k,v in frame.groupby(['on','faint']).size().items()}

def estimate(frame,center):
    from deep_pm.catalogue_v227 import group
    from deep_pm.catalogue_v227 import transport
    z=frame.reset_index(drop=True)
    reasons={}
    if not len(z) or z.component.nunique()!=1:
        return dict(skipped='empty or multiple physical networks',n=len(z))
    bright=~z.faint.to_numpy(dtype=bool)
    on=z.on.to_numpy(dtype=bool)
    w=np.zeros((2,len(z)))
    for s in range(8):
        idx=on&(z.stratum.to_numpy()==s)
        nb,nf=sum(idx&bright),sum(idx&~bright)
        if min(nb,nf)>0:
            w[0,idx&bright]=min(nb,nf)/nb
            w[1,idx&~bright]=min(nb,nf)/nf
    sign=np.where(on,1.,-.11789105027447147/.11441458639074605)
    j=z[['pm_e','pm_n']].to_numpy(float)
    if center is not None:
        j=np.einsum('nij,nj->ni',transport(z.ra_deg,z.dec_deg,center),j)
    out={}
    for tag,W in [('matched1',w),('on',np.array([bright&on,~bright&on],float)),
                  ('background1',np.array([bright*sign,~bright*sign])),
                  ('side',np.array([bright&~on,~bright&~on],float))]:
        if tag=='background1' and len(z)!=1609:
            reasons[tag]='historical areas not valid after filtering'
            continue
        total=W.sum(axis=1)
        if min(total)<=0:
            reasons[tag]='no overlap or nonpositive net count'
            continue
        W/=total[:,None]
        U=np.stack([W[0],W[1],W[1]-W[0]])
        ops=[group(z,u,center=center) for u in U]
        item={k:np.stack([v[k] for v in ops]).tolist()
              for k in ['motion','naive_se','se','independent','shared','full']}
        item['bias']=(np.array(item['motion'][:2])-VALUE).tolist()
        item['J_same_weights']=(U@j).tolist()
        item['nonzero']=np.count_nonzero(U,axis=1).tolist()
        out[tag]=item
    return dict(sets=out,skips=reasons,n=len(z))

def compare_panel(base, have):
    from deep_pm.catalogue_v226 import Research,sha
    import hashlib
    entry=base/'v2.26/solution.json'
    require(sha(entry)=='cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24','prior signature')
    old=Research(entry)
    files=old.meta['files']['history']
    g=pd.read_parquet(old.bound(files['ground']),columns='physical_id use E N jE jN'.split())
    g=g[g.use.eq('cluster')].set_index(KEY)
    v=pd.read_parquet(old.bound(files['panel']),columns=[KEY,'detection_id'])
    v=v[v[KEY].isin(g.index)]
    ids=v.groupby(KEY).detection_id.apply(lambda a:hashlib.sha256('\n'.join(a).encode()).hexdigest())
    canonical=v.groupby(KEY).detection_id.apply(lambda a:hashlib.sha256(json.dumps(sorted(map(str,a)),separators=(',',':')).encode()).hexdigest())
    require(len(g)==len(canonical)==1609 and np.array_equal(canonical,old.index.set_index(KEY).member_sha.reindex(canonical.index)),'historical members')
    z=have.set_index(KEY)
    oldrow=g.loc[z.index]
    audit=pd.DataFrame(index=z.index)
    for col,prior in [('E','E'),('N','N'),('pm_e','jE'),('pm_n','jN')]:
        audit['d'+prior]=z[col]-oldrow[prior]
    audit['same_order']=(ids.reindex(z.index)==z.member_sha)
    parent=pd.read_parquet(base/'v2.23/private_cluster_check.parquet').set_index(KEY).loc[z.index]
    if {'pm_e','pm_n'}<=set(parent):
        for col in ['pm_e','pm_n']:
            audit['parent_'+col]=z[col]-parent[col]
    result=dict(overlap=len(z),history_n=len(g),same_member_order=int(audit.same_order.sum()),
                comparison={k:dict(median=float(audit[k].median()),max_abs=float(audit[k].abs().max()),
                                   gt_1em5=int((audit[k].abs()>1e-5).sum())) for k in audit.columns if k!='same_order'})
    return result,audit.reset_index()

def run(args):
    from deep_pm.catalogue_v226 import sha
    from deep_pm.catalogue_v227 import Catalogue
    book=Catalogue(args.entry)
    require(book.signature==PIN,'wrong signed release')
    base=Path(args.roles_root) if args.roles_root else Path(args.entry).resolve().parent.parent
    old=base/'v2.23/release.json'
    mask=base/'v2.23/private_cluster_check.parquet'
    require(sha(old)==PARENT,'v2.23 parent mismatch')
    fingerprint=json.loads(old.read_text())['files']['v2.23/private_cluster_check.parquet']
    require(sha(mask)==fingerprint,'cluster membership signature')
    f=pd.read_parquet(mask,columns=[KEY,'on','faint','stratum'])
    require(f.physical_id.is_unique and not f[[KEY,'on','faint']].isna().any().any(),'membership')
    require(f.groupby(['on','faint']).size().tolist()==[29,60,819,701],'check historic mask scope')
    cols='component ra dec ra_deg dec_deg pm_e pm_n E N cov response passes runs nights member_sha'.split()
    g=book.query(physical_id=f.physical_id.to_numpy(),layer='A',columns=cols)
    t=f.merge(g,on=KEY,how='left',validate='one_to_one')
    good=t.status.isin(['processed','partial','no_local'])
    have=t[good].copy()
    report=dict(release=PIN,mask_sha256=fingerprint,script_sha256=sha(__file__),requested=numbers(f),
                found=numbers(have),missing=numbers(t[~good]),matched=len(have),denominator=len(t),
                statuses={str(k):int(v) for k,v in t.status.value_counts(dropna=False).items()},
                network_counts={str(k):int(v) for k,v in have.component.value_counts().items()},
                rows=['bright','faint','faint_minus_bright'],axes=['E','N'],unit='mas/yr',
                reference=VALUE.tolist(),center_deg=list(CENTER),Xiao_Table2=baseline())
    report['per_source'],audit=compare_panel(base,have)
    if args.private:
        require(not Path(args.private).exists(),'refuse overwrite')
        t.merge(audit,on=KEY,how='left',validate='1:1').to_parquet(args.private,index=False)
        report['private_sha']=sha(args.private)
    report['legacy_axes']=estimate(have,None)
    report['transported']=estimate(have,CENTER)
    report['subsets']={k:estimate(have[m],CENTER) for k,m in
                       [('B',have.passes.eq(127)),('supported',have.status.eq('processed')),
                        ('multi',have.runs.ge(2))]}
    if len(have)==len(f) and 'sets' in report['legacy_axes']:
        expected=json.loads((DIR/'history5466.json').read_text())
        report['max_abs_change_from_history']={
            tag:{k:float(np.max(np.abs(np.array(v[k])-expected[tag][k]))) for k in ('motion','full')}
            for tag,v in report['legacy_axes']['sets'].items() if tag in ('matched1','background1','side')}
    require(sha(mask)==fingerprint and Catalogue(args.entry).signature==PIN,'changed inputs')
    data=json.dumps(report,allow_nan=False,indent=2)
    with open(args.out,'x') as f:
        f.write(data+'\n')
    print('direct NGC 5466 signed results',len(have),'/',len(t),'SHA256',sha(args.out))

def self_test():
    b=baseline()
    print(json.dumps(b))
    np.testing.assert_allclose([b['median_norm'],b['rms_norm']],[1.55617,2.26400],atol=1.e-5)
    from deep_pm.catalogue_v227 import group
    n=16
    data=pd.DataFrame(dict(physical_id=[str(i) for i in range(n)],component=1,
                      ra=CENTER[0],dec=CENTER[1],ra_deg=CENTER[0],dec_deg=CENTER[1],
                      E=-6.,N=np.tile([-2.,-1.],n//2),pm_e=-5.,pm_n=-.5,
                      on=[True]*12+[False]*4,faint=[False,True]*(n//2),stratum=0))
    d=np.zeros((48,4))
    d[:,1]=np.arange(48)*.01
    data['cov']=[np.eye(4).flatten()]*n
    data['response']=[d.flatten()]*n
    s=estimate(data,CENTER)['sets']['matched1']
    np.testing.assert_allclose(s['motion'],[[-6,-2],[-6,-1],[0,1]],atol=1.e-12)
    assert s['shared'][0][0][0]>.01 and s['shared'][2][0][0]<1.e-20
    assert estimate(data.assign(component=np.arange(n)%2),None)['skipped']
    print('common response cancels in a shared shift, separate networks rejected')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--entry')
    ap.add_argument('--roles-root')
    ap.add_argument('--out')
    ap.add_argument('--private',help='Optional new private NERSC path for member and PM deltas')
    ap.add_argument('--self-test',action='store_true')
    ap.add_argument('--table',action='store_true')
    a=ap.parse_args()
    os.umask(0o077)
    if a.table:
        print(json.dumps(baseline(),indent=2))
    elif a.self_test:
        self_test()
    elif a.entry and a.out:
        run(a)
    else:
        ap.error('specify --entry and --out')
