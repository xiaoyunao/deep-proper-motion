"""Independent cold read of measurement table and PM summaries. No fit, plot, or tuning."""
import json,os,hashlib
from pathlib import Path
import numpy as np,pandas as pd,healpy as hp

def sha(name):
    x=hashlib.sha256()
    with open(name,'rb') as h:
        for t in iter(lambda:h.read(4*1024**2),b''):x.update(t)
    return x.hexdigest()

def verify():
    assert os.environ.get('SLURM_JOB_ID') and __debug__
    b=Path(os.environ['b']);d=Path(os.environ['v']);out=d/'public'
    from zero_finalize import clean
    clean(out/'02_zero_selection_trends.csv.gz')
    path=b/'v2.28/census/qso.parquet'
    check=json.loads((out/'02_zero_selection_check.json').read_text())
    assert sha(path)==check['census']
    q=pd.read_parquet(path,columns='physical_id ra_deg dec_deg E N pm_e pm_n r obs_gi passes role clean_spec pointlike fresh fresh_point seen25 seen26 competition trained reserve reference_used star'.split())
    assert len(q)==2325668 and q.physical_id.is_unique
    # secz is already the old DECam g/r/z exposure median, not a general NSC air mass.
    a=pd.read_parquet(b/'v2.23/private_quality_frozen.parquet',columns='physical_id secz xiao_pm_e xiao_pm_n'.split(),filters=[('spec','=',True),('mode','=','joint_multi_epoch'),('scan_zone','=',3)])
    assert a.physical_id.is_unique and len(q)==len(a)
    q=q.merge(a,on='physical_id',how='left',validate='one_to_one')
    panel=pd.read_csv(out/'02_zero_selection_moments.csv.gz').set_index(['role','band','arm','method'])
    allrows=np.ones(len(q),bool)
    ctl=q.role.eq('control')&q.clean_spec&~q.seen25&~q.seen26
    masks=dict(first=q.fresh_point,control=ctl&q.pointlike,Xcommon=np.isfinite(q.xiao_pm_e)&np.isfinite(q.xiao_pm_n),all=allrows,
               fresh_other=q.fresh&~q.pointlike,control_other=ctl&~q.pointlike)
    r=q.r
    bands={'lt21':r<21,'21':(r>=21)&(r<22),'22':(r>=22)&(r<23),'23':(r>=23)&(r<23.5),'21_23':(r>=21)&(r<23)}
    mask=q.passes.fillna(-1).to_numpy(int)
    keep=mask>=0;planes=[]
    for bit in [1,2,4,8,16,32,64]:
        planes.append((mask//bit)%2==1)
    B=keep&np.all(planes,axis=0);no=keep&np.all([x for j,x in enumerate(planes) if j!=2],axis=0)
    assert np.all(no==(B|(mask==123)))
    arms={'parent':allrows,'B':B,'extra':no&~B,'noStar':no}
    first=masks['first']&bands['22']
    assert [sum(first),sum(first&planes[0]&planes[1]),sum(first&planes[0]&planes[1]&planes[2]),sum(first&B)]==[25595,22244,6412,4603]
    ring=hp.ang2pix(8,q.ra_deg.to_numpy(float),q.dec_deg.to_numpy(float),lonlat=True)
    audit=[];cells=[];num=0
    x=q[['E','N']].to_numpy(float);gi=q.obs_gi.to_numpy(float);sec=q.secz.to_numpy(float)
    for role,ids in masks.items():
        for name,mg in bands.items():
            ok=np.flatnonzero(ids&mg)
            for arm,sel in arms.items():
                k=ok[sel[ok]]
                if len(k)<10:continue
                row=panel.loc[(role,name,arm,'T')]
                z=x[k]
                assert row.n==len(k)
                np.testing.assert_allclose(np.median(z,axis=0),[row.medianE,row.medianN],rtol=0,atol=1e-9)
                y=np.sqrt((z**2).sum(axis=1))
                np.testing.assert_allclose(np.percentile(y,[68,95]),[row.p68,row.p95],atol=1e-9,rtol=0)
                assert np.sum(y>20)==row.n20
                num+=1
            if name=='21_23' or role in ('all','Xcommon'):continue
            ca=np.where(np.isfinite(gi[ok]),np.searchsorted([.5,1.5],gi[ok],side='right'),-1)
            cb=np.where(np.isfinite(sec[ok]),np.searchsorted([1.3,1.6],sec[ok],side='right'),-1)
            for i in [-2,-1,0,1,2]:
                for j in [-2,-1,0,1,2]:
                    k=ok[((ca==i)|(i==-2))&((cb==j)|(j==-2))]
                    if len(k)<10:continue
                    for arm,sel in arms.items():
                        t=k[sel[k]]
                        if len(t)<10:continue
                        z=x[t]
                        s=dict(role=role,band=name,arm=arm,gi=i,secz=j,n=len(t),blocks=len(np.unique(ring[t])),p68=np.quantile(np.hypot(*z.T),.68))
                        s['E'],s['N']=np.median(z,axis=0)
                        s['nmadE'],s['nmadN']=1.4826*np.median(abs(z-np.median(z,axis=0)),axis=0)
                        cells.append(s)
            audit.append(dict(role=role,band=name,n=len(ok),missing_star=q.star.isna().to_numpy()[ok].sum(),star_disagree=((q.star.to_numpy()[ok]>=.8)!=planes[2][ok]).sum(),geom_missing=(cb<0).sum(),colour_missing=(ca<0).sum()))
    pd.DataFrame(audit).to_csv(out/'02_zero_selection_independent.csv',index=False)
    pd.DataFrame(cells).to_csv(out/'02_zero_selection_decam.csv',index=False)
    # Recompute bootstrapped medians for one sample from repeated observations directly.
    key=(masks['first']&bands['22']&no).to_numpy()
    cells,inv=np.unique(ring,return_inverse=True)
    bag=np.random.default_rng(229).multinomial(len(cells),np.full(len(cells),1/len(cells)),2000)
    y=x[key,1]
    t=np.array([np.median(np.repeat(y,row[inv[key]])) for row in bag])
    ci=pd.read_csv(out/'02_zero_selection_intervals.csv',dtype={'band':str})
    z=ci.loc[(ci.role=='first')&(ci.band=='22')&(ci.arm=='noStar')&(ci.metric=='TN')]
    assert len(z)==1
    np.testing.assert_allclose(np.quantile(t,[.025,.975,.00625,.99375]),z[['lo','hi','sim_lo','sim_hi']].values[0],rtol=0,atol=1e-10)
    print('Cold identity and signed moments checked',num,'plus resampling',len(t),flush=True)
    if (d/'zero/visits.json').exists():
        f=pd.read_parquet(d/'zero/visits.parquet')
        g=pd.read_parquet(d/'zero/pairs.parquet')
        assert not (g.epoch==g.epoch2).any() and np.all(g.dt>=0)
        assert not g.duplicated(['physical_id','kind']).any()
        assert f.detection_id.is_unique and ((g.sigE*g.sigN-g.sigEN**2)>0).all()
        assert not f.loc[f.survey.eq('SDSS'),'dcr_on'].any()
        print('Recheck actual epoch pairing and positivity',len(f),len(g),flush=True)
if __name__=='__main__':verify()
