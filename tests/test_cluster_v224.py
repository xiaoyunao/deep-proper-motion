import os

import numpy as np
import pandas as pd

from deep_pm import cluster_v224 as x
from deep_pm.astrometry import project,years


def test_common_modes_cancel_signed():
    d=np.random.default_rng(2).normal(size=(1,48,2))
    draws=np.repeat(d,4,axis=0)
    np.testing.assert_allclose(x.signed_covariance(np.array([1.,0.,-1.,0.]),draws),0,atol=1e-14)
    np.testing.assert_allclose(x.signed_covariance(np.full(4,.25),draws),np.cov(d[0].T))


def test_group_sign_and_gauge():
    gain=np.tile(np.eye(2),(3,1,1))*np.array([-.1,.08,.02])[:,None,None]
    pos=np.array([[20.,0.],[0.,10.],[0.,10.]])
    _,pieces=x.project_group(gain,pos,np.array([True,False,False]),np.array([-2.,1.]))
    np.testing.assert_allclose(pieces,[[-2.,0.],[0.,1.],[0.,0.]],atol=1e-14)
    z=x.project_group(gain,pos+42.,np.array([True,False,False]),np.array([-2.,1.]))
    np.testing.assert_allclose(z[1][2],0,atol=1e-14)


def test_positive_and_signed_support():
    f=pd.DataFrame({'on':[True]*26+[False]*12,'faint':[False,True]*19,
                    'stratum':([0]*8+[1]*16+[3,4]+[5]*12),'bin':[0]*38})
    t,b,a=x.weights_by(f,['stratum','bin'])
    assert b[24]==a[25]==0
    np.testing.assert_allclose([b.sum(),a.sum()],1)
    h,c,d=x._cluster_sample(f,'background')
    w,z=x.sample_weights(h,c,d)
    assert (w[:,26::2]<0).all() and (z[:,27::2]<0).all()
    np.testing.assert_allclose(w.sum(1),1)
    np.testing.assert_allclose(z.sum(1),1)
    np.testing.assert_allclose((z-w).sum(1),0,atol=1e-14)


def test_shared_star_uncertainty():
    f=pd.DataFrame({'sid':np.tile(np.arange(6),2),'group':np.repeat(['early','late'],6),
                    're':np.tile(np.arange(6),2),'rn':np.tile(np.arange(6),2)})
    f[x.U]=np.ones((12,10))
    result,samples,names=x.boot_gaia(f,['early','late','other'])
    assert names==['early','late'] and np.all(result[-1]==0)
    np.testing.assert_allclose(samples[:,:,0],samples[:,:,1])


def fake_replay(monkeypatch):
    monkeypatch.setenv('PSCRATCH',os.getenv('PSCRATCH','/tmp'))
    center=x.ngc.CENTER
    n=22
    time=np.array([52009.,56400.,58010.,58020.])
    ra,dec=center
    names=np.array(['SDSS:01:1','c4d1','c4d2','c4d3'])
    group=np.tile(names,n)
    sid=np.repeat(np.arange(n),4)
    t=pd.DataFrame(dict(sid=sid,observation_time=np.tile(time,n),gi0=np.tile(np.arange(4),n),
                        group=group,kind=np.where(group==names[0],'APO/r','DECam/r'),
                        sigma_east_mas=30.,sigma_north_mas=30.,component=0,r=20.,
                        obs_gi=.9,p22=0.,sec_z=1.1,ze=.1,zn=.1,magok=True,pointlike=True,
                        magnitude_error_median=0.,gid='123',night=np.tile(time.astype(int),n),
                        role=np.where(sid<12,'cluster','test'),physical_id=sid.astype(str)))
    year=years(t.observation_time)
    t['ra_deg']=ra+sid*.0002+2*(year-2015.5)/3600000./np.cos(np.radians(dec))
    t['dec_deg']=dec+sid*.0002-(year-2015.5)/3600000.
    t[['cx','cy']]=t[['jx','jy']]=project(t.ra_deg,t.dec_deg,center)
    t[x.U]=np.ones((len(t),10))
    t[['dxe','dxn']]=t[['cx','cy']].to_numpy()-np.column_stack([20.*(group==names[0]),np.zeros(len(t))])
    m=center,names,np.zeros((4,2))
    model=dict(terms=[['DECam/r','mn','point']],coefficient=[0.],noise=np.zeros((48,1)),
               reference_shift=[0.])
    v,rm,steps=x.replay(t,m,model)
    v=x.offsets(v)
    g=pd.DataFrame(dict(physical_id=np.arange(12).astype(str),on=True,stratum=0,
                        faint=[False,True]*6,pm_e=2.,pm_n=-1.))
    return g,v,rm,steps,list(names)


def test_epoch_replay(monkeypatch):
    g,v,rm,steps,names=fake_replay(monkeypatch)
    assert np.max(steps)<1e-5
    s=x.group_stats(g,v,rm,names)
    assert s['S1']['bright']['lost']==6
    assert s['N2']['faint']['survivors']==6
    sx=x.budget(v,g,names)
    assert sx['all']['bright']['early_late_left'][0,0] < 0
    assert abs(sx['all']['diff']['early_late_left'][0,0])<1e-4
    assert x.control_projection(v)['test']['max_masyr']<1e-5
    assert x.control_projection(v)['held']['n']==0


def test_conditioned_pred_and_spatial_masks(monkeypatch):
    g,v,rm,steps,names=fake_replay(monkeypatch)
    g=g.assign(local=False,supported=True,neff=2,zve=.25,zvn=.16,ind_e=9.,ind_n=16.,
               z_e=np.where(g.faint,.25,.1),z_n=.2,low_e=.1,low_n=.2,east=.1,north=.1,
               obs_gi=.5,competition=False,cmd_color=.25,origin="core")
    syn=np.zeros((len(g),48,2))
    detail=x.support_stats(g,syn,v)
    assert 'stratum+competition' in detail
    a=detail['stratum+competition']['diff']
    np.testing.assert_allclose(a['local']['change'],[-.15,0.],atol=1e-9)
    np.testing.assert_allclose(a['local']['change_ci'],[[-.15,0.],[-.15,0.]],atol=1e-9)
    field=g.assign(ra_deg=211.36,dec_deg=28.53,spec=True,held=False,confirmed=False,
                   same_early=1,same_late=2,linkable=True,rad=.1,r=21.2)
    field,out=x.fields(g,field)
    assert out['other']['21']['grid']['n']==12
    chart=x.spatial(g,v,field,names)
    assert chart['zoom']['points']['other']['shown']==12
    assert chart['zoom']['points']['confirmed']['shown']==0
    assert chart['wide']['points']['CMD']['table'][0,2]==12


def test_signed_shared_prediction_reduces_to_one_donor():
    n=42
    g=pd.DataFrame(dict(physical_id=np.arange(n),on=np.arange(n)<30,faint=np.arange(n)%2==0,
                        stratum=0,r=21.,supported=True,local=True,
                        low_e=0.,low_n=0.,z_e=.5,z_n=-.5))
    c=pd.DataFrame(dict(physical_id=[-1],role='control',run='S',night=12,r=21.,pm_e=1.,pm_n=-1.,
                        ve=4.,vn=4.,ind_e=3.,ind_n=3.,cen=0.))
    edges=pd.DataFrame(dict(target=np.arange(n),control=-1,we=.5,wn=.5,sep=.01))
    model=dict(coef=np.zeros((2,2)),cov=np.eye(4))
    y=np.zeros((n,48,2))
    syn=np.random.default_rng(6).normal(size=(48,2))
    syn-=syn.mean(0)
    a=x.donor_summary(g,edges,c,model,y,{-1:syn})
    np.testing.assert_allclose(a['matched']['diff']['tracked_combined_cov'],0,atol=1e-20)
    b=a['matched']['bright']
    np.testing.assert_allclose(b['donor_cov_ex_draws']+b['tracked_z_cov'],np.eye(2),atol=1e-14)
    assert np.all(b['untracked_common_upper']==0)


def test_terminal_rebuild_separate_implementation():
    from deep_pm.verifycluster_v224 import _weights
    m=np.arange(155)
    f=pd.DataFrame(dict(on=m<120,faint=(m%3)==0,stratum=m%8))
    for key,pairs in _weights(f).items():
        t,b,a=x._cluster_sample(f,key[:-1])
        np.testing.assert_allclose(pairs[:,t.index],np.stack([b,a]))
        np.testing.assert_allclose(pairs.sum(1),1.)


def test_control_ledger_excludes_whole_aliases():
    from deep_pm.clustercontrols_v224 import separate
    cv=pd.DataFrame(dict(physical_id=['on','off'],detection_id=[1,2]))
    raw=pd.DataFrame(dict(physical_id=['on','alias','alias','x','x','y','y','z','ok'],
                          detection_id=[3,2,4,5,6,7,8,7,9],
                          role=['held','test','test','held','QSO','QSO','QSO','test','QSO']))
    df,flags=separate(raw,cv,['on','off'],['ok'])
    assert list(df.physical_id)==['ok']
    assert flags['donor_conflicts']==0 and flags['cross_id']==1 and flags['cmd_id']==1
    assert flags['shared_visits']==1 and flags['duplicate_visits']==2

