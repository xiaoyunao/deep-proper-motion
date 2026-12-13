"""Strict matched ground refits. Never use a target's truth as a PM prior."""
from .stellar_frames_v213 import (np,pd,component,jac,xy,local,read_summary,digest,
    save_json,os,GPATH,B,W,ID,ND,GP,ProcessPoolExecutor,get_context,clean)
from .stellar_phot_v213 import prod,years
from .coordinate_metric import fit_vector_motion
from .standard_motion import icrs_motion
from pathlib import Path
OUT=W/'comparison'
NAMES=('C','J','G','A','H','D','L')

def refit(time,xy,cov,center,truth,draw,prior=None):
    fit=fit_vector_motion(xy,time,cov,2015.5)
    state=icrs_motion(*fit.coeff,center)
    r=np.einsum('ij,jna->ina',state['state_jacobian'][[1,3]],fit.influence)
    pm=state['pm_icrs_masyr']
    v=np.einsum('ani,nij,anj->a',r,cov/fit.weight[:,None,None],r)
    total=0
    if draw is not None:
        total=np.einsum('pni,ndi->dp',r,draw).var(axis=0,ddof=1)
    ext=np.zeros(2)
    aux=np.zeros(2)
    if truth is not None:
        t=fit_vector_motion(truth,time,cov,2015.5,frozen_weight=fit.weight)
        ext=icrs_motion(*t.coeff,center)['pm_icrs_masyr']
        aux=np.sum(np.einsum('pni,nik->pk',r,prior)**2,axis=1)
    return pm,pm-ext,np.sqrt(v+total+aux),np.sqrt(aux),np.sqrt(np.broadcast_to(total,2))

def offsets(g,k):
    return FR.loc[g.group,[k+'x',k+'y']].to_numpy()

def shift(g,k):
    return np.stack(FR.loc[g.group,k+'draw']).reshape(-1,ND,2)

def positions(g):
    # Gaia truth is absolute. Stationary source centroids are nuisance parameters.
    arr=[]
    for k in ('C','J','G','A','H'):
        y=g[[k+'x',k+'y']].to_numpy()
        gstar=g['sample'].eq('test').to_numpy()
        y[gstar]-=g.loc[gstar,['dxe','dxn']].to_numpy()
        b=g.loc[~gstar]
        if len(b):
            # Same-filter source intercept, separately for each solution.
            y[~gstar]-=b.groupby(['sid','kind'])[[k+'x',k+'y']].transform('mean').to_numpy()
        arr.append(local(g,y))
    return np.concatenate(arr,axis=1)

def process(n):
    p=OUT/(n+'.parquet')
    if p.with_suffix('.json').exists():
        info=read_summary(p.with_suffix('.json'))
        assert info['sign']==SIGN and digest(p)==info['sha']
        return
    a=DATA.iloc[SETS[n]].copy()
    a['conn']=a.group.map(FR.conn)
    ok=a.conn.notna().groupby(a.sid).transform('all')&a.groupby('sid').conn.transform('nunique').eq(1)
    b=a.loc[~ok].drop_duplicates('sid')
    rejected=b['sample'].value_counts().to_dict()
    a=a.loc[ok].sort_values(['sid','observation_time']).reset_index(drop=True)
    # Include all measurements in the PM fit; compact repeated epochs for position readout only afterwards.
    records=[]
    pos=[]
    for k,g in a.groupby('component'):
        g=g.reset_index(drop=True)
        corr,use,nuis=component(g,MODEL,True)
        x=xy(g)
        j=jac(g)
        t=years(g.observation_time)
        cov=j@((np.eye(2)[None,:,:])*(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()[:,None,:]**2))@j.transpose(0,2,1)
        values={'C':x,'J':xy(g,'j')}
        for m in 'GAH':values[m]=x-offsets(g,m)-corr.sum(1)
        values['D']=x-offsets(g,'G')-corr[:,0]
        values['L']=values['D']-corr[:,1]
        # D/L isolate point terms at the locked galaxy frame; galaxy static response is off.
        draws={m:shift(g,m)+nuis for m in 'GAH'}
        for m,y in values.items():g[[m+'x',m+'y']]=y
        g[['hasD','hasL','hasM']]=use
        g['native_gr']=g.Bg-g.Br
        v=g[g['sample'].isin(['test','held','QSO'])].copy()
        if len(v):
            v['rep']=v.groupby(['sid','kind']).sid.transform('size')
            v=v[v['sample'].eq('test')|v.rep.ge(2)].copy()
            if len(v):
                vals=positions(v)
                pp=v[['sid','sample','kind','group','night','cell','origin','skyfold','nightfold','sn','ze','zn','z','mag','hasD','hasL','hasM','rep','fwhm','detector_id','x','y','magnitude','r','obs_gi','chrom']].copy()
                pp['proxy']=np.nan
                pp['devmag']=v.magnitude-v.mag
                for kind,df in v.groupby('kind'):
                    spec=MODEL.get(kind,{}).get('point')
                    if spec:
                        c=spec['colour']
                        pp.loc[df.index,'proxy']=df['B'+c[0]]-df['B'+c[1]]
                pp[[m+r for m in 'CJGAH' for r in 'en']]=vals
                pos.append(pp)
        src=g.drop_duplicates('sid').copy()
        anchors=['sid','sample','jra','jdec','je','jn','jsee','jsen','zone','mode','span_years','r','refmag','obs_gi',
            'chrom','pointlike','native_gr','px','mue','mun','xiao_pm_e','xiao_pm_n','nsc_pm_e','nsc_pm_n',
            'other_e','other_n','error_e','error_n','origin','group','night','redshift','cell','conn']
        out=src[anchors].reset_index(drop=True)
        gb=g.groupby('sid',sort=False)
        out['gr']=gb.native_gr.median().to_numpy()
        out['bands']=gb.kind.agg(lambda v:','.join(sorted(set(v)))).to_numpy()
        out['length']=gb.size().to_numpy()
        out['span']=(gb.observation_time.max()-gb.observation_time.min()).to_numpy()/365.25
        out['nights']=gb.night.nunique().to_numpy()
        out[['direct','stat','bright']]=gb[['hasD','hasL','hasM']].mean().to_numpy()
        gaia=g[['dxe','dxn']].to_numpy()
        prior=j@g[GP].to_numpy().reshape(-1,2,5)
        center=prod.CTX[-1][k][0]
        obs=[]
        bounds=np.r_[src.index,len(g)]
        for h,(lo,hi) in enumerate(zip(bounds,bounds[1:])):
            sl=slice(lo,hi)
            if hi-lo<2 or np.ptp(t[sl])==0:continue
            truth=gaia[sl] if out['sample'].iat[h]=='test' else None
            row={'row':h}
            for m in NAMES:
                pm,res,err,aux,comm=refit(t[sl],values[m][sl],cov[sl],center,truth,
                       draws[m][sl] if m in draws else None,prior[sl])
                for u,l in enumerate('en'):
                    if m=='J':row['aux'+l]=aux[u]
                    row[m+l]=res[u]
                    row[m+'s'+l]=err[u]
                    if m in draws:row[m+'common'+l]=comm[u]
                    if m in 'JGAH':row[m+'pm'+l]=pm[u]
            obs.append(row)
        if obs:records.append(out.join(pd.DataFrame(obs).set_index('row'),how='inner'))
    tab=pd.concat(records,ignore_index=True) if records else pd.DataFrame()
    tab.to_parquet(p,index=False,compression='zstd')
    if pos:pd.concat(pos,ignore_index=True).to_parquet(OUT/(n+'.positions'),index=False,compression='zstd')
    save_json(p.with_suffix('.json'),dict(sha=digest(p),sign=SIGN,rejected=rejected,n=len(tab)))

def run():
    global FR,MODEL,SIGN,DATA,SETS
    p=W/'private_refined.parquet'
    rec=read_summary(W/'refined.json')
    assert digest(p)==rec['sha'] and digest(W/'model.json')==rec['model']
    SIGN=[rec['sha'],rec['model'],digest(Path(__file__))]
    prod.setup(B)
    FR=pd.read_parquet(p)
    MODEL=read_summary(W/'model.json')['terms']
    OUT.mkdir(exist_ok=True)
    DATA=pd.read_parquet(GPATH,filters=[('sample','in',['test','QSO','HLC','GPS1+','held','noSDSS','NSConly','other'])])
    SETS=DATA.groupby('origin').indices
    print('validation',len(DATA),len(SETS),flush=True)
    with ProcessPoolExecutor(35,mp_context=get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(process,sorted(SETS,key=lambda n:-len(SETS[n])))):
            if i%16==0:print('paired',i,flush=True)
    print('done',flush=True)
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
