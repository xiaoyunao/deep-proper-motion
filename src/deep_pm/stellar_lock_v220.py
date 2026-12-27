"""Immutable sample, one copy of each observation and each role. No new calibration output."""
from .stellar_replay_v219 import B,archive,old,frozen,COLS,digest,save_json,read_summary,np,pd,clean,os,hashlib
D=B/'v2.20'
def sign(f):
    return hashlib.sha256(pd.util.hash_pandas_object(f,index=False).sort_values().values.tobytes()).hexdigest()
def key(n):return hashlib.sha256(('v220'+str(n)).encode()).hexdigest()
def gather(stage):
    path=archive.ROOTS[stage]/'private_join.parquet'
    prior=B/f'v2.19/replay_{stage}.json'
    note=read_summary(prior)
    assert digest(path)==note['sign']['source']
    root=B/f'v2.19/private_{stage}.parquet'
    assert digest(root)==note['sha']
    z=pd.read_parquet(root,columns=['sid','sample','origin','pointlike','has_neighbour_competition','physical_id','input'])
    pool=z[z['sample']=='QSO'].groupby('origin').size()
    ngc=pd.read_parquet(old.OUT/'private_cluster.parquet')
    names=set(ngc.cluster_core) if stage=='new' else set()
    gps=set(sorted(z[z['sample']=='GPS1+'].origin.unique(),key=key)[:6]) if stage=='dev' else set()
    hlc=set(sorted(set(z[z['sample']=='HLC'].origin)-gps,key=key)[:5])
    names.update(gps|hlc)
    names.update(sorted(set(pool[pool>=35].index)-names,key=key)[:14 if stage=='dev' else 23])
    cols=COLS+' fwhm mue mun shape skyfold nightfold member'.split()
    g=pd.read_parquet(path,columns=cols,filters=[('origin','in',sorted(names))],use_threads=False)
    assert g.member.all()
    a=g.drop_duplicates('sid').set_index('sid')
    counts=g.groupby('sid').size()
    joint=g.kind.eq('APO/r').groupby(g.sid).nunique().eq(2)
    good=joint & counts.ge(4)&a.pointlike&a.chrom&a.magok
    a['role']='omit'
    for role in ['ref','anchor','train']:
        keep=a['sample'].eq(role)
        if role!='ref':keep &=good & a.r.lt(21)
        a.loc[keep,'role']=role
    z=z.set_index('sid')
    ids=z.index.intersection(a.index)
    a.loc[ids,'role']=z.loc[ids,'sample']
    a['input']=a.index.map(z.input)
    a['score']=pd.util.hash_pandas_object(a.physical_id,index=False)
    ext=a.role.isin(['GPS1+','HLC'])&good&~a.index.map(z.has_neighbour_competition).fillna(True).astype(bool)
    a.loc[ext&(a.score%3==0),'role']='repeat'
    a.loc[ext&(a.score%3==1),'role']='ordinary'
    if stage=='new':
        p=frozen.D/'private_new_fit.parquet'
        assert digest(p)==read_summary(frozen.D/'new_fit.json')['sha']
        ct=pd.read_parquet(p,columns=['physical_id','joint','zone','mode','sid'])
        ct=ct[ct.joint&ct.zone.eq(3)&ct['mode'].str.startswith('joint')&ct.physical_id.isin(ngc.physical_id)]
        a.loc[a.physical_id.isin(ngc.physical_id),'role']='omit'
        a.loc[a.index.intersection(ct.sid),'role']='cluster'
    limits={'train':160,'anchor':240,'ref':350,'test':55,'repeat':100,'ordinary':35,'held':100,'GPS1+':65,'HLC':65,'QSO':150,'cluster':5000}
    a=a[a.role.isin(limits)].copy()
    a['capacity']=a.role.map(limits)
    a=a.sort_values('score')
    a=a[a.groupby(['origin','role']).cumcount()<a.capacity]
    a['split']=np.where(a.origin.isin(gps)|(stage=='new'),'eval','dev')
    a.loc[(a.split=='eval')&a.role.isin(['train','repeat']),'role']='unused'
    a=a[a.role.ne('unused')]
    g=g[g.sid.isin(a.index)].copy()
    for col in ('role','split','input'):g[col]=g.sid.map(a[col])
    g['stage']=stage
    return g

def lock():
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==old.BASE
    p=D/'private_lock.parquet'
    assert not p.exists()
    f=pd.concat([gather(x) for x in ('dev','new')],ignore_index=True)
    f['historic']=f.sid
    f['sid']=pd.factorize(f.physical_id)[0]
    bad=f.detection_id.duplicated(False)|f[['sid','stage']].drop_duplicates().sid.duplicated(False).reindex(f.index,fill_value=False)
    gid=f.gid.fillna('')
    bad|=gid.ne('') & f.sid.groupby(gid).transform('nunique').gt(1)
    dropped=f.loc[bad,'sid'].unique()
    f=f[~f.sid.isin(dropped)].sort_values(['sid','observation_time']).reset_index(drop=True)
    assert f.detection_id.is_unique and f.groupby('sid').role.nunique().max()==1
    f['fold']=pd.util.hash_pandas_object(f.physical_id,index=False)%5
    rows={}
    for (stage,role),g in f.groupby(['split','role']):
        sd=g.kind.eq('APO/r')
        rows[stage+'/'+role]=dict(n=g.sid.nunique(),v=len(g),blocks=g.origin.nunique(),groups=g.group.nunique(),
            nights=g[~sd].night.nunique(),runs=g[sd].group.str.rsplit(':',n=1).str[0].nunique(),
            hash=[sign(g.drop_duplicates('sid').physical_id),sign(g[['physical_id','detection_id']]),sign(g[['group','night','observation_time']]),sign(g[['physical_id','fold','nightfold','skyfold']])])
    frozen.write_table(f,p)
    save_json(D/'lock.json',clean(dict(roles=rows,source=digest(p),rejected=len(dropped),release=digest(B/'v2.12/release.json'),n=f.sid.nunique(),visits=len(f))))
if __name__=='__main__':lock()
