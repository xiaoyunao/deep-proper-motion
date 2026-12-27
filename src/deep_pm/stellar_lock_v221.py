"""Metadata-only B selection. The outcomes in the matched inputs are not read for eligibility."""
from .stellar_lock_v220 import *
from . import stellar_lock_v220 as A
D=B/'v2.21'
def lock():
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==old.BASE
    p=A.D/'private_lock.parquet'
    assert digest(p)==read_summary(A.D/'lock.json')['source']
    a=pd.read_parquet(p,columns='physical_id detection_id origin stage split gid group night kind'.split())
    oldids=set(a.physical_id)
    out={'a':digest(p),'sources':{},'audit':{},'roles':{}}
    parts=[]
    for s in ('new','dev','seal'):
        root=B/'v2.19'
        path=root/f'private_{s}.parquet'
        note=read_summary(root/f'replay_{s}.json')
        join=(root/'extra' if s=='seal' else archive.ROOTS[s])/'private_join.parquet'
        assert digest(path)==note['sha'] and digest(join)==note['sign']['source']
        out['sources'][s]=[note['sha'],note['sign']['source']]
        z=pd.read_parquet(path,columns='sid sample origin physical_id r pointlike has_neighbour_competition input'.split()+(['indep'] if s=='seal' else []))
        if s!='seal':z=z[z.origin.isin(a.origin[(a.stage==s)&(a.split=='eval')])]
        z=z[~z.physical_id.isin(oldids)].copy()
        ext=z['sample'].isin(['GPS1+','HLC']) & z.pointlike & z.has_neighbour_competition.eq(False)
        z=z[z['sample'].eq('held')|((z['sample'].eq('QSO')|ext)&z.r.ge(21)&z.r.lt(23.5))].copy()
        if s=='seal':
            x=z[z['sample'].isin(['HLC','GPS1+'])&z.r.ge(22)&z.r.lt(23)]
            rank=x.groupby('origin').size().sort_values(ascending=False)
            names=list(rank.index[:12])
            z=z[z.origin.isin(names)]
            out['possible_fields']=len(rank)
            out['prior_independent']=int(z.indep.sum())
        z['score']=pd.util.hash_pandas_object(z.physical_id,index=False)
        z['role']=np.where(z['sample'].isin(['GPS1+','HLC'])&(z.score%3==1),'ordinary',z['sample'])
        z=z.sort_values('score')
        out['audit'][s]=[len(z),z.origin.nunique()]
        z=z[z.groupby(['origin','role']).cumcount()<200].set_index('sid')
        if not len(z):continue
        g=pd.read_parquet(join,columns=COLS+' fwhm mue mun shape skyfold nightfold member'.split(),filters=[('origin','in',z.origin.unique().tolist()),('sample','in',['GPS1+','HLC','QSO','held'])],use_threads=False)
        g=g[g.sid.isin(z.index)].copy()
        assert g.member.all() and len(z)==g.sid.nunique()
        for c in ['role','input']:g[c]=g.sid.map(z[c])
        g['stage']=s
        parts.append(g)
    f=pd.concat(parts,ignore_index=True)
    gid=f.gid.fillna('')
    stale=f.detection_id.isin(a.detection_id)|f.detection_id.duplicated(False)
    stale|=gid.ne('')&(gid.isin(a.gid)|(f.physical_id.groupby(gid).transform('nunique')>1))
    stale|=f.stage.groupby(f.physical_id).transform('nunique')>1
    out['aliases_dropped']=f.physical_id[stale].nunique()
    f=f[~f.physical_id.isin(f.physical_id[stale])].copy()
    f['historic']=f.sid
    f['sid']=pd.factorize(f.physical_id)[0]+1000000
    f=f.sort_values(['sid','observation_time']).reset_index(drop=True)
    assert f.detection_id.is_unique and f.groupby('sid').role.nunique().max()==1
    f['split']=np.where(f.stage.eq('seal'),'outside','inside')
    for (scope,r),g in f.groupby(['split','role']):
        sd=g.kind.eq('APO/r')
        runs=lambda q:set(q[q.kind.eq('APO/r')].group.str.rsplit(':',n=1).str[0])
        out['roles'][scope+'/'+r]=dict(n=g.sid.nunique(),v=len(g),blocks=g.origin.nunique(),
             new_blocks=len(set(g.origin)-set(a.origin)),new_runs=len(runs(g)-runs(a)),
             new_groups=len(set(g.group[~sd])-set(a.group)),new_nights=len(set(g.night[~sd])-set(a.night)),
             signature=sign(g[['physical_id','detection_id','group','observation_time','role']]))
    dst=D/'private_lock.parquet'
    assert not dst.exists()
    frozen.write_table(f,dst)
    out.update(source=digest(dst),n=f.sid.nunique(),visits=len(f))
    save_json(D/'lock.json',clean(out))
if __name__=='__main__':lock()
