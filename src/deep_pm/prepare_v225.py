"""Check all archived track panels for additional eligible v224 test identities, before scoring."""
from .lock_v225 import *
from .stellar_replay_v219 import COLS,archive
from .physics_v224 import write_private
def roster():
    q=pd.read_parquet(D/'identity.parquet')
    assert digest(D/'identity.parquet')==read_summary(D/'public/lock.json')['identity']
    return q
def panels():
    z=loadpanel()
    if (D/'extra.parquet').exists():
        z=pd.concat([z,pd.read_parquet(D/'extra.parquet')],ignore_index=True)
    assert z.detection_id.is_unique
    return z
def main():
    assert os.getenv('SLURM_JOB_ID')
    q=roster()
    f=q[q.role.eq('QSO')]
    counts=f.fillna({'prior':'none'}).groupby(['split','prior','use']).size()
    print(counts,flush=True)
    a=loadpanel(['sid','physical_id','detection_id','gid'])
    out={'initial':counts.to_dict(),'sources':{},'additional':{}}
    with db224() as db:
        t=db.sql(f"""select i.physical_id,i.passes,i.maximum_group_leverage,i.span_years,i.sdss_runs,i.competition,
        i.pointlike,i.cam,i.r as project_r,i.confirmed,i.primary_sample,b.fold as sector,b.pix as cell
        from read_parquet('{A}/private_index.parquet') i join read_parquet('{A}/private_roles.parquet') b using(physical_id)
        where b.role='test' and b.spec and not b.reserve and not b.reference_used and not b.trained
        and not b.competition and i.primary_sample""").df()
    parts=[]
    for s in ('new','dev','seal'):
        root=B/'v2.19'
        path=root/f'private_{s}.parquet'
        note=read_summary(root/f'replay_{s}.json')
        join=(root/'extra' if s=='seal' else archive.ROOTS[s])/'private_join.parquet'
        assert digest(path)==note['sha'] and digest(join)==note['sign']['source']
        out['sources'][s]=[note['sha'],note['sign']['source']]
        z=pd.read_parquet(path,columns=['sid','sample','origin','physical_id'])
        z=z[z['sample'].eq('QSO') & z.physical_id.isin(t.physical_id)&~z.physical_id.isin(a.physical_id)]
        out['additional'][s]=[len(z),z.origin.nunique()]
        print(s,len(z),flush=True)
        if not len(z):continue
        g=pd.read_parquet(join,columns=COLS+' fwhm mue mun shape skyfold nightfold member'.split(),
             filters=[('origin','in',z.origin.unique().tolist()),('sample','=','QSO')])
        g=g[g.physical_id.isin(z.physical_id)&g.member].copy()
        g['role']='QSO'
        g['stage']=s
        g['split']='outside' if s=='seal' else 'inside'
        parts.append(g)
    if parts:
        g=pd.concat(parts,ignore_index=True)
        gid=g.gid.fillna('')
        bad=g.detection_id.duplicated(False)|g.detection_id.isin(a.detection_id)|(gid.ne('')&(gid.isin(a.gid)|(g.physical_id.groupby(gid).transform('nunique')>1)))
        bad|=g.stage.groupby(g.physical_id).transform('nunique')>1
        g=g[~g.physical_id.isin(g.physical_id[bad])].copy()
        g['sid']=pd.factorize(g.physical_id)[0]+3000000
        if len(g):
            write_private(g,D/'extra.parquet')
            k=g.drop_duplicates('sid')[['sid','physical_id','origin','role','split','r','ra_deg','dec_deg']].merge(t,validate='1:1')
            k['use']='validate'
            q=pd.concat([q,k],ignore_index=True)
            out['extra']=digest(D/'extra.parquet')
    assert q.sid.is_unique and q.physical_id.is_unique
    # Diagnostic cross-prediction uses only old development. Never called external validation.
    out['dev']=q[q.use.eq('development')].groupby(['sector',np.floor(q.r),q.passes.eq(127)]).size().to_dict()
    out['test']=q[q.use.eq('validate')].groupby(['sector',np.floor(q.r),q.passes.eq(127)]).size().to_dict()
    print(out['test'],flush=True)
    write_private(q,D/'roles.parquet')
    out['sha']=digest(D/'roles.parquet')
    save_json(D/'public/prepare.json',clean(out))
    from .train_v225 import main as train
    train()
if __name__=='__main__':main()
