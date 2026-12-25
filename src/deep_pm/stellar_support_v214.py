"""Pre-readout support denominators and group motion contrast. No target motions."""
from .stellar_graph_v214 import V,GPATH,pd,np,os,read_summary,digest,clean,save_json,local
from .stellar_final_v214 import matched,profile
def run():
    assert os.getenv('SLURM_JOB_ID')
    from .stellar_audit_v214 import annotate
    annotate(V)
    cols=['sid','physical_id','gid','origin','sample','night','kind','group','observation_time','r','mode','zone']
    tab=pd.read_parquet(V/'private_GAH.parquet')
    union=pd.read_parquet(V/'private_U.parquet')
    old=pd.read_parquet(GPATH,columns=['physical_id','gid','sample','group','night'])
    f=pd.read_parquet(V/'private_join.parquet',columns=cols+['ze','zn','ra_deg','dec_deg','a0','a1','a2','a3'])
    z=f.drop_duplicates('group').set_index('group').reindex(tab.index)
    b={}
    for m in 'AH':
        raw=tab[['Gx','Gy']].to_numpy()-tab[[m+'x',m+'y']].to_numpy()
        y=raw-pd.DataFrame(raw).groupby(tab.conn.to_numpy()).transform('median').to_numpy()
        z[[m+'e',m+'n']]=local(z,y)
    z['share']=tab.Hpower
    z['effective']=tab.Heff
    z['tan']=np.hypot(z.ze,z.zn)
    z['season']=np.floor((z.observation_time-51544.5)/365.25+2000)
    z['cell']=np.floor(z.ra_deg/3)*100+np.floor((90+z.dec_deg)/3)
    for key in ['kind','cell','season']:
        b[key]=[]
        for name,g in z.groupby(key):
            if len(g)<5:continue
            b[key].append([name,len(g),np.percentile(g[['Ae','An','He','Hn','share','effective','ra_deg','dec_deg','tan','observation_time','zn']],[16,50,84],axis=0)])
    out={}
    q=f[f['sample'].isin(['QSO','test','held','HLC','GPS1+','NSConly','noSDSS'])]
    q=q[~q.physical_id.isin(old.physical_id)&~q.gid.fillna('').isin(old.gid.dropna()[lambda x:x!=''])].copy()
    q['strict']=matched(q,tab,'conn')
    q['wide']=matched(q,union,'link')
    q['missing']=~q.group.isin(union.index)
    q['need']=q.groupby('sid').missing.transform('sum')
    for name,g in q.groupby('sample'):
        if name!='held':g=g[g['mode'].str.startswith('joint',na=False)&g.zone.eq(3)] if name not in ['NSConly','noSDSS'] else g
        out[name]={k:profile(h) for k,h in [('base',g),('strict',g[g.strict]),('wide',g[g.wide]),('missing1',g[g.need==1]),('missing2plus',g[g.need>=2])]}
        if name in ['HLC','GPS1+','QSO']:print(name,'bins',*[out[name][k]['bins'] for k in ['base','strict','wide']],flush=True)
    save_json(V/'support.json',clean(dict(flow=out,contrast=b,roles=f.groupby('sample').sid.nunique().to_dict(),groups=tab.shape[0],
         union=union.shape[0],galaxy_only=int((union.Upower==0).sum()),anchor_only=int((union.Upower>.999999).sum()))))
if __name__=='__main__':run()
