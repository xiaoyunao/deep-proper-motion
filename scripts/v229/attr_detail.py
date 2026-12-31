"""Restore nearby origin histories as observational evidence, never assign IDs by PM."""
from attr_freeze import *
from test_v228_pairs import native
g=pd.read_parquet(a/'classified.parquet')
assert g.q.is_unique
x=g[g.band.eq(22)&g.quad.eq('onlyX')]
z=pd.read_parquet(a/'trace.parquet')
assert z.q.is_unique
z=z.merge(g[['q','first_reason','samp','patch','quad','runclass'] if 'runclass' in g else ['q','first_reason','samp','patch','quad','survey_run']],on=['quad','q'],validate='1:1')
z['single']=np.select([z.survey_run.eq(1),z.survey_run.gt(1)],['one','many'],'unknown')
z['sd0']=z.sd.eq(0);z['ns0']=z.ns.eq(0);z['absent']=z.sd0&z.ns0
z['bothobs']=~z.sd0&~z.ns0
z['jointgap']=z.bothobs&z.bothtrack.eq(0)
z['rejected']=z.bothobs&z.bothtrack.eq(1)&z.bothfit.eq(0)
z['unassigned']=z.assigned.eq(0)&(z.total>0)
z['either_gap']=z.fit_sd.eq(0)|z.fit_ns.eq(0)
z['where']=np.select([z.absent,z.sd0,z.ns0,z.jointgap,z.rejected],['no_near','no_sdss','no_nsc','split_or_unresolved','not_joint_fit'],'joint_fit')
cols='sd0 ns0 absent bothobs jointgap rejected unassigned either_gap bothfit refusal confused competition mag other edge1 patch'.split()
rows=[]
for key in ['first_reason','quad','where','stratum','edge1','single','samp']:
 for cat,t in z.groupby(['quad',key] if key!='quad' else ['quad','samp']):
  if key=='quad':continue
  rows.append(dict(by=key,quad=cat[0],value=str(cat[1]),n=len(t),weight=t.w.sum(),ncore=t.core.nunique(),p_min=(1/t.w).min(),p_max=(1/t.w).max(),effective=t.w.sum()**2/t.w.pow(2).sum(),**{c:int(t[c].sum()) for c in cols}))
pd.DataFrame(rows).to_csv(pub/'01_attrition_trace.csv',index=False)
# Core-block cluster bootstrap. Poststratified, conditional on the measured opportunity cores.
out=[]
for key,q0 in [('onlyX',x),('both',g[g.band.eq(22)&g.quad.eq('both')]),('onlyT',g[g.band.eq(22)&g.quad.eq('onlyT')]),('none',g[g.band.eq(22)&g.quad.eq('none')])]:
 t=z[z.quad.eq(key)].copy()
 T=np.c_[np.ones(len(t)),t[cols].to_numpy(float)]*t.w.to_numpy()[:,None]
 rng=np.random.default_rng(229)
 joint=np.zeros((2000,T.shape[1]))
 for s,u0 in z.groupby('stratum'):
  cores=pd.Index(u0.core.unique());n=len(cores)
  local=np.zeros((n,T.shape[1]))
  keep=t.stratum.eq(s)
  np.add.at(local,cores.get_indexer(t.core[keep]),T[keep])
  joint+=rng.multinomial(n,np.full(n,1/n),size=2000)@local
 for i,k in enumerate(cols,1):
  vals=joint[:,i]/joint[:,0]
  out.append(dict(quad=key,metric=k,parent=len(q0),weight=T[:,0].sum(),n=len(t),num=int(t[k].sum()),rate=T[:,i].sum()/T[:,0].sum(),lo=np.quantile(vals,.025),hi=np.quantile(vals,.975)))
pd.DataFrame(out).to_csv(pub/'01_attrition_trace_interval.csv',index=False)
print('trace',len(z),z.core.nunique(),z.groupby(['quad','where']).size().to_dict())
rev=pd.read_parquet(u/'census/private_reverse.parquet')
evidence=dict(eligible=len(x),external_area=footprint(g,u/'area')[1],origin_bytes=int(pd.read_parquet(a/'trace_plan.parquet').loc[z.core.unique()].bytes.sum()),rows=len(z),support=z.core.nunique(),reverse=dict(rows=len(rev),geometric=int(rev.unique.sum()),ambiguous=int((~rev.unique).sum()),unique_ambiguous_q=rev.loc[~rev.unique,'q'].nunique(),old_mismatch=2325668-int((rev.unique&rev.same).sum()),new=int(rev.extra.sum()),onlyX22=[int(x.rev_diff.sum()),int(x.rev_amb.sum()),int(x.rev_ex.sum())]))
audit=[]
for (band,quad),q in g.groupby(['band','quad']):
 for key in ['first_reason','history','zone','match']:
  if key=='zone':val=q.scan_zone.fillna(-1)
  elif key=='history':val=q['mode'].fillna('none')
  elif key=='match':val=pd.Series(np.select([q.patch,q.new_d.gt(.5)&q.new_d.le(1),q.denied],['link','wide','ambiguous'],'other'),index=q.index)
  else:val=q.first_reason
  for name,f in q.groupby(val):
   audit.append(dict(band=band,quad=quad,by=key,value=name,n=len(f),near=f.new_d.le(.5).sum(),old=f.external.notna().sum(),confirmed=f.linked.sum(),prior_primary=f.primary_sample.eq(True).sum(),hasT=f['T'].sum(),occ=f.was_occupied.sum(),badgap=f.failed_margin.sum(),notback=f.fail_reverse.sum(),competition=f.reject_conflict.sum(),moved=f.edge_position.sum(),patch=f.patch.sum(),first_diff=f.rev_diff.sum(),old_unpaired=f.rev_ex.sum(),dup=f.rev_amb.sum(),single=f['mode'].isin(['nsc_only','sdss_only']).sum(),two=f['mode'].eq('joint_two_epoch').sum(),other_zone=(f.linked&f.scan_zone.ne(3)).sum(),different_mode=(f.transition=='different_mode').sum()))
pd.DataFrame(audit).to_csv(pub/'01_attrition_reconcile.csv',index=False)
(pub/'01_attrition_support.json').write_text(json.dumps(native(evidence)))
