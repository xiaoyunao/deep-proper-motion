"""Preserve the historic denominator; verify, then separately audit the label join."""
from attr_freeze import *
from test_v228_pairs import native
from v228_reverse import sky,S
import gc
stamp=json.loads((a/'freeze.json').read_bytes())
assert sha(a/'base.parquet')==stamp['base']
base=pd.read_parquet(a/'base.parquet')
g=base.loc[base.opp].copy()
old=set(base.loc[base.external.notna(),'q'])
full=set(base.q)
del base
rfile=u/'census/private_reverse.parquet'
assert sha(rfile)==json.loads((u/'census/reverse.json').read_bytes())['sha']
ref=pd.read_parquet(rfile)
base_nom=pd.read_parquet(a/"base.parquet",columns=["q","external","T"])
nom=base_nom[base_nom["T"] & ~base_nom.external.isin(ref.loc[ref.same & ref.unique,"physical_id"])]
bad=ref[~ref.unique]
extra=ref[ref.extra]
assert [len(ref),len(nom),len(bad),len(extra)]==[2352167,31,608,25922]
for key,tr in dict(rev_ex=extra,rev_diff=nom,rev_amb=bad).items():
 g[key]=g.q.isin(tr.q)
 print(key,len(tr),tr.q.nunique(),g.loc[g[key]].groupby(['band','quad']).size().to_dict())
def candidates(neg):
 data=[]
 for i,m in enumerate(json.loads((a/'scan.json').read_bytes())):
  p=a/'scan'/('%04d.parquet'%(96*i))
  assert sha(p)==m['sha']
  piece=pd.read_parquet(p)
  data.append(piece[piece.neg==neg].drop(columns=['neg','ra','dec','ra_deg','dec_deg','origin']))
 x=pd.concat(data,ignore_index=True)
 del data
 # Nearest and margin, each direction, including excluded neighbours and occupied IDs.
 x.sort_values('d',inplace=True,kind='stable')
 x.reset_index(drop=True,inplace=True)
 for key,col in [('physical_id','back'),('q','fwd')]:
  x[col]=~x.duplicated(key)
  x[col+'_margin']=x.groupby(key,sort=False).d.shift(-1).fillna(1.302)-x.d
 x['direct']=x.back&x.d.le(.5)
 y=x.loc[x.direct,['physical_id','q','d','back_margin','spec']].copy()
 y['ok']=y.back_margin.gt(.3)&y.q.isin(full)&~y.q.duplicated(keep=False)
 if not neg:
  both=y.merge(ref,on=['physical_id','q'],validate='1:1')
  assert len(both)==len(y)==len(ref) and (both.ok==both.unique).all()
  np.testing.assert_allclose(both.d,both.sep,atol=2e-8,rtol=0)
  print('reverse anchor',len(y),sum(y.ok))
 z=x.loc[x.fwd].copy()
 z['strict']=z.back & z.back_margin.gt(.3)&z.fwd_margin.gt(.3)&z.q.isin(full)&~z.spec&~z.q.isin(old)&~z.competition.fillna(True)
 z['accept']=z.strict&z.d.le(.5)&z.td.le(.5)&z.physical_id.isin(y[y.ok].physical_id)
 print('counterfactual',neg,len(x),len(z),z.accept.sum(),z.d.le(.5).sum())
 return z.set_index('q')
n=candidates(True)
g['neg']=g.q.isin(n.index[n.accept])
g['negnear']=g.q.isin(n.index[n.d.le(.5)])
del n
y=candidates(False)
cols=['physical_id','E','N','d','td','spec','competition','accept','strict','back','fwd_margin','back_margin','status']
g=g.join(y[cols].add_prefix('new_'),on='q')
del y
gc.collect()
g['patch']=g.new_accept.eq(True)
g['matched_id']=g.new_physical_id
g['wide']=g.new_strict.eq(True)&g.new_d.le(1.)&g.new_td.le(1.)
assert not (g.patch&(~g.rev_ex|g['T']|g.external.notna())).any()
assert not g.loc[g.patch,'matched_id'].duplicated().any()
m=pd.read_parquet(a/'master.parquet')
g=g.merge(m.rename(columns={'origin':'ground_origin','physical_id':'own_id'}),on='q',how='left',validate='1:1')
g['linked']=g.own_id.notna()
assert g.loc[g.linked,'own_id'].eq(g.loc[g.linked,'external']).all()
print('index status',g.groupby(['band','linked','quad']).size().to_dict())
print('v223 stages',g[g.opp&g.band.eq(22)&g.quad.eq('onlyX')].groupby(['mode','jmode','scan_zone'],dropna=False).size().to_dict())
def reason(g):
 return np.select([g['T'],g.patch,g.new_d.le(.5),g.external.isna(),g['mode'].eq('sdss_only'),
    g['mode'].eq('nsc_only'),g['mode'].eq('joint_two_epoch'),g.linked&g.scan_zone.ne(3),
    g.linked&g.primary_sample.eq(False)],['IN_T','A_LINK','A_AMBIG','NO_HIST','SINGLE_SDSS','SINGLE_NSC','TWO','ZONE','OTHER_RULE'],default='UNKNOWN')
g['first_reason']=reason(g)
g['transition']=np.where(g.external.notna(),np.where(g.linked,np.where(g.jmode.eq(g['mode']),'same_mode','different_mode'),'no_owner'),'no_history')
g['samp']=np.where(g.tile%2==0,'dev','held')
g['xtail']=g.X&(np.hypot(g.xiao_pm_e,g.xiao_pm_n)>20)
g['ttail']=g['T']&(np.hypot(g.E,g.N)>20)
g['newtail']=g.patch&(np.hypot(g.new_E,g.new_N)>20)
g['was_occupied']=g.external.notna()|g.new_spec.eq(True)
g['delta_ok']=g.patch&~g.newtail
g['denied']=~g['T']&g.new_d.le(.5)&~g.patch
g['prev_qual']=g.passes.eq(127)
g['present']=g['T']|g.patch
g['tok']=g['T']&~g.ttail
g['xok']=g.X&~g.xtail
g['changed']=g['T']&g.new_d.le(.5)&g.new_physical_id.ne(g.external)
g['reject_conflict']=g.denied&g.new_competition.eq(True)
g['failed_margin']=g.denied&(g.new_back_margin.le(.3)|g.new_fwd_margin.le(.3))
g['fail_reverse']=g.denied&g.new_back.ne(True)
g['edge_position']=g.new_d.le(.5)&g.new_td.gt(.5)
for key in ['run','night','span','edge']:
 g['survey_'+key]={'run':g.runs.fillna(g.nr),'night':g.nights.fillna(g.nn),'span':g.baseline.fillna(g.years),'edge':g.edge.fillna(g.boundary)}[key]
salt=(a/'salt').read_bytes()
x=g[(g.band==22)&g.quad.eq('onlyX')].copy()
print('core',x.groupby('first_reason').size().to_dict())
x['key_sha256']=[hashlib.sha256(salt+('%s:%s:%d'%i).encode()).hexdigest() for i in zip(x.origin,x.raw,x.q)]
x[['key_sha256','first_reason']].sort_values('key_sha256').to_csv(a/'classified.csv.gz',index=False)
g.to_parquet(a/'classified.parquet',index=False,compression='zstd')
metrics='X T xok tok xtail ttail patch negnear neg newtail delta_ok denied wide rev_ex rev_diff rev_amb linked was_occupied changed reject_conflict failed_margin fail_reverse edge_position prev_qual'.split()
def emit(frame,keys):
 z=frame.groupby(keys,sort=True)
 out=z[metrics].sum().astype(int);out.insert(0,'n',z.size())
 return out.reset_index()
emit(g,['band','quad','first_reason']).to_csv(pub/'01_attrition_flow.csv',index=False)
g['history']=g['mode'].fillna('no_history')
g['lat']=pd.cut(np.abs(np.degrees(np.arcsin(sky(g.ra.values,g.dec.values)@np.array([-.867666149,-.198076373,.455983776])))),[0,30,60,91],right=False)
g['qmag']=np.floor(g.reference_r*4)/4
g['runclass']=np.select([g.survey_run.eq(0),g.survey_run.eq(1),g.survey_run.gt(1)],['0','1','2+'],'unknown')
g['coverage']=g.wherebits.astype(str)
g['nightclass']=pd.cut(g.survey_night,[-1,0,1,3,10,np.inf],labels=['0','1','2-3','4-10','11+'])
g['spanclass']=pd.cut(g.survey_span,[-1,5,10,15,20,np.inf],right=False)
g['separation_class']=pd.cut(g.new_d,[0,.1,.2,.3,.4,.50000001,1.00000001,1.303],right=False)
g['fallback']=g.status.fillna('no_tagged_T')
g['support']=np.where(g.external.isna(),'unknown',np.where(g.conflict.eq(True),'competition',np.where(g.linked,'isolated','no_index')))
g['density']=pd.qcut(g.groupby('tile').q.transform('size'),4,labels=False,duplicates='drop')
for name,keys in [('strata','origin qmag lat runclass coverage nightclass spanclass support fallback density transition history separation_class survey_edge samp'),('spatial','tile')]:
 out=[]
 for col in keys.split():
  g['value']=g[col].astype(object).where(g[col].notna(),'missing').astype(str)
  r=emit(g,['band','quad','value'])
  if name=='spatial':
   low=r.groupby(['band','value']).n.transform('sum').lt(30)
   g.loc[g.value.isin(r[low].value),'value']='low_support'
   r=emit(g,['band','quad','value'])
  r.insert(0,'by',col);out.append(r)
 pd.concat(out,ignore_index=True).to_csv(pub/('01_attrition_'+name+'.csv.gz'),index=False)
