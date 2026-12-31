"""Identify the actual SDSS stage of a failed fit in sampled *known* physical tracks."""
from attr_freeze import *
import pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from deep_pm.production_targets_v27 import registry,physical_groups,context
from deep_pm.chromatic_visits_v29 import native
from deep_pm.unified_selection_v27 import native_quality,target_mask
from v228_reverse import S,sky
from test_v228_pairs import native as clean
import multiprocessing as mp
prior=b/'v2.7/main-production/origins'
def one(task):
 core,targets=task
 entry=reg[core];source=Path(entry['source'])
 p=prior/(core+'.parquet')
 note=json.loads((prior/(core+'.json')).read_bytes())
 assert sha(p)==note[p.name]
 ids=set(targets.external)
 tracks=[]
 import pyarrow.compute as pc,pyarrow as pa
 choices=pa.array(list(ids))
 for data in pq.ParquetFile(p).iter_batches(batch_size=8192,columns=['physical_id','ids','fit_ids','native_flag_words','mode'],use_threads=False):
  tracks.extend(data.filter(pc.is_in(data.column(0),value_set=choices)).to_pylist())
 if not tracks:return []
 where={k:(i,t) for i in tracks for k,t in zip(i['ids'],i['native_flag_words']) if k.startswith('SDSS:')}
 if not where:return []
 samples=native(source,entry,set(where),indexed=True).reset_index(drop=True)
 assert len(samples)==len(where) and set(samples.detection_id)==set(where)
 words=[where[k][1].split(':') for k in samples.detection_id]
 early=pd.DataFrame([[int(w[0],16),int(w[1],16)] for w in words],index=samples.detection_id,columns=['flags','flags2'])
 flags=native_quality(samples,early)
 good=target_mask(samples,early) & samples.time_scale.eq('TT').to_numpy()
 _,_,comp,_=physical_groups(samples,components)
 accepted=np.array([k in where[k][0]['fit_ids'] for k in samples.detection_id])
 assert (accepted==(good&(comp>=0))).all()
 result=pd.DataFrame(dict(external=[where[k][0]['physical_id'] for k in samples.detection_id],
      badflag=~flags,no_position=flags&~good,no_net=good&(comp<0),fitted=accepted,total=np.ones(len(accepted),int)))
 # Split the disjoint inputs to target_mask. Presence of an error column alone is insufficient.
 err=samples[['sigma_east_mas','sigma_north_mas']].to_numpy(float)
 xy=samples[['ra_deg','dec_deg']].to_numpy(float)
 result['bad_time']=~(np.isfinite(samples.observation_time.to_numpy(float))&samples.time_scale.eq('TT').to_numpy())
 result['bad_xy']=~(np.isfinite(xy).all(1)&(np.abs(xy[:,1])<=90))
 result['missing_sigma']=~np.isfinite(err).all(1)
 result['finite_nonpositive_sigma']=np.isfinite(err).all(1)&(err<=0).any(1)
 assert np.array_equal(flags & result.iloc[:,-4:].any(axis=1).values,flags&~good)
 return result.groupby('external').sum().reset_index().to_dict('records')
if __name__=='__main__':
 z=pd.read_parquet(a/'trace.parquet')
 g=pd.read_parquet(a/'classified.parquet',columns=['q','external','ground_origin','first_reason','quad'])
 x=z.merge(g,on=['q','quad'],validate='1:1')
 entries,_=registry(b/'v2.4/joint');reg={e['core']:e for e in entries}
 components=context(b)[0]
 # Only revisit target cores; absent or displaced personal tracks are unknown.
 eligible=x[x.external.notna()&x.ground_origin.eq(x.core)]
 print('fixed sample',len(x),len(eligible),eligible.core.nunique())
 with mp.get_context('fork').Pool(5) as pool:
  t=pd.DataFrame([w for r in pool.imap_unordered(one,eligible.groupby('core')) for w in r])
 assert t.external.is_unique
 z=x.merge(t.rename(columns={'total':'nmeas'}),on='external',how='left',validate='many_to_one')
 z['cause']=np.select([z.nmeas.isna(),z.fitted.gt(0),z.no_net.gt(0),z.no_position.gt(0),z.badflag.gt(0)],
    ['no_exact_early_member','fitted','reference','time_or_position','flag'],'other')
 z.to_parquet(a/'early.parquet',index=False)
 y=z.groupby(['quad','first_reason','cause'])
 out=y[['badflag','no_net','no_position','fitted','nmeas']].sum().astype(int)
 out['n']=y.size()
 out['cores']=y.core.nunique()
 out.to_csv(pub/'01_attrition_native.csv')
 print(out.loc['onlyX'].to_string())
