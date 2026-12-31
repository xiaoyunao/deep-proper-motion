"""Decompose external yield without changing membership or touching a signed fit."""
import os,json
from pathlib import Path
import pandas as pd
import numpy as np
import healpy as hp
from scipy.spatial import cKDTree
from test_v228_pairs import sha
assert __debug__ and os.getenv('SLURM_JOB_ID')
b=Path(os.environ['b'])
out=Path(os.environ['v'])/'public/yield'
out.mkdir(exist_ok=True)
p=b/'v2.29/attr'
a=b/'v2.28/area'
pins=json.loads((p/'freeze.json').read_text())
def save(name,t):
    pd.DataFrame(t).to_csv(out/(name+'.csv.gz'),index=False,compression=dict(method='gzip',mtime=0))
digest={name:sha(f) for name,f in [('base',p/'base.parquet'),('classified',p/'classified.parquet'),('grid',a/'private_opportunity.npy')]}
for k in ('grid','base'):assert digest[k]==pins[k]
base=pd.read_parquet(p/'base.parquet',columns='q ra dec opp wherebits tile origin reference_r X T'.split())
assert len(base)==base.q.nunique()==3063257
g=pd.read_parquet(p/'classified.parquet',columns='q ra dec origin reference_r band wherebits tile quad X T xok tok xiao_pm_e xiao_pm_n E N patch delta_ok linked prev_qual newtail rev_ex denied new_back neg negnear competition status first_reason transition survey_run survey_night survey_span samp'.split())
assert len(g)==g.q.nunique()
pd.testing.assert_frame_equal(g[base.columns.drop('opp')].set_index('q').sort_index(),base[base.opp].drop(columns='opp').set_index('q').sort_index(),check_dtype=False)
grid=np.load(a/'private_opportunity.npy',allow_pickle=False)
i=np.floor(base.ra.values%360*20).astype(int)
j=np.floor((base.dec.values+90)*20).astype(int).clip(0,3599)
def at(i,j):return grid[i//20+360*(j//20),j%20,i%20]
def near(i,j):return (at(i,j)&11)==11
assert (at(i,j)==base.wherebits).all()
inside=near(i,j)
assert (base.opp==(inside&base.reference_r.ge(21)&base.reference_r.lt(23.5))).all()
base['tier']=np.select([base.reference_r.isna(),base.reference_r.lt(21),base.reference_r.ge(23.5)],['unknown','bright','faint'],'target')
save('parent',base.groupby(['origin','tier','wherebits','opp']).size().reset_index(name='n'))
i=i[base.opp];j=j[base.opp]
edge=np.logical_or.reduce([~near((i+u)%7200,(j+v).clip(0,3599)) for u in (-1,0,1) for v in (-1,0,1)])
g['edge']=g.q.map(pd.Series(edge,index=base.q[base.opp]))
xyz=hp.ang2vec(base.ra.values,base.dec.values,lonlat=True)
tree=cKDTree(xyz)
density=tree.query_ball_point(xyz[base.opp.to_numpy()],2*np.sin(np.deg2rad(.05)),return_length=True,workers=4)-1
g['dense']=g.q.map(pd.Series(density>=50,index=base.q[base.opp]))
del tree,base,xyz
centres=pd.read_csv('kit/ring8_centres.csv').set_index('tile')
def region(b,d,cut=35):return np.where(b<0,'S',np.where(d>=cut,'H','L'))
g['region']=g.tile.map(pd.Series(region(centres.b,centres.dec),index=centres.index))
assert np.array_equal(g.tile,hp.ang2pix(8,g.ra.values,g.dec.values,lonlat=True))
low=g.groupby(['tile','band']).size().loc[lambda u:u<30].index.get_level_values(0)
g['show']=~g.tile.isin(low)
g['zone']=g.region.where(g.show,'merged')
g['outer']=g.tile.where(g.show,-1)
g['r0']=np.floor(4*g.reference_r)/4
g['dec0']=np.floor(g.dec/5)*5
g['both']=g.quad.eq('both')
g['plus']=g.both&~g.xok&g.tok
g['minus']=g.both&g.xok&~g.tok
g['xtail']=g.X&~g.xok
g['ttail']=g['T']&~g.tok
g['onlyXgood']=g.xok&~g['T']
g['onlyTgood']=g.tok&~g.X
g['net']=g.tok.astype(int)-g.xok.astype(int)
g['common']=g.net*g.both
g['exclusive']=g.net-g.common
g['solved']=g['T'].astype(int)-g.X.astype(int)
g['tail']=g.solved-g.net
g['no']=g.quad.eq('none')
g['xone']=g.quad.eq('onlyX')
g['tone']=g.quad.eq('onlyT')
g['xbad_common']=g.both&g.xtail
g['tbad_common']=g.both&g.ttail
assert (g.xok==(g.X&(np.hypot(g.xiao_pm_e,g.xiao_pm_n)<=20))).all()
assert (g.tok==(g['T']&(np.hypot(g.E,g.N)<=20))).all()
assert (g['T']==np.isfinite(g.E+g.N)).all() and (g.X==np.isfinite(g.xiao_pm_e+g.xiao_pm_n)).all()
metrics='X T xok tok both xone tone no plus minus onlyXgood onlyTgood xtail ttail xbad_common tbad_common common exclusive net solved tail patch delta_ok newtail linked prev_qual rev_ex denied neg negnear'.split()
def sumup(df,keys):
    f=df.groupby(keys,observed=True,dropna=False)
    u=f[metrics].sum().astype(int)
    u.insert(0,'n',f.size())
    return u.reset_index()
fixed=sumup(g,['band','zone','outer','quad'])
test=pd.read_csv('frozen/results/plot_data/v229/01_attrition_spatial.csv.gz',dtype={'value':str})
test['outer']=test.value.replace('low_support','-1').astype(int)
keys=['band','outer','quad']
same=sorted(set(fixed)&set(test))
def sort(x):return x[same].sort_values(keys).reset_index(drop=True)
pd.testing.assert_frame_equal(sort(fixed),sort(test),check_dtype=False)
save('tile',fixed)
save('region',sumup(g,['band','zone']))
save('stage',sumup(g,['band','zone','quad','first_reason']))
save('provenance',sumup(g,['band','zone','origin']))
save('qmag',sumup(g,['r0','zone']))
save('rows',sumup(g,['band','zone','dec0']))
save('identity',sumup(g,['band','zone','quad','transition']))
for k,edges in [('run',[-1,0,1,2,5,np.inf]),('night',[-1,0,1,3,10,np.inf]),('span',[-1,5,10,15,20,np.inf])]:
    g['coverage']=pd.cut(g['survey_'+k],edges).astype(str)
    save(k,sumup(g,['band','zone','coverage']))
g['fallback']=g.status.fillna('not_T')
save('support',sumup(g,['band','zone','fallback']))
print('tiles verified',len(fixed))
# Unique signed contributions. Common term is split by direction.
for k in ['NO_HIST','SINGLE_NSC','SINGLE_SDSS','TWO','ZONE','A_AMBIG','A_LINK','OTHER_RULE','UNKNOWN']:
    g[k]=-(g.first_reason.eq(k)&g.onlyXgood).astype(int)
cause=['NO_HIST','SINGLE_NSC','SINGLE_SDSS','TWO','ZONE','A_AMBIG','A_LINK','OTHER_RULE','UNKNOWN','onlyTgood','common']
np.testing.assert_array_equal(g[cause].sum(axis=1),g.net)
g['n']=1
parts=['n']+metrics+cause[:-2]
g['host']=hp.ang2pix(4,centres.ra.loc[g.tile].values,centres.dec.loc[g.tile].values,lonlat=True)
g['point']=region(hp.ang2vec(g.ra.values,g.dec.values,lonlat=True)@np.array([-.867666149,-.198076373,.455983776]),g.dec)
rng=np.random.default_rng(230)
results=[];balance=[];cross=[];studies=[]
classes=['band','r0','origin','dense','edge']
# Summation by RING8 and fixed strata. For original splits use every available identity.
def compare(name,m,reg='region',block='tile',balanced=False):
    a=g.loc[m,[*classes[1:],*parts,'band','tile','host']].copy()
    a['where']=g.loc[a.index,reg]
    a=a[a['where'].isin(['H','L'])]
    if balanced:
        cnt=a.groupby([*classes,'where']).size().unstack(fill_value=0)
        target=cnt.min(axis=1)
        cnt['target']=target.where(target>=20,0)
        cnt=cnt.reset_index()
        cnt['view']=name
        balance.append(cnt)
        a=a.merge(cnt,on=classes,validate='m:1')
        a['weight']=a.target/np.where(a['where']=='H',a.H,a.L)
    else:
        a['weight']=1.
    w=a.weight.to_numpy()
    u=a[parts].to_numpy(float)*w[:,None]
    unit=pd.DataFrame(u,columns=parts)
    for k in ('where','band',block):unit[k]=a[k].to_numpy()
    unit=unit.groupby(['where',block,'band']).sum()
    ds=[];bs=[]
    for region1 in ['H','L']:
        f=unit.loc[region1]
        keys=f.index.get_level_values(0).unique()
        draw=rng.multinomial(len(keys),np.full(len(keys),1/len(keys)),size=5000)
        for band1 in (22,21,23):
            p=f.xs(band1,level='band').reindex(keys,fill_value=0).values
            v=p.sum(axis=0)
            if not v[0]:continue
            wt=w[(a['where']==region1)&(a.band==band1)]
            meta=dict(view=name,region=region1,band=band1,blocks=len(keys),positive=int((p[:,0]>0).sum()),
                 maxshare=p[:,0].max()/v[0],neff=v[0]**2/(p[:,0]@p[:,0]),parent=len(wt),
                 supported=int((wt>0).sum()),individual_ess=v[0]**2/(wt@wt),max_weight=wt.max())
            bdraw=draw@p
            vals=100*v/v[0]; vals_b=100*bdraw/bdraw[:,:1]
            for col,d,pt,draws in zip(parts,v,vals,vals_b.T):
                lo,hi=np.quantile(draws,[.025,.975])
                cross.append(dict(**meta,metric=col,count=d,rate=pt,lo=lo,hi=hi))
            if band1==23:continue
            sign=(1 if region1=='H' else -1)*(1 if band1==22 else -1)
            ds.append(sign*vals);bs.append(sign*vals_b)
    assert len(ds)==4
    D=np.sum(ds,axis=0);B=np.sum(bs,axis=0)
    for col,pt,samples in zip(parts,D,B.T):
        lo,hi=np.quantile(samples,[.025,.975])
        results.append(dict(view=name,metric=col,C=pt,lo=lo,hi=hi))
    stats=dict(zip(parts,D))
    np.testing.assert_allclose(sum(stats[k] for k in cause),stats['net'],atol=1e-9)
    print(name,stats['net'],stats['NO_HIST'],stats['SINGLE_NSC'],stats['TWO'])
    if name=='visible':np.testing.assert_allclose(stats['net'],-24.588568,atol=1e-6)
    studies.append(dict(view=name,block=block,switched=g.loc[m&g.band.eq(22)&g[reg].ne(g.region),'tile'].nunique()))
ok=g.show
compare('visible',ok)
compare('real',g.opp if 'opp' in g else g.tile.ge(0))
compare('coarse',ok,block='host')
compare('point',ok,'point')
for d in [30,40]:
    g['alt']=g.tile.map(pd.Series(region(centres.b,centres.dec,d),index=centres.index))
    compare(str(d),ok,'alt')
compare('interior',ok&~g.edge)
compare('edge',ok&g.edge)
support=g.groupby(['tile','band']).both.sum().unstack(fill_value=0)
compare('hundred',ok&g.tile.isin(support[[21,22]].min(axis=1).loc[lambda u:u>=100].index))
for tag,sel in [('all',ok),('dev',ok&g.samp.eq('dev')),('held',ok&g.samp.eq('held'))]:
    compare('balanced_'+tag,sel,balanced=True)
save('contrast',results)
save('denominator',cross)
save('balance',pd.concat(balance,ignore_index=True))
save('views',studies)
(out/'inputs.json').write_text(json.dumps(digest))
