"""Window stability of fixed J + compact T. These are developer fields, not truth."""
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import os
import sys

import numpy as np
import pandas as pd
from . import stellar_edges_v216 as old
from .unified_model_v212 import clean

BASELINE = '9036370a71fe5a65e64ed861f456be46acfadf3d5448440e3939aa4b469c369e'
PAIRS = [('core','buffer'), ('core','shift'), ('core','grid'),
         ('cutcore','cutbuffer'), ('cutcore','cutshift'), ('cutcore','core'), ('J','core')]
HALO = .45
GRID_SHIFT = .05


def ranks(n):
    # v2.16 four fields first. Eight additional interior ranks chosen by support, not PM.
    initial = np.linspace(0,n-1,min(n,4)).round().astype(int)
    rest = np.delete(np.arange(n),initial)
    ix = np.floor((np.arange(min(8,len(rest)))+.5)*len(rest)/8).astype(int)
    return list(initial) + list(rest[ix] if len(rest)>=8 else rest)


def choose(p):
    """Choose weak/strong coverage from observational support only."""
    meta=pd.read_parquet(p,columns=['sid','origin','component','ra_deg','dec_deg','group','sample'],
                        filters=[('sample','in',['ref','test','QSO'])],use_threads=False)
    t=meta[meta['sample']=='ref']
    src=t.drop_duplicates('sid').copy()
    src['nv']=src.sid.map(t.sid.value_counts())
    pos=meta[meta['sample']!='ref'].drop_duplicates('sid')
    rows=[]
    for (n,k),g in src.groupby(['origin','component']):
        if len(g)<120:continue
        c=(float(g.ra_deg.median()),float(g.dec_deg.median()))
        count=src.loc[src.component.eq(k)]
        count=count.loc[old.angular(count,c)<.70]
        nv=int(count.nv.sum())
        nt=int((old.angular(pos[pos.origin.eq(n)],c)<.45).sum())
        if nv<2000 or nv>125000 or nt<40:continue
        use=t[t.sid.isin(count.sid)]
        groups=use.groupby('group').sid.nunique()
        kept=groups[groups>=5]
        if len(kept)<3 or len(kept)>300:continue
        rows.append(dict(n=n,k=int(k),center=c,nref=len(count),nv=nv,nt=nt,groups=len(kept),
                         support=float(np.percentile(kept,20)),r50=float(np.median(old.angular(g,c)))))
    rows.sort(key=lambda v:(v['support'],v['nv'],v['n']))
    if len(rows)<3:raise ValueError('insufficient preselected development fields')
    ranked=ranks(len(rows))
    chosen=[rows[j] for j in ranked]
    allowed=set()
    for i in chosen:
        keep=src.component.eq(i['k'])&(old.angular(src,i['center'])<.70)
        allowed.update(src.loc[keep,'origin'].unique())
    return chosen,sorted(allowed),len(rows)


def legacy_ids(m, ref, original):
    """Exact v216 source sampling and complete connected support, without solving L again."""
    f = original[original.component.eq(m['k']) & original.origin.eq(m['n'])]
    src = f.drop_duplicates('sid').copy()
    src['edge'] = .45 - old.angular(src,m['center'])
    src['overlap'] = old.angular(src,m['center'],.12)<=.45
    src = src[src.edge>=0]
    src = src.loc[pd.util.hash_pandas_object(src.sid,index=False).nsmallest(950).index]
    n = len(src)
    ref = ref[ref.component.eq(m['k'])]
    heads = ref.drop_duplicates('sid')
    for radius, offset in old.ARMS.values():
        keep = heads.sid[old.angular(heads,m['center'],offset)<radius]
        h = old.peel(ref[ref.sid.isin(keep)])
        if h.empty:
            return n,src.iloc[:0]
        labels = old.connected(h,pd.Index(sorted(h.group.unique())))
        code = f.group.map(labels)
        groups = code.groupby(f.sid)
        ok = (groups.nunique()==1) & (groups.count()==groups.size())
        src = src[src.sid.isin(ok.index[ok])]
    return n,src


def truncate(m, ref, visits, surface):
    """Re-estimate the residual surface with independent angular cuts over fixed J residuals."""
    models, counts = {},{}
    for arm,(radius,offset) in old.ARMS.items():
        dist = old.angular(ref,m['center'],offset)
        for extra,key in [(HALO,arm),(0.,'cut'+arm)]:
            r = ref[dist < radius+extra]
            counts[key] = dict(entries=len(r),groups=r.group.nunique(),sources=r.sid.nunique())
            models[key] = surface(r,visits) if len(r) else np.zeros((len(visits),2))
            if key=='core':
                models['grid'] = surface(r,visits,shift=GRID_SHIFT) if len(r) else models[key]
    return models,counts


def tracks(f,center,deltas):
    """All correction vectors are east/north mas, before projection and IRLS."""
    jac = old.kernels.jac(f)
    cov = (jac*(2500.+f[['sigma_east_mas','sigma_north_mas']].to_numpy(float)**2)[:,None,:])@jac.transpose(0,2,1)
    time = old.years(f.observation_time.to_numpy(float))
    y = old.kernels.xy(f,'j')
    models = dict(J=y)
    for key,d in deltas.items():
        if np.shape(d)!=y.shape or not np.isfinite(d).all():
            raise ValueError('invalid field correction')
        models[key] = y - np.einsum('nij,nj->ni',jac,d)
    rows=[]
    starts = f.drop_duplicates('sid').index
    for lo,hi in zip(starts,np.r_[starts[1:],len(f)]):
        sl = slice(lo,hi)
        row = dict(sid=f.sid.iat[lo],edge=f.edge.iat[lo],overlap=f.overlap.iat[lo])
        for key,xy in models.items():
            fit = old.fit_vector_motion(xy[sl],time[sl],cov[sl],2015.5)
            row[key] = old.icrs_motion(*fit.coeff,center)['pm_icrs_masyr']
            if not np.isfinite(row[key]).all():
                raise ValueError('nonfinite PM')
        row['archive_error'] = np.max(abs(row['J']-f[['je','jn']].iloc[lo].to_numpy(float)))
        rows.append(row)
    return rows


def contrast(rows,a,b):
    out = old.contrast(rows,a,b)
    for k in ['weak','strong']:
        out.pop(k,None)
    if 'rim_offset' in out:
        out['within03'] = np.max(abs(np.r_[out['median'],out['rim_offset']]))<=.30
    return out


def summarize(rows):
    return {a+'_'+b:contrast(rows,a,b) for a,b in PAIRS}


def compute(rank):
    from .stellar_field_v217 import surface
    m = CHOSEN[rank]
    n,src = legacy_ids(m,REF,STAR)
    f = CURRENT[CURRENT.sid.isin(src.sid)].copy()
    if not f.component.eq(m['k']).all() or not f.origin.eq(m['n']).all():
        raise ValueError('source identity changed')
    src = src.set_index('sid')
    f['edge'] = f.sid.map(src.edge)
    f['overlap'] = f.sid.map(src.overlap)
    f = f.sort_values(['sid','observation_time']).reset_index(drop=True)
    rows,counts = [],{}
    if len(f):
        parts = [INDEX[g] for g in f.group.unique() if g in INDEX]
        rr = LOCAL.iloc[np.concatenate(parts)] if parts else LOCAL.iloc[:0]
        rr = rr[old.angular(rr,m['center'])<1.16]
        shifts,counts = truncate(m,rr,f,surface)
        rows = tracks(f,old.prod.CTX[1][m['k']][0],shifts)
    overlap = [r for r in rows if r['overlap']]
    fields = dict(selection={k:v for k,v in m.items() if k not in ('k','n')},
                  sampled=n,legacy=len(src),common=len(rows),overlap=len(overlap),support=counts,
                  archive_max=max((r['archive_error'] for r in rows),default=None),
                  pairwise=summarize(rows),overlap_shift=contrast(overlap,'core','shift'))
    print('T edges',rank,n,len(src),len(rows),len(overlap),flush=True)
    return fields,rows


def run(ref,visits,stage):
    global CHOSEN,REF,STAR,CURRENT,INDEX,LOCAL
    if stage!='dev':
        raise ValueError('edge comparisons are for development only')
    p = old.O/'expanded/private_join.parquet'
    if old.digest(p)!=old.SIG or old.digest(old.O/'private_network.parquet')!=old.OLD:
        raise ValueError('development cache changed')
    CHOSEN,names,count = choose(p)
    cols = 'sid origin component group ra_deg dec_deg'.split()
    REF = pd.read_parquet(p,columns=cols,filters=[('sample','==','ref'),('origin','in',names)],use_threads=False)
    s = pd.read_parquet(p,columns=cols+['kind','zone','mode','observation_time'],
        filters=[('sample','in',old.TAGS),('origin','in',names)],use_threads=False)
    split = s.kind.eq('APO/r').groupby(s.sid).transform('nunique').eq(2)
    STAR = s[split & s.zone.eq(3) & s['mode'].str.startswith('joint',na=False)].reset_index(drop=True)
    CURRENT = visits[visits.sid.isin(STAR.sid)].copy()
    keys = ['sid','group','observation_time']
    def ordered(a):
        return a.sort_values(keys)[keys].reset_index(drop=True)
    pd.testing.assert_frame_equal(ordered(STAR[STAR.sid.isin(CURRENT.sid)]),ordered(CURRENT),
                                  check_dtype=False,check_exact=True)
    LOCAL = ref[['ra_deg','dec_deg','sid','group','q','e','n']]
    INDEX = LOCAL.groupby('group',sort=False,observed=True).indices
    try:
        with ProcessPoolExecutor(min(6,len(CHOSEN),len(os.sched_getaffinity(0))),
                                 mp_context=get_context('fork')) as pool:
            pairs = list(pool.map(compute,range(len(CHOSEN))))
    finally:
        INDEX = LOCAL = REF = STAR = CURRENT = None
    rows = [r for field,part in pairs for r in part]
    if len(set(r['sid'] for r in rows))!=len(rows):
        raise ValueError('nonunique edge source')
    original = [r for field,part in pairs[:4] for r in part]
    return clean(dict(source=old.SIG,cached=old.OLD,production=old.BASE,code=old.digest(Path(__file__)),
        eligible=count,geometry=old.ARMS,halo=HALO,grid_shift=GRID_SHIFT,baseline=BASELINE,
        fields=[info for info,part in pairs],common=summarize(original),
        extended=summarize(rows),overlap_shift=contrast([r for r in rows if r['overlap']],'core','shift')))


def series(report,base):
    """Overlay archived L only when selection, eligibility, populations and radial support agree."""
    a,b = report['common'],base['common']['core6_shift6']
    if any(report[k]!=base[k] for k in ('source','cached','production','geometry','eligible')):
        raise ValueError('incompatible baseline')
    overlay = (len(report['fields'])>=4 and all(
        i['selection']==j['selection'] and i['sampled']==j['n'] and i['legacy']==i['common']==j['common']
        for i,j in zip(report['fields'][:4],base['fields'])))
    if overlay:
        overlay = ([p['n'] for p in a['core_shift']['profiles']]==[p['n'] for p in b['profiles']])
    curves = [(b,'L   Shift','#333333','o','--')] if overlay else []
    curves.extend([(a['cutcore_cutshift'],'T   Shift, cut','#bc3229','^','-'),
                   (a['core_grid'],'T   Half step','#b57714','s',':'),
                   (a['core_shift'],'T   Shift, halo','#12669e','D','-')])
    return curves,overlay


def render(report,output,baseline=Path('results/summary/v216_edges.json')):
    from .paper_figures_v25 import plt,STYLE,save
    output = Path(output)
    output.mkdir(parents=True,exist_ok=True)
    if old.digest(baseline)!=report['baseline'] or report['baseline']!=BASELINE:
        raise ValueError('baseline SHA mismatch')
    curves,overlay = series(report,old.read_summary(baseline))
    labels = [r'Median $\Delta\mu_{\alpha *}$',r'Median $\Delta\mu_\delta$',
              r'$P_{68}(|\Delta\mu|)$',r'$P_{95}(|\Delta\mu|)$']
    with plt.rc_context(STYLE):
        fig,axes = plt.subplots(2,2,figsize=(7.35,5.1),sharex=True)
        fig.subplots_adjust(hspace=.09,wspace=.32,top=.89,bottom=.13)
        for j,ax in enumerate(axes.ravel()):
            ax.axhline(0,lw=.65,ls='--',color='.58')
            for z,label,col,sym,ls in curves:
                support = [p for p in z.get('profiles',[]) if p['n']>=10]
                if not support:continue
                x = [p['center'] for p in support]
                y = [p['median'][j] if j<2 else p['p'][j-2] for p in support]
                ax.plot(x,y,marker=sym,color=col,lw=1,ls=ls,ms=4,mec='white',mew=.35,label=label)
            if j>=2:ax.set_xlabel('Distance inside core boundary (deg)')
            ax.set_ylabel(labels[j]+r' (mas yr$^{-1}$)')
            ax.set_xlim(0,.45)
            ax.minorticks_on()
            ax.tick_params(which='both',top=True,right=True)
        handles,text = axes[0,0].get_legend_handles_labels()
        if not handles:
            plt.close(fig)
            raise ValueError('no supported bins')
        fig.legend(handles,text,frameon=False,loc='upper center',ncol=len(handles),
                   fontsize=9,columnspacing=1.4,handletextpad=.5)
        save(fig,output,'01_edges')
    return dict(baseline=BASELINE,overlay=overlay,n=curves[-1][0]['n'],
                n_per_bin=[p['n'] for p in curves[-1][0]['profiles']],minimum=10,
                bin_width_deg=.05,fields=4,code=old.digest(Path(__file__)))


if __name__=='__main__' and sys.argv[1:2]==['plot']:
    p,out = Path(sys.argv[2]),Path(sys.argv[3])
    manifest = render(old.read_summary(p),out)
    old.save_json(out/'01_edges.json',dict(input=old.digest(p),**manifest))
