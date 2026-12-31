"""Figure 1. Frozen J coordinates, signed T support and observing conditions.

Run from the repository root with PYTHONPATH=src. Input consists exclusively
of the public aggregate tables, with zero distinct from a suppressed count.
"""
import argparse
import hashlib
import json
from pathlib import Path

import healpy as hp
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize, SymLogNorm, ListedColormap, LinearSegmentedColormap
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from deep_pm.paper_figures_v25 import sky, STYLE, plt

RELEASE='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
POLE=(-0.8676661375596585, -0.19807633727300056, 0.45598381368730206)
TICKS=[0,.25,1,3,10,30,100]
LOWER=30


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(summary):
    census=summary/'census'
    area=summary/'area'
    metadata=json.loads((census/'checks.json').read_text())
    check=json.loads((area/'area.json').read_text())
    if metadata['release']!=RELEASE or metadata['pilot'] or not metadata['passed']:
        raise ValueError('Only the full signed readout is eligible')
    tables={}
    if check['source']['census']!=sha(census/'checks.json') or check['source']['occupancy']!=metadata['aux_sha256']['raster']:
        raise ValueError('area and census masks differ')
    inputs={f.name:sha(f) for f in [census/'checks.json',area/'area.json']}
    for key,name in [('held','held.json'),('support','support.csv.gz')]:
        inputs[name]=sha(census/name)
        if inputs[name]!=metadata['aux_sha256'][key]:
            raise ValueError('changed '+name)
    for ns in (32,64):
        p=area/f'area{ns}.csv.gz'
        q=census/f'sky{ns}.csv.gz'
        if sha(p)!=check['sha'][str(ns)] or sha(q)!=metadata['aux_sha256'][f'sky{ns}']:
            raise ValueError('sky/area digest mismatch')
        for path in (p,q): inputs[path.name]=sha(path)
        geom=pd.read_csv(p).set_index('cell')
        catalogue=pd.read_csv(q).set_index('cell')
        if not (geom.index.is_unique and catalogue.index.is_unique and
                np.array_equal(geom.index,np.arange(hp.nside2npix(ns)))):
            raise ValueError('bad HEALPix ordering')
        if abs(geom.A_multi_opp.sum()-check['total']['A_multi_opp'])>1.e-5:
            raise ValueError('incomplete denominator')
        tables[ns]=(geom,catalogue.reindex(geom.index))
    lat=census/'latitude.csv'
    inputs[lat.name]=sha(lat)
    if sha(lat)!=metadata['latitude_sha256']:
        raise ValueError('latitude digest mismatch')
    f=pd.read_csv(lat)
    f=f.loc[(f.position=='J')&(f.layer=='A')].set_index('abs_b_deg')
    if f.loc['all','total']!=262680024:
        raise ValueError('changed A denominator')
    return tables,f,inputs,check,metadata


def statistics(ns,mask,denominator):
    """RING8 effective blocks from fixed N or geometric mass, not an independence claim."""
    pix=hp.ang2pix(8,*hp.pix2ang(ns,np.flatnonzero(mask)))
    weights=np.asarray(denominator,float)[mask]
    totals=np.bincount(pix,weights)
    return dict(nside=ns,cells=int(mask.sum()),mass=float(weights.sum()),
                blocks8=int(np.count_nonzero(totals)),
                kish_blocks8=float(totals.sum()**2/(totals@totals)) if len(totals) else None)


def map_panel(fig,rect,ns,values,sparse,cmap,norm,ticks,label,tag,tick_labels=None):
    ax=fig.add_axes(rect,projection='mollweide')
    ra,dec=hp.pix2ang(ns,np.arange(len(values)),lonlat=True)
    layer=sky(ax,ra,dec,values,norm,cmap,size=2.75 if ns==32 else 1.,
              label_lat=-.65,paper_labels=True)
    ax.text(.025,.96,tag,ha='left',va='top',transform=ax.transAxes,fontsize=10)
    for txt in list(ax.texts):
        if txt.get_text()=='Galactic Plane':
            txt.remove()
    for line in ax.lines:
        x,y=line.get_data()
        if len(x)<3: continue
        i=int(np.argmin(np.hypot(x-.5,y+.82)))
        if 0<i<len(x)-1 and np.hypot(x[i]-.5,y[i]+.82)<.3:
            p,q=ax.transData.transform([(x[i-1],y[i-1]),(x[i+1],y[i+1])])
            angle=(np.degrees(np.arctan2(*(q-p)[::-1]))+90)%180-90
            ax.annotate('Galactic Plane',(x[i],y[i]),xytext=(4,6),textcoords='offset points',
                rotation=angle,rotation_mode='anchor',ha='center',va='center',color='#8347a0',fontsize=7)
            break
    if sparse is not None and np.any(sparse):
        a,d=ra[sparse],dec[sparse]
        ax.scatter(-np.deg2rad((a-90.)%360.-180.),np.deg2rad(d),facecolor='none',
                   s=2 if ns==32 else .8,edgecolor='#bbc1cb',lw=.35,rasterized=True,zorder=2.5)
    cb=fig.colorbar(layer,cax=fig.add_axes([.16,rect[1]-.023,.68,.012]),
                    orientation='horizontal',label=label)
    cb.set_ticks(ticks,labels=tick_labels or [f'{x:g}' for x in ticks])
    cb.ax.tick_params(labelsize=8,length=2)
    cb.ax.xaxis.set_minor_locator(NullLocator())


def write(fig,out,stem):
    for ext,extra in [('pdf',dict(metadata={'CreationDate':None,'ModDate':None})),('png',{})]:
        fig.savefig(out/f'{stem}.{ext}',bbox_inches='tight',dpi=300,**extra)
    plt.close(fig)


def percentage(num,den):
    return 100*np.divide(num,den,out=np.full(len(den),np.nan),where=den>=LOWER)


def report_tables(summary,out,area,metadata):
    """Reconstruct totals independently across fully unsuppressed marginals."""
    census=summary/'census'
    products={}
    def save(frame,name):
        f=out/('01_'+name+'.csv')
        frame.to_csv(f,index=False,float_format='%.12g')
        products[f.name]=sha(f)
    lat=pd.read_csv(census/'latitude.csv')
    pair=lat[lat.abs_b_deg!='all'].copy()
    den=pair.groupby(['position','layer']).no_local.transform('sum')
    pair['pct_none_given_lat']=100*pair.no_local/pair.total
    pair['pct_lat_given_none']=100*pair.no_local/den
    pair['pct_partial']=100*pair.partial/pair.total
    pair['pct_any']=100*(pair.partial+pair.no_local)/pair.total
    save(pair,'latitude')
    full=lat[(lat.position=='J')&(lat.abs_b_deg=='all')].set_index('layer')
    data=pd.read_csv(census/'support.csv.gz',keep_default_na=False,na_values=[''])
    keys=metadata['steps']
    by_cond=[]
    for k in ['dec_deg','b_J_deg','r','obs_gi','baseline','span_years','runs','nights','nsc_nights']:
        subset=data.loc[data.axis==k]
        if subset[keys].isna().any().any():
            raise ValueError('censored entry in '+k)
        counts=subset.groupby(['layer','bin'])[keys].sum().astype('int64')
        sums=counts.groupby(level='layer').sum()
        if k=='dec_deg':
            base=sums
            if not (sums.n==full.loc[sums.index,'total']).all():
                raise ValueError('latitude and marginal mismatch')
        else:
            pd.testing.assert_frame_equal(sums,base)
        if k=='nsc_nights':
            old=counts.copy()
        if k=='r':
            known=counts.reset_index()
            if known['bin'].isin(['NA','23.5']).any():
                raise ValueError('changed magnitude support')
        by_cond.append(counts.reset_index().assign(axis=k))
    totals=base.copy().reset_index().assign(axis='all',bin='all')
    panel=pd.concat([totals,*by_cond],ignore_index=True)[['axis','bin','layer']+keys]
    if (panel[keys].diff(axis=1)>0).any().any():
        raise ValueError('non-nested steps')
    for a,b in zip(keys[:-1],keys[1:]):
        panel['lost_'+b]=panel[a]-panel[b]
        panel['pct_'+b]=100*panel[b]/panel.n
    save(panel,'ladder')
    tab=base.copy()
    for k,labels in [('two',['2','3','5','10','20']),('five',['5','10','20'])]:
        past=old.loc[(slice(None),labels),:].groupby(level='layer').ten.sum()
        tab[k+'_if_old_night']=past
        tab[k+'_added_by_night_recovery']=tab[k]-past
    save(tab.reset_index(),'stations')
    sky={'all':area['total'],**area['latitude']}
    defs=pd.DataFrame.from_dict(sky,orient='index').T.rename_axis('mask')
    phases=pd.DataFrame(area['phase'])
    defs['phase_min']=phases.min()
    defs['phase_max']=phases.max()
    for lo,hi in [('lt30','ge30'),('gal_south','gal_north'),('icrs_south','icrs_north')]:
        np.testing.assert_allclose(defs[lo]+defs[hi],defs['all'],atol=1.e-6,rtol=0)
    save(defs.reset_index(),'area_deg2')
    sample=[]
    held=json.loads((census/'held.json').read_text())
    if held['no_local_delta']['max_abs']!=0.:
        raise ValueError('no_local J and T differ')
    for group,d in held['galaxy'].items():
        if d['n']<10:
            continue
        row=dict(zip(['role','sample'],group.split('/')),n=d['n'],occupied64=d['occupied64'],
                 T_coverage68=d['ellipse68_95'][0],T_coverage95=d['ellipse68_95'][1])
        for method in 'JT':
            v=d[method]
            for k in ['mean','median','nmad']:
                for label,val in zip('EN',v[k]):
                    row[method+'_'+k+'_'+label]=val
            for k in ['p68','p95','n20','frac20']:
                row[method+'_'+k]=v[k]
            np.testing.assert_allclose(v['n20']/row['n'],v['frac20'])
        row['pct_p68_reduction']=100*(1-row['T_p68']/row['J_p68'])
        sample.append(row)
    save(pd.DataFrame(sample),'galaxies')
    return products


def draw(summary,out):
    out=Path(out)
    summary=Path(summary)
    out.mkdir(exist_ok=True,parents=True)
    tables,lat,inputs,area,metadata=read(summary)
    manifest=dict(method='v2.27 full dual T / W0 / repeat. J2015.5 parent position. '
                  'HEALPix RING, RING8 counts and Kish effective number by plotted mass. '
                  'Groups can share observations. No independence assumed.',
                  release=RELEASE,inputs=inputs,limits={'min_n':LOWER,
                  'fallback_percent_ticks':TICKS,'coverage_percent':[0,100]},
                  sky32={},sky64={})
    manifest['tables']=report_tables(summary,out,area,metadata)
    manifest['plot_code']=sha(Path(__file__))
    g,c=tables[32]
    norm=SymLogNorm(linthresh=.25, vmin=0., vmax=100., base=10)
    # Historical same-component opportunity. White outside registered scope.
    frac=g.A_multi_opp.values
    den=g.registered.values
    use=den>0
    if not np.all(frac<=den+1.e-8):raise ValueError('area exceeds opportunity')
    values=100*np.divide(frac,den,out=np.full_like(den,np.nan),where=use)
    stats=statistics(32,use,den)
    stats['covered_deg2']=float(frac.sum())
    stats['registered_without_joint_opp_cells']=int((use & g.opportunity_multi.eq(0).values).sum())
    manifest['sky32']['area']=stats
    fig=plt.figure(figsize=(7.2,8.05))
    map_panel(fig,[.078,.568,.844,.386],32,values,None,
              'viridis_r',Normalize(0.,100.),np.arange(0,101,20),
              r'Registered area with joint multi-epoch opportunity and sources in A (%)','(a)')
    fallback=c.n_A-c.full_A
    y=percentage(fallback.values,c.n_A.values)
    sparse=~np.isfinite(y)&(g.registered.values>0)
    manifest['sky32']['fallback']=statistics(32,np.isfinite(y),c.n_A)
    manifest['sky32']['fallback']['sparse_or_unavailable_cells']=int(sparse.sum())
    warm=LinearSegmentedColormap.from_list('support',['#86b6d5','#efbf72','#c4452e','#6e1938','#230f36'])
    map_panel(fig,[.078,.078,.844,.386],32,y,sparse,warm,norm,TICKS,
              r'Sources in A missing local support on one or more visits (%)','(b)')
    write(fig,out,'01_footprint')
    g,c=tables[64]
    fig=plt.figure(figsize=(7.2,6.4))
    x=percentage(c.two_stars.values,c.n_stars.values)
    sparse=~np.isfinite(x)&(g.registered.values>0)
    manifest['sky64']['stars_retained']=statistics(64,np.isfinite(x),c.n_stars)
    manifest['sky64']['stars_retained']['sparse_or_unavailable_cells']=int(sparse.sum())
    map_panel(fig,[.078,.484,.844,.477],64,x,sparse,'viridis_r',Normalize(0.,100.),
              np.arange(0,101,20),r'Stellar candidates retained with full support, $\geq 2$ scans, $\geq 10$ yr and $\geq 2$ nights (%)','(a)')
    # All cells plotted individually. Horizontal guides use exact source
    # latitudes from signed parent coordinates, independent of the map centres.
    ax=fig.add_axes([.118,.094,.778,.265])
    ra,dec=hp.pix2ang(64,np.arange(len(c)),lonlat=True)
    a,d=map(np.deg2rad,(ra,dec))
    b=np.abs(np.degrees(np.arcsin(np.clip(np.cos(d)*(POLE[0]*np.cos(a)+POLE[1]*np.sin(a))+POLE[2]*np.sin(d),-1,1))))
    frac=percentage((c.n_A-c.full_A).values,c.n_A.values)
    ok=np.isfinite(frac)
    ax.scatter(b[ok],frac[ok],s=1.25,c='#32577c',edgecolors='none',alpha=.6,rasterized=True)
    ax.set_yscale('symlog',linthresh=.25,base=10)
    ax.set(xlim=(0,90),ylim=(-.04,145),xlabel=r'Absolute Galactic latitude $|b|$ (deg)',
           ylabel='Missing support (%)')
    ax.yaxis.set_major_locator(FixedLocator(TICKS))
    ax.yaxis.set_major_formatter(FixedFormatter([f'{z:g}' for z in TICKS]))
    ax.set_xticks(np.arange(0,91,10))
    ax.tick_params(which='both',top=True,right=True)
    ax.axvline(30,ls='--',lw=.8,color='.4')
    ax.text(-.092,.98,'(b)',transform=ax.transAxes,ha='right',va='top',fontsize=10)
    manifest['sky64']['fallback']=statistics(64,ok,c.n_A)
    for lo,hi,key in [(0,30,'<30'),(30,90,'>=30')]:
        row=lat.loc[key]
        value=100.*(row.partial+row.no_local)/row.total
        ax.hlines(value,lo,hi,colors='#ba411a',linewidth=1.45,zorder=4)
        manifest['sky64']['fallback'][key]=dict(sources=int(row.total),exact_percent=float(value))
    write(fig,out,'01b_latitude')
    fig=plt.figure(figsize=(7.2,8.05))
    classes=ListedColormap(['#9f272d','#eea54e','#59abc3','#1b3573'])
    for j,(ns,field,label) in enumerate(((32,'fresh_point','First-use point-like QSOs'),
                                         (64,'strict_held','Held-out galaxies (strict)'))):
        g,c=tables[ns]
        use=(c.n_A>=LOWER).values
        v=c[field].values
        # Counts of 1 to 9 are publicly censored for an otherwise disclosed
        # parent cell. They stay inside the 1 to 29 support class.
        code=np.select([v==0,v>=100,v>=30],[0.,3.,2.],default=1.)
        code[~use]=np.nan
        manifest['sky'+str(ns)][field]=statistics(ns,use,c.n_A)
        map_panel(fig,[.078,.568-.49*j,.844,.386],ns,code,~use&(g.registered.values>0),
                  classes,Normalize(-.5,3.5),np.arange(4),
                  label+' per occupied cell (NSIDE '+str(ns)+')','('+'ab'[j]+')',
                  tick_labels=['0','1–29','30–99',r'$\geq100$'])
    write(fig,out,'01c_external')
    manifest['caption']=('01a uses area with an A source in historical multi-epoch joint opportunity '
        'divided by registered area, 0.05 degree centres with exact spherical raster weights. '
        '01b uses 100*(A-full)/A. 01b_latitude(a) uses the surviving fraction of strict stellar '
        'candidates jointly meeting all four conditions. Empty circles are registered cells without '
        'a valid displayed value, including censored counts. In (b) each blue dot is one RING64 '
        'cell with the same fallback definition as 01b. Orange segments use the exact parent '
        'latitude of all A objects rather than assigning them to pixel centres. '
        '01c counts fresh point-like QSO at RING32 and strict unseen galaxies at RING64 '
        'within parent cells having N_A >= 30. A censored nonzero count is included in 1–29.')
    (out/'01_footprint.json').write_text(json.dumps(manifest,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--summary',type=Path,default=Path('results/summary/v228'))
    p.add_argument('--out',type=Path,default=Path('figures/v228'))
    args=p.parse_args()
    with plt.rc_context(STYLE):
        draw(args.summary,args.out)

