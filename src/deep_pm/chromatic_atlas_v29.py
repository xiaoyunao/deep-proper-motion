"""Render the signed public science bins only. Never read private catalogues here."""
from pathlib import Path
import sys
import re
import numpy as np
from .io import digest,read_summary,save_json
from .motion_figures_v28 import coverage_time
from . import paper_production_v27 as paper
from .paper_figures_v25 import plt,STYLE,save


def held(data,out):
    bins=[('speed_bin','Reference speed (mas/yr)',[50,100,300,1000,2000]),
          ('mag_bin','Gaia DR3 G (mag)',[0,16,18,20]),
          ('span_bin','Ground time span (yr)',[0,5,10,15,20,None]),
          ('density_bin','Finite ground fits / deg²',[0,30000,60000,100000,None])]
    fig,axes=plt.subplots(2,2,figsize=(7.6,5.7),layout='constrained',sharey=True)
    for ax,(dim,title,edges) in zip(axes.flat,bins):
        for stage,key,label,col,lin,off in [
              ('v28','opportunity','v2.8, searchable','#99412c','--',-.065),
              ('adopted','opportunity','Adopted, searchable','#254e87','-',0.),
              ('adopted','native','Adopted, native support','#158160',':',.065)]:
            points=[]
            for row in data['rows']:
                if row['stage']!=stage or row['condition']!=key or row['dimension']!=dim:
                    continue
                lo=float(re.split(r'[, ]+',str(row['bin'])[1:-1])[0])
                pos=edges.index(max(lo,0))
                rec=row['recovery']
                points.append((pos+off,rec['rate'],*rec['wilson95']))
            if not points:
                raise ValueError((stage,key,dim))
            x,y,l,u=np.array(sorted(points)).T
            ax.errorbar(x,y,yerr=np.maximum(0,np.vstack([y-l,u-y])),fmt='o',ls=lin,color=col,
                        ms=3.3,capsize=2,lw=1,label=label)
        def val(x):
            return f'{x//1000}k' if x>=10000 else str(x)
        labels=[('≥'+val(a) if z is None else val(a)+'–'+val(z)) for a,z in zip(edges,edges[1:])]
        if dim=='mag_bin':
            labels[0]='<16'
        ax.set_xticks(range(len(labels)),labels,rotation=17,ha='right')
        ax.set_xlabel(title)
        ax.set_ylim(-.03,1.04)
        ax.tick_params(top=True,right=True)
    axes[0,0].legend(frameon=False,fontsize=7,loc='lower left')
    for ax in axes[:,0]:
        ax.set_ylabel('Held-source recovery')
    save(fig,out,'held_ground_motion_recovery')


def run(repo):
    src=repo/'results/summary'
    out=repo/'figures/v29_production'
    out.mkdir(parents=True,exist_ok=True)
    inputs={}
    def get(name):
        path=src/(name+'.json')
        inputs[name]=digest(path)
        return read_summary(path)
    new=get('v29_readback')
    release=get('v29_release')
    assert inputs['v29_readback']==release['science_digests']['v2.8/adoption/science/readback.json']
    meta=get('v29_panels')
    assert inputs['v29_release'] and meta['decision']==release['decision']
    plt.rcParams.update(STYLE)
    q=new['qso']
    stems=coverage_time(new['time_map'],get('v27_production_area_complete_summary'),out,joint_cells=True)
    stems+=paper.maps(new['held_galaxy'],out,'held_galaxy_zero_scatter',xiao_style=True)
    for key,label in [('[21.0, 22.0)','21_22'),('[22.0, 22.5)','22_22p5'),
                      ('[22.5, 23.0)','22p5_23'),('[23.0, 23.5)','23_23p5')]:
        stems+=paper.maps([r for r in q['spatial'] if r['mag']==key],out,'qso_zero_scatter_'+label,xiao_style=True)
    stems+=paper.density_panels(q,out,'qso_magnitude_pm')
    stems+=paper.paired_improvement(q['strict_three'],out)
    for title,m in new['stellar_density'].items():
        stems+=paper.density_panels(m,out,title.lower().replace('+','_plus')+'_pm',title)
    stems+=paper.stellar_recovery(new,out)
    stems+=paper.variance_panels(new['variance'],out,include_sdss=True)
    data=get('v29_native')
    prev=get('v28_held_motion')
    for r in prev['results']:
        if r['stage']=='adopted':
            data['rows'].append(dict(r,stage='v28',condition='opportunity',
                                     dimension='mag_bin' if r['dimension']=='G_bin' else r['dimension']))
    held(data,out)
    assert inputs['v29_native']==release['native_opportunities']
    get('v29_archive_and_seasons')
    stems+=['ground_motion_trajectories','held_ground_motion_recovery']
    files={p.name:digest(p) for k in stems for p in (out/(k+'.png'),out/(k+'.pdf'))}
    cond=get('v29_conditions')
    assert cond['decision']==release['decision']
    for name,h in {**meta['files'],**cond['files']}.items():
        if digest(out/name)!=h:
            raise ValueError('Changed diagnostic panel')
        files[name]=h
    save_json(out/'figure_sources.json',dict(inputs=inputs,files=files,pilot=meta['figures'],
       scope='Production source maps: RING NSIDE 16 n≥30 and ≥5 groups, median ±5 and NMAD 0–12 mas/yr. '
       'Support area in 1° cells 0–100%, median baseline of all finite fits with a span, 0–22 yr for n≥30 in cells with positive joint opportunity. '
       'RING NSIDE 32 n≥30 strict common QSO improvement 100(1−P68/P68ref), Xiao ±50%, NSC ±80%. '
       'QSO density 20–23.5, ±40 mas/yr. External stellar bins and trend support in readback. '
       'Variance: four modes in half-mag bins, n≥30, ratios have separate medians. Recovery uses held DR3 opportunities, native flags before competition, Wilson 95% intervals.'))


if __name__=='__main__':
    run(Path(sys.argv[1]))
