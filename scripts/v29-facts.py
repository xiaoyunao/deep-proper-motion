"""Assemble already-public facts, verify signatures and report version differences."""
from pathlib import Path
import sys
from deep_pm.io import digest,read_summary,save_json


def main(repo):
    root=repo/'results/summary'
    hashes={}
    def read(key):
        src=root/(key+'.json')
        hashes[key]=digest(src)
        return read_summary(src)
    prior=read('v28_release')
    now=read('v29_release')
    old=read('v28_master_readback')
    new=read('v29_readback')
    a=read('v29_assessment')
    before=read('v28_motion_acceptance')
    choice=read('v29_decision')
    paired=read('v29_paired')
    endpoint=read('v29_pm_endpoint')
    selection=read('v29_selection')
    fits={k:read('v29_fit_'+k+'_all') for k in ('dcr','joint','static','space')}
    p=read('v29_power')
    support=read('v29_opportunities')
    transfer=read('v29_transfer')
    conditional=read('v29_conditions')
    ext=read('v29_external')
    cred=read('v29_native')
    held=read('v29_held_motion')
    earlier=read('v28_held_motion')
    stationary=read('v29_stationary_motion')
    draws=read('v29_inventory')
    area=read('v27_production_area_complete_summary')
    storage=read('v29_storage')
    cost=read('v29_resource_final')
    assert cost['regular_remaining']>=0 and cost['conditional_used']==0
    assert now['predecessor']==hashes['v28_release']==draws['release']
    assert now['decision']==hashes['v29_decision']==transfer['locked']==conditional['decision']==p['calibration']
    assert now['decision_record']==choice['paired_sha']==hashes['v29_pm_endpoint']
    assert now['storage']==hashes['v29_storage']
    assert now['native_opportunities']==hashes['v29_native'] and now['external_errors']==hashes['v29_external']
    assert selection['coefficients']==hashes['v29_fit_'+selection['choice']+'_all']
    assert paired['selection']==hashes['v29_selection']==endpoint['selection']
    assert not endpoint['passed'] and choice['adopted']=='C0' and choice['choice']==selection['choice']
    assert prior['parent_manifest']==now['parent_manifest'] and prior['master_rows']==902927408
    assert a['original']==hashes['v28_motion_acceptance'] and before['adopted']+a['new']==a['adopted']
    for key in ('archive_and_seasons','faint_motion','control_rates'):
        read('v29_'+key)
    for k,h in now['science_digests'].items():
        if k.startswith('v2.8/adoption/'):
            assert hashes['v29_'+Path(k).stem]==h
    def counts(f):
        rows=f['counts']
        result={'total':sum(r['n'] for r in rows)}
        assert result['total']==f['master_rows']
        for name in ['finite','unknown_r','unknown_r_finite']:
            result[name]=sum(r['n'] for r in rows if ('finite' not in name or r['status']=='finite')
                           and ('unknown_r' not in name or r['unknown_r']))
        result['known_r']=result['total']-result['unknown_r']
        result['known_r_finite']=result['finite']-result['unknown_r_finite']
        result['without_pm']=result['total']-result['finite']
        return result
    c0,c1=counts(old),counts(new)
    delta={k:v-c0[k] for k,v in c1.items()}
    assert c0['finite']==518650953 and c1['total']==now['master_rows']
    assert delta['total']==a['new']-(a['replaced']-before['replaced'])
    hpm=[]
    for row in [r for r in earlier['results'] if r['stage']=='adopted' and r['dimension']=='speed_bin']:
        def current(cond):
            return next(t['recovery'] for t in cred['rows'] if t['stage']=='adopted' and
                   t['dimension']=='speed_bin' and t['condition']==cond and t['bin']==row['bin'])
        x=current('opportunity')
        assert x['n']==row['eligible']
        hpm.append(dict(speed=row['bin'],v28=row['recovery'],v29=x,native=current('native')))
    comp=[]
    for r in new['qso']['strict_three']['magnitude']:
        prev=next(k for k in old['qso']['strict_three']['magnitude'] if k['magnitude']==r['magnitude'])
        item=dict(current=r,prior=prev)
        if r['n']:
            item['improvement_percent']={k:100*(1-r['adopted']['radial_p68']/r[k]['radial_p68']) for k in ('xiao','nsc')}
        comp.append(item)
    fig=repo/'figures/v29_production/figure_sources.json'
    for name,h in read_summary(fig)['files'].items():
        assert digest(fig.parent/name)==h
    archive=read('v29_archive_and_seasons')
    for name,h in archive['figures'].items():
        assert digest(fig.parent/name)==h
    assert hashes['v29_conditions']==read_summary(fig)['inputs']['v29_conditions']
    modes=[]
    for row in new['qso']['strata']:
        t=row['strict_three']
        if not all(v.get('radial_p68') for v in t.values()):
            continue
        modes.append(dict(mode=row['mode'],magnitude=row['magnitude'],strict_three=t,
            relative_to_xiao_pct=100*(1-t['adopted']['radial_p68']/t['xiao']['radial_p68'])))
    facts=dict(baseline='f4aaecac9132249feac98791d3d1bb8593521cc4',
       calibration=choice['adopted'],candidate=choice['choice'],gates=choice['checks'],
       reference=draws['reference'],updated_reference_components=0,prior_master=c0,adopted_master=c1,delta=delta,
       revised_unique=a['new'],new_aliases=a['replaced']-before['replaced'],routes=a['routes'],
       area_sqdeg=area['areas_sqdeg'],scope='Geometric opportunity, unchanged by source reassignment. '
          'Strict QSO comparison within each catalogue version; not a fixed cross-version intersection.',
       pm_trial=endpoint,median_convention=transfer['median_sensitivity'],sky_rms=conditional['rms_vs_complement'],
       supported_holdouts=support,held_motion=hpm,comparison=comp,by_mode=modes,counts=new['counts'],temporal=stationary['temporal'],
       external=[r for r in ext['rows'] if r['key']=='all'],storage=storage,
       accounting={k:v for k,v in cost.items() if k!='allocations'},sha256=hashes,figure_manifest=digest(fig))
    save_json(root/'v29_science_changes.json',facts)
    print('Version delta',delta,'Final',c1)


if __name__=='__main__':
    main(Path(sys.argv[1]))
