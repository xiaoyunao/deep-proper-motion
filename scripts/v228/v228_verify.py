"""Independent public readback; run with python3 -B scripts/v228/v228_verify.py."""
import json,csv,hashlib,math,sys
from pathlib import Path
from v228_synthesis import build
from v228_labelcheck import audit
def verify(root,manifest=True):
    assert __debug__
    base=root/'results/summary/v228'
    read=lambda k:json.loads((base/(k+'.json')).read_bytes())
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    if manifest:
        files=read('manifest')['files']
        for path,s in files.items():
            p=(root/path).resolve()
            assert root.resolve() in p.parents and digest(p)==s,path
        print('verified manifest',len(files))
    p=root/'scripts/v228'
    for path,pair in json.loads((p/'sources.json').read_text()).items():
        assert digest(p/path)==pair['public'],path
    census=read('census/checks');cold=read('cold')
    assert cold['cold'] and cold['entry']==census['release']=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
    assert cold['bundle']==read('bundle')['sha'] and cold['cov_max']<1.e-10
    assert cold['members']==1518 and cold['files']==5180 and len(cold['witnesses'])==13
    assert census['cross_partition_unique'] and census['passed'] and not census['additional_discrepancies']
    rows=list(csv.DictReader((base/'census/latitude.csv').open()))
    for axis in ['T','J']:
        for layer,n in zip(['A','B','C','stars','stars_B','stars_C'],[262680024,73920227,23542832,88435513,72764551,None]):
            r={x['abs_b_deg']:x for x in rows if x['layer']==layer and x['position']==axis}
            if n is not None:assert int(r['all']['total'])==n
            for k in ['processed','partial','no_local','total']:
                assert int(r['all'][k])==int(r['<30'][k])+int(r['>=30'][k])
    for name,h in census['aux_sha256'].items():
        if name=='raster':continue
        f=name+'.csv.gz' if name!='held' else 'held.json'
        assert digest(base/'census'/f)==h,f
    area=read('area/area')
    for ns in ('32','64'):assert digest(base/'area'/('area'+ns+'.csv.gz'))==area['sha'][ns]
    assert abs(area['total']['A_multi_opp']-12729.660)<.001
    q=read('paired_main');c=read('paired_audit')
    assert q['qso_sha256']==census['qso_sha256'] and c['pairs']==digest(base/'paired_main.json')
    assert c['core']['distinct']==c['core']['n']==c['core']['frozen']==sum(census['roles'].values())==2325668
    assert c['raw']['flow']['n']==3063257 and c['raw']['position_replay']['wrong_nearest']==0
    assert q['matched']==1611231 and q['draws']==2000 and q['recovered_v223_check']
    for key,val in c['core']['validated'].items():
        assert val['max_abs_difference']<1.e-10 and val['n']==q['rows'][key]['paired']['n']
    for key in ('all','21_23','21','22','23'):
        r=q['rows'][key]; s=r['paired']; t=s['T']; x=s['X']
        assert s['n']+r['without_X']['n']==r['all_spec']['n']
        assert r['paired_ci']['valid']==2000
        assert s['n']==sum(r['paired_subsets'][k]['n'] for k in ('single','multi'))
        assert x['n20']-t['n20']==s['T_vs_X']['escaped20']-s['T_vs_X']['entered20']
        gain=100*(1-t['p68']/x['p68'])
        assert abs(gain-s['T_vs_X']['p68_gain_pct'])<1e-8 and r['decision']['strong']
        print(key,s['n'],round(x['p68'],4),round(t['p68'],4),round(gain,3))
    assert sum(q['rows'][k]['paired']['n'] for k in ('21','22'))==q['rows']['21_23']['paired']['n']==1346759
    assert read('raw')['bits']==[0]*7 and read('raw_identity')['max_arcsec']<1e-8
    assert read('census/reverse')['all']['extra']==read('equal')['reverse_extra']['n']==25922
    assert audit(base)['candidate_Gaia_by_complement']==336422
    rep=read('replay2/replay')
    assert rep['status']=='passed' and rep['sources']==857 and rep['independent_abs_max']['cov4']<1.e-8
    g=read('v228_groups'); n=read('ngc5466_direct')
    assert len(g['clusters'])==15 and g['equal']['n']==7 and g['equal']['better_T']==6
    assert sum(n['found'].values())==n['matched']==1606
    assert g['readback']['covariance_max_error']<1e-10
    for pop,count in [('HLC',2024),('GPS1+',2472)]:
        a=g['stars']['by_ref'][pop]['all'];assert a['X']==count
        print(pop,count,round(100*(1-a['scores']['T']['p68']/a['scores']['X']['p68']),3))
    assert (root/'reports/v228_science_tables.md').read_text()==build(root)
    for f in (root/'figures/v228').glob('*.pdf'):
        assert f.read_bytes()[:4]==b'%PDF' and f.with_suffix('.png').read_bytes()[:4]==b'\x89PNG'
    if manifest or (base/'cleanup_summary.json').exists():
        a=read('cleanup_summary')
        assert a['files']==sum(x[0] for x in a['groups'].values())==4672 and a['archive']==a['cold']==digest(base/'cold.json')
        assert a['seals'][2]=='37c1f3b21be54e93acfe541d20091354ba03c5bc2c9804e431e8343abf3c3078'
        assert read('evidence')['files']>100
        m=read('disk/mac'); assert m['first']['verified']+m['second']['totals']['stale'][0]==155
        h=read('ledger')
        cost=sum(sec*units/921600 for phase,state,sec,units,cost in h['jobs'])
        assert all(state in ('FAILED','COMPLETED') for phase,state,*_ in h['jobs'])
        assert abs(cost-h['spent'])<1.e-10 and cost<=h['cap'] and h['remaining']>=2
        print('parent CPU billed',cost,'regular',h['remaining'])
    print('public scientific checks passed')
if __name__=='__main__':verify(Path.cwd())
