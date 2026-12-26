"""Reproduce the J release audit and Figure 00 from published aggregates only.

Run from the repository root with PYTHONPATH=src. No catalogue access.
"""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from deep_pm.release_p0_v219 import RELEASE

ROOT = Path('results/summary')
FIG = Path('figures/v219')
MULTI = 'joint_multi_epoch'


def raw(key):
    p = ROOT/(key+'.json')
    return p.read_bytes() if p.exists() else gzip.decompress(p.with_suffix('.json.gz').read_bytes())


def load(key, signature=None):
    blob = raw(key)
    if signature and sha256(blob).hexdigest() != signature:
        raise ValueError('signature mismatch '+key)
    return json.loads(blob)


def sum_rows(rows, name='n', **criteria):
    return int(sum((a[name] or 0) for a in rows if all(a[k] == v for k, v in criteria.items())))


def counts(rows):
    keys = 'n points direct_k direct_l direct_m eligible_band incomplete_k training held core_visits k_visits l_visits m_visits'.split()
    s = {k: sum_rows(rows, k) for k in keys}
    s['unknown_r'] = sum_rows(rows, mag=-1)
    return s


def sky(t):
    # v2.12 published map, including the cap on each directional SE proxy.
    assert t['fields'] == ['pm_e', 'pm_n'] and t['nside'] == 64
    a = np.array(t['rows'])
    q = a[(a[:, 1] >= 30) & (a[:, 2] >= 5) & (a[:, 7:9].max(1) <= 2)]
    return dict(cells=len(q), n=int(q[:, 1].sum()), median=np.median(q[:, 3:5], 0).tolist(),
                p90_abs=np.percentile(abs(q[:, 3:5]), 90, axis=0).tolist(),
                nmad=np.median(q[:, 5:7], 0).tolist())


def sampled(rel):
    """Check accepted ordinary buckets and the separate motion stratum."""
    import deep_pm.release_p0_v219 as worker
    p=load('v219_p0')
    assert p['release']==RELEASE and p['inputs']==rel['inputs']
    assert p['code']==sha256(Path(worker.__file__).read_bytes()).hexdigest()
    assert len(p['ordinary'])==6 and p['errors']=={}
    flow=['main_joint','known_r','types6_class08','no_competition',
          'not_training','ten_years','error10_both']
    def collapse(rows):
        for h in rows:
            assert h['rows']==sum(h['status'].values())==sum(h['mode'].values())
            assert h['finite']==h['pm_cross_nonzero']==h['status']['finite']
            assert h['seen_before']==h['fit_seen_before']==h['both_roles']==0
        out={k:sum(h[k] for h in rows) for k,v in rows[0].items() if isinstance(v,int)}
        total=[sum(h['flow'][k] for h in rows) for k in flow]
        prev=[out['finite']]+total[:-1]
        assert all(a>=b for a,b in zip(prev,total))
        out['steps']=[dict(step=k,n=b,loss=a-b) for k,a,b in zip(flow,prev,total)]
        return out
    for field in ['ngc5272','ngc5904']:
        for v in p['opportunities'][field]['counts']:
            x, y=(v[k]['test'] for k in ('on','off'))
            assert x-y==v['excess'] and v['counts_pass']==bool(x-y>=30 and x-y>4*np.sqrt(x+y))
            assert all(v[k]['test']==sum(cell[k] for cell in v['cells']) for k in ('on','off'))
    return dict(ordinary=collapse(p['ordinary']),motion=collapse([p['motion']]),
                probe_sha=sha256(raw('v219_p0')).hexdigest())


def audit():
    rel = load('v212_release', RELEASE)
    assert rel['bad'] == 0 and rel['adopted'] == 'J'
    for file, sig in rel['inputs'].items():
        if 'private' not in file:
            load('v212_'+Path(file).stem, sig)
    old = load('v211_release', rel['parent'])
    scope = load('v210_scope', old['scope'])
    early = load('v29_release', scope['ticket']['release'])
    native = load('v29_native')
    held = load('v29_held_motion', native['held'])
    assert native['held'] == early['science_digests']['v2.8/adoption/science/held_motion.json']
    opp = load('v29_opportunities', native['opportunity'])
    motion = load('v29_assessment', early['assessment'])
    state, act, q = [load('v212_'+i) for i in ['summary', 'applied', 'pairs']]
    assert act['states'] == rel['inputs']['production/private_state_manifest.json']
    assert state['amendments'] == motion['adopted'] == rel['motion'] == 258785
    assert state['rows'] == early['master_rows'] == rel['rows'] == sum_rows(scope['rows']) == 902921192
    rows = act['rows']
    modes = state['by_mode']
    assert sum_rows(rows) == rel['finite'] == state['finite'] == 518647598
    for m, n in modes.items():
        assert sum_rows(rows, mode=m) == sum_rows(scope['rows'], mode=m) == n
    main = [a for a in rows if a['zone']==3]
    total, joint = counts(rows), counts([a for a in main if a['mode'].startswith('joint')])
    assert sum_rows(main) == state['coverage']['3'] == 445209089
    assert joint['n'] == state['main_joint'] == 270734256
    assert sum_rows(main, mode=MULTI) == 262680024 and sum_rows(main, mode='joint_two_epoch') == 8054232
    assert round(state['area']['40']['inside'],2)==13187.25
    status = {k:sum_rows(scope['rows'],status=k) for k in sorted({r['status'] for r in scope['rows']})}
    assert status['finite']==total['n']
    def previous(m):
        return sum_rows(scope['rows'], mode=m, zone=3)
    bins = {(r['mode'],r['mag']):r['n'] for r in q['by_mode']}
    paired=[]
    for r in q['rows']:
        j, c, e = (r[k] for k in ['ours','before','external'])
        assert j['n'] == c['n'] == e['n'] and j['n'] > 0
        if j['n'] < 5:
            paired.append(dict(**r, suppressed='fewer than five'))
            continue
        for a in (j,c,e):
            t=a['tail']
            np.testing.assert_allclose(t['rate'], t['k']/t['n'])
        # Fraction with comparison available, conditional on a signed J QSO.
        # Xiao is stricter in geometry; an object in zone 1 is excluded there.
        base = bins.get((r['mode'],r['mag']))
        if base is not None:
            assert j['n'] <= base
        gain=lambda ref:100*(1-j['radial_p68']/ref['radial_p68'])
        paired.append(dict(**r, registered_J=base, fraction_of_registered_J=j['n']/base if base else None,
                           gain_external_pct=gain(e),gain_C0_pct=gain(c)))
    primary=[r for r in paired if r['mode']==MULTI and r['comparison']=='xiao' and r['mag']>=21]
    assert [r['ours']['n'] for r in primary] == [840852,505907,44213]
    for k, expected in [('before',[7.075,10.719,14.324]),('ours',[6.939,10.641,14.312])]:
        assert [round(r[k]['radial_p68'],3) for r in primary]==expected
    assert [round(r['gain_external_pct'],2) for r in primary]==[10.09,14.78,10.26]
    assert [round(r['ours']['median'][1],3) for r in primary]==[-.094,.133,.344]
    assert [round(r['ours']['tail']['rate']*100,2) for r in primary]==[1.81,7.61,16.01]
    locked={mag:dict(n=z['trial']['n'], coverage=z['trial']['coverage'])
            for mag,z in q['confirmation']['frozen']['by_mag'].items()}
    assert [locked[k]['n'] for k in ('21','22','23')] == [45860,27369,1559]
    assert [[round(100*p,2) for p in locked[k]['coverage']] for k in ('21','22','23')] == [
            [76.63,76.70],[74.28,74.65],[71.46,71.39]]
    registered=q['confirmation']['registered_field']
    a,b=registered['field']
    assert (registered['field_n'],round(a,3),round(b,3),round(100*(1-b/a),1))==(52406,1.329,1.018,23.4)
    sky_pairs={k:sky(load('v212_'+key)[label][0])
               for k,key,label in [('galaxy','gmaps','cells'), ('qso','maps','joint')]}
    assert [sky_pairs[k]['n'] for k in ['galaxy','qso']]==[13301081,2303926]
    speed = [r for r in native['rows'] if r['dimension']=='speed_bin']
    assert sum(r['n'] for r in speed if r['condition']=='native' and r['stage']=='adopted') == opp['native_fit']
    assert held['supported']==opp['searchable']
    motion_audit = dict(opportunities=opp, recovery=speed, control_300_1000=motion['routes'],
                        calibration='v2.9 association and vector checks, before J refit')
    return dict(release=RELEASE, probes=sampled(rel), parent=state['rows'], status=status, finite=total, main=counts(main), main_joint=joint,
        previous_main={m:previous(m) for m in modes}, main_modes={m:sum_rows(main,mode=m) for m in modes},
        parent_unknown_r=sum_rows(scope['rows'],mag='unknown'), subday=sum_rows(scope['rows'],'subday',status='finite'),
        outside_registered=sum_rows(rows,zone=0)+sum_rows(rows,zone=2), zone_changes=act['crossings'],
        area=state['area'], qso_valid=q['n'], qso_joint=q['joint'], paired=paired, sky=sky_pairs,
        confirmation=dict(locked_spectroscopic_r=locked,n=registered['field_n'], field=[a,b], decline_pct=100*(1-b/a)),
        motion=motion_audit,
        source_signatures={k:sha256(raw(k)).hexdigest() for k in [
            'v210_scope','v29_native','v29_assessment','v29_opportunities','v29_held_motion',
            'v212_summary','v212_applied','v212_pairs','v212_variance','v212_support','v212_maps','v212_gmaps']})


def plot(audit):
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator
    mpl.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':10,
        'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':8.5,
        'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
        'axes.linewidth':.8,'pdf.fonttype':42,'lines.linewidth':1.15})
    fig = plt.figure(figsize=(7.2,6.25))
    outer = fig.add_gridspec(2,1,left=.105,right=.965,top=.925,bottom=.082,
                             hspace=.31,height_ratios=[1.06,1.55])
    density=load('v212_support')['qso']
    gs=outer[0].subgridspec(1,2,wspace=.09)
    vmax=max(np.max(g['density']) for g in density)
    support=[]
    for i,(g,label) in enumerate(zip(density,[r'$\mu_{\alpha *}$',r'$\mu_\delta$'])):
        ax=fig.add_subplot(gs[0,i])
        x,y,s,n=np.asarray(g['trend']).T
        assert sum(n)==g['n']==2022265
        img=ax.pcolormesh(g['x_edges'],g['y_edges'],np.asarray(g['density']).T, rasterized=True,
                          cmap='Spectral_r',norm=mpl.colors.LogNorm(1,vmax))
        ax.errorbar(x,y,yerr=s,color='#242020',fmt='none',elinewidth=.7,capsize=0,zorder=2)
        ax.plot(x,y,'^',mec='white',mew=.28,ms=3.6,color='#c62219')
        ax.set(xlim=(20,23.5),ylim=(-40,40),xlabel='Observed $r$ (mag)')
        ax.set_xticks([20,21,22,23]);ax.xaxis.set_minor_locator(MultipleLocator(.25))
        ax.yaxis.set_minor_locator(MultipleLocator(5))
        ax.set_ylabel(r'$\mu$ (mas yr$^{-1}$)')
        if i:ax.yaxis.set_label_position('right');ax.set_ylabel('');ax.tick_params(labelleft=False)
        ax.text(.04,.90,'('+('a' if i==0 else 'b')+')  J   '+label,transform=ax.transAxes,
                bbox={'fc':'white','ec':'none','pad':1.,'alpha':.93},fontsize=9)
        support.append({'all':g['n'],'displayed':int(np.sum(g['density']))})
    cb=fig.colorbar(img,cax=fig.add_axes([.637,.944,.30,.013]),orientation='horizontal')
    cb.ax.xaxis.set_ticks_position('top')
    fig.text(.613,.948,'QSOs per bin',ha='right',va='center',fontsize=9)
    fig.text(.105,.95,'Joint multi-epoch   /   spectroscopic quasars',va='center')
    gs=outer[1].subgridspec(2,3,wspace=.39,hspace=.13)
    cells=[]
    for j,(ref,mode,title) in enumerate([('xiao',MULTI,'Xiao    multi-epoch'),('xiao','joint_two_epoch','Xiao    two epochs'),
                                           ('nsc',MULTI,'NSC    multi-epoch')]):
        p=[row for row in audit['paired'] if row['comparison']==ref and row['mode']==mode]
        assert [a['mag'] for a in p]==[20,21,22,23]
        x=np.array([20.5,21.5,22.5,23.25])
        cells.append(dict(comparison=ref,mode=mode,n=[r['ours']['n'] for r in p]))
        for i in range(2):
            ax=fig.add_subplot(gs[i,j])
            ax.set_xlim(20.27,23.48)
            for k,lab,c,marker,line in [('external', 'External','#b83e22','s','-'),
                                           ('before','C0','#292929','o',':'),('ours','J','#1856a3','^','-')]:
                y=[100*r[k]['tail']['rate'] if i else r[k]['radial_p68'] for r in p]
                ax.plot(x,y,marker=marker,color=c,ls=line,ms=4.4 if k!='before' else 6,
                        mfc=c if k!='before' else 'none',mew=.85,label=lab)
            ax.set_xticks([20.5,21.5,22.5,23.25],['20.5','21.5','22.5','23.25'])
            if not i:
                ax.tick_params(labelbottom=False)
                ax.set_title(title,pad=4,fontsize=10)
                ax.set_ylim(*[(4,17.5),(7,22),(0,92)][j])
                if j==0: ax.legend(frameon=False,ncol=1,handlelength=1.4,loc='upper left',borderpad=.05,labelspacing=.2)
            else:
                ax.set_ylim(0,[23,35,82][j])
                if j==1:ax.set_xlabel('Observed $r$ bin centre (mag)')
            if j==0:ax.set_ylabel(r'$P_{68}$ (mas yr$^{-1}$)' if not i else r'$|\mu|>20$ mas yr$^{-1}$ (%)')
            ax.minorticks_on()
    FIG.mkdir(exist_ok=True)
    for ext in ('pdf','png'):
        fig.savefig(FIG/('00_J_pairs.'+ext),dpi=350,metadata={'CreationDate':None} if ext=='pdf' else None)
    plt.close(fig)
    return dict(density=support, paired=cells, source='v212_support.qso + v212_pairs.rows',
                density_log_range=[1,int(vmax)], bins='0.05 mag x 1 mas/yr, median +/- NMAD every 0.10 mag',
                independent_groups='not available per paired bin; no independent-object precision intervals shown',
                C0='Same J-selected identities', tail='100 P(radial PM > 20 mas/yr)',
                pdf_sha=sha256((FIG/'00_J_pairs.pdf').read_bytes()).hexdigest())


if __name__ == '__main__':
    data=audit()
    data['figure']=plot(data)
    (ROOT/'v219_p0_audit.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('Signed J passed', data['parent'], data['main_joint']['n'])
