"""Read-only supplement to the frozen experiment ledger. No remote data access.

The withdrawn counters are literal signed-receipt transcriptions. --check-local
also verifies these using exactly three historical aggregate copies. No scheduler
metadata, intermediate path, target coordinates or identifiers are emitted.
"""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import math

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'results/summary'
SPEED = [0, 25, 50, 100, 200, 500, 1000, 2000]
RETRACTED = {
    'fixed_recovery': [35, 36, 27, 36, 23, 1, 0, 0],
    'nsc_like_recovery': [36, 36, 36, 36, 36, 36, 33, 5],
    'selected_recovery': [36, 36, 27, 36, 25, 22, 21, 36],
    'secure_recovery': [36, 36, 22, 33, 24, 22, 21, 36],
}
LOCAL = {
    '02-c': ('invalid_cross_survey_smoke_injection_b1fe13d9364b',
             'd9898a510cc29f9027752c718a7c859fdf04d6a876b03bc7793994f5bfd90dc4'),
    '02-held': ('invalid_gate_smoke_prediction_d98e9538af79',
                '0702df606ea08419588151556c2480cc0d597f0a3a5870a62269c02f1f3a0519'),
    '02-b': ('pal5_precision_rerun_e2694a5f8fc9',
             '5268487ff8dc69da9a37657724d973ddff9348f47a7ed7036a17904e26f2f1d8'),
}
VERIFY = '76a3a8b9b07d79789e42a14e89be15bd1038280ad930bb9db35df4faa834023d'


def check(ok, context):
    if not ok:
        raise ValueError('Evidence mismatch: ' + context)


def counters(obj):
    rows = [obj['bins'][str(k)] for k in SPEED]
    check(all(q['attempted'] == q['required_time_coverage'] == 36 for q in rows), 'sampling')
    return {k: [q[k] for q in rows] for k in RETRACTED}


def gate(obj, n, hits, labeled):
    held = obj['held_year']
    check(held['holdout_detections'] == 2682, 'held season')
    for method, attempts in [('fixed', 122), ('motion', 125), ('nsc_like', 125)]:
        x = held['methods'][method]['all_selected']
        a = x['cross_survey/no_gaia/r_lt_20p5']
        b = x['cross_survey/with_gaia/r_lt_20p5']
        check((a['training_tracks'], a['attempted'], a['consistent_unconfirmed']) ==
              (5, n, hits), 'untagged')
        check(b['attempted'] == attempts and b.get('labelled_correct', 0) ==
              (attempts if labeled else 0), 'tagged')
        if n == 1047:
            check(a['outside_footprint'] == 548, 'footprint')


def historical(load, check_local):
    early = {}
    for exp, (name, digest) in LOCAL.items():
        if check_local:
            path = ROOT/'logs'/('v02_'+name+'_76a3a8b9b07d_summary.json')
            check(path.resolve() == path, 'log alias')
            data = path.read_bytes()
            check(sha256(data).hexdigest() == digest, exp)
            x = json.loads(data)
            check(x['receipt']['config_sha256'] == VERIFY and
                  x['receipt']['commit'].startswith(name[-12:]), 'configuration')
            early[exp] = x
    def v02(name):
        return load('v02_'+name+'_summary.json')
    valid = v02('smoke_injection_02fc6174eea7_76a3a8b9b07d')
    initial = v02('invalid_gate_smoke_prediction_b1fe13d9364b_76a3a8b9b07d')
    corrected = v02('smoke_prediction_c70f5bb4c7fd_76a3a8b9b07d')
    old_stress = v02('invalid_cross_survey_stress_north_b1fe13d9364b_76a3a8b9b07d')
    stress = v02('stress_north_stress_02fc6174eea7_76a3a8b9b07d')
    pal = v02('pal5_precision_c51a0967e92f_651f2f45b731')

    def duplicate(a, b):
        return (a['receipt']['aggregate_sha256'] == b['receipt']['aggregate_sha256'] and
                {k:v for k,v in a.items() if k != 'receipt'} ==
                {k:v for k,v in b.items() if k != 'receipt'})
    check(duplicate(old_stress, stress), 'extreme stress')
    check(all(t['receipt']['config_sha256'] == VERIFY for t in
              (valid, initial, corrected, old_stress, stress)), 'same early configuration')
    gate(initial, 1595, 6, False)
    gate(corrected, 1047, 402, True)
    if check_local:
        gate(early['02-held'], 1047, 6, False)
        check(duplicate(early['02-b'], pal), 'Pal 5 repeated aggregate')
        check(counters(early['02-c']) == RETRACTED, 'withdrawn injection counts')
    after = counters(valid)
    high = {k: [sum(t[k][4:]) for t in (RETRACTED, after)] for k in after}
    check(high['selected_recovery'] == [104, 96], '02-c')
    return dict(verified_originals=check_local,
        historical_digest={k: v[1] for k,v in LOCAL.items()},
        injection=dict(id='02-c/02-d', speed_mas_yr=SPEED, trials_per_bin=36,
                       withdrawn=RETRACTED, strict=after, withdrawn_then_strict_200_2000=high),
        positions=dict(id='02-held', withdrawn=[[6,1595],[6,1047]], corrected=[402,1047],
                       actual_sources=5, opportunity_loss=548, interval=None),
        repeats={'02-b':pal['receipt']['aggregate_sha256'],
                 '02-stress':stress['receipt']['aggregate_sha256']})


def acceptance(load):
    def v223(name):
        return load('v223_'+name+'.json')
    plan = v223('plan')
    check(plan['protocol'] == sha256((ROOT/'docs/protocol_v223.md').read_bytes()).hexdigest(),
          'locked protocol')
    check((plan['model'], plan['weight'], plan['cov']) == ('J','W','E0'), 'frozen configuration')
    ident = v223('identity')['counts']
    maps = v223('maps')
    flow = next(x for x in maps['flow'] if x['kind'] == 'multi')
    check(flow['n'] == ident['multi'] and flow['hq'] == ident['hq'], 'main sample')
    check(sum(x['n'] for x in maps['status']) == ident['rows'], 'all rows')
    legacy = v223('history_pack')['v212']['rows']
    qso = v223('quality_qso')['data']
    seen = {}
    for t in qso['comparisons']:
        if t['ref']=='third' or t['mag']=='bright':
            continue
        key = (t['mode'], t['ref'], int(t['mag']))
        h = [q for q in legacy if (q['mode'], q['comparison'], q['mag']) == key]
        check(len(h)==1, 'historical pair')
        row = t['raw']
        pair = dict(n=t['n'], p68=None, interval=None)
        label = '/'.join(map(str,key))
        check(label not in seen, 'duplicate cell')
        seen[label] = pair
        for a,b in [('J','ours'), ('external','external')]:
            old = h[0][b]
            check(old['n'] == row['n'] == t['n'], 'same denominator')
            if row['n'] < 10:
                check(a not in row,'small cell disclosure')
                continue
            check(math.isclose(row[a]['p'][1], old['radial_p68'], rel_tol=0, abs_tol=1.e-8),
                  'changed P68')
        if row['n'] >= 10:
            pair['p68'] = [row[a]['p'][1] for a in ('J','external')]
            pair['gain_pct'] = row['gain']
            pair['interval'] = row.get('paired')
    check(len(seen)==16, 'formal pairs')
    motion = v223('motion')['totals']
    stars = v223('external')['stars']
    return dict(science_stage='v2.23',same_data='v2.12',plan=plan, identity=ident,
        loose=int(flow['loose_n']), footprint_sqdeg=v223('area')['sqdeg'],
        qso_pairs=seen, magnitude_bin_lower_edge='project observed r',
        qso_support=dict(n=qso['n'],confirm=qso['confirm'],training=qso['train']),
        held_galaxy_cache=v223('quality_held')['data']['n'],
        motion_opportunities={k:v['j'] for k,v in motion.items()},
        reference_matches={k:[v['matched'],v['n']] for k,v in stars.items()},
        cluster={k:dict(n=v['counts'],faint_minus_bright=v['matched1']['diff'])
                 for k,v in v223('cluster')['sets'].items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check-local', action='store_true',
                   help='Also verify the three retained historical aggregate copies')
    args = p.parse_args()
    files = {}
    def load(name):
        raw = (RESULTS/name).read_bytes()
        files[name] = sha256(raw).hexdigest()
        return json.loads(raw)
    record = dict(historical=historical(load,args.check_local), acceptance=acceptance(load),
                  sha256=files, supplemental_code=sha256(Path(__file__).read_bytes()).hexdigest())
    print(json.dumps(record,sort_keys=True,separators=(',',':'),allow_nan=False))


if __name__=='__main__':
    main()
