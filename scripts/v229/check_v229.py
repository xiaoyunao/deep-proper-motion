#!/usr/bin/env python3
"""Read-only verification of published baselines and optional private attrition audit.
Python 3.9+ standard library. Never writes IDs, contacts NERSC or makes plots.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import re
from pathlib import Path

ANCHOR = "8dcc5ee352a476fb60d4f8458c313d7ee937b113"
EXPECTED_SHA256 = {
    "v228_groups.json": "24c93de8c2523cef2bfcb17afce78f85037a990c358968a25c28553087712194",
    "equal.json": "6e30a8136b9a91f1e7ef1a66c001e89bd389d96fe11f7391cd3cf3f3ee1f63d8",
    "paired_audit.json": "2d4886eb89ea0298684ed0045d55f8c83839dadf19087cace840fe754a01f815",
    "paired_main.json": "d232aef1950090d51796a66fc44229b7a04b741cc6387f7f9d1cbcf386efff4f",
    "ngc5466_direct.json": "891cc1bb9cf5e6532d602437f3218db45533902ef0df70fcc9f63eacbbdff697",
    "ledger.json": "5283ce7feb4c6d833f38474413e73bec4b6c4c914f7b83334df90ce8643e2a42",
    "gaia/gaia.json": "fd9677e7cbacfc150266af9a71551a4f1bcc80d261472c3c66f3e32d815f09e0"
}
# External r only: n, both, only_X, only_T, neither, X<=20, T<=20
EXPECTED = {"21": (923519,830456,25397,36441,31225,820875,851746),
            "22": (795854,473690,132885,28382,160897,514615,462557),
            "23": (141848,24167,32361,3966,81354,41788,22999)}
REASONS = {"A_LINK","A_AMBIG","NO_HIST","SINGLE_SDSS","SINGLE_NSC","TWO",
           "ZONE","CONFLICT","OTHER_RULE","UNKNOWN"}
def check(ok, what):
    if not ok:
        raise ValueError(what)

def baseline(root):
    d = root / 'results/summary/v228'
    if not d.is_dir():
        d = root
    data = {}
    for name,h in EXPECTED_SHA256.items():
        path = d/name
        if not path.is_file() and name=='gaia/gaia.json':
            path=d/'gaia.json'
        raw=path.read_bytes()
        check(hashlib.sha256(raw).hexdigest()==h,'Check v2.28 file against pinned commit: '+name)
        data[path.stem]=json.loads(raw)
    m=data['paired_main']
    check((m['n'], m['matched'])==(2325668,1611231),'A or paired total')
    p=m['rows']['21_23']['paired']
    check(p['n']==1346759 and (p['X']['n20'],p['T']['n20'])==(88984,46787),'PM counts')
    check(all(math.isclose(p[k]['p68'],v,abs_tol=1e-8) for k,v in
          zip('XJT',(9.37571059483631,8.216501199343561,7.448291694662471))),'P68')
    op=data['paired_audit']['raw']['opportunity']
    check(op['grid_sha']=='ce42f01db187a19908efc0e47536d03ef665d660405bb909a164ef5ad68f5e60','opportunity grid')
    rec={}
    for band,exp in EXPECTED.items():
        a=op[band]['common']
        c=data['equal']['targets']['all'][band]
        v=[a[k] for k in ('n','both','only_X','only_T','neither')]
        check(v[0]==sum(v[1:])==c['n'],'external r denominator '+band)
        for key in ('X','T'):
            q=c[key]['native']
            check(q['n']==a['both']+a['only_'+key],'native denominator '+band)
            u=q['n']*(1-q['tail20'])
            check(abs(u-round(u))<1e-5,'tail integer')
            v.append(round(u))
        check(tuple(v)==exp,'opportunity cells '+band)
        rec[band]=dict(zip(('total','both','X_only','T_only','neither','X_le20','T_le20'),v))
    clusters=data['v228_groups']['clusters']
    check(len(clusters)==15,'cluster census')
    counts=[]
    for branch in ('native','paired','point'):
        passed=[]
        for name,g in clusters.items():
            def num(side):
                if branch=='native':
                    return g['retained_'+side]['n']
                return g['common'][side]['pointlike' if branch=='point' else 'n']
            a=num('on')
            b=num('off')
            alpha=g['alpha']
            ok=(min(g['coverage'])>=.5 and a>=30 and b>0
                and a-alpha*b>4*math.sqrt(a+alpha**2*b))
            if branch=='paired':
                check(g['qualified']==ok,'locked cluster selection')
            if ok:
                passed.append(name)
        counts.append(len(passed))
    check(counts==[13,7,10],'cluster count diagnostics')
    ng=data['ngc5466_direct']
    check((ng['matched'],ng['denominator'])==(1606,1609),'NGC 5466 readback')
    hh=ng['transported']['sets']['matched1']
    check(abs(hh['motion'][2][1]-1.072937686)<1e-7,'NGC 5466 north contrast')
    g=data['gaia']['field_T']
    check((g['fields'],g['n'])==(221,42534),'Gaia fields')
    l=data['ledger']
    return {'source_commit':ANCHOR,'files_verified':len(data),'external_r':rec,
            'cluster_counts_only':counts,'ngc5466_delta_N':hh['motion'][2][1],
            'field_coverage':g['raw']['ellipse'],
            'historic_headroom_not_live':round(l['remaining']-l['reserve'],9)}

def rows(path):
    fn=gzip.open if path.suffix=='.gz' else open
    with fn(path,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)

def identity_set(path, causes=False):
    ids=set()
    counts=collections.Counter()
    for i,row in enumerate(rows(path),2):
        u=row.get('key_sha256','')
        check(re.fullmatch('[a-f0-9]{64}',u) and u not in ids,
              'missing, malformed or duplicate private digest at row '+str(i))
        ids.add(u)
        if causes:
            cls=row.get('first_reason')
            check(cls in REASONS,'invalid first_reason at private row '+str(i))
            counts[cls]+=1
    check(len(ids)==132885,'expected 132885 distinct X-only identities')
    return ids,counts

def accounting(frozen,classified):
    check(not frozen.samefile(classified),'separate baseline and attribution inputs required')
    expected,_=identity_set(frozen)
    actual,c=identity_set(classified,True)
    check(expected==actual,'private identity sets differ')
    check(sum(c.values())==len(actual),'classification total')
    return {'total':len(actual),'identical_unique_keys':True,
            'private_reason_counts':{k:c[k] for k in sorted(REASONS)}}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path,help='Pinned repository root or results/summary/v228 directory')
    ap.add_argument('--frozen',type=Path,help='Private baseline CSV[.gz]: key_sha256')
    ap.add_argument('--classified',type=Path,help='Private audit CSV[.gz]: key_sha256,first_reason')
    opts=ap.parse_args()
    out=baseline(opts.base)
    if opts.frozen or opts.classified:
        if not (opts.frozen and opts.classified):
            ap.error('supply both private tables')
        out['private_reconciliation']=accounting(opts.frozen,opts.classified)
    print(json.dumps(out,ensure_ascii=False,indent=2))
if __name__=='__main__':
    main()
