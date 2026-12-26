"""Disclosure check on exported P2 aggregates, including terminal.both_spatial.

Review prospective suppression with no arguments. --apply is for the local
public copy only. No write occurs when no populated sparse cells are found.
"""
import json
from pathlib import Path
import sys


def blank(x):
    if isinstance(x,list):
        return [blank(y) for y in x]
    return None


def scrub(q):
    changed = 0
    for data in q['components'].values():
        for row in data.values():
            if row['n']<5 and 'mean' in row:
                for k in ('mean','median','edge_delta_minus_inner_delta','edge_minus_inner'):
                    row.pop(k,None)
                changed += 1
    for group in ('pairs','clean_pairs'):
        if not isinstance(q.get(group),dict):
            continue
        for v in q[group].values():
            for j,n in enumerate(v['n']):
                # Four distinct objects can form at most six unordered pairs.
                if not (0<n<=6) or v['raw'][j][0] is None:
                    continue
                for k in ('raw','centered','matrix'):
                    v[k][j] = blank(v[k][j])
                for e in v['errors'].values():
                    if j==len(v['n'])-1:
                        e['main'] = {k:val for k,val in e['main'].items() if k in ('groups','effective')}
                        for key in ('max_abs_influence','midpoint'):
                            e.pop(key,None)
                    else:
                        for k,a in e['bins'].items():
                            if k not in ('groups','effective'):
                                a[j] = blank(a[j])
                changed += 1
    return changed


if __name__=='__main__':
    root = Path('results/summary')
    for path in sorted([*root.glob('v219_groups_*.json'),*root.glob('v219_terminal.json')]):
        record = json.loads(path.read_text())
        obj = record.get('both_spatial',{}) if path.name=='v219_terminal.json' else record
        n = scrub(obj) if obj else 0
        print(path.name,'sparse nonempty cells',n)
        if n and '--apply' in sys.argv[1:]:
            obj['suppressed_p2'] = n
            path.write_text(json.dumps(record,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
