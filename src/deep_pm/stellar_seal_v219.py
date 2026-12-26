"""Prospective field registration. The intake builds signed caches, never a PM comparison."""
import os
from pathlib import Path
from . import stellar_fresh_v218 as fresh
from .io import digest, read_summary

D=fresh.B/'v2.19'
OUT=D/'extra'
HISTORY=(*fresh.HISTORY,fresh.B/'v2.18/extra')


def select(rows):
    selected={}
    seen=set()
    for role,n in [('ordinary',28),('gps',6),('hlc',5)]:
        pool=[r for r in rows if role in r['roles'] and ('fresh' in r['roles'] or role!='ordinary')
              and (role=='ordinary' or r['stars'])]
        def rank(r):
            return (not (r['new_runs'] and r['new_nights'] and r['new_exp']),
                    not (set(r['runs'])-seen), 'fresh' not in r['roles'],
                    -r['external_faint'], -r['ground_faint'], -r['new_nights'],
                    -r['new_exp'], fresh.order(r['name']))
        for _ in range(min(n,len(pool))):
            item=min(pool,key=rank)
            selected[item['name']]=item
            pool.remove(item)
            seen.update(item['runs'])
    return selected


def run():
    assert os.environ['SLURM_JOB_ID'] and digest(fresh.B/'v2.12/release.json')==fresh.BASE
    fresh.D=D
    fresh.OUT=OUT
    fresh.HISTORY=HISTORY
    fresh.select=select
    fresh.order=lambda n:fresh.key('v219:'+n)
    fresh.CODE=fresh.CODE[:4]+[digest(Path(__file__)),digest(Path('docs/protocol_v219.md'))]
    OUT.mkdir(exist_ok=True)
    if not (OUT/'private_selection.json').exists():fresh.register()
    assert read_summary(D/'footprint.json')['code']==fresh.CODE


if __name__=='__main__':run()
