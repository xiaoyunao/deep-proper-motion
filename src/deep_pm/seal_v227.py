"""Verify the union against the signed parent before committing the only wide entry."""
from .wide_v227 import *
from .catalogue_v227 import Catalogue as Product
from .wideindex_v227 import write, OUT
from .count_v227 import cell
from .catalogue_v223 import Catalogue
from .roster_v226 import B,W
import duckdb
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
def publish():
    guard()
    m=plan()
    seed=Product(U/'release.json')
    roster=m['remaining']
    assert m['control']==digest(OUT/'parent.json')
    first=read_summary(OUT/'wideplan.json')
    assert first['plan']==digest(WIDE/'roster.json')
    assert first['prior']==m['signed']
    assert seed.signature==m['signed'] or seed.meta.get('wideplan')==first['plan']
    profiles=[];entries={};files=[];summaries={};assign={}
    for name in sorted([n for n in seed.meta['batches'] if not n.startswith('W')]+list(roster)):
        d=ROOT/name
        raw=d/'complete.json'
        if not raw.exists():raise ValueError('unfinished '+name)
        summaries[name]=digest(raw)
        info=read_summary(raw)
        if name in roster:
            item=roster[name]
            assert info['roster']['signature']==ticket(item)
            assert info['roster']['plan']==first['plan']
            assert info['n']==item['n'] and info['visits']==item['visits']
            assert info['component']==item['k']
        else:assert summaries[name]==seed.meta['batches'][name]
        assert info['anchors']==seed.meta['dependency']['anchors']
        assert info['parent']==m['control']
        assert info['W']==digest(P/'error.json') and info['legacy']==digest(D/'T_positions.json')
        for p,rec in info['parts'].items():
            assert p.startswith(name+'-') and p not in entries
            entries[p]=rec
            files.append((U/rec['path'],rec))
        assert info['n']==sum(r['n'] for r in info['parts'].values())
        profiles.append({k:v for k,v in info.items() if k not in ['origins','allocation']})
    print('batch checks',len(profiles),len(entries),flush=True)
    import pyarrow.parquet as pq
    def check(row):
        p,r=row
        h=verified(p,r['sha256'])
        assert pq.ParquetFile(h).metadata.num_rows==r['n']
        assert h.stat().st_size==r['bytes']
        verified(p.parent/'read.json',r['input'])
        return str(h)
    with ThreadPoolExecutor(32) as pool:
        paths=list(pool.map(check,files))
    assert len(set(paths))==len(paths)
    print('reopen',len(paths),flush=True)
    db=duckdb.connect(config={'threads':36,'memory_limit':'250GB','max_temp_directory_size':'24GiB',
                       'temp_directory':os.environ['TMPDIR'],'preserve_insertion_order':False})
    db.read_parquet(paths).create_view('solved')
    ans=db.sql("""select count(*),count(distinct physical_id),count_if(layer_b),count_if(layer_c),count_if(runs=1),
        count_if(layer_b and runs=1),sum(nfit),count_if(owner_cell<>actual_cell),count(distinct origin),
        count_if(not isfinite(E+N+ve+vn) or ve<=0 or vn<=0 or (ve*vn<=en*en) or E<>pmra or N<>pmdec)
        from solved""").fetchone()
    print('closure',ans,flush=True)
    assert list(ans[:6])==[262680024,262680024,73920227,23542832,149087316,35465944] and not ans[-1]
    with Catalogue(W/'release.json') as old:
        db.read_parquet([str(t) for t in old.fileset]).create_view('parent')
    # Parent uniqueness and digest checked at registration. This anti join also checks original role masks.
    diff=db.sql(f"""select count(*) from (select physical_id,origin,key_id,passes,nfit,component,{cell} as owner_cell
        from parent where primary_sample) anti join solved using(physical_id,origin,key_id,passes,nfit,component,owner_cell)""").fetchone()[0]
    print('missing',diff,flush=True)
    assert diff==0
    db.close()
    from .lookup_v227 import create
    lookup=create(U,entries)
    assert lookup['n']==ans[0]
    print('done lookup',lookup['n'],flush=True)
    total=Counter()
    for part in entries.values():total.update(part['states'])
    meta=seed.meta.copy()
    meta.update(lookup=lookup,n=int(ans[0]),scope='All v2.23 primary_sample A, including B and C',parts=entries,
        batches=summaries,completed=dict(n=ans[0],b=ans[2],c=ans[3],single=ans[4],visits=ans[6],moved=ans[7],origins=ans[8],statuses=total),
        unprocessed=dict(A=0,B=0,C=0),next_offset=None,coverage='public/wideplan.json',wideplan=first['plan'],
        dictionary='run/docs/catalogue_v227.md',reader='run/src/deep_pm/catalogue_v227.py',
        ownership='signed J2015.5 physical identity; actual T coordinates for queries',
        warnings=['no added offset','absolute group residuals','conditional repeat','shared calibration','self-inclusion of reference members'],
        validation=['public/score.json','public/audit.json','public/groups.json'],
        recovery='Use ledger.json and wide/roster.json. Accept only independent audits bound to this signature.')
    draft=U/'wide_release.json'
    save_json(draft,clean(meta))
    sign=digest(draft)
    tmp=draft.with_suffix('.sha256');tmp.write_text(sign+'\n')
    check=Product(draft)
    assert check.meta['n']==ans[0]
    # Single writer. A concurrent read across the change will reject, never mix versions.
    if seed.signature==first['prior']:
        (WIDE/'first_release.json').write_bytes((U/'release.json').read_bytes())
        assert digest(WIDE/'first_release.json')==first['prior']
    draft.replace(U/'release.json');tmp.replace(U/'release.sha256')
    assert Product(U/'release.json').signature==sign
    for row in profiles:
        for rec in row['parts'].values():
            rec.pop('path',None)
            rec.pop('sky',None)
    write('production',dict(index_bytes=lookup['n']*8,signature=sign,n=int(ans[0]),batches=profiles,totals=meta['completed'],
                             unmatched=int(diff),plan=first['plan']))
    print('signed all',sign,flush=True)
if __name__=='__main__':publish()
