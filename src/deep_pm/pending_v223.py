"""Audit the specific abandoned v2.2 index write against its signed replacement.

No source fits are regenerated. Preserve every receipt and disagreement.
Only the private ledger chooses actual scheduler identities.
"""
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import sys
import time
import zlib

from . import accept_guard_v223 as guard
from . import accept_storage_v223 as gate
from . import accept_replay_v223 as replay
from .accept_guard_v223 import require,seal

SELF=Path(__file__)
STAMP=gate.sha(SELF)
ATTEMPT='v2.2/catalogue/index-materialized-attempt-98e6439'
CAT='v2.2/catalogue'
WRAPPER='v2.2-ngc-admission/catalogue'
INDEX='v2.2/catalogue/index'
CORE='w130_090_00_00'
PARQUET=('science.parquet','claims.parquet','old.parquet')
MEMBERS='private_changed_members.json.gz'
PART='private_changed_members.json.pending'
TICKET='private_index_receipt.json'
WRITER='f7916c4cbec7f8219035791ef52a66a1224d058147628a7e0aa9aaeee9b40513'
OLD_CODE='ef22e8c6e7e3d026eaa8e349b4a17d2b35c2ca660652c376a899ee9da4207f9f'
OLD_IMPL='f1f0486af2c57a3903af843e4f4745d50342042af25f33d9bbee1ae715998225'
NEW_IMPL='18a5f13abafcd99a45908cd2e941a5957e9c5d5b95034eed68176594855aef6f'
BOUND='11f208fc5d37d0c6881f7a3713d4a4de1b9e3fab2c444c794da00ad5fbc9235d'


def save(d,name,payload):
    gate.sealed(d/('pending-'+name+'.json'),dict(code=STAMP,body=payload))


def read(d,name):
    t=gate.record(d/('pending-'+name+'.json'))
    require(t['code']==STAMP==gate.sha(SELF),'different verifier')
    return t['body']


def compare_member_stream(candidate,final,partial):
    """Require equal compressed bytes except MTIME, plus a complete decoded prefix.

    Do not accept a damaged final stream, unused data, appended junk, or a
    merely recoverable JSON prefix with divergent bytes in its last block.
    """
    stream=zlib.decompressobj(31)
    checksum=hashlib.sha256()
    decoded=compressed=0
    with candidate.open('rb') as orig,final.open('rb') as dest,gzip.open(final,'rb') as check:
        while True:
            a=orig.read(64*1024)
            if not a:break
            b=dest.read(len(a))
            if not compressed:
                require(len(a)>=16 and a[:3]==b'\x1f\x8b\x08' and a[:4]==b[:4]
                        and a[8:]==b[8:],'member header or first compressed block')
            else:
                require(a==b,'different member bytes')
            chunk=stream.decompress(a)
            require(not stream.unused_data and not stream.unconsumed_tail and check.read(len(chunk))==chunk,
                    'member payload mismatch')
            checksum.update(chunk)
            decoded+=len(chunk)
            compressed+=len(a)
        require(decoded>0 and (stream.eof or partial),'empty or incomplete signed sibling')
        if not partial:
            require(not dest.read(1) and not check.read(1),'shorter sibling than replacement')
        else:
            # Validate the signed complete CRC beyond the matched prefix.
            while check.read(1024*1024):pass
    return dict(raw_prefix=compressed,decoded_prefix=decoded,complete=stream.eof,
                decoded_sha256=checksum.hexdigest())


def job_keys(b):
    d=gate.read(gate.protected_file(b/'v2.23/private_earlyjobs.json'))
    require(set(d)=={'incident','accepted'} and d['incident']!=d['accepted'] and
            all(re.fullmatch('[0-9]+',x) for x in d.values()),'historical identifiers')
    return d


def terminal_rows(text,roles):
    incident=roles['incident']
    accepted=roles['accepted']
    expected={incident:'CANCELLED',incident+'.1':'OUT_OF_MEMORY',
              incident+'.3':'CANCELLED',accepted:'COMPLETED'}
    rows={}
    for line in text.splitlines():
        labels=line.split('|')
        require(len(labels)==6,'invalid early accounting')
        key,name,status,start,end,exitcode=labels
        if key not in expected:continue
        require(key not in rows and name and status.split()[0]==expected[key] and
                0<int(start)<=int(end),'different old termination')
        if key==accepted:
            require(exitcode=='0:0','acceptance exited abnormally')
        rows[key]=[name,status,int(start),int(end),exitcode]
    require(rows.keys()==expected.keys(),'missing producer, step or replacement')
    first,second=rows[incident+'.1'],rows[incident+'.3']
    require(rows[incident][2]<=first[2]<=first[3]<second[2]<=second[3]<=rows[incident][3]
            and rows[incident][3]<rows[accepted][2],'ambiguous step timing')
    return rows


def terminal(b,job):
    gate.terminal(b/'v2.23',job)
    roles=job_keys(b)
    lines=gate.protected_file(b/f'v2.23/{job}.earlyacct').read_text()
    return dict(roles=roles,records=terminal_rows(lines,roles),ledger=gate.sha(b/'v2.23/private_earlyjobs.json'))


def origin(proof,mtime_ns):
    parent=proof['roles']['incident']
    key=[name for name,row in proof['records'].items() if name.startswith(parent+'.')
         and row[2]<=mtime_ns//10**9<=row[3]]
    require(len(key)==1,'time outside terminated indexing steps')
    return key[0]


def retain(ledger,p,sha=None):
    require(p.resolve()==p and p.is_file() and p.stat().st_uid==os.getuid(),'unresolved replacement')
    measured=gate.sha(p)
    require(sha is None or measured==sha,'incorrect replacement signature '+p.name)
    ledger[str(p)]=[str(p),measured,gate.describe(p)]
    return measured


def binding(b,kept):
    root=b/'v2.2'
    signed=root/'v22_final_stage_binding_summary.json'
    retain(kept,signed,BOUND)
    z=gate.read(signed)
    require(z['slurm_job']==job_keys(b)['accepted'] and z['full_target_dispatch_and_final_source_index_bindings_valid']
            and z['registered_cores_checked']==2875 and z['new_retained_solutions']==15858226 and
            z['source_implementation_sha256']==WRITER,'historical coverage or writer')
    a='catalogue/v22_catalogue_ownership_summary.json'
    c='continuity/v22_global_member_continuity_summary.json'
    for name in (a,c):
        retain(kept,root/name,z['scientific_output_sha256'][name])
    closure=root/'catalogue/private_closure_binding.json'
    retain(kept,closure,gate.read(root/a)['private_input_binding_sha256'])
    links=gate.read(closure)
    plan=root/'registration/private_full_coordinate_plan.json'
    plan_sha=retain(kept,plan,links['plan_sha256'])
    entries=[v['core'] for v in gate.read(plan)['cores']]
    require(len(entries)==len(set(entries))==len(links['input_signatures'])==2875,
            'invalid closure bindings')
    return plan_sha,dict(zip(entries,links['input_signatures']))


def target(rel):
    require(isinstance(rel,str) and rel.startswith(ATTEMPT+'/'),'other attempt')
    pair=rel[len(ATTEMPT)+1:].split('/')
    require(len(pair)==2 and re.fullmatch('[a-zA-Z0-9_-]+',pair[0]) and
            (pair[1] in PARQUET or pair[1]==(PART if pair[0]==CORE else MEMBERS)),
            'unsupported item')
    return tuple(pair)


def paths(b):
    d=b/ATTEMPT
    require(d.resolve()==d and d.is_dir() and d.stat().st_uid==os.getuid()
            and b.parent.stat().st_uid==os.getuid() and not b.parent.stat().st_mode&0o077,
            'not exclusive')
    all_items={}
    for core in sorted(d.iterdir()):
        require(core.is_dir() and core.resolve()==core and core.stat().st_uid==os.getuid()
                and re.fullmatch('[a-zA-Z0-9_-]+',core.name),'unexpected attempt entry')
        members={}
        for p in sorted(core.iterdir()):
            s=p.lstat()
            members[p.name]=guard.identity(s)
        all_items[core.name]=members
    require(CORE in all_items,'abandoned writer not found')
    return all_items


def census_items(b,survey):
    from concurrent.futures import ThreadPoolExecutor
    root=b/'v2.23/private_inventory_scratch'
    require(survey['root']==str(b) and gate.sha(root/'inventory.json')==survey['stamp'] and
            not any(CAT in str(x) or WRAPPER in str(x) for x in survey['retained_errors']),'missing census')
    def collect(section):
        token=(ATTEMPT+'/').encode()
        p=root/section['path']
        require(p.resolve()==p and gate.sha(p)==section['sha'],'changed inventory')
        with gzip.open(p,'rb') as fp:
            link=('["'+WRAPPER+'",').encode()
            return [json.loads(z) for z in fp if token in z or z.startswith(link)]
    with ThreadPoolExecutor(max_workers=min(8,int(os.environ['NCPU']))) as pool:
        rows=[r for group in pool.map(collect,survey['parts']) for r in group]
    found={r[0]:r[1:] for r in rows}
    require(len(found)==len(rows) and found,'duplicate or missing census rows')
    return found


def retained_core(b,key,anchors):
    plan,ledger=anchors
    keep={}
    d=b/INDEX/key
    retain(keep,d/TICKET,ledger[key])
    z=gate.read(d/TICKET)
    t=z['ticket']
    require(z['core']==key and t['plan_sha256']==plan and t['implementation_sha256']==NEW_IMPL and
            set(z['files'])==set((*PARQUET,MEMBERS)),'changed signed index')
    source=b/'v2.2/sources'/key
    summary=source/'v22_source_core_summary.json'
    retain(keep,summary,t['source_summary_sha256'])
    raw=source/'private_standard_motion.json.gz'
    require(raw.is_file() and raw.resolve()==raw and
            gate.read(summary)['private_output_sha256'][raw.name]==t['new_science_sha256'],
            'missing signed science source')
    # The audit verifies the four complete readouts. It does not recompute
    # the original science inputs, which are deliberately retained.
    for leaf,h in z['files'].items():
        retain(keep,d/leaf,h)
    old=b/ATTEMPT/key/TICKET
    if key==CORE:
        require(not os.path.lexists(old),'unexpected attempt completion')
        return keep,z,None
    retain(keep,old)
    record=gate.read(old)
    require(record['ticket']['implementation_sha256']==OLD_IMPL and record['core']==key and
            all(record['ticket'][field]==t[field] for field in
                ('plan_sha256','source_summary_sha256','old_sha256')) and
            all(record[field]==z[field] for field in
                ('origin_science','inside_union','transferred','exterior','old_retained')),
            'different signed science or attempt identity')
    return keep,z,record


def check_file(b,proof,rel,ident,row,record,retained):
    key,leaf=target(rel)
    f=b/rel
    require(ident==guard.identity(f.lstat()) and f.resolve()==f and f.is_file() and
            ident['uid']==os.getuid() and ident['links']==1,'not an owned exclusive file')
    require(row[:11]==[ident['mode'],ident['uid'],ident['dev'],ident['ino'],1,ident['size'],
                       ident['blocks']*512,ident['mtime'],ident['ctime'],None,None],
            'census differs from actual object')
    step=origin(proof,ident['mtime'])
    dst=b/INDEX/key/(MEMBERS if leaf==PART else leaf)
    digest=gate.sha(f)
    if record is not None:
        require(record['files'][leaf]==digest,'old signed shard changed')
    evidence=dict(step=step,retained=str(dst),sha=digest,replacement=retained['files'][dst.name])
    if leaf==PART:
        require(proof['roles']['incident']+'.1'==step and ident['size']==50101221 and
                ident['blocks']*512==50102272,'different incomplete attempt')
        evidence['gzip']=compare_member_stream(f,dst,True)
    elif leaf==MEMBERS:
        evidence['gzip']=compare_member_stream(f,dst,False)
    else:
        require(digest==evidence['replacement'],'Parquets are not byte-identical')
    return evidence


def qualify(b,proof,anchors,found,group):
    key,items=group
    expected=set(PARQUET)|({PART} if key==CORE else {MEMBERS,TICKET})
    rejected={}
    passed={}
    errors=(KeyError,ValueError,TypeError,OSError,EOFError,zlib.error)
    try:
        require(set(items)==expected,'unexpected member set')
        keep,signature,old=retained_core(b,key,anchors)
    except errors as exc:
        return {},{key:str(exc)},{}
    for name in [*PARQUET,PART if key==CORE else MEMBERS]:
        rel=ATTEMPT+'/'+key+'/'+name
        try:
            if name==PART:
                require(len(passed)==3,'cannot identify all siblings')
            passed[rel]=check_file(b,proof,rel,items[name],found[rel],old,signature)
        except errors as exc:
            rejected[rel]=str(exc)
    return passed,rejected,keep if passed else {}


def directory_id(d,dev):
    s=d.lstat()
    require(stat.S_ISDIR(s.st_mode) and s.st_uid==os.getuid() and s.st_dev==dev
            and not s.st_mode&0o002,'unverified directory')
    return [s.st_dev,s.st_ino,s.st_uid,s.st_mode]


def wrapper(b):
    """The only admissible link is the original absolute directory alias."""
    f=b/WRAPPER
    dest=b/CAT
    ident=guard.identity(f.lstat())
    require(stat.S_ISLNK(ident['mode']) and ident['links']==1 and
            ident['uid']==os.getuid() and ident['dev']==b.stat().st_dev and
            f.parent.resolve(strict=True)==f.parent and dest.resolve(strict=True)==dest and
            os.readlink(f)==str(dest) and f.resolve(strict=True)==dest,
            'not the historical absolute directory alias')
    roots={str(d):directory_id(d,ident['dev']) for d in (b,f.parent,dest.parent,dest,b/ATTEMPT)}
    require(os.path.samestat(f.stat(),dest.lstat()),'alias points outside the catalogue')
    return dict(link=str(f),target=str(dest),identity=ident,roots=roots)


def verify_link_row(link,row):
    s=link['identity']
    require(row[:11]==[s['mode'],s['uid'],s['dev'],s['ino'],1,s['size'],512*s['blocks'],
                        s['mtime'],s['ctime'],link['target'],link['target']],
            'alias changed since census')


def prove_alias(b,plan,absent=False):
    """Read-only checks through a second spelling. Never pass it to the guard."""
    link=wrapper(b)
    items={}
    for q in plan['items']:
        rel=q['rel']
        key,leaf=target(rel)
        real=b/rel
        alias=b/WRAPPER/Path(ATTEMPT).name/key/leaf
        chain=[]
        for d,e in [(real.parent,alias.parent),(real.parent.parent,alias.parent.parent)]:
            identity=directory_id(d,q['dev'])
            require(identity==directory_id(e,q['dev']) and e.resolve(strict=True)==d,
                    'aliased parent changed')
            chain.append([str(e),str(d),identity])
        require(rel not in items and alias.resolve()==real and q['kind']=='file' and q['links']==1,
                'bad candidate alias')
        if absent:
            for f in (alias,real):
                try:f.lstat()
                except FileNotFoundError:continue
                raise guard.Refused('removed object still visible')
        else:
            s=real.lstat()
            require(stat.S_ISREG(s.st_mode) and s.st_uid==os.getuid() and
                    all(q[k]==v for k,v in guard.identity(s).items()) and
                    guard.identity(alias.lstat())==guard.identity(s),'alias object identity')
        items[rel]=dict(alternate=str(alias),real=str(real),inode=[q['dev'],q['ino']],parents=chain)
    require(items and wrapper(b)==link,'wrapper changed during inspection')
    return dict(wrapper=link,items=items)


def aliases(b,census):
    known=set()
    expected=wrapper(b)
    hits=0
    def inspect(f):
        if f!=b/WRAPPER and f.is_symlink():
            known.add(f.resolve())
    for loc in ('scratch','home'):
        sr=census[loc]
        for part in sr['parts']:
            for name,dest in part['aliases']:
                f=Path(sr['root'])/name
                if f==b/WRAPPER:
                    require(loc=='scratch' and name==WRAPPER and sr['root']==str(b) and
                            dest==expected['target'],'different original wrapper')
                    hits+=1
                    continue
                known.add(Path(dest))
                inspect(f)
    require(hits==1,'missing or repeated wrapper in inventory')
    for p in (b,b/'v2.2',b/CAT,Path(census['home']['root'])):
        for f in p.iterdir():
            inspect(f)
    def fail(exc):
        raise exc
    for top in (b/'v2.23',(b/WRAPPER).parent,b/ATTEMPT):
        for r,dirs,files in os.walk(top,followlinks=False,onerror=fail):
            for n in dirs+files:
                inspect(Path(r)/n)
    require(wrapper(b)==expected,'alias changed during scan')
    return known


def guard_aliases(b,rels,links):
    for rel in rels:
        p=b/rel
        require(p not in links and links.isdisjoint(p.parents) and
                (b/WRAPPER).parent not in links,'unrecognized alias of attempt or wrapper')


def phase_a(b,d,job,survey_id):
    from concurrent.futures import ThreadPoolExecutor
    require(not (d/'pending-A.json').exists() and survey_id.isdigit(),'survey ID or stage mismatch')
    census=gate.record(d/f'census-{survey_id}.json')
    proof=terminal(b,job)
    all_items=paths(b)
    found=census_items(b,census['scratch'])
    verify_link_row(wrapper(b),found[WRAPPER])
    kept={}
    anchors=binding(b,kept)
    verify_code(b,kept)
    passed={}
    refused={}
    def task(group):
        return qualify(b,proof,anchors,found,group)
    with ThreadPoolExecutor(max_workers=min(6,int(os.environ['NCPU']))) as pool:
        for valid,bad,signed in pool.map(task,sorted(all_items.items())):
            passed.update(valid)
            refused.update(bad)
            kept.update(signed)
    links=aliases(b,census)
    for rel in list(passed):
        try:guard_aliases(b,[rel],links)
        except guard.Refused as e:
            del passed[rel]
            refused[rel]=str(e)
    print('PENDING_ARCHIVE',len(all_items),len(passed),len(refused),flush=True)
    if refused:
        from collections import Counter
        print('RETAINED',Counter(refused.values()).most_common(10),flush=True)
        save(d,'retained-'+job,refused)
    require(passed,'no independently verified duplicate')
    elements=gate.assemble(b,sorted(passed))
    require(all(p['sha']==passed[p['rel']]['sha'] for p in elements),'changed during verification')
    plan=dict(root=str(b),guard=guard.GUARD,items=elements)
    link=prove_alias(b,plan)
    verify_link_row(link['wrapper'],found[WRAPPER])
    record=dict(survey=survey_id,census=seal(census),terminal=proof,verified=passed,retained=kept,
                verified_alias=link,
                unproven=refused,inventory=all_items,generator='98e6439',recovery='ba0838a',
                historical_effect='Original index was interrupted during serialization. The successful '
                    'streamed replacement closed 2875 signed core receipts with unchanged source fits.')
    check=guard.receipt('A',plan,'producer steps, signed current replacements, per-file equality or exact prefix',
                        dict(ledger=seal(record),verified=len(passed)))
    save(d,'A',dict(job=job,registration=record,plan=plan,check=check))
    print('PENDING_A_OK',len(elements),sum(q['blocks']*512 for q in elements),
          any(x.endswith('/'+PART) for x in passed),flush=True)


def verify_code(b,kept):
    root=b/'v2.2/code-98e6439/src/deep_pm'
    retain(kept,root/'full_coordinate_catalogue.py',OLD_CODE)
    retain(kept,root/'full_coordinate_sources.py',WRITER)


def exclude_references(p):
    """Bounded memory scan of active text records including SQL and wildcard roots."""
    tokens=[Path(ATTEMPT).name.encode(),Path(WRAPPER).parent.name.encode(),CAT.encode(),
            b'catalogue/index*',b'catalogue/*']
    prior=b''
    with p.open('rb') as stream:
        while True:
            raw=stream.read(2**20)
            if not raw:break
            text=prior+raw
            require(not any(t in text.replace(b'\\/',b'/') for t in tokens),
                    'active reference to old tree '+p.name)
            prior=text[-256:]


def keep_graph(b,census,rels):
    """Start independently at the live release and the accepted v2.2 closure."""
    from concurrent.futures import ThreadPoolExecutor
    graph=gate.dependencies(b,census)
    keep={}
    anchors=binding(b,keep)
    verify_code(b,keep)
    def indexed(core):
        return retained_core(b,core,anchors)[0]
    with ThreadPoolExecutor(max_workers=min(8,int(os.environ['NCPU']))) as pool:
        for refs in pool.map(indexed,sorted({target(k)[0] for k in rels})):
            keep.update(refs)
    for name,row in keep.items():
        if name in graph:
            p,sha,stat=graph[name]
            require(p==row[0] and sha in (None,row[1]) and stat==row[2],'retained graph conflict')
        graph[name]=row
    deny={str(b/t) for t in rels}
    deny.update(str(b/WRAPPER/Path(ATTEMPT).name/key/leaf) for key,leaf in map(target,rels))
    require(len(deny)==2*len(rels),'duplicate candidate')
    guard_aliases(b,rels,aliases(b,census))
    for name,(resolved,_,stamp) in graph.items():
        require(name not in deny and resolved not in deny and
                WRAPPER not in name and WRAPPER not in resolved,'retained object in cleanup path')
        p=Path(name)
        if p.suffix in ('.py','.json','.sql','.jsonl','.toml','.yaml','.txt','.sh'):
            exclude_references(p)
    for f in replay.EXTRA:
        if f.endswith('.json'):
            exclude_references(b/f)
    return graph,keep


def load_state(b,d,job):
    a=read(d,'A')
    p=a['plan']
    proof=a['registration']
    require(a['job']!=job and terminal(b,job)==proof['terminal'] and paths(b)==proof['inventory'],
            'allocation or attempt inventory changed')
    census=gate.record(d/("census-"+proof['survey']+".json"))
    require(seal(census)==proof['census'] and seal(proof)==a['check']['proof']['ledger'],'census mismatch')
    rels=[q['rel'] for q in p['items']]
    require(set(rels)==proof['verified'].keys() and p['root']==str(b) and
            p['guard']==guard.GUARD and rels,'scope mismatch')
    require(prove_alias(b,p)==proof['verified_alias'],'alias binding changed before validation')
    graph,keep=keep_graph(b,census,rels)
    require(all(proof['retained'][name]==row for name,row in keep.items()),'different historical signature')
    protected={tuple(r[2][:2]) for r in graph.values()}
    for q in p['items']:
        key,leaf=target(q['rel'])
        f=b/q['rel']
        require(f.resolve()==f and f.is_file() and q['kind']=='file' and
                (q['dev'],q['ino']) not in protected and q['links']==1 and
                all(q[k]==v for k,v in guard.identity(f.lstat()).items()),'changed or protected candidate')
        replacement=b/INDEX/key/(MEMBERS if leaf==PART else leaf)
        require(str(replacement) in graph and graph[str(replacement)][1]==
                proof['verified'][q['rel']]['replacement'],'missing independent replacement')
        require(origin(proof['terminal'],q['mtime'])==proof['verified'][q['rel']]['step']
                and q['sha']==proof['verified'][q['rel']]['sha'],'different history')
    link=prove_alias(b,p)
    require(link==proof['verified_alias'],'changed alias during validation')
    doc=replay.mapping(b,graph,[b/r for r in rels])
    masked=replay.ReadMap(doc,False)
    for entry in link['items'].values():
        require(masked.classify(os.path.realpath(entry['alternate']))=='excluded',
                'alternate path would bypass absence replay')
    save(d,'alias-'+job+'-'+str(time.time_ns()),dict(alias=seal(link),graph=seal(graph),
         denied=seal(doc['denied']),active=activity(b,p,job)))
    return a,census,graph,protected


def phase_b(b,d,job):
    require(not (d/'pending-B.json').exists(),'already reviewed')
    a,census,graph,_=load_state(b,d,job)
    rels=sorted(a['registration']['verified'])
    before=gate.cold(b,d,'early-baseline')
    doc=replay.mapping(b,graph,[b/r for r in rels])
    negative=replay.mapped_test(b,d,job,doc,b/rels[0],True)
    positive=replay.mapped_test(b,d,job,doc,b/rels[0],False)
    require(positive['result']==before['result'] and graph==keep_graph(b,census,rels)[0],
            'mismatch in cohort-absent replay or dependencies')
    save(d,'graph-'+job,graph)
    proof=dict(graph=seal(graph),before=before,positive=positive,negative=negative,
               checker=STAMP,paths=len(graph),verified=seal(rels))
    check=guard.receipt('B',a['plan'],'whole cohort absent, fresh closure, critical-file negative',proof)
    save(d,'B',dict(job=job,proof=proof,check=check))
    print('PENDING_B_OK',before['result'],flush=True)


def activity(b,p,job):
    # Check handles and locks on the parent directories and the link too.
    dirs={b/CAT,(b/WRAPPER).parent,b/WRAPPER,b/ATTEMPT}
    dirs.update((b/q['rel']).parent for q in p['items'])
    handles=[guard.identity(d.lstat()) for d in dirs]
    active=gate.usage(b,dict(items=p['items']+handles))
    wanted={(q['dev'],q['ino']) for q in p['items']}
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            if proc.stat().st_uid!=os.getuid():continue
            cwd=(proc/'cwd').resolve()
            cmd=(proc/'cmdline').read_text(errors='replace')
            require(cwd not in dirs and not dirs.intersection(cwd.parents) and
                    not any(x in cmd for x in (Path(ATTEMPT).name,Path(WRAPPER).parent.name,CAT)),
                    'history consumer in use')
            for row in (proc/'maps').read_text(errors='replace').splitlines():
                parts=row.split(maxsplit=5)
                dev,ino=parts[3:5]
                x,y=[int(v,16) for v in dev.split(':')]
                require((os.makedev(x,y),int(ino)) not in wanted,'mapped candidate')
        except (FileNotFoundError,ProcessLookupError):
            continue
    mounts=Path('/proc/self/mountinfo').read_text()
    require(CAT not in mounts and Path(WRAPPER).parent.name not in mounts,'historical mount present')
    return dict(scheduler=gate.scheduler(b/'v2.23',job),usage=active,filesystem=gate.snapshots(b))


def rehearse(b,d,job,token=None):
    a,census,graph,protected=load_state(b,d,job)
    B=read(d,'B')
    p=a['plan']
    rels=sorted(a['registration']['verified'])
    require(job!=B['job'] and seal(rels)==B['proof']['verified'] and
            graph==read(d,'graph-'+B['job']) and seal(graph)==B['proof']['graph'],'changed B graph')
    proof=dict(active=activity(b,p,job),retained=seal(graph),checker=STAMP,
               producer=a['registration']['terminal'])
    checks=[a['check'],B['check'],guard.receipt('C',p,'present provenance, graph, locks and scheduler',proof)]
    path=d/'pending.jsonl'
    opts=dict(journal=path,active=False,protected=protected)
    dry=guard.run(b,p,checks,**opts)
    if token is None:
        save(d,'dry',dict(job=job,checks=checks,dry=dry))
        print('PENDING_DRY',gate.counts(dry),flush=True)
        return
    old=read(d,'dry')
    require(old['job']!=job and token==seal(p)==old['dry']['batch'] and
            old['checks'][:2]==checks[:2] and gate.counts(dry)==gate.counts(old['dry']),
            'rehearsal changed')
    require(prove_alias(b,p)==a['registration']['verified_alias'] and
            paths(b)==a['registration']['inventory'],'historical paths changed before action')
    guard_aliases(b,rels,aliases(b,census))
    now=activity(b,p,job)
    save(d,'C-'+job,dict(job=job,checks=checks,dry=dry,active=now))
    action=guard.run(b,p,checks,execute=True,dry=dry,**opts)
    rows=[json.loads(r) for r in path.read_text().splitlines()]
    require([r['state'] for r in rows]==['begin']+['intent','removed']*len(rels)+['complete'] and
            rows[-1]['batch']==token and gate.counts(action)==gate.counts(dry) and
            not action['dry_run'],'incomplete journal')
    print('PENDING_ACTION',gate.counts(action),flush=True)
    after=gate.cold(b,d,'early-post')
    require(after['result']==B['proof']['before']['result'] and graph==keep_graph(b,census,rels)[0],
            'post-action result differs')
    expected=a['registration']['inventory']
    for r in rels:
        key,leaf=target(r)
        del expected[key][leaf]
    require(expected==paths(b) and prove_alias(b,p,absent=True)==a['registration']['verified_alias'],
            'other objects or alias changed after action')
    save(d,'post',dict(batch=token,journal=gate.sha(path),actual=action,before=now,after=after,
                       fs=gate.snapshots(b)))
    print('PENDING_POST_OK',after['result'],flush=True)


def main(args):
    os.umask(0o077)
    job=os.environ.get('SLURM_JOB_ID','')
    require(__debug__ and job.isdigit() and sys.platform=='linux','NERSC allocation required')
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    d=b/'v2.23/private_storage'
    require(d.resolve()==d and (b/'v2.23/run').resolve()==Path.cwd() and d.stat().st_uid==os.getuid()
            and not d.stat().st_mode&0o077,'unverified runtime')
    lock=os.open(d/'gate.lock',os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW,0o600)
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if len(args)==2 and args[0]=='A':
            phase_a(b,d,job,args[1])
        elif args==['B']:
            phase_b(b,d,job)
        elif args==['dry']:
            rehearse(b,d,job)
        elif len(args)==2 and args[0]=='C' and re.fullmatch('[0-9a-f]{64}',args[1]):
            rehearse(b,d,job,args[1])
        else:
            raise guard.Refused('expected A SURVEY_ID | B | dry | C RECEIPT_SHA')
    finally:
        os.close(lock)


if __name__=='__main__':
    main(sys.argv[1:])
