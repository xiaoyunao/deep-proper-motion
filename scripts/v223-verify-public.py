"""Verify the staged (or committed) v2.23 paper evidence without any NERSC data."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import gzip
import subprocess
import io
import csv
from urllib.parse import unquote

BASE=Path(__file__).resolve().parents[1]
MANIFEST='results/summary/v223_evidence.json'


def git(*cmd):
    return subprocess.check_output(['git',*cmd],cwd=BASE)


def check(root):
    tracked=set(git('ls-files').decode().splitlines())
    files=sorted(n for n in tracked if ('v223' in n or 'v2.23' in n) and n!=MANIFEST)
    assert set('reports/v223_science_tables.md reports/experiment_A_v2.23_catalogue_acceptance.md docs/catalogue_v223.md results/summary/v223_sky.csv.gz'.split()) <= set(files)
    png={s[:-4] for s in files if s.endswith('.png')}
    assert len(png)==18 and png=={s[:-4] for s in files if s.endswith('.pdf')}
    assert set(s.split('/')[-1][:2] for s in png)=={f'{i:02}' for i in range(1,9)}
    marks={}
    for name in files:
        p=root/name
        assert not p.is_symlink()
        raw=p.read_bytes()
        assert raw==git('show',':'+name),name
        marks[name]=hashlib.sha256(raw).hexdigest()
        content=gzip.decompress(raw) if name.endswith('.gz') else raw
        assert len(raw)<=48*2**20
        assert not re.search(rb'/[U]sers/|/[p]scratch/sd/|/global/[uc][0-9]/|@[p]erlmutter|BEGIN [A-Z ]*PRIVATE KEY|gh[pousr]_[A-Za-z0-9]{30,}',content),name
        if name.endswith('.md'):
            for s in re.findall(r'\]\(([^ )]+)\)',content.decode()):
                if '://' in s:continue
                rel=unquote(s.split('#')[0])
                if not rel:continue
                assert (p.parent/rel).resolve().relative_to(root).as_posix() in tracked,(name,s)
        if name.endswith('.json'):
            json.loads(content,parse_constant=lambda x: (_ for _ in ()).throw(ValueError(name+' '+x)))
        if name.endswith('sky.csv.gz'):
            sky=list(csv.DictReader(io.StringIO(content.decode())))
            for k,n in [('n',902921192),('nprim',262680024),('nhq',73920227)]:
                assert sum(int(float(s[k])) for s in sky)==n
            for s in sky:
                if float(s['nprim'])<10:
                    assert not any(s[k] for k in ('se','sn','runs','span','obs'))
    return marks


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--write',action='store_true')
    args=a.parse_args()
    assert __debug__
    manifest=check(BASE)
    doc=dict(method='J/W/E0',approved='8bb48aa',sha256=manifest)
    if args.write:
        with (BASE/MANIFEST).open('x') as f:json.dump(doc,f,indent=2);f.write('\n')
    else:
        assert json.loads(git('show',':'+MANIFEST))==doc
    print('public evidence',len(manifest),'files, 8 figure groups, all indexed digests match')
