"""Build or independently read a public package. No access to any catalogue needed."""
import json,hashlib,gzip,sys,csv,re
from pathlib import Path
root=Path(sys.argv[1]).resolve()
base=root/'results/plot_data/v230'
manifest=base/'manifest.json'
def inventory(p):
    assert p.is_file() and not p.is_symlink()
    record=dict(path=p.relative_to(root).as_posix(),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size)
    if '.csv' in p.suffixes:
        with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as h:
            q=csv.reader(h)
            cols=next(q);n=0
            for row in q:
                assert len(row)==len(cols),p
                n+=1
            record.update(rows=n,columns=cols)
    return record
if '--create' in sys.argv:
    files=[p for d in [base,root/'scripts/v230'] for p in d.rglob('*') if p.is_file() and p!=manifest and '__pycache__' not in p.parts]
    files+=list((root/'reports').glob('v230*.md'))+list((root/'docs').glob('*v230.md'))
    prev=[line.split()[1] for line in (root/'scripts/v230/kit/baseline.sha256').read_text().splitlines()]
    prev+=['results/summary/v228/area/area32.csv.gz','scripts/v228/v228_pairs.py','results/plot_data/v229/06_training.csv','results/plot_data/v229/04_clusters_profile.json','results/plot_data/v229/05_ngc5466_geometry.json']
    prev=sorted(set(prev)|set(json.loads((base/'clusters/v229_history.json').read_bytes())['files']))
    out=dict(baseline='da1519f080340b0168bf461ea493b9e39edebf58',version='v2.30',
             T='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa',
             known_inputs=[inventory(root/p) for p in prev],files=[inventory(p) for p in sorted(files)])
    manifest.write_text(json.dumps(out,indent=1,ensure_ascii=False)+'\n')
m=json.loads(manifest.read_bytes())
assert __debug__
for rec in m['files']+m['known_inputs']:
    p=root/rec['path']
    assert p.resolve().is_relative_to(root) and inventory(p)==rec,p
    if rec in m['files'] and p.name!='manifest.py':
        t=(gzip.open(p,'rt').read() if p.suffix=='.gz' else p.read_text())
        assert not re.search(r'/Users/|/pscratch/|/global/|/private/tmp/|BEGIN (RSA |OPENSSH )?PRIVATE|gh[pousr]_[0-9a-zA-Z]{30}',t),p
        if p.suffix=='.json':json.loads(t)
print('OK files',len(m['files']),'fixed dependencies',len(m['known_inputs']))
