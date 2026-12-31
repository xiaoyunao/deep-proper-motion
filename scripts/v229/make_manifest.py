"""Build the allowlisted aggregate-only manifest once, before independent readback."""
import csv,gzip,hashlib,json,re,sys
from pathlib import Path
from check_v229 import ANCHOR, EXPECTED_SHA256

ORIGIN = {
    '00':'v2.28 audited inventory; v2.29 parent accounting and cold readback',
    '01':'v2.28 external opportunities; v2.4/v2.6 spectroscopy, historical membership, v2.23 eligibility and signed v2.27 reverse lookup',
    '02':'v2.27 signed A; v2.23 frozen flags, v2.28 spectroscopic and stellar links',
    '03':'v2.28 signed pairs and medians; v2.29 native exposure and geometry replay',
    '04':'v2.28 frozen 15 clusters, signed membership, Gaia references and comparison to Xiao2025',
    '05':'NGC 5466 frozen photometric lists, synchronized motion draws, comparison field',
    '06':'v2.28 stellar controls, v2.27 visits, repeat audit, held galaxies and QSO, cross-fitted field predictions'
}
def info(p):
    rows=None
    if p.name.endswith(('.csv','.csv.gz')):
        op=gzip.open if p.suffix=='.gz' else open
        with op(p,'rt',encoding='utf-8',newline='') as f:
            it=csv.reader(f)
            next(it)
            rows=sum(1 for _ in it)
    return dict(path=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                rows=rows,source=ORIGIN[p.name[:2]] if p.name!='README.md' else 'v2.29 numerical handoff')
def main(root):
    files=[]
    for p in sorted(root.iterdir()):
        if p.name=='manifest.json':continue
        if not p.is_file() or p.is_symlink() or not re.fullmatch(r'(README\.md|0[0-6]_[a-z0-9_A-Z]+\.(csv(\.gz)?|json))',p.name):
            raise ValueError(p)
        files.append(info(p))
    result={'version':'v2.29','upstream':ANCHOR,'release':'v2.27 T / W0 / repeat / galaxy / translation (0,0)',
            'legacy_sha256':{'results/summary/v228/'+k:v for k,v in EXPECTED_SHA256.items()},
            'rows':'CSV data records excluding header; null for JSON/Markdown. See README.md and family dictionaries.',
            'topics':ORIGIN,'files':files}
    with (root/'manifest.json').open('x') as f:json.dump(result,f,ensure_ascii=False,indent=2);f.write('\n')
if __name__=='__main__':
    main(Path(sys.argv[1]))
