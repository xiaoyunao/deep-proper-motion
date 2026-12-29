"""Flatten only aggregated numeric rows. Array indices and axis definitions in science tables."""
import json,csv
from pathlib import Path
root=Path('results/summary')
def read(k):return json.loads((root/('v226_'+k+'.json')).read_text())
def series(x,path=()):
    if isinstance(x,dict):
        for k,v in x.items():yield from series(v,path+(str(k),))
    elif isinstance(x,list):
        if any(isinstance(z,(list,dict)) for z in x):
            for i,v in enumerate(x):yield from series(v,path+(str(i),))
        else:yield path,x
    elif not isinstance(x,str):yield path,[x]
with (root/'v226_tables.csv').open('w') as f:
    out=csv.writer(f,lineterminator="\n")
    out.writerow(['summary','key','value_or_ordered_components'])
    for name in 'roster positions coverage replay weight error repeat diagnostics precision zero spatial test stars cluster injection checks audit ledger'.split():
        for path,v in series(read(name)):
            out.writerow([name,'/'.join(path),json.dumps(v,separators=(',',':'))])
with Path('figures/v226/zero_cells.csv').open('w') as f:
    out=csv.writer(f,lineterminator="\n")
    out.writerow(['sample','r_min','cell_ring32','N','J_E','J_N','T_E','T_N','block_ring8'])
    for name,geography in read('spatial')['summary'].items():
        for cell,e,n,t,u,k,b in geography['values']:
            assert k>=10
            out.writerow([*name.split('/'),int(cell),int(k),e,n,t,u,int(b)])
with Path('figures/v226/profiles.csv').open('w') as f:
    out=csv.writer(f,lineterminator="\n")
    out.writerow(['sample','selection','bin','method','n','E','N','NMAD_E','NMAD_N','P68','centred','P95','over20'])
    for name,row in read('test')['summary'].items():
        if 'J' not in row:continue
        tag,mag,subset=name.split('/')
        for mode in ['J','T','minus']:
            if mode not in row:continue
            x=row[mode]
            out.writerow([tag,subset,mag,mode,x['n'],*x['median'],*x['nmad'],x['p68'],x['centered'],x['p95'],x['over20']])
