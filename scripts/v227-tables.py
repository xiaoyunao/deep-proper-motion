"""Reconstruct the signed windows and plot-ready long tables; public inputs only."""
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from deep_pm.score_v227 import historical

BASE=ROOT/'results/summary'


def read(tag):
    return json.loads((BASE/('v227_'+tag+'.json')).read_bytes())


def area(prod,parent):
    """primary20 is an integrated area in deg², not a fraction or an integer subcell count."""
    grid=BASE/'v223_area.csv.gz'
    ticket=json.loads((BASE/'v223_area.json').read_bytes())
    grid_sha=hashlib.sha256(grid.read_bytes()).hexdigest()
    assert grid_sha==ticket['grid_sha256']
    with gzip.open(grid,'rt',newline='') as stream:
        mask={int(x['cell']):(float(x['primary20']),float(x['primary40'])) for x in csv.DictReader(stream)}
    assert len(mask)==43200
    for j,bins in enumerate(('20','40')):
        assert math.isclose(sum(x[j] for x in mask.values()),ticket['sqdeg'][bins]['primary'],rel_tol=1.e-9)
    whole=180/math.pi/60
    if prod.get('totals'):
        screen=read('wideplan')
        assert prod['plan']==screen['plan'] and prod['unmatched']==0
        group={a['owner_cell']:a for a in screen['sky']}
        with gzip.open(grid,'rt',newline='') as stream:
            registered={int(x['cell']):float(x['registered20']) for x in csv.DictReader(stream)}
        result=[]
        for j in range(43200):
            a,b=mask[j]
            w=group.get(j,{})
            vals={key:int(w.get(key,0)) for key in ('n','b','c','single','visits','revised')}
            result.append(dict(cell=j,ra=j%360+.5,dec=math.degrees(math.asin((j//360+.5)/60.-1)),
                **vals,registered=registered[j],area=a,area40=b,hole=max(0,registered[j]-a),
                density=vals['n']/a if a else None,single_fraction=vals['single']/vals['n'] if vals['n'] else None))
        totals={key:sum(r[key] for r in result) for key in ('n','b','c','single','visits','revised','area','area40','registered','hole')}
        assert all(totals[k]==prod['totals'][k] for k in ('n','b','c','single','visits'))
        return dict(signature=prod['signature'],grid_sha=grid_sha,cell_deg2=whole,
            complete=len(group),whole=totals['registered'],occupied=sum(r['area']>0 for r in result),
            area_with_rows=sum(r['area'] for r in result if r['n']),no_area=sum(r['n'] for r in result if not r['area']),
            partial_mask=sum(r['area']>0 and r['hole']>0 for r in result),totals=totals,cells=result)
    parents={int(row['owner_cell']):row for row in parent['window']}
    result=[]
    order=[]
    for b,batch in enumerate(prod['batches']):
        covered=[c for p in batch['parts'].values() for c in p['cells']]
        assert len(covered)==len(set(covered)) and set(covered)==set(batch['cells'])
        for name,p in batch['parts'].items():
            for field in ('n','b','c','single','visits'):
                assert p[field]==sum(parents[k][field] for k in p['cells']), (name,field)
        for cell in batch['cells']:
            r=parents[cell]
            row={k:int(r[k]) for k in ('n','b','c','single','visits','revised')}
            assert 0<=row['c']<=row['b']<=row['n'] and 0<=row['single']<=row['n']
            a,a40=mask[cell]
            assert 0<=a<=whole+1.e-9
            result.append(dict(cell=cell,batch=b,ra=cell%360+.5,
                 dec=math.degrees(math.asin((cell//360+.5)/60.-1)),**row,
                 area=a,area40=a40,hole=max(0.,whole-a) if a<whole-1.e-9 else 0.,
                 density=row['n']/a if a else None,single_fraction=row['single']/row['n'] if row['n'] else None))
            order.append(cell)
    assert order and len(order)==len(set(order)) and order==parent['order'][:len(order)]
    totals={key:sum(r[key] for r in result) for key in ('n','b','c','single','visits','revised','area','area40','hole')}
    assert totals['n']==prod['n']
    assert abs(totals['area']+totals['hole']-whole*len(order))<1.e-7
    return dict(signature=prod['signature'],grid_sha=grid_sha,cell_deg2=whole,
                complete=len(order),whole=whole*len(order),occupied=sum(r['area']>0 for r in result),
                partial_mask=sum(r['area']>0 and r['hole']>0 for r in result),totals=totals,cells=result)


def evidence():
    prod=read('production')
    geo=area(prod,read('parent'))
    q=read('score')
    g=read('groups')
    assert g['release']==q['release']==prod['signature']
    assert q['n']==prod['n']==q['solved']
    pop=q['population']
    count=dict(zip(pop['columns'],pop['total']))
    assert [count[k] for k in ('A','B','C')]==[geo['totals'][k] for k in ('n','b','c')]
    past=historical(BASE)
    return geo,past,q,g,prod


def flatten(x,path=()):
    """One record per scalar or compact array. No private row keys or paths."""
    if isinstance(x,dict):
        for k,y in x.items():
            yield from flatten(y,path+(str(k),))
    elif isinstance(x,list):
        if any(isinstance(a,(list,dict)) for a in x):
            for i,y in enumerate(x):
                yield from flatten(y,path+(str(i),))
        elif not any(isinstance(a,str) for a in x):
            yield path,x
    elif not isinstance(x,str):
        yield path,x


def csv_rows(path,header,rows):
    with path.open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def profiles(q):
    for k,u in q['summary'].items():
        label,band,*selection=k.split('/')
        for method in ('J','T'):
            if method in u:
                s=u[method]
                assert s['n']==u['n']
                yield [label,band,'/'.join(selection) or 'all',method,s['n'],
                       *s['median'],*s['mean'],*s['nmad'],s['p68'],s['centered'],s['p95'],s['count20'],
                       s['over20'],*s.get('cov1',[None,None]),*s.get('cov2',[None,None]),
                       *s.get('ellipse',[None,None])]


def save(folder):
    folder.mkdir(parents=True,exist_ok=True)
    geo,h,q,g,prod=evidence()
    report=dict(area=geo,history=h,score=q,groups=g,production=prod,split_cov=read('split_cov'))
    for key in ('audit','ledger','cost','pilot','nights'):
        if (BASE/f'v227_{key}.json').is_file():
            report[key]=read(key)
    for key in ('area','history'):
        (folder/f'v227_{key}.json').write_text(json.dumps(report[key],separators=(',',':'),allow_nan=False)+'\n')
    report['area']={k:v for k,v in geo.items() if k!='cells'}
    report['production']={k:v for k,v in prod.items() if k!='batches'}
    csv_rows(folder/'v227_tables.csv',['summary','key','value_or_ordered_components'],
             ([name,'/'.join(path),json.dumps(v,separators=(',',':'),allow_nan=False)]
              for name,d in report.items() for path,v in flatten(d)))
    csv_rows(folder/'v227_cells.csv',list(geo['cells'][0]),(r.values() for r in geo['cells']))
    columns='panel band selection method n median_E median_N mean_E mean_N NMAD_E NMAD_N P68 centered_P68 P95 count20 over20 cov1_E cov1_N cov2_E cov2_N ellipse68 ellipse95'.split()
    csv_rows(folder/'v227_profiles.csv',columns,profiles(q))
    print('Verified',geo['complete'],'owned cells:',geo['totals'])


if __name__=='__main__':
    save(Path(sys.argv[1]) if len(sys.argv)>1 else BASE)
