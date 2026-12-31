"""Read-only baseline checks for v2.30. Python >=3.9, no network or external packages.
Usage: python3 -B check_v230.py REPO [--sky RESULTS_DIRECTORY]
The optional sky directory contains pair/, qso/ and galaxy/ subdirectories plus paired_gain32.csv.gz.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip,hashlib,math,json,argparse
HERE=Path(__file__).resolve().parent

def check(val,msg):
    if not val: raise ValueError(str(msg))

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(path):
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)

def baseline(repo):
    for line in (HERE/'baseline.sha256').read_text().splitlines():
        sha,name=line.split()
        check(digest(repo/name)==sha, 'Check base revision of '+name)
    old=repo/'results/summary/v228'
    new=repo/'results/plot_data/v229'
    grid={r['tile']:(float(r['dec']),float(r['b'])) for r in rows(HERE/'ring8_centres.csv')}
    check(len(grid)==768,'RING8 grid')
    groups=defaultdict(Counter)
    cells=Counter()
    for r in rows(new/'01_attrition_spatial.csv.gz'):
        if r['by']!='tile': continue
        tile=r['value'];band=int(r['band'])
        if tile=='low_support': zone='merged'
        else:
            dec,b=grid[tile]
            zone='S' if b<0 else ('H' if dec>=35 else 'L')
        a=groups[band,zone]
        n=int(r['n']); delta=int(r['tok'])-int(r['xok'])
        for k in ('n','xok','tok','X','T','delta_ok'): a[k]+=int(r[k])
        a[r['quad']]+=n
        a['net']+=delta
        a['common' if r['quad']=='both' else 'exclusive']+=delta
        if zone=='H' and band==22: cells[tile]+=delta
    for b,expected in [(21,(923519,30871)),(22,(795854,-52058)),(23,(141848,-18789))]:
        h=[groups[b,g] for g in ('H','L','S','merged')]
        check(tuple(sum(t[k] for t in h) for k in ['n','net'])==expected,('external sample',b))
        for t in h:
            check(t['n']==sum(t[k] for k in ('both','onlyX','onlyT','none')),('quad',b))
            check(t['net']==t['common']+t['exclusive']==t['tok']-t['xok'],('yield',b))
    check(len(cells)==80 and max(cells.values())<0,'High-declination footprint')
    h=groups[22,'H']
    keys='n X T xok tok both onlyX onlyT none common exclusive net delta_ok'.split()
    check([h[k] for k in keys]==[217800,168731,98479,150751,91730,94936,73795,3543,45526,573,-59594,-59021,162],dict(h))
    def d(k):
        def contrast(b):return sum(s*groups[b,j][k]/groups[b,j]['n'] for j,s in [('H',1),('L',-1)])
        return 100*(contrast(22)-contrast(21))
    check(abs(d('net')+24.58857)<.0001,d('net'))
    check(abs(d('common')+d('exclusive')-d('net'))<1e-9,'Paired contrast')
    print('P1 paired regional contrasts, pp', {k:round(d(k),6) for k in ['net','common','exclusive']})
    print('P1 H, L, S, merged, net N', [groups[22,k]['net'] for k in ['H','L','S','merged']])
    tab=json.loads((old/'paired_main.json').read_bytes())['rows']
    maps={}
    for b,n,nc,nm in [('21',840852,3884,840320),('22',505907,3787,505216)]:
        m=tab[b]['map_paired']['32']
        out={int(x[0]):dict(zip(m['columns'],x)) for x in m['values']}
        check(len(out)==nc and sum(v['n'] for v in out.values())==nm and tab[b]['paired']['n']==n,b)
        improved=sum(math.hypot(v['X_E'],v['X_N'])>math.hypot(v['T_E'],v['T_N']) for v in out.values())
        check(improved=={'21':2596,'22':2302}[b],('ZP gains',b))
        maps[b]=out
        print('P0 r',b,'mapped cells, QSO, 2D gain count',nc,nm,improved)
    gates={(r['cluster'],r['layer']) for r in rows(new/'04_clusters_gates.csv') if int(r['passed'])}
    passed=Counter(k for _,k in gates)
    check(passed==Counter(native=13,common=7,point=10),passed)
    m={(r['cluster'],r['layer'],r['variant']):r for r in rows(new/'04_clusters_motion.csv')}
    for name,layer,before,after in [('NGC 4147','native',3.001,3.294),('NGC 5466','common',.064,1.569),
            ('NGC 6205','native',1.029,1.802),('NGC 6341','point',1.445,4.068)]:
        check((name,layer) in gates,name)
        for role,target in [('target',before),('net',after)]:
            check(abs(float(m[name,layer,role]['T_norm'])-target)<.0006,(name,role))
    v=[r for r in rows(new/'06_field_errors.csv') if r['pop']=='Gaia']
    check(len(v)==221 and sum(int(r['n']) for r in v)==42534,'Gaia')
    check([sum(float(r[k+'_inside'+q]) for r in v) for k in ['base','plus'] for q in ['68','95']]==[57,118,156,206],'Gaia coverage')
    print('P2 verified',dict(passed),'Gaia fields',len(v))
    return maps

def skycheck(repo,path,maps):
    ref={(r['band'],int(r['cell'])):r for r in rows(repo/'results/plot_data/v229/03_geometry_sky_selection.csv.gz') if r['layer']=='all'}
    for tag,pop,key in [('pair',None,None),('qso','QSO','spec'),('galaxy','galaxy','strict_held')]:
        stem='sky32_pm' if pop else 'paired_sky32_pm'
        base=path/tag
        file=base/(stem+'.csv.gz')
        meta=json.loads((base/(stem+'.json')).read_bytes())
        check(digest(file)==meta['data_sha256'],file)
        methods=[pop] if pop else ['X','T']
        table={}
        for r in rows(file):
            b,m,i=r['band'],r['pop' if pop else 'method'],int(r['cell'])
            n=int(r['n'])
            check(m in methods and 0<=i<12288 and n>=10 and (b,i,m) not in table, (b,i,m))
            table[b,i,m]=r
            for axis in 'EN':
                for k in ('median','std','nmad'):
                    x=float(r[k+axis]);check(math.isfinite(x) and (k=='median' or x>=0), (tag,b,k,axis,i))
                for prefix in (['clip_'] if pop else ['clip_','joint_']):
                    z=r[prefix+'n'+axis]
                    if z:
                        count=float(z)
                        check(count.is_integer() and 10<=count<=n and math.isfinite(float(r[prefix+'median'+axis])) and
                              0<=float(r[prefix+'std'+axis])<math.inf,(tag,b,prefix,i))
                    else:
                        check(not r[prefix+'median'+axis] and not r[prefix+'std'+axis], (tag,'mask',i))
        expected={'all','16_21p5','21','22'}
        if not pop: expected.add('21_23')
        for m in methods:
            check({b for b,i,j in table if m==j}==expected,('bands',m))
        if pop:
            counts={int(r['cell']):int(float(r[key])) for r in rows(repo/'results/summary/v228/census/sky32.csv.gz') if r[key] and float(r[key])>=10}
            check({i:int(r['n']) for (b,i,j),r in table.items() if b=='all'}==counts,tag)
        else:
            x={(b,i) for b,i,m in table if m=='X'}
            check(x=={(b,i) for b,i,m in table if m=='T'},'paired keys')
            for b,i in x:
                for k in ['n','joint_nE','joint_nN']:
                    check(table[b,i,'X'][k]==table[b,i,'T'][k],(k,b,i))
            seen=set()
            for r in rows(path/'paired_gain32.csv.gz'):
                b,i=r['band'],int(r['cell'])
                check((b,i) in x and (b,i) not in seen,('gain key',b,i))
                seen.add((b,i))
                old,new=table[b,i,'X'],table[b,i,'T']
                check(int(r['n'])==int(old['n']),('gain n',b,i))
                def same(col,val):
                    check(math.isclose(float(r[col]),val,abs_tol=1.e-8,rel_tol=1.e-9),(col,b,i))
                mag=lambda v: math.hypot(float(v['medianE']),float(v['medianN']))
                same('G2',mag(old)-mag(new))
                for k in 'EN':
                    sx,st=float(old['median'+k]),float(new['median'+k])
                    same('Gm_'+k,abs(sx)-abs(st))
                    same('TminusX_'+k,st-sx)
                    for metric,name in [('std','Gsigma'),('nmad','GNMAD'),('joint_std','Gjoint')]:
                        a,t=old[metric+k],new[metric+k]
                        if a:
                            same(name+'_'+k,float(a)-float(t))
                        pct=name+'_pct_'+k
                        if a and float(a)>0:
                            same(pct,100*(float(a)-float(t))/float(a))
                        else:
                            check(r[pct]=='',('masked gain',b,i))
            check(seen==x,'incomplete gain table')
            print('gain rows verified',len(seen))

        if tag!='galaxy':
            for b in ['21','22']:
                for m in methods:
                    cells={i:r for (a,i,t),r in table.items() if a==b and m==t}
                    exp=maps[b] if not pop else {i:r for (a,i),r in ref.items() if a==b}
                    check(cells.keys()==exp.keys(),('cells',tag,b))
                    for i,r in cells.items():
                        check(int(r['n'])==int(exp[i]['n']),('counts',b,i))
                        for axis in 'EN':
                            target=float(exp[i][axis if pop else m+'_'+axis])
                            check(abs(float(r['median'+axis])-target)<1.e-7,('medians',b,i))
        print(tag,'verified rows',len(table))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('repo',type=Path)
    p.add_argument('--sky',type=Path)
    args=p.parse_args()
    maps=baseline(args.repo)
    if args.sky: skycheck(args.repo,args.sky,maps)

