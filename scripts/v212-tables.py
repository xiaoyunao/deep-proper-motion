"""Render the paired, fixed-identity production readout. Run from the repository root."""
import gzip
import hashlib
import json
from pathlib import Path

ROOT=Path('results/summary')

def raw(key):
    p=ROOT/f'v212_{key}.json'
    return p.read_bytes() if p.exists() else gzip.decompress(p.with_suffix('.json.gz').read_bytes())

def read(key):
    return json.loads(raw(key))

def axis(x):
    return ' / '.join(f'{a:+.3f}' for a in x)

def pct(x):
    return ' / '.join(f'{a:.2%}' for a in x)

def label(i):
    return f'{int(i)}–{min(23.5,int(i)+1)}'

def table(lines,head,rows):
    lines.extend(['','|'+head+'|','|'+'---|'*(1+head.count('|'))])
    for row in rows:
        lines.append('|'+'|'.join(map(str,row))+'|')
    lines.append('')

def effects(rows):
    for tag,h in rows:
        if 'colour' not in h:continue
        yield [tag,f"{h['n']:,}",*(axis(x) for term in ['colour','magnitude'] for x in h[term])]

def generate():
    rel=read('release')
    assert read('directions_final')['reference']==rel['inputs']['production/reference.json']
    assert read('adoption')['lock']==rel['inputs']['lock.json']
    assert read('applied')['states']==rel['inputs']['production/private_state_manifest.json']
    assert read('reference')['adoption']==rel['inputs']['adoption.json']
    assert rel['bad']==0 and rel['adopted']=='J'
    for path,signature in rel['inputs'].items():
        if 'private' not in path:
            assert hashlib.sha256(raw(Path(path).stem)).hexdigest()==signature,path
    q=read('pairs')
    proof=q['confirmation']
    p=proof['registered_field']
    assert p['field_n']==read('endpoint')['field_n']
    lines=['# v2.12　正式主表同源统计','',
       '从已核对版本与 SHA 的聚合表生成。J 为正式重拟合，C0 为更新前同一对象。自行单位 mas/yr，双轴顺序东 / 北。P68 为相对零或外部值的二维差模第 68 百分位，不扣中位。尾部为差模严格大于 20 mas/yr 的比例。星等左闭右开。',
       '', '## 适用域与直接项','',
       '实际直接项计数要求至少一次有效使用该项，列间有交集。组响应通过参考架传播。参照角色按真实身份，不能从响应分支反推。']
    state=read('summary')
    sums=read('applied')['rows']
    assert state['finite']==sum(h['n'] for h in sums)==rel['finite']
    modes=sorted(state['by_mode'])
    def counts(tag,z):
        return [tag]+[f"{int(sum(h[k] for h in z)):,}" for k in ['n','eligible_band','direct_k','direct_l','direct_m','training','held']]+[f"{sum(h['n'] for h in z if h['mag']==-1):,}"]
    table(lines,'模式或区域|有限 PM|有核心带|k|L|M|训练|留出|缺 r',
       [counts(m,[r for r in sums if r['mode']==m]) for m in modes]+[counts('全体',sums),counts('主区联合',[r for r in sums if r['mode'].startswith('joint') and r['zone']==3])])
    lines+=['## 锁定 QSO 的正式回读','',
       '保持初次确认时的光谱参考星等与入组条件。单侧界和分组重权见 [pairs](../results/summary/v212_pairs.json) 中的 confirmation.registered_field。']
    rows=[]
    for k,v in proof['frozen']['by_mag'].items():
        for t,j in [('C0','base'),('J','trial')]:
            a=v[j]
            rows.append([label(k),t,f"{a['n']:,}",axis(a['median']),axis(a['nmad']),f"{a['p68']:.3f}",f"{a['tail']:.3%}",pct(a['coverage'])])
    table(lines,'r|校准|N|中位|NMAD|P68|尾部|轴向 1σ 覆盖',rows)
    lines+=['## 严格共同光谱 QSO','',
        '改按主表观测 r。Xiao2025 仅限实际联合使用两巡天、J2015.5 进入主区、PM_SOURCE=DESI。NSC DR2 使用登记区内的配对，含扫描区外，分别列出模式。不同外部比较不能混用分母。改善为 100 × (1 − J 的 P68 / 外部 P68)。原始尾部的计数及 Wilson 区间见 pairs.rows，未计跨源相关性。']
    rows=[]
    for h in q['rows']:
        if h['mag']<21:continue
        a,b,c=h['ours'],h['before'],h['external']
        if 'radial_p68' not in c:continue
        assert a['n']==b['n']==c['n']
        if h['comparison']=='xiao':assert h['mode'].startswith('joint')
        rows.append([h['comparison'],h['mode'],label(h['mag']),f"{a['n']:,}",
            *[f"{z['radial_p68']:.3f}" for z in [b,a,c]],f"{1-a['radial_p68']/c['radial_p68']:+.2%}",
            axis(a['median']),axis(c['median']),axis(a['nmad']),axis(c['nmad']),pct([a['tail']['rate'],c['tail']['rate']])])
    table(lines,'对照|模式|r|N|C0|J|外部|改善|J 中位|外部中位|J NMAD|外部 NMAD|尾部 J / 外部',rows)
    lines+=['## 暗恒星的交叉一致性','',
       '外部 r 选样。位置为既有唯一配对，平移为错位负对照，矢量要求位置命中且差模不大于 max(10 mas/yr, 外部速度的 15%)。前三个比率均以各外部母样本为分母。后续列限主区实际联合源，覆盖按可计算的双边误差，ρ 表示假设的两目录误差相关系数。']
    stars=read('stellar')
    rows=[]
    for cat,groups in stars.items():
        for h in groups:
            u=h['all_parent']
            a=h['adopted']
            b=h['base']
            e=h['main_errors']
            r=[cat,label(h['mag']),f"{u['parent']:,}"]+[f"{u[k]['rate']:.3%}" if u[k].get('rate') is not None else '—' for k in ('position','shifted','vector')]+[f"{h['main_n']:,}"]
            if 'radial_p68' not in a:
                rows.append(r+['—']*9)
                continue
            rows.append(r+[f"{b['radial_p68']:.3f}",f"{a['radial_p68']:.3f}",axis(a['median']),axis(a['nmad']),
                f"{a['tail']['rate']:.3%}",f"{e['errors']:,}"]+([pct(item['axes_1sigma']) for item in e['rho_sensitivity']] if e['errors'] else ['—']*3))
    table(lines,'外部|r|母样本|位置|平移|矢量|主区联合|P68 C0|P68 J|J 中位|J NMAD|尾部 J|误差 N|ρ=0|0.25|0.5',rows)
    lines+=['## 条件趋势','',
        '在同一对象上，去掉天区与整星等子组的均值，同时回归 g−i 和 r，对每轴自行或差截在 ±20 mas/yr。单位 mas/yr/mag。列出联合确认、登记区光谱对象与主区联合暗恒星，分别用主表或外部配对的 r 作解释量。分层 N<60 不估斜率。']
    data=[('确认 '+label(k),v['trends']) for k,v in proof['frozen']['by_mag'].items()]
    data+=[(v['mode']+' '+label(v['mag']),v['trends']) for v in q['by_mode']]
    data+=[(cat+' '+label(v['mag']),v['trends']) for cat,vs in stars.items() for v in vs]
    table(lines,'对象|N|颜色 C0|颜色 J|星等 C0|星等 J',effects(data))
    Path('reports/v212_science_tables.md').write_text('\n'.join(lines).rstrip()+'\n')

    changes=dict(anchor='7ba537d092a02711da6ef7eaeec86cfd84dcef5e',release=hashlib.sha256(raw('release')).hexdigest(),
        model=rel['inputs']['lock.json'],reference=rel['inputs']['production/reference.json'],
        fixed_identity_counts={k:rel[k] for k in ('rows','finite','motion')},
        position_zone_changes=read('applied')['crossings'],application=state['application'],
        paired_field=dict(trial=read('endpoint')['field'],production=p['field'],upper_change=p['upper'][0],
                          cell_members=p['field_n']),xiao_joint_multi_epoch=[],science_panels={})
    for h in q['rows']:
        if h['comparison']=='xiao' and h['mode']=='joint_multi_epoch' and h['mag']>=21:
            x=[h[tag]['radial_p68'] for tag in ('before','ours','external')]
            changes['xiao_joint_multi_epoch'].append(dict(r=label(h['mag']),n=h['ours']['n'],
                p68_C0_J_Xiao=x,relative_reduction_J_vs_Xiao=1-x[1]/x[2]))
    figures=Path('figures/v212_production')
    for f in sorted(figures.glob('*.pdf')):
        assert f.read_bytes().startswith(b'%PDF') and f.with_suffix('.png').read_bytes().startswith(b'\x89PNG')
        changes['science_panels'][f.stem]={x:hashlib.sha256(f.with_suffix('.'+x).read_bytes()).hexdigest() for x in ('pdf','png')}
    assert len(changes['science_panels'])==14 and len(changes['xiao_joint_multi_epoch'])==3
    (ROOT/'v212_changes.json').write_text(json.dumps(changes,indent=2,ensure_ascii=False)+'\n')

if __name__=='__main__':
    generate()
