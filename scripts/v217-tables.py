"""Render paired v2.17 tables from public aggregates. No private files or target fits."""
import argparse
import json
from pathlib import Path

STAGES = {'fresh': '本轮预选', 'new': 'v2.16 复查', 'dev': 'v2.15 开发'}
GROUPS = ('origin', 'early', 'late')
LABELS = {'QSO': 'QSO', 'HLC': 'HLC', 'GPS1+': 'GPS1+', 'held': '留出星系', 'test': 'Gaia 验证星'}
BINS = {'0': '全', '21': '21–22', '22': '22–23', '23': '23–23.5'}


def fmt(x, precision=2, scale=1):
    if isinstance(x, (list, tuple)):
        return ' / '.join(fmt(v, precision, scale) for v in x)
    return '—' if x is None else f'{scale*x:.{precision}f}'


def ci(v, p=2):
    return '—' if not v or None in v else f'[{fmt(v[0],p)}, {fmt(v[1],p)}]'


def interval(rows, j, p=2):
    return ci([x[j] for x in rows], p) if rows else '—'


def table(title, headers, rows):
    rows = list(rows)
    if not rows:
        return []
    heads = headers.split(',')
    assert all(len(row) == len(heads) for row in rows)
    body = [heads, ['---']*len(heads), *rows]
    return ['### '+title, ''] + ['|'+'|'.join(map(str,row))+'|' for row in body] + ['']


def sizes(a):
    return '/'.join(str(a[k]) for k in GROUPS) if a['n'] else '—'


def cohort(data):
    for name, label in LABELS.items():
        if name+'_0' not in data:
            continue
        rows = data[name+'_0']
        g = rows['multi']
        yield [label, rows.get('joint',{}).get('n','—'),rows.get('dual',{}).get('n','—'),
               rows.get('nsc',{}).get('n','—'),g['n'],rows['indep']['n'],sizes(g),
               fmt([g.get('effective',{}).get(k) for k in GROUPS],1) if g['n'] else '—']


def novelty(receipt):
    for name,label in LABELS.items():
        if name not in receipt.get('overlap',{}):
            continue
        counts = receipt['overlap'][name]
        flow = receipt.get('flow',{}).get(name)
        support = '/'.join(str(flow[k]['n']) for k in ('all','fresh','JL')) if flow else '—'
        total = counts['all']
        early,late,neither = [counts[k]['n'] for k in ('early','late','neither')]
        # Both run and night can be new while an exposure is shared.
        both = total['n']-early-late-neither
        strict = counts['both']['n']
        if not 0 <= strict <= min(both,total['exposures_new']):
            raise ValueError('Inconsistent observation overlap for '+name)
        yield [label,support,total['n'],early,late,both,neither,total['exposures_new'],strict]


def main_rows(data, stage):
    for name, label in LABELS.items():
        for bin_id, mag in BINS.items():
            q = data.get(name+'_'+bin_id)
            if not q:
                continue
            for part in ('multi', 'indep') if stage=='fresh' else ('multi',):
                a = q[part]
                if part=='indep' and (not a['n'] or a['n']==q['multi']['n']):
                    continue
                yield label+(' 双端新' if part=='indep' else ''), mag, a


def components(rows):
    for name, mag, a in rows:
        if 'J' not in a:
            yield [name,mag,a['n']]+['—']*9
            continue
        for j,m in enumerate('JLT'):
            z = a[m]
            level = a['level_origin'][j] if 'level_origin' in a else None
            axes = [fmt(z['bias'][k],3)+(' '+interval(level,k,3) if level else '') for k in range(2)]
            yield [name,mag,a['n'],m,*axes,fmt(z['nmad']),fmt([z['p68'],z['p95']]),
                   fmt(z['tail'],2,100), a['n_error'], fmt(z['c1'],1,100),fmt(z['c95'],1,100)]


def comparisons(rows):
    for name,mag,a in rows:
        if 'paired' not in a or mag=='23–23.5' or (mag=='全' and name.startswith(('QSO','HLC','GPS1+'))):
            continue
        for pair in ('JT','LT'):
            z = a['paired'][pair]
            boot = [a.get('ci_'+k,{}).get(pair) for k in GROUPS]
            yield [name,mag,'T−'+pair[0],sizes(a),fmt(a['shift'][pair],3),fmt(z[2]),
                   *[interval(c,2) for c in boot],fmt(z[3]),fmt(z[4:6])]


def safeguards(rows):
    for name,mag,a in rows:
        if 'ci_origin' not in a or mag not in ('21–22','22–23'):
            continue
        q = [a.get('ci_'+k,{}).get('JT') for k in GROUPS]
        z = a['paired']['JT']

        def upper(indices, p=2):
            if not all(q):
                return '—'
            vals = [[c[1][i] for c in q] for i in indices]
            return fmt([max(v) if None not in v else None for v in vals],p)

        yield [name,mag,fmt(z[:2],3),upper((0,1),3),upper((2,)),upper((3,)),
               upper((4,5)),upper((6,7),3) if name.startswith('QSO') else '—']


def angular(sky):
    names = ('QQ','Qgal','QGaia','gal','Gaia','HLC','GPS1+','Q21','Q22','Q23')
    for tag in names:
        z = sky['pairs'].get(tag)
        if not z or not z['possible'] or not z['n'][-1]:
            continue
        e = [z['errors'][k] for k in GROUPS]
        yield [tag,z['n'][-1],fmt([k['main']['groups'] for k in e],0),
               fmt([k['main']['effective'] for k in e],1),fmt(z['raw'][-1]),
               fmt(z['centered'][-1]),fmt(z['shuffle_centered'][-1]),
               fmt([z['same_early'][-1],z['same_late'][-1]],1,100)]


def retention(sky):
    for tag in ('QQ','Qgal','QGaia','gal','HLC','GPS1+'):
        z=sky['pairs'].get(tag)
        if not z or not z['possible'] or not z['n'][-1]:
            continue
        e = [z['errors'][k] for k in GROUPS]
        md = [k['midpoint'] for k in e]
        yield [tag,fmt(md[0]['estimate'],3),*[ci(t['ci'],3) for t in md],
               *[ci(t['main']['abs_delta'][2]) for t in e]]


def stage_tables(root, stage):
    def load(kind):
        q=json.loads((root/f'v217_{kind}_{stage}.json').read_text())
        if q['stage']!=stage or ''.join(q.get('modes', q.get('methods',[])))!='JLT':
            raise ValueError('Mismatched sample or reference order')
        return q
    score, sky = load('metrics'), load('spatial')
    if sky['primary']!=[.05,.5]:
        raise ValueError('Primary angles changed')
    data=score['metrics']
    rows=list(main_rows(data,stage))
    refs = [f'[{label}](../results/summary/v217_{k}_{stage}.json)' for k,label in
            [('metrics','同源汇总'),('spatial','空间汇总')]]
    fit = root/f'v217_{stage}_fit.json'
    overlap = []
    if fit.is_file():
        receipt = json.loads(fit.read_text())
        if receipt.get('inputs',{}).get('stage',stage) != stage:
            raise ValueError('Mismatched fit stage')
        refs.append(f'[拟合回执](../results/summary/{fit.name})')
        overlap = table('观测组与历史样本的重叠',
                '样本,候选/身份去重/完整支持,联合 N,仅 run 新,仅夜新,run 和夜均新,两端均有旧,曝光全新,严格双端新',
                novelty(receipt))
        if overlap:
            overlap += ['前三个计数在限定模式之前。重叠按联合源计，含双历元。run 与夜的四列互斥，均按该端全部观测判断。曝光全新和严格双端新另计。历史区域沿用当时的对照集。','']
    lines=['## '+STAGES[stage],'',' · '.join(refs),'']+overlap
    lines+=table('支持与观测独立性','样本,联合,其中双历元,NSC-only,主样本,其中双端新,块/早/晚,等效组数',cohort(data))
    lines+=table('同一批源的自行与误差覆盖',
                 '样本,r,N,方法,东向中位,北向中位,NMAD,P68 / P95,尾率 %,误差 N,1σ 覆盖率,95% 区间覆盖率',components(rows))
    lines+=table('配对变化与 P68 区间',
                 '样本,r,对照,块/早/晚,逐源差中位,ΔP68 %,按块,按早,按晚,Δ尾率 pp,Δ覆盖偏离 pp',
                 comparisons(rows))
    lines+=table('主档 T 相对 J 的变化与三种分组中最大的 95% 区间上限',
                 '样本,r,Δ绝对偏差,Δ绝对偏差上限,ΔP68 上限 %,Δ尾率上限 pp,Δ覆盖偏离上限 pp,T 的绝对零点上限',
                 safeguards(rows))
    lines+=table('主尺度原始与去均值角相关',
                 '源对,入计对数,块/早/晚,等效组数,原始 J/L/T,去均值 J/L/T,置乱 J/L/T,共享早/晚 %',
                 angular(sky))
    lines+=table('保留一半改善的检验与绝对相关变化',
                 '源对,D,D 按块,D 按早,D 按晚,Δ绝对按块,Δ绝对按早,Δ绝对按晚',retention(sky))
    return lines


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('results/summary'))
    p.add_argument('--output',type=Path,default=Path('reports/v217_science_tables.md'))
    p.add_argument('--stage',choices=STAGES,nargs='+',default=list(STAGES))
    args=p.parse_args()
    lines=['# v2.17 共同轨迹的科学验收表','',
           '[预设判据](../docs/protocol_v217.md) · J 为生产解，L 为原局部星系网，T 为以 J 为基准的局部修正。历史区域仅复查。','',
           '- 星等为主表观测 r，各档左闭右开。主样本要求三方案支持相同完整成员，采用主区联合多历元。留出星系要求两巡天、跨度至少一年。联合列含双历元。双端新要求所有 SDSS run、NSC 曝光和夜均未与此前对照共用，仍沿用上游标定。子集与总体不可相加。',
           '- 自行单位 mas/yr，双轴按东、北列出。QSO 和留出星系对零，Gaia 对传播参照，HLC、GPS1+ 为本表减外表。P68 和 P95 是矢量模长分位数，尾率为模长超过 20 的比例。覆盖率以百分数给出，只用各方案两轴误差均有效的源，HLC 与 GPS1+ 加入外表误差。1σ 覆盖偏离为与 68.27% 的绝对差，pp 表示百分点。',
           '- 块、早、晚分指来源块、代表早扫描、末夜。自行中位数旁括号是按块重采样的 95% 区间。配对变化逐组同步重抽，ΔP68 为 100 × (T / 对照 − 1)，正数表示误差增大。重采样 240 次。单元不足 10 源仅计数，单维不足五组时不报该维区间。三维上限取三个区间上端的最大值，不作联合置信区间。横线表示不适用、无支持或未计算。',
           '- 主尺度为 0.05° ≤ θ < 0.5°，相关单位 (mas/yr)²。QQ、Qgal、QGaia 用 21–23 等 QSO 分别与自身、留出星系、Gaia 验证星配对。等效组数按各组源数或触及配对数的总和平方除以各组计数平方和。置乱列来自去均值后置乱的样本。D = C(T) − [C(J) + C(L)] / 2，Δ绝对为 T 对 J 的相关绝对值之差，区间用配对删组。只有基线为正、L 确有收益、各维 D 的 95% 上界均小于零且绝对相关下降，才支持保留至少一半收益。','']
    for stage in args.stage:
        lines+=stage_tables(args.root,stage)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text('\n'.join(lines).strip()+'\n')


if __name__=='__main__':
    main()
