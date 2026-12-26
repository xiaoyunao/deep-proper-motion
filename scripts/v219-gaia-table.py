"""Check P2c accounting, SHA bindings and render the aggregate science tables."""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np


def fmt(v):
    if isinstance(v, (list,tuple)):
        return ' / '.join(fmt(x) for x in v)
    return f'{v:.4f}' if v is not None else '—'


def interval(a):
    return '—' if not a else f'[{a[0]:.3f}, {a[1]:.3f}]'


def report(path):
    d=json.loads(path.read_text())
    assert d['code']==hashlib.sha256(Path('src/deep_pm/stellar_gaia_v219.py').read_bytes()).hexdigest()
    tags=['dev','new','fresh','extra']
    cols=['nsc_exposure_night','nsc_exposure_same_night','nsc_night']
    print('## 四批星对复核')
    print()
    print('各列为块均值的中位数，括号内为覆盖的来源块数。位置点积单位均为 mas²。分相机时不足 10 对或 5 块仅列计数。')
    print()
    print('| 样本 | 同曝光 − 异夜 | 同曝光 − 同夜异曝光 | 同夜异曝光 − 异夜 | 同曝光 − 异夜的块均值 | 每次去掉一块后的均值范围 |')
    print('|---|---:|---:|---:|---:|---:|')
    for name in tags:
        control=json.loads((path.parent/f'v218_pairs_{name}.json').read_text())
        hist=d['historic'][name]['contrasts']
        a=hist[cols[0]]['all']
        v=[hist[k]['all'] for k in cols]
        for k,x in zip(cols,v):
            r=control['comparisons'][k]['primary']
            assert x['pairs']==r['pair_filters']
            np.testing.assert_allclose([x['mean'],x['median']],[r['mean'][-1],r['median'][-1]])
        row=' | '.join(f"{x['median']:.2f} ({x['n']})" for x in v)
        print(f"| {name} | {row} | {a['mean']:.2f} | {interval(a['leave_one_mean'])} |")
    print()
    print('| 样本 | 仪器 | 来源块 | 星对 × 通带 | 同曝光 − 异夜中位数 | 均值 | 块均值极差区间 |')
    print('|---|---|---:|---:|---:|---:|---:|')
    for name in tags:
        v=d['historic'][name]['contrasts'][cols[0]]['by_camera']
        for cam,a in v.items():
            if 'mean' not in a:
                print(f"| {name} | {cam} | {a['n']} | {a['pairs']:,} | — | — | — |")
                continue
            print(f"| {name} | {cam} | {a['n']} | {a['pairs']:,} | {a['median']:.2f} | {a['mean']:.2f} | {interval(a.get('range'))} |")
    print()
    print('## 固定留出与统计支持')
    print()
    print('| 样本 | 原 Gaia 轨迹 | 新曝光有留片 / 实试 / 获支持 | 支持曝光的中位可选锚数 | 有效夜 | 留片实测 / 回退位置 | 受影响轨迹 / 块 | 星系位置支持 | 加权漂移上界 (mas) |')
    print('|---|---:|---:|---:|---:|---:|---:|---:|---:|')
    stages=[k for k in ('fresh','extra') if d[k].get('support',0)]
    for k in stages:
        v=d[k]
        assert v['visits']==v['support']+v['fallback'] and v['corrected']==v['pm']['n']
        print(f"| {k} | {v['sources']:,} | {v['eligible_groups']} / {v['attempted']} / {v['accepted']} | "
              f"{v['median_anchors']:.1f} | {v['nights']} | {v['support']:,} / {v['fallback']:,} | "
              f"{v['corrected']:,} / {v['tiles']} | {int(v['reference_visits']):,} | {v['max_drift_mas']:.2e} |")
    print()
    print('两批满足最低锚数的曝光均未触及 384 上限。回退含局部锚数或参考支持不足的位置。每批只在真正受影响的轨迹上对比自行。以下按 J / T / T 加差分 / T 加置换差分的顺序列出绝对二维 P68。')
    print()
    print('| 样本 | 物理量 | J / T / 加差分 / 置换 | 差分减 T | 按来源块重抽 95% | 按夜重抽 95% | 按夜重抽置换减 T 的 95% |')
    print('|---|---|---:|---:|---:|---:|---:|')
    for k in stages:
        for label,key,night in [('位置 (mas)','position','night'),('自行 (mas/yr)','pm','peak_night')]:
            v=d[k][key]
            z=[r[2] for r in v['radial_quantiles']]
            def ci(p,i=0):
                a=v['paired'][p]
                return f"{interval(a.get('added_permuted_ci',[None,None])[i])} ({a['groups']})"
            print(f"| {k} | {label} | {fmt(z)} | {z[2]-z[1]:+.4f} | {ci('origin')} | {ci(night)} | {ci(night,1)} |")
        print(f"| {k} | 块平均自行 (mas/yr) | {fmt(v['means']['radial_p68'])} | — | — | — | — |")
    print()
    print('## 条件误差与注入')
    print()
    print('各量均按东 / 北排列。RMS 指条件标准误差的均方根。锚项单列，因与原 T 有共享列，不能再次按平方相加。')
    print()
    print('| 样本 | 物理量 | T RMS | 加差分 RMS | 锚预测项 RMS | T 的 1σ 覆盖 | 加差分的 1σ 覆盖 |')
    print('|---|---|---:|---:|---:|---:|---:|')
    for k in stages:
        for label,item in [('位置 (mas)',d[k]['position']),('自行 (mas/yr)',d[k]['pm']),('块平均 (mas/yr)',d[k]['pm']['means'])]:
            a,b=[item['errors'][n] for n in ('T','added')]
            print(f"| {k} | {label} | {fmt(a['rms_se'])} | {fmt(b['rms_se'])} | {fmt(b['anchor_rms'])} | {fmt(a['coverage'])} | {fmt(b['coverage'])} |")
    print()
    print('| 样本 | 东向整体斜率 [95%] | 北向梯度斜率 [95%] | 东向偏差 / 北向截距 (mas/yr) | 单星注入误差 P95 (mas/yr) |')
    print('|---|---:|---:|---:|---:|')
    for k in stages:
        inj=d[k]['pm']['injection']
        a=inj['response_bias']
        ci=inj.get('ci',[None]*4)
        def slope(i):
            it=ci[i]
            return f'{a[i]:.7f}'+(f' [{it[0]:.7f}, {it[1]:.7f}]' if it else ' —')
        print(f"| {k} | {slope(0)} | {slope(1)} | {a[2]:.3e} / {a[3]:.3e} | "+' / '.join(f'{x:.3e}' for x in inj['absolute_difference'][2])+' |')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=Path('results/summary/v219_gaia.json'))
    report(parser.parse_args().source)
