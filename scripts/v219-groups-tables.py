"""Render P2 numerical tables from the public, de-identified source JSONs."""
import json
from pathlib import Path
import numpy as np

ROOT=Path('results/summary')
STAGES=('dev','new','fresh','extra','seal','both')
GROUPS=('origin','early','late')
AP='circle_0.210_10'
CUT='<!-- tables_v219 -->'


def num(x,d=3):
    return '—' if x is None else f'{x:.{d}f}'.replace('-','−')


def seq(x,d=3):
    return ' / '.join(num(z,d) for z in x)


def records(d):
    return [k for k in STAGES if k in d]


def groupci(g):
    return ' / '.join(ci(g[k]['delta'][-1]) if g[k].get('delta') else '—' for k in GROUPS)


def ci(pair):
    if pair is None or None in pair:
        return '—'
    return '['+', '.join(num(p) for p in pair)+']'


def tables(d,c):
    fields=[]
    emit=fields.append
    emit('## 四、配对结果详表\n')
    emit('角相关和孔径结果分批列出。dev、new、fresh、extra 四批都已披露，不能再当作独立验收。seal 仅指本次新登记批，是否具有双端独立观测另看[隔离清单](../results/summary/v219_isolation.json)。空值表示未达到统计支持。')
    emit('both 单列新批中两端实测组均独立的轨迹，包含于 seal，不累加。')
    emit('\n### 主尺度空间相关\n')
    emit('QQ 和 Qgal 分别为 QSO 自相关与 QSO × 留出星系。raw 和 centered 分列保留绝对零点和去掉类别总体均值后的结果。旧三批的数值顺序为 J / L / T，其他为 J / T。相关量和区间单位均为 (mas/yr)²。人数按实际参与主尺度配对计。')
    emit('\n| 批 | 类别 | 人数 | 对数 | raw | centered |')
    emit('|---|---|---|---:|---|---|')
    rows=[]
    for name in records(d):
        s=d[name]
        for key,val in s['pairs'].items():
            row=f'| [{name}](../results/summary/v219_groups_{name}.json) | {key}'
            if name=='both':
                row=row.replace('v219_groups_both.json','v219_terminal.json')
            emit(f"{row} | {seq(val['objects_main'],0)} | {val['n'][-1]:,} | {seq(val['raw'][-1])} | {seq(val['centered'][-1])} |")
            rows.append((name,key,val))
    emit('\n下表按来源块 / 早扫描 / 末夜。区间上端基于配对删组，半收益项为 T 减去 J 和 L 的中点。')
    emit('\n| 批 | 类别 | 组数 | 有效组数 | 绝对相关变化 95% 上端 | 半收益项 95% 上端 |')
    emit('|---|---|---|---|---|---|')
    for name,key,q in rows:
        e=[q['errors'][a] for a in GROUPS]
        n=seq([x['main']['groups'] for x in e],0)
        eff=seq([x['main']['effective'] for x in e],1)
        up=seq([x['main'].get('abs_delta',[[None,None]])[-1][1] for x in e])
        mid=seq([x['midpoint']['ci'][1] for x in e]) if 'midpoint' in e[0] else '—'
        emit(f'| {name} | {key} | {n} | {eff} | {up} | {mid} |')
    emit('\n### 短程、长程及边界对照\n')
    emit('短程取 0–0.05°，长程取 5–10°。边缘列为分量 0 对应类别（QQ 用 QSO、Qgal 用留出星系）的 T 自行边缘减内部中位差和 T−J 改变量边缘减内部中位差，单位 mas/yr。长程区间为删来源块 95%。')
    emit('\n| 批 | 类别 | 短程 J → T | 长程 J → T | 长程 T 区间 | 边缘 / 总数 | T (东、北) | T−J (东、北) |')
    emit('|---|---|---|---|---|---|---|---|')
    for name,key,q in rows:
        s=d[name]['components']['QSO' if key=='QQ' else 'held']['0']
        limits=q['errors']['origin']['bins']['ci'][-1][-1]
        def transition(j):
            return ' → '.join(num(q['raw'][j][m]) for m in (0,-1))
        rim=s.get('edge_minus_inner',[[None,None]])[-1]
        change=s.get('edge_delta_minus_inner_delta',[None,None])
        emit(f"| {name} | {key} | {transition(0)} | {transition(-2)} | {ci(limits)} | "
             f"{s.get('edge_n','—')} / {s['n']} | {seq(rim)} | {seq(change)} |")
    emit('\n### 代表性场均值\n')
    emit('半径 0.21°，每场 10 个。组数按来源块 / 早扫描 / 末夜。J → T 均指保留绝对平移的二维 RMS，单位 mas/yr。')
    emit('\n| 批 | 类别 | 场数 | 外接圆重叠对数上限 | 组数 | J → T | 变化的三种 95% 区间 |')
    emit('|---|---|---:|---:|---|---|---|')
    rows=[]
    for name in records(d):
        for kind,a in d[name]['apertures'].items():
            if AP not in a:
                continue
            u=a[AP]
            rows.append((name,kind,u))
            ng=seq([u['errors'][k]['groups'] for k in GROUPS],0)
            emit(f"| {name} | {kind} | {u['fields']} | {u['overlap_upper_pairs']} | {ng} | "
                 f"{num(u['rms'][0])} → {num(u['rms'][-1])} | {groupci(u['errors'])} |")
    emit('\n每格给 J 和 T 的全场等权平均偏差、场间逐轴标准差和场均矢量的逐轴绝对值均值，单位 mas/yr。原点为零，未将每场重新定心。')
    emit('\n| 批 | 类别 | J 偏差 | T 偏差 | J 场间 | T 场间 | J 绝对 | T 绝对 |')
    emit('|---|---|---|---|---|---|---|---|')
    for name,kind,u in rows:
        v=' | '.join(seq(u[k][m]) for k in ('mean','scatter','mean_abs') for m in (0,-1))
        emit(f'| {name} | {kind} | {v} |')
    emit('\n### J 场均值预报\n')
    emit('同一几何和人数。前两项为独立项、共同项各自的迹平方根。超额迹为保留偏移的实测二阶矩减去条件协方差后的迹，负值不截断。最后两列为原预报和开发外补充正特征方向预报的二维椭圆实测覆盖，顺序为 68.27% / 95%。')
    emit('\n| 批 | 类别 | 独立 | 共同 | 共同项 MC 95% | 超额迹及其删块 95% | 原覆盖 | 外推覆盖 |')
    emit('|---|---|---:|---:|---|---|---|---|')
    for name,kind,u in rows:
        def cover(tag):
            t=u.get(tag,{})
            if 'ellipse68' not in t:return '—'
            return seq([t['ellipse68'][0],t['ellipse95'][0]])
        if 'independent' not in u:continue
        ext=num(np.trace(u['extra_moment'][0]))
        lo=ci((u['extra_trace_origin95'] or [None])[0])
        mc=ci(np.asarray(u['common_mc95'])[:,0].tolist())
        emit(f"| {name} | {kind} | {num(u['independent'][0])} | {num(u['common'][0])} | {mc} | "
             f"{ext} {lo} | {cover('conditional_coverage')} | {cover('dev_calibrated')} |")
    emit('\n### 形状、成员数与流段差\n')
    emit('逐项限制到相同场。下列数值均为 J 的未去均值 RMS，单位 mas/yr。N=10，人数对照另用 N=5。前三组中括号为共同场数。末列为 0.21° 等面积条形的东减西，各段 10 人，保留共同误差交叉项。')
    emit('\n| 批 | 类别 | 0.21° 圆 5 → 10 | 10 人圆 0.145 → 0.21° | 0.21° 圆 → 条 | 东减西实测 / 条件 [场数] |')
    emit('|---|---|---|---|---|---|')
    for name,kind,u in rows:
        inc=d[name]['apertures'][kind]
        def pair(key):
            h=inc['fixed_fields'].get(key)
            if not h:return '—'
            return num(h['rms'][0][0])+' → '+num(h['rms'][0][1])+f" [{h['fields']}]"
        a=pair('circle_0.210_5-'+AP)
        b=pair('circle_0.145_10-'+AP)
        c1=pair(AP+'-strip_0.210_10')
        z=inc.get('difference_0.210_10')
        e=f"{num(z['rms'][0])} / {num(z['conditional'][0])} [{z['fields']}]" if z else '—'
        emit(f'| {name} | {kind} | {a} | {b} | {c1} | {e} |')
    emit('\n### NGC 5466 的外参和旁场敏感性\n')
    emit('数值依次给亮组绝对差、暗组绝对差、暗减亮差模，单位 mas/yr。每个单元格内按 J / L / T。来源见[群体对照表](../results/summary/v219_cluster.json)。')
    emit('\n| 成员权重 | 亮 | 暗 | 暗减亮 |')
    emit('|---|---|---|---|')
    for name,row in [('原始',c['raw']),('空间配平',c['matched']),('扣除半倍旁场',c['sensitivity']['0.5']),
                     ('扣除旁场',c['background']),('扣除 1.5 倍旁场',c['sensitivity']['1.5'])]:
        emit(f"| {name} | "+" | ".join(seq(row[k]['norm']) for k in ('bright','faint','delta'))+' |')
    emit('\n配对变化 T−J 的 95% 区间。星团场内不能给出有效删来源块区间，早扫描亦不足。配平与原始等权各用 8 个空间层作为重抽单位，扣旁场使用物理身份和末夜。空值不作判断。')
    emit('\n| 权重 | 重抽 | 组数 | 亮 | 暗 | 暗减亮 |')
    emit('|---|---|---:|---|---|---|')
    for name,tag in [('原始','raw'),('配平','matched'),('扣旁场','background')]:
        for idx,label in [('sid','身份'),('late','末夜'),('stratum','空间层')]:
            h=c[tag].get(idx)
            if not h:continue
            text=[ci(h[k]['change_ci'][0][-1:]+h[k]['change_ci'][1][-1:]) if k in h else '—'
                  for k in ('bright','faint','delta')]
            emit(f"| {name} | {label} | {h['groups']} | "+" | ".join(text)+' |')
    return '\n'.join(fields)+'\n'


if __name__=='__main__':
    paths={p.stem.split('_')[-1]:p for p in ROOT.glob('v219_groups_*.json')}
    data={k:json.loads(p.read_text()) for k,p in paths.items()}
    final=ROOT/'v219_terminal.json'
    if final.is_file():
        result=json.loads(final.read_text()).get('both_spatial')
        if result:
            data['both']=result
    cluster=json.loads((ROOT/'v219_cluster.json').read_text())
    dest=Path('reports/v219_groups.md')
    dest.write_text(dest.read_text().split(CUT)[0].rstrip()+'\n\n'+CUT+'\n'+tables(data,cluster))
