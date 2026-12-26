"""Produce factual tables, retaining the denominators of the original sky samples."""
from pathlib import Path
import json
import numpy as np

root=Path('results/summary')
def read(tag):
    return json.loads((root/f'v219_{tag}.json').read_text())

def fmt(row,n=2,scale=1):
    return ' / '.join(f'{x*scale:.{n}f}' if x is not None else '—' for x in row)


stages=['dev','new','fresh','extra']
txt=['# v2.19 | 正式 J 的实测误差','',
     '单位为 mas/yr，位置预测为 mas。东 / 北。J 未减均值。P68 和 >20 按二维绝对差。QSO、留出星系相对零，test 为留出 Gaia DR3 星，后两种星表为 J 减外表。外表边际在此按零交叉项计算。缺误差行仍计入绝对差。',
     '', '## 自行和误差可靠性','',
     '|批次及样本|N / 有误差|中位|NMAD|P68|>20 %|1σ %|95% %|>3σ %|椭圆 68 / 95 %|',
     '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
pos=['','## 固定成员的异组位置预测','',
     '|批次|整组留出|对象|N|东 / 北差|二维 P68|1σ %|95% %|椭圆 68 / 95 %|',
     '|---|---|---|---:|---:|---:|---:|---:|---:|']
ctl=['','## 同一误差尺度的中心和尾部','',
     '倍率是使各轴覆盖达到标称所需的样本分位数比，仅描述当批。单轴比例区间取三种删组 95% 区间的外包。天区、早扫描和末夜是三种互相关联的分组。','',
     '|QSO|块 / 扫描 / 夜|1σ E 区间 %|1σ N 区间 %|68% 所需倍率|95% 所需倍率|去中心 1σ %|',
     '|---|---:|---:|---:|---:|---:|---:|']
ext=['','## 共享观测的敏感性','',
     '外表误差的白化坐标与 J 的相关系数假设，报告 1σ 覆盖率。±0.5 是情景值，实际相关未知。','',
     '|星表|N|−0.5|0|+0.5|','|---|---:|---:|---:|---:|']
for stage in stages:
    data=read('errors_'+stage)
    for role,keys in data['pm'].items():
        for name in (['all'] if role in ('test','held') else ['21','22','23']):
            if name not in keys:continue
            x=keys[name]
            if 'rates' not in x:continue
            tag=f'{stage} {role} {name}'
            rates='|'.join(fmt(x['rates'][i:i+2],2,100) for i in (0,2,4,6))
            txt.append(f"|{tag}|{x['n']:,} / {x['usable']:,}|{fmt(x['median'])}|{fmt(x['nmad'])}|{x['p68']:.2f}|{100*x['tail20']:.2f}|{rates}|")
            if role=='QSO':
                groups=list(x['groups'].values())
                ci='|'.join(fmt([min(q['lo'][i] for q in groups),max(q['hi'][i] for q in groups)],1,100) if all('lo' in q for q in groups) else '不足五组' for i in range(2))
                ctl.append(f"|{tag}|{fmt([q['g'] for q in groups],0)}|{ci}|{fmt(x['mult68'])}|{fmt(x['mult95'])}|{fmt(x['centred'][:2],1,100)}|")
            if 'sensitivity' in x:
                r=x['sensitivity']
                ext.append(f"|{tag}|{x['usable']}|{fmt(r['-0.5'][:2],1,100)}|{fmt(x['rates'][:2],1,100)}|{fmt(r['0.5'][:2],1,100)}|")
    for side,t in data['heldout'].items():
        for role,row in t.items():
            x=row['all']
            rates='|'.join(fmt(x['rates'][i:i+2],1,100) for i in (0,2,6))
            pos.append(f"|{stage}|{side}|{role}|{x['n']:,}|{fmt(x['median'])}|{x['p68']:.1f}|{rates}|")
txt+=ctl+pos+ext+['','## 复算入口','',
    '每批机器表的 pm、cells、margins、heldout 分别是完整样本及星等档、星等×扫描数×主相机、单因素拆分、整组留出。cells 和 margins 至少 30 源，单星等档至少 10。rates 前六列依次为两轴 1σ、95%、超过 3σ，后两列为二维 68.27%、95%。groups 中 g 为实际组数，eff 为 Kish 有效数，区间来自 origin、early、late 分别删组。']
for stage in stages:txt.append(f'- [{stage} 经验误差表](../results/summary/v219_errors_{stage}.json)')
txt+=['','[正式选择及论文统计](v219_selection.md) · [空间与群体](v219_groups.md) · [Gaia 曝光试验](v219_gaia.md) · [终验表](v219_terminal.md)']
Path('reports/v219_science_tables.md').write_text('\n'.join(txt)+'\n')
