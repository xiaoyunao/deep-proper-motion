"""Rebuild the compact Chinese tables from signed, aggregate-only outputs."""
import json
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
def get(name):
    return json.loads((root/'results/summary'/('v227_'+name+'.json')).read_bytes())
s,h,n,p=map(get,('score','history','nights','production'))
assert p['signature']==n['release']==s['release']
def vec(v,d=3,m=1.):
    return ' / '.join(f'{m*x:.{d}f}' for x in v)
def pct(v):
    return vec(v,1,100)
def ci(lohi,i):
    return f'[{lohi[0][i]:.3f}, {lohi[1][i]:.3f}]'
lines=[]
put=lines.append
put("""# v2.27 同分母科学表

[结论](v227_decision.md) · [完整报告](experiment_A_v2.27_catalogue_production.md) · [长表](../results/summary/v227_profiles.csv) · [重建程序](../scripts/v227-science-tables.py)

运动及其散布单位均为 mas/yr，数对为东向 / 北向，覆盖和尾率为百分数。观测 r 区间左闭右开。A 为实际联合多历元层，B 为 A 中原推荐位 127，C 为 B 中 21–23 等。三种局部支持互斥。目录无人因回退而失去有限解。

|层|全支持|部分回退|全部回退|合计|漏写|
|---|---:|---:|---:|---:|---:|""")
for label,k in zip('ABC',['n','b','c']):
    q=[n[label+'_'+z] for z in ('processed','partial','no_local')]
    assert sum(q)==p['totals'][k]
    put('|'+label+'|'+''.join(f'{x:,}|' for x in q+[sum(q),0]))
put("""
## 首次 T 评分的光谱点源

按身份排除历史、保留、参考、训练及竞争者。阈值为自行模大于 20。单多扫指 SDSS 物理 run 数。P68、P95 默认相对原点。T 与 J 在各行内使用同一批目标和曝光。

|r 与选择|人数|中位|均值|NMAD|J P68|T P68|T 去中心 P68|T P95|T 尾人数|T 尾率|
|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|""")
keys=[('bright','<21'),('21','21–22'),('22','22–23'),('faint','≥23')]+[
    ('h'+str(i/2),f'{i/2:g}–{(i+1)/2:g}') for i in range(42,46)]
for b in (21,22):
    for name,label in [('single','单扫'),('multi','多扫'),('n1','一夜'),('n2_4','2–4 夜'),('n5','≥5 夜'),
                       ('short','<10 年'),('mid','10–15 年'),('long','≥15 年'),('fallback','回退'),('no_colour','缺色')]:
        keys.append((str(b)+'/'+name,f'{b}–{b+1} {label}'))
for k,title in keys:
    a=s['summary']['fresh/'+k]
    if 'T' not in a:
        put(f"|{title}|{a['n']:,}|"+'—|'*9)
        continue
    t=a['T']
    put(f"|{title}|{a['n']:,}|{vec(t['median'])}|{vec(t['mean'])}|{vec(t['nmad'])}|{a['J']['p68']:.3f}|{t['p68']:.3f}|{t['centered']:.3f}|{t['p95']:.3f}|{t['count20']:,}|{100*t['over20']:.3f}|")
put("""
少于 5 人仅列分母。竞争者已从外检中排除。不能借此推断拥挤区纯度。

|r 与选择|标准化 NMAD|1σ 覆盖|2σ 覆盖|二维 68 / 95 覆盖|五倍马氏半径外|
|---|---|---|---|---|---:|""")
for k,title in keys[:12]:
    t=s['summary']['fresh/'+k]['T']
    put(f"|{title}|{vec(t['pull'])}|{pct(t['cov1'])}|{pct(t['cov2'])}|{pct(t['ellipse'])}|{100*t['five']:.3f}|")
put("""
## 主检零点

四个主中心按 RING 8 大区同步抽样 1,000 次，联合 95% 单尾 0.00625。星等斜率为带截距并控制 g−i 的条件斜率，单位 mas/yr/mag。斜率区间为逐项 95%。缺色不参与回归。

|r|E 联合区间|N 联合区间|回归人数|星等斜率|东向区间|北向区间|颜色斜率|
|---|---|---|---:|---|---|---|---|""")
for b in (21,22):
    d=s['interval']['fresh/'+str(b)]
    z=d['joint_ci']
    y=[x[0] for x in d['slope_ci']]
    put(f"|{b}–{b+1}|{ci(z,0)}|{ci(z,1)}|{d['trend_n']:,}|{vec(d['slopes'][0])}|{ci(y,0)}|{ci(y,1)}|{vec(d['slopes'][1])}|")
put("""
## 身份与选择

旧 test 仅用冻结面板。已见组包含曾进入 v2.25 或 v2.26 的 test 身份。首次 T 的原 B 和支持筛选各自从首次点源中选择。支持筛选只需全部访次有局部支持且最大影响份额 ≤0.8。控制组与留出星系分别计数。

|样本|r|人数|中位|NMAD|P68|尾率|
|---|---|---:|---|---|---:|---:|""")
for k,label in [('old','v2.26 test'),('replay','已见'),('fresh','首次 T'),('point_B','首次 T 中原 B'),
                ('point_new','首次 T 中仅加支持条件'),('control','控制组'),('galaxy','留出星系')]:
    for b in (21,22):
        d=h['fixed'][str(b)]['point']['T'] if k=='old' else s['summary'][k+'/'+str(b)]['T']
        put(f"|{label}|{b}–{b+1}|{d['n']:,}|{vec(d['median'])}|{vec(d['nmad'])}|{d['p68']:.3f}|{100*d['over20']:.3f}|")
put("""
## 实际源层的选择效应

候选星要求点状分支、SDSS 恒星和中位形态值至少 0.8，排除参考、光谱、竞争及留出标记。保留率只对已进入 A 的人计算。B、支持条件是两种平行选择，不能相加。

|范围|A|B|B/A %|仅加支持|恒星候选|候选中 B|候选中仅加支持|
|---|---:|---:|---:|---:|---:|---:|---:|""")
pop=s['population']
for key,label in [('total','合计'),('21','21–22'),('22','22–23'),('21/single','21–22 单扫'),('21/multi','21–22 多扫'),
                  ('22/single','22–23 单扫'),('22/multi','22–23 多扫'),('short','<10 年'),('mid','10–15 年'),
                  ('long','≥15 年'),('fallback','有回退'),('lever_high','杠杆 >0.8'),('crowded','竞争')]:
    x=pop['total'] if key=='total' else pop['by'][key]
    put(f"|{label}|{x[0]:,}|{x[1]:,}|{100*x[1]/x[0]:.2f}|{x[4]:,}|{x[5]:,}|{x[9]:,}|{x[8]:,}|")
put("""
其余分层、逐源归一的拆分与按测量计数的口径分别见 [score](../results/summary/v227_score.json)、[audit](../results/summary/v227_audit.json)、[长表](../results/summary/v227_tables.csv)。""")
dest=Path(sys.argv[1]) if len(sys.argv)>1 else root/'reports/v227_science_tables.md'
dest.write_text('\n'.join(lines)+'\n')
