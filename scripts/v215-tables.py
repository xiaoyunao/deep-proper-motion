"""Publish reproducible paired numerical tables. No access to private tables."""
import json
from pathlib import Path
S=Path('results/summary')
s=json.loads((S/'v215_science.json').read_text())
out=['# v2.15　配对检验表',
     '详见[模型与分母定义](../docs/method_v215.md)。位置斜率另见报告。自行单位 mas yr⁻¹，尾率和覆盖以百分数表示。空间 RMS 为至少 15 个对象的来源块中位矢量的等权均方根。P 省略误差。区间以相同观测分组、同一批物理对象配对重权，包含零表示方向未定。空白或 — 表示不足。']
def number(x,d=3):return '—' if x is None else f'{x:+.{d}f}' if x<0 else f'{x:.{d}f}'
def vec(x,f=1,d=3):return ' / '.join(number(i*f,d) for i in x) if x else '—'
def index(x):
    a,b=x.split('_')
    return {'test':'Gaia DR3','held':'留出星系'}.get(a,a)+'　'+{'0':'全档','21':'21–22','22':'22–23','23':'23–23.5'}[b]
for k,v in s['results'].items():
    out+=['','## '+index(k)]
    for key,caption in [('all','共同联合解'),('i','实际使用 i 响应'),('new','新夜且使用 i'),('newpair','早晚均未见'),('thin','嵌套网络共同支持')]:
        a=v[key]
        out+=['',f"### {caption}　N = {a['n']:,}"]
        if a['n']<10:continue
        out+=['',f"来源块 {a['origin']}，早扫描 {a['early']}，末夜 {a['late']}。有 i 测量 {a['observed']:,}，可用 D {a['i']:,}。",'',
            '|解|中位 E / N|NMAD E / N|P68|P95|尾率|1σ E / N|空间 RMS|块数|','|---|---|---|---:|---:|---:|---|---:|---:|']
        for m in s['models']+'P':
            if m not in a:continue
            b=a[m]
            out.append('|'+ '|'.join([m,vec(b['median']),vec(b['nmad']),number(b['p68']),number(b['p95']),number(100*b['tail20'],2),vec(b.get('coverage'),100,1),number(b['field']),str(b['cells'])])+'|')
        cols=[i for i in ['origin','early','late'] if 'ci_'+i in a]
        if not cols:continue
        out+=['','以下 95% 区间依次按来源块、早扫描、末夜重新抽样。仅列至少五组的维度。变化为后减前。','',
          '|对照|分组|绝对东偏变化|绝对北偏变化|P68 变化 %|尾率变化 pp|覆盖偏离变化 E / N，pp|',
          '|---|---|---|---|---|---|---|']
        for pair in s['comparisons']:
            for col in cols:
                ci=a['ci_'+col][pair]
                cells=['['+', '.join(number(x[j]) for x in ci)+']' for j in range(6)]
                out.append('|'+ '|'.join([pair,col,*cells[:4],' / '.join(cells[4:])])+'|')
Path('reports/v215_science_tables.md').write_text('\n'.join(out)+'\n')
