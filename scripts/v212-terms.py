"""Typeset signed development and adopted calibration aggregates; no refitting."""
from pathlib import Path
import json,gzip
import numpy as np
from collections import defaultdict

def read(k):
    p=Path("results/summary")/(k+".json")
    return json.loads(gzip.decompress(p.with_suffix(".json.gz").read_bytes()) if not p.is_file() else p.read_bytes())

def coefficients(m):
    dev=np.array(m['reference_shift'])+m['noise']
    return dict(zip(map(tuple,m['terms']),zip(m['coefficient'],dev.std(0,ddof=1))))

def fmt(x):
    return '—' if x is None else '%.3f ± %.3f'%x

def main():
    model=coefficients(read('v212_lock')['model'])
    prior=read('v211_joint')
    point=coefficients(read('v210_combined'))
    point.update(coefficients(prior))
    gal=read('v210_galaxy')
    extended=coefficients(dict(gal,terms=[[k,'dcr'] for k in gal['kinds']]))
    ov=read('v212_overlap')
    counts=ov['fresh']['application']
    response=read('v211_response')['components']
    directions=read('v212_directions')
    axes=read('v212_directions_final')
    bands=sorted(set(x['band'] for x in counts)|set(k for k,t in point))
    lines=['# v2.12　J 的系数、支持和方向响应','',
      '单位为 mas/mag。± 为 48 个同步实现的样本标准差，保留相关性。系数乘预测量后从观测位置扣除。使用未消光改正的观测颜色和星等，枢轴为 g−i=0.7、r=21。静态项相对 APO r 定义。','',
      '## 采用值','',
      '点状响应的估计使用 %s 个训练源、%s 次测量、%s 个物理组、%s 个夜或扫描。延展和未确认点状响应仅使用同带星系 DCR。表外直接项固定为零，仍传播所属观测组的零点及其抽样。'%tuple(f"{prior[k]:,}" for k in ['sources','visits','groups','nights']),'',
      '| 仪器/带 | 点状 k | 点状 L 东 | 点状 M 东 | 点状 M 北 | 星系 k |',
      '|---|---:|---:|---:|---:|---:|']
    for band in bands:
        vals=[model.get((band,t,'point')) for t in ['dcr','ce','me','mn']]+[model.get((band,'dcr','galaxy'))]
        lines.append('| '+band+' | '+' | '.join(fmt(v) if v else '0' for v in vals)+' |')
    lines+=['','## 逐项开发估计','',
        '以下含未采用项。核心带与 APO 取 v2.11 联合拟合，其他取 v2.10 联合拟合，星系取同带拟合。— 表示没有可用的相对估计。单次亮度偏离 V 没有进入生产。','',
        '| 仪器/带 | k 点状 | L 东 | L 北 | M 东 | M 北 | V 东 | V 北 | k 星系 |','|---|'+'---:|'*8]
    for b in bands:
        vals=[point.get((b,t)) for t in ['dcr','ce','cn','me','mn','be','bn']]+[extended.get((b,'dcr'))]
        lines.append('| '+b+' | '+' | '.join(map(fmt,vals))+' |')
    lines+=['','## 实测支持','',
        '分母为预留确认源的全部测量，不要求共同星等或核心波段。观测组数由已签名的物理组映射计算。k、L 和 M 可重合。这里的角色只决定响应公式，不等于使用该源训练零点。全域覆盖率另见总报告。','',
        '| 仪器/带 | NSC 映射组 | 响应 | 源 | 测量 | k | L | M | 无 r 可用 k | 无合格色可用 M |','|---|---:|---|'+'---:|'*7]
    for v in counts:
        b=v['band']
        total=sum(a['bands'].get(b,0) for a in response)
        role='点状' if v['point'] else '其他'
        lines.append(f"| {b} | {total or '—'} | {role} | "+' | '.join(f"{v[t]:,}" for t in ['sources','visits','k','l','m','k_no_r','m_no_colour'])+' |')
    for key,label in [('QSO','QSO'),('galaxy','留出星系'),('star','DR3 亮星')]:
        lines+=['','## '+label+'　最终参考架方向检验','',
            '斜率先组内去均值、每源等权，误差按夜聚合。QSO 和星系相对其余夜均值，DR3 使用传播位置。行数为合格方向投影次数。天顶斜率和正交斜率的单位为 mas/mag，二维 P68 为 mas。','',
            '| 带 | 次数 | 源 | 夜或扫描 | 天顶 C0 | 天顶 J | 正交 C0 | 正交 J | P68 C0 → J |','|---|'+'---:|'*8]
        for b,r in sorted(axes[key].items()):
            u=r['axes']
            if 'slope' not in u:continue
            vec=[fmt((u['slope'][i],u['se'][i])) for i in [0,2,1,3]]
            lines.append(f"| {b} | {u['n']:,} | {u['sources']:,} | {u['nights']} | "+' | '.join(vec)+' | %.2f → %.2f |'%tuple(u['p68']))
    lines+=['','## 固定同带质心后的几何诊断','',
       '以下是开发样本按同带约束得到的响应，使用参考架预测。保留夜聚合误差和全部弱带信号。与最终跨夜诊断的样本及估计量不同。','',
       '| 类别 | 带 | 次数 | 夜或扫描 | 天顶 C0 | 天顶 J | P68 C0 → J (mas) |','|---|---|'+'---:|'*5]
    for k,g in directions.items():
        for b,v in g.items():
            if 'beta' in v:
                lines.append(f"| {k} | {b} | {v['n']:,} | {v['nights']} | "+' | '.join(map(fmt,zip(v['beta'],v['se'])))+' | %.2f → %.2f |'%tuple(v['p68']))
    Path('reports/v212_terms.md').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':main()
