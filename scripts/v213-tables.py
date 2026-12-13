"""Machine transcription of coefficients, denominators and common-sample outcomes."""
from pathlib import Path
import json
import numpy as np

def read(n):
    return json.loads(Path('results/summary/v213_'+n+'.json').read_text())
def pair(x):
    return ' / '.join(f'{i:+.2f}' for i in x)
def series(x):
    return ', '.join(f'{i:.2f}' for i in x)
def main():
    t=read('model')['terms']
    lines=['# v2.13 原生测光与响应参数','',
        '估计量与正式采用分开。单位 mas，颜色与星等为 mag。线性及饱和模型的首项是天顶 k，样条和折线前两项为几何系数。其后依次是 L 东、北和 M 东、北。1 表示进入锁定的局部试验，0 保留估计但不应用。星系 k 独立估计。','',
        '|仪器 / 带|代理、函数|点源数 / 夜|色枢轴、亮度枢轴|颜色域 / 本带亮度域|估计|标准误|启用|星系 k ± 标准误，启用|',
        '|---|---|---:|---|---|---|---|---|---|']
    for k,y in t.items():
        p=y['point'];g=y['galaxy']
        if not p:
            lines.append(f'|{k}|无支持|—|—|—|—|—|—|—|')
            continue
        a,b=p['colour']
        gal=f"{g['coef'][0]:.2f} ± {g['se'][0]:.2f}，{int(g['use'][0])}" if g else '—'
        bits=''.join(str(int(i)) for i in p['use'])
        lines.append(f"|{k}|{a}−{b} {p['form']}|{p['stars']:,} / {p['nights']}|{p['pivot']:.3f}, {p['mp']:.2f}|{series(p['domain'])} / {series(p['m_domain'])}|{series(p['coef'])}|{series(p['se'])}|{bits}|{gal}|")
    lines+=['','[节点、完整协方差、条件数、代理开发诊断及统一 r 对照](../results/summary/v213_model.json) · [匹配条件下相对 APO 的静态项](../results/summary/v213_static.json)','',
        '## 原生代理支持','',
        '各格为星数，依次是可测该色、其中 J 缺合格色、总数。同源可有多带，不跨行求和。实际直接校准还要求支持域、几何与系数。','',
        '|仪器 / 带|独立 Gaia|新 QSO|留出星系|HLC|GPS1+|NSC-only 补样|','|---|---|---|---|---|---|---|']
    for k,y in t.items():
        c=y['point']['colour'] if y['point'] else 'iz'
        def count(label):
            v=y['coverage'].get(label)
            if not v:return '—'
            a=v['sources']
            return f"{a[c][0]} / {a[c][1]} / {a['n']}"
        lines.append('|'+k+'|'+'|'.join(map(count,['test','QSO','held','HLC','GPS1+','NSConly']))+'|')
    lines+=['','## 天顶色响应','',
        '独立 Gaia 位置，C0 / J / 新 G。区间为按夜重采样的 95% 条件区间。正交分量同单位，mas/mag。','',
        '|带|星 / 夜|C0|J|G|G 正交|留夜 J → G|','|---|---:|---|---|---|---|---|']
    for k,y in read('position').items():
        v=y.get('test')
        if not v or 'night' not in v:continue
        def val(n,j=0):
            l,h=np.asarray(v['night'])[:,n,j]
            return f"{v['response'][n][j]:+.2f} [{l:+.2f},{h:+.2f}]"
        w=v.get('night_out')
        ext=f"{w['response'][1][0]:+.2f} → {w['response'][2][0]:+.2f}" if w else '—'
        lines.append(f"|{k}|{v['sources']} / {v['nights']}|{val(0)}|{val(1)}|{val(2)}|{val(2,1)}|{ext}|")
    lines+=['','## 固定源、固定成员的地基自行','',
        '依次为角运动两轴中位、NMAD、二维差模 P68、超过 20 mas/yr 比例、形式 1σ 覆盖。分量按东 / 北，自行单位 mas/yr。D、L 是 G 下的逐步贡献对照，覆盖不单列。无验证真值不填覆盖。星等为本目录观测 r。','',
        '|样本|r|N|模型|中位|NMAD|P68|尾率|覆盖 %|','|---|---|---:|---|---|---|---:|---:|---|']
    for name,z in read('pm')['results'].items():
        for key in ['all','21','22','23']:
            v=z.get(key,{})
            if 'J' not in v:continue
            for k in ('CJDLGAH' if key=='all' else 'JGAH'):
                a=v[k]
                cov=series(np.array(a['coverage'])*100) if 'coverage' in a else '—'
                lines.append(f"|{name}|{key}|{a['n']:,}|{k}|{pair(a['median'])}|{pair(a['nmad'])}|{a['p68']:.3f}|{100*a['tail20']:.2f}%|{cov}|")
    lines+=['','[完整 PM 表及条件区间](../results/summary/v213_pm.json) · [方向性及空间组区间](../results/summary/v213_position.json) · [局部解支持](../results/summary/v213_refined.json)']
    Path('reports/v213_science_tables.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
