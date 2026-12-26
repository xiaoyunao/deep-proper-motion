"""Render the external residual tables from public aggregates only."""
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
STAGES={'extra':'本轮预选','fresh':'v2.17','new':'v2.16','dev':'v2.15'}
BINS={'20':'20–21','21':'21–22','22':'22–23','23':'23–23.5'}
LABELS=('HLC','GPS1+')
GROUPS=('origin','early','late')


def fmt(v,p=2):
    if v is None:return '—'
    if isinstance(v,(list,tuple)):return '/'.join(fmt(i,p) for i in v)
    return f'{v:.{p}f}'


def interval(v):
    # Envelope, not a simultaneous 95% confidence set.
    if not all('ci' in v[k] for k in GROUPS):return '—'
    lo=[min(v[k]['ci'][1][0][i] for k in GROUPS) for i in (0,1)]
    hi=[max(v[k]['ci'][1][1][i] for k in GROUPS) for i in (0,1)]
    return ' / '.join(f'[{a:.2f}, {b:.2f}]' for a,b in zip(lo,hi))


def table(head,rows):
    if not rows:return []
    return ['|'+'|'.join(map(str,row))+'|' for row in [head,['---']*len(head),*rows]]+['']


def render(all_stages):
    lines=['# v2.18　暗恒星外表残差与同场对照','',
           '22–22.5 和 22.5–23 对应 22–23 的子集，不能重复计数。J 为生产目录，T 为固定候选。外表差取项目自行减外表自行，单位 mas/yr，分量顺序为东、北。外表自身误差及共享观测也会影响差值。只有静止目标可直接用于绝对零点检验。各批分开，历史批次仅供复查。','',
           '## 联合多历元支持','',
           '主样本使用共同天区内两巡天实际参与的联合多历元轨迹。各档按本项目观测 r 左闭右开分箱。留出星系只要求两巡天及至少一年跨度，不与暗星按星等匹配。','']
    support=[];raw=[];pairs=[];migration=[];checks=[]
    for tag,s in STAGES.items():
        d=all_stages[tag]
        if d['stage']!=tag or d['modes']!='JT':raise ValueError('Mismatched receipt')
        for label in (*LABELS,'QSO'):
            a=d['support'][label]
            data=d['samples'].get(label)
            counts=[data[k]['raw']['n'] if data else 0 for k in BINS]
            assert sum(counts)==a['bins']
            support.append([s,label,a['primary'],*counts,d['held_all']['n']])
            if not data or label=='QSO':continue
            alt=d['external_mag'][label]
            mat=alt['migration']
            assert sum(map(sum,mat))==a['primary']
            changed=sum(sum(row[:6])-row[i] for i,row in enumerate(mat[:6]))
            both=sum(sum(row[:6]) for row in mat[:6])
            t=alt['raw']['22']
            migration.append([s,label,alt['finite'],both,changed,t['n'],fmt(t.get('T',{}).get('bias'))])
            for key,r in dict(BINS,**{'22a':'22–22.5','22b':'22.5–23'}).items():
                z=data[key]
                m=z['raw']
                if 'T' not in m:continue
                j,b=m['J'],m['T']
                raw.append([s,label,r,m['n'],fmt(j['bias']),fmt(b['bias']),fmt([j['p68'],b['p68']]),
                            fmt([100*j['tail'],100*b['tail']],1),fmt([100*v if v is not None else None for v in b['c1']],1)])
                if key=='20':continue
                a=z['sensitivity']
                def summarize(k):
                    g=a[k]
                    return f"{g['n']} · "+fmt(g.get('T',{}).get('bias'))
                checks.append([s,label,r,*[summarize(k) for k in ('pointlike','high_J','high_external')]])
                for role,title in [('vs_20','减亮档'),('vs_QSO','减同档 QSO'),('vs_held_all','减留出星系'),
                                   ('vs_20_minus_QSO','亮暗差减 QSO 亮暗差')]:
                    x=z['contrasts'].get(role,{})
                    if 'value' not in x:continue
                    pairs.append([s,label,r,title,x['blocks'],'/'.join(map(str,x['n'])),
                                  fmt(x['value'][0]),fmt(x['value'][1]),interval(x)])
    lines+=table(['批次','样本','主样本','20–21','21–22','22–23','23–23.5','同批留出星系'],support)
    lines+=['## 外表差','',
            '少于 10 个对象的单元只列支持数。P68 和尾率均取未去中心的二维差模，尾率阈值为 20 mas/yr。覆盖按两表误差平方和估算，未建模共享测量。','']
    lines+=table(['批次','外表','r','N','J 中位','T 中位','P68 J/T','尾率 J/T %','T 1σ %'],raw)
    lines+=['## 同场条件差','',
            '同一来源块内每个样本至少 3 个源，且每一侧合计至少 10 个源。按块取中位再作差，各块等权。亮档为 20–21，亮暗差取暗档减亮档。四项源数依次为恒星暗、亮和 QSO 暗、亮。各行只用所需样本齐全的块，分母可能不同。','',
            '按来源块、最早扫描、最晚观测夜分别删组，删组后重算同场中位及差值，某侧缺失的块退出该次计算。表列三种 95% 区间的外包范围。少于 5 块、任一维少于 5 组或删组后无共同块时只列点估计。各组区间及配对变化另见公开汇总。','']
    lines+=table(['批次','外表','r','对照','块','源数','J 差','T 差','T 区间外包'],pairs)
    lines+=['## 形态及大误差敏感性','',
            '列出子样本源数与 T 的东、北中位差。大误差定义为任一轴 J 形式误差超过 10 mas/yr，或外表误差超过 5 mas/yr。三个子样本可重叠，不据此删源。','']
    lines+=table(['批次','外表','r','点状','J 大误差','外表大误差'],checks)
    lines+=['## 改用外表星等分档','',
            '只改星等标签。迁移数计算双侧有星等时跨越 20、21、22、23、23.5 任一边界的对象，含进出分档范围。完整迁移矩阵的行对应项目 r，列对应外表 r。','']
    lines+=table(['批次','外表','外表有 r','双侧有 r','迁移','外表 22–23 源数','T 中位差'],migration)
    return '\n'.join(lines)


if __name__=='__main__':
    data={s:json.loads((ROOT/f'results/summary/v218_faint_{s}.json').read_text()) for s in STAGES}
    (ROOT/'reports/v218_faint_tables.md').write_text(render(data))
