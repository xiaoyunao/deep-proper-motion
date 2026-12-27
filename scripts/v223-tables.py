"""Rebuild the public census and cluster tables using anonymous v2.23 receipts only."""
import json
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'
out=[]
def say(line=''):
    out.append(line)
def read(key):
    return json.loads((D/('v223_'+key+'.json')).read_bytes())
def table(columns,rows):
    say('|'+columns+'|')
    say('|---'+'|---:'*columns.count('|')+'|')
    for row in rows:
        assert len(row)==columns.count('|')+1
        say('|'+'|'.join(str(x) if not isinstance(x,int) else f'{x:,}' for x in row)+'|')
    say()
def census(m):
    for data in ('flow','status','mask','stats'):
        for item in m[data]:
            for k,x in item.items():
                if type(x) is float and x.is_integer():item[k]=int(x)
    s=m['status']
    f={q['kind']:q for q in m['flow']}
    t=f['multi']
    assert sum(r['n'] for r in s)==sum(r['n'] for r in f.values())==902921192
    assert t['n']==262680024 and t['hq']==73920227 and t['step6']==t['hq']
    assert sum(r['n'] for r in s if r['status']=='finite')==518647598
    assert sum(r['n'] for r in s if r['scan_zone']==3)==739747331
    assert sum(r['revised'] for r in s)==258785
    for name,row in f.items():
        bits={q['passes']:q['n'] for q in m['mask'] if q['kind']==name}
        assert sum(bits.values())==row['n']
        for i in range(7):
            bit=1<<i
            assert sum(v for k,v in bits.items() if k&bit==0)==row['fail'+str(i)]
            assert sum(v for k,v in bits.items() if (k+1)%(2*bit)==0)==row['step'+str(i)]
    say('# J 签发结果的计数、条件和群体运动')
    say()
    say('全体数字按 physical_id 去重。所有模式共用一个入口。面积按[独立积分口径](v223_area.md)读取。此表由[程序](../scripts/v223-tables.py)重建，读取[质量普查](../results/summary/v223_maps.json)、[等面积格](../results/summary/v223_sky.csv.gz)、[群体向量](../results/summary/v223_cluster.json)。')
    say()
    say('## 哪些记录能给出自行')
    say()
    acc={}
    for z in s:
        key=(z['status'],z['mode'] or '—')
        a=acc.setdefault(key,[0]*5)
        for i,v in enumerate([z['n'],z['known'],z['revised'],z['n'] if z['scan_zone']==3 else 0,z['trained']]):
            a[i]+=v
    table('状态|模式|全体|有 r|运动修订|登记且有 SDSS 扫描|参考训练',[[*k,*v] for k,v in sorted(acc.items())])
    nr=sum(r['known'] for r in s)
    say(f"已知项目 r {nr:,}，未知 {902921192-nr:,}。未解 {902921192-518647598:,}，保留本行历元与原因。修订是关联历史，不能按负键推断速度。")
    say()
    say('## 联合样本的筛选代价')
    say()
    say(f"主区联合多历元 {t['n']:,}，宽松恒星候选 {t['loose_n']:,}，推荐 {t['hq']:,}。两类候选均不要求恒星光谱。另有 {f['two']['n']:,} 个双历元联合解，列同条件通过数供诊断。所有损失按冻结母体计算。")
    say()
    conditions=['已知 r < 23.5','SDSS 唯一类型 6','NSC 星性中位 ≥ 0.8','无竞争','非参考训练','跨度 ≥ 10 年','双轴标准误各 ≤ 10 mas/yr']
    rows=[]
    last=t['n']
    for i,c in enumerate(conditions):
        key='step'+str(i)
        rows.append([c,t['n']-t['fail'+str(i)],last-t[key],t[key],f"{100*t[key]/t['n']:.2f}",f['two'][key]])
        last=t[key]
    table('条件|单独满足|本步退出|累计保留|占原样本 %|双历元累计',rows)
    table('多历元缺项|记录数',[(label,t[k]) for label,k in [('r','no_r'),('SDSS 类型','no_type'),('星性','no_class'),('竞争信息','missing_neighbour'),('时基','missing_span'),('误差','no_err'),('g−i','no_colour'),('代表夜键','no_night_key'),('代表扫键','no_run_key')]])
    say('缺测项可以重叠。全部 128 种七位交集见机读表 mask，未出现的组合计零。母表按冻结规则限原始质量和可计算性。已知 r 是观测星等，未知 r 不填补。竞争与形态筛选使推荐层偏向孤立恒星样点源，可能排除拥挤场及高速目标。')
    say()
    say('## 亮度和实际时序的依赖')
    say()
    for k,label,levels in [('mag','项目 r',{-1:'未知',0:'<20',20:'20–21',21:'21–22',22:'22–23',23:'23–23.5'}),
            ('runs','SDSS run',{6:'≥6'}),('baseline','跨度（年）',{-1:'未知',0:'<1 日',1:'1 日至 1 年',2:'1–5',3:'5–10',4:'10–15',5:'15–20',6:'≥20'}),
            ('edge','来源与归属不同或缺失',{0:'否',1:'是'}),('class','关联修订',{0:'否',1:'是'})]:
        group=sorted([r for r in m['stats'] if r['kind']=='multi' and r[k] is not None],key=lambda r:r[k])
        table(label+'|多历元|宽松|推荐|推荐比例 %',[[levels.get(int(v[k]),int(v[k])),v['n'],v['loose_n'],v['hq'],f"{100*v['hq']/v['n']:.2f}"] for v in group])
    say('区间左闭右开。机读 stats 另按颜色、速度、分量、夜数（16 起合并）、相机组合、有效拟合检测数（32 起合并）、主导组杠杆等分别边际分组。同夜多次检测会增加点数，不能等同于独立时间组。')
    say()
    table('项|多历元至少一次|主区联合至少一次|主区联合占比 %|主区联合应用次数',[
        [k,t['any_'+k],t['any_'+k]+f['two']['any_'+k],f"{100*(t['any_'+k]+f['two']['any_'+k])/270734256:.2f}",int(t['visits_'+k]+f['two']['visits_'+k])] for k in ['n_core','k','l','m']])
    say('以上来自原签发 n_core、n_k、n_l、n_m。响应支持可以重叠，三项次数之和不等于检测数。缺少颜色、波段或几何支持的测量保留其原有校准。')
    say()
    sky=pd.read_csv(D/'v223_sky.csv.gz')
    assert sky.cell.is_unique and int(sky.n.sum())==902921192 and int(sky.nhq.sum())==73920227
    area=4*np.pi*(180/np.pi)**2/43200
    rows=[]
    for a,b in [(0,1000),(1000,10000),(10000,30000),(30000,1e9)]:
        z=sky[(sky.nprim/area>=a)&(sky.nprim/area<b)&(sky.nprim>0)]
        if len(z):
            rows.append([str(a)+'–'+(str(b) if b<1e9 else '∞'),len(z),int(z.nprim.sum()),int(z.nhq.sum()),f'{100*z.nhq.sum()/z.nprim.sum():.2f}'])
    table('多历元面密度（每平方度）|格数|多历元|推荐|推荐比例 %',rows)
    say(f'ICRS 赤经 360 列，sin δ 等距 120 行，由南向北，cell = 列 + 360 × 行。每格 {area:.6f} 平方度，边缘按整格面积归一，包含观测覆盖率的影响。faint / nprim 为已知 r ≥ 22 的占比代理，受测光缺失和目标密度影响。跨度、夜数、轴误差等以 nprim 为分母，主样本不足 10 的格子只发布六项计数。')
    say()

def group(z):
    say('## 真实观测支持')
    sky=read('cameras')
    table('原生组合包含|多历元解',[(name,int(v)) for name,v in sky['targets'].items()])
    say('同一源可有多个仪器。以仪器代码 c4d、k4m 和 ksb 分别对应 DECam、Mosaic3 和 90Prime。旧原生组合的 nan 只表示标签缺失。')
    say()
    records=pd.DataFrame(sky['support'])
    assert records.n.sum()==902921192
    cols='n detections runs nights seasons single_run many_nights ten_years twenty_years'.split()
    total=records.groupby('mode')[cols].sum()
    table('模式（全表）|行数|拟合检测|扫描累计|独立夜累计|季累计|单扫|晚端多夜|≥10 年|≥20 年',[[name,*map(int,line)] for name,line in total.iterrows()])
    say('后三类指标可重叠。计数是逐源累加，不是对巡天去重后的曝光数。零拟合点不等于无档案检测。')
    say()
    say('## NGC 5466 的共同位移')
    say()
    say('采用冻结光度样本和 0.075°–0.210° 环带，旁场单列。所有自行单位 mas/yr。比较量为 J 减参考 (−5.336, −0.809)，差为暗减亮。没有依据自行挑选成员。')
    say()
    names={'raw1':'原始','matched1':'八层配平','background1':'扣旁场','background0.5':'旁场权重 ×0.5','background1.5':'旁场权重 ×1.5'}
    for key,title in [('all','原光度样本'),('multi','主区多历元'),('recommended','推荐层')]:
        d=z['sets'][key]
        rows=[]
        say('### '+title)
        say()
        vals=d['counts']
        cnt=[vals.get(f'({i}, {j})',0) for i in (True,False) for j in (False,True)]
        assert sum(cnt)==d['n'],vals
        if key=='all':assert cnt==[819,701,29,60]
        say(f"环带亮、暗组 {cnt[0]}、{cnt[1]}，旁场 {cnt[2]}、{cnt[3]}。光度层、早端组、晚端组、代表 run、夜的非空不同键数分别为 "+'、'.join(map(str,d['groups']))+'。')
        say()
        def pair(r):return ' / '.join(f'{v:+.3f}' for v in r)
        for mode,name in names.items():
            if mode not in d:continue
            for tag,label in [('bright','亮'),('faint','暗'),('diff','暗−亮')]:
                r=d[mode][tag]
                offset=r['offset']
                rows.append([name,label,pair(r['pm']),pair(offset),f'{np.linalg.norm(offset):.3f}',pair(r['independent']),pair(r['shared'])])
        table('权重|组|自行 E / N|偏移 E / N|偏移模|独立项 σ|同步项 σ',rows)
    say('独立项按各源权重平方相加，公共项按同一实现的带符号权重求和后对 48 次实现取样本标准差。亮暗差直接在实现内相减。JSON 的 ci 为 1,024 次固定光度身份内指数重权与轮用同步实现的条件 95% 区间，不含外参、本征速度分布、光度选择错误与未建模的共同偏移。旁场扣减权重可为负。旁场任一档少于 5 时不估计该减法。')
    say()
    say('M3、M5 的早期位置可用性在内外场严重不同，见[历史选择复核](v219_selection.md)。无法凭现有计数同时确定有效面积和独立成员的入选概率，故不推算第二个星团平均自行。')
    say()
    say('详细的[单星与空间相关](v223_quality.md)、[外部恒星](v223_external.md)、[高速及错配](v223_motion.md)按各自分母读取。')
if __name__=='__main__':
    census(read('maps'))
    group(read('cluster'))
    (ROOT/'reports/v223_science_tables.md').write_text('\n'.join(out)+'\n')
