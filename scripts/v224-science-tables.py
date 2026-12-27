"""Produce the v224 paired tables solely from aggregate checkpoint files."""
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
def get(name):
    return json.loads((root/f'results/summary/v224_{name}.json').read_text())
e=get('evaluate');s=e['samples'];a=get('fields');b=get('dependence');p=get('predict')
lines=[]
def txt(s=''): lines.append(s)
def row(*items):
    txt('|'+'|'.join(str(i) for i in items)+'|')
def header(names):
    txt();row(*names.split());row(*(['---']*len(names.split())))
def pair(v):
    return ' / '.join(f'{n:+.3f}' for n in v)
def bracket(v,j,r=1):
    if 'lo' not in v:return '无区间'
    return f"{v['point'][j]*r:.3f} [{v['lo'][j]*r:.3f}, {v['hi'][j]*r:.3f}]"+('' if v['valid'] else '†')
def table(items):
    header('层 N 局部 方案 东中位[95%] 北中位[95%] P68 变化% >20变化百分点 轴零点/联合')
    for key,t in items:
        if t['n']<5:continue
        for method in ('J','low','z'):
            v=t['intervals'][method]
            if not 'lo' in v:continue
            gate=t.get('gates',{}).get(method,{})
            flag=' / '.join('过' if gate[k] else '未过' for k in ['zero','joint']) if 'joint' in gate else '—'
            row(key,t['n'],t['local'],method,bracket(v,0),bracket(v,1),bracket(v,2),
                bracket(v,6,100),bracket(v,7,100),flag)
def metrics(items):
    header('层 方案 N 两轴均值 两轴中位 两轴NMAD P68 去中心P68 P95 >20% 轴向1σ% 椭圆68%')
    for key,t in items:
        if t['n']<5:continue
        for method in ('J','low','z'):
            v=t[method]
            row(key,method,t['n'],pair(v['mean']),pair(v['median']),pair(v['nmad']),round(v['p'][0],3),
                round(v['pc'],3),round(v['p'][2],3),round(100*v['tail'],3),
                ' / '.join(f'{100*x:.2f}' for x in v['coverage'][0]) if 'coverage' in v else '—',
                round(100*v['ellipse'][0],2) if v.get('ellipse') else '—')
txt("""# v2.24　同源科学验收数表

[总体裁决](experiment_A_v2.24_zero_point.md) · [预登记](../docs/protocol_v224.md) · [P0 筛选和 611 格](v224_selection.md) · [物理量](v224_physics_tables.md) · [星团](v224_cluster.md) · [场均误差](v224_fields.md)

统一 J2015.5、东含 cosδ，除标明外单位为 mas/yr。两轴次序东 / 北。all 为合格的折外光谱目标，hq 还要求 passes=127。21 和 22 分别表示观测 r 左闭右开的一等宽区间。low 为减常数及星等项，z 再减收缩后的局部项，失败时逐级回退。变化均相对同一批 J。P68 使用未去中心二维模，>20 按模计。区间为固定预测、配对删 RING8、代表早扫或晚夜的 t 区间外包络。† 表示有分组不充分或集中，余下区间仅供描述。差为恒零的比较没有推断含义。联合列按四个轴档 Bonferroni 检查，单行表示该档两轴是否同时满足。门槛须跨档判定。

## 1　冻结预测与支持

固定 224 种子。训练和控制沿用 v2.23 中存储的身份散列，按预登记分流。可辨力见 [角色表](../results/summary/v224_roles.json)，单星独立近似只在开封前估量级。五个折是按格心经度分配的连续 72° 天区，拟合还扣除了 1° 及像素最大半径。每折同场控制只给相同折的目标。无控制只用低阶或 J。严格敏感性另弃目标共享的代表早扫、晚夜，不能保证排除全部真实共组。""")
header('折 训练原数 缓冲后 弃共扫后 再弃共夜 评价 亮控 暗控 星系 截距 斜率 单常数')
for i,r in enumerate(p['fit']):
    row(i,r['train'],r['buffered'],r['drop_scan'],r['drop_both'],r['test'],*[r['controls'][x] for x in ('control','faint','galaxy')],pair(r['coef'][0]),pair(r['coef'][1]),pair(r['constant']))
txt("""
[预测封签](../results/summary/v224_predict.json) · [评价统计](../results/summary/v224_evaluate.json)。低阶只训练 18≤r<23.5，半等宽、相机首标签、点状与否、颜色有无的格须有 30 人，有色者还须在训练色域。相机取档案相机字符串首项，是相机族代理，含 APO 起始或混合的记录不宜作单一 NSC 仪器解释。候选抽样中 450 条以 APO 开头。高杠杆与形态均未改动 J。

## 2　配对评价""")
table(s.items());txt();metrics(s.items())
txt("""
### 空间检验

RING32，每格至少 10 名评价目标，取两轴中位再算等格二维 RMS。增益为 100 × (1 − RMS新 / RMS旧)。格的代表早扫、晚夜用各格众数，分组区间是对这一代理的敏感性。置换保持权重，在相机首标签、扫描数和密度分层内将控制残差异地轮换，无法离格的供体不提供信号。另列仅有完整跨格置换的共同域。""")
header('层 天区数 入格N J low z 置换 z相对J% z相对low% z相对置换%')
for name,t in s.items():
    for key,v in [('总体',t)]+[(k,t['strata'][k]) for k in ['confirmed','point','permutation','balanced','local']]:
        q=v.get('spatial',{})
        if 'point' in q:row(name+' '+key,q['cells'],q['n'],*[round(x,3) for x in q['point'][:4]],bracket(q,10,100),bracket(q,-2,100),bracket(q,-1,100))
txt("""
### 同源限制及负控

未使用同一源做控制。confirmed 为历史确认，supplement 为未训练且未确认的额外评价身份，曾见历史汇总。balanced 按训练域相同天空、亮度、形态、颜色有无和相机族限额抽取。strict 为排共用代理组之后仍有训练支持。galaxy 要求局部有效数或收缩后方差在 1.25 倍内。faint 用独立暗档控制做反向或同档检验。不同限制行之间不作配对推断。""")
header('层 口径 N J中位 low中位 z中位 J-P68 z-P68 严格低阶P68 暗控P68 星系P68')
for name,t in s.items():
    for k,v in t['strata'].items():
        if v['n']<5:continue
        row(name,k,v['n'],*[pair(v[h]['median']) for h in ('J','low','z')],*[round(v[h]['p'][0],3) for h in ['J','z','strict','faint','galaxy']])
txt("""
### 控制误差、共同性与斜率

实测局部支持层的中位诊断。扫描和夜为控制的代表组，角距离为度，噪声列为收缩后局部供体二维方差中位，单位 (mas/yr)²。删组为固定候选顺序逐组移除、重新归一和收缩的向量敏感性。""")
header('层 控制数 有效数 平均角距 最大权重 早扫 晚夜 共享早扫权重 共享晚夜权重 噪声 删扫 删夜')
for k,t in s.items():
    u=t['mask']['quantiles']
    row(k,*[round(u[l][1],3) for l in ('count','neff','distance','maxw','donor_run','donor_night','early','late','noise','donor_run_drop','donor_night_drop')])
header('层 方案 有颜色N 每等斜率 每单位g−i斜率 1σ相关−0.5 1σ相关+0.5')
for k,t in s.items():
    for l in ('J','low','z'):
        h=t[l];row(k,l,h['n_slope'],pair(h['slopes'][0]),pair(h['slopes'][1]),*[pair(h['correlation'][str(r)]) if l!='J' else '—' for r in (-.5,.5)])
txt("""
各轴归一覆盖率使用小数。斜率为条件稳健回归描述量。E0 为 J 自身误差。诊断协方差按 V(J)+V(Z)−C−Cᵀ，C 为 J 与 Z 的交叉协方差。无同步序列时默认交叉项取零，另给两轴相关 ±0.5 的敏感性。V(Z) 计入拟合参数和邻域噪声，传播同一低阶项在目标和控制中的抵消，采用径向限幅的保守线性近似。控制复用项、同步响应和经验方差不可重复相加。

## 3　恒星与外表

独立 Gaia 按地基采样投影五参数，外场目标不参与开发。HLC、GPS1+ 为同身份一致性，可能共享上游。仅在匹配成功的主区联合多历元目标上比较，双方同档另表。速度均为 J 或试算减外参。表中 68% 形式椭圆包含可得外参误差，未知的上游交叉项默认为零。""")
items=[('Gaia',a['gaia']['total'])]+[('Gaia '+k,v) for k,v in a['gaia']['slices'].items()]
for tag in ['HLC','GPS1+']:
    for mag in ['21','22']:
        items.extend([(tag+' '+mag+' '+k,a[tag][mag][k]) for k in ['all','same','hq']])
table(items);txt();metrics(items)
txt("""
### 上游来源与覆盖敏感性

每行是既有外表配对，亮度按项目 r。最后四项按假设的 J 和外表同轴相关系数计算名义 68% 椭圆覆盖率，沿用 J 的东—北协方差，外参仅有轴误差。不能由这些差异唯一确定是哪一端误差被低估。""")
header('来源 等级 合成有效N ρ=−0.5 ρ=0 ρ=0.25 ρ=0.5')
for t in ['HLC','GPS1+']:
    for k in ['21','22']:
        r=a[t][k]['upstream'];row(t,k,r[1][1],*[round(100*x[2],3) for x in r])
txt("\n以下按 GPS1+ 的 source_flag 分组。Gaia 字样表示 GPS1+ 上游来源，直接 Gaia 比较仅用上文亮星。22–23 等另有 2 条 PS1+2MASS，仅入该档合计 24,081。")
metrics([(l+' '+k,t) for k in ['21','22'] for l,t in a['GPS1+'][k]['origin'].items()])
txt("""
## 4　候选域与可达范围

按固定身份哈希以 1/512 抽取推荐源。误差只含抽样波动，未包含域的选择和共同零点。区域图只呈现每格至少十条的抽样，不把空白算成零。第一档合并全部 r<19，最后一档止于 23.5。相机组合和颜色层见机读覆盖表。""")
header('r 样本数 低阶% 局部% 局部可试算源数 95%半宽')
for k,v in e['coverage']['r'].items():
    row('<19' if k=='18.0' else k,v[0],round(v[4][0]*100,2),round(v[4][1]*100,2),int(v[2][1]),round(v[3][1]))
txt("""
预计可试算的源数不等于可信恒星数。通过门槛的局部修正采用面积和源数均为零。强行放宽时，候选覆盖、QSO 的收益和真实恒星迁移是三个不同问题。

## 5　复算入口

[统计脚本](../scripts/v224-science-tables.py) · [数据字典与判定](v224_validation.md) · [控制链接和相关项](../results/summary/v224_dependence.json) · [独立恒星与场均](../results/summary/v224_fields.json) · [星团控制](../results/summary/v224_cluster_controls.json)。""")
(root/'reports/v224_science_tables.md').write_text('\n'.join(lines)+'\n')
