"""P2 aperture statistics. No individual records or held star outcomes are read out."""
from pathlib import Path
import numpy as np

from deep_pm.io import digest, read_summary

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'


def table(head,rows):
    return '\n'.join(['|'+head+'|','|'+'|'.join(['---']+['---:']*head.count('|'))+'|']
            +['|'+'|'.join(str(v) for v in row)+'|' for row in rows])+'\n'


def interval(x,j=2,fac=1):
    val=x['point'][j]*fac
    if not x.get('valid') or x['lo'][j]>=x['hi'][j]:return f'{val:.3f} [—]'
    return f"{val:.3f} [{fac*x['lo'][j]:.3f}, {fac*x['hi'][j]:.3f}]"


def vec(a,k=3):
    return ' / '.join(f'{v:.{k}f}' for v in a)


def at(s,r,n):
    return next(z for z in s if z['radius']==r and z['minimum']==n)


def verify(data):
    deps=data['inputs']
    assert deps['code']==digest(ROOT/'src/deep_pm/fields_v224.py')
    assert deps['pred']==digest(D/'v224_predict.json') and deps['scores']==digest(D/'v224_evaluate.json')
    targets=read_summary(D/'v224_evaluate.json')['samples']
    assert [targets[k]['n'] for k in ['all21','all22','hq21','hq22']]==[121162,72399,62297,8097]
    original=read_summary(D/'v223_quality_qso.json')['data']['fields']
    assert original['n']==74025
    for v in original['scales']:
        for k,old in v['sample'].items():
            now=at(data['historical'],v['radius'],int(k))
            assert now['n']==old['fields'] and now['eligible']==old['eligible']
            if 'whole' not in old:
                assert not now['sample']
                continue
            a=now['sample'][k]
            u=a['J']
            np.testing.assert_allclose(old['whole']['point'],[*u['mean']['point'],u['rms']['point'][2]],atol=1e-8)
            np.testing.assert_allclose(old['half']['point'][2],u['half']['point'][2],atol=1e-8)
            np.testing.assert_allclose(old['rms_center'],np.linalg.norm(u['centered']),atol=1e-8)
            np.testing.assert_allclose(old['half_product'],np.array(u['product']['point'])[[0,3]],atol=1e-8)
            np.testing.assert_allclose(old['independent'],a['ind'],atol=1e-8)
            assert sum(row[3]['n'] for row in a['pairs'] if row[2]==0)<=now['n']*(int(k)//2)
    for name in ('historical','test','recommended'):
        for z in data[name]:
            for key,item in z['sample'].items():
                n=int(key)
                assert n<=z['minimum'] and n*z['n']<=z['eligible']
                for model in (['J'] if name=='historical' else ['J','low','z']):
                    row=item[model]
                    assert row['rms']['n']==z['n']
                    np.testing.assert_allclose(np.linalg.norm(row['rms']['point'][:2]),row['rms']['point'][2],atol=1e-8)
                    np.testing.assert_allclose(np.hypot(row['mean']['point'],row['centered']),row['rms']['point'][:2],atol=1e-8)
                    if n%2==0:
                        np.testing.assert_allclose(np.diff([row['half']['point'][2]**2,row['rms']['point'][2]**2])[0],
                               sum(np.array(row['product']['point'])[[0,3]]),atol=3e-8)


def historical(data):
    rows=[]
    for z in data['historical']:
        n=z['minimum']
        key=[f"{z['radius']:.2f}",n,z['n'],f"{z['eligible']:,}"]
        if not z['sample']:
            rows.append(key+['—']*5)
            continue
        x=z['sample'][str(n)]
        a=x['J']
        rows.append(key+[interval(a['rms']),interval(a['half']),vec(a['rms']['point'][:2]),
            vec(np.array(a['coverage_ind']['point'])*100,1),f"{np.linalg.norm(x['ind']):.3f}"])
    return table('孔径 °|每场人数|场数|截取前可用|场均二维 RMS|分半 RMS|轴 RMS E / N|只计独立项，轴覆盖 %|独立项二维预测',rows)


def cover(data):
    rows=[]
    for label,title in [('historical','历史'),('test','折外'),('recommended','推荐折外')]:
        for n in (5,10,20):
            z=at(data[label],.21,n)
            if not z['sample']:continue
            a=z['sample'][str(n)]
            cov=a['J']['coverage_diagonal']
            rows.append([title,z['n'],n,interval(cov,0,100),interval(cov,1,100),
                         interval(a['J']['variance_above_ind'],0),interval(a['J']['variance_above_ind'],1)])
    return table('0.21° 面板|场数|每场人数|E 独立处理 E0 覆盖 %|N 独立处理 E0 覆盖 %|E 均方超额|N 均方超额',rows)


def same(data):
    rows=[]
    for z in data['historical']:
        n=z['minimum']
        if n<10 or not z['sample']:continue
        for key,x in z['sample'].items():
            a=x['J']
            rows.append([f"{z['radius']:.2f}",n,z['n'],key,interval(a['rms']),interval(a['half']),
               vec(a['mean']['point']),vec(a['centered']),vec(np.array(a['product']['point'])[[0,3]])])
    return table('孔径 °|固定门槛|场数|取前几人|二维 RMS|分半 RMS|带符号均值|场间标准差|两半乘积 EE / NN',rows)


def corrected(data):
    rows=[]
    for label,title in [('test','折外'),('recommended','推荐折外')]:
        for z in data[label]:
            n=z['minimum']
            if not z['sample']:continue
            x=z['sample'][str(n)]
            rows.append([title,f"{z['radius']:.2f}",n,z['n'],z['n']*n,f"{100*x['local_share']:.1f}",
               vec([x[k]['rms']['point'][2] for k in ['J','low','z']]),interval(x['delta_mse'],0),
               vec([x[k]['half']['point'][2] for k in ['J','z']])])
    return table('面板|孔径 °|每场人数|场数|实取人数|局部支持 %|J / 低阶 / 局部 RMS|局部减 J 的均方差变化|分半 J / 局部',rows)


def product_row(k,l,h,name,z):
    return [k,f'{l:g}–{h:g}',name,f"{z['n']:,}",f"{z.get('neff',0):.1f}" if 'neff' in z else '—',
        vec(z['point'][:4],2),interval(z,4),interval(z,7),vec(z['point'][5:7],2)]


def products(data):
    cols='组别|分离 °|关系|配对数|有效块数|原始 EE / EN / NE / NN|去中 EE|去中 NN|去中 EN / NE'
    rows=[]
    for lo,hi,k,v in at(data['historical'],.21,10)['sample']['10']['pairs']:
        names=['全部','同首扫','同首夜','首扫和首夜均不同','同主导组']
        rows.append(product_row('历史',lo,hi,names[k],v))
    maps=[]
    for group,t in data['physical_pairs'].items():
        for lo,hi,k,v in t:maps.append(product_row(group,lo,hi,'共组' if k else '无共组',v))
    return table(cols,rows),table(cols,maps)


def archived():
    panels=read_summary(D/'v223_external.json')['panels']
    rows=[]
    for label,source in panels.items():
        for tag,v in source['circles'].items():
            if tag=='held':
                assert v['fields']==0
                continue
            row=[label,tag[-2:],v['n'],v['origins'],v['size'],v['fields'],v['size']*v['fields']]
            if not v['fields']:
                rows.append(row+['—']*4)
                continue
            p=v['point']
            np.testing.assert_allclose(np.hypot(p[4],p[5]),p[6],atol=1e-8)
            def show(j):
                if not v.get('origin_ci'):return f'{p[j]:.3f} [—]'
                a,b=v['origin_ci']
                return f'{p[j]:.3f} [{a[j]:.3f}, {b[j]:.3f}]'
            rows.append(row+[f"{p[4]:.3f}",show(5),f"{p[6]:.3f}",show(7)])
    return table('面板|r 下限|档内人数|来源块|每场人数|有效场|实取人数|独立预测|48 份同步项|合成预测|实测 RMS',rows)


def main():
    raw=read_summary(D/'v224_fields.json')
    d={k:raw[k] for k in ('inputs','historical','test','recommended','physical_pairs')}
    verify(d)
    proxy,real=products(d)
    parts=['# P2　场均自行的误差随人数和角尺度如何改变',
    '**相同的 371 个 0.21° 场，每场从 10 人增加到 20 人，二维场均 RMS 从 3.886 降至 3.397 mas/yr，减少 12.6%。** 分半噪声从 2.745 降至 1.929，减少 29.7%。成员增加主要压低独立噪声，空间共移仍保留。0.21° 每场 10 人的全体 2,314 场给 4.062，直接与 20 人的 371 场相减会混入换场的影响。以下数值刻画静止源实验。真实星团的成员污染、内禀运动和颜色依赖还需单独验证。',
    '[读数和删组区间](../results/summary/v224_fields.json) · [实际计算](../src/deep_pm/fields_v224.py) · [历史复核](../results/summary/v223_quality_qso.json) · [表格复现](../scripts/v224-fields-report.py)',
    '## 一　冻结孔径、身份及误差定义',
    '历史母体是观测 r 在 [21,23) 的 74,025 个确认 QSO。使用签发 J，主区联合多历元。按半径 0.10°、0.21°、0.50°、1°、2° 依次采用 RING NSIDE 256、128、32、16、8。每个对象只分配给所在像素，通过距本格中心的孔径才保留。对达到人数门槛的格按固定身份散列取前 n 人。各人等权，每场等权。同一孔径的格互不交叠。不同尺度成员可重用，所覆盖的天空和目标分布也不同。单元内 E、N 使用各源 ICRS 局部东、北投影值，不额外旋转。',
    '先对每场求 E、N 均值，再计算跨场的带符号均值、去均值标准差以及均方根。二维 RMS 为两轴 RMS 的平方和开方。旧表 whole.point 和 half.point 前两项为有符号均值，第三项才为二维 RMS。按稳定散列序取前 ⌊n/2⌋ 人与其余人分半，两半均值差乘 √(n₁n₂)/n，与全场均值的独立噪声尺度相配。共同偏移在分半时会抵消。5 人场两半大小不同，不能套等半恒等式。',
    '除非特别说明，自行分量及二维 RMS 单位为 mas/yr，内积、均方差变化、成对乘积为 (mas/yr)²。区间通过 RING 8 父块整块删一，标准误为删一值总体标准差乘 √(块数−1)，取双侧 95% t 区间。有效块数按贡献权重平方和倒数计。若不足 5 个有效块、任一块占至少一半或区间退化，只列描述量。支持不足以计算记 —。不同表的区间不能当作相互独立的。',
    historical(d),
    '0.21°、10 人时，场均带符号 E / N 为 −0.156 / +0.230，轴 RMS 2.970 / 2.772，分半轴 RMS 2.010 / 2.106。直接把 E0 当作对象间独立量，场均 1σ 覆盖为 61.15% / 62.01%。用独立项合成时，场均平方超出独立项 2.871 [1.849, 3.893] / 1.841 [1.219, 2.462]。20 人时只计独立项的覆盖下降到 49.3% / 52.8%。这说明人数增加并不保证群体均值区间有标称覆盖。',
    cover(d),
    '覆盖为将每源边际 E0 按权平方合成后，J 的分量均值落在 ±1σ 的比例。均方超额比较的是场均分量平方与只含独立项的预测方差。可同时包含空间偏差、未传播的相关、独立误差失配及异常值，不作另一项方差直接加回。聚合结果并未对运动速度分层，静止源证据不能直接给出高速星团的速度选择函数。',
    '## 二　同场改变人数',
    same(d),
    '同一门槛行组包含完全相同的一组场，人数递增时保留前面已经用过的成员。以固定 371 场为例，10 人和 20 人的二维 RMS 差为 0.489；原来换场后的差为 0.665，其中 0.176 对应只换场、仍取 10 人。这里报告各自区间，不把两个区间之差当成变化的区间。',
    '在 0.21°、10 人时，两半场均的平均乘积 EE 为 4.780 [3.729, 5.830]、NN 为 3.247 [2.626, 3.869]。两半内积均值是两项之和 8.027，等半时也等于二维 RMS 平方减分半 RMS 平方。这个数开方约 2.83，只是这一场集合的经验量级。扣掉跨场平均偏差后 EE / NN 仍为 4.755 / 3.194，交叉 EN / NE 为 −0.169 / −0.410，后两项的区间均跨零。',
    '## 三　真实分离角与共享观测组',
    '下表使用历史 0.21°、10 人场。固定散列顺序相邻两人配一对，每场五对，不在同一场重复用人。用两源真实角距，中心取这批入选源的整体 E、N 均值。每行是两个分量的乘积平均，不是归一化相关系数。EN、NE 由配对顺序确定。首个早扫和首个晚夜为代理，主导组按签发索引。不同条件可重叠，不能相加。其他半径和人数见机读表。',
    proxy,
    '物理开发面板按同一选定源的全部 APO/r 早扫 run × camcol、晚端真实曝光取交集，任一共享即为共组。以下为 2° 以内全部邻近对，一个对象可出现在多对。去中取开发面板 21–23 等 QSO 全体均值，删组按每对第一成员的来源块。由于同一源多次出现且跨块对能共享第二成员，区间只反映条件敏感度。未达 5 对不列。',
    real,
    '分离 0.10°–0.21° 的 3,867 对共早扫对象，去中 EE / NN 为 6.47 / 6.74。无共早扫的 2,363 对为 2.04 / 2.19。两组仍可共享晚端。这个尺度 6,230 对中有 6,216 对共 NSC 曝光，余下 14 对仅约 1.8 个有效来源块。晚端几乎没有可用的独立对照，不能据此把相关性全归给早扫或晚端。交叉轴和其它角距同样受相机和足迹选择影响。',
    '## 四　不同分母上的 48 份同步误差',
    '沿用[已签发的历史面板](../results/summary/v223_external.json)中各自的 `circles`。这些是按每个来源块和每个亮度档各自取球面中位中心、在 0.21° 限制内以种子 219 固定抽样并进行局部平行移动的场，不是上文 2,314 个 RING 场。档下限 21、22 分别对应 [21,22)、[22,23)。eval 是完整 A 评价，inside 是 B 同场，outside 是 B 外区。一场人数不够就不参与。留出星系无合格面板不填零。',
    archived(),
    '独立项使用 Σwᵢ²Vᵢ 合成，含原早晚端及测光项。同步项先逐个实现按同一序号、带符号合并所有源响应，再在 48 份场均响应间求协方差。表中预测是先跨场平均协方差迹再开方。共同响应与逐源 E0 中相应项重叠，不能再加一次。历史区间沿用来源块删一，不足 5 场只列点值。',
    'A 评价两档的 8 场和 18 场只实际用了 80 与 90 个对象，独立预测为 2.041 / 4.671，同步响应 0.058 / 0.066。实测 2.935 / 4.228，方向并不一致。另加旧网络和时基限制后的 7 场与 15 场是更窄分母。没有 2,314 场的逐源同步实现，不能用上述小面板替代它们的共同误差。零点预测噪声与目标共享响应也不能按独立量相加。',
    '## 五　独立控制对平均运动的影响',
    '折外 QSO 为 P1 封签评分对象，21–22 和 22–23 等分别 121,162 与 72,399，其中推荐 62,297 与 8,097。目标和局部控制身份互斥。以下每行均含回退，给同一批对象的 J、低阶和低阶加局部诊断。局部支持为实际选中成员中有足够控制者的比例。变化区间按同一组场逐场计算校正后模平方减 J 模平方，负数表示减小。它是均方误差的变化，不能当作 RMS 本身的变化。',
    corrected(d),
    '例如 0.21°、10 人的 2,426 个折外场，局部支持为 80.3%，二维 RMS 从 4.069 降到 3.827，分半从 2.904 到 2.906。推荐层只剩 278 场，局部支持 69.4%，RMS 从 3.228 到 2.988，分半从 1.889 到 1.889。改善主要表现在场均共同项。推荐层重选了成员和可用场，不能从这两个分母推断筛选的净因果效果。此项只验证静止点源条件下的场均表现，不能代替暗恒星真值、注入或正式迁移门槛。',
    '## 六　科学使用边界',
    '- 单源和银河晕群体分布可在观测 r 21–23 的支持域内使用 J、真实 E0 与异常尾分层。确认 QSO 的二维 P68 在两档为 6.95、10.93，模长超过 20 的比例为 1.90%、8.00%。恒星应用需另计源类偏差和距离误差。\n- 局部相对运动可利用位置与观测条件相近的共同场。0.21°、10 人的历史分半 RMS 为 2.911，表示折算到一个整场均值的噪声量级，不能直接引用为两群差的误差。对两群采用正负权，保留交叉协方差并核对颜色、时基和成员污染。\n- 星团、星流或矮星系的绝对平均运动应采用相同角尺度、采样和观测组的控制场。0.21°、20 人历史 RMS 仍有 3.397，所选 2°、40 人场为 2.355。系统项不能随总人数开平方缩小，也不能将 QSO 的场间散布固定成一个全域底噪。无支持场只给条件统计。',
    '输入 `v224_fields.json` SHA256 为 `'+digest(D/'v224_fields.json')+'`。旧表采用 `v223_quality_qso.json` 和 `v223_external.json`。复现命令为 `PYTHONPATH=src python scripts/v224-fields-report.py`。']
    (ROOT/'reports/v224_fields.md').write_text('\n\n'.join(parts)+'\n')


if __name__=='__main__':
    main()
