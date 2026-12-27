"""Rebuild the NGC science note using only the de-identified arrays."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'
NAMES={'bright':'亮','faint':'暗','diff':'暗−亮'}
TAGS={'confirmed':'确认 QSO','other':'其余 QSO','spec':'全部光谱','held':'留出星系'}


def pct(v):
    return '—' if v is None else f'{v:.1%}'


def fmt(v,k=3):
    return '—' if v is None else f'{v:.{k}f}'


def en(v):
    return ' / '.join(map(fmt,v)) if v is not None else '—'


def val(x,key):
    return ' / '.join(f'{fmt(v)} [{fmt(l)}, {fmt(h)}]' for v,(l,h) in zip(x[key],np.array(x[key+'_ci']).T))


def stat(z):
    return f"{z['n']} · {en(z.get('median'))}"


def make(d):
    text=[]
    write=text.append
    p=d['prediction']['all']
    z=d['sets']['all']['matched1']
    offsets=[z[k]['J']['offset'][0] for k in ('bright','faint')]
    pred=[sum(a[0] for a in p[k]['early_late_left'][:2]) for k in ('bright','faint')]
    exp=[z[k]['local']['offset'][0] for k in ('bright','faint')]
    n=z['diff']['J']['offset'][1]
    write('# NGC 5466 的绝对零点、亮暗差与实测杠杆')
    write(f"**两个亮度组的东向分量都偏负。** 在八层配平下，亮、暗组分别偏 {en(offsets)} mas/yr。"
          f"同组独立 Gaia 亮星的位置中位差投影到相同成员上，预示 {en(pred)} mas/yr。"
          f"折外低阶加局部试算后，东向还剩 {en(exp)} mas/yr，北向暗减亮从 {fmt(n)} 变为 "
          f"{fmt(z['diff']['local']['offset'][1])} mas/yr。"
          "试算保留所有回退。亮暗差减小的同时，两组东向绝对偏差都扩大。保留原 J，不建议由这个场推断全域共同底噪。")
    write('**同一观测组的不同位置可以给出相反信号。** 只用 0.5° 内的 Gaia 亮星，亮、暗目标的东向预测分别为 −2.039、−2.096，'
          '仍余 −0.752、−0.818。只用 0.5° 外的星则预测 +2.082、+2.171。改变主要发生在早扫。'
          '近场 Gaia 对北向暗减亮的预测为 −0.056，与观测 +1.219 异号。'
          '因此，共同位置误差可以解释东向偏差的一部分。北向差则没有被这一机制解释。'
          '两个半径条件都用冻结成员计算，仅作归因诊断。')
    write('亮暗两档以外，表中双数依次为东向与北向。位置单位 mas，自行、偏差、均值变化及其区间单位 mas/yr。'
          '东向含 cos δ。外参固定为 (−5.336, −0.809)，偏差取 J 或试算量减外参。'
          '旁场列与外参的差仅度量污染方向。暗减亮直接作差，外参相消。')
    write('## 固定光度母样本')
    area=d['members']['area']
    write('中心 (211.3637°, 28.5344°)。目标环 0.075°–0.210°，等几何面积旁场 0.400°–0.445505°。'
          f"几何面积各 {fmt(d['members']['nominal_area'],6)} deg²。"
          f"DR9 掩膜和深度后为 {fmt(area[0],6)} / {fmt(area[1],6)} deg²，旁场权重乘 {fmt(area[0]/area[1],5)}。"
          '旧光度登记使用 maskbits=6783、g/r 有曝光、消光后 g₀、r₀ 深度至少 23.8、23.2 等。'
          '覆盖核对中没有整块缺失或未归属位置，局部掩膜与深度损失仍在。'
          '沿用独立训练环确定的光度轨迹及 ±0.105 等颜色窗。'
          '以 v2.16 已封存的 0.45″ 双向唯一身份及次邻 >1″ 回接，亮组 r₀∈[18,21)，暗组 [21,23)。'
          '无按自行或外参一致性重选。')
    reg=json.loads((D/'v20_ngc_photometry_summary.json').read_text())
    assert reg['registration_sha256']==d['members']['command_digest']
    write('|区域|亮度|CMD|匹配|固定联合|固定/CMD|推荐|有竞争标志|\n|---|---|---:|---:|---:|---:|---:|---:|')
    for name,zh,alias in [('target','环','target'),('off','旁场','evaluation_background')]:
        for faint in [False,True]:
            vals=[v for v in d['members'][name] if (v['start']>=21)==faint]
            count=sum(v['cmd_candidates'] for k,v in reg['cohorts'][alias].items() if (float(k)<21)!=faint)
            if all('cmd' in v for v in vals):
                assert count==sum(v['cmd'] for v in vals)
            sel=[sum(x[k] for x in vals) for k in ['matched','joint','recommended','competition']]
            write(f"|{zh}|{['亮','暗'][faint]}|{count}|{sel[0]}|{sel[1]}|{sel[1]/count:.2%}|{sel[2]}|{sel[3]}|")
    write('固定联合中保留历史两历元身份。另列联合多历元和推荐层。以上均为已发布光度父样本内的关联与筛选，'
          '无法反映源提取漏检。竞争列来自既有近邻标记，缺少未分辨伴星的真值。')
    write('## 控制源的空间与组覆盖')
    write('![图 5a](../figures/v224/05a_cluster_sky.png)')
    write('图 5a　[PDF](../figures/v224/05a_cluster_sky.pdf)。等距方位投影，东向向左。'
          '左两列为全景，右两列为近景。每对列分别给东、北中位残差。'
          'CMD 目标减星团外参，Gaia 控制星减相同采样与权重下的 DR3 轨迹，光谱与留出星系减零。'
          '亮星采用历史独立 test 面板，光谱与星系用项目观测 r∈[21,23)。'
          '角格宽分别 0.5°、0.125°，每格至少 10 个源，超范围点保持原值统计。'
          '青、棕轮廓标记星团实际扫描和晚端曝光中至少有 5 个实测面板身份的半宽格，线宽随平均杠杆增大。'
          '白区无足够统计，轮廓不代表完整 CCD 足迹。紫色虚线为 RING 32 的 3211 格。')
    write('|类别|全景人数 / 进入图格|近景人数 / 进入图格|\n|---|---:|---:|')
    for key,l in [('CMD','CMD'),('Gaia','Gaia'),('confirmed','确认 QSO'),('other','其余 QSO'),('held','留出星系')]:
        rows=[d['spatial'][k]['points'][key] for k in ['wide','zoom']]
        write(f"|{l}|"+'|'.join(f"{r['n']} / {r['shown']}" for r in rows)+'|')
    write('以下用项目观测 r，左闭右开。单元给人数 · 两轴中位；小于 5 人只给人数。'
          '3211 是定位格。按星团同一物理 run × camcol 和同一 NSC 曝光各至少一组缩窄，'
          '再要求离团心 <0.5°、观测 g−i 位于固定成员中央 80% 颜色范围。'
          '曝光身份来自与 fit_ids 同次序的已签发组数组。每个半径独立取球面范围。')
    write('|类别|r|3211|3211 共早晚组|0.5° 共早晚组|0.5° 再限颜色|来自团区块 / 全格|\n|---|---|---|---|---|---|---:|')
    for key,zh in TAGS.items():
        for mag,q in d['fields'][key].items():
            cells=[q['grid'],q['grid_conditions']['both'],q['deg05_conditions']['both'],q['deg05_conditions']['both_colour']]
            write(f"|{zh}|{mag}–{int(mag)+1}|"+'|'.join(map(stat,cells))+f"|{q.get('in_ngc_origin',0)} / {q['grid']['n']}|")
    write('确认样本已经在历史实验中使用。其余光谱剔除确认身份。光谱总样本混合不同覆盖、亮度和条件，'
          '其分量中位数不能对确认组和其余组中位数作人数加权。完整表还列 0.21°、1°、有无相同早扫、'
          '身份可回接数及分来源块人数，不能拿整个 3211 格的中位数直接扣到目标环。')


    write('**为何确认与全光谱的方向不同。** 两档确认 QSO 全部来自团区的两个来源块。其余 QSO 在格内的东向中位为 +1.200、+1.320，'
          '而同早晚组且在 0.5° 内只剩 8、2 个。在 0.21° 内两档各有 6 个光谱 QSO，全部属于确认样本。'
          '全光谱改用 0.5° 共组后两档分别为 −2.560、−3.124。格内样本空间分布及测量组合足以改变表面结论。'
          '即使要求共早晚组，在 3211 格与 0.5° 内仍可相差数 mas/yr；无法单靠这项比较区分位置梯度与光谱差异。'
          '22–23 等原留出标签有 51 个，含 5 个 QSO，互斥留出 46 个才复现原值。')
    write('## 早扫和晚端的有符号响应')
    a=d['replay']
    cnt=d['rows']
    write(f"冻结的 v2.20 角色表只给出本场 CMD 目标的 {a['visits_n']:,} 次测量。"
          f"用历史 DR3 test 和签发成员原始检测另追踪 {d['nvisits']:,} 次实测，含 "
          f"{cnt.get('test',0)} 颗 Gaia 恒星、{cnt.get('QSO',0)} 个光谱 QSO 和 "
          f"{cnt.get('held',0)} 个留出星系。静止源包括两块来源区及关联到局部预测的控制源，"
          f"与 J 签发值最大逐轴差 {d['parity']:.2g} mas/yr。"
          "以下区分历史代表标签与实际拟合组。每源只留一个早扫和一个晚夜标签会丢失其他观测，"
          "逐组归因使用全部 fit_ids。")
    write('|样本|源数|检测数|代表早扫 / 晚夜|实际 SDSS run|实际 run × camcol|实际 NSC 曝光|实际 NSC 夜|\n|---|---:|---:|---|---:|---:|---:|---:|')
    for k,l in [('full','环及旁场'),('ring','目标环'),('off','旁场')]:
        v=d['ledger'][k]
        write(f"|{l}|{v['n']}|{v['visits']}|{v['first_run']} / {v['last_night']}|{v['scans']}|{v['run_cam']}|{v['exp']}|{v['nights']}|")
    e=d['exclusions']
    removed=sum(e['removed'].values())
    write(f"独立投影前移除 {removed} 个控制源，包括 6 个 QSO 标签和 3 个星系标签与 CMD 身份重合。"
          f"共用检测记录为 {e['shared_visits']}，控制内重复记录为 {e['duplicate_visits']}。原口径的光谱与星系格内统计只作复原，保持原分母。"
          "只要一条检测冲突就整源退出。P1 实际局部控制中没有上述冲突，既有预测全部保持封签。")
    write('Gaia 控制采用历史排除重复、多星及可疑五参解的独立 test 身份。'
          '已保存的位置传播以 TT 实际 MJD、地球重心位置和五参预测。'
          '观测与预测用相同时刻和 J 的终权投影至地基四参数。'
          '单星全部历元共用五个白化扰动。静止源不知绝对位置，固定零运动后消去每源加权位置。'
          '群体目标仍各自拟合自由运动。')
    write('|对照|联合数|平均差|早端|晚端|平均闭合余项|最大绝对余项|\n|---|---:|---:|---:|---:|---:|---:|')
    for k,l in [('test','Gaia'),('QSO','QSO'),('held','留出星系')]:
        h=d['control_pm'][k]
        if 'pm' not in h:
            continue
        write(f"|{l}|{h['n']}|{en(h['pm']['mean'])}|{en(h['early'])}|{en(h['late'])}|{en(h['remaining'])}|{fmt(h['max_masyr'],7)}|")
    write('上表早端、晚端为各次位置残差经两轴响应矩阵投影后的有符号均值。静止源两端拆分取决于位置原点，'
          '只能解释端间台阶。下表采用同组 Gaia 控制星的位置残差中位数。每个物理组至少 5 颗。'
          '不足的组不外推，其未知贡献保留在余项。每行满足星团实测偏差 = 早端投影 + 晚端投影 + 余项。'
          '支持列为响应矩阵范数总量中可预测的比例，亮暗差可能因相消与单组不同。')
    write('|控制层|星数|对象|支持|实测|早端投影|晚端投影|余项|预测和 95% 区间|\n|---|---:|---|---:|---|---|---|---|---|')
    for condition,label in [('all','全部'),('inner','<0.5°'),('outer','≥0.5°'),('r18','r≥18')]:
        h=d['prediction'][condition]
        for key,l in NAMES.items():
            q=h[key]
            s='—' if not any(h['used']) else en(q['source_ci'][0])+' 至 '+en(q['source_ci'][1])
            write(f"|{label}|{h['n']}|{l}|{pct(q['coverage'])}|{en(q['target'])}|"+'|'.join(map(en,q['early_late_left']))+f"|{s}|")
    write('预测区间将同一颗 Gaia 星在各曝光上的权重一起重抽 1,024 次，给每组中位数重新投影。'
          '五参传播及 DR2 标定与 DR3 共享信息的不确定度另列，未与已经含测量噪声的区间重复合并。'
          '亮星差分不能自动转移到暗星。缺乏锚点的公共位置平移近似落在零响应方向。')
    write('511 个 Gaia 对照中有 508 个与星团共用至少一组，观测 r 中位 18.70。'
          '前一张投影闭合表的 372 个联合源须同时具备两端，因此人数不同。所有 25 组在两种半径条件下各有至少 5 颗 Gaia 控制星。'
          '对亮、暗组，早扫的东向投影随内外场切换分别变化约 4.09 和 4.24，晚端变化均不足 0.04。'
          'S2 的亮组贡献从 −0.93 变到 +1.61，暗组从 −0.69 变到 +1.19。'
          'S1 和 S6 也一起换号。位置、亮度、拥挤和星群组成仍可能混杂，无法把这归结为单一扫描或 DCR。')
    write('|控制层|目标|SDSS r|DECam g|DECam r|DECam z|晚端相关敏感性 σ 范围|\n|---|---|---|---|---|---|---|')
    labels=['APO/r','DECam/g','DECam/r','DECam/z']
    names=sorted((k for k in d['groups'] if k[1:].isdigit()), key=lambda k:int(k[1:]))
    kinds=np.array([d['groups'][k]['kind'][0] for k in names])
    for cond,label in [('inner','<0.5°'),('outer','≥0.5°')]:
        for key,title in NAMES.items():
            q=d['prediction'][cond][key]
            band_pm=np.array(q['group_prediction'])
            v=[band_pm[kinds==k].sum(0) for k in labels]
            np.testing.assert_allclose(np.sum(v,0),np.sum(q['early_late_left'][:2],axis=0),atol=1.e-10)
            s=q['late_rho_sensitivity_se']
            write(f"|{label}|{title}|"+'|'.join(map(en,v))+f"|{en(s[-1])} 至 {en(s[0])}|")
    write('这是同一响应按波段的另一种拆分，不能与早晚预算再次相加。'
          '末列用晚端按控制星重抽与按 DR3 五参扰动两种幅度的差与和，给出相关系数 +1 到 −1 的敏感范围。'
          '它只体现这一位置预测环节的假设，不能反推出实际 DR2–DR3 协方差。')
    write('|组|波段|成员人数|亮 / 暗杠杆|Gaia 人数|Gaia 位置差 (mas)|亮 / 暗失去联合|亮删组 Δμ|暗删组 Δμ|\n|---|---|---:|---|---:|---|---|---|---|')
    for k,x in d['groups'].items():
        b,f=x['bright'],x['faint']
        def remove(row):
            return en(row['fixed_refit'][2:]) if 'fixed_refit' in row else '—'
        write(f"|{k}|{', '.join(x['kind'])}|{x['n']}|{en([b['lever'],f['lever']])}|{x['test']['n']}|{en(x['test']['pos'].get('median'))}|{b['lost']} / {f['lost']}|{remove(b)}|{remove(f)}|")
    write('杠杆为单次原生角位置对两轴斜率的响应矩阵范数，按该源各次范数和归一，再取中位。'
          '删组只比较被该组命中、剩余成员仍有两端时间信息的同一批目标，沿用八层权重在可比较者中归一。'
          '相机合并行按测量统计位置，ID 数按星去重。失基不赋零。')
    write('S2 覆盖 668 颗亮星和 417 颗暗星，删去它会让 541 和 249 颗失去联合时基。'
          '对仍有完整时基者的变化，不能外推给这些失基者。全部 APO 或 DECam 一起删去会让全部 1520 颗失基，'
          '因此单纯的删相机检验无法确定两端各自贡献。')
    write(f"在 {a['n_injection']} 条真实时间序列逐轴加入早端 +10 mas 台阶，直接拟合和 H 的最大差为 "
          f"{fmt(a['step_fixed_robust_max'][0],8)} mas/yr。加入 (+2, −1) mas/yr 运动后，"
          f"固定与重估稳健权重的最大偏差分别为 {fmt(a['step_fixed_robust_max'][1],8)}、"
          f"{fmt(a['step_fixed_robust_max'][2],8)} mas/yr。该检验保留固定检测身份。")
    write('## 预测、亮暗差及旁场')
    write('![图 5b](../figures/v224/05b_cluster_response.png)')
    write('图 5b　[PDF](../figures/v224/05b_cluster_response.pdf)。上排为目标环同组 Gaia 残差投影，实心与空心分别用近场和外场控制。两轴纵标不同。跳号为仅旁场使用的组。'
          '中排为删组响应，短横与数据点连接固定权与重拟合，未显示者缺少可比解。'
          '下排是光度亮组 B、暗组 F、暗减亮，在目标环及旁场的两轴偏差。'
          '误差条为成员分层重抽和同步误差下的条件 95% 区间。带符号的旁场差非星团真值检验。')
    write('|样本|亮度|人数|支持 / 局部|J 偏差|低阶后|局部后|局部对 J 的改变量及条件 95% 区间|\n|---|---|---:|---:|---|---|---|---|')
    for name,method,label in [('all','raw1','未配平'),('all','matched1','八层'),('multi','matched1','多历元'),
                              ('recommended','matched1','推荐'),('all','off','旁场'),('all','background0.5','扣旁 ×0.5'),
                              ('all','background1','扣旁 ×1'),('all','background1.5','扣旁 ×1.5')]:
        for k,l in NAMES.items():
            x=d['sets'][name][method][k]
            st='background' if method.startswith('background') else 'off' if method=='off' else 'matched1'
            count=d['local']['/'.join([name,st,k])]
            write(f"|{label}|{l}|{x['n']}|{x['supported']} / {count}|{en(x['J']['offset'])}|{en(x['low']['offset'])}|{en(x['local']['offset'])}|{val(x['local'],'change')}|")
    write('上表只比较已冻结预测与签发值，所有成员包含回退。环内低阶有支持的 1,519 个目标只有 858 个获得局部项。按四象限 × 半径 0.145° 内外，以层内亮暗较少人数共同加权。'
          '旁场用带符号面积权；乘数改变污染量，不重新择员。选择与最终运动无关。'
          '重抽在亮度、方位、径向分层和目标或旁场内保持总权，变化区间条件于冻结控制和预测。')
    write('|样本|亮度|J 矢量模|低阶后|局部后|局部相对 J 的模变化及条件 95% 区间|\n|---|---|---:|---:|---:|---|')
    for method,label in [('matched1','八层'),('off','旁场'),('background1','扣旁 ×1')]:
        for key,title in NAMES.items():
            x=d['sets']['all'][method][key]
            q=x['local']
            write(f"|{label}|{title}|{fmt(x['J']['norm'])}|{fmt(x['low']['norm'])}|{fmt(q['norm'])}|"
                  f"{fmt(q['norm']-x['J']['norm'])} [{fmt(q['norm_change_ci'][0])}, {fmt(q['norm_change_ci'][1])}]|")
    write('**北向亮暗差的变化主要来自低阶项。** 从 +1.219 到 +0.917 是低阶项的贡献，加入局部项只再降至 +0.902。'
          '东向绝对偏差则在低阶项下略减，叠加局部项后增加。只看亮暗差会漏掉共同项。'
          '旁场权重从 0.5 到 1.5 时，原 J 北向暗减亮仍约 +1.13 至 +1.27，两档东向偏差始终低于 −2.8。')
    write('|条件|亮 / 暗有效数|J 暗减亮|局部后暗减亮|\n|---|---:|---|---|')
    for k,v in d['conditions'].items():
        if 'effective_n' in v:
            write(f"|{k}|{en(v['effective_n'])}|{en(v['diff']['J']['offset'])}|{en(v['diff']['local']['offset'])}|")
    write('逐项累加配平拥挤竞争、主导早扫、早端杠杆 0.1 档和 CMD 颜色 0.10 等。有效数按权平方和倒数。'
          '北向差在配平竞争后为 +1.192，控制主导扫描与杠杆后为 +1.053，再控制颜色后为 +0.751。最后只剩约 153 / 166 颗等效目标，无法据此断言颜色造成全部差值。没有独立径向速度或化学身份进入本次验收。')
    write('|量|J 独立 σ|同步 σ|局部预测最大 σ|J−Z 的 σ 敏感范围|\n|---|---|---|---|---|')
    for key,l in NAMES.items():
        h=z[key]
        limit='—'
        if 'J_minus_Z_se_bounds' in h:
            limit=' 至 '.join(map(en,h['J_minus_Z_se_bounds']))
        write(f"|{l}|{en(h['independent_se'])}|{en(np.sqrt(np.diag(h['synchronized_cov'])))}|{en(h.get('max_z_se'))}|{limit}|")
    write('独立项取 Σw²V。48 次公共实现在每次内先用有符号权重求和，再求协方差。'
          '外参误差东、北 0.005 / 0.004，相关系数 0.17，亮暗相减抵消。局部 Z 的源间未知相关按标准差三角上界处理。'
          'J−Z 方差含与 J 的交叉项，表列其敏感范围，未将共同噪声重复加到 E0。'
          '条件区间用于描述这个已知场，不代表星团绝对运动的跨场置信区间。')
    donors=d['donors']
    if donors['n']:
        write(f"独立静止点源控制共 {donors['n']} 个，形成 {donors['links']:,} 对目标–控制连接，"
              f"单个控制最多贡献给 {donors['source_uses'][-1]:.0f} 个不同目标。"
              f"按连接重建预测的最大差为 {donors['closure']:.2g} mas/yr。"
              f"其中 {donors['tracked']} 个控制有相同 J 检测可逐实现追踪。")
        write('|量|拟合系数 σ|控制去已追踪同步量后 σ|已追踪 J−Z 同步 σ|未追踪控制共同量 σ 上界|\n|---|---|---|---|---|')
        for k,l in NAMES.items():
            x=donors['matched'][k]
            a=[np.sqrt(np.maximum(0.,np.diag(x[key]))) for key in ['fit_cov','donor_cov_ex_draws','tracked_combined_cov']]
            write(f"|{l}|"+'|'.join(map(en,a+[x['untracked_common_upper']]))+'|')
        write('按控制身份合并同一目标群体的带符号权，再计算两轴协方差。低阶项的影响同时作用于目标和控制，'
              '在冻结的 15 mas/yr 径向截断处使用分段导数。重合的控制按同一实现扣除。'
              '未追踪控制的公共项上界以 E0 公共边际和未知相关估计，已经计入控制方差的量不重复相加。'
              '亮、暗组控制项每轴分别约 0.45、0.48，暗减亮的控制误差则约 0.045。共同项显著相消，使用单星方差除以星数会掩盖这种差别。')
    b,f=[d['conditions'][k] for k in ['False','True']]
    write(f"假设每轴独立本征弥散 1 mas/yr，简单均值量级为亮、暗 "
          f"{fmt(b['dispersion_se_per_1mas'])} / {fmt(f['dispersion_se_per_1mas'])} mas/yr。"
          f"实测环内位置梯度乘 0.21° 的边缘变化量级分别为 {en(b['edge_shift_at_021'])} 和 {en(f['edge_shift_at_021'])} mas/yr。"
          '该描述混合场星污染、视运动、真实成员动力学与测量梯度，没有把它从数据中扣除。')
    write('### 重现')
    write('在预测封签后依次执行 python -m deep_pm.cluster_v224 和 python -m deep_pm.clustercontrols_v224。公开[聚合数表](../results/summary/v224_cluster.json)'
          '包括组投影、删组、实际人数、条件重抽、外参敏感性、图格和私有输入摘要。[控制及分组表](../results/summary/v224_cluster_controls.json)独立保存补充控制及互斥星系口径，复现以其中同名区块优先。'
          '本地从仓库根运行 PYTHONPATH=src python scripts/v224-cluster-figures.py 和 python scripts/v224-cluster-report.py。')
    return '\n\n'.join(text).replace('|\n\n|','|\n|')+'\n'


if __name__=='__main__':
    path=D/'v224_cluster.json'
    result=json.loads(path.read_text())
    controls=D/'v224_cluster_controls.json'
    supplement=json.loads(controls.read_text())
    assert supplement['base']==hashlib.sha256(path.read_bytes()).hexdigest()
    result.update(supplement)
    target=ROOT/'reports/v224_cluster.md'
    target.write_text(make(result)+'\n聚合表 SHA-256 为 '+hashlib.sha256(path.read_bytes()).hexdigest()+'，补充表 '+hashlib.sha256(controls.read_bytes()).hexdigest()+'。\n')

