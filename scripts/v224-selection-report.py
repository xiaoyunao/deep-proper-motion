"""Build the P0 evidence tables from frozen public summaries alone."""
from pathlib import Path
import numpy as np
import pandas as pd
from deep_pm.io import read_summary,digest

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'
BINS={'bright':'<20','20':'20–21','21':'21–22','22':'22–23','23':'23–23.5'}
CUTS=['已知 r','SDSS 类型 6','星性 ≥0.8','无竞争','非参考训练','跨度 ≥10 年','双轴误差 ≤10']
REWEIGHT={'seen':'原域','effective':'同格等人数','mag':'再配档内 r','colour':'再配颜色','time':'再配时基和早扫次数',
          'camera':'再配相机','bands':'再配带组','shape':'再配点状响应',
          'scan':'同格同早扫','night':'同格同晚夜','same_pair':'同格同早扫和晚夜'}


def pair(x,n=3):
    return ' / '.join('—' if t is None else f'{t:+.{n}f}' for t in x)


def unique_ci(z):
    a=z.get('envelope',z.get('ci'))
    if a is None:return '—'
    return ' / '.join(f'[{u:+.3f}, {v:+.3f}]' if None not in (u,v) else '—' for u,v in zip(*a))


def table(header,rows):
    return '\n'.join(['|'+header+'|','|'+'|'.join(['---']+['---:']*header.count('|'))+'|']
                 +['|'+'|'.join(str(v) for v in row)+'|' for row in rows])+'\n'


def support_rows(j):
    a=pd.DataFrame(j['parent'])
    b=pd.DataFrame(j['validations'])
    for name,frame in [('联合多历元',a),('推荐候选',a[a.high_quality]),('确认 QSO',b[b.population=='confirmed']),
                  ('确认推荐',b[(b.population=='confirmed')&b.high_quality]),('留出星系',b[b.population=='galaxy'])]:
        for k in ['all','21','22']:
            v=frame if k=='all' else frame[frame.mag==k]
            def totals(prefix):
                return ' / '.join(f'{int(v[prefix+q].sum()):,}' for q in 'klm')
            yield [name,BINS.get(k,'全部'),f'{v.n.sum():,}',totals('has_'),f'{v.core.sum():,}',totals('times_')]


def summary(d):
    z=d['confirmation']['bins']
    body=['# P0　亮暗零点、推荐样本与同天区对照']
    body+=['[逐层统计](../results/summary/v224_selection.json) · [空间复算与协方差](../results/summary/v224_cells.json) · [作图数据和口径](../results/summary/v224_selection_figures.json)']
    body+=['## 1　同一套自行，改变入选对象后会怎样']
    u=z['flow']['22']['stages']['full_minus_all']
    body+=[f"**22–23 等确认 QSO 从 27,488 降至 3,141。** 推荐减母体的东、北中位差是 {pair(u['value'])} mas/yr，配对删组 95% 包络 {unique_ci(u)}。推荐层北向中位接近零，东向偏移却更负。每个留存对象仍用原 J，逐源自行变化严格为零。这里改变的是样本构成。"]
    body+=['主区为 `scan_zone=3 AND status=\'finite\' AND mode=\'joint_multi_epoch\'`。ICRS J2015.5，E 含 cos δ，N 指向北。静止源取 J 减零，以下自行和区间单位均为 mas/yr。项目观测 r 采用有效 NSC MAG_AUTO 中位数，无可用值则取 SDSS r modelMag。左闭右开，23.5 等已有硬截断。与光谱参考 r、星团消光改正 r₀ 分开。']
    cols=['全部 QSO','全部推荐','确认 QSO','确认推荐','留出星系']
    panels=[d['all']['bins'][k] for k in ('main','recommended')]+[z[k] for k in ('main','recommended')]+[{k:v['main'] for k,v in d['galaxies'].items()}]
    rows=[]
    for k,lab in BINS.items():
        for name,panel in zip(cols,panels):
            x=panel[k]
            if x['n']<10:continue
            ci=x['axis_ci']
            if 'envelope' not in ci and 'available' in ci:
                ci=ci['available']
                ci_txt=unique_ci(ci)+f" ({ci['n']:,})"
            else:ci_txt=unique_ci(ci)
            rows.append([lab,name,f"{x['n']:,}",pair(x['median']),ci_txt,pair(x['nmad'],2).replace('+',''),f"{x['p'][1]:.2f} / {x['centered'][0]:.2f}",f"{x['tail'][2][2]*100:.2f}%"])
    body+=[table('项目 r|群体|N|E / N 中位|中位 95% 包络 E / N|NMAD|原点 / 去中 P68|模长 >20',rows)]
    body+=['误差条为对 RING 16、代表早扫和代表晚夜分别整组删一所得 t 区间的最外包络。括号内为组键完整时的 N，若有缺键该区间仅描述完整子集。独立组少于 5 或无法估计时标 —。NMAD 为 1.4826 倍中位绝对偏差，描述分布宽度。23–23.5 等确认推荐仅 11 个，只作描述。P68 是二维向量长度的第 68 百分位，去中按同批两轴中位。']
    body+=['确认层 22–23 等两轴区间都排除零，却都越出 ±0.30。推荐层东向仍失败，北向过线。23–23.5 等推荐层 11 个均未超过 20，Wilson 95% 上界仍约 25.9%。']
    body+=['完整表另列算术均值、双侧各截 10% 的中心、P90 和 P95、固定 E0 单轴覆盖和二维椭圆覆盖。按源等权之外，`sky_equal` 给每个非空 RING 32 格同权，`e0_weight` 采用 1/(V_E+V_N) 并列出有效数和单源最大权重。加权中位与分位取累积权重首次达到阈值者。方差权重描述当前误差表下的使用情形，未计入跨源协方差。']
    rows=[]
    for k in ('21','22'):
        for name,panel in zip(cols,panels):
            x=panel[k]
            cov=x['E0']
            def pct(labels):
                return ' / '.join(f'{100*t[2]:.2f}' for t in labels)
            rows.append([BINS[k],name,pair(x['mean']),pair(x['trim10']),pair(x['sky_equal']['median']),
                         pair(x['e0_weight']['median']),pct([b[0] for b in cov['axis']]),
                         pct(cov['ellipse'])])
    body+=[table('项目 r|群体|均值|截尾均值|格等权中位|方差权重中位|1σ E / N %|二维 68 / 95 %',rows)]
    rows=[]
    for k in ('21','22'):
        for name,panel in zip(cols[:4],panels[:4]):
            x=panel[k]
            rows.append([BINS[k],name]+[f"{x['component'][str(i)]['n']:,}" for i in range(4)])
    body+=[table('项目 r|群体|参考分量 0|1|2|3',rows)]
    body+=['22–23 等确认推荐层的北向中位按源等权为 −0.005，格等权为 −0.186，条件方差加权为 +0.409。均值、P68、分量零点衡量不同性质。在某个权重下接近零，不能保证群体平均或换权后仍然成立。']
    body+=['确认两档只覆盖分量 0，不能把确认层的门槛结论推及分量 1–3。各分量不足 10 个对象仅列人数。']

    body+=['[图 1a](../figures/v224/01a_qso_selection.pdf)　上排为确认 QSO 实际二维计数，红三角与黑线给母体中位与 NMAD。中排以蓝圆表示推荐，用灰带标 ±0.30，删组区间单列。向下三角标记越出显示范围的下限。最下排显示散布。[图 1b](../figures/v224/01b_qso_conditions.pdf)　两主档确认 QSO 的观测颜色和星性分层。中位趋势空心表示人数 10–29 或区间不足，人数 <10 留空。图面截幅不改变统计。']
    body+=['## 2　谁能进入推荐层']
    for k in ('21','22'):
        v=z['flow'][k]['stages']
        rows=[]
        for mode,action in [('prefix','顺序加入'),('withdraw','单项撤销')]:
            for title,stat in zip(CUTS,v[mode]):
                b=stat['passed']
                r=stat['failed']
                row=[action,title,f"{stat['base']:,}",f"{b['n']:,}",f"{r['n']:,}",pair(b['median']),pair(r['median']) if 'median' in r else '—',
                     pair(stat['delta_pass_minus_base']['value']),unique_ci(stat['delta_pass_minus_base'])]
                rows.append(row)
        body+=['### 确认 QSO，项目 r '+BINS[k],table('方法|条件|分母|保留|退出|保留中位|退出中位|保留减分母|差的 95% 区间',rows)]
    for mode,which in [('prefix','顺序收紧'),('withdraw','其余条件固定')]:
        focus=z['flow']['22']['stages'][mode]
        v=np.stack([a['delta_pass_minus_base']['value'] for a in focus])
        strongest=[]
        for j,lab in enumerate(['东','北']):
            ix=np.argmax(abs(v[:,j]))
            strongest.append(f"{lab}向为{CUTS[ix]}（{v[ix,j]:+.3f}）")
        body+=[f"22–23 等{which}时，绝对值最大的单步变化，"+'，'.join(strongest)+'。']
    body+=['单项撤销的分母通过其余六条，重加该条得到完整推荐。两表差值方向相同。不同条件高度相关，顺序增量随顺序变化，撤一量也不能相加。样本完全相同时零差为恒等式。']
    rows=[]
    for k in ('21','22'):
        a=z['flow'][k]['balance']
        for variant,title in [('seen','全部'),('equal','同格等数'),('matched','再配亮度、颜色、时基、早扫、形态')]:
            b=a[variant]
            c=b.get('ge1',{})
            rows.append([BINS[k],title,' / '.join(f'{n:,}' for n in b['n']),c.get('cells',0),pair(c['value']) if 'value' in c else '—',unique_ci(c)])
    body+=[table('项目 r|配平|未入选 / 入选|共同格|入选减未入选|95% 区间',rows)]
    body+=['上表在同一天区按格等权，同时有入选和未入选者才贡献，至少各 1 人。此处是两个不相交子群之差，与前表“入选减母体”不同。稀疏格仅供诊断。配平按格及协变量固定散列等数抽取，细节见下。']
    focus=z['flow']['22']['balance']
    g=focus['matched'].get('ge1',{})
    if 'value' in g:
        match=pair(g['value'])
        before=pair(focus['matched']['before_1']['ge1']['value'])
        count=g['counts'][0]
        body+=[f"22–23 等在实际可配的 {g['cells']} 格内，原始入选减未入选差为 {before}，每组取 {count:,} 人后变为 {match}。配平无法检验未入共同域的对象。"]
    body+=['## 3　独立性、光度和分母']
    rows=[]
    for name,b in [('全部光谱',d['all']),('历史确认',d['confirmation'])]:
        rows.append([name]+[f"{b[k]:,}" for k in ['n','trained','ref_used','held','recommended','train_and_confirm','no_mag','no_spec_mag']])
    body+=[table('光谱层|物理身份|点源训练|参考训练|与留出重合|推荐|点源训练∩确认|缺项目 r|缺光谱 r',rows)]
    body+=['历史质量表已按光谱编号和物理身份双向唯一配对。确认层按原来源块确定，点源训练身份另查，掩码 16 只排除实际参考训练。单一留出星系在删除光谱重叠后计入。交叉角色见 `role_cross`，另列排除点源训练、参考训练及重叠留出身份的 `non_train_non_ref`。复用[全表唯一性](../results/summary/v223_identity.json)和[128 个冲突桶的原生检测核查](../results/summary/v223_native.json)，原桶未解决冲突三项均为零，运动修订样本 5,729,597 个原生检测全部唯一。此次同时复核所有质量表身份与索引的 J、r、掩码一致。不同源仍可共享观测组。']
    body+=['同时去掉点源训练、参考训练与留出重叠身份，21–22 和 22–23 等确认 QSO 仍有 46,299 与 27,359，东、北向中位为 −0.100 / −0.002 和 −0.277 / +0.270。最暗主档的偏移不依赖这部分重叠样本。']
    body+=['21–23 等推荐候选中，已有光谱 QSO 配对占 **501,635 / 23,542,832 = 2.13%**。给定 1,413,959 个该档光谱 QSO，通过推荐的是 **35.48%**。两者均受光谱选源和历史有效配对限制。未匹配的 23,041,197 条仍是候选。留出参考星系由形态等选取，不能替代光谱确认星系。独立亮星、HLC 与 GPS1+ 对照各受本身的覆盖限制。此配对表不提供足以把所有剩余对象细分为独立恒星及光谱星系的分类真值。']
    body+=['[历史局部光谱复核](../results/summary/v27_reference_spectral_classes_summary.json)的 14,063 个留出参考候选中，DESI DR1 Iron 给出 1,316 个光谱星系、14 个 QSO、2 个恒星、12,731 个未分类。该抽样早于正式签发，不可将此比例套到全域推荐层。[恒星外部匹配](../results/summary/v223_external.json)另有 HLC 1,279,475 和 GPS1+ 269,027 个签发配对，也不是 21–23 等推荐层的独立分类。上述分母不能相加或扣减。']
    body+=['在 NERSC 以只读 Catalogue 连接打开 v2.23 后，可按如下方式构造去已知光谱 QSO 的分析视图，不改 `stars` 或任何正式文件。','```python\ncat.db.read_parquet(str(cat.b / "v2.23/private_quality_frozen.parquet")).create_view("qso_pairs")\nrows = cat.db.sql("""\n    SELECT c.* FROM catalogue c\n    ANTI JOIN (SELECT physical_id FROM qso_pairs WHERE spec) q USING (physical_id)\n    WHERE c.high_quality AND c.r >= 21 AND c.r < 23\n""")\n```']
    body+=['### 项目 r 与光谱参考 r 的交叉']
    body+=['行按项目 r，列按光谱参考 r。变光、宿主、不同测光定义以及选择截断都能影响跨档比例。参考 r 也可能共享 SDSS 光度。']
    mlabs=list(BINS.values())+['≥23.5','缺测']
    a=d['confirmation']
    body+=[table('确认 QSO|'+'|'.join(mlabs),[[k]+[f'{v:,}' for v in row] for k,row in zip(mlabs,a['confusion'])])]
    rows=[]
    for k in ('21','22'):
        spec=a['spec_r'][k]
        rows.append([BINS[k],z['main'][k]['n'],pair(z['main'][k]['median']),spec['spectral']['n'],pair(spec['spectral']['median']),spec['both']['n'],pair(spec['both']['median'])])
    body+=[table('档|项目 N|项目 E / N|光谱 N|光谱 E / N|都在本档 N|共同 E / N',rows)]
    return body

def details(data):
    d=data['members']
    body=['### 真实多成员共享组复核']
    if not d['n']:
        return body+['未找到足够多确认 QSO 的原始处理块。']
    body+=[f"确定性选取 {d['origins']} 个历史来源块，条件为主档至少 40 颗原处理确认 QSO，按固定散列取前 24 块。星系每块至多 256。合计 {d['n']:,} 个对象，其中确认 QSO {d['confirmed']:,} 个。读回 {d['members']:,} 条拟合测量，重复身份 {d['repeated']}，未找到本地观测夜 {d['missing_nights']} 条。这里检验旧层的组敏感性，不代表整个足迹。"]
    groups={'early':'run × camcol','late':'NSC 曝光','night':'台址夜','large':'RING 8'}
    rows=[]
    photo=[]
    for tag,name in [('Q','确认 QSO'),('G','留出星系')]:
        for mag,x in d[tag].items():
            for k,lab in groups.items():
                y=x[k]
                if 'max_abs_shift' not in y:continue
                rows.append([name,BINS[mag],lab,y['n'],y['groups'],f"{y['ess']:.1f}",f"{100*y['concentration']:.1f}",pair(y['max_abs_shift']),unique_ci({'ci':y['sensitivity']})])
            for v in x['photometry']:
                photo.append([name,BINS[mag],v['source'].replace('|',' / '),v['n'],v['errors'],pair(v['p']).replace('+','') if v['p'] else '—'])
    body+=[table('对象|档|删除单元|N|组数|有效组数|最大组 %|最大绝对位移 E / N|删组范围估计 E / N',rows)]
    body+=['每次移除包含该真实物理组的全部成员，重算中位数。相同源可归入多个删除组，组数不等于独立次数。有效组数以组人数权重的平方和倒数计算，最大组占本档对象分母。重叠组的 t 缩放量是敏感度，不能解释为严格独立区间。台址夜沿用签发定义，将 TT 转 UTC、加台址经度并移至当地中午切日。四组共同曝光与同一时间组合的全天支持不能从首组代理推出。']
    body+=[table('对象|档|项目亮度来源|N|有误差|原表误差中位字段 P10 / P50 / P90，mag',photo)]
    body+=['这里的误差字段是原测光误差的摘要，不能当作变光或跨巡天测光差的误差。全域精简索引未带逐波段测光误差和各次亮度，来源审计限上述抽读。']
    return body


def spatial(cells,d):
    body=['## 4　611 个共同格中的两类亮暗差']
    body+=['以各格内 J 的两轴中位为起点。每类先做 22–23 减 21–22，再用 QSO 的亮暗差减去星系的亮暗差。各格等权，HEALPix RING NSIDE=32。下面的人数顺序是亮 QSO、暗 QSO、亮星系、暗星系。']
    rows=[]
    for k,label in [('confirmations','历史确认'),('all','全部光谱')]:
        for limit,z in cells[k].items():
            a=z['value']
            u=z['delete']['8']
            rows.append([label,limit,z['cells'],' / '.join(f"{n:,}" for n in z['counts']),u['groups'],pair(a[:2]),pair(a[2:4]),pair(a[4:6]),pair(u['se'][4:6]).replace('+','')])
    body+=[table('QSO|每格每类至少|格数|四类人数|父格|QSO E / N|星系 E / N|双差 E / N|标准误 E / N',rows)]
    body+=['每次同时删除同一个 RING 8 父格，保留两类、两轴的协方差。标准误等于删一读数的总体标准差乘 √(父格数−1)。数据在 30 人门槛下北向为 **+0.973485**，与任务提示 +0.974 相差约 0.000515，本文按公开像素表实算。门槛提高时格数和对象都变，不能把变化等同于降低噪声。']
    a=cells['confirmations']['10']
    rows=[]
    for k,title in [(4,'每格等权均值'),(6,'跨格中位'),(8,'四人数调和权均值')]:
        rows.append([title,pair(a['value'][k:k+2])]+[pair(a['delete'][str(u)]['se'][k:k+2]).replace('+','') for u in (4,8,16)])
    body+=[table('611 格|双差 E / N|RING 4 标准误|RING 8 标准误|RING 16 标准误',rows)]
    body+=['[图 2a](../figures/v224/02a_spatial_contrast.pdf)　同一 611 格，三行分别为确认 QSO、留出星系的暗减亮，以及二者双差。颜色限值 ±5，溢出保留实值，未支持区域留白。格中心仅为索引，不作为实测覆盖面积。']
    rows=[]
    for code,label in [('raw','历史四组'),('equal_n','各格等人数'),('recommended','QSO 推荐子集')]:
        z=d['historical_cells'][code]['ge10']
        rows.append([label,z['cells'],' / '.join(f"{n:,}" for n in z['counts']),pair(z['value']) if 'value' in z else '—',pair(z['rms']).replace('+','') if 'rms' in z else '—'])
    body+=[table('四组各 ≥10|共同格|四类人数|双差 E / N|暗 QSO RMS 原值 / 减亮 QSO / 减亮星系 / 减暗星系',rows)]
    body+=['格内四类等人数后，QSO 减暗星系使 RMS 从 3.659 升到 4.541，仍然恶化。减亮星系也从原来轻微改善变为恶化。不能把亮星系的表观优势全部归为同一项物理响应。推荐子集的格覆盖从 611 降至 48，跨格差异受有效域改变影响。']
    body+=['RMS 为二维格中位向量的模平方均值开方。原 611 格再扣同集最优常数（向量跨格算术均值）得到 3.412。暗星系直接相减引入了控制样本自身的噪声，等人数只统一格内样本量，未使单源测量噪声相等。此处使用历史已看样本，不构成修正采用检验。']
    return body


def match(data):
    body=['## 5　分离组成差异和共同支持损失']
    body+=['以下使用已见 611 格中的开发身份。排除预留区、参考训练、角色冲突及既有点源训练，QSO 还排除历史确认。与上表的历史实验独立列示。档内 r 以小数部分按 0.5 等分层，观测 g−i 步长 1 等，跨度步长 5 年并分单扫、多扫，随后匹配实际相机组合、滤光片组合和响应类别。每层去掉该项缺测及某组缺席的层，按固定身份散列取四组最小人数。保留者等权，因而按源计有效数等于保留人数。格间仍等权。早扫、晚夜和两端三行只匹配天区和索引中的首组代理，单独测试共同观测条件。']
    rows=[]
    b=data['matching']['both']
    for k,lab in REWEIGHT.items():
        z=b[k]
        x=z.get('ge10',{})
        y=z.get('ge1',{})
        p=z.get('before_10')
        v=p['ge10'] if p else {}
        rows.append([lab,' / '.join(f'{n:,}' for n in z['n']),y.get('cells',0),x.get('cells',0),
            pair(v['value']) if 'value' in v else '—',pair(x['value']) if 'value' in x else '—',unique_ci(x),
            pair(y['value']) if 'value' in y else '—'])
    body+=[table('步骤|入格前各组数|≥1 格|≥10 格|同格配平前|配平后|95% 区间|≥1 双差',rows)]
    body+=['开发样本中加入粗颜色分层，在同一 430 格内北向双差由 +0.716 降至 +0.391，幅度减少 0.325。再控制时基与扫描次数后，在 352 格、四组各 5,040 人中由 +0.692 降至 +0.327，区间跨零。若同时匹配响应分支，只余 10 格、每组 107 人。单独匹配首个 run 和夜，193 格内北向双差仍为 +1.395。结果支持组成和观测条件都重要，不支持把后者直接视为天测剩余校正量。']
    body+=['特别要注意分层后的连续协变量仍未完全配平。从原始开发域到各步配平后至少 1 人的支持域，两个项目亮度档的 QSO 减星系 g−i 标准化差异从 −1.66 / −1.12 变为颜色分层后的 −0.74 / −0.47、时基分层后的 −0.82 / −0.51。归因仍受颜色、宿主和仪器选择混杂。']
    body+=['[图 2b](../figures/v224/02b_matching.pdf)　前后均限制在本步配平后各类至少 10 人的同一组天空格。图中“前”为该域内原始开发样本。图左列数量分别是有效格数和配平后每组实际人数。上表最右列稀疏诊断允许每类 1 人，不足 5 个父块或支持不足时不作推断。完整机读表同时给各组入格后人数、档内亮度差、颜色、时基、重复率、点状、星性、k 次数的差和标准化差异。标准化差异的分母是两组总体方差均值的平方根。差值为亮减暗或 QSO 减星系。']
    rows=[]
    for k,lab in list(REWEIGHT.items())[:8]:
        v=[lab]
        for sample in ('qso','galaxies'):
            z=data['matching'][sample][k]
            x=z.get('ge10',{})
            v.extend([x.get('cells',0),pair(x['value']) if 'value' in x else '—',unique_ci(x)])
        rows.append(v)
    body+=[table('单类独立匹配|QSO 格|QSO 暗减亮|95%|星系格|星系暗减亮|95%',rows)]
    body+=['两类单独配平后的共同域可能不同，禁止将上表两列直接相减。更多协变量通常把比较限制在少数区域、特定滤光片组合或少数宿主形态中。任何剩余双差都表示两类的相对响应，不能单凭它分离 SDSS 早端、NSC 晚端、静态颜色或 DCR。']
    return body


def support(data):
    p=data['support']
    h=pd.DataFrame(p['validations'])
    rows=[]
    for mag in ('21','22'):
        g=h[(h.population=='confirmed')&(h.mag==mag)]
        for flag,desc in [(True,'点状响应'),(False,'非点状响应')]:
            t=g[g.pointlike==flag]
            rows.append([BINS[mag],desc,t.n.sum(),t[t.k_positive].n.sum(),t[~t.k_positive].n.sum()])
    return ['## 6　k、L、M 的实际作用支持',
        table('确认 QSO|生产响应|总数|有 k|无 k',rows),
        table('主层|r|N|至少一次 k / L / M 的对象数|核心测量次数|k / L / M 实际测量次数',support_rows(p)),
        '核心测量指生产标记的 DECam g/r/z 位置。k 可作用于点状及非点状两类，L、M 另依赖其各自可用条件。一次测量可同时满足多个条件，作用次数与投影到自行的杠杆不同。这里未由次数推断误差归因。']


def main():
    source=D/'v224_selection.json'
    cells=D/'v224_cells.json'
    data=read_summary(source)['results']
    body=summary(data)+details(data)+spatial(read_summary(cells),data)+match(data)+support(data)
    body+=['## 复现记录',
           '[逐源统计程序](../src/deep_pm/selection_v224.py)仅在 NERSC Slurm 环境执行 `python -m deep_pm.selection_v224`。新进程另传 `check`，逐档读原 J 重新核对推荐人数及 E/N 中位。已发布像素的[独立复算](../scripts/v224-selection-cells.py)、[制图](../scripts/v224-selection-figures.py)和[重建此表](../scripts/v224-selection-report.py)仅读公开汇总。',
           f'输入 SHA256 为 `{digest(source)}`（逐层汇总）、`{digest(cells)}`（共同格统计）。']
    body+=['**技术复核**　首次历史等数对照读取的冻结窄表缺失星性字段，触发中断。改由按同一物理身份回接的质量索引提供该字段，复用已完成统计，重新核对 611 格四类总数和原始双差。分母、角色、阈值及模型未改。']
    (ROOT/'reports/v224_selection.md').write_text('\n\n'.join(body)+'\n')


if __name__=='__main__':
    main()
