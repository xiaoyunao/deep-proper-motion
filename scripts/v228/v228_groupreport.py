"""Generate stellar supplement from public v228 group summaries."""
import argparse
import json
from pathlib import Path
import numpy as np


def value(x,d=3,sign=True):
    return '—' if x is None else format(x,('+' if sign else '')+'.'+str(d)+'f')


def f(x,d=3):
    return value(x,d,False)


def vec(x,d=3,sign=True):
    return '—' if x is None else ' / '.join(value(v,d,sign) for v in x)


def pair(x,d=3):
    return vec(x,d,False)


def iv(x):
    return '—' if x is None else '['+', '.join(value(v) for v in x)+']'


def check(a,msg):
    if not a:
        raise ValueError(msg)


def verify(s,n):
    check(n['release']==s['baseline_T'] and n['denominator']==1609,'input')
    check(s['ngc']['actual_hit']==n['matched'],'NGC footprint')
    check(s['ngc']['same_member_order']==n['per_source']['same_member_order'],'NGC order')
    for k,v in s['ngc']['old_T_overlap'].items():
        np.testing.assert_allclose(v,n['legacy_axes']['sets'][k]['motion'],atol=1e-5,rtol=0)
    g=s['clusters']
    check(len(g)==15,'15 clusters required')
    x=np.array([np.linalg.norm(np.subtract(u['profile']['published'],u['profile']['gaia'])) for u in g.values()])
    np.testing.assert_allclose([np.median(x),np.sqrt(np.mean(x**2))],
                               [s['table']['median_norm'],s['table']['rms_norm']],atol=1e-10,rtol=0)
    check(int((x>1).sum())==s['table']['over1'],'old norm')
    common=np.array([u['common']['subtracted']['norm'] for u in g.values() if u['qualified']])
    check(len(common)==s['equal']['n'],'net sample')
    if len(common):
        np.testing.assert_allclose(np.median(common,axis=0),s['equal']['median_norm'])
        np.testing.assert_allclose(np.sqrt(np.mean(common**2,axis=0)),s['equal']['rms_norm'])


def gaia_control(data,add,table):
    """Cross-check the independent DR3 readout and contrast field vs star coverage."""
    i=data['inputs']
    v=i['Xiao']
    allsets=data['sample']
    a=allsets['all']
    x=allsets['X_match']
    check(sum(j['eligible'] for j in i['cache'].values())==i['eligible']==i['ground'],'DR3 input count')
    check(i['unique']==i['ground'] and i['date_or_members_changed']==i['missing']==0,'DR3 lineage')
    check(i['ground']-i['competing']==a['n']==i['clean_same'],'DR3 cohort')
    check(v['accepted']==v['tight']==v['same_x_under_xpm']==x['n'],'DR3/X identity')
    check(v['unmatched']==allsets['not_X']['n']==a['n']-x['n'],'DR3/X attrition')
    for k,l in [('X_single','X_multi'),('X_r_lt18','X_r_ge18'),('X_only_B','X_nonB'),
                ('X_complete_support','X_partial_or_none')]:
        check(allsets[k]['n']+allsets[l]['n']==x['n'],'DR3/X partition')
    for z in allsets.values():
        if 'gain_pct' in z:
            np.testing.assert_allclose(z['gain_pct'],100*(1-z['T']['p68']/z['X']['p68']),atol=1e-10,rtol=0)
            check(z['X']['count20']+z['X_le20_T_gt20']-z['X_gt20_T_le20']==z['T']['count20'],'DR3/X tail')
    add('### 扩大亮星检验后，单星和场均的结论不同')
    eligible=sum(j['old_test'] for j in i['cache'].values())
    add(f'另取 [v2.15–v2.19 的 DR3 历史测试角色](../results/summary/v228/gaia/gaia.json)。'
        f'五批测试身份计数之和 {eligible:,}，限联合多历元、zone=3 和 15<r<21 后 {i["eligible"]:,}。'
        '要求地基与 Gaia 身份均唯一，DR3 单源标志正常、RUWE<1.4、可见期 ≥9、IPD 多峰比例 ≤2%、'
        '过量噪声显著性 <5、视差绝对值 <15 mas、自行模 <500 mas/yr。'
        '这些条件仅用于外检，未按地基自行筛选。')
    add(f'直接读 {i["partitions"]} 个签发分区，逐源检测身份、时刻与历史记录一致。'
        f'排除 {i["competing"]} 个竞争身份后，{a["origins"]} 个来源块内保留 {a["n"]:,} 颗、'
        f'{i["clean_visits"]:,} 次测量。J、T 各自重放值与各自签发值的最大逐轴差为 {max(i["pm_max_abs_diff"]):.2g}。'
        '本组与前表的 1,612 颗历史对照口径不同，可能重叠。未按全天恒星母样本的选择概率加权。')
    add('按每次 TT 时刻和地球在太阳系质心系中的位置，以 DR3 位置、自行和周年视差求地心视方向。分别冻结 J、T 的测量终权，'
        '在对应时刻拟合 DR3 预测轨迹，再经各自的影响矩阵和坐标变换传播完整五参数协方差。'
        '同一颗星各历元共享五参数误差，先合并响应再求协方差。X 只按其早晚有效历元求差分运动及五参数响应。'
        f'单次预测对缓存的位置最大差 {i["epoch_mas_max"]:.3g} mas。'
        '下表 P68 和 P95 针对地基运动减去相应的 DR3 视运动，椭圆采用地基加 DR3 误差。'
        'X 的地基误差只取两轴对角项，J 在此检验没有可比的椭圆。NSC 与 Gaia 有上游定标关系，未估计二者间交叉协方差。')
    add(f'将 DR3 传播至 X 的晚期时刻，配对采用位置，无额外的光度或运动差门槛，'
        f'两向最近且距离 ≤1″、次近距离差均 >0.3″ 的地基 X 只有 {x["n"]:,}/{a["n"]:,}'
        f'（{100*x["n"]/a["n"]:.2f}%），其余 {v["unmatched"]:,} 颗仍用于 J 与 T 的对照。'
        f'配对中位距离 {v["median_distance_mas"]:.2f} mas，收紧至 0.5″ 仍有 {v["tight"]} 颗，'
        f'换用 X 的自行传播至 J2015.5 后 {v["same_x_under_xpm"]} 颗保持同一匹配。'
        f'把位置向东移 10″ 有 {v["control10"]}/{a["n"]:,} 个通过 1″ 条件。'
        '错位在整批 DR3 星上实施，反向竞争也只在该面板内判断。不能据此直接估算 650 个近距匹配的污染比例。')
    add(f'此处仅比较 X 的地基行，排除了原表直接给 Gaia 自行的记录。'
        f'这 {x["n"]} 颗的中位 r 和时基为 {x["r_median"]:.2f}、{x["baseline"]:.2f} 年，'
        f'整组为 {a["r_median"]:.2f}、{a["baseline"]:.2f} 年。'
        f'共同层中占比最大的天空块有 {100*x["peak"]:.1f}% 的源。'
        '因亮度、覆盖和是否有地基行都影响选择，不能将其改善比例推到全部亮星或更暗恒星。')
    rows=[]
    for title,idx in [('全部','all'),('无 X','not_X'),('共同','X_match')]:
        s=allsets[idx]
        for tag in ('XJT' if idx=='X_match' else 'JT'):
            z=s[tag]
            rows.append([title+' '+tag,s['n'],f(z['p68']),f(z['p95']),z['count20'],
                         vec(z['median']),pair(z['nmad']),pair(z.get('cov1')),pair(z.get('ellipse')),
                         f(z['parallax_effect_p68'])])
    table(['面板','N','P68','P95','>20','中位','NMAD','1σ 实含率','椭圆 68% / 95%','历元项'],rows)
    add('历元项是按相应时序传播的视运动与直接使用 DR3 自行之差模的 P68。'
        f'共同层若直接用 DR3 自行，X、J、T 的差模 P68 分别为 {pair([x[k]["direct"]["p68"] for k in "XJT"])}。'
        '纳入视差和实际时序后，三者相对顺序不变。')
    rows=[]
    for tag,lab in [('X_match','共同'),('X_single','单扫'),('X_multi','多扫'),('X_only_B','B'),
                    ('X_nonB','非 B'),('X_r_lt18','r<18'),('X_r_ge18','r≥18'),('X_complete_support','全支持')]:
        z=allsets[tag]
        rows.append([lab,z['n'],z['origins'],z['blocks'],f(z['effective_blocks'],1),
                     pair([z[k]['p68'] for k in 'XJT']),value(z['gain_pct'],1),
                     iv(z['bootstrap95']['gain_pct']),vec(z['T']['median'])])
    table(['共同层','N','来源','天区','有效数','P68 X/J/T','改善 %','块重抽 95%','T 中位'],rows)
    add(f'按 J2015.5 的 HEALPix NSIDE=8 RING 天区成对重抽 {data["draws"]:,} 次，种子 {data["seed"]}。'
        '天区有效数为块人口份额平方和的倒数，用来描述样本集中度。'
        f'全部亮星占 {a["blocks"]} 块、有效 {a["effective_blocks"]:.1f} 块。'
        f'共同层占 {x["blocks"]} 块、有效 {x["effective_blocks"]:.1f} 块，仅 {x["nets"]} 个参考分量。'
        '重抽区间没有消除共享参考网的共同偏差。非 B 的支撑尤其集中，不作独立总体推断。')
    add(f'共同层中，T 比 X 的 P68 小 {x["X_minus_T"]:.3f}，'
        f'95% 块区间 {iv(x["bootstrap95"]["X_minus_T"])}。'
        f'但 X 的 >20 个数为 {x["X"]["count20"]}，T 有 {x["T"]["count20"]} 个。'
        '这一小样本只支持中心散布上的收益，无法确认极端尾部同步改善。'
        f'全部亮星的 T 中位偏差 95% 块区间，东向 {iv(np.array(a["bootstrap95"]["T_EN"])[:,0])}，'
        f'北向 {iv(np.array(a["bootstrap95"]["T_EN"])[:,1])}。两者仍偏负，不据此平移目录。')
    rows=[]
    for title,key in [('全部','field_T'),('共同','field_common_T')]:
        z=data[key]
        q=z['raw']
        se=z['median_se_E_N']
        check(q['n']==q['ncov']==z['fields'],'DR3 field coverage')
        rows.append([title,z['fields'],z['n'],f(z['field_size'][1],0),vec(z['average_EN']),pair(q['nmad']),
                     f(z['rms']),pair(se['combined']),pair(q['cov1']),pair(q['ellipse'])])
    table(['场均','场','星','人数中位','场均值','场间 NMAD','模 RMS','预计 σ 中位','1σ 实含率','椭圆 68% / 95%'],rows)
    z=data['field_T']
    se=z['median_se_E_N']
    add('以来源块和参考分量分别成场，要求至少 10 颗。同场平行移动至中心后等权均值，跨场等权。'
        '表中多个场可以共享参考网。各场独立项、同网 48 份同步扰动、外部五参数项的单轴标准误中位数分别为 '
        + '、'.join(pair(se[k]) for k in ['independent','common48','external5'])+
        '。各项在每场的方差层面合并后再取中位。外部星间误差暂按独立处理。')
    add(f'单颗亮星的形式区间偏宽，场均量却覆盖不足。每场人数中位数为 {z["field_size"][1]:.0f} 颗。'
        f'场间 T−DR3 的模 P68、P95 为 {z["raw"]["p68"]:.3f}、{z["raw"]["p95"]:.3f}。'
        '同网扰动已经计入，仍有未解释的场间差异。不能把单星标准误除以人数平方根后当作绝对运动精度。'
        '这些数值仅刻画当前亮端测试场，不能直接充当星团或暗星场的统一误差底。')


def mk(s,n,side=None,gps=None,label_note=None,gaia=None):
    lines=[]
    def add(*words):
        lines.extend(words)
        lines.append('')
    def table(cols,rows):
        toline=lambda r:'| '+' | '.join(map(str,r))+' |'
        add(toline(cols),toline(['---']+['---:']*(len(cols)-1)),*[toline(r) for r in rows])
    eq=s['equal']
    c=s['clusters']
    names=sorted(c,key=lambda name:c[name]['profile']['center'][0])
    good=[name for name in names if c[name]['qualified']]
    t=s['table']
    ng=s['ngc']
    u=n['transported']['sets']['matched1']
    d,u0=np.asarray(u['bias']),np.asarray(u['motion'])
    v=np.asarray(u['se'])
    flag=['通过' if z else '未通过' for z in [np.max(abs(d[:,0]))<1,abs(u0[-1,1])<.5]]
    star=s['stars']
    outcome='均未通过' if flag[0]==flag[1]=='未通过' else '分别'+flag[0]+'、'+flag[1]
    add('# v2.28　星团与真实恒星的同源检验',
        '',
        f'**NGC 5466 的绝对运动验收结果**　亮、暗两组的东向偏差分别为 {vec(d[:,0])} mas/yr，'
        f'北向暗减亮为 {value(u0[-1,1])} ± {f(v[-1,1])} mas/yr。预先登记的东向两组同时小于 1、'
        f'北向差小于 0.5 的绝对值要求{outcome}。'
        '这些门槛检验样本点估计，条件标准误以外仍有空间偏差和场星污染。')
    add('X 代表 Xiao 2025 地基行，J 为对应母表自行，T 为 v2.27 签发的双端 T / W0 / repeat，附加平移为零。'
        '下文自行和标准误均为 mas/yr，双数按东、北顺序。'
        '原始统计见[星团和恒星](../results/summary/v228/v228_groups.json)、[直接读取 NGC 5466](../results/summary/v228/ngc5466_direct.json)。')
    add('## 1　十五个视场中有多少可以直接配对')
    add(f'[Xiao 2025 附录 B 表 2](https://arxiv.org/html/2405.04016v2#A2.T2) 的 15 团等权，'
        f'原表减同表 Gaia 的残差模中位数为 {t["median_norm"]:.6f}、RMS 为 {t["rms_norm"]:.6f}，'
        f'{t["over1"]}/15 团大于 1。两轴绝对偏差中位数为 {pair(t["median_abs_axes"])}。'
        '沿用了表中团心、MWSC 半径和 Gaia 外参，还记录了消光、距离模数及金属丰度。'
        '未取得原逐星成员、逐团 PARSEC 轨迹及完整估计脚本，不能逐人复现原表或将新筛出的成员等同于原论文成员。')
    add('成员试验用观测 r 在 [19,23) 内、有 g−i 的 A 源。以表列半径 R 的 0.1–1 倍为目标环，'
        '1.6–√3.55 倍为旁场。在 v2.4 参考与时基掩膜内按 0.005° 子格积分实际面积，α 为目标与旁场的面积比。'
        '物理 ID 末位为偶数的半样本，每 0.5 等在 −0.4≤g−i<2.4 内固定净超额最大的 0.2 等色格，超额须为正。'
        '只统计另一半，不按自行、与团均值的距离或测得的收益筛星。'
        'X 的 DESI 行要求位置、运动和两轴正误差有效，剔除绝对值达到 10⁵ 的极端编码，按实际历元传播至 J2015.5。'
        '与 J 位置双向最近匹配，≤1″ 且双向次近差都 >0.3″，另测 0.5″ 与东偏 10″ 的位置负控。')
    x=s['Xiao']
    add(f'对历史 FITS 的 {x["rows"]:,} 行做一次分段粗筛，覆盖星团和恒星面板的候选窗及邻域。'
        f'窗内 {x["local"]:,} 行，DESI {x["desi"]:,} 行，天测和历元可用 {x["epoch"]:,} 行。'
        f'{x["span_check"]:,} 行的独立时基相差小于 0.02 年。以下“共同”均要求实际 X、J、T 三路都有解。')
    if label_note:
        add(label_note)
    add('两环各自几何支持至少 50%、共同目标 ≥30、旁场有源、净人数 n−αb 大于 4√(n+α²b) 才进入汇总。'
        'n 和 b 是共同目标与旁场人数。支持分数仅计天空几何，无法补偿拥挤、近邻竞争和不同亮度的探测损失。'
        '“无 X”指没有唯一可靠配对，包含歧义。数目不足 5 的细分格不报告运动。')
    rows=[]
    for k in names:
        q=c[k]
        p=q['profile']
        cm=q.get('common',{})
        a=q.get('retained_on',{})
        b=cm.get('on',{})
        m=b.get('n',0)
        if q.get('qualified',False):
            reason='通过'
        elif 'on' not in q:
            reason='无 A 或无 X'
        elif 'common' not in q:
            reason='几何缺失'
        else:
            tests=[(min(q['coverage'])<.5,'几何'),(m<30,'人数'),
                    (cm['off']['n']<1,'旁场'),(cm['net']<=4*cm['noise'],'超额')]
            reason='、'.join(k for v,k in tests if v)
        rows.append([k,p['published_n'],pair(q.get('coverage'),2),q.get('on',{}).get('n',0),a.get('n',0),
                   str(m)+' / '+str(cm.get('off',{}).get('n',0)),a.get('n',0)-m,
                   f(cm.get('net'),1),b.get('close_2arcsec','—'),b.get('single','—'),
                   f(b.get('baseline'),1),b.get('support','—'),reason])
    table(['星团','原表','两环支持','A 目标','CMD','共同目标 / 旁场','无 X','净数','邻距 <2″','单扫','时基年','全支持','判定'],rows)
    add('A 目标为候选窗内落在目标环的全部 A 行。CMD 列已限几何、测光和奇数检验半样本。'
        '右四项统计共同目标的近邻数、单扫数、时基中位数和所有访次都有局部参考支持的人数。')
    add('## 2　同一批候选的团均运动')
    if good:
        old=np.array([t['norm_by_cluster'][k] for k in good])
        add(f'共 {len(good)}/15 团通过。仅这些团的论文表值残差模中位数、RMS 为 {f(np.median(old))}、'
            f'{f(np.sqrt(np.mean(old**2)))}。采用相同成员和权重后，X / J / T 的等团权模中位数为 '
            f'{pair(eq["median_norm"])}，RMS 为 {pair(eq["rms_norm"])}。T 的残差模较 X 小的有 '
            f'{eq["better_T"]}/{len(good)} 团。')
        cohort=[c[k]['common'] for k in good]
        ns=[sum(q[region]['n'] for q in cohort) for region in ('on','off')]
        bright=np.array([q['subtracted']['bias'] for q in cohort])
        count_over=np.sum(np.linalg.norm(bright,axis=2)>1.,axis=0)
        worse=[k for k in good if c[k]['common']['subtracted']['norm'][2]>=c[k]['common']['subtracted']['norm'][0]]
        axis=np.sqrt(np.mean(bright**2,axis=0))
        add(f'这些团共有 {ns[0]:,} 条目标和 {ns[1]:,} 条旁场配对记录。残差模超过 1 的团数为 '
            f'{pair(count_over,0)}。X、J、T 的逐轴 RMS 依次为 '
            f'{pair(axis[0])}、{pair(axis[1])}、{pair(axis[2])}。'
            f'未见 T 优于 X 的团为 {"、".join(worse) or "无"}。')
        if len(good)>1:
            loo=eq['leave_one_out_T_minus_X']
            add('按团成对重抽 4,000 次，种子 2285466。'
                f'T 与 X 模中位数之差的 95% 区间为 {iv(eq["T_minus_X_95"])}，'
                f'逐团剔除后的范围为 {iv([min(loo),max(loo)])}。'
                f'T 对角标准化残差的中位数为 {vec(eq["standardized_T"])}，'
                f'条件 68% / 95% 椭圆实含率为 {pair(eq["coverage_T"])}。'
                '分母是通过的团数。重抽反映样本构成，几何相邻团仍可能共享观测。')
        if len(good)==7:
            add('七团配对的中心估计倾向于改善，重抽区间仍包含零。七团的 T 残差模均超过 1，'
                '68% 椭圆没有覆盖任何一团，95% 椭圆也只覆盖 3 团。不能据此认证小视场绝对零点。'
                '这些误差包括成员污染及真实运动分布的影响，不能将团间 RMS 直接作为单源天测底噪。')
            fields=[q['subtracted'] for q in cohort]
            pred=np.stack([np.diag(np.asarray(d['T']['full'])+d['external_cov']) for d in fields])
            shared=np.stack([np.diag(d['T']['shared']) for d in fields])
            mixed=bright[:,2,:]**2-pred
            omit=np.sqrt(np.maximum(0.,(mixed.sum(0)-mixed)/(len(fields)-1)))
            add(f'等团权计算，T 形式协方差与表列 Gaia 方差之和的均方根为 {pair(np.sqrt(pred.mean(0)))}，'
                f'其中 T 同网公共项为 {pair(np.sqrt(shared.mean(0)))}。'
                f'逐团以残差平方减去预测方差，先跨团平均再开方，得到 {pair(np.sqrt(mixed.mean(0)))}。'
                f'逐团撤去范围，东向 {f(omit[:,0].min())}–{f(omit[:,0].max())}，'
                f'北向 {f(omit[:,1].min())}–{f(omit[:,1].max())}。'
                '它描述当前成员定义和扣场方式下一并剩余的绝对运动误差，包含外参、污染与空间项。'
                '应与空场统计并列，不能把它与空场方差再次相加。')
        rows=[]
        for k in good:
            h=c[k]['common']
            a=h['subtracted']
            rows.append([k,*(vec(b) for b in a['bias']),pair(a['T']['se']),f(a['effective']),
                   f(a['max_weight']),f(h.get('max_run_weight')),pair(a['paired_T_minus_X_se'])])
        table(['团','X−Gaia','J−Gaia','T−Gaia','T 条件 σ','N 有效','最大权重模','最大 run 净权重模','T−X 成员项'],rows)
        rows=[]
        for k in good:
            h=c[k]['common']
            out=[k]
            for a in ['target','side','subtracted','central_hole','isolated','tight','inverse']:
                out.append(vec(h[a]['bias'][2]) if 'bias' in h.get(a,{}) else '—')
            rows.append(out)
        table(['T−Gaia','目标','旁场','扣场','去中心','孤立','0.5″','误差加权'],rows)
        rows=[]
        for a,title in [('subtracted','主比较'),('target','不扣旁场'),('central_hole','去中心'),('isolated','孤立'),('tight','0.5″'),('inverse','误差加权')]:
            nrm=np.array([obj[a]['norm'] for obj in cohort if 'norm' in obj.get(a,{})])
            if len(nrm):
                rows.append([title,len(nrm),pair(np.median(nrm,axis=0)),pair(np.sqrt(np.mean(nrm**2,axis=0))),int(np.sum(nrm[:,2]<nrm[:,0]))])
        table(['稳定性','团数','等团权模中位 X/J/T','模 RMS X/J/T','T 优于 X 的团数'],rows)
    else:
        add('无星团符合预先固定的共同样本支持要求。保留原表复算和各场计数，无法给出有效的配对总体差。')
    add('统一将 J、T 和 X 自行平行移动至团心。X 取同一 J2015.5 位置的局部基底。目标权重 1，'
        '旁场 −α，按净权重归一后估计均值。有效人数为归一权重平方和的倒数。'
        'T 的 48 份响应与协方差同时转到团心，先逐源扣除边际公共项，再在同一网络内按有符号权重合成响应。'
        '断开的网络按独立处理，未额外估计跨网共同系统项。T 条件 σ 不含外参误差，'
        '标准化残差和椭圆另加表中 Gaia 对角协方差。T−X 成员项是同一候选的加权影响量平方和开根，'
        '不等同于完整误差。X 的跨源协方差、Gaia 共同零点、真实内禀弥散、旋转、透视运动和污染残差均未从数据中分离。')
    add('“去中心”将内界改至 0.25R 并重算面积。孤立子样本要求邻距 ≥2″ 且无竞争，'
        '0.5″ 和误差加权沿用几何面积。逆方差按 T 两轴方差和，在两区各自归一。最大 run 净权重按首个 SDSS 组求和，旁场带负号，因此可超过 1。'
        '这些是敏感性检查。近邻、颜色和时基会改变成员组成，各组差不能作为独立的零点修正。')
    for k,h in s['legacy_geometry'].items():
        if 'common' in h:
            r=h['common']
            add(f'{k} 在 [v2.19 预登记环](v219_selection.md) 内重新选样，A 全环与旁场 {h["on"]["n"]} / {h["off"]["n"]}，'
                f'配对 CMD 候选 {r["on"]["n"]} / {r["off"]["n"]}，几何支持 {pair(h["coverage"])}。'
                '两环按面积扣除后没有正的配对净超额。')
    if 'NGC 5272' in c and 'NGC 5904' in c:
        sz=[c[k]['common']['net']/c[k]['common']['noise'] for k in ['NGC 5272','NGC 5904']]
        add(f'在本轮表 2 半径试验中，M3、M5 的超额分别为 {f(sz[0])}σ、{f(sz[1])}σ，均低于 4σ。'
            'v2.19 记录的目标环联合比例分别约 13%、21–23%，明显低于两者旁场的 60–90%。'
            '几何覆盖近满不能弥补早端观测和拥挤造成的不同选择概率。')
    add('## 3　直接读取 NGC 5466')
    check(n['matched']==sum(n['found'].values()),'lookup')
    audit=n['per_source']['comparison']
    add(f'v2.23 冻结名单中 {n["matched"]}/{n["denominator"]} 从 T 的 A 层直接读回。'
        f'目标亮、暗分别 {ng["on_bright"]["n"]}/819、{ng["on_faint"]["n"]}/701，'
        f'旁场亮、暗 {ng["side_bright"]["n"]}/29、{ng["side_faint"]["n"]}/60。'
        f'命中者中 {n["statuses"].get("processed",0)} 人局部支持完整，缺少的 {ng["missing"]} 人中 '
        f'{ng["outside_A"]} 个不属于原 primary_sample。')
    if ng.get('parent_reasons'):
        add('缺席者的 v2.23 索引分类为 '+'，'.join(
          '%s / %s / %s 共 %d 人'%(r.get('scan_zone','—'),r.get('mode','—'),
                      r.get('status',r.get('reason')),r.get('lost',r.get('n',0))) for r in ng['parent_reasons'])+'。')
    add('三人均有原 J 两历元有限解。A 要求联合多历元，因此未进入本次 T 分母。')
    a=ng['membership']
    add(f'已按 {a["partitions"]} 个命中分区读取 {a["visits"]:,} 条实际检测。'
        f'历史与当前逐源排列哈希相同 {ng["same_member_order"]}，按物理检测 ID 排序后相同 {a["same_sets"]}。'
        f'J 相对母表的最大逐轴差为 {pair([audit["parent_pm_e"]["max_abs"],audit["parent_pm_n"]["max_abs"]])}。'
        f'同人的 T 相对 v2.26 最大逐轴差为 {audit["dE"]["max_abs"]:.3g} / {audit["dN"]["max_abs"]:.3g}。')
    hist=Path(__file__).resolve().with_name('history5466.json')
    if not hist.is_file():
        hist=hist.parent/'kit'/hist.name
    old=json.loads(hist.read_bytes())
    check(old['on']==[819,701] and old['side_counts']==[29,60],'NGC historical counts')
    add('为避免把分母差当成运动变化，另列 [v2.27 历史面板](../results/summary/v227_groups.json) 的原始 819 / 701。'
        '各列历史 1σ 为 '+'，'.join(pair(item,4) for item in old['matched1']['se'])+'。')
    rows=[]
    for label,arr in [('v2.26 原轴全部',old['matched1']['motion']),
                      ('v2.26 原轴同人',ng['old_T_overlap']['matched1']),
                      ('v2.27 原轴同人',n['legacy_axes']['sets']['matched1']['motion']),
                      ('v2.27 团心同人',u['motion']),('团心 J',u['J_same_weights']),
                      ('团心 T 旁场',n['transported']['sets']['side']['motion'])]:
        rows.append([label,*[vec(r,5) for r in arr]])
    table(['八层目标或旁场','亮组','暗组','暗减亮'],rows)
    add('沿用 [v2.16 固定光度样本](../src/deep_pm/stellar_cluster_v216.py)，消光改正后的 18≤r₀<23，'
        '21 等分亮暗，目标环 0.075°–0.21°、旁场 0.4°–0.445505°。目标按方向与半径分八层，每层令两组总权重为较少组人数。'
        '旁场单独平均。缺席 3 人后不能直接把 1.030385 旧旁场系数外推到本交集。第 2 节给出独立按面积扣场的候选试验。')
    add('团心 T 的独立项 1σ 依次为 '+ '，'.join(pair(np.sqrt(np.diag(a))) for a in u['independent'])+
        '。同网响应 1σ 为 '+'，'.join(pair(np.sqrt(np.diag(a))) for a in u['shared'])+
        '。两项在方差中相加后为 '+'，'.join(pair(a) for a in v)+'。'
        '亮暗差由两个权重向量直接相减，共同误差会部分抵消。这里未对条件误差另加场间系统误差底。')
    ix=s['index']
    if ix['status']=='indexed':
        add(f'历史 J2015.5 [传播索引](../results/summary/v19_ngc5466_summary.json) 摘要复验一致，'
            f'当前共同样本中 {ix["indexed"]}/{ix["n"]} 行可在旧索引定位。'
            f'自行最大分量差 {f(ix.get("max_delta_pm"),6)}。'
            'v1.9 的 1,192 个目标 CMD 候选中 1,065 个有当时的运动，384 个配到 X，其中 196 个为当时暗组。'
            '这些计数、原论文的 751 名成员和现固定的 701 名暗组候选必须分开。')
    else:
        add('旧传播索引在当前路径缺失，可复核前次公开汇总和本轮 FITS 新配对。')
    if 'matched' in ng:
        ref=np.asarray(n['reference'])
        term=np.asarray(c['NGC 5466']['profile']['gaia'])
        pub=np.asarray(c['NGC 5466']['profile']['published'])
        a=np.asarray(ng['matched']['motion'])
        add(f'与 X 共同的目标亮/暗 {ng["on_bright"]["X"]}/{ng["on_faint"]["X"]}，旁场 {ng["side_bright"]["X"]}/{ng["side_faint"]["X"]}。'
            f'东移 10″ 的错位控制分别命中目标/旁场 {ng["on"]["control"]}/{ng["side"]["control"]}。'
            '共同子集重新计算八层权重。下表并列两种外参。')
        rows=[['原表 X (751)',vec(pub-ref),vec(pub-term)]]
        for j,label in enumerate(['亮','暗']):
            rows.append(['A 全 '+label,vec(u0[j]-ref),vec(u0[j]-term)])
            for k,l in enumerate(['X','J','T']):
                rows.append([l+' 共同 '+label,vec(a[j,k]-ref),vec(a[j,k]-term)])
        table(['相对外参偏差','当前 −5.336 / −0.809','表 2 −5.342 / −0.822'],rows)
        change=np.linalg.norm(a[:2]-ref,axis=-1)
        add(f'同一批亮、暗候选的残差模，X 为 {pair(change[:,0])}，J 为 {pair(change[:,1])}，T 为 {pair(change[:,2])}。'
            'T 相对 J 的绝对偏差缩小，两组都未优于 X。在原光度样本中，亮组有 X 的比例远低于暗组。'
            '第 2 节在独立选出的 NGC 5466 样本中，T 的残差模从不扣场的 0.064 变成扣场的 1.569。此处的光度样本和空间权重不同，且未扣旁场。'
            '正、负结果都只适用于相应样本。')
        rows=[]
        for k,label in [('matched','空间'),('scan','加扫描'),('color','加颜色'),('timing','加扫描数和时基'),('target','目标均值'),('background','旁场均值')]:
            if k not in ng:
                continue
            r=ng[k]
            rows.append([label,*[vec(x) for x in r['motion'][2]],pair(r['T_prediction'][2]['se']),pair(r['neff'][:2],1)])
        table(['暗减亮','X','J','T','T 条件 σ','亮/暗有效数'],rows)
        add('颜色按 g−i 的 0.5 等宽、时基按 2 年分组。附加约束逐一施于原八层。'
            '各行 X、J、T 始终共用成员与权重，跨行则可能失去共同支持。方差未包含更换候选产生的抽样误差。')
    if side is not None:
        check(side['anchor']==s['baseline_T'] and side['mask']==s['mask'],'side references')
        add('### 旁场敏感性')
        add(f'在固定 DR9 CMD 样本中，用原光度中心 (211.3637°,28.5344°) 积分两环的参考和时基几何。'
            f'{side["retained"]}/{side["available"]} 个 A 身份落入掩膜。实际支持面积为 '
            f'{pair(np.asarray(side["geometry"])[:,1],6)} deg²，α = {f(side["alpha"],6)}。'
            '以下结果为该面积假设下的敏感性量，不外推到被中心拥挤或光度掩膜排除的区域。')
        rows=[]
        for key in ('A','paired'):
            a=side[key]
            tag='A' if key=='A' else '共同'
            add(f'{tag} 样本的目标亮/暗人数 {pair(a["target"],0)}，旁场 {pair(a["side"],0)}，'
                f'净人数 {pair(a["net"],1)}，独立 Poisson 计数标准差 {pair(a["noise"],1)}。')
            for name,lab in [('half','0.5α'),('full','α'),('more','1.5α'),('legacy_color','CMD 颜色配平')]:
                if name not in a:
                    continue
                r=a[name]
                j=np.asarray(r['bias'])[:,-1,0]
                m=np.asarray(r['motion'])[2]
                rows.append([tag,lab,vec(j),vec(m[0]) if key=='paired' else '—',vec(m[-2]),vec(m[-1]),
                             pair(r['T_prediction'][2]['se'])])
            if 'full' in a and key=='paired':
                arr=np.asarray(a['full']['T_X_member_95'])
                add(f'在两表同一批目标、旁场、亮暗层内配对重抽 1,024 次，T−X 的暗减亮变化 95% 成员区间为 '
                    f'E {iv(arr[:,2,0])}，N {iv(arr[:,2,1])}。仅反映成员构成，不另加到单星测量误差。')
        if rows:
            table(['样本','方案','T 东偏 亮/暗','X 暗减亮','J 暗减亮','T 暗减亮','T 差值 σ'],rows)
        add('按实际面积扣场，在全 A 交集与 X 共同交集里，T 的北向差分别为 +0.989 ± 0.391、'
            '+0.746 ± 0.511。把 α 减半或乘以 1.5 后，两套点估计仍超过 0.5。'
            '共同样本的 T−X 北差变化区间允许零，不能据此把亮暗偏移归因给某一处理步骤。')
        add('α 列对目标和旁场直接赋 1 与 −α，逐亮度组按净人数归一。“CMD 颜色配平”只用目标环，'
            '在八层内再按 DR9 消光改正颜色每 0.25 等取共同支持。比较的是不同成员权重下的敏感性。'
            '任一分组少于 5 名目标或旁场时不输出该组运动。'
            '[直接计算与二次协方差复验](../results/summary/v228/ngc5466_side.json)。')
    add('![图 6a](../figures/v228/06a_cluster_motion.png)',
        '',f'**图 6a**　上排为 15 团的表内 X−Gaia（叉号），其中 {len(good)} 团另有同一成员的三路结果（2,051 个目标、526 个旁场）。'
        '下排为 NGC 5466 按现外参计算的分组偏差和暗减亮，蓝色空心圆单列 A 层命中且原 CMD 入选的目标（818 亮、700 暗），实心圆与 X、J 共用 191 亮和 682 暗。'
        +('绿色菱形为同一 191/682 组加 10/56 个旁场、按实际面积扣场后的 T，不再做八层配平。' if side else '')+
        '误差线是 T 的条件 1σ，上排另含表 2 对角外参误差，下排无外参误差。'
        f'NGC 全目标在 {len(n["network_counts"])} 个参考分量内。')
    add('## 4　真实恒星与外部自行')
    add(f'从 v2.26 固定的 Gaia 1,612、HLC 2,808、GPS1+ 2,790 个身份出发，'
        f'T 中有 {star["hits"]:,} 个。命中的 {star["same_exposure_counts"]:,} 个与历史检测条数一致。'
        '复用 v2.26 按地基各时刻、视差与终权计算的 Gaia 运动和五参数投影误差，Gaia 限当前观测 r<21。'
        '这是 v2.26 历史高质量对照。[跨多个历史测试区的 DR3 检验](../results/summary/v228/gaia/gaia.json) 另按各方案实际历元和权重计算，不与本面板合并或相加。HLC 和 GPS1+ 直接使用历史外部运动。'
        '本项的反查竞争限定在指定外参面板中。')
    add('**两套暗端外参的结论不一致。** 相对 HLC，T 的差值 P68 优于 X，总体及 21–22 等的来源块区间均支持改善，'
        '22–23 等区间仍跨零。在 GPS1+ 共同源上，T 的总体差值 P68 略大于 X，重抽区间也包含零。'
        'Gaia 虽有 1,612 个命中，仅 56 个同时有 X 地基解。不能用这个亮端小交集直接外推暗恒星。')
    rows=[]
    full=[]
    for k,refname in [('gaia','Gaia'),('HLC','HLC'),('GPS1+','GPS1+')]:
        if k not in star['by_ref']:
            continue
        for band,label in [('all','全部'),('bright','<21'),('21','21–22'),('22','22–23')]:
            if k=='gaia' and band!='all':
                continue
            item=star['by_ref'][k][band]
            z=item.get('scores')
            if not z:
                rows.append([refname+' '+label,item.get('n',0),item.get('X','—'),*['—']*7])
                continue
            p=[z[v]['p68'] for v in 'XJT']
            rows.append([refname+' '+label,item['n'],item['X'],pair(p),f(item['native_T']['p68']),
              value(100*(1-p[-1]/p[0]),1),iv(item.get('origin_X_ratio_95')),vec(z['T']['median']),
              pair([100*z[v]['over20'] for v in 'XT'],2),item['origins']])
            if band=='all':
                full.append([refname,item['X'],item['X_tight'],item['control'],item['no_propagation_same'],
                   vec(z['X']['median']),pair(z['T']['nmad']),pair(z['T'].get('cov1'))])
    table(['外参/观测 r','有 T','共同','P68 X/J/T','全匹配 T¹','X→T %','来源块 95%','T 中位','>20 % X/T','块'],rows)
    table(['外参','共同','≤0.5″','10″ 错位','不传播仍同人','X 中位','T NMAD','T 1σ 实含率'],full)
    rows=[]
    for k in ['gaia','HLC','GPS1+']:
        for band in ('all','21','22'):
            obj=star['by_ref'].get(k,{}).get(band,{})
            if 'scores' in obj:
                scores=[obj['scores'][l] for l in 'XJT']
                rows.append([k+' '+{'all':'总','21':'21–22','22':'22–23'}[band],obj['X'],pair([a['p95'] for a in scores]),
                    pair([a['count20'] for a in scores],0),pair([a['centered'] for a in scores]),pair(scores[2]['ellipse'])])
    table(['外参/观测 r','共同','P95 X/J/T','>20 人数 X/J/T','去中位 P68 X/J/T','T 椭圆 68% / 95%'],rows)
    add('¹ T 面板内全部符合该档的外参对象。主比较的 P68 是同一批星相对同一外表的二维自行差模第 68 百分位。'
        '比例 100×(1−P₆₈,T/P₆₈,X)，按来源块成对重抽 1,200 次，种子 2285466。'
        '块间可共享观测，区间反映当前样本对来源构成的敏感性。T 实含率用 T 加外表条件协方差。'
        'HLC、GPS1+ 与地基数据可能共享扫描，NSC 上游与 Gaia 有参考联系。'
        '共同 SDSS 观测会影响差的分布，表中量不能直接转换成单目录固有误差。')
    links=dict(star.get('links',{}),NGC=ng.get('links',{}))
    if any('shared' in obj for obj in links.values()):
        add('按 X 的 SDSS objID 与历史检测中可解析的 run、camcol、field、行号核对。能确认同键 / 能读 X 键的数目为 '
            +'，'.join(f'{k} {x["shared"]}/{x["decoded"]}' for k,x in links.items() if 'shared' in x)+
            '。改版、相邻 field、键格式不同均可能阻止对应，不能据未确认的键推断两表独立。')
    if gps:
        check(gps['release']==s['baseline_T'] and gps['n']==star['by_ref']['GPS1+']['all']['X'],'GPS overlap')
        check(any(int(k)>=0 for k in gps['samples']['all']['inputs']),'GPS flag mapping')
        check(gps['linked']==gps['n'] and gps['max_ref_delta']<1e-8,'GPS external identity')
        for band in ('all','21','22'):
            row=gps['samples'][band]
            matched=star['by_ref']['GPS1+'][band]
            check(row['n']==matched['X']==sum(r['n'] for r in row['inputs'].values()),'GPS counts')
            np.testing.assert_allclose(row['p68'],[matched['scores'][k]['p68'] for k in 'XJT'],atol=1e-9,rtol=0)
        add('### GPS1+ 输入组合的事后描述')
        add(f'看到 HLC 与 GPS1+ 指向不同后，按既有 [Flag 定义](../docs/final_method_v211.md) 复查固定的 '
            f'{gps["n"]:,} 个共同身份。原交叉验证基准直接回接 {gps["linked"]:,} 个，'
            f'外部自行与地基面板反解值的分量最大差为 {gps["max_ref_delta"]:.3g}。'
            'Flag 按 PS1=0、2MASS=5、SDSS=10、Gaia=20 相加。保留全部输入组合，不用差值决定去留。'
            '首次读回把文字分类 source_flag 误作数值，未得到有效分组。现改读原始数值 Flag，复核总人数及三路 P68 均不变。'
            '按项目观测 r 列出人数 ≥10 的组。GPS1+ 历史缓存的外部 r 上限为 22.5，最暗档无法代表更暗对象。')
        rows=[]
        for band,l in [('all','总'),('21','21–22'),('22','22–23')]:
            tab=gps['samples'][band]
            for k,z in [*sorted(tab['inputs'].items(),key=lambda kv:int(kv[0])),('同整等',tab['external_same_mag'])]:
                if z['n']>=10:
                    rows.append([l,k,z['n'],z['n_origins'],pair(z['sigma_ext'],2),pair(z['p68']),
                               value(z['improve'],1),iv(z.get('origin_95')),str(z['gained20'])+' / '+str(z['lost20'])])
        table(['观测 r','Flag','共同','块','GPS1+ σ','P68 X/J/T','改善 %','来源块 95%','回到 ≤20 / 转到 >20'],rows)
        all_flags=gps['samples']['all']
        main=all_flags['inputs']['10']
        add(f'GPS1+ 共同源中，{main["n"]:,}/{all_flags["n"]:,} 为 PS1+SDSS 组合（Flag=10）。'
            f'这组 T 的差值 P68 较 X 大 {-main["improve"]:.1f}%，超过 20 的个数净增 {main["lost20"]-main["gained20"]}。'
            f'其他组合抵消了一部分，全样本该尾部净增 {all_flags["lost20"]-all_flags["gained20"]}。'
            'Flag=0 和 30 的总样本均显示 T 的差值 P68 较小，来源块区间均包含零。'
            'PS1 单独输入的外部形式误差中位数超过 24，含 SDSS 与 Gaia 的主要组约为 4。'
            '这些事后分组区间没有校正多重比较。')
        add('“同整等”另限 GPS1+ 的 PS1 r 和项目 r 落入相同整数星等箱。最后一列分别表示 '
            'X 超界而 T 不超和 T 超界而 X 不超。来源、共享观测、外参噪声和亮度同时变化，'
            '不能把不同组的差解释为因果增益。[逐组数据](../results/summary/v228/gps1_flags.json)。')
    h=s['stellar_density'].get('HLC',{})
    if 'axes' in h:
        add('![图 6b](../figures/v228/06b_hlc_motion.png)','',
            f'**图 6b**　HLC、X、J、T 共同的 {h["n"]:,} 颗真实候选，来源块 {h["origins"]} 个。'
            '上为分量密度，下为 T−HLC，横轴均为 T。上格每轴 3，下格纵轴 2 mas/yr。'
            '每格至少 5 人。红三角和黑条表示按 T 每 10 mas/yr 至少 20 人的中位数与 NMAD。'
            '横坐标出现在残差内，斜率含数学耦合。区间外观测保留在统计中。')
    if gaia:
        gaia_control(gaia,add,table)
    add('## 5　独立复验与适用范围')
    ck=s['readback']
    add(f'第二进程从私有配对重读 {ck["actors"]:,} 个候选记录，复算 {ck["groups"]} 个有正净数及旁场的中心运动与协方差。'
        f'用 Rodrigues 旋转和逐份扰动累加核对，最大差 {ck["covariance_max_error"]:.3g} (mas/yr)²。'
        f'另抽 {ck["raw_xiao"]["source_unique"]} 个不同 FITS 行重读 X 自行及误差，重新传播后角距最大差 '
        f'{ck["raw_xiao"]["max_radius_change_arcsec"]:.3g}″。')
    add('该实验支持在限定成员、对照区和足迹下讨论相对变化。小场绝对运动还需匹配同一空间与观测条件的静止对照。'
        '不能把单星形式误差直接除以 √N 当作场均绝对误差，也不能用类星体的均值平移恒星。'
        '当前未绑定符合要求的远晕距离、太阳反射与独立流轨迹成员，Pal 5 有 253 个共同目标和 44 个旁场候选，T 对 Gaia 的模误差 1.028，低于 X 的 2.474。但首个 SDSS 扫描分组的最大净权重达到 1.043，'
        '不将外围光度超额解释为星流运动。')
    return '\n'.join(lines)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--groups',type=Path,required=True)
    ap.add_argument('--direct',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    summary,direct=[json.loads(p.read_bytes()) for p in (args.groups,args.direct)]
    verify(summary,direct)
    side=args.groups.with_name('ngc5466_side.json')
    gps=args.groups.with_name('gps1_flags.json')
    from v228_labelcheck import explain
    text=mk(summary,direct,json.loads(side.read_bytes()) if side.is_file() else None,
             json.loads(gps.read_bytes()) if gps.is_file() else None,explain(args.groups.parent),
             json.loads((args.groups.parent/'gaia'/'gaia.json').read_bytes()))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(text)
