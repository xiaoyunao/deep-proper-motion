"""Rebuild public figure 6 and the motion validation record from signed summaries."""
import json
from pathlib import Path
from hashlib import sha256

import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

ROOT=Path(__file__).resolve().parents[1]
SUMMARY=ROOT/'results/summary'
FIG=ROOT/'figures/v223'
BANDS=['50–100','100–300','300–1000','1000–2000']
BLUE='#1959a5'
GOLD='#bd6320'
TEAL='#008370'
RED='#b32038'


def pct(a):
    if not a['n']:return '—'
    q,r=100*np.asarray(a['interval'])
    if r<.1:return f"{a['k']:,}/{a['n']:,} ({100*a['rate']:.2f}%, {q:.4f}–{r:.4f})"
    return f"{a['k']:,}/{a['n']:,} ({100*a['rate']:.2f}%, {q:.2f}–{r:.2f})"


def fraction(q):
    return '—' if q.get('rate') is None else f"{100*q['rate']:.1f}%"


def curves(a,rows,key,color,marker,name,offset=1.,magnitude=False):
    z=[q for q in rows if q[key]['n']>=10 and (not magnitude or q['left']>=12)]
    if not z:return
    x=[(q['left']+q['right'])/2 if magnitude else np.sqrt(q['left']*min(q['right'],2000))*offset for q in z]
    y=np.array([q[key]['rate'] for q in z])*100
    err=np.abs(np.array([q[key]['interval'] for q in z]).T*100-y)
    a.errorbar(x,y,yerr=err,color=color,marker=marker,ms=4.1,elinewidth=.8,lw=1.1,
               capsize=2,label=name,linestyle='none' if magnitude else '-',alpha=.92)


def axes(a,prior):
    for z in a:
        z.set_ylim(-3,105)
        z.set_yticks(range(0,101,20))
        z.set_ylabel('Recovery (%)')
    for z in a[:2]:
        z.set_xscale('log')
        z.set_xlim(47,1900)
        z.set_xticks([50,100,200,500,1000])
        z.xaxis.set_major_formatter(ScalarFormatter())
        z.set_xlabel(r'Gaia DR3 $|\mu|$ (mas yr$^{-1}$)')
    a[2].set_xlabel(r'Gaia DR3 $G$ (mag)')
    a[2].set_xticks([12,14,16,18,20])
    a[2].set_xlim(11.9,20.1)
    prior.set_ylabel('Pass rate (95% upper limit)')
    prior.set_yscale('log')
    prior.set_ylim(1.e-5,.5)
    prior.set_xticks(range(4),BANDS,fontsize=8)
    prior.set_xlabel(r'Seed $|\mu|$ (mas yr$^{-1}$)')


def figure(d,prior):
    mpl.rcParams.update({'font.size':9,'font.family':'serif','font.serif':['Times New Roman','STIXGeneral','DejaVu Serif'],
        'mathtext.fontset':'stix','axes.linewidth':.8,'axes.labelsize':10,'axes.unicode_minus':True,
        'pdf.fonttype':42,'xtick.direction':'in','ytick.direction':'in','legend.frameon':False})
    fig,ax=plt.subplots(2,2,figsize=(7.2,5.7),layout='constrained')
    a,b,c,y=ax.ravel()
    axes([a,b,c],y)
    for x,lab in zip(ax.ravel(),['(a) Parent and selection','(b) Searchable by early scans',
                                '(c) Searchable by speed (mas yr$^{-1}$)','(d) Synthetic proposal controls']):
        x.set_title(lab,loc='left',fontsize=10)
        x.tick_params(right=True,top=True,which='both')
    def select(tag,split):
        return sorted([r for r in d['curves'] if r['axis']==tag and r['split']==split],key=lambda q:q['left'])
    for key,colour,marker,name,offset in [('all',BLUE,'o','All held',.986),('search',TEAL,'s','Searchable',1.),
                                          ('high',GOLD,'^','Selected / searchable',1.014)]:
        curves(a,select('speed','all'),key,colour,marker,name,offset)
    for key,colour,marker,name,offset in [('one',RED,'s','Single run',.988),('multi',BLUE,'^','Multiple runs',1.012)]:
        curves(b,select('speed',key),'search',colour,marker,name,offset)
    for band,colour,marker in zip(BANDS,[BLUE,RED,TEAL],['o','s','^']):
        curves(c,select('G',band),'search',colour,marker,band,magnitude=True)
    for i,(route,name,col) in enumerate([('ground','Ground',TEAL),('Gaia-assisted','Gaia',GOLD)]):
        for j,(opt,lab,m) in enumerate([('shifted','shift','o'),('incoherent','incoherent','^')]):
            x=np.arange(4)+.09*(i*2+j-1.5)
            p=[r['pass_rate'] for r in prior if r['route']==route and r['trial']==opt]
            y.scatter(x,[q['wilson95'][1] for q in p],marker=m,facecolor=col if not j else 'none',
                      edgecolor=col,s=29,label=f'{name}, {lab}')
    for v,loc in [(a,'lower left'),(b,'lower left'),(c,'lower right'),(y,'upper left')]:
        v.legend(loc=loc,fontsize=8,ncol=2 if v in (b,c) else 1,handlelength=1.35,
                 columnspacing=.9,handletextpad=.45,labelspacing=.3)
    FIG.mkdir(exist_ok=True,parents=True)
    for ext in ('pdf','png'):
        meta={'CreationDate':None,'ModDate':None} if ext=='pdf' else {}
        fig.savefig(FIG/('06_motion.'+ext),dpi=320,bbox_inches='tight',metadata=meta)
    plt.close(fig)


def report(d,prior):
    out=['# v2.23　高自行机会、恢复与条件错配风险','',
         '以 DR3 速度和 G 定义外部机会。仅重放已有候选边及匹配，更新为签发 J 的最终自行向量。独立性指预留的 Gaia 身份。NSC 上游天测仍使用 Gaia DR2。','',
         '[机器表与签名](../results/summary/v223_motion.json) · [机会登记](../results/summary/v29_opportunities.json) · [历史分层](../results/summary/v29_native.json) · [提案负控](../results/summary/v29_control_rates.json) · [PDF 图](../figures/v223/06_motion.pdf)','']
    def tab(headers, rows):
        for r in [headers,['---']*len(headers),*rows]:out.append('|'+'|'.join(map(str,r))+'|')
        out.append('')
    def rows(key):
        return sorted([r for r in d['speed'] if r['parent']==key],key=lambda q:BANDS.index(q['speed']))
    n=d['totals']
    q=n['opportunity']
    tr=q['transition']
    halo=d.get('buffer_only',{})
    out += [f"重放时发现原搜索缓存含缓冲区。原样、平移、失相干三路分别有 {halo.get('actual',0):,}、{halo.get('shifted',0):,}、{halo.get('incoherent',0):,} 个有命中排名的身份不在原登记坐标范围的留出表中。初次将排名集合视作登记子集，核查未通过。依照原有 motion_opportunities_v28 的范围选择和 motion_truth_v28 的左连接，逐一从冻结身份出发重放，保留零命中者，缓冲区额外身份不进入机会和负控。", '']
    out += [f"在 {n['all']['n']:,} 个留出身份中，{q['n']:,} 个有可搜索机会，{n['native']['n']:,} 个满足原生测量条件。J 在可搜索样本恢复 {pct(q['j'])}，其中通过推荐选择的对象占全部可搜索机会的 {pct(q['high'])}。{q['distinct']:,} 个不同地基身份贡献了这些恢复。旧判定退出 {tr[1][0]:,}，新通过 {tr[0][1]:,}。", '',
         '## 分母和选择损失','',
         '速度用 mas/yr，最后一档包含 2,000。数值中计数后附 Wilson 双侧 95% 描述区间。全体以所有外部身份为分母，要求实际存在搜索机会才可恢复。原生栏另以原生通过者为分母。推荐栏要求恢复且通过高质量恒星掩码，分母仍为全部可搜索者。','']
    allr,opp,native=[rows(k) for k in ['all','opportunity','native']]
    out += [f"所有留出身份的通过率为 {pct(n['all']['j'])}，原生合格机会的通过率为 {pct(n['native']['j'])}。可搜索样本有 {q['formal']:,} 个先满足成员与有限解条件，其中 {q['formal']-q['j']['k']:,} 个未达到向量要求。旧判定转为失败的 {q['loss'].get('vector',0):,} 个均退出在向量阈值，反向转入的 {q['gain']:,} 个在相同成员判据下由旧向量未通过或缺测转为 J 达标。净增 {q['j']['k']-q['old']:,} 个，幅度很小。推荐掩码另损失 {q['j']['k']-q['high']['k']:,} 个达标身份。", '']
    tab(['参考速度','全体 J','可搜索 J','原生合格 J','推荐 / 可搜索'],
        [[a['speed'],pct(a['j']),pct(b['j']),pct(c['j']),pct(b['high'])] for a,b,c in zip(allr,opp,native)])
    out+=['原地基、v2.9 修订与 J 同用可搜索分母。通过正式可用指唯一多数成员、年份和双巡天条件成立且 J 有有限解，尚未加向量阈值。最后四列依次为旧→新布尔判定。','']
    tab(['参考速度','机会','原地基','修订旧解','正式可用','J 合格','0→0','0→1','1→0','1→1'],
        [[p['speed'],p['n'],p['pre'],p['old'],p['formal'],p['j']['k'],*np.asarray(p['transition']).ravel()] for p in opp])
    out+=['形态与近邻筛选只影响推荐列。负键表示已经完成身份修订，不能充当速度阈值。以下各项均为恢复的 DR3 留出身份数，普通行未走运动修订。混合行由两条路径指向相同物理检测集合，按一次计数。','']
    tab(['速度','普通','修订合计','仅地基提案','仅 Gaia 辅助','混合','恢复且有近邻竞争','推荐保留'],
        [[p['speed'],p['routes_pass'].get('ordinary',0),p['revised_pass'],
          *[p['routes_pass'].get(k,0) for k in ('ground','assisted','mixed')],p['lost_by_neighbour'],p['high']['k']] for p in opp])
    out+=['300–1000 档恢复的 1,235 个身份中，1,234 个来自地基运动修订。100–300 档的可搜索恢复率较低，约 62%，该档的主要损失已出现在多数和时间支持阶段。≥1,000 档的 25 个可搜索机会全部未过 80% 成员条件，零次通过仍有 13.32% 的 Wilson 上界。这里不能对极高速源作完备性承诺。',
          '',
          '可搜索恢复中有一项与另一个 Gaia 辅助提案的结果重合。按 DR3 身份留出阻止同一编号参与提案，不能排除近邻身份指向同一组地基检测。总达标次数比去重地基身份数多 5。保留这些记录用于竞争审计，不能将每次达标均当作独立恒星。','']
    out+=['## 条件恢复与选择函数','',
          '每格为可搜索母体的 J 恢复率，括号中为该格机会数。SDSS 次数取冻结机会中真实 run 数。密度为历史地基母表每平方度有限自行数。跨度为机会跨度，单位年。RA 为 DR3 位置，单位度。各档推荐数、分子及区间见机器表。','']
    values={}
    for r in d['strata']:
        if r['parent']=='opportunity':
            values.setdefault((r['dimension'],r['label']),{})[r['speed']]=r['j']
    labels={'G':'DR3 G','density':'密度','quadrant':'RA','scan':'扫描','span_bin':'时基'}
    def order(p):
        (name,k),_=p
        value=float(k[1:].split(',')[0]) if k.startswith('[') else {'one':1,'multi':2}.get(k,np.inf)
        return list(labels).index(name),value
    tab(['维度','分层',*BANDS],[[labels[key[0]],key[1],*[fraction(v[s])+f" ({v[s]['n']:,})" if s in v else '—' for s in BANDS]]
                               for key,v in sorted(values.items(),key=order)])
    out+=['100–300 mas/yr 在单扫与多扫中分别恢复 56.7% 和 67.7%。在历史密度低于 3 万与 3 万至 6 万每平方度的区域分别恢复 43.6% 和 80.5%。密度还随测量机会和波段覆盖而变。分层未同时匹配天区、星等与历元，不能把差异单独归因于拥挤。','']
    out+=['对 DR3 原位置 HEALPix RING 16 天区、最早 SDSS run 及最晚 NSC 台址夜分别整组删一。按原始机会分配分组，保留无解者。扫描和夜取代表观测，不能覆盖全部共享观测。下表为 J 可搜索恢复率，括号内是组数。删组标准误乘 Student t 系数给 95% 区间。缺键、退化或少于五组仅描述。','']
    def sensitivity(x):
        v=x.get('rate_95')
        return (f"{100*v[0]:.2f}–{100*v[1]:.2f}%" if v else '—')+f" ({x['groups']})"
    def envelope(x,key):
        v=x.get(key+'_envelope_95')
        return f"[{100*v[0]:.4f}, {100*v[1]:.4f}]" if v else '—'
    tab(['速度','天区','最早扫描','最晚台址夜','最外界 (%)','J 减旧值 (百分点)','配对最外界 (百分点)'],
        [[p['speed'],*[sensitivity(p[k]) for k in ('sky','first_run','late_night')],envelope(p,'rate'),
          f"{100*(p['j']['k']-p['old'])/p['n']:.4f}",envelope(p,'paired')] for p in [dict(q,speed='全体'),*opp]])
    out+=[f"最晚 NSC 台址夜有 {q['n']-q['late_night']['covered']} 个缺键，前两档分别缺 6 和 1，均保留在分母里。两档均不主张三路完整的配对区间。最高两档没有判定转移，配对区间退化。",'']
    out+=['## 恢复退出及条件负控','',
          '每条机会仅记录最先失败的条件，无主、所有权不足、时间支持不足与无解均保留。相等多数已被 80% 门槛排除，表中并列栏只计通过前序条件后仍有并列者。','']
    reasons=['no_owner','below_80','tie','inadequate_member_support','owner_absent','not_finite','vector','quality_exit','recommended']
    tab(['速度','无主','不足 80%','并列','时间或巡天','身份缺席','无解','向量','仅质量未过','推荐'],
        [[p['speed'],*[p['reasons'].get(k,0) for k in reasons]] for p in opp])
    out+=['按原种子哈希余数 0/16 重取留出控制。位置平移为东向 12″，不相容控制每年按不同周期改变东、北各 12″ 的符号。沿用原运动方向与速度。先要求控制自身存在双巡天及三年机会，再按相同多数和 J 向量阈值判断。样本分母包含零命中；原可搜索表示按未平移的搜索机会限制，控制可搜索按扰动后机会限制。','']
    tab(['控制','分母','正式可用','J 通过','推荐通过'],
        [[trial,r['scope'],r['available'],pct(r['j']),pct(r['high'])] for trial,x in d['negative'].items() for r in x if r['band']=='all'])
    out+=['每路 25,239 个控制身份均未发生通过，但形成控制自身搜索机会的只有 7 个及 3 个。在已具备假机会这一条件下，恢复比例的 95% 上界仍达 35.43% 和 56.15%。因此负控支持随机扰动后很少产生达标链，不能排除真实轨迹之间的竞争或混叠。','']
    out+=['另列历史提案搜索的负控。地基和 Gaia 辅助提案分别抽 1/8、1/4。控制通过时没有生成正式身份，无法替换为发布 J 的运动。下表为旧流程每个输入提案的通过计数及 Wilson 双侧 95% 上限。控制不模拟真实拥挤、物理双星或共同校准误差，不能据此推得全表污染率。','']
    tab(['提案','扰动','速度','通过 / 控制','条件上限'],
        [[z['route'],z['trial'],z['input_speed'],f"{z['pass_rate']['k']}/{z['n']}",f"{100*z['pass_rate']['wilson95'][1]:.5f}%"] for z in prior if z['trial']!='actual'])
    own=d['ownership']
    out += [f"未扰动的留出身份共有 {own['hits']:,} 条明确命中，对应 {own['distinct_detection']:,} 个不同检测。{own['repeated_claims']:,} 条命中属于被多个验证身份认领的检测。此数衡量验证身份竞争，正式目录是否重复分配另由主键和成员闭合核查。",'',
           '按 SHA-256 对 v223-motion: 加 DR3 身份排序，在可搜索内按预定互斥分类各取前 16 个。先取近邻竞争、存在第二归属、有限解向量差 >20 或参考速度乘跨度 ≥10″ 的疑似组，再区分其余通过和失败。逐条读取历元、检测、归属和竞争分数，并核对数目。多归属指同一验证源的检测落在不同地基身份；归属一致通过只表示检验达标。权重是各层机会数除以抽查数。不把未决样本判作错配，源类混入另作光谱审计。','']
    tab(['组','母体','检查','权重','命中','多归属','未分配','近邻','达标','未决'],
        [[z['case'],z['pool'],z['n'],f"{z['weight']:.2f}",z['visits'],*[z['review'].get(k,0) for k in ('fragmented','unassigned','competition','passes','unresolved')]] for z in d['audit']])
    out+=['## 口径和复算','',
        '![高自行恢复和负控](../figures/v223/06_motion.png)','',
        '图 6。前三幅按 DR3 参考速度或 G 分箱，10 个机会起显示，竖线为 Wilson 双侧 95% 区间。速度点轻微错开，亮度图只显示 G≥12 和前三个速度档。右下显示两种历史模拟扰动下每个提案假通过比例的上限，分母和纵轴均与前三幅不同。','',
        '机会选择沿用 G<20、RUWE<1.4、两轴自行误差不超过 2 mas/yr、DR3 编号除 7 的余数小于 3。候选生成阶段的 Gaia 辅助种子使用互补身份。实际检测以相同巡天及曝光下最小预测 χ² 为首选，若有竞争则要求与次佳相差至少 9。两巡天且至少三个不同的 floor(Julian year) 为可搜索。原生要求另外在原质量通过且有参考的检测上至少四个不同检测、两巡天、同一分量及三个不同年份。','',
        '使用旧流程未按原生标志重筛的明确命中数作多数分母，恢复须同一地基身份占至少 80% 且超过次佳，成员覆盖双巡天和至少三年，最终 J 与外参矢量差模 ≤max(10,0.15×参考速度) mas/yr。原生指标仅限定机会母体。此检验不保证 G≥20、参考速度超过 2,000 mas/yr 或没有 Gaia 的目标也有相同恢复率。','',
        '签发主表、旧外参及资格记录在 NERSC 只读打开。冻结外表中每个物理身份有旧地基和修订后两行，只从修订行接 J，旧行用于核对。签名未覆盖的历史明细文件以现存 SHA、逐项命中重放和原分层计数交叉核实。按计算环境使用 deep_pm.accept_motion_v223，公开重绘执行 python3 scripts/v223-motion-report.py。']
    (ROOT/'reports/v223_motion.md').write_text('\n'.join(out)+'\n')


def main():
    source=SUMMARY/'v223_motion.json'
    prev=SUMMARY/'v29_control_rates.json'
    d=json.loads(source.read_text())
    def digest(path):
        return sha256(path.read_bytes()).hexdigest()
    if digest(source)!='0586b9398004c5a38f9038eed46b80cf1201db7800648d6ac5dac403d6b48cdc':
        raise ValueError('This fixed interpretation requires the reviewed v2.23 J readout')
    if digest(prev)!=d['signed']['controls'] or digest(ROOT/'src/deep_pm/accept_motion_v223.py')!=d['code']:
        raise ValueError('Unexpected motion analysis or control source')
    prior=json.loads(prev.read_text())['strata']
    figure(d,prior)
    report(d,prior)
    manifest=dict(receipts={p.name:digest(p) for p in [source,prev]},source=digest(Path(__file__)),
       sample='Held DR3 G<20; J/W/E0; no cut on project r except the high_quality mask',
       n={k:v['n'] for k,v in d['totals'].items()},unit='mas/yr',bands=BANDS,
       intervals='Wilson two-sided 95%, descriptive only; no grouping correction',
       mask='Plot at least ten opportunities per point, C requires G>=12 on first three speed strata',
       inputs={'a':'curves.speed.all all/search/high','b':'curves.speed.one and multi search',
               'c':'curves.G search','d':'v29_control_rates.strata pass_rate upper bound, non-actual trials'},
       limits={'speed':[47,1900],'G':[11.9,20.1],'percent':[-3,105],'control':[1.e-5,.5]})
    (SUMMARY/'v223_motion_figures.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    main()
