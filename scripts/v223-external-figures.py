"""Figure 5 and stellar transfer tables from the signed aggregate, no per-source files."""
import json
from pathlib import Path
import numpy as np
from matplotlib.colors import LogNorm
from deep_pm.paper_figures_v25 import plt,STYLE,save,UNIT,AXES
from deep_pm.io import digest

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'
F=ROOT/'figures/v223'
INPUT=D/'v223_external.json'
TAGS=['HLC','GPS1+']
TITLES=['Stripe 82 HLC','GPS1+']
COLORS=['#214b79','#a54131','#167b61']
R=['20','21','22','23']
plt.rcParams.update(STYLE)

def fmt(v):
    if isinstance(v,(tuple,list)):return ' / '.join(map(fmt,v))
    if isinstance(v,int):return f'{v:,}'
    return '—' if v is None else f'{v:.3f}'

def rate(v):
    return f'{v[0]:,} ({100*v[2]:.2f}%)'

def comparison(d):
    mx=max(np.max(t['hist'][k][f]) for t in d['stars'].values() for k in 'en' for f in ['pm','hist'])
    for l,name in enumerate(TAGS):
        lab=TITLES[l]
        h=d['stars'][name]['hist']
        fig,ax=plt.subplots(2,2,sharex=True,sharey='row',figsize=(7.2,5.0),layout='constrained',
                            gridspec_kw={'height_ratios':[2,1]})
        for j,key in enumerate('en'):
            v=h[key]
            bins=np.asarray(v['bins'])
            for i,q in enumerate(['pm','hist']):
                a=ax[i,j]
                val=np.ma.masked_less(np.asarray(v[q]).T,1)
                im=a.pcolormesh(v['edges'],v['edges'],val,cmap='Spectral_r',norm=LogNorm(1,mx),rasterized=True)
                a.plot([-40,40],[-40,40] if i==0 else [0,0],'k--',lw=.9)
                if len(bins):
                    k=4-2*i
                    a.errorbar(bins[:,0],bins[:,k],yerr=bins[:,k+1],fmt='^',color='#c11e30',
                               ecolor='.05',elinewidth=.7,ms=4,mec='white',mew=.3)
                a.set_xlim(-40,40);a.set_ylim(-40,40)
                a.tick_params(top=True,right=True,direction='in')
            ax[0,j].set_title('$'+AXES[j]+'$')
            ax[1,j].set_xlabel('This work '+UNIT)
        ax[0,0].set_ylabel(lab+' '+UNIT)
        ax[1,0].set_ylabel(r'$\Delta\mu$ '+UNIT)
        fig.colorbar(im,ax=ax.ravel().tolist(),label='Stars per bin',aspect=36,pad=.02,shrink=.9)
        save(fig,F,['05a_hlc','05b_gps'][l])
    return float(mx)

def sequence(d):
    fig,ax=plt.subplots(3,2,sharey='row',sharex='col',figsize=(7.2,5.0),layout='constrained')
    for j,name in enumerate(TAGS):
        table=d['stars'][name]['fine']
        x=np.array([v['r'] for v in table])
        if not len(x):continue
        for i,tag in enumerate(['median','nmad']):
            for k,axis in enumerate(AXES):
                y=[v[tag][k] for v in table]
                ax[i,j].plot(x,y,marker='o^'[k],ms=3.5,lw=1,color=COLORS[k],label='$'+axis+'$')
        for k,tag in enumerate(['matched','joint','selected']):
            y=np.array([v[tag] for v in table])
            ax[2,j].errorbar(x,y[:,2]*100,yerr=100*abs(y[:,3:].T-y[:,2]),marker='o^s'[k],ms=3,lw=1,
                            color=COLORS[k],label=['Matched','Joint','Selected'][k])
        ax[0,j].axhline(0,ls=':',lw=.7,c='.4')
        ax[0,j].set_title(TITLES[j])
        ax[2,j].set_xlabel(name+r' $r$ (mag)')
        ax[2,j].set_ylim(-3,104)
        ax[2,j].set_xlim(19.97,23.03)
        for a in ax[:,j]:a.tick_params(top=True,right=True,direction='in')
    for i,lab in enumerate(['Median '+UNIT,'NMAD '+UNIT,'Fraction (%)']):
        ax[i,0].set_ylabel(lab)
    ax[0,0].legend(frameon=False,ncol=2,fontsize=8)
    ax[2,1].legend(frameon=False,ncol=3,fontsize=8,handlelength=1,handletextpad=.35,columnspacing=.7)
    save(fig,F,'05c_selection')

def repeats(d):
    a=d['panels']['eval']
    bins=d['edges']
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.8),layout='constrained',sharey=True)
    display={}
    def plot(i,data,label,c,ls):
        h=np.sum([q['hist'] for q in data if 'hist' in q],axis=0)
        if not np.ndim(h) or h.sum()<10:return
        display[label]=int(h.sum())
        ax[i].step(bins,np.r_[0,np.cumsum(h)]/h.sum(),where='post',color=c,lw=1.2,label=label,ls=ls)
    plot(0,[a['gaia']],'Gaia DR3',COLORS[0],'-')
    allstars=[k['held_position']['ordinary'][lo] for k in d['panels'].values() for lo in ['21','22']]
    plot(0,[u['split'] for u in allstars if u['n']],'Split tracks',COLORS[1],'--')
    for i,tag in enumerate(['run','night']):
        plot(1,[u[tag] for u in allstars if u['n']],['SDSS run','NSC night'][i],COLORS[i],'-' if i==0 else '--')
    for i,x in enumerate(ax):
        x.set_xscale('log')
        x.tick_params(top=True,right=True,direction='in',which='both')
        x.set_xlabel([r'$|\Delta\mu|$ '+UNIT,r'$|\Delta\theta|$ (mas)'][i])
        x.set_xlim([.1,500] if i==0 else [1,3000]);x.set_ylim(-.02,1.02)
        x.legend(frameon=False,fontsize=8,loc='lower right')
    ax[0].set_ylabel('Cumulative fraction')
    save(fig,F,'05d_predict')
    return display

def external(d):
    txt=[]
    for k in TAGS:
        a=d['stars'][k]
        txt.extend([f'### {k}',f"完整旧外配母体 {a['n']:,}，命中 {a['matched']:,}。外表 r 未知 {a['unknown_external_r']:,}，有限配对中项目 r 未知 {a['unknown_r']:,}。外表 r 分箱如下。",'',
            '|外表 r 下限|机会 N|位置命中|平移命中|全体矢量一致|主区联合|推荐|推荐且矢量一致|',
            '|---|---:|---:|---:|---:|---:|---:|---:|'])
        for lo,v in a['overlap'].items():
            if not v['n']:continue
            z=v['opportunity']
            txt.append(f"|{lo}|{v['n']:,}|"+'|'.join(rate(z[k]) for k in ['matched','shifted','vector','joint','selected','selected_vector'])+'|')
        txt.extend(['','|r 下限|条件|N|中位 ΔE / ΔN|NMAD E / N|差模 P68|差模 >20|合成误差轴内 1σ %|二维 68% 内 %|',
                    '|---|---|---:|---:|---:|---:|---:|---:|---:|'])
        for lo in R:
            v=a['overlap'][lo]
            for key,lab in [('external','外表档'),('project','项目档'),('both','双方同档'),('multi','项目多历元'),('two','项目双历元'),('hq','项目推荐')]:
                q=v[key]
                if q['n']<10:
                    if q['n']:txt.append(f"|{lo}|{lab}|{q['n']}|—|—|—|—|—|—|")
                    continue
                c=q['E0']
                cov=fmt([100*e[0][2] for e in c['axis']]) if c['n']>=10 else '—'
                cov2=fmt(100*c['ellipse'][0][2]) if c['n']>=10 else '—'
                txt.append('|'+ '|'.join([lo,lab,fmt(q['n']),fmt(q['median']),fmt(q['nmad']),fmt(q['p'][1]),rate(q['tail'][2]),cov,cov2])+'|')
        txt.append('')
    return '\n'.join(txt)

def repeat_text(d):
    txt=['|面板|项目 r 下限|普通重复源|单扫|整扫预测 N / P68 (mas)|整夜预测 N / P68 (mas)|两半 PM 差 N / P68 (mas/yr)|',
         '|---|---|---:|---:|---:|---:|---:|']
    for stage,z in d['panels'].items():
        for lo in R:
            a=z['held_position']['ordinary'][lo]
            if not a['n']:continue
            row=[stage,lo,fmt(a['n']),rate(a['one_scan'])]
            for key in ('run','night','split'):
                g=a[key]
                n=g['available'][0]
                row.append(fmt(n)+' / '+(fmt(g['values']['p'][1]) if n>=10 else '—'))
            txt.append('|'+ '|'.join(row)+'|')
    return '\n'.join(txt)

def group_text(d):
    txt=['|面板|身份|每场 N|有效场|均值 E / N|两半内积|独立预测|共同预测|合成预测|实测场均 RMS|',
         '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for stage,z in d['panels'].items():
        for role,q in z['circles'].items():
            if not q['fields']:continue
            u=q['point']
            row=[stage,role,fmt(q['size']),fmt(q['fields']),fmt(u[:2]),fmt(u[2]),*map(fmt,u[4:])]
            txt.append('|'+ '|'.join(row)+'|')
    return '\n'.join(txt)


def report(d):
    a=d['panels']['eval']['gaia']
    z=a['projected']
    cov=[100*e[0][2] for e in z['E0']['axis']]
    focus=[]
    for tag in TAGS:
        x=d['stars'][tag]['overlap']
        focus.append(f"- {tag} 项目 r=21–22、22–23 主区联合依次有 "+fmt([x[k]['project']['n'] for k in ['21','22']])+
           " 个配对，差模 P68 为 "+fmt([x[k]['project']['p'][1] for k in ['21','22']])+
           " mas/yr。再要求双方 r 同档，分别为 "+fmt([x[k]['both']['n'] for k in ['21','22']])+'。')
    return f"""# 冻结 J 的恒星外配与删组复核

[汇总读数及区间](../results/summary/v223_external.json) · [图源记录](../results/summary/v223_external_figures.json) · [预登记](../docs/protocol_v223.md)

{chr(10).join(focus)}
- 亮端 DR3 经同历元投影后，差模 P68 为 {fmt(z['p'][1])} mas/yr，东、北落入合成 1σ 的比例为 {fmt(cov)}%。亮星、暗星外表和重复测量各有独立分母。
- 数值是在已披露的配对及面板上读取签发 J 的结果。两套外表都可能共享 SDSS。单靠外表差的大小无法分别估计本表固有误差、外表噪声和共同项。23–23.5 档的限制尤其明显，外表 r 母体在 HLC 只有 {d['stars']['HLC']['overlap']['23']['n']} 个，GPS1+ 为 {d['stars']['GPS1+']['overlap']['23']['n']} 个。没有独立暗端绝对零点认证。

COSMOS 曾找到 22,100 个联合解的几何机会，缺少可核验的 JSP 逐星 PM 和误差。本轮沿用[深场输入核验](../docs/method_v219.md)的访问边界，没有用测光交集冒充恒星真值。历史配对保留位置与速度相关的选择，不能推断整片天空普通恒星的绝对恢复率。

## 核验范围及主要限制

旧外配中 HLC、GPS1+ 的全部命中身份均有对应的正式 J 解，三档原外表机会和主区联合分母均与签发记录相符。调取冻结面板时，第一次检查把历史参考身份也当作正式主键，未通过计数。复核 [原始定义](../src/deep_pm/stellar_data_v213.py) 后，保留所有角色的回接结果。三面板分别有 {fmt([x['not_joined']['held'] for x in d['panels'].values()])} 个 held 参考身份，键为 gal: 加参考星系标识，无法用该键连接主表。未按位置猜配这些星系。[静止源验收](v223_quality.md)独立从正式主表角色提取留出星系。其余面板共 {sum(a['n'] for a in d['panels'].values()):,} 个身份全部接回，J 自行最大差 {max(a['max_pm'] for a in d['panels'].values()):.1e} mas/yr，协方差最大差 {max(a['max_cov'] for a in d['panels'].values()):.1e} (mas/yr)²。

- 对项目 22–23 等的 HLC 联合配对，两轴零点为 −0.801 / +0.957，合成 1σ 内比例 40.37% / 41.38%。若取两表同轴误差相关 +0.5，覆盖进一步降为 33.38% / 34.50%。正相关缩小了差值的预期方差，未能解释过宽的差分布。推荐层差模 P68 为 21.47，和原 21.45 相近，但该比较条件于保留下来的对象。
- GPS1+ 在项目 21–22 等的差模 P68 随输入改变。仅 PS1 的 47,375 人为 58.04，带 SDSS、不带 Gaia 的 54,024 人为 17.81，兼有 SDSS 和 Gaia 的 17,411 人为 9.96。三层有不同观测和可能共享的上游数据，不能把层间差解释为 J 的精度增量。22–23 等以项目分档得 24,343 人，同时要求外表同档只留 9,485 人。

## 外配差与条件恢复

项目观测 r 和外表 r 均左闭右开，20 以下为 bright，最后一档到 23.5。主区联合为 scan_zone=3 且实际联合。推荐为其中多历元且通过全部七个条件者。位置命中、平移对照、矢量一致及推荐均以各外表分档母体为分母，计入未命中者。矢量一致要求位置命中且差模 ≤ max(10 mas/yr, 0.15 × 外表速度)。平移只测条件偶合。外表误差同样影响矢量一致率。两项指标都不能直接给出全目录误配率。

下表运动均为本表减外参，单位 mas/yr。按项目 r 的选择都取主区联合，推荐层另含已冻结的双轴形式误差上限。尾率统计二维差模，精度统计以实际共同身份为分母。合成误差仅对外参两轴误差有效者计算，保留本表轴间协方差，外表只给两轴方差。各表轴间和表间未知项在此情景中取零。另给两表同轴相关 ρ 取 0、0.25、0.5 的覆盖敏感性，不利用外表差校正地基结果。区间及各小样本的分母见机读表。

{external(d)}

![HLC 配对](../figures/v223/05a_hlc.png)

![GPS1+ 配对](../figures/v223/05b_gps.png)

图 5a、5b　[HLC 矢量图](../figures/v223/05a_hlc.pdf) · [GPS1+ 矢量图](../figures/v223/05b_gps.pdf)。项目观测 21≤r<23，主区联合多历元。HLC 和 GPS1+ 各为 {fmt([d['stars'][k]['hist']['e']['N'] for k in TAGS])} 个共同源。每格 1×1 (mas/yr)²，白色为空格，密度对数同标。横轴本表，纵轴上排外表、下排本表减外表。红三角按本表 4 mas/yr 分箱，至少 30 个配对，黑条为 NMAD，包含绘图区之外的纵向离群值。横轴含噪，条件斜率会受回归稀释与输入组合影响。

![外表恢复](../figures/v223/05c_selection.png)

图 5c　[矢量图](../figures/v223/05c_selection.pdf)。上两排为主区联合实际配对差的中位与 NMAD。第三排按外表 r 的全部机会给出位置命中、主区联合、推荐比例及 Wilson 95% 描述区间。0.25 mag 一箱，母体和联合各至少 30 人。

## 五参数外参与地基重复性

A 评价亮星为原独立留出目标，沿用 DR3 2016.0 位置、含 cos δ 的东向自行、北向自行及视差和五参相关。原匹配为互近邻 250 mas、次近邻大于 1″、RUWE<1.4、G 在 16–20 等、亮度与传播质量合格。把每颗星的五参轨迹按实际地基时刻和终权投至四参斜率，整条轨迹共用其五个白化误差分量。读取 J−投影值及包含外参传播项的协方差。NSC 上游 Gaia DR2 与 DR3 的相关仍未知。当前亮端验证不向暗端外推。

- {z['n']:,} 星投影差中位 {fmt(z['median'])}，NMAD {fmt(z['nmad'])}，二维 68% / 95% 椭圆覆盖 {fmt([100*k[2] for k in z['E0']['ellipse']])}%，>20 尾 {rate(z['tail'][2])}。外参投影标准误中位 {fmt(a['external_sigma'])} mas/yr。
- 直接目录差模 P68 为 {fmt(a['direct']['p'][1])}，直接减法与投影减法的矢量差模 P50 / P95 / 最大值为 {fmt(a['projection_shift'])} mas/yr。外参速度 ≥50 mas/yr 共 {a['ge50']} 人，高速端另按留出机会检验。项目 r≥21 的 Gaia 自行不参与精度验收。
- eval、inside、outside 对应 A 评价、B 同场、B 外区。各组普通重复目标来自原固定点状外配，按目标身份哈希分配，不用外表 PM 作选择。留出整次物理扫描或整晚，按身份选其中一个位置，使用实测减预测。每个待留侧至少需要两组，训练跨度至少半年。单扫目标全部缺席留早检验。分半按各侧物理组排序奇偶分配，两半都须有早晚两端及时基支持。报告两半 PM 的直接矢量差，未除 √2。

三面板合并后，项目 21–22 与 22–23 等的普通重复样本各有 3,324、675 人，其中 1,148、314 人是单扫，留早缺席率分别为 34.54% 与 46.52%。整扫留出可用 2,176、361 人。最暗主档中，整扫预测差模 P68 在各面板为约 164–193 mas，整夜位置为约 69–83 mas。两种留出后的时间外推杠杆不同，不能由这两个量直接分配单次测量方差。

{repeat_text(d)}

![外参与重复性](../figures/v223/05d_predict.png)

图 5d　[矢量图](../figures/v223/05d_predict.pdf)。左侧为 A 评价亮星五参轨迹投影差与已冻结常规重复样本分半 PM 差，右侧为常规源整扫和整夜留出的角距离。常规源合并三个已披露、不重复面板，项目 21≤r<23。分布按 0.1 至 10⁴ 的 80 个对数箱累积并在此范围内归一，见图源记录的实绘人数。两种量物理单位和样本均不同。

## 0.21° 同步场均核验

历史范围保留两种独立的统计口径。原 [固定条件](../results/summary/v222_historic.json) 还要求旧 R>0，时基离 13.7852 年不超过 4 年。A 评价两档 969、784 人中分别有 7、15 场，实测 J 场均 RMS 为 3.055、5.837 mas/yr。下表用[已披露的完整 A 评价面板](../results/summary/v222_stats_eval.json)，以避免按局部网支持删减冻结 J。两档 1,202、927 人，8、18 场。场数与实测 RMS 复现对应完整面板，不能跨这两套分母解读为方法进步。

沿用历史每来源块球面中位方向、种子 219、半径 0.21°、组内等权及平行移动。每个源的 48 份响应按实现编号和符号平均后求协方差。另以权平方合成早、晚端和测光项，避免二次加入参考方差。均值和预测为 mas/yr，预测为二维方差迹的跨场均值开方，内积为两半均值的点积，单位 (mas/yr)²。实际有限人数场均 RMS 含随机误差和共移。五个以上场另列来源块删一区间，不同场仍可能共享观测。没有逐源同步实现的全域网格只用经验测量。

{group_text(d)}

### 复核与读数

用 Slurm 的 v223-worker.sh 传 external。程序核验已签发 v2.11 配对、v2.12 release、v2.23 索引回执、v2.21 逐源 J 与对应 v2.22 封存面板，经 physical_id 回接签发运动后，仅汇总固定成员。将 external.json 以 v223_external.json 为名同步公开，再执行 PYTHONPATH=src python3 scripts/v223-external-figures.py。逐源输入留在原有专用存储。

- stars 下 overlap 为各 r 档。project、external、both、multi、two、hq、lost 表示项目档、外表档、双方同档、项目多历元、双历元、推荐及未通过推荐。flags 和 opportunity.by_flag 区分 GPS1+ 输入，all_modes 保留不同模式。historical_delta 对照 v2.12 原机会数、主区联合数。
- 轴顺序 E、N。p 为 P50/68/90/95，c68 为去两轴中位的 P68。tail 顺序轴绝对值与模长。E0 的 axis 存 1σ、2σ 内和 3σ 外，ellipse 存二维 68% / 95% 内。比例顺序为分子、分母、比值、Wilson 95% 下上限。axis_ci 为按 HEALPix RING 16、成员序列代表早扫和晚夜删一，两轴各取三路 95% 最外界，仅代表组敏感性。by.density 是同层外配控制密度，不能替代场源密度。
- panels 下 max_pm 和 max_cov 为封存 J 与正式入口的最大差。circles.point 依次是场平均 E、N、两半内积、两半差乘 √(n₁n₂)/n 的 RMS、独立预测、共同预测、合成预测与场均实测 RMS。held_position 在各类内统计整组留出。其 values 对位置使用 mas，对 split 使用 mas/yr。位置 >20 只作位置分布统计。
"""

def main():
    F.mkdir(parents=True,exist_ok=True)
    d=json.loads(INPUT.read_text())
    prior=json.loads((D/'v222_stats_eval.json').read_text())
    for key in ['QSO21','QSO22']:
        c=d['panels']['eval']['circles'][key]
        u=prior['fields'][key]
        assert c['fields']==u['fields'] and abs(c['point'][-1]-np.sqrt(u['R2'][0]))<1.e-7
    assert all(a['missing_index']==0 and a['position_only']==0 for a in d['stars'].values())
    assert all(v['historical_delta']==[0,0] for a in d['stars'].values() for v in a['overlap'].values() if 'historical_delta' in v)
    assert all(set(q['not_joined'])=={'held'} and q['discrepancy']==0 for q in d['panels'].values())
    assert d['inputs']['code']==digest(ROOT/'src/deep_pm/accept_external_v223.py')
    limit=comparison(d)
    sequence(d)
    display=repeats(d)
    (ROOT/'reports/v223_external.md').write_text(report(d))
    manifest=dict(version='J/W/E0',inputs=digest(INPUT),script=digest(Path(__file__)),display=display,
            pairs={name:d['stars'][name]['hist']['e']['N'] for name in TAGS},
            density=dict(scale='log',limits=[1,limit],units='per (mas/yr)^2',min_trend=30),
            selection={name:[[q['r'],q['n'],q['joint'][1]] for q in d['stars'][name]['fine']] for name in TAGS},
            images={f.name:digest(f) for f in F.glob('05*.*') if f.suffix in ('.pdf','.png')})
    (D/'v223_external_figures.json').write_text(json.dumps(manifest,indent=2)+'\n')

if __name__=='__main__':main()

