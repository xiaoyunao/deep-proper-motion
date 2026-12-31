"""Rebuild integrated tables using only public aggregate evidence. No remote access."""
import json,math
from pathlib import Path
def build(root):
    work=root/'results/summary/v228'
    read=lambda k:json.loads((work/(k+'.json')).read_bytes())
    main=read('paired_main')['rows']
    aux=read('paired_audit')['raw']['opportunity']
    raw=read('raw')
    equal=read('equal')
    reverse=read('census/reverse')['all']
    h=read('motion')
    text=[]
    a=text.append
    def row(*cols):
        a('|'+'|'.join(str(v) for v in cols)+'|')
    def table(*fields):
        a('');row(*fields);row(*['---']*len(fields))
    def pair(x):return f'{x[0]:+.3f} / {x[1]:+.3f}'
    a('# v2.28 · 同源精度、样本可见度和实际使用范围')
    a('')
    a('全篇自行量为 mas/yr，E 为东向 μα*，N 为北向 μδ。X 指 Xiao 2025 的 DESI 地基行。J、T 指冻结成员的历史基准与签发全域结果。原点 P68 是二维模长的第 68 百分位。采用星系参考，未扣除 QSO 均值。')
    a('')
    a('分表与图件按科学问题组织。图 1 见[天空、恒星和独立星系](v228_footprint.md)，图 2–4 与 5b 见[光谱、空间及北偏](v228_qso_facts.md)，图 5a、5c 见[分半与场均](v228_repeat.md)，图 6 见[15 团、NGC 5466、HLC、GPS1+ 与 Gaia](v228_clusters.md)。[处理流程](v228_pipeline_audit.md)说明暴露的选择和误差问题。')
    a('\n## 1　同一批物理身份')
    table('项目观测 r','共同人数','X / J / T P68','T 降幅及 95% 区间','>20 X → T (%)','T E / N 中位','T 68 / 95 椭圆 (%)')
    for tag,label in [('all','全档'),('21_23','21–23'),('lt20','<20'),('20','20–21'),('21','21–22'),('22','22–23'),('23','23–23.5')]:
        x=main[tag]; s=x['paired']; t=s['T']; c=t['coverage']; win=s['T_vs_X']
        ci=x.get('paired_ci',{}).get('T_vs_X',{}).get('p68_gain_pct')
        row(label,f"{s['n']:,}",' / '.join(f"{s[q]['p68']:.3f}" for q in 'XJT'),
            f"{win['p68_gain_pct']:.2f}%"+(' [%.2f, %.2f]'%tuple(ci) if ci else ''),
            '%.2f → %.2f'%(s['X']['frac20']*100,t['frac20']*100),pair(t['median']),
            '%.2f / %.2f'%(100*c['ellipse68'],100*c['ellipse95']))
    a('\n区间来自共同大块配对重采样。21–23 合并后 53,035 人从超尾回到阈内，10,838 人反向越界。东向绝对中位增加 0.076，北向减少 0.289。两主档 T 的四个同时区间均在 ±0.30 内，也都不含零。精度通过与绝对零点完全消失是不同判断。')
    table('项目 r','同源条件','人数','X → T P68','改善','>20 T (%)','T E / N 中位')
    for tag in ['21','22','21_23']:
        for name in ['single','multi','long_good_multi','first_point','lost_B','no_local']:
            s=main[tag]['paired_subsets'][name]
            if 'T_vs_X' not in s:continue
            row(tag.replace('_','–') if '_' in tag else tag+'–'+str(int(tag)+1),name,f"{s['n']:,}",
                f"{s['X']['p68']:.3f} → {s['T']['p68']:.3f}",f"{s['T_vs_X']['p68_gain_pct']:.2f}%",
                f"{100*s['T']['frac20']:.2f}",pair(s['T']['median']))
    a('\n同档内仍有天区、形态、误差和观测条件差异，单与多扫增益不能解读为随机增加一次扫描的因果效果。首次点源是按历史角色重放。没有 X 的 67,200 人不能直接计算相对改善。')
    table('项目 r','全光谱 T 人数 / P68','缺 X 人数 / T P68','X、J、T、NSC 共同人数','NSC / X / J / T P68')
    for tag in ['21','22','21_23','23']:
        d=main[tag];g=d['with_NSC']
        row(tag,*[f"{d[k]['n']:,} / {d[k]['T']['p68']:.3f}" for k in ['all_spec','without_X']],f"{g['n']:,}",
           ' / '.join(f"{g[m]['p68']:.3f}" for m in ('NSC','X','J','T')))
    a('\n21、22、23 表示从该值起的左闭区间，分别止于 22、23、23.5。21_23 表示 21–23。NSC DR2 只要求历史可用的有限配对，保留短时基和大尾，未做官方高质量等价筛选。T 与 NSC 共享位置，T 与 X 共享早期 SDSS。')
    a('\n## 2　相同足迹，有效样本和等留存对照')
    a('\n按外部光谱位置在 0.05° 扫描、参考及多历元机会掩膜相交，共 %.3f 平方度。此处不要求网格已有 A 源。使用光谱侧参考 r，保留外表各自定义。计数是这些光谱身份中可见的地基行，不估计图像级完整性或恒星纯度。'%aux['scan_multi_deg2'])
    table('外部 r','机会','同有','只 T','只 X','都无','T−X 留存百分点及 95% 区间','T / X 每平方度')
    for tag in ['all','21','22','23']:
        k=aux[tag]['common'];ci=k['rate95']['T_minus_X']
        row(tag,*[f'{k[n]:,}' for n in ['n','both','only_T','only_X','neither']],
            '%+.2f [%+.2f, %+.2f]'%(100*(k['only_T']-k['only_X'])/k['n'],ci[0]*100,ci[1]*100),
            '%.2f / %.2f'%(k['T_density'],k['X_density']))
    a('\n固定比较分母之外，按光谱来源、RING 8 和外部 0.25 等箱，将两产品各自在箱内等权降至较小可用数。比较方使用相同外部条件与总权，不以自行、拟合质量或残差选优。下表是描述性敏感性复核，等留存采用加权经验分布左分位。另限新增光谱的 ZWARN=0。优先以第 1 节逐身份结果定量。')
    table('外部样本','r 下界','块','等留存权重和','原生 X / T','等留存 X / T','同人 X / T','等留存 >20 X / T (%)')
    for pop,d in equal['targets'].items():
        for tag,k in d.items():
            if 'X' not in k:continue
            row(pop,tag,k['blocks'],f"{k['mass']:,}",*[' / '.join(f"{k[q][l]['p68']:.3f}" for q in 'XT') for l in ['native','equal','same']],
              ' / '.join(f"{100*k[q]['equal']['tail20']:.2f}" for q in 'XT'))
    a('\n首档为 16–21。22–23 等同源 P68 有改善，同时外部母集上的可用率下降，两项结论并存。')
    a('\n从全 A 按冻结 J 位置逆查原始标签，0.5″ 内最近、次近差 >0.3″、标签不重复、增量目标孤立，2,351,559 个几何唯一候选中有 2,325,637 个与历史身份一致。原 A 光谱的另 31 个未获得该严格几何复证。另有 25,922 个无历史标签的候选，25,379 来自增量光谱，25,372 距离小于 0.2″，25,890 落入共同机会，25,019 有 X，只有 232 个通过 B。原谱配对表没有这些身份的既存有效回接。保留为待确认机会，不能直接给它们贴上确认光谱标签或改动本次冻结的评价样本。')
    a('\n## 3　复查原论文 QSO 数字')
    a('\n[Xiao et al. 2025](https://arxiv.org/html/2405.04016v2) §4.2 报告 E/N 中位 +0.06/+0.12，围绕中位散布 3.29/3.55，总结为 +0.06/+0.15 与 3.23/3.57。已核对原始 V3 的 268,314,513 行、46,955,050,560 字节。223,499,702 行 DESI、44,814,811 行 Gaia；后者未参与地基比较。历史 1,821,869 条地基配对中，FLAG 0/1 各 1,796,062/25,807，坐标最近距最大 0.99848″。双轴 PM 和误差逐值相同，无重复 X 行，另用独立球面实现复查 500 对，最大差 1.48×10⁻¹⁰″。旧字段没有 FITS 单位标签，MJD_SDSS 为日，抽读的 MJD_DESI 实为约 2015–2019 的年份，按数值定义分别解析。')
    a('\n从 DR16Q 的 750,414 个位置重做 1″ 近邻得到 732,494 个有任意 X 条目的位置，比论文 734,012 少 1,518。地基与其他分别命中 371,250 和 361,245 个，两类有 1 个共同位置。按地基唯一路径，363,427 个回接 A。下表固定 16<r<21.5，改变一次光度来源。')
    table('范围','r 来源','版本','人数','E / N 中位','围绕中位 RMS','NMAD','P68')
    for tag in ['allX','same']:
        for band,d in raw[tag].items():
            for version,z in d.items():
                row(tag,{'mag':'V3 MAG_R','dr_r':'DR16Q r','r':'项目观测 r'}[band],version,f"{z['n']:,}",pair(z['median']),
                    ' / '.join('%.3f'%n for n in z['rms_about_median']),' / '.join('%.3f'%n for n in z['nmad']),f"{z['p68']:.3f}")
    a('\n没有找到原 §4.2 的逐人冻结清单和当次剪尾脚本。allX 是本次可重建的 DESI 集，same 再取相同 A 成员，均不剪尾。不能把上面任一行当作论文的精确复现。旧文两个不同摘要也不能选其一替代实际同源结果。')
    a('\n## 4　外部高自行留存')
    a('\nDR3 历史留出共 402,911 行。可搜索机会按旧定义冻结，进一步要求结构与成员有效且进入 A。以矢量差 ≤max(10, 0.15 μ) 判断，不能据 T 值重新定义候选。区间为按外部行计的 Wilson 95%，未吸收空间相关。')
    table('外部 μ','机会','在 A','同结构','J 达标','T 达标','T 且 B 达标','T / 机会及区间','同结构差值 P68 J / T')
    for tag,r in h['searchable'].items():
        n=r['total'];x=r['T']/n;z=1.96;den=1+z*z/n;mid=(x+z*z/(2*n))/den;err=z*math.sqrt(x*(1-x)/n+z*z/(4*n*n))/den
        row({'all':'全部','50':'50–100','100':'100–300','300':'300–1000','1000':'1000–2000'}[tag],
            *[f"{r[k]:,}" for k in ['total','in_A','structure_A','meet_J','T','T_B']],
            '%.2f%% [%.2f, %.2f]'%(100*x,100*max(0,mid-err),100*min(1,mid+err)),
            '—' if r['J68'] is None else '%.3f / %.3f'%(r['J68'],r['T68']))
    a('\n历史赢家决定回接机会，未另作高自行搜索。最快档 25 个机会均不在 A，没有可验证精度。未取得独立、无本目录 PM 预选的 >20 kpc 清单或团外 Pal 5 轨迹成员与距离背景。太阳反射、真实速度弥散和沿流分量未给出，星团内成员试验不替代这两项。')
    a('\n数据见 [主表](../results/summary/v228/paired_main.json)、[独立读回](../results/summary/v228/paired_audit.json)、[等留存](../results/summary/v228/equal.json)、[逆查](../results/summary/v228/census/reverse.json)、[DR16Q](../results/summary/v228/raw.json)、[高自行](../results/summary/v228/motion.json)。')
    return '\n'.join(text)+'\n'
if __name__=='__main__':
    Path('reports/v228_science_tables.md').write_text(build(Path.cwd()),encoding='utf-8')
