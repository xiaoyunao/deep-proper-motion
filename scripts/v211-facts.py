"""Build public scientific tables from checked aggregates only. Run at repository root."""
from pathlib import Path
import math
from collections import Counter
from deep_pm.io import read_summary,save_json,digest

def data(k,v=211):
    p=Path(f'results/summary/v{v}_{k}.json')
    return read_summary(p if p.exists() else p.with_suffix('.json.gz'))

def vec(x):
    return '/'.join(f'{a:+.3f}' for a in x)

def table(title,cols,rows):
    return '\n## '+title+'\n\n| '+' | '.join(cols.split(','))+' |\n|'+':---|'*len(cols.split(','))+'\n'+''.join('| '+' | '.join(map(str,r))+' |\n' for r in rows)+'\n'

def coeff(m,k):
    j=m['terms'].index(k)
    return f"{m['coefficient'][j]:+.3f} ± {math.sqrt(m['paired_cov'][j][j]):.3f}"

def band():
    core,joint,gal,sel,decision=map(data,['core','joint','response','selection','decision'])
    tr=sel['diagnostics']
    lines=['# v2.11　位置响应、参考架与自行分解\n',
    '下表是固定对象上的试验。签发值为 C0，所有追加系数为零。位置响应以 mas/mag 计，± 为 48 份同步系数实现的样本标准差。参考星系和点源独立估系数。APO 保留上游校正。零表示本次关闭，不推断物理效应为零。\n']
    rows=[]
    for r in data('support')['rows']:
        k=r['kind']
        ck=[k,'dcr']
        j=gal['kinds'].index(k) if k!='APO/r' else None
        active=ck in core['terms']
        bg=(f"{gal['coefficient'][j]:+.3f} ± {math.sqrt(gal['draw_cov'][j][j]):.3f}" if active else '0')
        ng=sum(x['bands'][k] for x in gal['components']) if j is not None else '—'
        rows.append([k,ng,f"{r['sources']:,} / {r['n']:,}",f"{r['support']:,} / {r['usable']:,}",
                  coeff(core,ck) if active else '0',bg,coeff(joint,ck) if active else '0','0'])
    lines.append(table('独立 QSO 的实际适用范围','仪器/带,已映射参考组,源 / 次,代理合格 / 核心直接项可用次数,核心点源 k,星系 k,联合点源 k,采用 k',rows))
    lines.append('各带源数有重叠。代理合格还要求颜色和几何在域内。不同于仅依赖参考架的间接响应。参考组计数仅映射 NSC。\n')
    rows=[]
    for i,p in enumerate(tr['direct']):
        k,t=joint['terms'][i]
        assert (p['kind'],p['term'])==(k,t)
        typ={'c':'L','m':'M','b':'V'}.get(t[0],'k')
        lab='k' if t=='dcr' else typ+'_'+t[-1].upper()
        slices=[vec(r['pm'][i]['p16_50_84'][1]) for r in tr['by_mag']]
        pos=p['position']['p16_50_84']
        rows.append([k,lab,coeff(joint,[k,t]),' · '.join(vec(x) for x in pos),*slices])
    lines.append(table('联合模型的逐项响应','带,项,系数,单次 a 的 E/N（16·50·84 分位）,21–22 Δμ,22–23 Δμ,23–23.5 Δμ',rows))
    lines.append('L 为稳定颜色，M 为源 r−21，V 为单次与该源同带中位星等差。位置列是开发与恒星转移缓存中受支持测量的预测位置项 a，单位 mas，校正时减去。Δμ 为开发 QSO 固定权下的直接东/北效应中位数，单位 mas/yr，含没有该带的对象。为零时可查 [全分位](../results/summary/v211_selection.json) 的 diagnostics.by_mag.pm。\n')
    rows=[]
    for r in tr['by_mag']:
        for k,v in r['reference'].items():
            rows.append([int(r['mag']),k,r['n'],*map(vec,v['p16_50_84'])])
    lines.append(table('组平移参考响应对 Δμ 的作用','r 下界,带,开发 QSO,16%,50%,84%',rows))
    lines.append('按 g、r、z 顺序逐步重定参考规范。逐源之和与整图预测一致，分位数不能相加。\n')
    rows=[]
    for r in tr['by_mag']:
        for k in ['base','reference_only','core','combined']:
            a=r[k]
            rows.append([int(r['mag']),k,a['n'],vec(a['median']),vec(a['nmad']),f"{a['p68']:.3f}",f"{100*a['tail']:.3f}%"])
    lines.append(table('开发集同源对照，reference_only 为线性诊断','r 下界,模型,N,零点 E/N,NMAD E/N,P68,>20',rows))
    rows=[]
    for r in tr['by_mag']:
        a=r['u']
        rows.append([int(r['mag']),a['n'],a['visits'],a['lost'],f"{a['leverage']['p16_50_84'][1]:.4f}",f"{a['before']['p68']:.3f}",f"{a['after']['p68']:.3f}"])
    lines.append(table('去 u 对照。杠杆为影响矩阵范数和的相对份额','r 下界,有 u 源,u 次,失去时间支持,杠杆中位,共同 P68,删 u 后 P68',rows))
    rows=[]
    for t in decision['trends']:
        if t['kind'] not in ['DECam/g','DECam/r','DECam/z']:continue
        a=t['coefficient'][0]
        rows.append([t['role'],t['kind'],t['n'],t['nights'],vec(a[:2]),vec(a[4:6])])
    lines.append(table('同组控制后的方向斜率，mas/mag','用途,带,次数,独立夜,C0 天顶/正交,核心 天顶/正交',rows))
    lines.append('fresh 为确认 QSO，held 为留出星系，transfer 为 DR3 亮星。非 DR3 的比较位置随其他夜一起变化。\n')
    Path('reports/v211_terms.md').write_text(''.join(lines).rstrip()+'\n')

def pairs():
    lines=['# v2.11　同源科学事实表\n','均为签发的 C0。单位 mas/yr，尾部为矢量模大于 20 的百分比。每对目录各有自己的共同分母。r 左闭右开，23 档止于 23.5。\n']
    for name,label in [('xiao','Xiao2025 地基行，仅主区联合解'),('nsc','NSC DR2，各模式及扫描外附表')]:
        rows=[]
        for x in data('pairs')['rows']:
            if x['comparison']!=name or x['mag']<21:continue
            a,c=x['ours'],x['external']
            if name=='xiao':assert x['region']=='inside' and x['mode'].startswith('joint')
            assert a['n']==c['n']
            values=[x['region'],x['mode'],int(x['mag']),f"{a['n']:,}"]
            if a['n']<5:rows.append(values+['—']*6);continue
            rows.append(values+[f"{a['radial_p68']:.3f} / {c['radial_p68']:.3f}",f"{100*(1-a['radial_p68']/c['radial_p68']):+.2f}%",
                     vec(a['median'])+' · '+vec(c['median']),vec(a['nmad'])+' · '+vec(c['nmad']),
                     f"{100*a['tail']['rate']:.2f} / {100*c['tail']['rate']:.2f}",'小样本' if a['n']<100 else ''])
        lines.append(table(label,'范围,模式,r 下界,N,P68 本/外,降低,中位 E/N 本·外,NMAD E/N 本·外,尾部 本/外,备注',rows))
    lines.append('inside 为登记内且位于 SDSS 扫描，footprint 为完整登记，outside_scan 为登记内扫描外。joint 包含双历元，all 含各模式，行间不可累加。尾部 Wilson 区间见 [配对统计](../results/summary/v211_pairs.json)。\n')
    rows=[]
    for k,x in data('stars')['samples'].items():
        for r in x['mag']:
            a=r['all_opportunities']
            c=r['joint']['matched']
            if not c:continue
            if c['n']<5:
                rows.append([k,r['lower'],a['parent'],a['position']['k'],a['shifted']['k'],c['n'],'—','—','—','—'])
                continue
            rows.append([k,r['lower'],a['parent'],a['position']['k'],a['shifted']['k'],c['n'],vec(c['median']),vec(c['nmad']),f"{c['p68']:.3f}",f"{c['tail']*100:.2f}%"])
    lines.append(table('外部星等。机会、位置重现与位移对照用全部模式，差值为主区联合减外部','外表,r 下界,机会,位置匹配,位移匹配,联合 N,中位 E/N,NMAD E/N,差向量 P68,>20',rows))
    lines.append('恒星差异包含两表误差与共享输入。位置匹配率不代表身份正确率。[逐档区间](../results/summary/v211_stars.json)\n')
    rows=[]
    for z in data('external')['latent']:
        if not z['sensitivity']:continue
        first=z['sensitivity'][0]
        rows.append([z['name'],z['axis'],z['selection'],sum(t['n'] for t in first['fit']),
            f"{first['observed']:.3f}",f"{first['inverse']:.3f}",*[vec(x['predicted']) for x in z['sensitivity']]])
    lines.append(table('单位尺度前向检验。各列为 20 次模拟斜率的 16/50/84 分位','外表,轴,条件,N,y 对 x,x 对 y,ρ=0,ρ=.25,ρ=.5',rows))
    lines.append('x 是本目录，y 是外表。long 要求时基 ≥10 年、本方该轴误差 <7、外部 <12。分层少于 200 的组不进模拟。各层自由 b、收敛状态、混合权重、分箱和模式见 [外部统计](../results/summary/v211_external.json.gz)。\n')
    counts=Counter()
    for x in data('scope',210)['rows']:
        counts[x['status'],x['mode'],x['mag']=='unknown']+=x['n']
    lines.append(table('主表全部输出状态','状态,模式,有 r,缺 r',[[k,m,f'{counts[k,m,False]:,}',f'{counts[k,m,True]:,}'] for k,m in sorted(set(k[:2] for k in counts))]))
    assert sum(counts.values())==data('release')['readback']['rows']
    Path('reports/v211_science_tables.md').write_text(''.join(lines).rstrip()+'\n')

def manifest():
    import gzip
    from hashlib import sha256
    from PIL import Image
    out=Path('results/summary')
    signed=data('release')
    check={}
    for path in sorted(out.glob('v211_*.json*')):
        if path.name=='v211_changes.json':continue
        raw=gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_bytes()
        check[path.name[5:].split('.')[0]]=sha256(raw).hexdigest()
    assert signed['parent']==digest(out/'v210_release.json')
    assert signed['code']==digest(Path('src/deep_pm/final_release_v211.py'))
    assert signed['protocol']==digest(Path('docs/protocol_v211.md'))
    assert all(check[k]==v for k,v in signed['dependencies'].items())
    assert check['decision']==data('science')['decision']
    assert check['endpoint']==data('independence')['endpoint']
    assert data('decision')['positions']==data('panels')['positions']
    assert data('staging')['same_except_role'] and data('staging')['confirmed']==data('confirmation')['sha']
    assert data('resource_final')['conditional_used']==0
    figures={}
    for p in sorted(Path('figures/v211_production').glob('*.png')):
        pdf=p.with_suffix('.pdf')
        assert pdf.read_bytes().startswith(b'%PDF')
        with Image.open(p) as img:
            assert img.width>=1200
            img.verify()
        figures[p.stem]=dict(pdf=digest(pdf),png=digest(p))
    assert len(figures)==16
    assert all(len(r['trend'])==20 for r in data('fig3')['rows'])
    assert data('variance')['revised']==258785
    assert data('independence')['cases']['no_direct']['n']+data('independence')['cases']['used_direct']['n']==87565
    assert data('support')['overlap']['physical_id']['shared']==0
    dd=data('decision')
    e=data('endpoint')
    assert e['protection'] and e['bias'] and not dd['accepted']
    q=dd['geometry']['point']
    assert q[2]<.8*q[0] and q[3]-q[1]>.5
    pairs=[r for r in data('pairs')['rows'] if r['comparison']=='xiao' and r['mode']=='joint_multi_epoch' and r['mag']>=21]
    assert [r['ours']['n'] for r in pairs]==[840851,505907,44213]
    save_json(out/'v211_changes.json',dict(version='2.11',previous='145121a',adopted='C0',access=signed['access'],
       changes=signed['change_counts'],extra_dcr=0,changed_reference_components=0,reused_amendments=258785,
       source_ledger=signed['readback'],candidate_only=dict(field=e['field'],zenith_perp_before_after=q),
       xiao_pairs=pairs,sha256_decompressed_json=check,figures=figures,
       cleanup=dict(empty_job_folders=10,temporary_bytes=data('staging')['bytes']),
       script=digest(Path(__file__))))
    print('Verified',len(check),'aggregate hashes and',len(figures),'PNG/PDF sets')

if __name__=='__main__':
    band()
    pairs()
    manifest()
