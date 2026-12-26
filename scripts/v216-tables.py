"""Human-readable paired comparisons. Only signed public aggregates are used."""
import json
from pathlib import Path
import numpy as np

def read(name):
    return json.loads(Path('results/summary/v216_'+name+'.json').read_text())
def fmt(q,p=2):
    if q is None:return '—'
    if isinstance(q,(list,tuple,np.ndarray)):return ' / '.join(fmt(x,p) for x in q)
    return f'{q:.{p}f}'
def pc(q):
    return fmt(100*np.array(q),1)
def ci(x):
    return '['+fmt(x[0])+', '+fmt(x[1])+']' if x is not None and None not in x else '—'
lines=['# v2.16 同源验收表','',
'自行及其偏差均为 mas/yr。两轴数字依次为东、北。星等为主表观测 r，主档按左闭右开统计，23 代表 23–23.5。亮星、留出星系合并可用亮度。HLC、GPS1+ 差为本目录减外表。尾率按二维模长超过 20 统计。比例列用百分数。无区间的稀疏格仅描述。','']
def section(name,heads):
    lines.extend(['## '+name,'','|'+'|'.join(heads.split(','))+'|','|'+'|'.join(['---']*len(heads.split(',')))+'|'])
def emit(*items):
    lines.append('|'+'|'.join(str(x) for x in items)+'|')
field={'test':'Gaia 验证星','held':'留出星系','QSO':'QSO','GPS1+':'GPS1+','HLC':'HLC'}
groups=['origin','early','late']
for stage,title in [('new','新天区'),('dev','开发区')]:
    flow=read('flow_'+stage)['flow']
    section(title+'的样本流','样本,机会,历史去重后,J 与 L 支持,三架共同支持,共同天区数,扫描条带数,实际夜数')
    for k,q in flow.items():
        a=q['JL']
        emit(field.get(k,k),q['all']['n'],q['fresh']['n'],a['n'],q['joint_frame']['n'],a['blocks'],a['runs'],a['late'])
    lines.extend(['','上表为拟合前的测量资格。三架交集另需 G、A、H 同物理组支持。扫描条带按 run 和 camcol 的组合计。',''])
    for suffix,pair,heading in [('', 'JL','生产和局部网'),('3','GH','两类参考均可用的完整轨迹')]:
        report=read('metrics_'+stage+suffix)
        section(title+' · '+heading,'样本,档,同源 N,模型,零点,NMAD,P68,P95,尾率,1σ,95%')
        stats=[]
        for key,q in report['metrics'].items():
            name,mag=key.split('_')
            for sel in (['multi','indep'] if stage=='new' else ['multi']):
                a=q.get(sel,{})
                if 'J' not in a:continue
                k=field.get(name,name)+(' 双端新' if sel=='indep' else '')
                for m in report['modes']:
                    z=a[m]
                    emit(k,mag if mag!='0' else '全',a['n'],m,fmt(z['bias'],3),fmt(z['nmad']),fmt(z['p68']),fmt(z['p95']),fmt(100*z['tail']),pc(z['c1']),pc(z['c95']))
                if mag!='23':stats.append((k,mag,a))
        lines.extend(['','主区联合多历元，留出星系为跨巡天且跨度至少一年。双端新为上表相应组的子集。G、A、H 分别为严格交集上的 J 响应星系、锚星、联合网。全时基、双历元和 NSC-only 的可用范围及所有指标见 [分层数据](../results/summary/v216_metrics_'+stage+suffix+'.json)。',''])
        section(title+' · '+pair[1]+' 相对 '+pair[0]+' 的变化与配对 95% 区间','样本,档,块/早扫描/末夜,配对位移中位数,P68变化 %,按块,按早扫描,按末夜,最难检出变化 %,尾率增量 pp,两轴 1σ 偏离增量 pp')
        for k,mag,a in stats:
            def rng(g):
                if 'ci_'+g not in a:return '—'
                return ci([row[2] for row in a['ci_'+g][pair]])
            b=a['paired'][pair]
            m=a.get('power',{}).get(pair,{}).get('mde',[None]*3)[2]
            emit(k,mag if mag!='0' else '全','/'.join(str(a[g]) for g in groups),fmt(a['shift'][pair],3),fmt(b[2]),*[rng(g) for g in groups],fmt(m),fmt(b[3]),fmt(b[4:6]))
        lines.extend(['','P68 变化为相对百分比，正值表示更差。最难检出变化为三个可用分组中最保守的 80% 功效近似。pp 表示百分点。分组可能共享上游标定。',''])
    a=read('spatial_'+stage)
    section(title+' · 0.05° 至 0.5° 的平行移动点积','样本,源对,J,L,去均值 J/L,打乱位置 J/L,绝对相关变化区间（天区）,早扫描,末夜')
    for tag,z in a['pairs'].items():
        if not z['possible'] or not z['n'][-1]:continue
        emit(tag,z['n'][-1],*[fmt(x) for x in z['raw'][-1]],fmt(z['centered'][-1]),fmt(z['shuffle_centered'][-1]),*[ci(z['errors'][k]['main']['abs_delta'][1]) for k in groups])
    lines.extend(['','单位为 (mas/yr)²。QQ、Qgal、QGaia 的 Q 使用 21–23 等，gal 为独立留出星系，绝对相关变化为 |L|−|J|。',''])
    a=read('variance_'+stage)
    section(title+' · 固定估计下的误差检验','样本,档,N,模型,轴向 σ,归一化 NMAD,原轴向覆盖,替代轴向覆盖,原椭圆 68/95,替代椭圆 68/95')
    for name,q in a['samples'].items():
        for b in (['all'] if name=='held' else ['primary'] if name=='test' else ['p21','p22','p23']):
            for m,z in q['bins'].get(b,{}).items():
                if 'base' not in z:continue
                x,y=z['base'],z['alternate']
                emit(field.get(name,name),b,z['n'],m,fmt(x['sigma']),fmt(x['nmad_z']),pc(x['coverage'][:2]),pc(y['coverage'][:2]),pc(x['coverage'][4:]),pc(y['coverage'][4:]))
    lines.extend(['','此处星系为全部有解留出对象。替代误差只改变传播的底噪，原测量权重保持不变。其他样本为主区多历元，外表误差按不相关近似相加。',''])
section('新区可用模式与条件响应','样本,联合（含双历元）,双历元,NSC-only,双端新,有颜色多历元数,J 色斜率,L 色斜率,J 星等斜率,L 星等斜率')
for name in ['QSO','HLC','test']:
    t=read('metrics_new')['metrics'][name+'_0']
    z=t['multi']['conditional']
    emit(field[name],*[t[q]['n'] for q in ['joint','dual','nsc','indep']],z['n'],
         *[fmt(v,3) for x in z['slope'] for v in x])
lines.extend(['','两轴单位 mas/yr/mag。在同来源块内扣共同均值后同时回归观测 g−i 与 r。此表为全亮度描述，不作为再标定系数。',''])
section('零点、尾部与覆盖的约束','样本,档,参照,东向中位 95%,北向中位 95%,尾率增量 95% pp,东 1σ 偏离增量 95% pp,北 1σ 偏离增量 95% pp')
for suff,pair in [('', 'JL'),('3','GH')]:
    t=read('metrics_new'+suff)
    for tag in ['QSO_21','QSO_22','HLC_21','HLC_22','test_0','held_0']:
        name,mag=tag.split('_')
        z=t['metrics'][tag]['multi']
        for m in pair:
            vals=z.get('level_origin')
            sd=vals[t['modes'].index(m)] if vals else None
            diff=z.get('ci_origin',{}).get(pair) if m==pair[1] else None
            emit(field[name],mag if mag!='0' else '全',m,*[ci([row[i] for row in arr]) if arr else '—'
                  for arr,i in [(sd,0),(sd,1),(diff,3),(diff,4),(diff,5)]])
lines.extend(['','以来源块配对重采样，L 相对 J、H 相对 G。表中横线包括基准行、独立支持不足。早扫描和末夜重采样见对应 metrics 汇总。',''])
section('NGC 5466 条件协方差','组,子区,人数,方法,均值,独立项 EE EN NN,共同项 EE EN NN,总量 EE EN NN')
def sym(a):return fmt([a[0][0],a[0][1],a[1][1]],5)
cl=read('cluster')
for k in ('bright','faint'):
    for r in ['target','inner','outer','off']:
        a=cl['population'][k][r]
        for m in 'JL':
            emit(k,r,a['n'],m,fmt(a[m]['mean'],3),*[sym(a[m][x]) for x in ('independent','common','cov')])
for k,a in cl['contrast'].items():
    for m in 'JL':
        z=a[m]['delta']
        emit('暗减亮',k,'—',m,fmt(z['mean'],3),*[sym(z[x]) for x in ('independent','common','cov')])
lines.extend(['','协方差单位 (mas/yr)²，未含星团内禀及未建模空间项。独立与共同项沿用同步参考和系数扰动，亮暗差直接按带符号权重传播。',''])
section('不同孔径的 21–23 等零运动对照预测','内外半径 °,模型,共同迹,共同迹 95%,独立单源迹,N=5,N=10,N=20,N=50,N=100,N=300')
for a in read('spatial_new')['pairs']['QQ']['population']:
    for i,m in enumerate('JL'):
        emit(fmt([a['inner'],a['radius']],3),m,fmt(a['common'][i]),ci(a['common_ci'][i]),fmt(a['individual'][i]),
            *[fmt(np.sqrt(row[i])) if row[i] is not None and row[i]>=0 else '—' for row in a['trace']])
lines.extend(['','迹单位 (mas/yr)²，N 列为去总体均值后的条件径向 RMS，单位 mas/yr。经验负值与不可用预测保留，不当作负噪声。',''])
Path('reports/v216_science_tables.md').write_text('\n'.join(lines).strip()+'\n')
