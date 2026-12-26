"""Read only public aggregates. No hidden re-fitting or parameter search."""
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
STAGES={'extra':'v2.18','fresh':'v2.17','new':'v2.16','dev':'开发'}
BINS={'20':'20–21','21':'21–22','22':'22–23','23':'23–23.5'}
GROUPS=('origin','early','late')


def read(k):
    return json.loads((ROOT/f'results/summary/v218_{k}.json').read_text())


def f(x,mult=1,digits=2):
    if x is None:return '—'
    if isinstance(x,(list,tuple)):return ' / '.join(f(t,mult,digits) for t in x)
    return f'{x*mult:.{digits}f}'


def table(title,columns,rows,note):
    assert all(len(r)==len(columns) for r in rows)
    return ['## '+title,'',note,'']+['|'+'|'.join(map(str,row))+'|' for row in
               [columns,['---']*len(columns),*rows]]+['']


def ci(d,k,index,delta=False):
    if any(k+g not in d for g in GROUPS):return '—'
    rows=[d[k+g]['JT'] if delta else d[k+g][1] for g in GROUPS]
    return '['+f(min(x[0][index] for x in rows))+', '+f(max(x[1][index] for x in rows))+']'


def render():
    noise=[];fixed=[];coverage=[];overlap=[];pairs=[];stars=[];pred=[];transfer=[]
    names={'nsc_night':'同夜异曝光 − 异夜','nsc_exposure_night':'同曝光 − 异夜',
           'nsc_exposure_same_night':'同曝光 − 同夜异曝光','sdss_group_run':'同扫描及相机列 − 异扫描'}
    for tag,label in STAGES.items():
        a=read(f'audit_{tag}')['flow']
        counts=a['tasks']['pm']
        fixed.append([label,a['origins'],a['visits'],a['tracks'],*[counts.get(k,0) for k in
                      ('test','held','QSO','HLC','GPS1+')],*[a['max_'+k] for k in ('dpm','dcov')]])
        for key,v in a.get('novel_support',{}).items():
            overlap.append([key,int(counts[key]),*[int(v[k]) for k in ('run','exposure','night','independent')]])
        model=read('noise')['model'] if tag=='dev' else read(f'check_{tag}')
        for arm,d in model['diagnostics'].items():
            noise.append([label,arm,d['n'],d['origins'],f(d.get('estimate')),f(d.get('bias'))])
        paired=read(f'pairs_{tag}')
        for key,v in paired['comparisons'].items():
            p=v['primary']
            if 'median' not in p:continue
            pairs.append([label,names[key],p['origins'],p['pair_filters'],*[f(p['median'][i]) for i in (4,5,6)],
                          f(p.get('median_ci',[None]*7)[6])])
        m=read(f'faint_{tag}')
        rows=[('留出星系',m['held_all'])]
        for sample,series in m['samples'].items():
            for b,mag in BINS.items():
                rows.append((sample+' '+mag,series[b]['raw']))
            if sample=='QSO':continue
            for b in ('22','22a','22b','23'):
                x=m['external_mag'][sample]['both'][b]
                stars.append([label,sample,dict(BINS,**{'22a':'22–22.5','22b':'22.5–23'})[b],x['n'],
                              x.get('origin',0),f(x.get('J',{}).get('bias')),f(x.get('T',{}).get('bias')),
                              ci(x,'level_',0),ci(x,'level_',1)])
        for title,x in rows:
            if 'T' not in x:continue
            j,b=x['J'],x['T']
            transfer.append([label,title,x['n'],x['origin'],x['early'],x['late'],f(j['bias']),f(b['bias']),
                             f(b['nmad']),f([j['p68'],b['p68']]),f([j['tail'],b['tail']],100),
                             ci(x,'ci_',2,True),ci(x,'level_',0),ci(x,'level_',1)])
        for task,s in read(f'scores_{tag}')['tasks'].items():
            keys=[('test','bright','point'),('held','all','all')]
            keys+=[('QSO',b,'all') for b in BINS]+[('QSO',b,'point') for b in BINS]
            keys+=[('pooled','all',k) for k in ('all','single_run','multi_run','repeat','no_repeat')]
            if task!='pm':
                keys+=[(k,b,'point') for k in ('HLC','GPS1+') for b in BINS]
            for sample,mag,subset in keys:
                row=s.get(sample,{}).get(mag,{}).get(subset,{})
                if 'W' not in row:continue
                def score(mode,metric):
                    return f(row.get(mode,{}).get(metric),100,1)
                line=[label,task,sample,BINS.get(mag,mag),subset,row['n'],row['pointlike'],
                      *[score(m,y) for y in ('c1','c95','tail3') for m in 'WFN']]
                (coverage if task=='pm' else pred).append(line)
    s=['# v2.18　固定 T 的实测验收表','',
       'v2.18 是追加来源，v2.17 和 v2.16 为披露样本复查。开发样本参加底噪训练。各轴按东 / 北排列。自行单位 mas/yr，位置单位 mas。','']
    s+=table('固定解复核',['批次','块','测量','轨迹','亮星','星系','QSO','HLC','GPS1+','最大自行差','最大协方差差'],fixed,
             '先按整源排除训练重叠。差值针对归档 T 和重新恢复的估计量，协方差单位 (mas/yr)²。追加区域首次应用 T，无历史差值。')
    s+=table('追加样本的观测独立性',['类别','轨迹','扫描全新','曝光全新','夜全新','三者全新'],overlap,
             '各列均为源数。计入全新要求该源对应一侧的所有观测组均未在历史试验缓存中出现。test 指亮恒星，held 指留出星系。')
    s+=table('亮星等效底噪',['批次','检验','星数','块','尺度','位置残差中位数'],noise,
             '单位置按巡天，same 与 other 分别是同仪器同夜与异夜的不同曝光差，尺度已换成单次 RMS。只有开发批参与估计候选参数，其余尺度用于诊断。')
    s+=table('共同观测的跨星相关',['批次','对照','块','星对及滤光片','实测差','同步抽样预期','剩余差','剩余差区间'],pairs,
             '0.05°–0.5° 内同星对残差点积差，来源均值的中位数，单位 mas²。剩余差先分块扣除再取中位数。最后一列是按来源重抽的 95% 上下界。')
    s+=table('配对自行与零点',['批次','对象及主表 r','N','块','早扫描','末夜','J 中位数','T 中位数','T NMAD','P68 J / T','尾率 J / T (%)','P68 变化 (%)','T 东区间','T 北区间'],transfer,
             'HLC 与 GPS1+ 为外表差。尾率阈值 20 mas/yr。区间取按来源、最早扫描和最后夜分别重抽的 95% 区间外包，少于五组省略。变化为 100 × (T/J − 1)，负值代表改善。')
    s+=table('要求主表与恒星外表 r 同档',['批次','外表','两侧 r','N','块','J 中位差','T 中位差','T 东区间','T 北区间'],stars,
             '这是光度分箱敏感性检验。跨档配对仍保留在原统计中。少于十个对象仅列分母。')
    cols=['批次','量','样本','r','选择','N','适用 N']+[m+' '+y for y in ('1σ','95%','>3σ') for m in 'WFN']
    note='逐轴比例均为百分数。test 为 Gaia 亮星，held 为留出星系。W 为原误差，F 仅换底噪，N 进一步计入同夜相关。point 为点源响应角色，all 包含保留 W 的非点源，pooled 仅合并适用点源。repeat 表示 NSC 至少一晚重复。95% 用 1.96σ。'
    s+=table('自行误差覆盖',cols,coverage,note+' 外表恒星自行不参与单表误差覆盖验收。')
    s+=table('留出位置覆盖',cols,pred,note+' sdss 或 nsc 分别留一整次扫描或一整夜，限该侧可重复且训练跨度充足。不同检验的星源可重叠。')
    return '\n'.join(s).replace('|None|None|','|—|—|')


if __name__=='__main__':
    (ROOT/'reports/v218_science_tables.md').write_text(render())
