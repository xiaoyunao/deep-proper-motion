"""Recreate all tables without opening the private release."""
import csv,gzip,io,json
from pathlib import Path
R=Path('results/summary')
def read(k):return json.loads((R/f'v225_{k}.json').read_text())
o=[]
def fmt(x):
    if isinstance(x,list):return ' / '.join(map(fmt,x))
    if x is None:return '—'
    return format(x,'.3f') if isinstance(x,float) else str(x)
def heading(x):o.append('\n## '+x+'\n')
def row(*x):o.append('|'+'|'.join(map(fmt,x))+'|')
def header(x):
    row(*x.split())
    row(*(['---']*len(x.split())))
o.append('# v2.25　配对科学表\n\n向量顺序为东 / 北。位置 mas，自行 mas/yr，斜率另除以 mag。— 表示无此计算或支持不足。分母保留回退。文件名均省略 results/summary/v225_ 和 .json。')
s=read('selection')
heading('筛选　selection.cuts 与 balance')
header('条件 N 有效 22.5–23 累计斜率 撤一人数 撤一斜率')
for k,v in s['cuts'].items():
    a,b=v['cumulative'],v['withdraw']
    row(k,a['n'],a['valid'],a['faint'],a['s'][0],b['n'],b['s'][0])
o.append('\n母体限于组内既有保留也有排除者。重权按组内保留比例。各行共同域变化。\n')
header('配平 共同N 保留N 有效N 重权斜率 保留斜率 组内母体 组内保留')
for a in s['balance']:
    row(a['by'],a['common']['n'],a['hq']['n'],a['neff'],a['matched'][0],a['hq']['s'][0],a['within'][0],a['hq_within'][0])
heading('转移参数　train.fits.5normal')
o.append('QSO 另按外折。R=21 枢轴，M2 最后一列为折后增量，误差按来源块扰动。\n')
header('仪器/带 训练N 测量 M1 标准差 M2线性 M2附加')
for k,(a,b) in read('train')['fits']['5normal'].items():
    row(k,a['n'],a['visits'],a['beta'][0],a['se'][0],*b['beta'])
heading('逐带实改　project.slices 与 bands.bands')
header('r下界 带 总源 实改源 总测量 实改测量 旧M非零 单开P68 单开斜率')
for m in (21,22):
    x=read('project')['slices'][str(('validate',float(m)))]
    for k in 'griz':
        z=[t for t in read('bands')['bands']['validate/DECam/'+k] if m<=t[0]<m+1]
        row(m,k,x['n'],x[k]['n'],*[sum(t[j] for t in z) for j in (2,3,4)],x[k]['all']['p68'],x[k]['all']['slope'])
e=read('evaluate')
for k in ['validate/21','validate/22','development/22','gaia/total','held/total','HLC/21','HLC/22','GPS1+/21','GPS1+/22']:
    x=e[k]
    heading('evaluate　'+k)
    o.append('总源 {}，星等实改 {}，局部实改 {}，i 实改 {}，来源块 {}。尾率按模长超过 20。空间 RMS 少于五格仅作描述。\n'.format(*x['support']))
    header('方案 中位 斜率 NMAD P68 尾率% 格数 RMS 1σ覆盖')
    for n,v in x.items():
        if not isinstance(v,dict) or 'med' not in v:continue
        row(n,v['med'],v['slope'],v['nmad'],v['p68'],v['tail']*100,v['cells'],v['rms'],v.get('coverage',[None])[0])
heading('配对差　interval')
o.append('± 为物理组和天空删组最大标准误的 1.96 倍，表示条件敏感度。共组重叠，非独立置信保证。联合验收使用 audit.guard 的 t 包络。列顺序同 effects.csv。')
with (R/'v225_effects.csv').open('w',newline='') as fp:
    w=csv.writer(fp,lineterminator=chr(10))
    w.writerow('sample method n metric unit estimate lower upper cells scan_groups exposure_groups night_groups missing'.split())
    for k,x in read('interval').items():
        lab,m=k.split('/')
        a=e[lab+'/'+m.replace('hq','').replace('all','total')]
        if 'hq' in m:a=a['strata']['hq']
        o.append('\n### '+k+'　N='+str(a['A']['n'])+'\n')
        header('差 E N 东斜率 北斜率 P68 尾率百分点')
        for i,key in enumerate('A B C D B-A C-A D-C D-B D-B-C+A D-A'.split()):
            line=[]
            for j,(v,y) in enumerate(zip(x['estimate'][i],x['half95'][i])):
                ok=v is not None and y is not None
                unit='fraction' if j==5 else ('mas/yr/mag' if j in (2,3) else 'mas/yr')
                field='E N dEdr dNdr P68 tail20 RMS NMAD_E NMAD_N'.split()[j]
                w.writerow([k,key,a['A']['n'],field,unit,v,v-y if ok else '',v+y if ok else '',a['A']['cells'],*[x[t]['groups'] for t in ('scan','exp','night')],'' if ok else 'insufficient joint support'])
                h=100 if j==5 else 1
                line.append(f'{v*h:+.3f}±{y*h:.3f}' if ok else '—')
            if i>=4:row(key,*line[:6])
heading('星团　cluster.all.matched1')
q=read('cluster')['all']['matched1']
header('方案 亮 暗 暗减亮 差的共同标准差')
for k in 'raw C0 net pointK L A B C D S T late ion wrong'.split():
    row(k,*q[k],q[k+'common'][2] if k in 'ABCD' else None)
o.append('\n同步差量另见 groups.change_common。fields 按固定场半径、最低成员数、实际抽取人数分别列场均和分半。')
heading('原点与去中心、二维覆盖和尾部进出　readout.strata')
r=read('readout')
o.append('椭圆为两轴相关的 χ²(2) 分位，列出 68% / 95% 实际覆盖。进出均相对原 J。低于 10 人只存人数。分层可重叠。')
o.append('')
header('样本 层 N 原点J 原点D 去中心D 逐格D 原方差权D 椭圆D 进入 离开')
for k,t in r['strata'].items():
    for label,b in t.items():
        if 'D' not in b:continue
        a=b['D']
        row(k,label,a['n'],b['A']['p68'],a['p68'],a['center68'],a['sky'],a['fixed'],a['ellipse'],a['tail_in'],a['tail_out'])
heading('主比较 D 对 J　readout.effects')
o.append('点估计 ± 整组删一 t 半宽，括号为两档两轴同时保护半宽。比值列为相对变化，尾为百分点，斜率与中位均为绝对值之差。格、扫描、曝光、夜的独立数、集中度与失去支持的项见 interval、readout。')
o.append('')
header('样本 N P68变化% 尾率变化 东斜率 北斜率 东中位 北中位')
for k,t in r['effects'].items():
    line=[]
    for i,value in enumerate(t['point']):
        a=100 if i<2 else 1
        line.append(f"{a*value:+.3f}±{a*t['half'][i]:.3f}({a*t['joint'][i]:.3f})" if value is not None and t['half'] and t['half'][i] is not None else '—')
    row(k,t['n'],*line)
heading('空间支持　readout.rms')
header('样本 入格人数 格数 A B C D 错图')
for k,t in r['rms'].items():
    row(k,t['n'],t['cells'],*[t['values'].get(x) for x in ['A','B','C','D','wrong']])
heading('星团观测组　audit.observing_groups')
header('组 波段 测量 环 旁场 亮失基 暗失基 亮投影 暗投影')
for i,z in enumerate(read('audit')['observing_groups']):
    row('S'+str(i+1) if i<6 else 'N'+str(i-5),z['band'],z['n'],z['on'],z['off'],*[a[1] for a in z['hits_losses']],*z['projection']['matched1'])
heading('共同场　closure.fields')
o.append('同一固定场内取相同身份，抽取人数等于最低门槛时列示。半差经人数缩放。共同误差逐次带符号合并。少于 5 场空缺。')
o.append('')
header('角色 半径度 每场人数 场数 A场均RMS D场均RMS D半差 D共同 D独立')
for z in read('closure')['fields']:
    t=z['samples'].get(str(z['floor']))
    if t:row(z['role'],z['radius'],z['floor'],z['fields'],t['A']['rms'],t['D']['rms'],t['D']['half'],t['D']['common'],t['D']['ind'])
Path('reports/v225_science_tables.md').write_text('\n'.join(o)+'\n')
def emit(x,path):
    if isinstance(x,(list,dict)):
        for k,v in (enumerate(x) if isinstance(x,list) else x.items()):yield from emit(v,path+[str(k)])
    else:yield [' / '.join(path),x,'absent or unsupported' if x is None else '']
with gzip.GzipFile(str(R/'v225_flat.csv.gz'),'wb',mtime=0) as fh:
    with io.TextIOWrapper(fh,encoding='utf8',newline='') as stream:
        w=csv.writer(stream);w.writerow(['aggregate_path','value','missing'])
        for src in sorted(R.glob('v225_*.json')):
            if src.stem!='v225_manifest':w.writerows(emit(json.loads(src.read_text()),[src.stem]))
