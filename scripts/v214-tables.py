"""Regenerate the compact science tables from aggregate receipts."""
from pathlib import Path
import json
def get(n):
    return json.loads(Path('results/summary/v214_'+n+'.json').read_text())
def f(v):
    if v is None:return '—'
    if isinstance(v,(tuple,list)):return ' / '.join(map(f,v))
    return f'{v:.3f}'
def rows(*cols):
    lines.append('|'+'|'.join(map(str,cols))+'|')
def header(text):
    rows(*text.split('|'))
    rows(*['---']*(1+text.count('|')))
def heading(text):
    lines.extend(['','## '+text,''])
lines=['# v2.14 局部统计与模型索引','',
'位置为 mas，自行为 mas/yr。双轴按东、北顺序。HLC 为 Bramich 高层目录。分层按观测 r，左闭右开。零点为目录减参考，静止源参考为零。P68 取未扣零点的二维差模。']
a=get('replay')
c=get('switch')
t=get('terms')
heading('历史数据的 A−G 分解')
header('样本|对象|中位之差|配对中位|预测|北向配对 95% 区间|残差 P68|北向回归斜率、截距')
for label,r in a['transfer'].items():
    b=r['AG']
    rows(label,b['actual']['n'],f(b['separate']),f(b['actual']['median']),f(b['predicted']['median']),f([e[3] for e in b['north']['interval']]),f(b['residual']['p68']),f(b['north']['fit'][:2]))
heading('逐轴传播核验')
header('样本|差|东向 95%|北向 95%|残差中位|残差 NMAD|P68|P95|绝对残差中位比')
for label,r in a['transfer'].items():
    for pair in ['AG','HG']:
        b=r[pair]
        d=b['residual']
        rows(label,pair,*[f([v[3] for v in b[k]['interval']]) for k in ['east','north']],f(d['median']),f(d['nmad']),f(d['p68']),f(d['p95']),f(b['fraction']))
heading('历史位置改变量')
lines+=['每个物理组取一个有支持的位置，变换到局部东、北。raw 沿用归档图的定位常数，aligned 扣每个 G 连通分量的二维共同常数。最后两列是历史 Gaia 测试源的全样本平均贡献，包含未观测此带的零贡献。','']
header('波段|组数|A−G raw|A−G aligned|H−G raw|H−G aligned|A−G PM|H−G PM')
for k,r in a['groups'].items():
    rows(k,r['n'],*[f(r[q][1]) for q in ['Ar','Ad','Hr','Hd']],*[f(a['transfer']['test'][q]['bands'][k]['mean']) for q in ['AG','HG']])
heading('冻结终权的参考图干预，逐源预测的北向差中位数')
lines+=['各列是独立开关，不能将不同行或各列中位相加。局部 J 使用 J 直接响应与局部星系、恒星图，不能替代全域 J。','']
header('样本|参考架差|全部|C0|局部 J|关 APO 恒星 k|关 APO 恒星 L|关 APO 星系 k|关 NSC')
for label,g in c.items():
    for k,b in g.items():rows(label,k+'−G',*[f(b[x]['paired']['median'][1]) for x in ['full','C0','localJ','apoK','apoL','galK','noNSC']])
heading('实际颜色、函数、训练支持和开关')
lines+=['星系和点源估计分列。先列天顶系数（样条、折线有两项），再列点源 L 东、北和 M 东、北。1 为局部直接项启用，0 为未用。M 只有在本带亮度支持域内才生效。Mosaic3 用 90Prime r − Mosaic3 z 跨仪器试验。完整基函数、节点、误差协方差和各候选见[模型表](../results/summary/v214_terms.json)。','']
header('带|族|颜色、函数|源 / 夜|颜色域|亮度域|枢轴 c / m|系数|开关')
for k,a in t['terms'].items():
    for cls in ['point','galaxy']:
        m=a[cls]
        if m is None:
            rows(k,cls,'无启用模型','—','—','—','—','—','0')
            continue
        rows(k,cls,m['colour']+' '+m['form'],str(m['stars'])+' / '+str(m['nights']),f(m['domain']),f(m['m_domain']),f([m['pivot'],m['mp']]),f(m['coef']),''.join(str(int(q)) for q in m['use']))
heading('以实际使用掩码比较开发集天顶色斜率及类间常数')
lines+=['D 半幅和全幅是反事实。最后一列为星系相对 Gaia 锚的额外天顶位移系数是否进入试验，与点源 k 独立。横杠为支持不足。','']
header('带|开发测量|关 / 半 / 全 D / 实用|训练 γ ± 标准误|留出星系 γ|留夜 γ|进入实验')
for k,a in t['terms'].items():
    m=a['actual'] or (a['tests'][0]['all'] if a['tests'] else {})
    g=t['gamma'][k]
    rows(k,m.get('n',0),f([m[x][1] for x in ['off','half','D','deployed']]) if 'D' in m else '—',
        f(g.get('learn',{}).get('gamma'))+' ± '+f(g.get('learn',{}).get('se')),f(g.get('held',{}).get('gamma')),f(g.get('night',{}).get('gamma')),int(g['enabled']))
dest=Path('reports/v214_science_tables.md')
dest.write_text('\n'.join(lines)+'\n')
if not Path('results/summary/v214_science.json').exists():raise SystemExit(0)
s=get('science')
lock=get('lock')
heading('分母和选择')
header('来源|环节|对象|检测|来源块|早组|晚夜|各档有 r 对象（含非联合）')
for k,a in lock['flow'].items():
    for name in ['pool','fresh','strict','wide','newnight','newgroup']:
        g=a[name]
        rows(k,name,g['n'],g['visits'],g['blocks'],g['runs'],g['late'],' / '.join(map(str,g['bins'])))
heading('全成员联合比较')
lines+=['strict 需要所有观测在共同 G 连通分量。wide 需要所有观测在有锚的 H 联合图，U 表示这一解。两种分母不能横比。X/Y/Z 是撤销类常数的 G/A/H，T 为局部 J，四者均为固定参考终权干预。G/A/H/U 有 48 次公共实现。外表覆盖率假设两目录误差不相关。','']
header('样本|r 下界|源|模型|中位|NMAD|P68|尾率|覆盖|空间 RMS')
for k,a in s['results'].items():
    for lo in ['all','21','22','23']:
        q=a[lo]
        for m in 'JGAHUXYZT':
            if m not in q:continue
            b=q[m]
            rows(k,lo,b['n'],m,f(b['median']),f(b['nmad']),f(b['p68']),f(b['tail20']),f(b.get('coverage')),f(b['field']))
heading('逐带、逐族位置检验')
header('带|样本|有色测量 / 总数|夜|天顶 J / D / H|正交 J / D / H|位置 P68 J / D / H')
for k,a in s['positions'].items():
    for label,q in a.items():
        if 'slope' not in q:continue
        rows(k,label,str(q['n'])+' / '+str(q['available']),q['nights'],*[f([q['slope'][i][j] for i in [1,2,6]]) for j in [0,1]],f([q['p68'][i] for i in [1,2,6]]))
dest.write_text('\n'.join(lines)+'\n')

heading('分组不确定度')
lines+=['下表为按来源块重采样的配对 95% 区间，零点是各轴中位，ΔP68 是相对本行同样本 J 的变化比例。尾率为模长大于 20 mas/yr。区间是给定样本的描述，同一观测组可能跨块。完整 run、末夜和源级结果见 [science](../results/summary/v214_science.json)。','']
header('样本|r 下界|源 / 块|模型|东|北|ΔP68|Δ尾率')
for k,a in s['results'].items():
    for lo in ['21','22','23']:
        q=a[lo]
        if not q.get('ci_origin'):continue
        boot=q['ci_origin']
        for i,m in enumerate(q['order']):
            if m not in 'JGAHU':continue
            rows(k,lo,str(q['n'])+' / '+str(boot['groups']),m,*[f([v[i][j] for v in boot[key]]) for key,j in [('interval',0),('interval',1),('paired',2),('paired',3)]])
heading('D/L/M 和色支持')
lines+=['r 档内的实际测量次数。分母为全成员共同或联合支持的并集。色支持按 J 的 SDSS 色可用标记，不代表 J 在每一带均启用了 D。M 未覆盖等于测量数减 M 列。','']
header('仪器和族|r 下界|测量|源|夜|D|L|M|J 缺色有 D|J 有色无 D')
for k,a in s['coverage'].items():
    for b,vals in a.items():rows(k,b,*vals)
heading('新的参考组与覆盖')
h=get('support')
lines+=['组位移为新图扣除各 G 分量共同常数后的局部位置改变量。恒星份额为 H 终权精度迹的占比，有效数按该权重的 Kish 定义。','']
header('带|共同组|A−G 东 / 北|H−G 东 / 北|恒星份额 16 / 50 / 84|有效数中位')
for k,n,(u,v,w) in h['contrast']['kind']:rows(k,n,f(v[:2]),f(v[2:4]),f([u[4],v[4],w[4]]),f(v[5]))
heading('实际联合多历元与外部目录的同源 QSO')
header('范围|星等下界|同源数|方法|东 / 北|NMAD|P68|尾率')
for k in ['QSO_strict','QSO_wide']:
    for lo in ['21','22','23']:
        z=s['results'][k].get('strict'+lo,{})
        for m in ['J','A','G','H','U','xiao','nsc']:
            if m not in z:continue
            a=z[m]
            rows(k,lo,a['n'],m,f(a['median']),f(a['nmad']),f(a['p68']),f(a['tail20']))
heading('仪器、非联合和新增色信息')
lines+=['nsc、outsideNSC 及 noSD 是不同的可交叠条件。此表不限主区。newD 指缺 J 色且至少一次有直接 D，cross 指带有 90Prime r 与 Mosaic3 z 代理，未启用校准。','']
header('样本|条件|对象|时基中位 yr|方法|两轴中位|P68|尾率|覆盖')
for k,a in s['results'].items():
    for name in ['noSD','newD','noProxy','lostD','cross','nsc','outsideNSC','short','long','newcore','DECam','90Prime','Mosaic3']:
        z=a[name]
        for m in 'JGHU':
            if m not in z:continue
            b=z[m]
            rows(k,name,z['n'],f(z['span'][1]),m,f(b['median']),f(b['p68']),f(b['tail20']),f(b.get('coverage')))
dest.write_text('\n'.join(lines)+'\n')

heading('主区联合与完整组支持')
lines+=['以下使用外部配对且未进入历史训练的主区联合解。每格依次为 21–22、22–23、23–23.5 等。失去单组或多组均指 U 不含该观测组，另有跨连通分量等退出。组数按实际观测标识，未假设统计独立。','']
header('样本|可测|严格|并集|并集缺一|并集缺多|严格早组 / 晚夜|并集早组 / 晚夜')
for k in ['HLC','GPS1+','QSO','test']:
    a=h['flow'][k]
    rows(k,*[' / '.join(map(str,a[x]['bins'])) for x in ['base','strict','wide','missing1','missing2plus']],
          *[str(a[x]['runs'])+' / '+str(a[x]['late']) for x in ['strict','wide']])
heading('参考与目标响应分解')
lines+=['所有值是严格共同组、完整成员。all 表示全主区，底数是固定的目标集合。参考变化与目标变化按 J→T→R→G 读取。N→D→L→G 在同一 G 下依次加入点源天顶、二维色项、星等项。M 的实际使用受亮度域限制。最后两列在来源块内同时拟合 g−r 与 r，要求有色和足够动态范围。不同源所用通带可能不同，只供方向诊断。','']
header('样本|r 下界|模型|N|残差中位|P68|尾率|色斜率|星等斜率')
for k,a in s['results'].items():
    if not k.endswith('strict'):continue
    for lo in ['all','21','22','23']:
        q=a[lo]
        for m in 'JT RNDLG'.replace(' ',''):
            if m not in q:continue
            b=q[m]
            u=b.get('conditional') or {}
            rows(k,lo,m,b['n'],f(b['median']),f(b['p68']),f(b['tail20']),*[f(d) for d in u.get('slopes',[None,None])])
heading('类间常数对新增样本的影响')
lines+=['保留 15 颗以上的共同对象才评价，区间按来源块重采样。Y−X、Z−X 撤销 γ 的参考和直接响应，固定终权。A−G 和 H−G 为完整拟合。','']
header('样本|比较|源|东 / 北|东 95%|北 95%|P68')
for k,a in s['results'].items():
    if 'AG' not in a:continue
    for i,m in enumerate(['AG','HG','YX','ZX']):
        b=a[m]
        rows(k,m,b['n'],f(b['median']),*[f([row[i][j] for row in a['frame_ci']]) if a.get('frame_ci') else '—' for j in [0,1]],f(b['p68']))
heading('按波段的 D、L、M 与留出检验')
lines+=['位置 P68 依次为 J / D / D+L / G / H，单位 mas。天顶斜率单位 mas/mag。按每一波段实际有色且有几何的共同对象报告。夜/区为预设折，另列相对历史训练及锚真正新夜。星系和 QSO 均扣同源同带常数。','']
header('带|族|源|D / DL / G 天顶|位置 P68|留夜测量|留夜 J / H|留区测量|留区 J / H|新夜测量|新夜 J / H')
for k,a in s['positions'].items():
    for label,q in a.items():
        if 'slope' not in q:continue
        vals=[]
        for name in ['night','sky','newnight']:
            b=q[name]
            vals.extend([b['n'],f([b['slope'][i][0] for i in (1,6)]) if 'slope' in b else '—'])
        rows(k,label,q['sources'],f([q['slope'][i][0] for i in (2,3,4)]),f([q['p68'][i] for i in (1,2,3,4,6)]),*vals)
heading('本带星等项的实际支持率')
header('带及类别|r 下界|实际测量|M 使用率 %|域外或关闭 %')
for k,a in s['coverage'].items():
    for b,v in a.items():
        if b=='15':continue
        rows(k,b,v[0],f(100*v[5]/v[0]),f(100*(1-v[5]/v[0])))
dest.write_text('\n'.join(lines)+'\n')

heading('按早期、末夜及来源块的配对非劣区间')
lines+=['按指定单元整组有放回抽样。同一行内方法与 J 始终同分母。列按相对 J 的绝对中位偏差增量、P68 相对变化、尾率差、与 0.6827 的距离增量。均为 95% 区间，后三类为比例。early 只取最早组的扫描前缀，不代表所有早期位置独立。','']
header('样本|r|单位|组数|模型|东偏|北偏|P68|尾|东覆盖|北覆盖')
for k,a in s['results'].items():
    for lo in ('21','22','23'):
        z=a[lo]
        for key in ('origin','early','late','sid'):
            t=z.get('ci_'+key)
            if not t:continue
            for i,m in enumerate(z['order']):
                if m not in 'GAHU':continue
                rows(k,lo,key,t['groups'],m,*[f([r[i][j] for r in t['paired']]) for j in range(6)])
heading('本带与主表亮度的条件斜率')
lines+=['Gaia 测试星，位置 mas/mag。按组消除常数，同时控制色和两轴天顶预测量。没有显著色域或星等动态范围时留空。星系、QSO 同带截距吸收静态项，不以其重复位置估计绝对静态项。','']
header('波段|亮度|测量数|条件数|J 东北|D 东北|DL 东北|G 东北|H 东北')
for k,a in s['positions'].items():
    for key in ('r_fit','band_fit'):
        b=a.get('test',{}).get(key)
        if b:rows(k,key,b['n'],f(b['condition']),*[f(b['slopes'][1][i*2:i*2+2]) for i in (1,2,3,4,6)])
heading('补充样本可用性')
header('范围|对象|未知 r|有 D|有 L|有 M|跨机色可得|所需色不可得|无 J 色且有 D')
for k,x in s['access'].items():
    if k.endswith('_all') or k in ('QSO_wide_nsc','test_wide_nsc'):
        rows(k,*[x[j] for j in ('n','unknown','direct','L','M','cross','no_colour','noJ_withD')])
heading('弱组敏感性')
header('样本|r|全样本|不接触慢组|U 北|去弱组 U 北|U P68|去弱组 U P68')
for k,z in s['results'].items():
    for tag,b in z.get('without_drift',{}).items():
        a=z[tag]
        if 'U' in b:
            rows(k,tag,a['n'],b['n'],*[f(t['U']['median'][1]) for t in (a,b)],*[f(t['U']['p68']) for t in (a,b)])
dest.write_text('\n'.join(lines)+'\n')
