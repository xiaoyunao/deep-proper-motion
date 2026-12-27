"""Compact numerical appendix. Only public signed summaries."""
from pathlib import Path
import numpy as np
from deep_pm.io import digest,read_summary,save_json

BASE=Path(__file__).resolve().parents[1]
D=BASE/'results/summary'
F=BASE/'reports/v224_physics_tables.md'
read=lambda k: read_summary(D/(k+'.json'))
q=read('v212_pairs')['confirmation']['frozen']['by_mag']['22']
assert q['base']['n']==q['trial']['n']==27369 and q['trends']['n']==27227
np.testing.assert_allclose([q['base']['median'][1],q['trial']['median'][1]],[-.348,.340],atol=.0005)
np.testing.assert_allclose(np.array([q['trends']['colour'],q['trends']['magnitude']])[:,:,1],
                           [[.911,.029],[.346,.439]],atol=.0005)
h=read('v220_results_eval')
g=h['pm']['QSO/22']
assert g['n']==927 and g['visits']==17776
history={k:g['estimate'][h['order'].index(k)][:2] for k in ['C0','gal','k','L','J']}
np.testing.assert_allclose(np.array(list(history.values()))[:,1],[-.336,.421,.780,.780,.544],atol=.0005)
names=['v212_pairs','v220_results_eval','v224_physics_development','v224_physics_support','v212_lock','v212_reference','v220_lock','v224_roles','v224_plan']
a=read(names[2])
p=read(names[3])
def verify(r):
    assert r['source']['physics_v224.py']==digest(BASE/'src/deep_pm/physics_v224.py')
    assert r['source']['reference.json']==digest(D/'v212_reference.json')
    assert r['source']['lock.json']==digest(D/'v212_lock.json')
    assert r['source']['private_roles.parquet']==read('v224_roles')['hashes'][1]
    assert read('v220_lock')['release']==read('v224_plan')['J']
verify(a)
z=a['residuals']
v=a['relative']
for label in ['external','auxiliary']:
    if (D/('v224_physics_'+label+'.json')).exists():
        names.append('v224_physics_'+label)
u=read('v224_physics_auxiliary') if 'v224_physics_auxiliary' in names else {}
t=read('v224_physics_external') if 'v224_physics_external' in names else {}
z.update({k:l for k,l in u.get('proxy_bands',{}).items() if k.endswith(' held')})
v.update(u.get('relative',{}))
if t:
    verify(t)
    assert t['source']['private_gaia_predictions.parquet']==read('v224_predict')['products']['gaia']['sha']
    names.append('v224_predict')
if u:
    assert u['code']==digest(BASE/'src/deep_pm/physheld_v224.py')
    assert all(u['sources'][k2]==p['source'][k1] for k1,k2 in [('visits','physical_visits'),('sources','physical_sources')])
src=dict(panel_sha=read('v220_lock')['source'],historical={'v2.12':q,'v2.20':history},inputs={k:digest(D/(k+'.json')) for k in names},
         code=digest(Path(__file__)))
save_json(D/'v224_physics_checks.json',src)

def dec(x):return '—' if x is None else f'{x:+.2f}'
def num(x):return ' / '.join(map(str,x))
def en(x):return num(map(dec,x[:2]))
def terms(x,idx):
    if not x.get('coefficient'):return '—'
    b=dec(x['coefficient'][idx])
    if x.get('lo') is None:return b
    return b+f" [{dec(x['lo'][idx])}, {dec(x['hi'][idx])}]"


out=['# v2.24 物理响应及运动保护的核验表','',
     '[方法、主要结果和图注](v224_physics.md) · [历史复核及输入签名](../results/summary/v224_physics_checks.json)','',
     '## 单次天测位置的方向响应','',
     '位置的条件斜率是 mas/mag。分别列出测量、源、物理组和夜数。括号区间为删一夜或删一早扫的 95% t 近似，少于 5 个可辨识删除单元不给区间。未保留全部拟合自由度的删组不进条件区间。秩不足或少于 30 次位置仅给支持。少量独立源、极端条件数或异常尾部只描述。QSO 为光谱样本，test 为独立亮星，held 为可另配 r 的留出星系。','',
     '|带与对象|次数 / 源 / 组 / 夜|秩 / 非零列|条件数|天顶|正交|删组成功 / 总计|留组 WRMS 无天顶 → 有天顶 (mas)|',
     '|---|---:|---:|---:|---:|---:|---:|---:|']
def put(*values):out.append('|'+'|'.join(str(x) for x in values)+'|')
for k,y in sorted(z.items()):
    loo=y.get('loo')
    put(k,num(y['n']),num([y['rank'],y['active']]) if 'rank' in y else '—',f"{y['condition']:.1f}" if y.get('condition') else '—',terms(y,-2),terms(y,-1),num(loo[:2]) if loo else '—',
        ' → '.join(f'{x:.3f}' for x in loo[2:]) if loo and loo[2] else '—')
if 'proxy_bands' in u:
    out.extend(['','## 三类共享物理观测组','',
        '仅在三类同时有通过观测支持的数据的组内比较。留出星系通过 0.5″ 双向唯一开发近邻补项目 r 作协变量。三类在此表都去掉星等误差列。位置项单位 mas/mag。首对覆盖数字为全部相关测量，次对覆盖数字为交集测量。','',
        '|带与对象|全支撑次数 / 源|共同次数 / 源 / 组 / 夜|交集前天顶|交集后天顶|交集后正交|',
        '|---|---:|---:|---:|---:|---:|'])
    for k,y in sorted(u['proxy_bands'].items()):
        f=y.get('matched')
        if f and f['n'][0]>0:put(k,num(y['n'][:2]),num(f['n']),terms(y,-2),terms(f,-2),terms(f,-1))
out.extend(['','## 静态颜色与星等','',
    '同一联合拟合内，E、N 为天球东、北，单位 mas/mag。该量与颜色、天顶、形态及测量条件相关，不能读作独立物理因果项。','',
    '|带与对象|颜色 E|颜色 N|星等 E|星等 N|','|---|---:|---:|---:|---:|'])
for k,y in sorted(z.items()):
    if y.get('coefficient'):put(k,*(terms(y,i) for i in range(4)))
out.extend(['','## 天顶项负控与传播','',
    '前五个数值为相同定义的位置斜率。±20 要求两轴 PM 残差绝对值均不超过 20 mas/yr。方向按天顶单位方向的东分量符号。后两对量为使用真实天顶方向投影所得 PM 响应中位数（mas/yr/mag），以及含实测色差的 PM 分量绝对值 P90（mas/yr）。','',
    '|带与对象|向西|向东|打乱|运动后残差|±20|E/N 每等|E/N 绝对 P90|','|---|---:|---:|---:|---:|---:|---:|---:|'])
for k,y in sorted(z.items()):
    if 'projected_masyr' in y:
        nums=[y['west'].get('coefficient'),y['east'].get('coefficient'),y['shuffle'],y['postfit'],y['fullPM20'].get('coefficient')]
        put(k,*(dec(l[-2]) if l else '—' for l in nums),en(y['zenith_masyr_mag']),en(y['projected_masyr'][0][2:]))
out.extend(['','## 天顶项的条件投影区间','',
    '固定真实测量、最终权、颜色与 H 矩阵，将天顶项位置斜率的删组区间投影至自行中位数，单位 mas/yr。仅反映该系数的不确定度，不是总体零点的区间。每列给出中位数和上下界。','',
    '|带与对象|东|北|','|---|---:|---:|'])
for k,y in sorted(z.items()):
    if y.get('lo') and y.get('projected_masyr') and y['coefficient'][-2]!=0:
        median=np.array(y['projected_masyr'][0][:2])
        intervals=np.sort(np.outer(median,np.array([y['lo'][-2],y['hi'][-2]])/y['coefficient'][-2]),axis=1)
        put(k,*(f'{x:+.3f} [{l:+.3f}, {h:+.3f}]' for x,(l,h) in zip(median,intervals)))
out.extend(['','## 位置投影到自行','',
    '组零点为按有效权重合成的条件截距（mas），含出现频数与源分布。分项对每一源应用原始雅可比和该带全部合格测量后汇总（mas/yr），其余未知量留在原位置，不解释为校准后的性能上限。','',
    '|带与对象|位置原始中位 E/N|组零点 E/N|天顶投影中位 E/N|静态颜色中位 E/N|绝对 P90|星等中位 E/N|绝对 P90|',
    '|---|---:|---:|---:|---:|---:|---:|---:|'])
for k,y in sorted(z.items()):
    if 'projected_masyr' in y:
        d,c,m=y['projected_masyr']
        put(k,en(y['median_mas']),en(y['before_differential_intercept_mas']),en(d),en(c),en(c[2:]),en(m),en(m[2:]))
out.extend(['','## 同源位置的晚端减早端','',
    '同星各端等曝光均值之差，联合拟合截距、静态颜色、项目 r、两端各自 E/N 天顶乘颜色分量。删一来源块，整秩为 7。截距在 r=21、颜色 0.7。单位依次为 mas、mas/mag。条件数为七列原始尺度的奇异值比。天顶方向分布窄时，大幅颜色系数可与几何项抵消，不能单独校正。','',
    '|带与对象|共同人数 / 删组|秩 / 条件数|截距 E/N|颜色 E/N|颜色 95% 下限|上限|星等 E/N|星等 95% 下限|上限|',
    '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|'])
for k,y in sorted(v.items()):
    if y['rank']<7:put(k,num([y['n'],y['groups']]),y['rank'],*['—']*7)
    else:put(k,num([y['n'],y['groups']]),num([y['rank'],round(y['condition'])]),*(en(s) for s in y['coefficient'][:2]),
             *(en(y[x][1]) if y[x] else '—' for x in ['lo','hi']),en(y['coefficient'][2]),
             *(en(y[x][2]) if y[x] else '—' for x in ['lo','hi']))
out.extend(['','## 签发响应覆盖','',
    '21、22 指项目观测 r 档左端。test0 为 r<21 的开发亮星。k/L/M 是相应位置支持次数，杠杆为该层全部源等权平均的作用矩阵范数占比（%），未覆盖者计零。','',
    '|样本|带|源 / 测量 / 夜 / 组|k / L / M|k / L / M 杠杆|总杠杆|','|---|---|---:|---:|---:|---:|'])
for k,y in a['summary'].items():
    if k not in ['QSO21','QSO22','test0']:continue
    for name,x in sorted(y['bands'].items()):
        put(k,name,num(x[:4]),num(x[4:7]),num(f'{100*l:.3f}' for l in x[7:10]),f'{x[10]*100:.3f}')
out.extend(['','## 星等和分支条件下的早晚端投影','',
    '点源、是否有 k、多早扫、相机、同夜多带、源级 r 误差 >0.1，各自单独分层。各分量中位数，mas/yr。QSO 删一来源块 95% 区间按轴列出。少于 10 源的子组没有公开坐标统计。','',
    '|r 档|条件|源 / 来源块|J E/N|J 95% 下限 E/N|上限 E/N|早 E/N|晚 E/N|','|---|---|---:|---:|---:|---:|---:|---:|'])
for i in p['strata']:
    if i['role']=='QSO' and i['rbin'] in ('21','22'):
        put(i['rbin'],str(i['field'])+' '+str(i['flag']),num([i['n'],i['origins']]),en(i['median']),
            *(en(i[key]) if i[key] else '—' for key in ['lo','hi']),en(i['median'][2:]),en(i['median'][4:]))
if t:
    out.extend(['','## 封存亮星的真实历元注入','',
      '每一行均保持原检测成员、校准、预测及静止控制。已知位移注入天球东、北后映射至原切平面，重新执行稳健权重迭代。PM 最大偏差为 mas/yr。','',
      '|运动模式|源数|实注 RMS E/N|J 最大差 E/N|J 减外参最大差 E/N|最大终权差|','|---|---:|---:|---:|---:|---:|'])
    for k in ['constant','gradient']:
        z=t[k]
        put(k,z['n'],en(z['applied_rms']),*(num(f'{x:.3g}' for x in z['maximum'][i:i+2]) for i in (0,2)),f"{z['maximum'][4]:.3g}")
F.write_text('\n'.join(out)+'\n')
