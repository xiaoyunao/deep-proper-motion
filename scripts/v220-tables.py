"""Rebuild scientific tables and plots from aggregate data, no private paths."""
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import sys

root=Path('results/summary')
dest=Path('figures/v220')
dest.mkdir(parents=True,exist_ok=True)
def get(n):
    return json.loads((root/('v220_'+n+'.json')).read_text())
u=get('results_eval')
C=u['order'];idx=C.index
series='raw C0 gal k L J T noK noL gaia blind repeat joint 00 S N SN mix local star prior starK starM all'.split()
labels=dict(zip(series,['发布','C0 平移','参考网联合变化','加点源 k','再加 L（撤 M）','J','T','J 撤点 k','J 撤 L','Gaia k','同星自由 k','普通重复 k','联合 k','00','S','N','SN','联合 k + SN','同图星系','相对星网','Gaia 相对约束','星网 + k','星网 + SN','星网 + k + SN']))
px=u['positions']
pm=u['pm']
f=lambda a:np.asarray(a,dtype=float)
def val(z,v):return f(z['estimate'])[idx(v)]
def ci(z,v,i,r):
    if 'ci' not in z:return '组少'
    l,h=f(z['ci'])[:,i,idx(v),r]
    if not np.isfinite([l,h]).all():return '—'
    return f'[{l:.3f}, {h:.3f}]'
def combo(a):
    return ' / '.join(f'{x:.3f}' if np.isfinite(x) else '—' for x in a)
notes=['# 同源检验数值表','','先读[结论](experiment_A_v2.20_matched_calibration.md)与[口径](../docs/method_v220.md)。位置 mas，斜率 mas/mag，自行 mas/yr，比例 %。差取本行减对照。区间是冻结训练、按来源块、代表早扫描和末夜删除一组的 95% 包络。少于五组只描述。退化区间不判显著。','']
def table(head):
    notes.extend(['','| '+head+' |','|'+'---|'*(1+head.count('|'))])
def row(*xs):notes.append('| '+' | '.join(map(str,xs))+' |')
notes.append('## 整轨固定样本与适用域')
table('样本 | 源数 | 测量 | 来源块 | 扫描与夜 | 点 k | L | J 的 M | 星系 k | 新 M 早 | 新 M 晚 | 同图 | 三项共同源')
for k,z in u['flow'].items():
    row(k,z['n'],z['visits'],z['groups'][0],f"{z['runs']} / {z['nights']}",*[' / '.join(map(str,z[j])) for j in ['K','L','JM','Kgal','Msd','Mns','R']],z['strict'][0])
notes+=['','应用量按源 / 测量，统计有对应输入的非零模型规则，校正数值可恰为零。三项共同源要求 k、早晚 M 和参考网均有支持。域外仍保留在主表。','']
for label in ['test/all','QSO/21','QSO/22','held/all','GPS1+/21','GPS1+/22','HLC/21','HLC/22','test/strict','ordinary/all']:
    if label not in pm:continue
    z=pm[label]
    notes+=['',f"## {label}　{z['n']} 源，{z['visits']} 测量，{z['groups']} 组，有效组 {combo(z['eff'])}",'']
    if label.startswith('ordinary'):
        table('参数 | 可留夜、留扫描源 | 留夜 P68 | 留扫描 P68 | 留夜差对 J 区间')
        for a in series:row(labels[a],z['held'],*combo(val(z,a)[-2:]).split(' / '),ci(z,a,1,-2))
        continue
    table('参数 | 零点 E/N | 径向 P68 / 去中心 | 轴 NMAD | 尾 | 覆盖 E/N/二维 | ΔP68 对 J 及区间 | 对前步区间 | 对发布区间 | 留夜 / 留扫描 | 重加权偏离中位')
    for a in series:
        b=val(z,a)
        row(labels[a],combo(b[:2]),combo(b[2:4]),combo(b[4:6]),f'{b[6]:.2f}',combo(b[7:10]),f"{b[2]-val(z,'J')[2]:+.3f} "+ci(z,a,1,2),ci(z,a,3,2),ci(z,a,2,2),combo(b[-2:]),f'{b[10]:.4f}')
    notes+=['',f"可留夜 / 留扫描源为 {z['held']}。前步仅用于发布至 T、联合 k 至 mix 至 all 的累计路径，其余以 J 为对照。"]
for k,z in px.items():
    if not z['n']:continue
    notes+=['',f"## {k}　{z['stars']} 颗留出星，{z['n']} 次位置，{z['physical_groups']} 个校准组"]
    table('方案 | 天顶 / 正交色斜率 | 绝对天顶斜率变化区间 | 位置 P68 | 位置变化区间 | 星等斜率 E/N | 东/北偏移')
    for a in series:
        b=val(z,a)
        row(labels[a],combo(b[:2]),ci(z,a,4,0),f'{b[2]:.3f}',ci(z,a,1,2),combo(b[3:5]),combo(b[5:]))
    notes.append('')
    table('星等开关 | P68 差 | 东 / 北斜率差')
    for term,x in zip(['S−00','N−00','SN−N','SN−S','交互'],z['factorial']):row(term,f'{x[2]:.3f}',combo(x[3:5]))
for name,z in u['groups'].items():
    notes+=['',f'## {name}，0.21° 孔径']
    table('方案 | QSO 场均 / 分半 / 条带 | 星系场均 / 分半 / 条带 | QQ 两轴积 | Q×星系两轴积')
    for a in series:
        i=idx(a)
        row(labels[a],*[combo([z[t][k].get('rms',[np.nan]*24)[i] for k in ['circle','split','strip']]) for t in ['Q','held']],*[combo(z[k]['dot_axes'][i]) if 'dot_axes' in z[k] else '—' for k in ['QQ','QG']])
    notes+=['','场数（场均、分半、条带）为 '+str([[z[t][k]['fields'] for k in ['circle','split','strip']] for t in ['Q','held']])+'，依次为 QSO、留出星系。相关量单位 (mas/yr)²。']
ng=u['cluster']['matched1']
notes+=['','## NGC 5466 八层配平']
table('方案 | 亮 E/N | 亮离外参 | 暗 E/N | 暗离外参 | 暗减亮 | 暗减亮 95% 下 / 上')
for a in series:
    i=idx(a)
    row(labels[a],combo(ng['bright']['mean'][i]),round(ng['bright']['norm'][i],3),combo(ng['faint']['mean'][i]),round(ng['faint']['norm'][i],3),combo(ng['diff']['mean'][i]),' 至 '.join(combo(x) for x in f(ng['diff']['ci'])[:,i]))
Path('reports/v220_science_tables.md').write_text('\n'.join(notes)+'\n')

mpl.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','STIXGeneral','DejaVu Serif'],'xtick.labelsize':9,'ytick.labelsize':9,'font.size':10,'mathtext.fontset':'stix','axes.linewidth':.8,
 'xtick.top':True,'ytick.right':True,'xtick.direction':'in','ytick.direction':'in',
 'xtick.minor.visible':True,'ytick.minor.visible':True,'pdf.fonttype':42,'legend.frameon':False})
navy='#194f96';orange='#bb3a18';green='#007969';grey='#5e6471';purple='#803794'
def save(fig,name):
    for ext in ['pdf','png']:
        fig.savefig(dest/(name+'.'+ext),dpi=340,bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
def points(ax,x,y,interval,color,marker,caption=None):
    a=np.array(y)
    bounds=np.asarray(interval).T
    ax.errorbar(x,y,yerr=np.maximum(np.array([a-bounds[0],bounds[1]-a]),0),ls='none',capsize=2,
               ms=5,mfc='white',mew=1,elinewidth=1,marker=marker,c=color,label=caption)
def zero(a):
    a.axhline(0,c='0.45',lw=.8,ls=(0,(4,3)),zorder=-1)
fig,aa=plt.subplots(2,1,figsize=(8.5,5.5),sharex=True,layout='constrained',height_ratios=[1,1.35])
names=['raw','C0','gal','k','L','J','T','joint','SN','local','star','prior','mix','all']
for ax,sets in zip(aa,[[('test/all',navy,'o','Gaia')],[('QSO/21',orange,'s','QSO, 21–22'),('QSO/22',purple,'^','QSO, 22–23')]]):
    zero(ax)
    for l,(k,color,mark,cap) in enumerate(sets):
        z=pm[k]
        dd=[idx(n) for n in names]
        points(ax,np.arange(len(names))+(l-.5*(len(sets)-1))*.20,100*(1-f(z['estimate'])[dd,2]/val(z,'J')[2]),f(z['gain'])[:,dd].T,color,mark,cap+f"   N={z['n']}")
    ax.axvline(6.5,c='.6',lw=.7,ls=':')
    ax.set_ylabel(r'$P_{68}$ gain over J (%)')
    ax.margins(y=.32)
    ax.legend(loc='upper left',ncol=2,fontsize=9)
    ax.tick_params(axis='x',which='minor',bottom=False,top=False)
aa[1].set_xticks(range(len(names)),['Raw','C0','Gal.','+ k','+ L','J','T','K','SN','Local','Stars','Prior','K+SN','Full'],rotation=30)
save(fig,'01_motion')
fig,aa=plt.subplots(2,3,figsize=(9,5.4),layout='constrained',sharex=True)
for h,b in enumerate('grz'):
    z=px['DECam/'+b]
    for j,ax in enumerate(aa[:,h]):
        zero(ax)
        for l,(k,color,m,cap) in enumerate([('J',navy,'o','J'),('gaia',orange,'s','Gaia'),('repeat',purple,'^','Ground'),('joint',green,'D','Joint')]):
            rows=z['curves']['color']
            ax.plot([q['x'] for q in rows],[q['median'][idx(k)][j] for q in rows],m+'-',c=color,mfc='white',ms=4,lw=.9,label=cap)
        if j==0:ax.set_title('DECam $'+b+'$'+f"   ({z['stars']} stars)")
        if h==0:ax.set_ylabel([r'$\Delta_\parallel$ (mas)',r'$\Delta_\perp$ (mas)'][j])
        if j==1:ax.set_xlabel(r'Observed $g-i$ (mag)')
        ax.margins(y=.2)
    if h==0:aa[0,0].legend(fontsize=8,ncol=2,loc='best')
save(fig,'02_zenith')

fig,aa=plt.subplots(2,2,figsize=(8.1,5.9),layout='constrained')
for j,ax in enumerate(aa[0]):
    zero(ax)
    for m,(l,col,marker) in enumerate(zip(['J','00','S','N','SN'],[grey,navy,orange,green,purple],'os^Dv')):
        zs=[px[x+'_common'] for x in ['APO/r','DECam/g','DECam/r','DECam/z']]
        points(ax,np.arange(4)+.14*(m-2),[val(z,l)[3+j] for z in zs],[f(z['ci'])[:,0,idx(l),3+j] for z in zs],col,marker,l)
    ax.set_xticks(range(4),['APO r','DECam g','DECam r','DECam z'])
    ax.tick_params(axis='x',which='minor',bottom=False,top=False)
    ax.set_ylabel(('East','North')[j]+' slope (mas/mag)')
    ax.margins(y=.25)
aa[0,1].legend(ncol=5,fontsize=8,handletextpad=.2,columnspacing=.4,loc='upper center')
states=['J','00','S','N','SN']
z=pm['test/strict']
ax=aa[1,0];zero(ax)
points(ax,np.arange(len(states)),[val(z,l)[2]-val(z,'J')[2] for l in states],[f(z['ci'])[:,1,idx(l),2] for l in states],navy,'o')
ax.set_ylabel(r'$\Delta P_{68}$ (mas yr$^{-1}$)')
ax.set_title("Gaia, common support "+f"($N={z['n']}$)",fontsize=10)
extra=get('extra_eval')
ax=aa[1,1];zero(ax)
for j,col in enumerate([navy,orange]):
    a=f(extra['matched']['test']['matched']['difference'])
    ax.plot(range(len(states)),a[[idx(l) for l in states],j],'os'[j]+'-',c=col,mfc='white',label=['East','North'][j],lw=1)
ax.set_ylabel(r'Faint $-$ bright (mas yr$^{-1}$)')
ax.set_title('Gaia, matched at $r=19$',fontsize=10);ax.legend(fontsize=8)
for ax in aa[1]:
    ax.set_xticks(range(5),states);ax.tick_params(axis='x',which='minor',bottom=False,top=False)
save(fig,'03_magnitude')

check=get('checks')
fig,aa=plt.subplots(2,2,figsize=(9.4,7.4),layout='constrained')
models=['J','local','star','prior','T']
palette=[grey,navy,orange,green,purple]
text=['J','Local gal.','Stars','Gaia','T']
ax=aa[0,0];zero(ax)
for i,(c,m,col) in enumerate(zip(models[1:],'os^D',palette[1:])):
    zs=[px[b] for b in ['APO/r','DECam/g','DECam/r','DECam/z']]
    points(ax,np.arange(4)+.16*(i-1.5),[val(z,c)[2]-val(z,'J')[2] for z in zs],
           [f(z['ci'])[:,1,idx(c),2] for z in zs],col,m,text[i+1])
ax.set_xticks(range(4),['APO r','DECam g','DECam r','DECam z'])
ax.set_ylabel(r'$\Delta P_{68}$ vs. J (mas)');ax.margins(y=.29)
ax.set_title('Gaia position residuals',fontsize=11)
ax.legend(fontsize=8,ncol=2,loc='lower right')
ax=aa[0,1];zero(ax)
for i,(mag,kind,col,mark) in enumerate([(21,'mean',navy,'o'),(21,'within',green,'s'),(22,'mean',orange,'D'),(22,'within',purple,'^')]):
    z=check['apertures']['QSO'+str(mag)][kind]
    ids=[idx(l) for l in models[1:]]
    points(ax,np.arange(4)+.17*(i-1.5),f(z['rms'])[ids]-z['rms'][0],f(z['env'])[:,1,ids].T,col,mark,str(mag)+'–'+str(mag+1)+' '+kind)
ax.set_xticks(range(4),text[1:]);ax.legend(fontsize=8,ncol=2,loc='lower right',columnspacing=.6,handletextpad=.35)
ax.set_ylabel(r'$\Delta$ field RMS vs. J (mas yr$^{-1}$)')
ax.set_title(r'QSO, $0.21^\circ$ aperture (7 / 15 fields)',fontsize=11)
ax.set_ylim(bottom=-4.6)
ax=aa[1,0];zero(ax);ax.axvline(0,c='.45',lw=.8,ls='--')
for name,t,col in zip(models,text,palette):
    d=f([ng[k]['res'][idx(name)] for k in ['bright','faint']])
    ax.plot(*d.T,c=col,lw=1.1,label=t)
    ax.scatter(*d[0],s=35,facecolor='white',edgecolor=col,zorder=5)
    ax.scatter(*d[1],s=35,color=col,marker='^',zorder=5)
ax.legend(fontsize=8,ncol=2,loc='upper left',columnspacing=.6)
ax.set_xlim(-3.1,.25);ax.set_ylim(-1.85,1.2)
ax.set_xlabel(r'East $-$ reference (mas yr$^{-1}$)');ax.set_ylabel(r'North $-$ reference (mas yr$^{-1}$)')
ax.set_title('NGC 5466   '+r'$\circ$ bright (819)   $\triangle$ faint (701)',fontsize=11)
ax=aa[1,1]
ax.axhspan(.98,1.02,color='0.92');ax.axhline(1,c='0.4',ls='--',lw=.85)
z=list(extra['injection'][k] for k in ['False0','False1','True0','True1'])
for i,(k,col,m,label) in enumerate([('recovered',navy,'o','Free motions'),('mismatch',orange,'s','Fixed Gaia, ground shift')]):
    points(ax,np.arange(4)+.14*(i-.5),[v[k]['value'] for v in z],[v[k]['ci'] for v in z],col,m,label)
ax.set_xticks(range(4),['Bulk E','Bulk N','Grad. E','Grad. N'])
ax.set_ylabel('Recovered / injected slope');ax.set_title('Injection before calibration (33 fields)',fontsize=11)
ax.set_ylim(.801,1.04);ax.legend(loc='lower left',fontsize=9)
for ax in (aa[0,0],aa[0,1],aa[1,1]):ax.tick_params(axis='x',which='minor',bottom=False,top=False)
save(fig,'04_network')

pair0=get('pair')
notes.extend(['','## 同场补充对照','','色斜率和星等斜率为固定组内的条件量。下表以点估计交代每一步。盖住统计不足的空档会改变分母，因此星系不按 QSO 的 r 档分组。'])
table('方案 | Gaia 位置 APO/g/r/z | Gaia PM | QSO 21 / 22 | QSO 21 两轴 | g/r/z 天顶色斜率 | APO 两轴星等斜率 | QSO 场均 21/22 | 留出星系 P68')
for l in series:
    seq=[val(px[b],l) for b in ['APO/r','DECam/g','DECam/r','DECam/z']]
    row(labels[l],combo([x[2] for x in seq]),round(val(pm['test/all'],l)[2],3),combo([val(pm['QSO/'+m],l)[2] for m in ['21','22']]),
       combo(val(pm['QSO/21'],l)[:2]),combo([x[0] for x in seq[1:]]),combo(seq[0][3:5]),
       combo([check['apertures']['QSO'+m]['mean']['rms'][idx(l)] for m in ['21','22']]),round(val(pm['held/all'],l)[2],3))
for m in ['21','22']:
    z=pair0['pairs'][m]
    ap=pair0['apertures'][m]
    notes+=['',f"### QSO {m} 档 × 同域不分星等的留出星系",'',f"QSO 对 {z['QQ']['pairs']}、跨类对 {z['QG']['pairs']}。场内平均后各场等权。星系每场取 {10 if m=='21' else 5} 个。"]
    table('方案 | QQ E/N | Q×星系 E/N | 星系场均 / 场内差 | QSO 场均 / 场内差')
    for l in series:
        i=idx(l)
        row(labels[l],*[combo(z[q]['axes'][i]) for q in ['QQ','QG']],
            *[combo([x[q]['rms'][i] for q in ('mean','within')]) for x in [ap,check['apertures']['QSO'+m]]])
notes.extend(['','## 训练响应',''])
table('训练 | 组块 | k 或 M | 删块标准误')
for name,d in get('train').items():
    row(name,d['blocks'],combo(d['b']),combo(np.sqrt(np.diag(d['cov']))))
notes.extend(['','## 观测条件、星等和外配检验','','按第一条晚端仪器、实际 run 数、项目星等及双方同档分列。普通重复星只比较留夜。各行均为同一批成员，稀疏行只描述。'])
table('条件 | 源 / 测量 | 块 / 扫描 / 夜 | J 两轴 | J / T / 联合 k / SN / 同图星系 / 相对星网 / 全组合')
for k,d in pm.items():
    if d['n']<5:
        row(k,d['n'],'仅报告数量','—','—')
        continue
    is_rep=k.startswith('ordinary/')
    row(k,str(d['n'])+' / '+str(d['visits']),str(d['groups'][0])+' / '+str(d['runs'])+' / '+str(d['nights']),'—' if is_rep else combo(val(d,'J')[:2]),combo([val(d,l)[-2 if is_rep else 2] for l in ['J','T','joint','SN','local','star','all']]))
Path('reports/v220_science_tables.md').write_text('\n'.join(notes)+'\n')
