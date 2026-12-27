"""Rebuild 03, 04, 07 figures and associated tables from aggregated J receipts."""
from pathlib import Path
import json
import numpy as np
from matplotlib.colors import LogNorm,Normalize
from deep_pm.paper_figures_v25 import plt,STYLE,save,hp,sky,AXES,UNIT
from deep_pm.io import digest

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'
F=ROOT/'figures/v223'
C=['#164b80','#a03828','#097a62','#894e8c']
TICK=[21.5,22.5,23.25]
LO=['21','22','23']
BINS=['21–22','22–23','23–23.5']
ROLE=['Confirmed QSOs','Held galaxies']
plt.rcParams.update(STYLE)

def xy(a):
    a.tick_params(top=True,right=True,direction='in')

def density(q):
    for x,xlabel,stem in [('r',r'Observed $r$ (mag)','03a_qso_r'),
                           ('obs_gi',r'Observed $g-i$ (mag)','03b_qso_colour')]:
        d=q['hist'][x]
        fig,ax=plt.subplots(3,2,sharex=True,sharey='row',layout='constrained',figsize=(7.2,5.5),
                            gridspec_kw={'height_ratios':[3.2,1,1]})
        mx=max(5,np.max(d['density']))
        trend=np.array(d['trend'])
        for j,k in enumerate(AXES):
            a=ax[0,j]
            h=np.ma.masked_less(np.asarray(d['density'][j]).T,1)
            im=a.pcolormesh(d['x'],d['y'],h,cmap='Spectral_r',norm=LogNorm(1,mx),rasterized=True)
            center=trend[:,2+j];err=trend[:,4+j]
            a.errorbar(trend[:,0],center,yerr=err,fmt='^',ms=4,mec='white',mew=.35,
                       color='#cc1235',ecolor='black',elinewidth=.7,capsize=0)
            a.set_title('Confirmed QSOs   $'+k+'$')
            ax[1,j].axhline(0,color='k',ls=':',lw=.7)
            ax[1,j].plot(trend[:,0],center,'^-',ms=3,color='#bf1232',lw=.9)
            ax[2,j].plot(trend[:,0],err,'o-',ms=3,color=C[0],lw=.9)
            ax[2,j].set_xlabel(xlabel)
            for b in ax[:,j]:xy(b)
        for i,lab in enumerate(('PM','Median','NMAD')):
            ax[i,0].set_ylabel(lab+'\n'+UNIT)
        fig.colorbar(im,ax=ax.ravel().tolist(),aspect=37,shrink=.9,label='QSOs per bin')
        save(fig,F,stem)

def maps(q,g):
    for tab,stem,lab,offset in [
            (q['confirmations'],'03c_confirmed_zero','Confirmed QSO',2),
            (g['all'],'03d_held_zero','Held galaxy',2),
            (q['confirmations'],'03e_confirmed_scatter','Confirmed QSO',4),
            (g['all'],'03f_held_scatter','Held galaxy',4)]:
        norm,cmap,quantity,extend=((Normalize(-5,5),'coolwarm','median','both') if offset==2 else
                                   (Normalize(0,18),'viridis','NMAD','max'))
        fig,ax=plt.subplots(2,2,figsize=(7.3,4.8),layout='constrained',subplot_kw=dict(projection='mollweide'))
        for j,lo in enumerate(LO[:2]):
            v=np.asarray(tab[lo].get('pixels',[])).reshape(-1,8)
            ra,dec=hp.pix2ang(32,v[:,0].astype(int),lonlat=True)
            for i in [0,1]:
                a=ax[i,j]
                im=sky(a,ra,dec,v[:,offset+i],norm,cmap,size=2.6 if offset==2 else 1.65,paper_labels=True)
                a.set_title('$'+AXES[i]+'$'+r'    $'+lo+r'\leq r<'+str(int(lo)+1)+'$',size=9,pad=4)
        fig.colorbar(im,ax=ax.ravel().tolist(),orientation='horizontal',shrink=.82,aspect=47,pad=.035,
                     extend=extend,label=lab+' '+quantity+' '+UNIT)
        save(fig,F,stem)

def comparisons(q):
    fig,ax=plt.subplots(3,2,figsize=(7.2,6.1),sharex=True,sharey='row',layout='constrained')
    for j,(name,title) in enumerate([('xiao','Xiao et al. (2025)'),('nsc','NSC DR2')]):
        raw=[r for r in q['comparisons'] if r['ref']==name and r['mag'] in LO]
        for i,(mode,scope,label,m) in enumerate([
                ('joint_multi_epoch','raw','Multi','o'),('joint_multi_epoch','hq','Selected','^'),
                ('joint_two_epoch','raw','Two epochs','s')]):
            for x in raw:
                if x['mode']!=mode:continue
                v=x[scope]
                if v['n']<100:continue
                k=LO.index(x['mag']);xc=k+(i-1)*.19
                for h,(lab,fill) in enumerate([('J',C[i]),('external','white')]):
                    a=v[lab]
                    for row,value in [(0,a['p'][1]),(2,100*a['tail'][-1][2])]:
                        ax[row,j].plot(xc+(h-.5)*.07,value,marker=m,ms=4,mec=C[i],mfc=fill,mew=.8)
                y=v['gain']
                ci=np.array(v['paired'].get('envelope',[[np.nan],[np.nan]]),float)[:,0]
                if np.isfinite(ci).all():
                    ax[1,j].vlines(xc,*ci,color=C[i],lw=.9)
                elif 'available' in v['paired']:
                    valid=v['paired']['available']
                    lim=np.array(valid.get('envelope',[[np.nan],[np.nan]]),float)[:,0]
                    if np.isfinite(lim).all():
                        ax[1,j].vlines(xc+.06,*lim,color=C[i],lw=.8)
                        ax[1,j].plot(xc+.06,valid['value'][0],'_',ms=3,color=C[i])
                ax[1,j].plot(xc,y,m,color=C[i],ms=4)
            if j==0:ax[0,j].plot([],[],m,color=C[i],label=label,ms=4)
        ax[0,j].set_title(title)
        ax[1,j].axhline(0,ls=':',lw=.8,color='.4')
        ax[2,j].set_xticks(range(3),BINS)
        ax[2,j].set_xlabel('Observed $r$ (mag)')
        for a in ax[:,j]:
            a.set_xlim(-.45,2.45)
            xy(a)
    for i,lab in enumerate([r'$P_{68}$ '+UNIT,'Improvement (%)',r'$|\mu|>20$ (%)']):
        ax[i,0].set_ylabel(lab)
    ax[0,0].legend(loc='upper left',ncol=1,frameon=False,fontsize=8,handletextpad=0.2)
    a=ax[0,1]
    for lab,fc in [('J','black'),('Reference','white')]:
        a.plot([],[],'o',ms=4,mec='black',mfc=fc,label=lab)
    a.legend(frameon=False,fontsize=8,loc='upper left')
    save(fig,F,'04_qso_paired')

def errorfig(q,g):
    fig,ax=plt.subplots(2,2,figsize=(7.2,4.95),sharex=True,layout='constrained')
    for j,(tab,label) in enumerate([(q['confirmations'],ROLE[0]),(g['all'],ROLE[1])]):
        for axis in [0,1]:
            x=np.arange(4)+(j-.5)*.21+(axis-.5)*.085
            z=[tab[l].get('E0',{}) for l in ['20']+LO]
            x=x[[h.get('n',0)>=10 for h in z]]
            r=[h for h in z if h.get('n',0)>=10]
            if not r:continue
            a=[(h['axis'][axis][0],h['axis'][axis][2],h['nmad'][axis],h['ellipse'][0]) for h in r]
            mark='o' if axis==0 else '^'
            for h,p in enumerate([(0,0),(1,0),(0,1),(1,1)]):
                u=ax[p]
                if h==3 and axis:continue
                v=[t0[h] for t0 in a]
                xx=x if h!=3 else x+.0425
                if h!=2:
                    data=100*np.array(v)[:,2:]
                    u.vlines(xx,data[:,1],data[:,2],lw=.8,color=C[j])
                    vals=data[:,0]
                else:vals=v
                u.plot(xx,vals,mark,ms=4,color=C[j],mfc=C[j] if not axis else 'white')
    for a,line,ytitle in zip(ax.ravel(),[68.27,1,.27,68],
                             ['1σ coverage (%)','Standardized NMAD','Beyond 3σ (%)','68% ellipse coverage (%)']):
        xy(a)
        a.axhline(line,color='.4',ls=':',lw=.7)
        a.set_ylabel(ytitle)
    for a in ax[1]:
        a.set_xticks(range(4),['20–21']+BINS,fontsize=8)
        a.set_xlabel('Observed $r$ (mag)')
    for j,lab in enumerate(ROLE):
        ax[1,1].plot([],[],'o',ms=4,label=lab,color=C[j])
    ax[1,1].legend(loc='best',fontsize=8,frameon=False)
    save(fig,F,'07a_coverage')

def fieldfig(q,g):
    fig,ax=plt.subplots(2,2,figsize=(7.2,5.1),sharex='row',sharey='row',layout='constrained')
    for j,src in enumerate((q,g)):
        for i,n in enumerate(('5','10','20','40')):
            for b in src['fields']['scales']:
                r=b['sample'][n]
                if r['fields']<5:continue
                x=b['radius']*1.155**(i-1.5)
                y=r['whole']['point'][-1]
                if 'ci' in r['whole']:
                    ax[0,j].vlines(x,*np.array(r['whole']['ci'],float)[:,-1],color=C[i],lw=.7)
                ax[0,j].plot(x,y,'o',ms=4,color=C[i])
                ax[0,j].plot(x,r['half']['point'][-1],'^',mfc='white',mec=C[i],ms=4)
                t0=r['pairs']
                qx=x
                for axis,mark in enumerate(['o','^']):
                    xc=qx*1.071**(axis-.5)
                    ax[1,j].plot(xc,t0['raw'][axis],mark,color=C[i],ms=4,mfc='white' if axis else C[i])
                    if 'ci' in t0['block']:ax[1,j].vlines(xc,*np.array(t0['block']['ci'],float)[:,axis],lw=.7,color=C[i])
            if not j:ax[0,j].plot([],[],'o',color=C[i],ms=4,label=n)
        for a in ax[:,j]:
            xy(a)
            a.set_xscale('log')
            a.set_xticks([.1,.21,.5,1.,2.],['0.1','0.21','0.5','1','2'])
            from matplotlib.ticker import NullLocator
            a.xaxis.set_minor_locator(NullLocator())
        ax[0,j].set_title(ROLE[j])
        ax[0,j].set_xlabel(r'Aperture radius (deg)')
        ax[1,j].set_xlabel(r'Aperture radius (deg)')
        ax[1,j].axhline(0,ls=':',lw=.7,color='.4')
    ax[0,0].set_ylabel('Mean RMS '+UNIT)
    ax[1,0].set_ylabel(r'Pair moment (mas$^2$ yr$^{-2}$)')
    ax[0,0].legend(frameon=False,ncol=2,fontsize=8,handletextpad=.15,columnspacing=.6)
    save(fig,F,'07b_fields')


def fmt(x,n=3):
    if x is None:return '—'
    if isinstance(x,(list,tuple)):return ' / '.join(fmt(z,n) for z in x)
    if isinstance(x,(int,np.integer)):return f'{x:,}'
    return f'{x:.{n}f}'

def ci(value,scale=1):
    if value is None:return '—'
    return '['+', '.join('—' if v is None else f'{v*scale:.2f}' for v in value)+']'

def proportion(p):
    return f'{p[0]:,}/{p[1]:,} ({p[2]*100:.2f}%)'

def table(title,*columns):
    return ['','## '+title,'','|'+'|'.join(columns)+'|','|'+'|'.join(['---']*len(columns))+'|']

def row(*values):
    return '|'+'|'.join(str(v) for v in values)+'|'

def labels(v,key):
    if not v:return '—'
    return ci([z[key] for z in v])

def roles(g,maps):
    """Only zone 1 spectra are admitted outside the main galaxy selection."""
    strict={x['kind']:int(x['nheld']) for x in maps['flow'] if x['kind'] in ('multi','two')}
    full=sum(strict.values())
    outside=g['n']-full
    n=sum(v['n'] for v in g['all'].values())
    assert g['missing_project_r']==0 and g['by_mode']['joint_two_epoch']==strict['two']
    assert g['by_mode']['joint_multi_epoch']==strict['multi']+outside and outside>=0
    overlapping=g['qso_overlap']-outside
    assert 0<=strict['multi']-n<=overlapping
    return dict(strict=strict,total=full,registered_overlap=outside,main_overlap=overlapping,
                multi_overlap=strict['multi']-n,two_overlap=overlapping-strict['multi']+n,evaluated=n)

def nsc_notes(audit):
    z=audit['data']
    y=table('双历元异常外配回查','r 下限','同源 N','形式误差模中位','PM 模中位 / P68',
            '模比中位','>1000','回接 N','检测数中位','仅两次','时基中位 d','<1 d','<10 d','>1000 且 <10 d','等效位移中位 mas')
    for key,v in z.items():
        def median(name):
            return fmt(v[name][1]) if v[name] is not None else '—'
        y.append(row(key,v['n'],median('err'),fmt(v['pm'][1:3]),median('ratio'),v['over1000'],
                     v['archive'],median('ndet'),v['two'],median('days'),
                     v['under1d'],v['under10d'],v['over1000_under10d'],median('displacement_mas')))
    y+=['','[独立回查](../results/summary/v223_quality_nsc_two.json)仅跟踪两个核心档里 156 个既有同源 QSO。'
        '在已验签的外配表按同一光谱身份回接 NSC 对象及其原 PM，先复核完整分母与 P68，再以发布对象 ID、两轴 PM 和误差匹配 NSC 原生档案。'
        '形式误差模为两轴误差平方和的平方根，模比为逐源 PM 模除以该量，不能解释为二维显著性。'
        '从回接 N 列开始均仅限获得原生记录者，等效位移为 PM 模乘 deltamjd/365.25。'
        '特殊值检查只列出分量或误差恰为 ±999、±9999、±99999 的情形，不因这些诊断改变配对或去掉极值。'
        '复算入口为 `python -m deep_pm.accept_nsc2_v223`，只在 Slurm 计算节点读取对应的已签发子集。']
    totals={k:sum(r[k] for r in z.values()) for k in ['n','special','two','archive','over1000','over1000_under10d']}
    assert totals['archive']==totals['n']==156 and totals['special']==0
    y+=['',f"实际读取 {audit['inputs']['files']} 个已签名的别名分片，全部 156 个身份和相应 NSC 数值均能复核，"
        f"其中 {totals['two']} 个 NSC 对象只有两次检测，三种约定特殊值均无命中。"
        '两档的 NSC 自行误差模中位已达 1,184 和 1,009 mas/yr，逐源模比中位却仅 1.24、1.28。'
        '这说明绝对值很大的自行常伴随很大的形式误差，不能以其数值判定存在显著运动。','',
        f"仅靠极短时基也解释不了全部异常。{totals['over1000']} 个 NSC 自行模超过 1,000 mas/yr 的对象中，"
        f"仅 {totals['over1000_under10d']} 个不足 10 天，其余 {totals['over1000']-totals['over1000_under10d']} 个至少 10 天。"
        '两档时基中位分别是 320 和 344 天，等效位移中位已达 826 和 950 mas。'
        '该位移是按斜率推算的量，不能当作位置匹配半径或直接观测的两次质心差。'
        '在这个极少见的交集上，证据支持 NSC 观测稀疏、运动约束弱，尚不能区分测心噪声、混叠与成员错配。'
        '这组异常不能替代大样本多历元层的配对比较。']
    return y

def derive(q,g,join,role,audit=None):
    y=['# v2.23　静止源、同源外表和空间误差','',
       '以下是已签发 J 的验收统计。坐标为 ICRS，全部自行量用 mas/yr，东向含 cos δ。'
       '均用项目观测 r，左闭右开。21、22、23 对应 [21,22)、[22,23)、[23,23.5)。'
       '独立指与历史训练身份分开，v2.12 确认样本已披露，仍可能共享观测和标定。','',
       f"已签收光谱配对 {join['scope']['spectra']:,}，其中登记区联合解 {q['n']:,}。"
       f"早期点源训练身份 {join['scope']['train']:,}，确认身份 {join['scope']['confirm']:,}，交叠 {join['scope']['overlap']:,}。"
       f"主区联合多历元确认样本 {q['confirm_multi']:,}，光谱 r 与项目 r 相差 0.1 等以上的登记联合解 {q['r_spec_not_project']:,}。"
       f"主区单一留出、未作参考训练的联合星系候选 {role['total']:,}，"
       f"其中多历元 {role['strict']['multi']:,}，双历元 {role['strict']['two']:,}。", '',
       f"[主区留出计数](../results/summary/v223_maps.json)取 flow.nheld。联合缓存的 held 标签共 {g['n']:,}，"
       f"包括随光谱身份进入的 {role['registered_overlap']} 个 scan_zone=1 多历元对象。"
       f"剔除全部 {g['qso_overlap']:,} 个光谱重叠时，其中主区 {role['main_overlap']:,} 个，"
       f"包括多历元 {role['multi_overlap']:,}、双历元 {role['two_overlap']}。"
       f"下列星系精度、空间图和场均皆取主区多历元余下 {role['evaluated']:,} 个。", '',
       '光谱配对按历史 valid、旧 PM 有限的原准入条件和唯一身份读入。'
       '实际比较取 v2.23 索引按 physical_id 接入的 J 状态，旧表 PM 不参与估计。'
       'Xiao2025 取 PM_SOURCE=DESI 地基共同解、scan_zone=3，NSC DR2 取历史登记区 scan_zone∈{1,3} 的有效发布共同解。'
       '两组交集不同。训练层复用旧 train 且非保留夜、非保留格、各单次测量支持及颜色方差条件。'
       '所有光谱对照保留在母表。通过推荐层的 QSO 是条件漏入，不能反推恒星候选中的真实污染率。']
    y+=['','[原光谱与 NSC、Xiao 外配](../src/deep_pm/footprint_qso_v24.py)和[新增 Matterhorn](../src/deep_pm/matterhorn_strict_v26.py)使用 1″ 内最近外表对象、次近距离差大于 0.3″ 及一一匹配。'
        '上游采用 NSC `pmra,pmdec` 和 Xiao `PMRA,PMDEC` 的原生 mas/yr 数值，东向[按含 cos δ 的历史约定](../docs/legacy_code_audit.md)直接使用。'
        '两分量及标准误有限，分量绝对值各小于 10⁵，标准误为正。NSC 另要求 deltamjd>0，[增补表](../src/deep_pm/source_inventory_v25.py)还显式要求 deltamjd 有限。'
        '对 NSC 未另设长期时基或误差门槛。该外表可能包含极短基线的不稳定运动，不能以全体 P68 改善推断相同时基下算法的改善。'
        'Xiao 与 J 可共用 SDSS，NSC 与 J 共用晚期成像，外表比较也不能当作独立天测误差。']
    y+=['','## 验收结论','',
        '- **多历元的总体收益可以复现。** 21–22、22–23 等原始共同 QSO 的 P68 对 Xiao 分别改善 10.09%、14.78%，'
        '在推荐条件下分别改善 7.86% 和 13.02%。23–23.5 等总体改善 10.26%，但推荐层只保留 170 个，改善区间跨零。',
        '- **不同观测条件不能共享一个增益数字。** 双历元两个主档的 P68 相对 Xiao 恶化 34.07%、20.86%。'
        '在与双历元重叠的观测条件下，多历元对 Xiao 的小样本点估计也略差。'
        '该受限子集不代表整表，仅作分层描述。',
        '- **暗端的绝对零点没有通过。** 独立确认 QSO 的 21–22 等两轴区间均在目标内。'
        '22–23 等东、北 95% 外界分别达到 −0.390 和 +0.397 mas/yr，均超出 ±0.30 的界限。'
        '全体 QSO 的区间更窄，但样本包含训练和已用于检验的对象。'
        '两档确认对象均只来自参考分量 0。其他分量不能依靠这组点源作独立验收。',
        '- **小场均值受共同偏移影响。** 0.21° 场内 10 个确认 QSO 的二维均值 RMS 为 4.062，'
        '同场分半得到 2.911，留出星系分别为 4.325 和 3.390。两者的差距不能靠增加单场成员数保证消除。']
    y+=table('主区联合多历元静止源'  ,'样本','r 下限','人数','中位 E/N','NMAD E/N','P68','去中心 P68','>20','E 95%','N 95%')
    stage=[('全部 QSO',q['all']),('训练 QSO',q['training']),('确认 QSO',q['confirmations']),('留出星系',g['all'])]
    for label,c in stage:
        for l,z in c.items():
            if 'median' not in z:continue
            bound=z.get('axis_ci',{}).get('envelope')
            y.append(row(label,l,fmt(z['n']),fmt(z['median']),fmt(z['nmad']),fmt(z['p'][1]),fmt(z['c68']),
                         proportion(z['tail'][-1]),labels(bound,0),labels(bound,1)))
    ok=[]
    for l in LO[:2]:
        v=q['confirmations'][l].get('axis_ci',{}).get('envelope')
        ok.append(v is not None and np.all(np.abs(np.asarray(v,float))<=.3))
    y+=['',('两档静止源全局中位数通过界限。' if all(ok) else '两档静止源未能共同证实每轴 ±0.30 的绝对零点。')+
        '暗恒星还需要独立恒星证据和共同误差验证，星系延展形态和点状源之间可能有不同响应。']
    y+=table('参考分量、扫描与形态的差异','样本','r 下限','分层','层值','N','中位 E / N','NMAD E / N','P68','>20 %')
    for label,c in stage[2:]:
        for l in LO[:2]:
            by=c[l].get('by',{})
            for k in ('component','scan','pointlike'):
                for name,a in by.get(k,{}).items():
                    y.append(row(label,l,k,name,fmt(a['n']),fmt(a['median']),fmt(a['nmad']),fmt(a['p'][1]),fmt(100*a['tail'][2][2])))
    y+=['','component 为获采用的参考图分量，scan 区分单、多次 SDSS 物理 run，pointlike 为校准模型的点状响应标签。'
        '每层至少 30 个。同一批源在每项下各计一次。星系和 QSO 来自不同的光度与形态母体，绝对中位数不能直接相减以预言恒星零点。'
        '项目候选的两项形态要求仅在比较推荐切样时施加，星系和光谱控制的原始统计保留原形态。'
        'QSO 的 sec z 只来自确认表中 DECam g/r/z 曝光，留出星系没有同样几何列。单个协变量的边际差异不能证明折射归因。']
    y+=['','确认 QSO 对照显示的观测条件差异如下。','',
        '- 22–23 等确认 QSO 中，5–10 年、10–15 年、15–20 年联合时基的 P68 依次为 15.72、11.38、8.94，'
        '对应 3,868、13,240、10,175 人。单扫和多扫的 >20 尾率为 11.74% 和 2.67%，'
        '单扫北向中位偏差 +0.349 也大于多扫 +0.202。样本的观测条件与天空位置共同改变。',
        '- 同档有 DECam 天顶几何信息者，在 1.1≤sec z<1.3 与 2≤sec z<5 的北向中位分别为 +0.25 和 +0.73，'
        '1.3≤sec z<1.5 却是 −0.03。不能从这组非单调的边际差异推断残余 DCR 系数。'
        '按相机组合，记录 c4d 的单相机组有 22,479 人，东向 −0.21，记录 k4m 的单相机组有 2,455 人，东向 −0.95。'
        'cam 中的 nan 是缺测标签，不是另一架相机。',
        '- 22–23 等确认 QSO 的 25,710 人由 SDSS 组主导，另 1,778 人由 NSC 组主导，P68 分别为 10.94 和 10.75。'
        '同档控制密度每格 1–10 人和 31–100 人的 P68 为 11.79 和 10.69。两档确认样本都没有来源与归属不同的行，'
        '不能由此排除接缝误差。星系 21–22 等分量 1/2/3 分别只有 307、34、156 人，'
        '其分量间差异仅作描述，不能认证对应恒星。']
    y+=table('同条件的颜色趋势' ,'样本','r 下限','观测 g−i','N','中心化中位 E / N','NMAD E / N')
    for label,c in stage[2:]:
        for l in LO[:2]:
            for name,z in sorted(c[l].get('colour_centred',{}).items()):
                y.append(row(label,l,name,fmt(z['n']),fmt(z['median']),fmt(z['nmad'])))
    y+=['','在每个星等档内以天空、单/多扫、实际联合跨度和竞争状态分层。'
        '每层至少 20 人且跨多个颜色箱，每轴减该层全色中位数，再按观测颜色汇总。每个颜色箱至少 30 人。'
        '中心化仅用于诊断，不能将结果当作绝对零点或额外颜色校正。']
    y+=table('QSO 同源比较' ,'参照','历元','r 下限','选择','共同数','J / 外表 P68','改善 %','95% 外界 %','尾率 J / 外表 %','尾差外界 pp')
    for x in q['comparisons']:
        if x['mag'] not in LO:continue
        for name in ['raw','hq','lost','xiao','nsc']:
            v=x.get(name)
            if not v or v['n']<10:continue
            ints=v.get('paired',{}).get('envelope')
            y.append(row(x['ref'],'多' if 'multi' in x['mode'] else '双',x['mag'],name,
                         fmt(v['n']),fmt([v[k]['p'][1] for k in ['J','external']]),
                         fmt(v['gain'],2),labels(ints,0),fmt([100*v[k]['tail'][-1][2] for k in ['J','external']],2),
                         ci([r[1] for r in ints],100) if ints else '—'))
    y+=['','raw 为此口径全部共同源，hq 取主区推荐恒星候选条件，lost 为同口径中未通过者。third 的 xiao 和 nsc 行使用三表严格共同身份。'
        '原点 P68 是二维自行模的第 68 百分位，尾率指模长超过 20。改善 = 100 × (1 − J/外表)，正数为改善，尾差为 J 减外表。'
        '原始和推荐两路主比较用天空 RING 16、早扫、晚夜分别整组删一，每次按原线性分位数规则精确计算。'
        '删组标准误乘 t 分布临界值，以三类区间最宽包络显示。每个对象的代表组按成员顺序取，组重叠会降低有效独立数。'
        '少于 5 组、缺代表键、误差退化或仅作描述的行不报该区间。']
    y+=table('原始共同源的两轴对照','参照','历元','r 下限','共同数','J 中位 E / N','外表中位 E / N',
             'J NMAD E / N','外表 NMAD E / N','配对差中位 E / N','三表共同数 / 保留 %')
    third={(x['mode'],x['mag']):x['n'] for x in q['comparisons'] if x['ref']=='third'}
    for x in q['comparisons']:
        if x['mag'] not in LO or x['ref']=='third' or x['n']<10:continue
        v=x['raw']
        n3=third[x['mode'],x['mag']]
        assert n3<=x['n']
        y.append(row(x['ref'],'多' if 'multi' in x['mode'] else '双',x['mag'],fmt(x['n']),
                     *[fmt(v[z][metric]) for metric in ['median','nmad'] for z in ['J','external']],
                     fmt(v['delta']['median']),fmt(n3)+' / '+fmt(100*n3/x['n'],1)))
    y+=['','配对差先对同一个 QSO 求 J 减外表，再跨对象取中位。与两列各自中位数之差可能不同。'
         '三表保留率的分母为该行双表同源人数。对 NSC，还要求三方共同身份位于 Xiao 比较的主区。']
    historic="按参考表 r 的历史 C0→J 记录，21–22、22–23 等北向颜色斜率分别从 +0.975、+0.911 收至 +0.111、+0.029 mas/yr/mag。"
    y+=['',historic+'原独立样本分层偏差场从 1.329 降至 1.018 mas/yr。22–23 等北向偏差变号，绝对值变化很小。'
        '23–23.5 等原 1,559 个对象的北向色斜率从 +0.842 到 −0.547，P68 从 16.069 恶化到 16.408。'
        '这是[原签发表](experiment_A_v2.12_unified_calibration.md)的历史证据，和上表项目 r 分档分开。']
    sparse=[v['n'] for v in q['comparisons'] if v['mode']=='joint_two_epoch' and v['ref']=='nsc' and v['mag'] in LO]
    y+=['','登记区 NSC 对照的双历元交集依次仅 '+fmt(sparse)+' 个，各档不足百人，外表运动异常宽。小样本不作收益外推。']
    y+=['','**NSC 双历元交集不代表通常的 NSC 比较。** 这里的“双历元”是 J 的实际模式。'
        'NSC 一侧 21–22、22–23 的径向 P50 已达 1,940 和 1,536 mas/yr，P68 为 7,268 和 5,551，'
        '超过 20 的分别有 67/68、87/88。两轴 NMAD 也达上千，问题不局限于个别极端点。这两个 P68 与历史原读数相符，'
        '同一套原生单位读取多历元交集可得 36.4、47.5。没有证据支持给其中一组额外乘除 1,000。'
        '小样本上按线性误差近似所得改善区间甚至可超过 100%，不能据此声称近乎完全改善。'
        '这里仅保留原始配对诊断。科学比较区分实际使用早晚历元的原始多历元层、推荐层和双历元层。']
    if audit:y+=nsc_notes(audit)
    rows=[]
    for r in q['comparisons']:
        if r['mag'] not in LO:continue
        for layer in ('raw','hq','matched_cuts'):
            v=r.get(layer,{})
            avail=v.get('paired',{}).get('available')
            if not avail:continue
            ci0=avail.get('envelope')
            rows.append(row(r['ref'],'多' if 'multi' in r['mode'] else '双',r['mag'],layer,
                           fmt([v['n'],avail['n']]),fmt(avail['value'][0]),labels(ci0,0),
                           fmt(100*avail['value'][1]),ci([a[1] for a in ci0],100) if ci0 else '—'))
    if rows:
        y+=table('代表组缺键的共同源敏感性','参照','历元','档','层','原 N / 全键 N','全键改善 %','95% 外界','全键尾差 pp','95% 外界')
        y+=rows
        y+=['','只对缺代表组键的层另列完整键子集，点估计、尾率差和三路删组均在该子集重新计算。上表母样本指标保留全部有效配对，不能将子集区间套在母样本点值上。']
    missing=[]
    for label,t in stage[2:]:
        for k,v in t.items():
            a=v.get('axis_ci',{}).get('available')
            if not a:continue
            missing.append(row(label,k,fmt([v['n'],a['n']]),fmt(a['value']),
                               labels(a.get('envelope'),0),labels(a.get('envelope'),1)))
    if missing:
        y+=table('缺键时的静止源零点敏感性','控制','档','原 N / 全键 N','全键 E / N','E 95%','N 95%')
        y+=missing
    hist=q['closure']
    if hist:
        counts=sum(abs(v['J'][0]) for v in hist)
        mx=max((abs(v[tag][1]) for v in hist for tag in ('J','external') if v[tag][1] is not None),default=0.)
        y+=['',f'与签发统计的 {len(hist)} 个历史同口径档核对，人数差绝对值总和 {counts:,}，N≥10 各档两侧 P68 最大绝对差 {mx:.3g}。'
             '完整磁盘内数值、三路界、分子与 Wilson 描述区间按比较和档位保留于机读表。']
    y+=table('配平后的多历元与双历元','r 下限','每类对象','多历元 J / Xiao','双历元 J / Xiao')
    for mag,m in q['matched'].items():
        a,b=m['joint_multi_epoch'],m['joint_two_epoch']
        if min(a['n'],b['n'])<10:continue
        y.append(row(mag,fmt(a['n']),*[fmt([x[k]['p'][1] for k in ['J','external']]) for x in (a,b)]))
    y+=['','在共同 Xiao 样本按同一 RING 16 天区、0.5 等 r 与 g−i、3 年跨度、竞争标志分层，各取较少组人数。'
        '按哈希顺序确定选入身份。未控制各项不可观测条件，不能把差异完全归因于曝光次数。']
    y+=table('QSO 选择对身份保留的影响','原 QSO 范围','主区联合多历元','宽松命中','推荐命中')
    for k,a in q['leakage'].items():
        y.append(row(k,fmt(a['n']),proportion(a['loose']),proportion(a['accepted'])))
    y+=['','这是全体有效光谱配对中形态和质量通过率的条件诊断。缺少完整、与恒星候选同选择的分类真值，无法反演恒星样本纯度。']
    y+=table('E0 经验误差检验' ,'样本','r 下限','有效人数','标准化中位','标准化 NMAD','1σ %','2σ %','>3σ %','椭圆 68 / 95 %')
    for lab,c in stage[2:]:
        for l,z in c.items():
            e=z.get('E0')
            if not e or e['n']<10:continue
            y.append(row(lab,l,fmt(e['n']),fmt(e['median']),fmt(e['nmad']),
                         *[fmt([100*a[k][2] for a in e['axis']],2) for k in range(3)],
                         fmt([100*a[2] for a in e['ellipse']],2)))
    y+=['','分量标准化用 E0 对角元，椭圆用含互协方差的二维马氏距离及自由度 2 的概率阈值。'
         '中心检验与极端尾部不能互相替代。若 1σ 覆盖高于 68.27% 且 >3σ 高于约 0.27%，分布中心偏窄和重尾可以同时存在。']
    y+=['','21–22 等确认 QSO 的标准化 NMAD 为 0.812 / 0.812，单轴 1σ 覆盖达 76.93% / 77.20%。'
        '但两轴 >3σ 比例的点估计也达 0.30% / 0.34%。留出星系同档 1σ 接近标称，>3σ 却约为 1.3%。'
        '因此不宜把同一个倍率同时用于承诺中心散布和异常尾。23–23.5 等留出星系仅 275 人，代表性有限。']
    y+=table('21–23 等局部群体误差' ,'样本','半径 °','人数/场','合格场','场均 RMS [95%]','分半 RMS','独立预测','两半乘积 E / N','配对角距 °','角相关 E / N')
    for lab,s in zip(['确认 QSO','星系'],[q,g]):
        for scale in s['fields']['scales']:
            for n,u in scale['sample'].items():
                if u['fields']<5:continue
                g1=u['whole'];a=u['pairs']
                y.append(row(lab,scale['radius'],n,fmt(u['fields']),
                            fmt(g1['point'][2])+' '+labels(g1.get('ci'),2),fmt(u['half']['point'][2]),
                            fmt(float(np.linalg.norm(np.asarray(u['independent'],float)))),
                            fmt(u['half_product']),fmt(a['degrees'][1]),fmt(a['raw'])))
    y+=['','局部预设半径与 RING NSIDE 256、128、32、16、8 顺次配对，只取格中距中心不超过该角距者，避免同尺度重复。'
         '场内按身份哈希排序取前 5/10/20/40 人，偶奇不等长分半用 √(n₁n₂)/n 乘半均值差。'
         '分半近似消去共同运动。两半同轴乘积均值和非去中心角相关单位均为 (mas/yr)²，后者在各场相邻哈希对象的不重叠对上计算；配对角距为中位数。'
         'RING 8 天区整组删一得到场间区间。少于五个合格场的格保留计数不作推断。场居中量、首个早扫和晚夜及主导组重叠、配对比例、天空稀疏情况详见 fields。'
         '独立预测只含 SDSS、NSC、原生底噪及同源测光方差，按人数平方缩小。'
         '全域 cov4 没有跨源相关矩阵，不能用有限人数 RMS 作为固定公共底噪，也不能给 E0 重复加公共项。同步实现的适用范围单独查阅冻结面板。']
    y+=['','[0.21° 固定身份及 48 份同步响应](v223_external.md)单独报告有实际共同实现的场，'
        '没有为全表构造虚拟的跨源协方差。多源均值在缺少同场控制时不得只按独立样本数外推。']
    y+=['','以半径 0.21°、10 人场为例，确认 QSO 共有 2,314 场，落在 247 个 RING 8 大格。'
        '11,570 对中，代表早扫相同 46.2%，代表晚夜相同 35.9%，主导组相同 40.0%。'
        '角距中位 0.170°，两轴原始二点矩为 5.39 / 4.25，减去总均值后仍有 5.36 / 4.20。'
        '留出星系 59,155 场，375 个大格，295,775 对的三种重合率为 49.3%、54.0%、37.9%。'
        '在这里空间结构不能归结为全域常数平移。2° 选区内确认 QSO 的实际配对角距中位只有 0.46°–0.55°，'
        '不能借此宣称已经测到 2° 处的点源相关。星系有约 1.5° 的配对支持。']
    return '\n'.join(y)+'\n'


def captions():
    return """
## 图件定义

- [图 3a](../figures/v223/03a_qso_r.pdf) 和 [图 3b](../figures/v223/03b_qso_colour.pdf)　身份独立确认 QSO 主区多历元样本，两轴分别对观测 r、g−i。二维直方图按每 0.1 等与 0.8 mas/yr 计数，对数色标，红三角每 0.4 等给中位数，黑条为 ±NMAD，并非均值误差。趋势要求至少 30 人；超出纵轴展示范围的点仍进入趋势统计。
- [图 3c](../figures/v223/03c_confirmed_zero.pdf) 和 [图 3d](../figures/v223/03d_held_zero.pdf)　确认 QSO 与留出星系的 21–22、22–23 等两轴中位数，HEALPix RING 32 ICRS，每格至少 10 人。相同量纲，白色无支持。机器表 pixels 各列为编号、人数、两轴中位数、两轴 NMAD、两轴 1.2533 × NMAD / √N 描述误差。后者假设独立，不能代替场间区间。
- [图 3e](../figures/v223/03e_confirmed_scatter.pdf) 和 [图 3f](../figures/v223/03f_held_scatter.pdf)　与 3c、3d 完全相同的天空格和成员，按每轴 NMAD 赋色。中位和 NMAD 的色条分别为 ±5 和 0–18 mas/yr，超过图示界限者仍计入机读表。不对无数据格插值。
- [图 4](../figures/v223/04_qso_paired.pdf)　严格共同 QSO。从上到下为原点 P68、配对改善及模长超过 20 mas/yr 的尾率。实心为 J、空心为相应外表。蓝色多历元、红色通过推荐选择的多历元、绿色双历元。误差线为三类物理分组中最外 95% 界。遇有代表键缺失时，大点仍为完整分母，右移的小横线与竖条为全键子集另算点值和区间。三路均未能给出包络时只画点。各星等档略微错开。图示要求每层每档至少 100 人，较小样本保留于对照表，少于 10 人只报告分母。
- [图 7a](../figures/v223/07a_coverage.pdf)　确认 QSO 与留出星系在冻结 E0 下的轴向和二维覆盖。圆为东、空心三角为北，右下为二维置信椭圆。误差线为二项 Wilson 95% 描述区间，未处理共享场偏移。水平虚线为高斯标称值。
- [图 7b](../figures/v223/07b_fields.pdf)　场均 RMS 实心圆，与按半样本人数归一的两半均值差 RMS 空心三角。下排横轴与上排均为场半径。各场内的实际配对角距分布见表与机读数据。下排纵轴为不去中心的相邻哈希对乘积均值，实心圆东、空心三角北。颜色表示每场人数，位置按人数略错开，竖线为天空大块删一 95% 区间。不同场半径会改变场集合，图中不作跨场拟合。

## 复查入口

原角色、签名、筛选与派生字段定义见 [读取与评估代码](../src/deep_pm/accept_quality_v223.py)。冻结的 33 个索引分区和光谱、历史训练、确认表齐备时，在项目 Slurm 环境运行 `python -m deep_pm.accept_qsafe_v223`。原单次宽连接受内存限制终止，随后以同标签逐桶取数和验签，再合并同一批身份。外配和主统计保留 9e4a05e 的原统计函数，源文件 SHA256 为 8392d1d8d4cae5138fc205752592a64bf8efe7d01e60f54797e197db5f684909。只读取历史签名结果，不执行生产程序。回执为 [join](../results/summary/v223_quality_join.json)、[QSO](../results/summary/v223_quality_qso.json)、[星系](../results/summary/v223_quality_held.json)。项目根目录运行 `PYTHONPATH=src python3 scripts/v223-quality-figures.py` 重建所有本页表图。每个图的计数和掩码均来自同一命名数据层，直方图无逐源行。

- comparisons 的 raw、hq、lost、matched_cuts 分别为共同源、通过主区推荐、该口径未通过、双历元同样通过七条附加条件的敏感性子样本。J/external 分别为同源比较的两侧，delta 为 J 减外表的差矢量。p 为原点径向 50/68/90/95 分位，c68 是扣除轴中位后的 P68。tail 依次是东、北绝对值及模长超过 20 各自的 [分子、分母、比例、Wilson 下界、上界]。paired 每行的 value 和 ci 分别给改善百分点与尾率差的原始比例，区间为两行下界与上界。
- 主表的 all 与 confirmations 按档记录 axis_ci、分层、颜色残差和 E0。by 的 density 是该类控制样本在同档、同 RING 32 格内的人数，仅为控制源密度。cam 沿用实际仪器组合，sec 是确认样本上核心曝光 sec z 中位数，edge 是来源与归属差异，leverage 是最高组杠杆，times 为 fit_ids 数。colour_centred 在同天空大格、早扫类别、跨度、竞争状态下减去整层中位数，至少 20 人且跨颜色箱。未由控制样本反校准生产表。
- fields 中 whole/half 的 point 依次为东、北及二维 RMS，independent 为源独立项给的两轴场均误差，naive_E0 为忽略跨源相关的全单源 E0 估计。pairs.raw、centered 为同轴二点矩，后者减跨场总均值；pairs.block 与 split_joint 的前两列给两轴乘积均值与区间。共享比例为配对两端均有对应代表键时的相同键频率，未穷举所有成员。空场数相对整球网格，不是足迹面积。
"""

def main():
    F.mkdir(exist_ok=True,parents=True)
    files={k:D/f'v223_quality_{k}.json' for k in ('join','held','qso')}
    d={k:json.loads(f.read_text()) for k,f in files.items()}
    assert d['qso']['inputs']==d['held']['inputs']==d['join']['inputs']
    assert d['held']['code']==d['qso']['code']==digest(ROOT/'src/deep_pm/accept_quality_v223.py')
    if 'driver' in d['qso']:
        assert d['qso']['driver']==d['held']['driver']==digest(ROOT/'src/deep_pm/accept_qsafe_v223.py')
    q,g=d['qso']['data'],d['held']['data']
    density(q);maps(q,g);comparisons(q);errorfig(q,g);fieldfig(q,g)
    files['maps']=D/'v223_maps.json'
    role=roles(g,json.loads(files['maps'].read_text()))
    audit=None
    supplemental=D/'v223_quality_nsc_two.json'
    if supplemental.exists():
        files['nsc_two']=supplemental
        audit=json.loads(supplemental.read_text())
        assert audit['inputs']['join']==digest(files['join'])
        assert audit['inputs']['code']==digest(ROOT/'src/deep_pm/accept_nsc2_v223.py')
    report=derive(q,g,d['join'],role,audit)+captions()
    (ROOT/'reports/v223_quality.md').write_text(report)
    manifest=dict(receipts={k:digest(p) for k,p in files.items()},source=digest(Path(__file__)),
       data='J/W/E0; project r; mas/yr; 21<=r<23 for group fields; components east, north',
       maps=dict(nside=32,ordering='RING',minimum=10,limits=[-5,5],nmad_limits=[0,18],coordinate='ICRS',center=270),
       figures={f.name:digest(f) for f in F.glob('0[347]*.*') if f.suffix in ('.pdf','.png')},
       values=dict(N04=[[r['ref'],r['mode'],r['mag'],r['n'],r.get('hq',{}).get('n')] for r in q['comparisons'] if r['mag'] in LO and r['ref']!='third'],
                   N03={k:[int(np.sum(v)) for v in z['density']] for k,z in q['hist'].items()},
                   N07={lab:{k:v['n'] for k,v in p.items()} for lab,p in [('confirmed',q['confirmations']),('held',g['all'])]}),
       N_confirm=q['confirm_multi'],N_held_cache_by_mode=g['by_mode'],N_held_ledger=role,labels=BINS,
       figure_inputs={'03ab':'qso.hist','03cdef':'qso.confirmations and held.all pixels',
         '04':'qso.comparisons paired','07a':'qso.confirmations, held.all: E0','07b':'qso, held: fields'})
    (D/'v223_quality_figures.json').write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':main()

