"""Rebuild public tables and science-only graphics from aggregate receipts."""
from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]
def get(k):return json.loads((R/f'results/summary/v222_{k}.json').read_text())
stages=['dev','eval','inside','outside']
names=['A 开发','A 评价','B 同场','B 外区']
d=[get('stats_'+s) for s in stages]
e=[get('errors_'+s) for s in stages]
a=d[1];p=a['pm']
order=a['order']
idx=[0,1,3,4,5,6]
short=['J','T10','T','H gal','H free','H Gaia']
F=R/'figures/v222'
F.mkdir(exist_ok=True,parents=True)
def fmt(x):
    if x is None:return '—'
    if isinstance(x,(np.ndarray,tuple,list)):return ' / '.join(map(fmt,x))
    if isinstance(x,(np.floating,float)):return f'{x:.3f}'
    return str(x)
def row(*args):o.append('|'+'|'.join(map(fmt,args))+'|')
def head(title,fields):
    o.append('\n## '+title+'\n')
    row(*fields);row(*['---']*len(fields))
def tables():
    global o
    o=['# v2.22 同源实测表','',
       '东、北均为局部 ICRS 角速度。自行单位 mas/yr，位置 mas。P68 从原点量，中心化列先减两轴中位数。所有区间对同一删组同时重算，独立组不足留空。A、B 均已见，C 不足时没有可报告数值。']
    for name,b in zip(names,d):
        head(name+' · 位置与自行',['样本','方案','轨迹','实变','检测','块/扫/夜','中位 E/N','NMAD E/N','P68','去中心','>20 %','留夜/扫 P68'])
        for lab in ['test','QSO21','QSO22','held','GPS1+21','GPS1+22','HLC21','HLC22','ordinary21','ordinary22']:
            z=b['pm'].get(lab)
            if z is None:continue
            for j,k in zip(idx,short):
                v=z['estimate'][j]
                row(lab,k,z['n'],z['actual'][j],z['visits'],[z['groups'][0],z['runs'],z['nights']],v[:2],v[4:6],v[2],v[3],v[6],v[-2:])
        head(name+' · 保护线与区间',['档','方案','对照','量','估计','下界','上界','上限','通过'])
        for l in ('21','22'):
            z=b['pm'].get('QSO'+l)
            if z is None:continue
            for ref,label in [(0,'J'),(3,'T'),(4,'gal'),(5,'free')]:
                for j in idx:
                    if j==ref or (ref>3 and j<5):continue
                    y=np.array(z['estimate'])[:,[0,1,2,6,7,8]]
                    y[:,:2]=abs(y[:,:2]);y[:,2]*=100/y[ref,2];y[:,4:]=abs(y[:,4:]-68.27)
                    ci=z.get('risk'+label)
                    for i,(m,u) in enumerate(zip(['|E|','|N|','P68 损失%','尾部 pp','覆盖偏离 E pp','覆盖偏离 N pp'],[.3,.3,3,.5,3,3])):
                        lo,hi=(t[j][i] for t in ci) if ci else (None,None)
                        row(l,order[j],label,m,y[j,i]-y[ref,i],lo,hi,u,'不足' if hi is None else '是' if hi<=u else '否')
    for name,b in zip(names,e):
        head(name+' · 误差，越小的 NLL 越好',['对象','方案','误差','N','σ E/N','标准化中位','NMAD','1σ %','2σ %','椭圆 68/95 %','>3σ %','NLL'])
        for role in ['test0','QSO21','QSO22','held0','HLC22','GPS1+22']:
            if role not in b['sets']:continue
            for j in idx:
                for k in ['E0','E1']:
                    z=b['sets'][role][k]
                    row(role,order[j],k,z['n'],z['width'][j],z['quantiles'][2][j],z['nmad'][j],z['cov1'][j],z['cov2'][j],[v[j] for v in z['ellipse']],z['tail3'][j],z['nll'][j])
    head('NGC 5466 · 选择与旁场敏感性',['选择','模型','亮均值','暗均值','亮偏模','暗偏模','暗减亮','下界','上界'])
    for name,b in a['cluster'].items():
        if not isinstance(b,dict) or 'diff' not in b:continue
        for j in idx:
            u=b['diff']
            row(name,order[j],b['bright']['mean'][j],b['faint']['mean'][j],b['bright']['norm'][j],b['faint']['norm'][j],u['mean'][j],*[z[j] for z in u['ci']])
    head('固定孔径和 NGC · 共同误差',['检验','方案','均值 E/N','RMS','分半内积','预测共同 σ','独立 σ'])
    h=get('historic')
    for j in idx:
        for l in ['21','22']:
            q=h[l]['check']
            row(l,order[j],q['means'][j],np.sqrt(q['R2'][j]),q['dot'][j],None,None)
        z=h['groupCov']['difference']
        row('NGC 暗减亮',order[j],a['cluster']['matched1']['diff']['mean'][j],None,None,np.sqrt(np.diag(z['shared'][j])),np.sqrt(np.array(z['independent'][j])[[0,2]]))
    head('单曝光与色项迁移',['方案','带','星数','位置 P68','天顶/正交色斜率','星等斜率 E/N','残差 E/N'])
    for b in (a,get('transfer')):
        for band,u in b.get('positions',b.get('position',{})).items():
            if not u['n']:continue
            for k,v in zip(b['order'],u['estimate']):
                row(k,band,u['stars'],v[2],v[:2],v[3:5],v[5:])
    head('开发场间检验力，非终验',['档','参照','场','平均改善 %','场间 SD','当前 95% 半宽','目标场数'])
    from scipy.stats import t
    for label in ['QSO21','QSO22']:
        rows=d[0]['pm'][label]['blocks']
        P=np.array([u[1] for u in rows])
        for j,r,lim in [(3,0,0),(1,3,-3)]:
            g=100*(1-P[:,j]/P[:,r])
            sd=g.std(ddof=1);delta=g.mean()-lim
            row(label,order[j]+' vs '+order[r],len(g),g.mean(),sd,t.ppf(.975,len(g)-1)*sd/np.sqrt(len(g)),max(5,int(np.ceil((1.96*sd/delta)**2))) if delta>0 else '不可达')
    o.append('\n场数按等权场间方差、预期效应保持和正态近似估算。不能把等权场改善解释为合并样本改善。正式区间仍取三套配对删组的最外包络。')
    (R/'reports/v222_science_tables.md').write_text('\n'.join(o)+'\n')

plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
                     'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
                     'xtick.direction':'in','ytick.direction':'in','legend.frameon':False})
palette=['#232935','#cb6723','#bbb','#006aaf','#659958','#8b439b','#ca2347']
def save(fig,key):
    for t in ('pdf','png'):fig.savefig(F/(key+'.'+t),dpi=220,bbox_inches='tight')
    plt.close(fig)
def figs():
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for a1,lab in zip(ax[0],['QSO21','QSO22']):
        v=p[lab];g=v['blocks']
        z=np.array([u[1] for u in g])
        lim=[0,1.1*z[:,[0,1,3]].max()]
        a1.plot(lim,lim,ls=':',color='.5')
        for j in [1,3]:
            a1.scatter(z[:,0],z[:,j],s=16,color=palette[j],alpha=.82,label=order[j])
        a1.set(xlim=lim,ylim=lim,title='A  •  '+lab[-2:]+'–'+str(int(lab[-2:])+1)+f" mag   (N = {v['n']})",xlabel=r'J $P_{68}$ (mas yr$^{-1}$)',ylabel=r'Local $P_{68}$ (mas yr$^{-1}$)')
        a1.legend()
    for role,color in [('test','#005c99'),('QSO21','#267c42'),('QSO22','#bc4036')]:
        v=p[role]
        ax[1,0].stairs(np.array(v['movement']['hist'])/v['n']*100,np.arange(0,5.1,.1),label={'test':'Bright stars','QSO21':'QSO 21–22','QSO22':'QSO 22–23'}[role],lw=1.6,color=color)
        u=np.array([b[2] for b in v['blocks']])
        ax[1,1].scatter(*(u[:,1]-u[:,3]).T,color=color,s=18,label=role)
    ax[1,0].set(xlim=(0,1.4),xlabel=r'$|\mu_{\rm T10}-\mu_{\rm T}|$ (mas yr$^{-1}$)',ylabel='Tracks per 0.1 bin (%)')
    ax[1,0].legend()
    a1=ax[1,1]
    a1.axhline(0,color='.6',ls=':');a1.axvline(0,color='.6',ls=':')
    a1.set(xlabel=r'Field mean $\Delta\mu_{\alpha*}$ (mas yr$^{-1}$)',ylabel=r'Field mean $\Delta\mu_\delta$ (mas yr$^{-1}$)',title='T10 minus T  •  A fields')
    save(fig,'01_late')
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    frames=[q for u in get('eval')['frames'] for q in u['accepted']]
    for j in idx[3:]:
        step=np.array([q['steps'][j-4]['value'] for q in frames])
        for m in [0,1]:ax[0,m].scatter(*step[:,m].T,color=palette[j],label=short[idx.index(j)],s=14,alpha=.79)
    for i,t in enumerate(['Step (mas)','Drift (mas yr$^{-1}$)']):
        a1=ax[0,i]
        a1.axhline(0,color='.7',ls=':');a1.axvline(0,color='.7',ls=':')
        a1.set(xlabel='East',ylabel='North',title=f'{t}  •  {len(frames)} graphs')
    ax[0,0].legend(fontsize=8)
    motion=get('inject_eval')['motion']
    for j,k in enumerate(['HGaia','mismatch']):
        for u in [0,1]:
            z=[motion[str((k,u,b))] for b in range(3)]
            y=np.array([a0['value'][0] for a0 in z]);iv=np.array([a0['ci'] for a0 in z])[:,:,0]
            ax[1,0].errorbar(np.arange(3)+(2*j+u-1.5)*.08,y,abs(iv.T-y),fmt=['o','s'][u],ms=4,capsize=2,color=['#006aaf','#ca2347'][j],label=['Sync','Ground only'][j]+' EN'[0:1]+'EN'[u])
    ax[1,0].axhspan(.98,1.02,color='.88',zorder=-2)
    ax[1,0].set(xticks=range(3),xticklabels=['Bulk','RA gradient','Dec gradient'],ylabel='Recovered / injected')
    ax[1,0].legend(ncol=2,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.10))
    u=np.array([g[1] for g in p['test']['blocks']])
    for j in [5,6]:ax[1,1].scatter(u[:,4],u[:,j],s=15,color=palette[j],label=order[j])
    lim=[0,u[:,4:].max()*1.1]
    ax[1,1].plot(lim,lim,':',color='.6')
    ax[1,1].set(xlabel=r'H gal $P_{68}$ (mas yr$^{-1}$)',ylabel=r'Stellar net $P_{68}$ (mas yr$^{-1}$)',title='Bright stars  •  N = 1612')
    ax[1,1].legend()
    save(fig,'02_network')
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for b1,k in zip(ax.ravel(),['test0','QSO21','QSO22','held0']):
        u=e[1]['sets'][k]
        for j,m,c in [(0,'E0','#252c37'),(3,'E0','#006aaf'),(3,'E1','#c94122')]:
            z=u[m];x=np.array(z['quantiles'])[:,j,0]
            b1.plot([-2,-1,0,1,2],x,'o-',color=c,label=f"{order[j]}/{m}  {z['tail3'][j][0]:.2f}%",ms=3)

        b1.plot([-2,2],[-2,2],':',color='.5')
        b1.set(title=f"{dict(test0='Bright stars',held0='Held galaxies',QSO21='QSO 21–22',QSO22='QSO 22–23')[k]}   N = {z['n']}",xlabel='Normal quantile',ylabel='East residual / reported σ')
        b1.legend(title='Outside ±3σ',fontsize=8,title_fontsize=8)
    save(fig,'03_uncertainty')
    fig,ax=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
    g=get('historic')
    for b,marker in [('21','o'),('22','^')]:
        q=g[b]['check']
        for j,k in zip(idx,short):
            ax[0].scatter(np.sqrt(q['D2'][j]),np.sqrt(q['R2'][j]),marker=marker,color=palette[j],s=42)
    ax[0].set(xlabel=r'Split RMS / $\sqrt{2}$ (mas yr$^{-1}$)',ylabel=r'Mean RMS (mas yr$^{-1}$)',title='QSO fields   ○ 7 bright   △ 15 faint')
    h=a['cluster']['matched1']
    for j,k in zip(idx,short):
        x=np.array(h['bright']['res'][j]);y=np.array(h['faint']['res'][j])
        ax[1].annotate('',xy=y,xytext=x,arrowprops=dict(arrowstyle='->',color=palette[j],lw=1.4))
        ax[1].scatter(*x,color=palette[j],label=k,s=15)
        ax[1].scatter(*y,color=palette[j],s=20,facecolors='none')
    ax[1].margins(x=.25,y=.15)
    ax[1].set(title='NGC 5466   819 bright → 701 faint',xlabel=r'East offset (mas yr$^{-1}$)',ylabel=r'North offset (mas yr$^{-1}$)')
    ax[1].legend(fontsize=8,bbox_to_anchor=(1,1),loc='upper left')
    save(fig,'04_groups')
    tr=get('transfer')
    fig,ax=plt.subplots(2,3,figsize=(12,6),layout='constrained')
    for i,(b,u) in enumerate(tr['position'].items()):
        for row0,mode in enumerate(['color','mag']):
            a1=ax[row0,i];cur=u['curves'][mode]
            for j,c in enumerate(['#222222','#dc8631','#369a65','#8441af','#005b99']):
                a1.plot([v['x'] for v in cur],[v['median'][j][0] for v in cur],'.-',lw=1.2,color=c,label=tr['order'][j])
            a1.axhline(0,ls=':',color='.6')
            if not i:a1.set_ylabel(['Zenith residual (mas)','East residual (mas)'][row0])
            a1.set_xlabel(['SDSS g − i (mag)','SDSS r (mag)'][row0])
            if not row0:a1.set_title(f"{b}   N = {u['stars']}")
    ax[0,0].legend(fontsize=8,ncol=2)
    save(fig,'05_colour')
    fig,ax=plt.subplots(1,3,figsize=(11.5,3.6),layout='constrained')
    for a1,k in zip(ax,['test','QSO21','QSO22']):
        t=p[k]
        h=np.array(t['estimate'])
        x=np.arange(3)
        for j in [1,3,5,6]:
            y=100*(1-h[j,[13,12,2]]/h[0,[13,12,2]])
            ci=-100*np.array(t['dJ'])[:,j][:,[13,12,2]]/h[0,[13,12,2]]
            a1.errorbar(x+(idx.index(j)-3)*.052,y,yerr=abs(ci[::-1]-y),marker='o',ms=4,ls='none',capsize=2,color=palette[j],label=order[j])
        a1.axhline(0,color='.4',ls=':')
        a1.set_xticks(x,['Run','Night','PM'])
        a1.set_title({'test':'Bright stars','QSO21':'QSO 21–22','QSO22':'QSO 22–23'}[k])
        a1.set_xlabel('N = '+', '.join(map(str,[*t['held'][::-1],t['n']])))
    ax[0].set_ylabel('P68 improvement over J (%)')
    ax[-1].legend(bbox_to_anchor=(1,1),loc='upper left',fontsize=9)
    save(fig,'06_endpoints')
if __name__=='__main__':tables();figs()
