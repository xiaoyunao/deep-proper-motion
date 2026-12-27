"""Rebuild scientific diagnostics using only de-identified statistics."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
R=Path(__file__).resolve().parents[1]
def get(name):return json.loads((R/f'results/summary/v221_{name}.json').read_text())
A,I,B=[get('stats_'+s) for s in ['eval','inside','outside']]
p=A['pm']
c=A['order']
g=A['cluster']['matched1']
def arr(a):return np.asarray(a,float)
def fmt(x):
    if isinstance(x,(float,np.floating)):return '—' if not np.isfinite(x) else f'{x:.3f}'
    if isinstance(x,(list,np.ndarray)):return ' / '.join(map(fmt,x))
    return str(x)
def row(*args):o.append('|'+'|'.join(map(fmt,args))+'|')
def heading(title,*cols):
    o.append('\n## '+title+'\n')
    row(*cols);row(*['---']*len(cols))
def interval(t,k,i):
    if 'ci' not in t:return '—'
    return fmt(arr(t['ci'])[:,1,i,k])
def tables():
    o.extend(['# v2.21 同源实测表','位置用 mas，自行用 mas/yr，比例用 %。E / N 为东向与北向。J、T10、T01、T 顺序固定。P68 以零为原点，中心化与尾部另列。区间为配对三路删组 95% 最外边界。少于五组不报推断。'])
    heading('同源、留出预测与估计误差','样本','行','人数 / 测量','块 / 早扫描 / 末夜','E / N','P68 / 去中心','NMAD','>20','覆盖 E / N / 二维','留扫描 / 留夜 N','留扫描 / 留夜 P68','相对 J 降幅区间 %')
    for scope,d in [('A',A),('B 同场',I),('B 外区',B)]:
        for k in ['test','held','QSO21','QSO22','ordinary21','ordinary22','HLC21','HLC22','GPS1+21','GPS1+22','HLC21both','HLC22both','GPS1+21both','GPS1+22both','QSO22a','QSO22b','QSO23']:
            if k not in d['pm']:continue
            v=d['pm'][k]
            for i,a in enumerate(arr(v['estimate'])[:4]):
                row(scope+' '+k,c[i],[v['n'],v['visits']],v['groups'],a[:2],a[2:4],a[4:6],a[6],a[7:10],v['held'][::-1],a[12:14][::-1],arr(v['gain'])[:,i] if 'gain' in v and i else '—')
    heading('保护上界及绝对零点，T 对 J','表','对象','偏差恶化 E / N','P68 %','尾增 pp','覆盖距标称恶化 pp','J 东区间','J 北区间','T 东区间','T 北区间')
    for s,d in [('A',A),('同场',I),('外区',B)]:
        for k in ['QSO21','QSO22','HLC21','HLC22','GPS1+21','GPS1+22']:
            v=d['pm'][k]
            if 'risk' not in v:continue
            z=arr(v['risk'])[1,3]
            row(s,k,z[:2],z[2],z[3],z[4:],*[arr(v['ci'])[:,0,i,j] for i in [0,3] for j in range(2)])
    heading('位置 P68、同组色斜率与星等斜率','带','方案','星 / 测量','组数','改变位置','P68','天顶 / 垂直','星等 E / N')
    for k,v in A['positions'].items():
        for i,x in enumerate(arr(v['estimate'])):
            row(k,c[i],[v['stars'],v['n']],v['physical_groups'],v['changed'][i],x[2],x[:2],x[3:5])
    heading('A 表逐轨分解','样本','指标','早先 / 早后','晚先 / 晚后','交互','净变化','早均 / 晚均','交互区间','净区间')
    for k in ('test','QSO21','QSO22','held','ordinary22'):
        t=p[k]
        for j in ([13,12] if 'ordinary' in k else [2,13,12]):
            z=arr(t['factorial'])[:,j]
            row(k,A['metrics'][j],z[:2],z[2:4],z[4],z[5],z[6:],*[arr(t['interaction'])[:,i,j] for i in (4,5)])
    heading('P0 全部行','样本','行','P68','E / N','σ 中位 E / N','1σ 覆盖','留扫描 / 留夜','实际变化 N')
    for k in ('test','test/strict','QSO21','QSO22','held'):
        t=p[k]
        for i,x in enumerate(arr(t['estimate'])):
            row(k,c[i],x[2],x[:2],t['sigma'][i],x[7:9],x[[13,12]],t['applied'][i])
    heading('NGC 5466','处理','方案','亮均值','暗均值','亮偏差模','暗偏差模','暗减亮','共同扰动 σ')
    for key,v in A['cluster'].items():
        if key in ['counts','external']:continue
        for i,label in enumerate(c):
            row(key,label,v['bright']['mean'][i],v['faint']['mean'][i],v['bright']['norm'][i],v['faint']['norm'][i],v['diff']['mean'][i],v['diff']['shared'][i])
    heading('静止源均值及分半','表','样本','方案','场数','均值 RMS','分半 RMS','均值增量区间','分半增量区间')
    for lab,d in [('原口径',fixed),('A 宽',A['apertures']),('B 同场',I['apertures']),('B 外区',B['apertures'])]:
        for key,v in d.items():
            if 'mean' not in v:continue
            for i in range(len(v['mean']['rms'])):
                row(lab,key,c[i],v['mean']['n'],*[v[h]['rms'][i] for h in ['mean','within']],*[arr(v[h]['env'])[:,1,i] if v[h]['env'] else '—' for h in ['mean','within']])
    heading('真实支持与两端可预测交集','表','角色','轨迹','早有 / 晚有 / 两端 / 每次 / 无','早 M / 晚 M / 严格域','双可测','双可测留早 J / T','双可测留晚 J / T')
    for title,d in [('A',A),('B 同场',I),('B 外区',B)]:
        for k in ('test','QSO21','QSO22','held','GPS1+21','GPS1+22','HLC21','HLC22','ordinary21','ordinary22'):
            z=d['pm'].get(k)
            if not z:continue
            dual=d['pm'].get(k+'/dual')
            row(title,k,z['n'],z['support'][:5],z['support'][5:],dual['n'] if dual else '—',*[arr(dual['estimate'])[[0,3],h] if dual else '—' for h in [13,12]])
    heading('A 表，分层仅描述','样本 / 条件','源 / 位置','块 / 扫描 / 夜','P68 四格','去中心 P68 四格','东中位四格','北中位四格')
    for k,t in p.items():
        if '/' in k and k.split('/')[0] in ('test','QSO21','QSO22'):
            x=arr(t['estimate'])
            row(k,[t['n'],t['visits']],t['groups'],*[x[:4,j] for j in [2,3,0,1]])
    heading('NGC 5466 空间层区间','方案','亮暗差北','条件 95%','含共同标定 95%','相对 J 增量 95%')
    for i,label in enumerate(c):
        t=A['strata']['diff']
        row(label,g['diff']['mean'][i][1],arr(t['conditional']['vector'])[:,i,1],arr(t['shared']['vector'])[:,i,1],arr(t['shared']['shift'])[:,i,1])
    heading('QSO 的真实共享观测组删轨保护上界','表','r 下沿','删除','模式数','偏差 E / N','P68%','尾 pp','覆盖 pp')
    for name in ['eval','inside','outside']:
        e=get('extras_'+name)
        for k in ['QSO21','QSO22']:
            for col in ['allruns','allnights']:
                t=e['sensitivity'][k][col]
                if t['ci'] is None:continue
                y=arr(t['ci'])[1,4:]
                row(name,k[-2:],col,t['patterns'],y[:2],y[2],y[3],y[4:])
    (R/'reports/v221_science_tables.md').write_text('\n'.join(o)+'\n')

o=[]
fixed={str(n):get('pair_eval')['fixed'+str(n)]['aperture'] for n in (21,22)}
palette=['#424c60','#c4501a','#007a77','#4655af']
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42})
def save(f,name,title):
    dst=R/'figures/v221'
    dst.mkdir(exist_ok=True)
    f.suptitle(title,fontsize=15,fontweight='bold')
    for ax in f.axes:ax.grid(alpha=.16);ax.set_axisbelow(True)
    for ext in ['png','pdf']:f.savefig(dst/(name+'.'+ext),dpi=180,bbox_inches='tight')
    plt.close(f)
def panels():return plt.subplots(2,2,figsize=(11,7.5),layout='constrained')
def chart():
    f,ax=panels()
    labels=['Old','M fixed','Sign fixed','Both']
    sel=[16,18,17,19]
    for j,(a,y,title) in enumerate(zip(ax.ravel(),[
       [A['positions']['APO/r']['changed'][i] for i in [8,7,8,7]],
       arr(p['test']['estimate'])[sel,2],arr(p['test']['sigma'])[sel,0],
       arr(g['diff']['shared'])[sel,1]],['Changed SDSS positions / 3,926 (direct)','Bright PM P68   [mas/yr]   N = 1,612','Median east uncertainty   [mas/yr]','NGC faint minus bright: shared north σ   [mas/yr]'])):
        a.set_title(title)
        a.plot(labels,y,color='#cccccc')
        for k,v in enumerate(y):
            a.scatter(k,v,color=palette[k],s=60,zorder=4)
            a.annotate(f'{v:.4f}' if j else str(v),(k,v),xytext=(0,9),textcoords='offset points',ha='center')
        a.margins(y=.28,x=.17);a.ticklabel_format(axis='y',useOffset=False)
    save(f,'01_switch','Separate the magnitude switch from the sign of anchor errors')
    f,ax=panels()
    for a,k,h,title in zip(ax.ravel(),['test','test','QSO21','QSO22'],[13,12,2,2],['Held SDSS scan','Held NSC night','QSO  21 ≤ r < 22','QSO  22 ≤ r < 23']):
        t=p[k];n=t['held'][13-h] if h>10 else t['n']
        y=arr(t['factorial'])[[6,7,4,5],h];ci=arr(t['interaction'])[:,[6,7,4,5],h]
        a.axvline(0,color='0.4',lw=1)
        for j,u in enumerate(y):a.errorbar(u,j,xerr=abs(ci[:,j,None]-u),fmt='o',color=palette[j],capsize=4)
        a.set_yticks(range(4),['Early','Late','Interaction','Net']);a.invert_yaxis();a.set_title(f'{title}    N = {n:,}')
        a.set_xlabel('Δ P68   ['+('mas' if h>10 else 'mas/yr')+']')
    save(f,'02_factorial','Paired changes with 95% intervals   ·   lower is better')
    f,axes=plt.subplots(3,3,figsize=(13,10),layout='constrained')
    src=get('extras_outside'); a=get('extras_eval')
    for col,(role,source,series,lo) in enumerate([('HLC',src,'External stars · HLC (B)',21),('QSO',a,'Quasars (A)',21),('cluster',a,'NGC 5466 · target ring',19)]):
        data=source['trends'][role] if role!='cluster' else source['cluster']['curves']
        bal=source['balance'][role] if role!='cluster' else source['cluster']['balance']
        for row0,x in enumerate(['r','obs_gi']):
            ax=axes[row0,col]
            rows=[r for r in data if r['col']==x and (x!='r' or r['l']>=lo) and r['n']>=10]
            for i,symbol in [(0,'o'),(3,'s')]:
                for j,color in enumerate(['#b53516','#165689']):
                    yy=arr([r['median'][i][j] for r in rows])
                    if role=='cluster':yy-=A['cluster']['external'][j]
                    xx=arr([r['x'] for r in rows])+(i-1.5)*.015
                    ax.plot(xx,yy,marker=symbol,ms=4,ls='-' if i==0 else '--',color=color,label=c[i]+' '+'EN'[j])
                    if i==0:
                        for r,u,v0 in zip(rows,xx,yy):
                            if r['ci'] is not None:
                                ci=arr(r['ci'])[:,i,j]-r['median'][i][j]+v0
                                ax.vlines(u,*ci,color=color,alpha=.5)
            ax.axhline(0,color='.5',lw=.8)
            ax.set_xlabel(('Observed r' if x=='r' else 'g − i')+'   ·   N = '+', '.join(str(r['n']) for r in rows),fontsize=8)
            if col==0:ax.set_ylabel('Median residual   [mas/yr]')
            if not row0:ax.set_title(series)
        ax=axes[2,col]
        keys=['','colour','quality','multi','baseline']
        if role=='cluster':keys[0]=''
        for i,symbol in [(0,'o'),(3,'s')]:
            for j,color in enumerate(['#b53516','#165689']):
                values=[bal[key]['difference'][i][j] if bal[key] else np.nan for key in keys]
                ax.plot(np.arange(len(keys))+(i-1.5)*.04,values,marker=symbol,ls='none',color=color,label=c[i]+' '+'EN'[j])
        ax.set_xticks(range(5),['Sky','+color','+seeing','+runs','+span'],rotation=22);ax.axhline(0,color='.5',lw=.8)
        if col==0:ax.set_ylabel('Faint − bright   [mas/yr]')
    axes[2,1].legend(ncol=2,fontsize=8)
    save(f,'03_stars','Signed residuals and matched shifts   ·   J intervals where ≥5 groups')
    f,ax=panels()
    for a,n in zip(ax[0],['21','22']):
        v=fixed[n]
        for j,k in enumerate(['mean','within']):
            y=arr(v[k]['rms'])[:4]
            a.plot(c[:4],y,marker=['o','s'][j],color=palette[j+1],label=['Field mean','Split difference / √2'][j])
            if v[k]['env'] is not None:
                ci=arr(v[k]['env'])[:,0,:4]
                a.errorbar(np.arange(4),y,yerr=abs(ci-y),fmt='none',capsize=3,color=palette[j+1])
        a.set_title(n+'–'+str(int(n)+1)+' mag  ·  '+str(v['mean']['n'])+' fields');a.set_ylabel('RMS   [mas/yr]');a.legend(fontsize=8)
    a=ax[1,0]
    for j,l in enumerate(c[:4]):
        b=arr(g['bright']['res'][j]);z=arr(g['faint']['res'][j])
        a.plot(*b,'o',color=palette[j],label=l)
        a.annotate('',xy=z,xytext=b,arrowprops=dict(arrowstyle='->',color=palette[j],lw=1.8))
    a.set_aspect('equal',adjustable='datalim');a.set_xlim(-3.4,.3);a.set_ylim(-1.8,.55)
    a.axhline(0,color='.6',lw=.8);a.axvline(0,color='.6',lw=.8)
    a.legend(fontsize=8,ncol=2);a.set_xlabel('East offset   [mas/yr]');a.set_ylabel('North offset   [mas/yr]');a.set_title('NGC 5466 · bright (819) → faint (701)')
    a=ax[1,1]
    import ast
    res={ast.literal_eval(k):z for k,z in get('inject_eval')['motion'].items()}
    for i,l in enumerate(c[:4]):
        for j in range(6):
            v=res[l,j//3,j%3];x=(v['value'][0]-1)*1e6
            a.errorbar(x,j+(i-1.5)*.16,xerr=abs((arr(v['ci'])[:,0,None]-1)*1e6-x),color=palette[i],fmt='.',capsize=2)
    a.set_yticks(range(6),['E bulk','E ∂E','E ∂N','N bulk','N ∂E','N ∂N'])
    a.set_xlabel('Recovery slope minus 1   [ppm]');a.set_title('±5 mas/yr injection · 95% intervals')
    save(f,'04_groups','Absolute and relative motion on the original apertures')
if __name__=='__main__':tables();chart()
