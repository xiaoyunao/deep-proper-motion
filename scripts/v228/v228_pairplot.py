"""Public RING maps, comparison profiles and paired statistical long table.

Use the repository root with PYTHONPATH=src and a signed aggregated readout.
There is no path here for reading individual catalogue members.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import healpy as hp
import numpy as np
from matplotlib.colors import LogNorm, Normalize
from matplotlib.ticker import NullLocator, FixedLocator, FormatStrFormatter
from deep_pm.paper_figures_v25 import STYLE, sky, plt, UNIT, AXES

RELEASE = '2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
METHODS = [('X', 'Xiao et al. (2025)', '#454348', 's', '--'),
           ('J', 'J', '#d67819', 'D', '-.'),
           ('T', 'T', '#005b93', 'o', '-')]
COLOURS = ['#005b93', '#db8838', '#357e65', '#dfdce4']
BANDS = ['21','22']
TAG = [r'$21\leq r<22$',r'$22\leq r<23$']


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(fig,out,stem):
    for ext in ('png','pdf'):
        meta={'CreationDate':None, 'ModDate':None} if ext=='pdf' else {}
        fig.savefig(out/(stem+'.'+ext),dpi=300,bbox_inches='tight',metadata=meta)
    plt.close(fig)


def line(ax,x,y,style,**extra):
    _,label,colour,marker,ls=style
    ax.plot(x,y,ls=ls,color=colour,marker=marker,markersize=3.5,
            markerfacecolor='white' if ls!='-' else colour,
            markeredgewidth=.9,lw=1.05,label=label,**extra)


def depth(op,out):
    fig,(a,b)=plt.subplots(2,1,figsize=(7.2,4.55),sharex=True,
                           gridspec_kw={'height_ratios':[1.4,1.], 'hspace':.075})
    t=np.asarray(op['hist'],float)
    edges=np.r_[t[:,0],t[-1,1]]
    x=t[:,:2].mean(1)
    base=np.zeros(len(t))
    valid=t[:,2]>=30
    for j,(title,colour) in enumerate(zip(['Both','T only','Xiao only','Neither'],COLOURS)):
        y=base.copy()
        base+=t[:,5+j]
        a.stairs(base/1e3,edges,baseline=y/1e3,fill=True,color=colour,
                 edgecolor='white',lw=.6,label=title)
    a.set(ylabel=r'QSOs per 0.25 mag ($10^3$)',ylim=(0,base.max()/710))
    a.legend(loc='upper left',frameon=False,ncol=2,handlelength=1.4,columnspacing=.9)
    for values,sty in [(t[:,5]+t[:,7],METHODS[0]),(t[:,5]+t[:,6],METHODS[2]),
                    (t[:,9],('B (subset of T)','B (subset of T)','#357e65','^',':'))]:
        line(b,x[valid],100*values[valid]/t[valid,2],sty)
    b.set(ylabel='Retained (%)',xlabel=r'Spectroscopic reference $r$ (mag)',
          xlim=(16,23.5),ylim=(-3,133),yticks=[0,25,50,75,100],xticks=np.arange(16,24))
    b.legend(loc='upper right',ncol=3,frameon=False,columnspacing=1.)
    for ax in (a,b):
        ax.minorticks_on()
        ax.tick_params(which='both',top=True,right=True)
    save(fig,out,'02_qso_opportunity')
    return dict(denominator='External spectroscopic r in 0.05 deg scan and multi-epoch opportunity mask',
                n=int(t[:,2].sum()),area_deg2=op['scan_multi_deg2'],min_n_rate=30,
                n_blocks_eff_per_bin=t[:,:5].tolist(),columns=op['hist_columns'][:5])


def precision(data,out):
    fig,axes=plt.subplots(3,2,figsize=(7.2,5.5),sharex=True,sharey='row',
                          gridspec_kw={'height_ratios':[1.45,1.25,1.],'wspace':.07,'hspace':.07})
    manifest={}
    for col,(key,label) in enumerate((('single','One SDSS run'),('multi','Multiple SDSS runs'))):
        entries=[r for r in data[key]['rows'] if r['n']>=100]
        manifest[key]=[{k:r[k] for k in ('lo','hi','n','blocks','eff')} for r in entries]
        x=np.array([r['lo']+.25 for r in entries])
        for sty in METHODS:
            k=sty[0]
            p=np.array([r[k]['p68'] for r in entries])
            f=np.array([100*r[k]['tail']/r['n'] for r in entries])
            line(axes[0,col],x,p,sty)
            line(axes[1,col],x,f,sty)
            if k!='X':
                line(axes[2,col],x,100*(1-p/np.array([r['X']['p68'] for r in entries])),sty)
        axes[0,col].set_title(label)
        axes[2,col].axhline(0,ls=':',color='.5',lw=.8,zorder=0)
        axes[2,col].set(xlabel=r'Observed project $r$ (mag)', xlim=(18,23.5),
                        xticks=np.arange(18,24))
        axes[1,col].set_yscale('symlog',linthresh=.2,base=10)
        axes[1,col].set_yticks([0.,.1,.2,.5,1,2,5,10,20,50])
        axes[1,col].set_yticklabels(['0','','0.2','','1','','5','','20',''])
        for ax in axes[:,col]:
            ax.tick_params(which='both',top=True,right=True)
    axes[0,0].legend(frameon=False,loc='upper left',handlelength=2)
    axes[0,0].set_ylabel(r'$P_{68}(|\mu|)$ '+UNIT)
    axes[1,0].set_ylabel(r'$|\mu| > 20$ (%)')
    axes[2,0].set_ylabel('Gain vs. Xiao (%)')
    axes[0,0].set_ylim(bottom=0)
    axes[1,0].set_ylim(-.015,55)
    save(fig,out,'03_qso_precision')
    return dict(min_n=100,denominator='Matched A, X, J, T, observed r',tail='strictly >20 mas/yr',
                gain='100 (1 - P68(new)/P68(X))',tail_scale='symlog(0.2)',bins=manifest)


def distribution(d,out):
    fig,axes=plt.subplots(3,2,figsize=(7.2,5.85),sharex=True,sharey='row',
                           gridspec_kw={'height_ratios':[3.,1.53,1.53],'hspace':.09,'wspace':.09},
                           layout=None)
    fig.subplots_adjust(top=.89,left=.105,right=.98)
    x,y=np.asarray(d['x']),np.asarray(d['y'])
    vmax=max(100.,float(np.max(d['hist'])))
    ticks=[k for k in [10,100,1000,10000] if k<=vmax]
    norm=LogNorm(vmin=10,vmax=vmax)
    u=d['trend']
    cx=np.array([(z['lo']+z['hi'])/2 for z in u])
    for i in (0,1):
        a,b,c=axes[:,i]
        g=a.pcolormesh(x,y,np.ma.masked_less(np.array(d['hist'][i]).T,10),
                       cmap='Spectral_r',norm=norm,shading='flat',rasterized=True)
        a.text(.04,.89,'$'+AXES[i]+'$',transform=a.transAxes,fontsize=11)
        a.errorbar(cx,[p['T']['median'][i] for p in u],yerr=[p['T']['nmad'][i] for p in u],
                   fmt='^',ms=3.5,mfc='#c01f30',mec='white',mew=.25,ls='none',
                   elinewidth=.75,ecolor='black')
        b.axhline(0,ls=':',color='.5',lw=.9,zorder=0)
        for sty in METHODS:
            k=sty[0]
            line(b,cx,[p[k]['median'][i] for p in u],sty)
            line(c,cx,[p[k]['nmad'][i] for p in u],sty)
        c.set(xlabel=r'Observed project $g-i$ (mag)',xlim=(x[0],x[-1]),xticks=np.arange(-1,4))
        for ax in (a,b,c):
            ax.tick_params(which='both',top=True,right=True)
    axes[0,0].set_ylabel('T motion '+UNIT)
    axes[1,0].set_ylabel('Median '+UNIT)
    axes[2,0].set_ylabel('NMAD '+UNIT)
    axes[2,0].set_ylim(bottom=0)
    fig.legend(*axes[1,0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.097,1.),
               ncol=3,frameon=False,columnspacing=1.,handlelength=1.9)
    bar=fig.colorbar(g,cax=fig.add_axes([.59,.94,.34,.018]),orientation='horizontal',ticks=ticks)
    bar.ax.xaxis.set_ticks_position('top')
    bar.ax.xaxis.set_minor_locator(NullLocator())
    bar.ax.set_title('N per bin',fontsize=9,pad=16)
    save(fig,out,'04b_qso_colour')
    return dict(denominator='Matched 21-23 complete g-i, hist bins with >=10 only. Medians and NMAD from all values',
                n=d['n'],blocks=d['blocks'],eff=d['eff'],x=d['x'],y=d['y'],limits=[10,vmax],
                trend=[{k:r[k] for k in ('lo','hi','n','blocks','eff')} for r in u])


def zeropoint(rows,out):
    fig,axes=plt.subplots(4,2,figsize=(7.2,8.25),subplot_kw={'projection':'mollweide'})
    fig.subplots_adjust(left=.04,right=.99,bottom=.092,top=.967,wspace=.10,hspace=.19)
    manifest={}
    for col,(band,label) in enumerate(zip(BANDS,TAG)):
        table=rows[band]['map_paired']['32']
        v=np.asarray(table['values'])
        ra,dec=hp.pix2ang(32,v[:,0].astype(int),lonlat=True,nest=False)
        cells=hp.ang2pix(8,ra,dec,lonlat=True)
        totals=np.bincount(cells,weights=v[:,1])
        manifest[band]=dict(cells=len(v),n=table['n'],blocks=int(np.count_nonzero(totals)),
                            eff=totals.sum()**2/(totals@totals))
        for row,(key,name) in enumerate([('X_E','Xiao E'),('T_E','T E'),('X_N','Xiao N'),('T_N','T N')]):
            ax=axes[row,col]
            z=v[:,table['columns'].index(key)]
            layer=sky(ax,ra,dec,z,Normalize(-4,4),'jet',size=2.15,label_lat=-.65,paper_labels=True)
            ax.set_title(name+'     '+label,pad=3,fontsize=9)
            ax.tick_params(axis='both',labelsize=6)
            for txt in list(ax.texts):
                if txt.get_text()=='Galactic Plane':
                    txt.remove()
            for ln in ax.lines:
                x,y=ln.get_data()
                if len(x)<3:
                    continue
                j=int(np.argmin(np.hypot(x-.5,y+.82)))
                if 0<j<len(x)-1 and np.hypot(x[j]-.5,y[j]+.82)<.3:
                    u,w=ax.transData.transform([(x[j-1],y[j-1]),(x[j+1],y[j+1])])
                    theta=(np.degrees(np.arctan2(*(w-u)[::-1]))+90)%180-90
                    ax.annotate('Galactic Plane',(x[j],y[j]),xytext=(2,4),textcoords='offset points',
                                rotation=theta,rotation_mode='anchor',ha='center',va='center',
                                color='#8347a0',fontsize=6)
                    break
    fig.colorbar(layer,cax=fig.add_axes([.16,.064,.68,.014]),orientation='horizontal',
                 extend='both',label='Median component '+UNIT)
    save(fig,out,'04a_qso_zeropoint')
    return dict(denominator='Matched A, X, J, T. Project r',grid='RING32',limits=[-4,4],
                cmap='jet',min_n=10,bands=manifest)


def fields(rows,out):
    fig,axes=plt.subplots(2,2,figsize=(7.2,5.15),sharey='row',
                           gridspec_kw={'wspace':.08,'hspace':.19})
    fig.subplots_adjust(left=.11,right=.98,bottom=.11,top=.87)
    facts={}
    for row,limit in enumerate((20,100)):
        for col,(band,label) in enumerate(zip(BANDS,TAG)):
            entry=rows[band]['field_paired'][str(limit)]
            facts.setdefault(band,{})[str(limit)]=dict(n=entry['n'],origins=entry['fields'])
            ax=axes[row,col]
            x=[i for i in (5,10,20,50,100) if i<=limit]
            for sty in METHODS:
                line(ax,x,[entry[str(i)][sty[0]]['rms'] for i in x],sty)
            ax.plot(x,[entry[str(i)]['T']['split'] for i in x],ls=':',color='#005b93',
                    marker='x',markersize=3.5,lw=1.,label='T split')
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xticks(x,labels=x)
            if row==0:
                ax.set_title(label,pad=4.)
            else:
                ax.set_xlabel('QSOs per field')
            ax.text(.04,.065,f"{entry['fields']:,} fields",transform=ax.transAxes,fontsize=9,
                    bbox=dict(facecolor='white',alpha=.8,edgecolor='none',pad=.6))
            ax.set_xlim(4.5 if limit==20 else 4.,limit*1.18)
            ax.minorticks_off()
            ax.tick_params(top=True,right=True)
        lo,hi=axes[row,0].get_ylim()
        base=np.array([.1,.15,.2,.3,.4,.5,.7,1,1.5,2,3,4,5,7,10,15,20,30,40,50,70,100])
        ticks=base[(base>lo)&(base<hi)]
        axes[row,0].yaxis.set_major_locator(FixedLocator(ticks[::max(1,int(np.ceil(len(ticks)/7)))]))
        axes[row,0].yaxis.set_major_formatter(FormatStrFormatter('%g'))
        axes[row,0].set_ylabel('Field mean RMS '+UNIT)
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=4,frameon=False)
    save(fig,out,'05b_field_noise')
    return dict(denominator='Matched A, X, J, T. Same origins within each panel. Top >=20, bottom >=100.',
                ordering='Stable hash of physical identity, all N nested',bands=facts)


def north_plot(data,out):
    fig,axes=plt.subplots(2,1,figsize=(7.2,4.3),sharex=True,sharey=True,
                         gridspec_kw={'hspace':.06})
    fig.subplots_adjust(left=.13,right=.98,top=.89,bottom=.13)
    counts={}
    for ax,name,title in zip(axes,['all','B'],['A','B']):
        entries=[r for r in data[name]['rows'] if r['n']>=100]
        counts[name]=[{k:r[k] for k in ('lo','hi','n','blocks','eff')} for r in entries]
        x=[r['lo']+.25 for r in entries]
        ax.axhspan(-.3,.3,color='#005b93',alpha=.06)
        ax.axhline(0,color='.4',ls=':',lw=.8)
        ax.text(.03,.90,title,fontsize=10,transform=ax.transAxes,ha='left',va='center',bbox=dict(facecolor='white',alpha=.9,edgecolor='none',pad=.8))
        for sty in METHODS:
            line(ax,x,[r[sty[0]]['median'][1] for r in entries],sty)
        ax.set_ylabel(r'Median $\mu_\delta$ '+UNIT)
        ax.minorticks_on()
        ax.tick_params(top=True,right=True,which='both')
    axes[1].set(xlim=(17.5,23.5),xticks=np.arange(18,24),xlabel='Observed project $r$ (mag)')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False)
    save(fig,out,'04c_qso_selection')
    return dict(denominator='Matched A, X, J, T. B requires all historical bits. Descriptive medians',
                shading='±0.3 mas/yr reference only, not a confidence interval',bins=counts)


def long_table(results,dst):
    """Every detailed source layer, clipping none of the non-suppressed rows."""
    def scan(obj,path):
        if not isinstance(obj,dict):
            return
        if 'n' in obj and 'n_X' in obj:
            rec=dict(layer='/'.join(path),n=obj['n'],n_X=obj['n_X'],n_NSC=obj['n_NSC'],n_B=obj['n_B'])
            for k in ['multi','point','blocks','effective','max_share']:
                rec[k]=obj.get(k)
            rec.update({'median_'+k:v for k,v in obj.get('median_support',{}).items()})
            for k in ('X','J','T','NSC'):
                if k not in obj:
                    continue
                d=obj[k]
                for stat in ('mean','median','nmad','std_pop','rms_about_median'):
                    for j,axis in enumerate(('E','N')):
                        rec[f'{k}_{stat}_{axis}']=d[stat][j]
                for stat in ('p68','centered68','p95','n20','frac20'):
                    rec[f'{k}_{stat}']=d[stat]
                for stat,val in d.get('coverage',{}).items():
                    if isinstance(val,list):
                        for j,axis in enumerate(('E','N')):
                            rec[f'{k}_{stat}_{axis}']=val[j]
                    else:
                        rec[f'{k}_cov_{stat}']=val
            for label in ('T_vs_X','J_vs_X','T_vs_J','T_vs_NSC'):
                if label not in obj:
                    continue
                for k,v in obj[label].items():
                    if isinstance(v,list):
                        for j,axis in enumerate(('E','N')):
                            rec[f'{label}_{k}_{axis}']=v[j]
                    else:
                        rec[f'{label}_{k}']=v
            for k,v in obj.get('delta_T_J',{}).items():
                if isinstance(v,list):
                    rec['T_minus_J_'+k+'_E'],rec['T_minus_J_'+k+'_N']=v
                else:
                    rec['T_minus_J_'+k]=v
            yield rec
        else:
            for k,v in obj.items():
                yield from scan(v,path+[str(k)])
    rows=list(scan(results,[]))
    fields=list(dict.fromkeys(key for row in rows for key in row))
    with dst.open('w',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    return len(rows)


def vec(v):
    return ' / '.join(f'{x:+.3f}' for x in v)


def bounds(v):
    return f'[{v[0]:.3f}, {v[1]:.3f}]'


def identities(lines,p,a,north,rev):
    raw=a['raw']
    m=raw['matterhorn']
    fl=raw['flow']
    spectra=raw['spectral_sources']
    control=p['rows']['all']['counts']
    audit=a['admission']
    n=rev['all']
    old=sum(spectra[k] for k in ('DR16Q','DESI','both'))
    if (old+m['unique_extra']!=fl['n'] or fl['n']-fl['no_signed_pair']!=audit['rows'] or
        audit['rows']-sum(fl['other_mode'].values())!=p['n'] or
        n['same']+n['non_spec']!=n['geometric'] or
        sum(control[k] for k in ('dev','control','test','excluded'))!=p['n']):
        raise ValueError('spectral flow mismatch')
    lines.extend(['','**结论**　两档同源精度和大误差尾率均有改善，单扫收益约 13%，多扫约 30%。22–23 等的光谱机会留存率却更低。亮端北偏先于 B 筛选存在，22–23 等 B 的负偏则与 NSC 星性筛选紧密相关。两者应分开解释。','',
        '## 从光谱名单到冻结身份','',
        f"v2.4 的 {old:,} 个名义标签包含 DR16Q 独有 {spectra['DR16Q']:,}、原 DESI 独有 {spectra['DESI']:,}、两者交集 {spectra['both']:,}。Matterhorn 注册目标 {m['rows']:,} 个，"
        f"其中 {m['prior_1arcsec']:,} 个距旧名单不超过 1″，另有 {m['ambiguous_nonprior']:,} 个非孤立，新增 {m['unique_extra']:,} 个。Matterhorn 沿用历史上按 TARGETID 去重的目标级名单，不能反推原始光谱次数。这里的分母是已注册标签，未覆盖完整巡天光谱目标。",'',
        f"合并 {fl['n']:,} 个。没有历史有效地基配对的 {fl['no_signed_pair']:,} 个不能逐一归为源提取漏失或匹配失败。余 {audit['rows']:,} 个的光谱键和地基身份均唯一。以光谱坐标重放，最近距 ≤0.5″、次近差 >0.3″ 通过 {raw['position_replay']['passed']:,} 个，最近身份改变 {raw['position_replay']['wrong_nearest']:,} 个。"
        f"v2.4 的旧 q 在名义筛选后重编号，按行序复原。A 内回接 v2.23 ±1e−6 数值检查通过，测量数不符 {p['nfit_disagreement']}，光谱及 Xiao 标签不符 {audit['changed_legacy_labels']}。独立进程以 DuckDB 重算 5 个样本的主数，最大绝对差 {max(z['max_abs_difference'] for z in a['core']['validated'].values()):.2e}。",'',
        '|历史模式|历史已配|进入 A|该模式全部 Xiao 地基可比|','|---|---:|---:|---:|'])
    for mode,num,ain,xnum in audit['by_mode']:
        lines.append(f"|{mode}|{num:,}|{ain:,}|{xnum:,}|")
    lines.extend(['',f"联合多历元中 {fl['other_mode']['joint_multi_epoch']:,} 个在 scan_zone=1，A 需 scan_zone=3。全 A 光谱中 B 有 {p['rows']['all']['all_spec']['n_B']:,}，其中 {p['rows']['all']['paired_B']['n']:,} 个有 Xiao 地基配对。"
        f"按固定 J2015.5 坐标从全 A 反查，{n['n']:,} 个对象落在 0.5″ 内，{n['ambiguous']:,} 个因歧义或非孤立退出。{n['same']:,} 个直接复现原光谱身份，比原集合少 {p['n']-n['same']:,}。另外 {n['extra']:,} 个唯一邻近对象没有旧标签，"
        f"其中 {rev['origin']['new']['extra']:,} 个来自 Matterhorn 增量，满足 B 的共 {n['extra_B']:,} 个。反查用 J 位置而旧配对用历史位置，且一对一竞争集合不同。这些对象只能作为待审计的身份机会，未改变光谱验证名单。",'',
        f"原 dev、control、test、排除层分别有 {control['dev']:,}、{control['control']:,}、{control['test']:,}、{control['excluded']:,}。清除竞争、自参考、历史训练、预留等后 clean_spec 有 {control['clean']:,} 个。去除 v2.25/26 已见对象的原 test 剩 {control['first']:,} 个，点源 {control['first_point']:,} 个。"
        f"原始身份标签可重叠，训练 {control['trained']:,}、确认 {control['confirmed']:,}、v2.25 已见 {control['seen25']:,}、v2.26 已见 {control['seen26']:,}。带旧 held 标签的光谱 {control['held']:,} 个不得再作为独立星系。互斥计数见 paired_main.json 的 exclusive。",'',
        '|来源|名义光谱|入 A|入 B|共同 Xiao|共同 21–23|该档改善 %|','|---|---:|---:|---:|---:|---:|---:|'])
    for key in ('DR16Q','both','DESI','Matterhorn_increment'):
        d=raw['all'][key]
        j=raw['joint'][key]
        lines.append(f"|{key}|{d['n']:,}|{d['A']:,}|{d['B']:,}|{d['XJT']:,}|{j['XJT']:,}|{j['gain_pct']:.2f}|")
    lines.extend(['','## 同源精度与零点','',
        '同一物理身份上比较未改动的 Xiao 地基解 X、历史 J 和签发 v2.27 T/W0/repeat，附加平移为零。以下原点 P68 是模长的第 68 百分位，包含零点。未切除大误差对象。两主档和合并档均达到预定强收益条件，改善区间下界大于零，点估至少 10%，T−X 尾差上界不大于零。r<21 的尾差区间跨零，不能给出相同强度的结论。','',
        '|样本|r 档|分母|X / J / T P68|T E / N 中位|改善 % [95%]|','|---|---|---:|---:|---:|---:|'])
    for lab in BANDS:
        q=p['rows'][lab]
        for name,key in [('全部光谱','all_spec'),('首评点源','T_first_point'),('首评点源中有 X','first_point')]:
            row=q['paired_subsets'][key] if key=='first_point' else q[key]
            g=' / '.join(f"{row[k]['p68']:.3f}" if k in row else '—' for k in 'XJT')
            ci='—'
            if key=='first_point':
                ci=f"{row['T_vs_X']['p68_gain_pct']:.2f} {bounds(q['by_ci'][key]['T_vs_X']['p68_gain_pct'])}"
            lines.append(f"|{name}|{lab}|{row['n']:,}|{g}|{vec(row['T']['median'])}|{ci}|")
    lines.extend(['','原首评点源仍显示同向改善。完整首评层和其中有 X 的子集分母不同。首评层的两档 T 原点 P68 与 E/N 中位复现至 0.001。其既有评分现在是复验，不能当作新盲测。主档区间在 2,000 次共块抽样下计算，首评层历史零点重放沿用种子 227、1,000 次，其他配对比较用种子 228。全体与主两档 1,000 次至 2,000 次的 P68 改善区间端点最大移动为 '
        f"{max(float(np.max(np.abs(np.subtract(p['rows'][k]['paired_ci']['T_vs_X']['first_1000_gain'],p['rows'][k]['paired_ci']['T_vs_X']['p68_gain_pct'])))) for k in ['21_23',*BANDS]):.3f} 个百分点。"])


def precision_context(lines,p):
    lines.extend(['','### 误差覆盖与共同场','',
        '固定各档相应的 X/J/T 交集，T 轴向覆盖以各自 1σ 为界，二维覆盖由完整自行协方差的二维高斯椭圆定义。零点未扣除。','',
        '|观测 r|X 中位 E / N|J 中位 E / N|T NMAD E / N|T 1σ E / N %|T 椭圆 68 / 95 %|','|---|---:|---:|---:|---:|---:|'])
    for label in ['21_23',*BANDS,'23','lt21']:
        s=p['rows'][label]['paired']
        t=s['T']
        c=t['coverage']
        axis=' / '.join(f"{100*u:.2f}" for u in c['axis68'])
        lines.append(f"|{label}|{vec(s['X']['median'])}|{vec(s['J']['median'])}|{vec(t['nmad'])}|{axis}|"
                     f"{100*c['ellipse68']:.2f} / {100*c['ellipse95']:.2f}|")
    lines.extend(['','在 21–23 等同源整体，T 相对 X 的北向绝对中位偏差减少 0.289，东向反而增加 0.076。两档 T 同时区间都在 ±0.30 内，也都排除严格零点。22–23 等的北向偏移符号与 21–22 相反，合并中位数会掩盖这一点。按相机组合撤组，P68 改善最低只剩 9.40%，样本构成影响增益幅度。','',
        '|有 NSC DR2 解的额外交集|人数|NSC / X / J / T P68|NSC 的 P95|NSC 的 >20 比例|','|---|---:|---:|---:|---:|'])
    for label in ['21_23',*BANDS]:
        s=p['rows'][label]['with_NSC']
        seq=' / '.join(f"{s[m]['p68']:.3f}" for m in ('NSC','X','J','T'))
        lines.append(f"|{label}|{s['n']:,}|{seq}|{s['NSC']['p95']:.3f}|{100*s['NSC']['frac20']:.2f}%|")
    lines.extend(['','沿用历史 NSC 可用性定义，未统一限制其时间基线、误差或有效夜数。P95 很大，不能把这里的结果当作经过高质量筛选的 NSC 精度。QSO 零运动下，地基 T 方案在 21–23 等的 68% 椭圆覆盖高于名义值，尤其 21–22 等。23–23.5 等则降至 62.43% 与 90.39%，北向同时区间 [+0.198,+0.484] 越过容限。最暗端 95% 覆盖与核心表现须分开读，不能直接按覆盖率缩放全部恒星误差。','',
        '|观测 r|每场至少|场数|每场取 N|X / J / T 场均 RMS|T 同场分半 RMS|T 二阶矩差|T 仅对角预报 RMS|','|---|---:|---:|---:|---:|---:|---:|---:|'])
    for label in BANDS:
        for lim in ['20','100']:
            f=p['rows'][label]['field_paired'][lim]
            for k in ('5','10','20','50','100'):
                if k not in f:
                    continue
                row=f[k]
                y=' / '.join(f"{row[m]['rms']:.3f}" for m in ('X','J','T'))
                t=row['T']
                lines.append(f"|{label}|{lim}|{f['fields']:,}|{k}|{y}|{t['split']:.3f}|"
                             f"{t['excess2']:+.3f}|{np.sqrt(np.sum(t['diag_only_var'])):.3f}|")
    lines.extend(['','同一来源块内固定哈希顺序。以均值平方减去同场分半的平方估计超额二阶矩，单位 (mas/yr)²，负值保留。每场取 20 时，广样本两档差为 +0.382 和 +0.628，开方约 0.62 和 0.79 mas/yr。去除场均整体平移后的两轴结果另见 field_paired 的 centered_excess2。分半仅检验同场随机分量，独立预报忽略跨源共同项。每场 ≥100 时仅有 7 和 5 个场，结果起伏大，不能由其确定通用小场误差底。'])


def account_north(lines,p,a,n):
    data=n['comparisons']
    samples=[('test_bright','fresh_bright','首评亮'),('control_bright','control_bright','控制亮'),
             ('test_22','fresh_faint','首评暗'),('control_22','control_faint','控制暗')]
    lines.extend(['','### 逐位撤筛和同源位移','',
        '亮为观测 r<21，暗为 22≤r<23。首评为 v2.27 原 test 中未见过的点源。控制同样要求 clean_spec、点源、未入 v2.25/26，且角色为 control。J 误差位要求原两轴方差分别 ≤100 (mas/yr)²。掩码值 2 为 SDSS type 6，值 4 为 NSC CLASS_STAR 中位 ≥0.8。撤一位保留其余六位。以下全部 N 均带符号。','',
        '|样本|B 人数|J / T 中位 N|J / T 均值 N|逐人 T−J 中位 / 均值|B 中有 X|同源 X / J / T 中位 N|','|---|---:|---:|---:|---:|---:|---:|'])
    for k,z,name in samples:
        par=data[k+'_all']
        if par['n']!=p['north'][z]['n'] or par['B']!=p['north'][z]['n_B']:
            raise ValueError('different frozen cohorts')
        arm=par['raw_B']
        paired=data[k+'_paired']['raw_B']
        m=arm['measures']
        def north(tab,names,stat):
            return vec([tab[method][stat][1] for method in names])
        dd=m['TminusJ']
        lines.append(f"|{name}|{arm['n']:,}|{north(m,'JT','median')}|{north(m,'JT','mean')}|"
                     f"{vec([dd['median'][1],dd['mean'][1]])}|{paired['n']:,}|{north(paired['measures'],'XJT','median')}|")
    lines.extend(['','|样本|T 父集|加 SDSS type 后|再加 NSC 星性后|B|单撤 type|单撤星性|单撤 J 误差|','|---|---:|---:|---:|---:|---:|---:|---:|'])
    for k,z,name in samples:
        tests=p['north'][z]['bits']
        rows=[tests[c][mode]['all_spec'] for mode,columns in
              [('cumulative',['r','sd6','star','sigma10']),('omit',['sd6','star','sigma10'])] for c in columns]
        seq='|'.join(f"{t['T']['median'][1]:+.3f} ({t['n']:,})" for t in rows)
        lines.append(f"|{name}|{seq}|")
    lines.extend(['',
        '**暗端**　首评 25,595 人的父集中位 +0.013。已选 SDSS type 后，NSC 星性位剔除 15,832 人，剔除者中位 +0.193，留下 6,412 人的中位 −0.233。保持其他六位不变时，撤星性一位使 B 的 −0.255 回到 −0.020，控制层也由 −0.171 回到 −0.026。撤旧 J 误差位影响小。最明显的变化来自入选人群。原 J 在相同 4,603 人上的中位已为 −0.409；两版中位之差 +0.154，逐人差中位仅 +0.071。T 首评 B 北向同时区间 [−0.445,−0.087]，越过 −0.30 容限。限制多扫后中位 −0.162，控制多扫为 −0.164。','',
        '**亮端**　首评与控制父集在 B 前已偏负，T 在两层的单扫中位为 −0.339 / −0.347，多扫仍为 −0.315 / −0.312。首评父集同时区间 [−0.363,−0.293]，未完全落入容限。蓝端 g−i<0.5 为 −0.359 / −0.360，0.5–1.5 为 −0.270 / −0.265，红端 ≥1.5 翻为 +0.412 / +0.278，红端仅 1,713 / 6,329 人。红端 22–23 等 B 在两层则为 −0.574 / +0.417，不能把亮端关系直接外推到暗端。','',
        '### 共同支持与观测组敏感性',''])
    z=n['redshift']
    lines.extend([f"在整份旧光谱名单上以 0.5″ 和次近差 >0.3″ 一一回接 DR16Q 及孤立 Matterhorn 光谱。新光谱按已验的唯一 q 直接取值。两表同时有非负红移的旧光谱 {z['both_on_old']:,} 个，差大于 0.1 的 {z['discrepant']:,} 个。A 内外检可用红移 {z['available_A']:,}，冲突 {z['provenance_A'][-1]:,} 个归缺测；保留 {z['warning_A']:,} 个有光谱 warning 的来源，两个调查警告定义不同。回接结果仅用于构成诊断。详见 [补充配平](../results/summary/v228/north.json)。",'',
        '下表从粗配平继续加入 z（<1、1–2、≥2、缺测）、形态两位，最后同时精确匹配首个早扫与首个晚期组所属夜。每行重新计算共同支持占该父集的比例。末列为 B 减剔除组加权中位差的同块边际 95% 区间，种子 228，2,000 次。有效数为权重和平方除以平方和，最大倍数相对本臂共同支持下等权。带选样条件的区间不检验因果。','',
        '|样本|再加入|支持人数 / 比例|B / 剔除有效数|最大倍数 B / 剔除|B / 剔除中位 N|差区间|','|---|---|---:|---:|---:|---:|---:|'])
    for k,_,name in samples:
        for level,lab in [('redshift','红移'),('morph','再加形态'),('run_night','再加扫描和夜')]:
            s=data[k+'_all']['levels'][level]
            e,h=s['B'],s['rejected']
            interval=s['blocks']['marginal95']['T_N']['median_delta']
            delta=vec([u['measures']['T']['median'][1] for u in (e,h)])
            lines.append(f"|{name}|{lab}|{s['supported']:,} / {100*s['fraction']:.2f}%|"
                         f"{e['effective']:.0f} / {h['effective']:.0f}|{e['max_relative']:.1f} / {h['max_relative']:.1f}|"
                         f"{delta}|{bounds(interval)}|")
    lines.extend(['','加入红移后暗端两层的差区间仍均为负。加入形态后，只有同样通过两位形态门槛、因其他原因未进 B 的人能作对照，共同支持缩至 5.08% / 11.84%，两层区间均跨零。再锁定具体早扫和晚夜，两层均见负差，但首评只剩 24 个共现条件格、32 对 27 人，控制也只覆盖 0.75% 父集，无法推广到全档。','',
        '|样本|撤 RING16|撤早扫|撤晚夜|撤相机组合|最大相机组合占比|','|---|---:|---:|---:|---:|---:|'])
    for k,z,name in samples:
        info=p['north'][z]['leave_B' if '22' in k else 'leave']
        seq='|'.join(bounds(np.array(info[key]['T_medianE_medianN_P68_rate20'])[:,1]) for key in ('sky16','run','night','cam'))
        lines.append(f"|{name}{' B' if '22' in k else '父集'}|{seq}|{100*info['cam']['max_share']:.1f}%|")
    lines.extend(['','上表是每次撤一个组后 T 北向中位的范围。亮端负偏经各类撤组仍在。暗端 B 经撤早扫或夜仍偏负，撤相机组合的控制层可变号，但最大组合占比达 86.1%，移除它也大幅改变了天区与条件。','',
        f"v2.12 确认访次有 {a['geometry']['n']:,} 个 A 光谱身份。下表以各巡天真实天顶投影北分量的逐源中位符号分组，显示首评 B。少于 10 人只给分母。",'',
        '|观测 r|端点|北分量符号|人数|T 中位 N|J 中位 N|不同早扫数|','|---|---|---|---:|---:|---:|---:|'])
    for raw in a['geometry']['rows']:
        d=dict(zip(a['geometry']['columns'],raw))
        if d['variable'] not in ('sn','ln') or d['pool']!='fresh' or not d['B'] or d['r']=='21':
            continue
        end='SDSS r' if d['variable']=='sn' else 'NSC'
        pm='—|—|—' if d['n']<10 else f"{d['T_N']:+.3f}|{d['J_N']:+.3f}|{d['blocks_run']:,}"
        lines.append(f"|{d['r']}|{end}|{d['sign']:+d}|{d['n']:,}|{pm}|")
    lines.extend(['','亮端首评有 DECam g/r/z 气团记录的三档（<1.3、1.3–1.6、≥1.6）父集 T 北向中位为 −0.218、−0.330、−0.396。亮端 B 在早扫正负天顶投影下均约 −0.32。晚期几何几乎只有一种符号，暗端 B 晚期反向支持缺失，而且 control 没有同口径确认访次。已有数据支持选择和条件依赖，不能在独立层分清折射、颜色、早扫与晚期的单独贡献。禁止将这里的 QSO 偏差直接平移给恒星。'])


def opportunities(lines,p,a):
    op=a['raw']['opportunity']
    state=op['state_counts']
    if sum(state.values())!=a['raw']['flow']['n']:
        raise ValueError('opportunity parent')
    lines.extend(['',f"注册位置中 {state['1']:,} 个不在早扫网格，{state['3']:,} 个有早扫但无联合机会，{state['7']:,} 个有联合机会但无多历元机会。另按固定光谱坐标得到的两表共同 {op['all']['common']['both']:,} 人与按正式身份回接的 {p['matched']:,} 人相差 {p['matched']-op['all']['common']['both']:,} 人，原因是外部光谱位置和更严格的网格机会条件共同改变覆盖口径。无配对不能据此细分成无输入、错配或各个质量位造成的损失。",'',
        '|外部 r|T / X 留存 %|T / X 每平方度|B 占机会 %|T 净差|T−X 百分点|有效 / 占用块|','|---|---:|---:|---:|---:|---:|---:|'])
    for tag in ('all','lt21','21','22','23'):
        d=op[tag]['common']
        n=d['n']
        t=d['both']+d['only_T']
        x=d['both']+d['only_X']
        if n!=t+d['only_X']+d['neither']:
            raise ValueError('broken opportunity partition')
        lines.append(f"|{tag}|{100*t/n:.2f} / {100*x/n:.2f}|{d['T_density']:.2f} / {d['X_density']:.2f}|"
                     f"{100*d['B']/n:.2f}|{t-x:+,}|{100*(t-x)/n:+.2f}|{d['eff']:.1f} / {d['blocks']}|")
    def depths(index):
        hist=op['hist']
        row=next(t for t in hist if t[0]>=21.5 and (t[5]+t[index])/t[2]<.5)
        return f"{row[0]:.2f}–{row[1]:.2f}（{100*(row[5]+row[index])/row[2]:.2f}%）"
    lines.extend(['',f'同一外部光谱母集内，21–22 等有小幅净增，22–23 等的 T 留存反而减少 13.13 个百分点。按固定 0.25 等箱，T 和 X 在 {depths(6)}、{depths(7)} 分别首次从更亮的高留存区降至 50% 以下。光谱测光存在跨调查差异，阈值仅描述本机会母集的经验深度。亮端 T 独有数量大，与 X 只取地基行、排除 Gaia 转录有关。','',
        '共同物理身份比较给出两者在相同留存集合上的实际测量差，单扫与多扫、B 和剔除组另列。未对两份原生目录分别按质量择优截到相同留存率，不能推断各自最优留存曲线。不同基线和原生标定可能共同影响结果，X 与 T 共享 SDSS，不能将增益简单归给某一标定步骤。'])


def facts(p,a,north,rev,report):
    r=p['rows']
    lines=['# v2.28 · 光谱共同源复核数字表','',
           '固定 A 的历史光谱身份，按物理 ID 一一回接 Xiao 地基解。E 已含 cos δ，E/N 和原点二维 P68 单位均为 mas/yr。主轴为本项目观测 r，星等箱左闭右开。下表中的 21、22、23、lt21 分别指 21–22、22–23、23–23.5 和亮于 21 等。严格尾部为模长 >20。尾率差为 T 减 Xiao，单位百分点。95% 区间来自共用 J 位置的 RING8 整块重采样。','',
           '|观测 r|A 光谱|共同|Xiao / J / T P68|T 相对 Xiao 改善 % [95%]|尾率差 [95%]|T E / N 中位|',
           '|---|---:|---:|---:|---:|---:|---:|']
    for key,name in [('21_23','21–23'),('21','21–22'),('22','22–23'),('23','23–23.5'),('all','全体含缺 r')]:
        z=r[key]
        u=z['paired']
        stat=u['T_vs_X']
        ci=z['paired_ci']['T_vs_X']
        p68=' / '.join(f"{u[m]['p68']:.3f}" for m in 'XJT')
        lines.append(f"|{name}|{z['all_spec']['n']:,}|{u['n']:,}|{p68}|{stat['p68_gain_pct']:.2f} "
                     f"{bounds(ci['p68_gain_pct'])}|{-stat['tail_drop_pp']:.3f} "
                     f"{bounds([-t for t in ci['tail_drop_pp'][::-1]])}|{vec(u['T']['median'])}|")
    identities(lines,p,a,north,rev)
    lines.extend(['','## 原点、精度与尾部的独立判据','',
                  '同一 RING8 抽样权重同步作用于方法与星等档，E/N × 两档用双侧分位 0.00625 与 0.99375。以下均为共同人群。通过指整个同时区间落在 ±0.30 内，与区间包含零分别报告。','',
                  '|档|方法|有效块 / 占用块|E 95% 同时|N 95% 同时|含零 E/N|容限 E/N|',
                  '|---|---|---:|---:|---:|---:|---:|'])
    def yn(values):
        return ' / '.join('是' if t else '否' for t in values)
    for k in BANDS:
        for name in ('X','J','T'):
            z=r[k]['paired_ci']
            zero=z['zero'][name]
            interval=np.asarray(zero['simultaneous']).T
            lines.append(f"|{k}|{name}|{z['effective']:.1f} / {z['blocks']}|{bounds(interval[0])}|"
                         f"{bounds(interval[1])}|{yn(zero['contains0'])}|{yn(zero['within_03'])}|")
    lines.extend(['','配对 P68 的原单位改善可分解为 Xiao−J 与 J−T。尾部按模长严格大于 20 统计，转出与转入沿 Xiao 至 T 的方向定义。','',
                  '|观测 r|Xiao−J|J−T|Xiao−T|尾部 X / J / T 人数|转出 / 转入|未配上 Xiao 人数|未配上者 T P68|',
                  '|---|---:|---:|---:|---:|---:|---:|---:|'])
    for k in ('21_23','21','22','23','all'):
        row=r[k]['paired']
        diff=row['T_vs_X']
        comp=r[k]['without_X']
        censored=f"{comp['T']['p68']:.3f}" if 'T' in comp else '—'
        tails=' / '.join(f"{row[t]['n20']:,}" for t in 'XJT')
        lines.append(f"|{k}|{row['J_vs_X']['p68_drop']:+.3f}|{row['T_vs_J']['p68_drop']:+.3f}|"
                     f"{diff['p68_drop']:+.3f}|{tails}|{diff['escaped20']:,} / {diff['entered20']:,}|"
                     f"{comp['n']:,}|{censored}|")
    lines.extend(['','逐组撤去只用于敏感性，run 和 night 分别为冻结索引首个早扫与首个晚期曝光所属夜。它们不能移去其他场中复用的全部测量。','',
                  '|21–23 撤组键|组数|最大份额|P68 改善 % 范围|T−X 尾差范围|',
                  '|---|---:|---:|---:|---:|'])
    for name,drop in r['21_23']['delete'].items():
        if 'gain_pct' not in drop:
            continue
        lines.append(f"|{name}|{drop['blocks']:,}|{100*drop['max_share']:.2f}%|"
                     f"{bounds(drop['gain_pct'])}|{bounds(drop['tail_delta_pp'])}|")
    lines.extend(['','## 相同成员和空间尺度','',
                  '|档|子集|共同数|Xiao P68|T P68|改善 %|T E / N 中位|T 68% / 95% 椭圆覆盖|',
                  '|---|---|---:|---:|---:|---:|---:|---:|'])
    for k in BANDS:
        d=r[k]
        for lab in ('pointlike','first_point','single','multi','supported','partial','no_local',
                    'B','lost_B','good_multi','long_good_multi','two','n5'):
            v=d['paired_B'] if lab=='B' else d['paired_subsets'][lab]
            if v['n']<10:
                continue
            cov=v['T']['coverage']
            lines.append(f"|{k}|{lab}|{v['n']:,}|{v['X']['p68']:.3f}|{v['T']['p68']:.3f}|"
                         f"{v['T_vs_X']['p68_gain_pct']:.2f}|{vec(v['T']['median'])}|"
                         f"{100*cov['ellipse68']:.2f}% / {100*cov['ellipse95']:.2f}%|")
    lines.extend(['','first_point 是 v2.27 首次评分点源中的共同身份，现为复验层。B 由历史 J 七位选择决定，不能把筛选前后的差解释成校准改善。下列空间 RMS 采用同一批每格至少 10 人的双轴中位向量，含有限样本涨落。','',
                  '|档|RING|格|人数|Xiao / J / T 等格 RMS|Xiao / J / T 人数加权 RMS|',
                  '|---|---:|---:|---:|---:|---:|'])
    for k in BANDS:
        for h in ('16','32','64'):
            m=r[k]['map_paired'][h]
            for_key=lambda key:' / '.join(f'{m[method][key]:.3f}' for method in 'XJT')
            lines.append(f"|{k}|{h}|{m['cells']:,}|{m['n']:,}|{for_key('equal_rms')}|{for_key('source_rms')}|")
    precision_context(lines,p)
    lines.extend(['','## 北向与选择','',
                  '以下用全部首评或控制点源。平衡采用 RING8、半等、g−i、单/多扫、15 年、夜数与相机及点源标签的交集。各格以入选与未入选合计人数配权。支持小或极端权重明显的比较仅作描述。此处为粗配平。下文进一步匹配红移、形态和具体观测组。','',
                  '|样本|父集数|B 数|T 父集 N|T B N|共同支持率|配平后 B / 非 B 的 T N|有效人数 B / 非 B|',
                  '|---|---:|---:|---:|---:|---:|---:|---:|'])
    for name,d in rdict(p['north']):
        m=d['balance']['all']
        b,o=m['B'],m['other']
        med=eff='—'
        if 'T' in b and 'T' in o:
            med=f"{b['T']['median'][1]:+.3f} / {o['T']['median'][1]:+.3f}"
            eff=f"{b['effective']:.1f} / {o['effective']:.1f}"
        lines.append(f"|{name}|{d['n']:,}|{d['n_B']:,}|{d['parent']['all_spec']['T']['median'][1]:+.3f}|"
                     f"{d['bits']['sigma10']['cumulative']['all_spec']['T']['median'][1]:+.3f}|"
                     f"{100*m['supported']/m['n']:.2f}%|{med}|{eff}|")
    account_north(lines,p,a,north)
    op=a['raw']['opportunity']
    lines.extend(['','## 同机会统计','',
        f"光谱母集按外部位置落入早扫和联合多历元机会掩膜，网格 0.05°，中心近似面积 {op['scan_multi_deg2']:.3f} deg²。"
        '按光谱配套参考 r 分层，跨调查口径不同。没有签名配对不代表原始成像没有目标。','',
        '|外部 r|机会数|两者|仅 T|仅 Xiao|均无|T−Xiao 比例差 95%（百分点）|',
        '|---|---:|---:|---:|---:|---:|---:|'])
    for lab in ['all','lt21','21','22','23','unknown']:
        z=op[lab]['common']
        ci=bounds([100*t for t in z['rate95']['T_minus_X']]) if 'rate95'in z else '—'
        lines.append(f"|{lab}|{z['n']:,}|{z['both']:,}|{z['only_T']:,}|{z['only_X']:,}|{z['neither']:,}|{ci}|")
    opportunities(lines,p,a)
    plot=a['raw']['plotdata']
    opportunity_hist=np.asarray(op['hist'])
    if not np.array_equal(opportunity_hist[:,2],opportunity_hist[:,5:9].sum(1)):
        raise ValueError("opportunity histogram")
    mapcount=[r[k]['map_paired']['32']['n'] for k in BANDS]
    lines.extend(['','### 图件读法','',
       'X 为 Xiao2025 地基值，J 为 v2.12，T 为 v2.27 W0/repeat，保留星系参考系原点。各图每箱人数、占用块数和权重有效块数在图件分母表内。有效块数采用 1/Σp²，p 为占比。跨块共享测量可能造成额外相关。','',
       f"- [02](../figures/v228/02_qso_opportunity.pdf) 在 16–23.5 等 {int(opportunity_hist[:,2].sum()):,} 个光谱机会中，用外部参考星等观察两表共同、各自独有及未配对人数，比例图仅显示至少 30 个光谱机会的箱。星等不明者仅计入统计表。",
       '- [03](../figures/v228/03_qso_precision.pdf) 在每个 0.5 等、单扫或多扫的同一批共同对象上比较原点 P68、严格尾率和相对 Xiao 的降幅。每箱至少 100 人。尾率纵轴在 0.2% 内线性、以外对数。',
       f"- [04a](../figures/v228/04a_qso_zeropoint.pdf) 为两档共同源两轴零点，实际显示 {mapcount[0]:,} / {mapcount[1]:,} 人，RING32 每格至少 10 人，±4 色限外点保留。[04b](../figures/v228/04b_qso_colour.pdf) 为观测 21–23 等 {plot['density_gi']['n']:,} 个有颜色的共同源，T 的二维密度仅显示计数至少 10 的格。红三角与竖线为每箱至少 30 人的中位与 ±NMAD，含纵轴范围外数据。[04c](../figures/v228/04c_qso_selection.pdf) 比较共同源全 A 和其中的 B，半等箱至少 100 人，阴影为 ±0.30 的参考带，未表示区间。",
       '- [05b](../figures/v228/05b_field_noise.pdf) 上排固定每档至少 20 个共同源的来源块，下排固定至少 100 个的来源块。各自按稳定身份哈希取 5、10、20 或继续取 50、100 个。三条目录曲线为各场等权均值的原点二维 RMS。T split 为同场两半均值差乘 √[h(n−h)]/n。差异含场内异质性，不能直接解释成星团系统误差。',
       '- 配套区间、光谱角色、缺失星等和完整统计分母见 [分层表](../results/summary/v228/paired_long.csv)、[同源重采样](../results/summary/v228/paired_main.json)、[独立核验](../results/summary/v228/paired_audit.json) 与 [图件分母](../results/summary/v228/paired_figures.json)。'])
    report.write_text('\n'.join(lines)+'\n',encoding='utf-8')


def rdict(d):
    return [(k,d[k]) for k in ('fresh_bright','control_bright','fresh_faint','control_faint')]


def draw(root):
    data=root/'results/summary/v228'
    out=root/'figures/v228'
    reports=root/'reports'
    out.mkdir(parents=True,exist_ok=True)
    reports.mkdir(parents=True,exist_ok=True)
    main=data/'paired_main.json'
    audit=data/'paired_audit.json'
    extra=data/'north.json'
    reverse=data/'census/reverse.json'
    p,a,north,rev=(json.loads(path.read_text()) for path in (main,audit,extra,reverse))
    if (north['release']!=RELEASE or north['qso_sha']!=p['qso_sha256'] or
        north['paired']!=p['script_sha256'] or a['hashes']['current']!=p['qso_sha256'] or
        any(north['inputs'][k]!=a['hashes'][k] for k in ['nominal','old','spectra'])):
        raise RuntimeError('paired roster/checks mismatch')
    if p['pilot'] or not p['expanded'] or p['release']!=RELEASE or p['matched']!=p['rows']['all']['paired']['n']:
        raise RuntimeError('need full audited signed A')
    if a['core']['n']!=p['n'] or a['pairs']!=sha(main):
        raise RuntimeError('input changed after independent check')
    if p['rows']['21_23']['paired']['n']!=1346759:
        raise RuntimeError('changed parent')
    with plt.rc_context(STYLE):
        raw=a['raw']
        g=raw['plotdata']
        m=dict(signatures={q.name:sha(q) for q in (main,audit,extra,reverse)},release=RELEASE,
               method='Xiao ground PM, J and signed T/W0/repeat, zero extra shifts. HEALPix RING8 effective blocks by counts unless field origins indicated.',
               fig02=depth(raw['opportunity'],out),fig03=precision(g,out),
               fig04a=zeropoint(p['rows'],out),fig04b=distribution(g['density_gi'],out),
               fig04c=north_plot(g,out),fig05b=fields(p['rows'],out))
    m['long_rows']=long_table(p,data/'paired_long.csv')
    m['table_sha']=sha(data/'paired_long.csv')
    m['plot_script_sha']=sha(Path(__file__))
    m['figures_sha']={file.name:sha(file) for stem in ('02_qso_opportunity','03_qso_precision','04a_qso_zeropoint','04b_qso_colour','04c_qso_selection','05b_field_noise') for file in [out/(stem+'.png'),out/(stem+'.pdf')]}
    (data/'paired_figures.json').write_text(json.dumps(m,indent=2,allow_nan=False)+'\n')
    facts(p,a,north,rev,reports/'v228_qso_facts.md')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=Path('.'))
    draw(parser.parse_args().root)
