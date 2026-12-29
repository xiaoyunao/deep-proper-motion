"""Six science plates from public aggregates. No source-level data or estimator changes."""
import os,sys,json
from pathlib import Path
os.environ['SOURCE_DATE_EPOCH']='1798329600'
from deep_pm.paper_figures_v25 import plt,np,STYLE,save
root=Path('results/summary')
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('figures/v225')
out.mkdir(parents=True,exist_ok=True)
def read(k):return json.loads((root/('v225_'+k+'.json')).read_text())
q=read('selection')
e=read('evaluate')
b=read('bands')
c=read('cluster')
fields=read('fields')
ctrl=json.loads((root/'v224_cluster_controls.json').read_text())
plt.rcParams.update(STYLE)
col=['#202b3c','#c54929','#007e78','#5759b5','#9c5979']
unit=r'mas yr$^{-1}$'
axnames=[r'$\mu_{\alpha *}$',r'$\mu_\delta$']
def grid(n,m,h):
    fig,aa=plt.subplots(n,m,figsize=(7.15,h),squeeze=False,layout='constrained')
    for a in aa.flat:
        a.tick_params(which='both',right=True,top=True,labelsize=8)
        a.axhline(0,color='0.65',ls=':',lw=.75,zorder=-1)
    return fig,aa
def lines(a,x,y,i,name,err=None):
    a.errorbar(x,y,yerr=err,color=col[i],lw=1.1,elinewidth=.7,capsize=1.4,marker='os^Dv'[i],ms=3.4,
        label=name,mfc='white' if i in (1,3) else col[i],ls=['-','--','-.','-',':'][i])
def legend(a,n=2):a.legend(frameon=False,ncol=n,handletextpad=.45,columnspacing=.8,fontsize=8)
fig,aa=grid(2,3,4.1)
for d,(a,u,h) in enumerate(aa):
    for i,(k,n) in enumerate([('wide','Parent'),('hq','Selected')]):
        r=[(x+.25,y) for x,y in q['half'][k] if 20<=x<23 and y['n']>=10]
        lines(a,[x for x,y in r],[y['med'][d] for x,y in r],i,n)
        lines(u,range(1,6),[y['s'][0][d] for y in q['folds'][k]],i,n)
    for i,k in enumerate(['cumulative','withdraw']):
        lines(h,range(7),[v[k]['s'][0][d] for v in q['cuts'].values()],i,['Add','Omit'][i])
    common=q['balance'][4]
    h.scatter([7],[common['matched'][0][d]],marker='D',s=18,c=col[2],zorder=4)
    h.scatter([7],[common['hq']['s'][0][d]],marker='s',s=18,c=col[3],zorder=4)
    h.set_xticks(range(8),['r','SD','PS','iso','ref','span','err','pair'],rotation=40)
    if not d:a.set_title('22–23: 72,399 / 8,097',fontsize=9)
    if not d:h.set_title('Pair: 6,568 / 3,027',fontsize=9)
    a.set_ylabel(axnames[d]+' ('+unit+')')
    u.set_ylabel('Slope ('+unit+' mag$^{-1}$)')
    u.set_xticks(range(1,6))
    a.set_xlabel('Observed r (mag)')
    u.set_xlabel('Sky sector')
    h.set_xlabel('Selection step')
    if not d:legend(a);legend(h)
save(fig,out,'01_selection')
fig,aa=grid(2,3,4.35)
order=['raw','C0','net','pointK','L','A','C','D']
for d,(a,t,h) in enumerate(aa):
    for i,k in enumerate(['validate/21','validate/22']):
        lines(a,range(8),[e[k][l]['med'][d] for l in order],i,['21–22','22–23'][i])
    lines(t,range(8),[e['gaia/total'][l]['med'][d] for l in order],2,'Bright stars')
    for i,k in enumerate(['Bright','Faint']):
        lines(h,range(8),[c['all']['matched1'][l][i][d]+[5.336,.809][d] for l in order],i,k)
    for x in [a,t,h]:
        x.set_xticks(range(8),['Raw','C0','Net','k','L','J','C','D'],rotation=40)
        if not d:legend(x)
    a.set_ylabel(axnames[d]+' residual ('+unit+')')
for a,x in zip(aa[0],['Held QSO','Gaia DR3','NGC 5466']):a.set_title(x,fontsize=10)
save(fig,out,'02_replay')
fig,aa=grid(2,2,4.9)
for ax,band in zip(aa.flat,'griz'):
    rows=[x for x in b['bands']['validate/DECam/'+band] if 19<=x[0]<23 and x[1]>=10]
    for i,name in enumerate(['J east','J north','M1 east','M1 north']):
        lines(ax,[x[0]+.25+(i-1.5)*.04 for x in rows],[x[5][i] for x in rows],i,name,[x[6][i] for x in rows])
    ax.axvline(20.5,ls=':',lw=.7,color='0.35')
    n=read('project')['slices'][str(('validate',22.0))][band]['n']
    ax.set_title('DECam '+band+' − SDSS r     '+str(n)+'/333',fontsize=10)
    ax.set_xlabel('Observed r (mag)')
    ax.set_ylabel('Relative displacement (mas)')
legend(aa[0,0])
save(fig,out,'03_bands')
fig,aa=grid(2,2,4.75)
for d,axes in enumerate(aa):
    for a,label in zip(axes,['along','across']):
        for i,(kind,colid,name) in enumerate([('gaia',3,'Gaia residual'),('held',3,'Held galaxies'),('gaia',4,'T10 prediction'),('gaia',7,'After S')]):
            r=b['scan'][kind+'/'+label]
            lines(a,[x[0] for x in r],[x[colid][d] for x in r],i,name)
        a.set_xlabel(label.capitalize()+' scan (group SD)')
        a.set_ylabel(['East','North'][d]+' position (mas)')
legend(aa[0,0])
save(fig,out,'04_scan')
fig,aa=grid(2,2,5)
kk=['validate/21','validate/22','gaia/total','HLC/22','GPS1+/22']
for a,metric,name in zip(aa.flat,['p68','tail','rms','N'],['P68 change (%)','Tail change (percentage points)','Spatial RMS change (%)','North median ('+unit+')']):
    for i,m in enumerate('ABCD'):
        def delta(x):
            if metric=='N':return x[m]['med'][1]
            if metric=='tail':return 100*(x[m][metric]-x['A'][metric])
            if metric=='rms' and x[m]['cells']<5:return np.nan
            return 100*(x[m][metric]/x['A'][metric]-1)
        a.plot(np.arange(5)+(i-1.5)*.13,[delta(e[k]) for k in kk],color=col[i],marker='os^D'[i],ls='none',ms=4,label=m)
    a.set_xticks(range(5),['Q21','Q22','Gaia','HLC22','GPS22'])
    a.set_ylabel(name)
aa[0,0].legend(frameon=False,ncol=2,loc='lower right',fontsize=8)
save(fig,out,'05_transfer')
fig,aa=grid(3,2,7.4)
z=c['all']['matched1']
for d,a in enumerate(aa[0]):
    for i,k in enumerate(['Bright','Faint']):
        a.errorbar(np.arange(4)+.12*(2*i-1),[z[l][i][d] for l in 'ABCD'],yerr=[z[l+'total'][i][d] for l in 'ABCD'],
          color=col[i],fmt='os'[i],ms=4,capsize=2,label=k)
    a.set_xticks(range(4),list('ABCD'))
    a.set_ylabel(axnames[d]+' ('+unit+')')
    a.axhline([-5.336,-.809][d],ls='--',lw=.8,color=col[2])
    if d==0:a.set_ylim(-8.8,-4.9)
legend(aa[0,0])
a,h=aa[1]
for i,label in enumerate(['inner','outer']):
    u=ctrl['prediction'][label]['projected']
    a.plot(np.arange(2)+.08*(2*i-1),u['mean'],marker='os'[i],ls='none',color=col[i],label=['Near','Far'][i])
a.set_xticks([0,1],['East','North'])
a.set_xlim(-.4,1.4)
a.set_ylabel('Predicted residual ('+unit+')')
legend(a)
q=next(x for x in fields if x['radius']==.21 and x['minimum']==20)
for i,x in enumerate(['rms','half']):
    vals=[q['sample'][str(t)]['J'][x] for t in [5,10,20]]
    y=np.array([z['point'][2] for z in vals])
    lines(h,[5,10,20],y,i,['Field mean','Split halves'][i],np.array([y-[z['lo'][2] for z in vals],[z['hi'][2] for z in vals]-y]))
h.set_xticks([5,10,20])
h.set_xlabel('Objects per fixed field')
h.set_ylabel('Vector RMS ('+unit+')')
legend(h)
a,h=aa[2]
a.errorbar(range(4),[z[l][2][1] for l in 'ABCD'],yerr=[z[l+'total'][2][1] for l in 'ABCD'],color=col[2],fmt='o',ms=4,capsize=2)
a.axhline(.5,ls='--',lw=.8,color=col[1])
a.set_xticks(range(4),list('ABCD'))
a.set_ylabel('Faint − bright, N ('+unit+')')
gg=read('audit')['observing_groups']
for i,name in enumerate(['Bright','Faint']):
    h.plot(np.arange(25)+.13*(2*i-1),[u['projection']['matched1'][i][0] for u in gg],marker='os'[i],ls='none',ms=3,color=col[i],label=name)
h.axvline(5.5,ls=':',color='0.4')
h.set_xticks([1,5,9,14,19,24],['S2','S6','N4','N9','N14','N19'])
h.set_ylabel('East projection ('+unit+')')
legend(h)
save(fig,out,'06_cluster')
