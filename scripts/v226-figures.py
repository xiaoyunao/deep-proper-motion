"""Rebuild all five plates from public grouped observations alone."""
from pathlib import Path
import json,os,sys
os.environ['SOURCE_DATE_EPOCH']='1798502400'
from deep_pm.paper_figures_v25 import STYLE,save,sky,plt,np,hp,TwoSlopeNorm
from matplotlib.patches import Ellipse
from scipy.stats import gaussian_kde
out=Path(sys.argv[1] if len(sys.argv)>1 else 'figures/v226')
out.mkdir(parents=True,exist_ok=True)
def read(k):return json.loads(Path('results/summary/v226_'+k+'.json').read_text())
plt.rcParams.update(STYLE)
plt.rcParams.update({'legend.frameon':False,'legend.fontsize':8,'axes.titlesize':10,'axes.labelsize':9})
unit=r'mas yr$^{-1}$'
names=[r'$\mu_{\alpha *}$',r'$\mu_{\delta}$']
col=['#263e65','#b04921','#008476','#7f4c96','#b77813']
def panels(r,c,h):
    fig,ax=plt.subplots(r,c,figsize=(7.25,h),squeeze=False,layout='constrained')
    for a in ax.flat:a.tick_params(top=True,right=True,labelsize=8)
    return fig,ax
def line(a,x,y,k,name,err=None):
    a.errorbar(x,y,yerr=err,capsize=1.7,elinewidth=.7,color=col[k],lw=1.1,ls=['-','--','-.',':','-'][k],
        marker='os^Dv'[k],ms=3.5,mfc='white' if k%2 else col[k],label=name)
def zero(a):a.axhline(0,c='.45',ls=':',lw=.75,zorder=-1)
def note(a,t):a.text(.04,.95,t,ha='left',va='top',transform=a.transAxes,fontsize=8)
stars=read('stars')
diagnostics=read('diagnostics')
test=read('test')
scores=test['summary']
space=read('spatial')['summary']
rep=read('repeat')
cl=read('cluster')
X=np.arange(21.25,23,.5)
fig,ax=panels(2,3,5.1)
for i,(name,values) in enumerate([
   ('Gaia DR3',stars['Gaia']['field']['map']),
   ('QSO, 21–23',sum((diagnostics['field']['groups']['test/'+str(k)]['map'] for k in (21,22)),[])),
   ('Held galaxies',stars['held']['field']['map'])]):
    f=np.array(values)
    x,y=f[:,:2],f[:,2:4]
    a,b=ax[:,i]
    good=np.linalg.norm(y,axis=1)<np.linalg.norm(x,axis=1)
    size=max(1,np.ceil(np.percentile(abs(f[:,:4]),98.5)))
    for d in (a,b):
        d.set(xlim=(-size,size),ylim=(-size,size),aspect=1)
        d.axvline(0,color='.7',ls=':',lw=.6);zero(d)
    for d,q,k in [(a,x,0),(b,y,1)]:
        d.scatter(*q.T,c=np.where(good,col[2],col[1]),s=8 if len(x)<80 else 3,alpha=.75,edgecolors='none')
        points=np.linspace(-size,size,81)
        xx,yy=np.meshgrid(points,points)
        dens=gaussian_kde(q.T)(np.stack([xx.ravel(),yy.ravel()])).reshape(xx.shape)
        d.contour(xx,yy,dens,levels=np.max(dens)*np.array([.15,.5,.85]),colors=col[0],linewidths=.67)
        d.plot(*q.mean(0),marker='+',c='black',ms=8)
        note(d,('J' if k==0 else 'T')+'   RMS %.2f'%np.sqrt((q*q).sum(1).mean()))
    a.set_title(f"{name}  ·  {len(x):,} bins")
    b.set_xlabel(names[0]+' ('+unit+')')
    b.text(.04,.045,'Centred %.2f'%np.sqrt(((y-y.mean(0))**2).sum(1).mean()),fontsize=8,transform=b.transAxes)
    if i==0:
        for d in (a,b):d.set_ylabel(names[1]+' ('+unit+')')
fig.legend(handles=[plt.Line2D([],[],color=c,marker='o',ls='',ms=4,label=s) for c,s in [(col[2],'Smaller field residual with T'),(col[1],'Larger / unchanged')]],
           loc='outside lower center',ncol=2)
save(fig,out,'01_fields')

fig,ax=panels(2,2,5)
for a,method,title in zip(ax.flat[:3],['run','night','both'],['SDSS run held out','NSC site-night held out','Disjoint halves']):
    for k,path in enumerate(['baseline','candidate']):
        data=rep[path+'/star']
        u=sorted((float(key.split('/')[0]),v) for key,v in data.items() if key.endswith('/'+method))
        line(a,[x+.25 for x,v in u],[v['p68'] for x,v in u],k,['W0','W1'][k])
        if not k:note(a,title+'\n'+str(sum(v.get('stars',v.get('sources',0)) for x,v in u))+' stars')
    a.set(ylabel=r'$P_{68}$ ('+('mas' if method!='both' else unit)+')',xlabel='Observed r (mag)')
    a.set_ylim(0,a.get_ylim()[1]*1.3)
    a.legend(loc='lower right')
a=ax[1,1]
t=diagnostics['repeats']['split']
for i,(key,tag) in enumerate([('one','One of many'),('all','All runs'),('real','Actual single')]):
    row=[]
    for x in X:
        v=t[f'test/{x-.25}/single']
        if key!='real':row.append(v[key])
        else:row.append(diagnostics['field']['budget'][f'test/{int(x)}/True']['stats']['p68'])
    line(a,X if i<2 else [21.5,22.5],row if i<2 else row[::2],i,tag)
a.legend(loc='upper left')
a.set(xlabel='Observed r (mag)',ylabel=r'QSO $P_{68}$ ('+unit+')',ylim=(0,max(a.get_ylim()[1]*1.5,1)))
save(fig,out,'02_repeats')

def observe(tag='test',key='point'):
    return [scores[f'{tag}/half{r-.25}/{key}'] for r in X]
q=observe()
old=[read('precision')['test'][str(h-.25)] for h in X]
fig,ax=panels(2,3,4.55)
for i in range(2):
    a,b,c=ax[i]
    for k,(label,path,key) in enumerate([('J','J','nmad'),('T','T','nmad'),('Reported','T','sigma')]):
        line(a,X,[v[path][key][i] for v in q],k,label)
    line(a,X,[r['before'][i] for r in old],3,'Original error')
    a.set_ylabel(names[i]+' ('+unit+')')
    a.legend(fontsize=7)
    a.set_ylim(0,11)
    for k,t in enumerate(['cov1','cov2']):
        line(b,X,[v['T'][t][i]*100 for v in q],k,['1σ','2σ'][k])
        b.axhline([68.27,95.45][k],ls=':',color=col[k],lw=.7)
    line(b,X,[100*r['one'][i] for r in old],2,'Original 1σ')
    b.set(ylim=(20,102),ylabel='Coverage (%)')
    b.legend(ncol=2,loc='lower left',fontsize=7)
for k,t in enumerate(['J','T']):
    line(ax[0,2],X,[v[t]['over20']*100 for v in q],k,t)
ax[0,2].legend()
ax[0,2].set_ylabel(r'$|\mu|>20$ fraction (%)')
line(ax[1,2],X,[r['T']['rho']*1e4 for r in q],2,'T')
ax[1,2].set_ylabel(r'Median $\rho_{E,N}\times 10^4$')
zero(ax[1,2])
for a in ax[-1]:a.set_xlabel('Observed r (mag)')
ax[0,0].set_title('NMAD and median error')
ax[0,1].set_title(f"{sum(r['n'] for r in q):,} test QSOs")
ax[0,2].set_title('Absolute tail')
save(fig,out,'03_uncertainty')

fig=plt.figure(figsize=(7.3,9.4),layout='constrained')
grid=fig.add_gridspec(4,2,height_ratios=[1.12,.95,1,1])
for i in range(2):
    a=fig.add_subplot(grid[0,i])
    a.axhspan(-.3,.3,color='.94')
    for k,(tag,layer,variant,s) in enumerate([('control','point','T','Control'),('test','point','T','Test'),
                                             ('test','point','minus','Test − z'),('test','recommended','T','Selected test')]):
        series=observe(tag,layer)
        line(a,X,[u[variant]['median'][i] for u in series],k,s+'  '+format(sum(u['n'] for u in series),','))
    zero(a)
    a.legend(ncol=2,loc='lower left',fontsize=7)
    a.set(xlabel='Observed r (mag)',ylabel=names[i]+' ('+unit+')')
    lo,hi=a.get_ylim()
    a.set_ylim(lo-.45*(hi-lo),hi)
    b=fig.add_subplot(grid[1,i])
    b.axhspan(-.3,.3,color='.94')
    for j,path in enumerate(['T','minus']):
        p=[test['interval'][str(k)]['simultaneous' if j==0 else 'shifted'] for k in [21,22]]
        y=np.array([scores[f'test/{k}/point'][path]['median'][i] for k in [21,22]])
        line(b,np.array([21.5,22.5])+(j-.5)*.08,y,j+1,['Test','Test − z'][j],abs(np.array(p)[:,:,i].T-y))
    zero(b)
    b.set(xlim=(21.,23.),ylabel=names[i]+' ('+unit+')',xlabel='Observed r (mag)')
    b.legend(ncol=2,loc='upper right',fontsize=7)
    b.set_ylim(-1.,1.)
    for j,k in enumerate([21,22]):
        a=fig.add_subplot(grid[j+2,i],projection='aitoff')
        pix=np.array(space[f'test/{k}']['values'])
        ra,dec=hp.pix2ang(32,pix[:,0].astype(int),lonlat=True)
        h=sky(a,ra,dec,pix[:,3+i],TwoSlopeNorm(0,-4,4),'RdBu_r',size=3.7,paper_labels=True)
        assert int(pix[:,-2].sum())==space[f'test/{k}']['primary']['n']
        a.set_title(f'{k} ≤ r < {k+1}   ·   {len(pix):,} cells   ·   {int(pix[:,-2].sum()):,} QSOs',fontsize=8)
        bar=fig.colorbar(h,ax=a,location='bottom',pad=.065,fraction=.055,aspect=36,shrink=.82,extend='both')
        bar.set_label(names[i]+' ('+unit+')')
save(fig,out,'04_zero')

fig,ax=panels(2,2,5.35)
for u in ax[0]:zero(u)
for i,a in enumerate(ax[0]):
    for k,key in enumerate(['matched1','background1']):
        y=np.array(cl[key]['motion'])[:,i]
        err=np.array(cl[key]['conditional']['se'])[:,i]
        d=y-np.array([cl['reference'][i]]*2+[0])
        a.errorbar(np.arange(3)+(k-.5)*.15,d,yerr=err,fmt='os'[k],color=col[k],capsize=3,ms=4,
            label=['Stratum matched','Background subtracted'][k])
    a.set_xticks([0,1,2],['Bright','Faint','Faint − bright'])
    a.set(xlim=(-.45,2.45),ylabel=names[i]+' residual ('+unit+')')
    a.set_title('NGC 5466  ·  819 + 701 stars')
    a.legend(fontsize=7,loc='upper left')
    lo,hi=a.get_ylim()
    a.set_ylim(lo,hi+.32*(hi-lo))
for j,k in enumerate([21,22]):
    a=ax[1,j]
    for i,tag in enumerate(['test','stars']):
        d=diagnostics['field']['groups'][f'{tag}/{k}']['fields']
        x=[n for n in [5,10,20] if str((n,20)) in d]
        if len(x)<2:continue
        for v in (['rms','split'] if i==0 else ['split']):
            y=[d[str((n,20))][v] for n in x]
            fields=d[str((5,20))]['nfield']
            line(a,x,y,0 if v=='rms' else i+1,('QSO' if not i else 'Star')+f' {v} ({fields})')
    a.set_title(f'{k} ≤ r < {k+1}')
    a.set(xlabel='Members per field',ylabel='Field RMS ('+unit+')',xticks=[5,10,20])
    a.set_ylim(0,max(a.get_ylim()[1]*1.35,1))
    a.legend(fontsize=7)
save(fig,out,'05_groups')
