"""Local rendering from aggregate, public v2.14 summaries."""
from pathlib import Path
from .paper_figures_v25 import np,plt,STYLE,save,sky,read,bar
from matplotlib.colors import TwoSlopeNorm
from matplotlib import patheffects
from .stellar_model_v213 import basis
S=Path('results/summary')
D=Path('figures/v214')
def load(k):return read(S/f'v214_{k}.json')
order=['APO/r','DECam/u','DECam/g','DECam/r','DECam/i','DECam/z','DECam/Y','DECam/VR','90Prime/g','90Prime/r','Mosaic3/z']
colors=['#888888','#212121','#5794bc','#9274b2','#17795e','#b97715','#b3283d']
def field_sky(ax,*args,**kwargs):
    pts=sky(ax,*args,label_lat=.95,**kwargs)
    # Stripe 82 lies exactly on the conventional RA labels.
    ax.tick_params(axis='x',labelbottom=False)
    for x in np.arange(-150,151,30):
        ax.text(np.deg2rad(x),np.deg2rad(-22),str((270-x)%360),fontsize=6.8,ha='center',va='center',
                path_effects=[patheffects.withStroke(linewidth=2,foreground='white')])
    return pts
def response():
    model=load('terms')['terms']
    hist=load('science')['hist']
    fig,axs=plt.subplots(4,3,figsize=(8.5,8.7))
    for k,ax in zip(order,axs.flat):
        a=model[k];s=a['point'] or a['tests'][0]['s']
        col=s['colour']
        ax.axhline(0,c='.8',lw=.75)
        for tr in a['tests']:
            t=tr['s']
            if t['colour']!=col:continue
            x=np.linspace(*t['domain'],151)
            b=basis(x,t)
            ax.plot(x,b@t['coef'][:b.shape[1]],color='.55',lw=.7,ls={'linear':'-','spline':'-.','hinge':'--','saturate':':'}[t['form']])
        for i,t in enumerate([s,a['galaxy']]):
            if t is None or t['colour']!=col:continue
            x=np.linspace(*t['domain'],200)
            b=basis(x,t)
            n=b.shape[1]
            y=b@t['coef'][:n]
            sigma=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',b,np.array(t['cov'])[:n,:n],b)))
            clr=['#17679a','#bf4627'][i]
            name=k+('_point' if i==0 else '_galaxy')
            if name in hist:
                z,h,count=hist[name]
                ax.stairs(.13*np.array(h)/max(h),z,transform=ax.get_xaxis_transform(),color=clr,alpha=.35,lw=.7)
            ax.fill_between(x,y-1.96*sigma,y+1.96*sigma,color=clr,alpha=.16)
            ax.plot(x,y,color=clr,lw=1.35,ls='-' if any(t.get('use',[False])[:n]) and (i or a['point']) else '--')
            ax.plot(t['pivot'],0,marker='o',ms=3,color=clr)
            if 'knots' in t:
                ax.plot(t['knots'],[.04+.05*i]*3,transform=ax.get_xaxis_transform(),marker='|',ls='',color=clr)
        ax.set_title(k+(' (trial)' if not a['point'] else '')+'    '+col[0]+' − '+col[1],fontsize=10)
        if ax in axs[:,0]:ax.set_ylabel('DCR / tan z  (mas)')
    ax=axs.flat[-1]
    ax.axis('off')
    for c,l,txt in [('#17679a','-','Stellar response'),('#bf4627','-','Galaxy response'),('.4','--','Not enabled'),('.55',':','Alternative shapes')]:
        ax.plot([],[],c=c,ls=l,label=txt)
    ax.legend(frameon=False,loc='center left')
    fig.supxlabel('Observed colour (mag)',fontsize=10,y=.015)
    fig.tight_layout(rect=(0,.035,1,1))
    save(fig,D,'01_response')
def mechanism():
    r=load('replay')
    fig=plt.figure(figsize=(8.5,6.3))
    a=fig.add_gridspec(2,2,hspace=.36,wspace=.28)
    for i,k in enumerate(['test','QSO']):
        v=r['transfer'][k]['AG']
        h=np.asarray(v['sky'],float)
        ax=fig.add_subplot(a[0,i],projection='aitoff')
        ax.set_title(['Gaia DR3','Spectroscopic QSO'][i]+r'   $A-G$,  $N=$'+str(v['actual']['n']),fontsize=10,pad=15)
        p=field_sky(ax,h[:,0],h[:,1],h[:,3],TwoSlopeNorm(0,-3,3),'RdBu_r',size=10,paper_labels=True)
        bar(fig,p,ax,r'$\Delta\mu_\delta$  (mas yr$^{-1}$)','both')
        ax=fig.add_subplot(a[1,i])
        lim=np.nanmax(abs(h[:,[3,5]]))*1.08
        ax.plot([-lim,lim],[-lim,lim],'--',color='.6',lw=.8)
        q=ax.scatter(h[:,5],h[:,3],s=13,c=h[:,6],cmap='viridis',vmin=5,vmax=20)
        ax.set(xlabel='Predicted north shift (mas yr$^{-1}$)',ylabel='Refitted north shift (mas yr$^{-1}$)')
        ax.text(.04,.89,'Grouped by sky origin',transform=ax.transAxes)
        fig.colorbar(q,ax=ax,shrink=.78,label='Baseline (yr)')
    save(fig,D,'04_origin')
def group_motion():
    t=load('support')['contrast']
    fig=plt.figure(figsize=(8.7,7.1))
    a=fig.add_gridspec(2,2,hspace=.3,wspace=.36)
    v=np.array([q[2][1] for q in t['cell']],float)
    for i,title in enumerate(['A − G','H − G']):
        ax=fig.add_subplot(a[0,i],projection='aitoff')
        im=field_sky(ax,v[:,6],v[:,7],v[:,2*i+1],TwoSlopeNorm(0,-20,20),'RdBu_r',size=18,paper_labels=True)
        ax.set_title(title+'   |   Group shift',pad=14)
        bar(fig,im,ax,'North shift (mas)','both')
    d=np.array([q[2] for q in t['season']],float)
    year=np.array([q[0] for q in t['season']],float)
    ax=fig.add_subplot(a[1,0])
    ax.axhline(0,c='.65',ls='--',lw=.7)
    for j,m,c in [(1,'A − G',colors[5]),(3,'H − G',colors[6])]:
        ax.fill_between(year,d[:,0,j],d[:,2,j],color=c,alpha=.14)
        ax.plot(year,d[:,1,j],'o-',c=c,label=m,ms=3)
    ax.set(xlabel='Observation year',ylabel='North shift (mas)')
    ax.legend(frameon=False)
    ax=fig.add_subplot(a[1,1])
    p=ax.scatter(v[:,1],v[:,3],c=v[:,4],cmap='viridis',vmin=0,vmax=1,s=14)
    lim=np.nanmax(abs(v[:,[1,3]]))*1.06
    ax.plot([-lim,lim],[-lim,lim],'--',color='.6',lw=.7)
    ax.set(xlabel='A − G north (mas)',ylabel='H − G north (mas)')
    fig.colorbar(p,ax=ax,label='Stellar precision fraction',shrink=.85)
    save(fig,D,'04_groups')

def trends(s):
    for number,keys in [('02_absolute',['colour','airmass','angle']),('02_geometry',['colour','airmass','angle']),('03_photometry',['r','mag','seeing'])]:
        for role in ['test','held','QSO']:
            if number=='02_absolute' and role!='test':continue
            if number=='03_photometry':
                keys=['colour' if role=='held' else 'r','mag','seeing']
            fig,axes=plt.subplots(11,6,figsize=(10.4,12.8))
            for i,k in enumerate(order):
                p=s['positions'].get(k,{}).get(role,{})
                for j,ax in enumerate(axes[i]):
                    ax.tick_params(labelsize=6.5,length=2)
                    ax.axhline(0,c='.7',lw=.6,ls=':')
                    rows=p.get(keys[j//2],[])
                    if not rows:
                        ax.text(.5,.5,'Insufficient support',va='center',ha='center',transform=ax.transAxes,fontsize=6)
                    for m in [0,1,2,6]:
                        ix=((0 if number=='02_absolute' else 14)+7*(j%2)+m) if number.startswith('02') else (28+2*m+j%2)
                        if len(rows)>1:
                            ax.plot([b[0] for b in rows],[b[2][ix] for b in rows],'.-',ms=2.8,lw=.8,c=colors[m],label='CJDLGAH'[m])
                    if not j:ax.set_ylabel(k,fontsize=8)
                    if not i:ax.set_title((['Parallel','Transverse'] if number.startswith('02') else ['East','North'])[j%2],fontsize=9)
                    if i==10:ax.set_xlabel(dict(colour='Observed colour',airmass='sec z',angle='Angle (deg)',r='Source r',mag='Band mag',seeing='FWHM')[keys[j//2]],fontsize=8)
                for j in (0,2,4):
                    pair=axes[i,j:j+2]
                    lim=max(1,*[max(abs(np.asarray(ax.get_ylim()))) for ax in pair])
                    for ax in pair:ax.set_ylim(-lim,lim)
            fig.suptitle(dict(test='Gaia DR3',held='Held galaxies',QSO='Spectroscopic QSO')[role]+('   |   Absolute position residuals (mas)' if number=='02_absolute' else '   |   Conditional position residuals (mas)'),fontsize=11,y=.996)
            from matplotlib.lines import Line2D
            fig.legend([Line2D([],[],c=colors[j]) for j in [0,1,2,6]],['C0','J','D on G','H'],loc='upper center',bbox_to_anchor=(.5,.986),ncol=4,frameon=False)
            fig.tight_layout(rect=(0,0,1,.96),pad=.5)
            save(fig,D,number+'_'+role)

def spatial(s):
    # Below 15 objects per cell no median is drawn.
    fig,axs=plt.subplots(3,3,subplot_kw=dict(projection='aitoff'),figsize=(10.6,6.9))
    for i,sample in enumerate(['test','held','QSO']):
        data=s['results'][sample+'_strict'].get('origins',[])
        for j,(m,method) in enumerate([(0,'J'),(1,'G'),(3,'H')]):
            ax=axs[i,j]
            if not data:
                ax.set_axis_off()
                continue
            v=np.array([[a,b,u[m][1]] for a,b,_,u in data])
            p=field_sky(ax,v[:,0],v[:,1],v[:,2],TwoSlopeNorm(0,-3,3),'RdBu_r',size=14,paper_labels=True)
            ax.set_title(['Gaia DR3','Held galaxies','QSO'][i]+'    '+method+'    '+str(len(v))+' fields',fontsize=9,pad=11)
    fig.subplots_adjust(hspace=.39,wspace=.1,bottom=.17)
    fig.colorbar(p,cax=fig.add_axes([.29,.075,.42,.018]),orientation='horizontal',extend='both',
                 label=r'Median north residual (mas yr$^{-1}$)')
    save(fig,D,'05_spatial')

def performance(s):
    fig,axs=plt.subplots(5,3,figsize=(8.5,10))
    for row,(sample,mode) in enumerate([('test','joint'),('QSO','joint'),('held','joint'),('HLC','joint'),('GPS1+','joint')]):
        data=s['results'][sample+'_strict']['trends'][mode]
        for i,ax in enumerate(axs[row]):
            if i<2:ax.axhline(0,ls=':',c='.6',lw=.8)
            for j,m in enumerate('CJDLGAH'):
                if m in 'CDL':continue
                ax.plot([v[0] for v in data],[v[2][j][i] if i<2 else v[3][j] for v in data],
                        lw=1.,marker='o',ms=3,c=colors[j],label=m)
                if i<2:
                    u=[v for v in data if v[4] is not None]
                    ax.fill_between([v[0] for v in u],[v[4][0][j][i] for v in u],[v[4][1][j][i] for v in u],color=colors[j],alpha=.10,lw=0)
            if not data:ax.text(.5,.6,'Insufficient support',ha='center',transform=ax.transAxes)
            if row==0:ax.set_title(['East median','North median','Radial P68'][i])
            if row==4:ax.set_xlabel('Observed r (mag)')
            if not i:ax.set_ylabel(['Gaia DR3','QSO','Held galaxies','HLC','GPS1+'][row]+'\n'+r'mas yr$^{-1}$')
    axs[0,2].legend(loc='upper left',ncol=2,fontsize=8,frameon=False)
    fig.tight_layout()
    save(fig,D,'05_frames')
    fig,axs=plt.subplots(2,3,figsize=(8.5,4.8))
    for row,mode in enumerate(['noSD','nsc']):
        for i,ax in enumerate(axs[row]):
            for role,style in [('test','-'),('QSO','--')]:
                data=s['results'][role+'_wide']['trends'][mode]
                for j,m in [(1,'J'),(0,'H (union)')]:
                    if len(data)>1:
                        ax.plot([v[0] for v in data],[v[2][j][i] if i<2 else v[3][j] for v in data],
                            ls=style,color=colors[1 if j else -1],lw=1.,marker='o',ms=3,label=('DR3' if role=='test' else role)+' '+m)
            if i<2:ax.axhline(0,ls=':',c='.6',lw=.8)
            if row==0:ax.set_title(['East median','North median','Radial P68'][i])
            if row:ax.set_xlabel('Observed r (mag)')
            if not i:ax.set_ylabel(['No usable SDSS colour','NSC only'][row]+'\n'+r'mas yr$^{-1}$')
            if not ax.has_data() or not any(len(a.get_xdata())>2 for a in ax.lines):
                ax.text(.5,.7,'Insufficient supported bins',ha='center',transform=ax.transAxes)
    handles,labels=axs[0,2].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=4,loc='upper center',frameon=False)
    fig.tight_layout(rect=(0,0,1,.91))
    save(fig,D,'06_colour_access')
if __name__=='__main__':
    D.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update(STYLE)
    response()
    mechanism()
    s=load('science')
    group_motion()
    trends(s)
    performance(s)
    spatial(s)
