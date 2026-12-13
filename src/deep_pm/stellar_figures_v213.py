"""Only deidentified aggregate v2.13 measurements."""
from pathlib import Path
from .paper_figures_v25 import np,plt,LogNorm,save,STYLE,AXES,read
from .io import save_json,digest
ROOT=Path('results/summary')
DEST=Path('figures/v213')
def get(k):
    return read(ROOT/('v213_'+k+'.json'))

def curve(ax,t,j,fmt,col,name):
    if t:ax.plot([r[0] for r in t],[r[2][j] for r in t],fmt,color=col,lw=.85,ms=3.3,label=name)

def response(data,model):
    centered=get('control')['centered']
    rows=['APO/r','DECam/g','DECam/r','DECam/i','DECam/VR','90Prime/g']
    rows=[k for k in rows if data.get(k,{}).get('test',{}).get('sources',0)>=30]
    fig,axes=plt.subplots(len(rows),4,figsize=(8.2,1.28*len(rows)),squeeze=False)
    for i,k in enumerate(rows):
        t=data[k]['test']
        a,b=model['terms'][k]['point']['colour']
        for j,key in enumerate(['colour','mag','logsn','distance']):
            ax=axes[i,j]
            ax.axhline(0,ls='--',lw=.65,color='.45')
            for l,style,color,label in [(0,'o-','.53','C0'),(1,'s-','#156496','J'),(2,'^-','#ba382f',r'Native $F_G$')]:
                curve(ax,centered[k].get(key,[]),10+l,style,color,label)
            ax.tick_params(top=True,right=True,labelsize=7.5)
            if j==0:
                ax.set_ylabel(k+'\n'+r'$\Delta_{\parallel}$ (mas)',fontsize=8)
                ax.text(.96,.9,'$'+a+'-'+b+'$',ha='right',va='top',transform=ax.transAxes,fontsize=8)
            if i==len(rows)-1:
                ax.set_xlabel(['Observed colour (mag)','Band magnitude',r'$\log_{10}$(S/N)','Zenith distance (deg)'][j],fontsize=8.8)
        lim=max(10,5*np.ceil(max(max(abs(np.array(ax.get_ylim()))) for ax in axes[i])/5))
        for ax in axes[i]:ax.set_ylim(-lim,lim)
    axes[0,0].legend(ncol=3,frameon=False,bbox_to_anchor=(0,1.04),loc='lower left',borderaxespad=0)
    fig.subplots_adjust(wspace=.24,hspace=.35)
    save(fig,DEST,'native_position')

def density(d):
    fig=plt.figure(figsize=(7.7,5.8))
    grid=fig.add_gridspec(2,4,height_ratios=[3.4,1],wspace=.14,hspace=.05)
    norm=LogNorm(1,max(3,np.max(d['density'])))
    for i,block in enumerate(d['density']):
        ax=fig.add_subplot(grid[0,i])
        sub=fig.add_subplot(grid[1,i],sharex=ax)
        img=ax.imshow(np.ma.masked_less(np.array(block).T,1),origin='lower',aspect='auto',
            extent=(-.5,2,-24,24),interpolation='nearest',cmap='Spectral_r',norm=norm)
        tr=d['trends']['gr']
        x=[r[0] for r in tr]; y=[r[2][i+2] for r in tr]; sig=[r[3][i+2] for r in tr]
        ax.errorbar(x,y,yerr=sig,fmt='^',ms=4,elinewidth=.65,color='#c8221e',ecolor='k',mec='white',mew=.3)
        ax.axhline(0,color='k',lw=.55,ls='--')
        ax.tick_params(labelbottom=False,top=True,right=True)
        ax.set_title(('J' if i<2 else r'Native $F_G$')+'   $'+AXES[i%2]+'$',fontsize=10)
        sub.axhline(0,color='.4',lw=.55,ls='--')
        sub.plot(x,y,'^-',color='#b22929',lw=.8,ms=4)
        sub.set_xlabel(r'Observed $g-r$ (mag)')
        lim=max(1.5,np.ceil(max(abs(r[2][j]) for r in tr for j in range(2,6))))
        sub.set_ylim(-lim,lim)
        if i==0:
            ax.set_ylabel(r'$\Delta\mu$ (mas yr$^{-1}$)')
            sub.set_ylabel('Median')
        else:
            ax.tick_params(labelleft=False)
            sub.tick_params(labelleft=False)
    fig.colorbar(img,ax=fig.axes[:],orientation='horizontal',aspect=42,pad=.12,shrink=.75,label='Stars per bin')
    save(fig,DEST,'stellar_motion')

def transfer(data):
    rows=[k for k in ('QSO','HLC','GPS1+') if len(data[k]['trends']['r'])>1]
    fig,axes=plt.subplots(len(rows),3,figsize=(7.8,1.65*len(rows)),sharex=True,squeeze=False)
    for i,k in enumerate(rows):
        for j,ax in enumerate(axes[i]):
            ax.axhline(0,lw=.5,color='.5',ls='--')
            for a,style,col,name in [(1,'^-','#b22929','J'),(2,'o-','#156496',r'$F_G$'),(3,'s-','#178764',r'$F_A$'),(4,'d-','#833b90',r'$F_H$')]:
                tr=data[k]['trends']['r']
                if j==2:
                    tr=[[r[0],r[1],np.sqrt(np.mean(np.asarray(r[3]).reshape(5,2)**2,axis=1))] for r in tr]
                curve(ax,tr,a if j==2 else 2*a+j,style,col,name)
            if i==0:ax.set_title([r'Median $\Delta\mu_{\alpha *}$',r'Median $\Delta\mu_\delta$','RMS of axis NMADs'][j],fontsize=10)
            if not j:ax.set_ylabel(k+'\n'+r'(mas yr$^{-1}$)')
            if i==len(rows)-1:ax.set_xlabel(r'Observed $r$ (mag)')
            ax.tick_params(right=True,top=True)
    axes[0,0].legend(ncol=4,frameon=False,bbox_to_anchor=(0,1.22),loc='lower left')
    fig.subplots_adjust(wspace=.25,hspace=.15)
    save(fig,DEST,'frame_transfer')

if __name__=='__main__':
    plt.rcParams.update(STYLE)
    DEST.mkdir(exist_ok=True,parents=True)
    d=get('figure')
    response(get('position'),get('model'))
    density(d['test'])
    transfer(d)
    save_json(ROOT/'v213_plot_manifest.json',dict(files={p.name:digest(p) for p in DEST.glob('*.*') if p.suffix in ('.pdf','.png')},
             input={k:digest(ROOT/('v213_'+k+'.json')) for k in ['position','figure','model','control']},
             order=['C0','J','G','A','H'],n={k:v['n'] for k,v in d.items()},
             pixel='80x120, g-r [-.5,2], residual [-24,24] mas/yr',
             trends='minimum 15, 11 linear bins in r and g-r, 9 conditional quantile bins for visits'))
