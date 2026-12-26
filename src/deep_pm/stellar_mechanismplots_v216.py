"""Summaries only. East/north, identical scale and bin geometry throughout."""
from pathlib import Path
from matplotlib.colors import LogNorm
from .paper_figures_v25 import read,STYLE,save,plt,np
def render():
    a=read(Path('results/summary/v216_early_dev.json'))
    s=a['density']
    n=np.array(s['panels'])
    b=s['edges']
    out=Path('figures/v216')
    out.mkdir(parents=True,exist_ok=True)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,2,figsize=(7.2,7.65))
        fig.subplots_adjust(wspace=.24,hspace=.24,top=.91,bottom=.16)
        for (r,i),ax in np.ndenumerate(axes):
            q=n[r,i]
            ax.axvline(0,color='.55',lw=.5)
            ax.axhline(0,color='.55',lw=.5)
            im=ax.pcolormesh(b,b,q.T,norm=LogNorm(1,n.max()),cmap='Spectral_r',rasterized=True)
            ax.plot([-6,6],[-6,6] if not r else [6,-6],lw=.75,ls='--',color='.25')
            ax.set_aspect('equal')
            ax.tick_params(direction='in',top=True,right=True)
            ax.set_xticks(np.arange(-6,7,2))
            lab=('Predicted change','SDSS only')[r]
            ax.set_xlabel(lab+r' (mas yr$^{-1}$)')
            if not i:ax.set_ylabel(('Refitted change','NSC only')[r]+r' (mas yr$^{-1}$)')
            if not r:ax.set_title([r'East $\Delta\mu_{\alpha *}$',r'North $\Delta\mu_\delta$'][i])
        fig.suptitle(f"Paired local − production motions    ·    N = {s['n']:,}",y=.98,fontsize=11)
        fig.colorbar(im,cax=fig.add_axes([.24,.06,.54,.018]),orientation='horizontal').set_label('Sources per bin')
        save(fig,out,'01_mechanism')
if __name__=='__main__':render()
