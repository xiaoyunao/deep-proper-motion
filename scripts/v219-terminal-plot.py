"""Fixed sample. Density in the signed J frame, equal object motion diagnostics for T."""
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

tables=Path('results/summary')
figures=Path('figures/v219')
mpl.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','DejaVu Serif'],'mathtext.fontset':'stix',
                     'axes.linewidth':.7,'pdf.fonttype':42,'font.size':10,'xtick.top':True,
                     'ytick.right':True,'xtick.direction':'in','ytick.direction':'in',
                     'xtick.minor.visible':True,'ytick.minor.visible':True})
data=json.loads((tables/'v219_density.json').read_text())
fig,axes=plt.subplots(2,3,sharex=True,figsize=(9,5.3),gridspec_kw={'height_ratios':[1.2,1.]})
fig.subplots_adjust(left=.085,right=.985,bottom=.12,top=.87,hspace=.08,wspace=.08)
mx=max(np.max(item['h'][0][1]) for item in data.values())
for i,label in enumerate(('QSO','HLC','GPS1+')):
    a,b=axes[:,i]
    g=data[label]
    print(label,g['n'],g['groups'])
    h=np.array(g['h'][0][1]).T
    im=a.pcolormesh(g['x'],g['y'],np.ma.masked_less(h,1),norm=LogNorm(1,mx),cmap='Blues')
    for z in (a,b):
        z.axhline(0,c='.25',ls=':',lw=.9,zorder=1)
        z.set(xlim=(20,23.5),xticks=[20,21,22,23])
    a.set(ylim=(-24,24),yticks=np.arange(-20,21,10))
    a.text(.055,.93 if i<2 else .105,('{}   $N={:,}$'.format(label,g['n'])),ha='left',va='top',transform=a.transAxes)
    t=g['trend']
    x=np.array([item['r'] for item in t])
    pct=np.array([item['pct'] for item in t])[:,:,:,1]
    for j,(name,c,marker,ls) in enumerate([('J','#202326','o','-'),('T','#bd351f','^','--')]):
        for q in (0,2):
            y=pct[:,q,j]
            a.plot(x,y,c=c,lw=1.,ls=ls)
            for sign in (-1,1):
                off=x[sign*y>24]
                a.scatter(off+.02*(2*j-1),np.full(len(off),sign*22.6),s=17,facecolor=c,
                          edgecolor='none',marker='^' if sign>0 else 'v',zorder=5)
        b.plot(x,pct[:,1,j],lw=1.,ls=ls,color=c,marker=marker,mec=c,ms=4,mfc='white' if j==0 else c,label=name)
    b.set_xlabel(r'Observed $r$ (mag)')
    if i:
        for z in (a,b):z.tick_params(labelleft=False)
a=axes[0,0]
a.set_ylabel(r'$\Delta\mu_\delta$ (mas yr$^{-1}$)')
axes[1,0].set_ylabel(r'Median $\Delta\mu_\delta$ (mas yr$^{-1}$)')
v=max(1.5,max(abs(line.get_ydata()).max() for ax in axes[1] for line in ax.lines[1:]))
for ax in axes[1]:ax.set_ylim(-1.18*v,1.18*v)
axes[1,0].legend(frameon=False,loc='upper left',ncol=2,columnspacing=1.)
cb=fig.colorbar(im,cax=fig.add_axes([.295,.916,.48,.023]),orientation='horizontal')
cb.ax.xaxis.set_label_position('top')
cb.ax.tick_params(labelsize=8)
cb.set_label(r'J objects per 0.05 mag $\times$ 0.6 mas yr$^{-1}$')
for ext in ['pdf','png']:fig.savefig(figures/f'40_northern_offsets.{ext}',dpi=330,bbox_inches='tight')
