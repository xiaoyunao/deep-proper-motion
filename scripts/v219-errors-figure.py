"""Figure 10. Absolute standardized J motions of spectroscopic QSOs.

Read the four public P1 summaries from the project root. Print caption inputs
and provenance as JSON to stdout. Never pool quantiles from different fields.
"""
import gzip
from hashlib import sha256
import json
from math import erfc, sqrt
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, MultipleLocator
import numpy as np

INPUT = Path('results/summary')
FIG = Path('figures/v219')
BATCHES = {
    'dev':   ('v2.15', '#2055a4', 'o', '-'),
    'new':   ('v2.16', '#c43817', '^', (0, (4, 1.4))),
    'fresh': ('v2.17', '#008570', 's', (0, (2, 1))),
    'extra': ('v2.18', '#943e94', 'D', (0, (5, 1.3, 1.5, 1.3))),
}
THRESHOLDS = np.array([1., 1.95996398454, 3.])


def read_batches():
    batches, inputs = {}, {}
    for key in BATCHES:
        path = INPUT / f'v219_errors_{key}.json'
        buf = (path.read_bytes() if path.exists()
               else gzip.decompress(path.with_suffix('.json.gz').read_bytes()))
        data = json.loads(buf)
        assert data['stage'] == key and data['bins'][-4:] == [21,22,23,23.5]
        assert data['metrics'][:6] == ['c1_E','c1_N','c95_E','c95_N','over3_E','over3_N']
        inputs[key] = {'sha256_json':sha256(buf).hexdigest(), 'replay':data['signature']}
        batches[key] = {}
        for mag in [21, 22]:
            rec = data['pm']['QSO'][str(mag)]
            n = rec['n']
            q = np.asarray(rec['quantiles'], float)
            assert n == rec['usable'] and n >= 100 and q.shape == (99, 2)
            assert np.isfinite(q).all() and (q>=0).all() and (np.diff(q,axis=0)>=0).all()
            tail = np.asarray(rec['rates'][:6], float).reshape(3,2)
            tail[:2] = 1 - tail[:2]
            assert ((tail>=0)&(tail<=1)).all() and (np.diff(tail,axis=0)<=0).all()
            np.testing.assert_allclose(n*tail, np.rint(n*tail), rtol=0, atol=1.e-6)
            # Direct threshold counts and quantile curves must represent the same sample.
            for x,p in zip(THRESHOLDS,tail):
                outside = (q > x).sum(axis=0)
                assert np.all(np.abs(p - outside/100.) <= .01 + 1./n)
            groups = {name: {k:rec['groups'][name][k] for k in ['g','eff','max_fraction']}
                      for name in ['origin','early','late']}
            bounds = np.array([rec['groups']['origin'][k][4:6] for k in ('lo','hi')])
            assert np.all(bounds[0] <= tail[-1]) and np.all(bounds[1] >= tail[-1])
            ci = [v.tolist() if v[1] > v[0] else None for v in bounds.T]
            batches[key][mag] = q, 100*tail, 100*bounds
            inputs[key][mag] = dict(n=n, groups=groups, coverage_1sigma=rec['rates'][:2],
                                   coverage_95=rec['rates'][2:4],
                                   above_3sigma_count=np.rint(n*tail[-1]).astype(int).tolist(),
                                   above_3sigma_fraction=rec['rates'][4:6], above_3sigma_origin_ci95=ci)
    return batches,inputs


def plot(batches):
    mpl.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':10,
        'axes.labelsize':11,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':9,
        'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
        'axes.linewidth':.8,'pdf.fonttype':42})
    fig,axes=plt.subplots(2,2,figsize=(7.2,5.35),sharex=True,sharey=True)
    fig.subplots_adjust(left=.098,right=.977,bottom=.097,top=.912,hspace=.095,wspace=.07)
    xmax=max(3.7,max(q.max() for batch in batches.values() for q,_,_ in batch.values())+.15)
    normal_x=np.linspace(0,xmax,500)
    normal_y=100*np.array([erfc(x/sqrt(2.)) for x in normal_x])
    survival=np.arange(99,0,-1)
    handles=[]
    for i,mag in enumerate([21,22]):
        for j,ax in enumerate(axes[i]):
            ax.set_xlim(0,xmax)
            ax.set_yscale('asinh',linear_width=.08)
            ax.set_ylim(-.01,137)
            ax.set_yticks([0,.1,1,10,100], ['0','0.1','1','10','100'])
            ax.yaxis.set_minor_locator(FixedLocator([.2,.5,2,5,20,50]))
            ax.xaxis.set_major_locator(MultipleLocator(.5 if xmax<4.3 else 1))
            ax.xaxis.set_minor_locator(MultipleLocator(.1 if xmax<4.3 else .2))
            inset=ax.inset_axes([.101,.092,.365,.373])
            inset.set_xlim(-.65,3.65)
            inset.set_ylim(-.12,2.02)
            inset.set_yticks([0,1,2])
            inset.tick_params(axis='y',labelsize=8,length=2)
            inset.set_xticks([])
            inset.set_title(r'$>3\sigma$ (%)',pad=1.4,fontsize=9)
            inset.axhline(100*erfc(3/sqrt(2)),color='black',lw=.8,ls=(0,(4,2)))
            for k,(key,(label,col,marker,ls)) in enumerate(BATCHES.items()):
                q,tail,bounds=batches[key][mag]
                ax.plot(q[:,j],survival,color=col,ls=ls,lw=1.1)
                # A separate scale keeps field tails legible. Zero counts do not
                # supply a non-degenerate leave-one-origin uncertainty interval.
                lo,hi=bounds[:,j]
                if hi>lo:
                    inset.vlines(k,lo,hi,color=col,lw=.95)
                    inset.hlines([lo,hi],k-.105,k+.105,color=col,lw=.95)
                inset.plot(k,tail[-1,j],ls='none',marker=marker,ms=4.4,mfc='white',
                           mec=col,mew=.92,clip_on=False,zorder=4)
                if i==j==0:
                    handles.append(mpl.lines.Line2D([],[],color=col,ls=ls,lw=1.1,marker=marker,
                                    ms=4.4,mfc='white',mec=col,mew=.92,label=label+' fields'))
            normal,=ax.plot(normal_x,normal_y,color='black',lw=1.15,ls=(0,(5,2)),label='Unit normal')
            text='('+chr(97+2*i+j)+r')   $'+str(mag)+r'\leq r <'+str(mag+1)+r'$'
            ax.text(.95,.90,text,ha='right',va='center',transform=ax.transAxes)
            if not j:
                ax.set_ylabel('QSOs above threshold (%)')
            if i:
                ax.set_xlabel([r'$|\mu_{\alpha *}|/\sigma_{\alpha *}$',r'$|\mu_\delta|/\sigma_\delta$'][j])
    fig.legend(handles=handles+[normal],loc='upper center',bbox_to_anchor=(.54,.989),
               ncol=5,frameon=False,columnspacing=1.65,handlelength=2.4,handletextpad=.5)
    FIG.mkdir(exist_ok=True)
    for ext in ['pdf','png']:
        out=FIG/('10_J_standardized_QSO.'+ext)
        fig.savefig(out,dpi=350,metadata={'CreationDate':None} if ext=='pdf' else None)
    plt.close(fig)
    return dict(filename='10_J_standardized_QSO', xlim=[0,xmax], yscale='asinh, linear width 0.08 percentage points',
                quantile_range_pct=[1,99], inset_threshold=3., inset_units='%', inset_yrange=[-.12,2.02],
                inset_interval='95% delete-one-origin jackknife with t critical value; suppressed when degenerate',
                inset_normal_pct=100*erfc(3/sqrt(2)), source='v219_errors_{stage}.json pm.QSO.[21,22]',
                reference='100 erfc(x/sqrt(2))', population='J+W QSO, absolute uncentred, E and N, observed r',
                batches={key:v[0] for key,v in BATCHES.items()},
                pdf_sha=sha256((FIG/'10_J_standardized_QSO.pdf').read_bytes()).hexdigest())


if __name__=='__main__':
    batches,inputs=read_batches()
    print(json.dumps(dict(inputs=inputs,figure=plot(batches)),indent=2,allow_nan=False))
