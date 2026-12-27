"""Three compact decision tables for the Chinese report."""
import runpy
from pathlib import Path
import numpy as np
z=runpy.run_path(str(Path(__file__).with_name('v222-tables.py')))
for k in ('d','e','get','idx','short','fmt','R'):globals()[k]=z[k]
def tab(headers,allrows):
    return '\n'.join('|'+'|'.join(map(fmt,s))+'|' for s in [headers,['---']*len(headers)]+allrows)
def values(table):
    return [np.array(table)[idx]]
def generate():
    t=[];v=[];h=[]
    for name,b,c in zip(['A 开发','A 评价','B 同场','B 外区'],d,e):
        for l in ['21','22']:
            q=b['pm']['QSO'+l];key='QSO'+l
            t.append([name+' '+l,q['n'],q['n']-q['support'][2],*np.array(q['estimate'])[idx,2]])
            v.append([name+' '+l,*[' / '.join(f'{a:.2f}' for a in x) for x in np.array(c['sets'][key]['E0']['cov1'])[idx]]])
            y=b['apertures'][key].get('mean')
            if name=='A 评价':y=get('historic')[l]['aperture']['mean']
            h.append([name+' '+l,y['n'],*np.array(y['rms'])[idx]] if y else [name+' '+l,0,*['—']*6])
    h.append(['NGC 暗减亮北向',1520,*np.array(d[1]['cluster']['matched1']['diff']['mean'])[idx,1]])
    return [tab(['样本 r 下限','N','H 未接网',*short],t+[['C 两档',0,'—',*['—']*6]]),
            tab(['样本 r 下限',*short],v+[['C 两档',*['—']*6]]),
            tab(['群体','场或人',*short],h+[['C 两档',0,*['—']*6]])]
if __name__=='__main__':
    p=R/'reports/experiment_A_v2.22_final_choice.md'
    text=p.read_text()
    for i,t in enumerate(generate()):
        s=f'<!--table{i}-->'
        a,_,b=text.split(s)
        text=a+s+'\n\n'+t+'\n\n'+s+b
    p.write_text(text)
