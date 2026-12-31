"""Calculate per-cell paired improvements from exported statistics. No source rows."""
import argparse,csv,gzip,math,io
from pathlib import Path

def read_table(path):
    with gzip.open(path,'rt',encoding='utf-8',newline='') as f:
        yield from csv.DictReader(f)

def finite(x,label):
    y=float(x)
    if not math.isfinite(y): raise ValueError(label)
    return y

def gains(rows):
    pairs={}
    for row in rows:
        key=(row['band'],int(row['cell']))
        m=row['method']
        data=pairs.setdefault(key,{})
        if not 0<=key[1]<12288 or m not in ('X','T') or m in data: raise ValueError(('key',key,m))
        data[m]=row
    for (band,cell),pair in sorted(pairs.items()):
        if set(pair)!=set('XT'): raise ValueError(('missing pair',band,cell))
        x,t=pair['X'],pair['T']
        n=int(x['n'])
        if int(t['n'])!=n or n<10: raise ValueError(('n',band,cell))
        out=dict(band=band,cell=cell,n=n)
        for axis in 'EN':
            q='joint_n'+axis
            a,b=x[q],t[q]
            if bool(a)!=bool(b) or (a and float(a)!=float(b)): raise ValueError(('joint support',band,cell,axis))
            if a and (not float(a).is_integer() or not 10<=float(a)<=n): raise ValueError(q)
            out[q]=int(float(a)) if a else ''
            for m,r in pair.items():
                for col in ['median','std','nmad','joint_std']:
                    key=col+axis
                    if col=='joint_std' and not a:
                        if r[key]:raise ValueError(key)
                        val=''
                    else:
                        val=finite(r[key],key)
                        if col!='median' and val<0:raise ValueError(key)
                    out[m+'_'+key]=val
            mx,mt=[out[m+'_median'+axis] for m in 'XT']
            out['TminusX_'+axis]=mt-mx
            out['Gm_'+axis]=abs(mx)-abs(mt)
            for col,name in [('std','Gsigma'),('nmad','GNMAD'),('joint_std','Gjoint')]:
                vx,vt=[out[m+'_'+col+axis] for m in 'XT']
                flag='joint_lt10' if vx=='' else ('X_zero' if vx==0 else 'ok')
                out[name+'_'+axis]=vx-vt if vx!='' else ''
                out[name+'_pct_'+axis]=100*(1-vt/vx) if flag=='ok' else ''
                out[name+'_flag_'+axis]=flag
        out['G2']=math.hypot(out['X_medianE'],out['X_medianN'])-math.hypot(out['T_medianE'],out['T_medianN'])
        yield out

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('paired',type=Path)
    p.add_argument('output',type=Path)
    arg=p.parse_args()
    table=list(gains(read_table(arg.paired)))
    if not table:raise ValueError("empty table")
    with arg.output.open('xb') as z:
        with gzip.GzipFile(fileobj=z,filename='',mode='wb',mtime=0) as raw:
            with io.TextIOWrapper(raw,encoding='utf-8',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator='\n')
                w.writeheader()
                w.writerows(table)
    print('Written cells across all bands',len(table))

