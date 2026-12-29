"""Lock the adopted weighting and all ground solutions prior to opening control."""
from .weights_v226 import *
SOL=D/'fits'
def solution(d):
    return SOL/d.name
def main():
    import sys
    base()
    SOL.mkdir(exist_ok=True)
    f=roster()
    e=read_summary(P/'error.json')
    coef=e['law'] if e['W']=='W1' else None
    err=e['law'] if e['W']=='W0' and e['E']=='repeat' else None
    binds={}
    if coef or err:
        path=HIST/'final'
        run(path,pd.read_parquet(HIST/'panel.parquet'),True,coef,error=err)
    else:path=HIST/'W0'
    for d in parts():
        receipt=read_summary(d/'read.json')
        g=pd.read_parquet(verified(d/'visits.parquet',receipt['panel']))
        sign=run(solution(d),g,False,coef,'all',error=err)
        binds[d.name]=sign
        if coef:run(SOL/('base'+d.name),g)
        del g
    # Freeze the complete target ledger without examining velocities.
    sig=dict(adopted=digest(P/'error.json'),T=digest(D/'T_positions.json'),
             history=path.name,histfit=digest(path/'fits.json'),parts=binds,
             samples=pack(f,D/'final_roles.parquet'),n=len(f),origin=f.origin.nunique())
    assert sum(i['sizes']['ground'] for i in binds.values())==len(f)
    seal('lock',sig)
if __name__=='__main__':main()
