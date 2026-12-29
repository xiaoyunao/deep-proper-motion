"""Correct the area factor in just the signed off-field contrasts."""
from .supplement_v225 import *
def main():
    f,v,s=collect()
    p=D/'public/cluster.json'
    old=read_summary(p)
    new=clean(cluster(f,v,s))
    diff=[]
    for key in old:
        if old[key]==new[key]:continue
        assert key in ['all','multi','hq']
        for sub in old[key]:
            if old[key][sub]!=new[key][sub]:
                assert sub.startswith('background')
                diff.append([key,sub])
    if diff:
        save_json(D/('private_unscaled_'+digest(p)[:12]+'.json'),old)
        save_json(D/'public/repair.json',dict(previous=digest(p),ratio=RATIO,changed=diff))
        save_json(p,new)
    print('mask repair',RATIO,diff,flush=True)
if __name__=='__main__':main()
