from .stellar_pair_v222 import *

def run():
    start=time.monotonic()
    dev=base.panel('dev')
    meta=dict(read=time.monotonic()-start)
    meta['seal']=pd.read_parquet(B/'v2.19/extra/private_join.parquet',columns=['sample','origin']).groupby('sample').origin.nunique().to_dict()
    meta['lock']=[read_summary(q/'lock.json')['source'] for q in (prev.D,base.D)]
    meta['pilot']=[]
    for i,((o,k),g) in enumerate(dev.groupby(['origin','component'])):
        if i>=2:break
        a=time.monotonic()
        net,info=network(g,k)
        print(info['initial'],info['fail'],len(info['accepted']))
        b=time.monotonic()
        z=g[g.role=='QSO'].sort_values(['sid','observation_time'])
        if not len(z):z=g[g.role=='test'].sort_values(['sid','observation_time'])
        if not len(z):continue
        m=old.prod.CTX[1][k]
        _,t,c,j,_,_=old.apply(z,m,old.prod.CTX[2])
        y,n,p=dict(layers(z,k,{},['J']))['J']
        for names,v,_ in net[1]:
            ix=names.get_indexer(z.group)
            ok=ix>=0
            y[ok]-=v[-1][ix[ok],0]
            n[ok]+=v[-1][ix[ok],1:]
        arr=[]
        for s in z.groupby('sid').indices.values():
            fit,pm,H=old.trial(t[s],y[s],c[s],m[0])
            arr.append([*pm,*np.einsum('pni,ndi->dp',H,n[s]).std(0)])
        d=time.monotonic()
        for h in range(100):np.percentile(np.roll(arr,h,axis=0),68,axis=0)
        meta['pilot'].append(dict(frames=info,tracks=len(arr),sec=[b-a,d-b,time.monotonic()-d]))
    meta['rss']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    save_json(D/'pilot.json',clean(meta))
if __name__=='__main__':run()
