"""Source- and residual-weighted repeat readback. Requires only public historical tables."""
from pathlib import Path
import hashlib,sys,json,csv

def read(root,out):
    audit=root/'results/summary/v227_audit.json'
    prior=root/'figures/v228/05a_repeat.csv'
    assert hashlib.sha256(audit.read_bytes()).hexdigest()=='e2bcdd634c5e74c58238366fbb1d89cc6eaddf4cca3d95b898d51ee28aef49ee'
    assert hashlib.sha256(prior.read_bytes()).hexdigest()=='eb94de57dd42e41f1aa2ba2d43639c4d66322e511a1a90128b6e5723074832ba'
    trial=json.loads(audit.read_bytes())
    assert trial['signature']=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
    assert trial['joint_max']<1e-6
    prev={'/'.join(row[k] for k in ['population','r0','scans','test']):row
          for row in csv.DictReader(prior.read_text().splitlines())}
    assert prev.keys()==trial['split'].keys()
    cnt={(pop,r,b):(n,k) for pop,r,b,n,k in trial['counts']}
    assert sum(k for _,k in cnt.values())==6144
    lines=[]
    for key,rec in sorted(trial['split'].items()):
        name,r,scan,test=key.split('/')
        n,k=cnt[(name,float(r),scan=='many')]
        for unit,x in rec.items():
            labels=x['repeat']
            row=dict(pop=name,rlo=r,scans=scan,test=test,unit=unit,parent=n,sampled=k,
                     used=x['sources'],residuals=x['n'],neff=x['n_eff'],medianE=x['median'][0],medianN=x['median'][1],
                     p68=x['p68'],p95=x['p95'],changed=x['changed'],units=prev[key]['units'])
            for kk in ['z','pull','one','two','axis3']:
                row[kk+'E'],row[kk+'N']=labels[kk]
            row['p_in68'],row['p_in95']=labels['ellipse']
            row['p_Dgt5']=labels['five']
            # Raw counts only when each residual has the same weight.
            for c in ['in68','in95','Dgt5']:
                val=x['n']*row['p_'+c]
                if unit=='row' or x['n']==x['sources']:
                    assert abs(val-round(val))<1.e-5
                    row['count_'+c]=round(val)
                else:
                    row['count_'+c]=''
            if unit=='source':
                for a,b in [('p_in68','repeat_joint68'),('p_in95','repeat_joint95'),('p_Dgt5','repeat_over5'),
                            ('used','used'),('p68','P68'),('residuals','residuals')]:
                    assert row[a]==float(prev[key][b])
            lines.append(row)
    out.mkdir(exist_ok=True,parents=True)
    with (out/'06_repeat.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(lines[0]),lineterminator='\n')
        w.writeheader();w.writerows(lines)
    print('verified repeat rows',len(lines),'max direct-joint discrepancy',trial['joint_max'])
if __name__=='__main__':read(Path(sys.argv[1]),Path(sys.argv[2]))
