"""P0.2: independent replay from published RING 32 medians only."""
from hashlib import sha256
from pathlib import Path
import json
import healpy as hp
import numpy as np
from scipy.stats import t

BASE = Path(__file__).resolve().parents[1] / 'results/summary'


def joint(qso, galaxies, limit):
    parts = [np.asarray(panel[mag]['pixels'])[:, :4]
             for panel in (qso, galaxies) for mag in ('21', '22')]
    common = sorted(set.intersection(*(set(s[s[:, 1] >= limit, 0].astype(int)) for s in parts)))
    for s in parts:
        assert np.all(np.diff(s[:, 0]) > 0)
    tab = np.stack([s[np.searchsorted(s[:, 0], common)] for s in parts], axis=1)
    assert np.all(tab[..., 0] == np.asarray(common)[:, None])
    return np.array(common), tab[:, :, 1].astype(int), tab[:, :, 2:]


def stats(v, count):
    a,b,c,d = v.transpose(1,0,2)
    y = b-a-d+c
    weight = 1 / (1/count).sum(1)
    rms = [np.sqrt(np.square(e).sum(1).mean()) for e in [b, b-b.mean(0), b-a, b-c, b-d]]
    return np.r_[(b-a).mean(0), (d-c).mean(0), y.mean(0),
                 np.median(y,axis=0), np.average(y,axis=0,weights=weight), rms]


def contrast(qso, galaxies, limit):
    cell, n, v = joint(qso, galaxies, limit)
    x = stats(v, n)
    out = dict(cells=len(cell), counts=n.sum(0), value=x, delete={})
    for ns in (4, 8, 16):
        parent = hp.ang2pix(ns, *hp.pix2ang(32, cell))
        groups = np.unique(parent)
        reps = np.asarray([stats(v[parent!=p],n[parent!=p]) for p in groups])
        cov = np.cov(reps,rowvar=False,ddof=0) * (len(groups)-1)
        se = np.sqrt(np.diag(cov))
        half = t.ppf(.975,len(groups)-1)*se
        out['delete'][ns] = dict(groups=len(groups), se=se, cov=cov, ci=np.stack([x-half,x+half]))
    if limit == 10:
        q = v[:,1]-v[:,0]
        g = v[:,3]-v[:,2]
        out['map'] = np.column_stack((cell,n,q,g,q-g))
    return out


def build():
    def read(name):
        p = BASE / ('v223_quality_'+name+'.json')
        return json.loads(p.read_bytes())['data'], sha256(p.read_bytes()).hexdigest()
    q,a = read('qso')
    g,b = read('held')
    out = dict(inputs=dict(qso=a,held=b), code=sha256(Path(__file__).read_bytes()).hexdigest(),
               order=['Q21','Q22','G21','G22'],
               value='E,N pairs: Q22-Q21; G22-G21; difference; median difference; harmonic count weighted difference. Then RMS of Q22, Q22 minus mean, Q21, G21, G22.',
               map_fields='RING32 4_counts Q_E Q_N G_E G_N double_E double_N')
    for key in ['confirmations','all']:
        out[key] = {n:contrast(q[key],g['all'],n) for n in (10,20,30)}
    z = out['confirmations']
    assert [v['cells'] for v in z.values()]==[611,359,195]
    assert list(z[10]['counts'])==[28284,21441,989970,23859]
    assert z[10]['delete'][8]['groups']==182
    np.testing.assert_allclose(z[10]['value'][:6],[-.074,.218,-.312,-.549,.238,.767],atol=.00051)
    np.testing.assert_allclose(z[10]['value'][-5:],[3.424,3.412,2.879,3.228,4.028],atol=.00051)
    np.testing.assert_allclose(z[10]['delete'][8]['se'][4:6],[.112,.117],atol=.00051)
    np.testing.assert_allclose([z[20]['value'][5],z[30]['value'][5]],[.779609,.973485],atol=.000001)
    print(z[10]['counts'],z[10]['value'],z[10]['delete'][8]['se'])
    path = BASE/'v224_cells.json'
    saved = json.dumps(out,default=lambda x:x.tolist(),allow_nan=False,separators=(',',':'))+'\n'
    if path.exists():
        assert path.read_text()==saved
    else:
        path.write_text(saved)


if __name__ == '__main__':
    build()
