"""Aggregate regression tests. No dependencies on the cluster or source data."""
from pathlib import Path
import json,hashlib,unittest
import numpy as np
R=Path(__file__).resolve().parents[1]/'results'/'summary'

def read(k):
    return json.loads((R/f'v225_{k}.json').read_bytes())

class TestPositions(unittest.TestCase):
    def test_historical(self):
        x=read('selection')
        for k,label in [('wide','all'),('hq','hq')]:
            np.testing.assert_allclose([z['s'][0] for z in x['folds'][k]],read('history')['slopes'][label][3],atol=1.e-8)
        self.assertGreater(x['cuts']['sd6']['cumulative']['s'][0][1],0)
        self.assertLess(x['cuts']['star']['cumulative']['s'][0][1],0)
        self.assertGreater(x['cuts']['star']['withdraw']['s'][0][1],0)
    def test_pivot(self):
        for v in read('train')['fits'].values():
            for fit in v.values():
                if not fit[1]:continue
                b=np.asarray(fit[1]['beta'])
                def y(u):return np.array([u,max(0,u)])@b
                np.testing.assert_array_equal(y(0.),[0.,0.])
                np.testing.assert_allclose(y(-1),-b[0])
                np.testing.assert_allclose(y(1),b.sum(0))
                self.assertLess(np.linalg.norm(y(1.e-10)-y(-1.e-10)),1.e-5)
        self.assertEqual(read('project')['zero'],0)
        self.assertGreater(read('project')['opposite'],0)
    def test_application(self):
        for mag in (21,22):
            q=read('project')['slices'][str(('validate',float(mag)))]
            for band in 'griz':
                self.assertGreater(q[band]['n'],0)
                self.assertEqual(q[band]['all']['n'],q['n'])
            z=read('evaluate')['validate/'+str(mag)]
            self.assertLess(z['additivity'],1.e-8)
            for i,k in enumerate('ABCD'):
                self.assertEqual(z[k]['n'],q['n'])
                np.testing.assert_allclose(read('interval')['validate/'+str(mag)]['estimate'][i][:2],z[k]['med'])
            np.testing.assert_allclose(z['effects'][4][:2],np.array(z['D']['med'])-z['B']['med']-np.array(z['C']['med'])+z['A']['med'],atol=1.e-7)
    def test_group(self):
        x=read('cluster')['all']['matched1']
        np.testing.assert_allclose(x['ion'],x['A'])
        np.testing.assert_allclose(x['A'][2][1],1.21946,atol=.0001)
        self.assertGreater(x['D'][2][1],.5)
        self.assertTrue(np.all(np.abs(np.asarray(x['D'])[:2,0]+5.336)>1))
        self.assertEqual(read('groups')['original745']['support'][0],745)
        for group in read('injection').values():
            for k in ['plus','minus','grad']:np.testing.assert_allclose(group[k],[1,1],atol=.02)
    def test_terminal_tables(self):
        info=read('readout')
        for z in (info,read('closure')):
            self.assertEqual(z['input'],read('score')['fits'])
        for k,y in info['effects'].items():
            q=info['strata'][k.removesuffix('hq')]['hq' if k.endswith('hq') else 'all']
            self.assertEqual(y['n'],q['A']['n'])
            self.assertAlmostEqual(y['point'][0],q['D']['p68']/q['A']['p68']-1,places=7)
            self.assertAlmostEqual(y['point'][1],(q['D']['tail_in']-q['D']['tail_out'])/y['n'],places=7)
        self.assertEqual(info['rms']['validate/22/cell']['cells'],1)
        np.testing.assert_allclose(read('closure')['inject']['recovery'],1,atol=1.e-6)
        self.assertEqual(len(read('audit')['observing_groups']),25)
        self.assertEqual(len(read('repair')['changed']),9)
        self.assertFalse(read('decision')['production'])
        self.assertFalse(read('decision')['effects']['validate/22']['p68_protected'])
        alloc=read('ledger')['allocations']
        self.assertAlmostEqual(sum(a['units']*a['seconds']/921600 for a in alloc),read('ledger')['cpu']['charged'])
    def test_cold(self):
        result=read('audit')
        for name,d in result['files'].items():
            self.assertEqual(hashlib.sha256((R/('v225_'+name)).read_bytes()).hexdigest(),d)
        self.assertEqual(result['cold']['partitions'],33)
        self.assertEqual(result['cold']['J'],read('plan')['J'])
        self.assertEqual(result['cold']['release'],read('plan')['release'])
        self.assertEqual(read('photometry')['membership']['left_only'],0)
        self.assertEqual(read('photometry')['membership']['right_only'],0)
        self.assertEqual(read('ledger')['open'],0)
        self.assertGreaterEqual(read('ledger')['regular_remaining'],2.)
if __name__=='__main__':unittest.main()
