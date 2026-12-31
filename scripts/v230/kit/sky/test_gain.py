"""Test column naming, signed improvement, valid zeros, unequal pair support."""
import unittest
from build_gain import gains

def pair():
    out=[]
    for m,z,w in [('X',-3,4),('T',1,3)]:
        a=dict(band='21',cell='1',n='13',method=m)
        for k in 'EN':
            a['median'+k]=str(z)
            a['std'+k]=str(w)
            a['nmad'+k]=str(w)
            a['joint_n'+k]='10.0' if k=='E' else ''
            a['joint_std'+k]=str(w) if k=='E' else ''
        out.append(a)
    return out

class TestGain(unittest.TestCase):
    def test_signed(self):
        x,t=pair()
        x['stdN']='0'
        a=list(gains([t,x]))[0]
        self.assertEqual(a['Gm_E'],2)
        self.assertEqual(a['TminusX_E'],4)
        self.assertAlmostEqual(a['G2'],2*2**.5)
        self.assertEqual(a['Gsigma_pct_E'],25)
        self.assertEqual(a['Gjoint_pct_E'],25)
        self.assertEqual(a['Gsigma_pct_N'],'')
        self.assertEqual(a['Gsigma_N'],-3)
        self.assertEqual(a['Gjoint_flag_N'],'joint_lt10')
    def test_membership(self):
        x,t=pair()
        for data in ([x],[x,t,t],[x,dict(t,n=12)],[x,dict(t,joint_nE=11)]):
            with self.assertRaises(ValueError):list(gains(data))

if __name__=='__main__':unittest.main()

