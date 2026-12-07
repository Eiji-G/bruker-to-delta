import unittest
import numpy as np
from convert import convert

class ConversionTest(unittest.TestCase):
    def test_synthetic(self):
        n=256; t=np.arange(n); c=np.exp(-t/50)*np.exp(2j*np.pi*0.17*t)
        raw=np.column_stack((c.real,c.imag)).astype('<f8').tobytes()
        p=dict(NUC1='<1H>',AQ_mod='3',BYTORDA='0',DTYPA='2',TD=str(2*n),GRPDLY='0',SW_h='4000',SFO1='400',O1='2000')
        ref=np.abs(np.fft.fftshift(np.fft.ifft(c)))
        pr=dict(SI=str(n),DTYPP='2',BYTORDP='0',SF='400')
        b,q=convert(raw,p,(ref.astype('<f8').tobytes(),pr))
        self.assertEqual(len(b),2048+8*n)
        self.assertGreater(q['direction_correlations'][0],.99)
        np.testing.assert_allclose(np.frombuffer(b,'<f4')[512:512+n],c.real,atol=1e-7)
        with self.assertRaises(ValueError): convert(raw,p,(ref[::-1].astype('<f8').tobytes(),pr))
        with self.assertRaises(ValueError): convert(raw,dict(p,GRPDLY='1.5'))
        with self.assertRaises(ValueError): convert(raw,dict(p,NUC1='<13C>'))
