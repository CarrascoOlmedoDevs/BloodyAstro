"""Offline checks for the weighted Blood implementation."""
import unittest
import numpy as np
from astropy.timeseries import BoxLeastSquares
from bloodyastro_bls import BloodBLS

class WeightedSearch(unittest.TestCase):
    def test_grid(self):
        rng=np.random.default_rng(42)
        time=np.sort(rng.uniform(100,185,5500))
        errors=rng.uniform(.0003,.001,len(time))
        flux=1+rng.normal(0,errors)
        flux[np.abs((time-100.02+1.5)%3-1.5)<.065]-=.012
        periods=np.linspace(2.5,3.5,321)
        durations=[.05,.1,.15,.25]
        for dy in (errors,None):
            args=time,flux,dy
            for workers in (1,4,6):
                model=BloodBLS(*args,workers=workers)
                try:
                    for pad in (5,10):
                        a=BoxLeastSquares(*args).power(periods,durations,oversample=pad)
                        b=model.power(periods,durations,oversample=pad)
                        for k in a:
                            if k!='objective':np.testing.assert_allclose(a[k],b[k],rtol=1.e-12,atol=1.e-12)
                        self.assertLessEqual(abs(periods[np.argmax(b.power)]-3),.005)
                finally:model.close()

    def test_invalid_inputs(self):
        for dy in ([1,0],[1,np.nan],[-1,1]):
            with self.assertRaises(ValueError):BloodBLS([0,1],[1,1],dy)
        for args in (([1],[1]),([2],[0]),([],[.2]),([1],[1e-12])):
            with self.assertRaises(ValueError):BloodBLS([0,1],[1,1]).power(*args)
        with self.assertRaises(ValueError):BloodBLS([0,1],[1,1]).power([1],[.1],objective='snr')

if __name__=='__main__':unittest.main(verbosity=2)
