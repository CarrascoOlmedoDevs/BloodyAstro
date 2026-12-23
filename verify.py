from bloodyastro import Engine
from pathlib import Path
import numpy as np
import sys
kernel=Engine(sys.argv[1] if len(sys.argv)>1 else None)
t=np.arange(100,dtype=float)*.01
flux=np.where(np.arange(100)%20==0,.99,1.)
a=kernel.measure(t,flux,.2,.01,0.)
assert a.inside==5 and abs(a.depth-.01)<1.e-12
print('Synthetic signal OK',a)
for data in [([],[],1,.1,0),([0],[1],1,.1,0),([0],[1,1],1,.1,0),([0,1],[1,np.nan],2,.1,0),([0,1],[1,1],1,2,0)]:
    try:kernel.measure(*data)
    except ValueError:continue
    raise AssertionError('Expected invalid input to fail')
print('Five invalid cases OK')
if len(sys.argv)>2:
    from astropy.timeseries import BoxLeastSquares
    with np.load(sys.argv[2],allow_pickle=False) as d:t,f=d['time'],d['flux']
    valid=np.isfinite(t)&np.isfinite(f)
    t=t[valid]; f=f[valid]
    model=BoxLeastSquares(t,f)
    for p,d,e in [(2.341,.14,t[0]),(4.7501,.23,t[100]),(9.215,.35,t[120])]:
        a=kernel.measure(t,f,p,d,e)
        mask=model.transit_mask(t,p,d,e)
        ref=f[~mask].mean()-f[mask].mean()
        assert a.inside==int(mask.sum()) and np.isclose(a.depth,ref,rtol=1.e-8,atol=1.e-10),(a,ref)
        print('Kepler sample count',len(t),'trial',p,'in box',a.inside,'absolute difference',abs(a.depth-ref))
