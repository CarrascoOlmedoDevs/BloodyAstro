from indexed.bloodyastro import IndexedEngine
from bloodyastro import Engine
from concurrent.futures import ThreadPoolExecutor
import numpy as np
rng=np.random.default_rng(42)
direct=Engine()
indexed=IndexedEngine()
t=np.sort(np.r_[rng.uniform(-20,25,4000),np.repeat([0.,.125,-.125],100)])
f=rng.normal(1,.0003,len(t))
tr=np.column_stack([rng.uniform(.5,5,1024),rng.uniform(.1,.45,1024),rng.uniform(-30,60,1024)])
x=direct.measure_many(t,f,tr)
c=indexed.prepare(t,f)
f[:]=0
with ThreadPoolExecutor(4) as pool:
    for y in pool.map(c.measure_many,[tr]*4):
        assert len(y)==len(x)
        for u,v in zip(x,y):
            assert (u.inside,u.outside)==(v.inside,v.outside)
            assert abs(u.depth-v.depth)<1e-10
for t,f,tr in [([1,0],[1,1],(2,.25,0)),([0,1],[1,1],(1,.25,0)),([0,1],[1,1],(.001,.0001,0)),([0,1],[1,1],(2,.1,1e15))]:
    try:indexed.measure(t,f,*tr)
    except ValueError:pass
    else:raise AssertionError
print("OK: 1024 randomized trials, repeated times, concurrency, mutation, invalid ranges")
