import numpy as np,sys,json,time,random,statistics
from bloodyastro import Engine
import boxcy
rng=np.random.default_rng(20261223)
order=random.Random(826)
engine=Engine('libkernel.so')
results={}
for n in (4096,64795,250000):
    t=np.arange(n)*.02043365+rng.uniform(-.0001,.0001,n)
    f=1.+rng.normal(0,.0007,n)-.005*(np.abs(t/2.341-np.rint(t/2.341))<.07/2.341)
    tr=[(2.341,.14,0.),(4.7501,.23,1.01),(9.215,.35,2.1)]
    prepared=engine.prepare(t,f)
    def cy():
        if not np.isfinite(t).all() or not np.isfinite(f).all():raise ValueError
        return [boxcy.evaluate(t,f,p,d,e) for p,d,e in tr]
    funcs={'cython':cy,'batch':lambda:engine.measure_many(t,f,tr),'prepared':lambda:prepared.measure_many(tr)}
    for x,y in zip(cy(),funcs['batch']()):
        assert x[1:]==(y.inside,y.outside) and abs(x[0]-y.depth)<1e-10
    vals={k:[] for k in funcs}
    for _ in range(51):
        keys=list(funcs);order.shuffle(keys)
        for k in keys:
            start=time.perf_counter_ns();funcs[k]();vals[k].append((time.perf_counter_ns()-start)/1e6)
    results[n]=vals
    print(n,{k:(round(statistics.median(v),4),round(sum(v),3)) for k,v in vals.items()})
open('native_batch.json','w').write(json.dumps(results))
