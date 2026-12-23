from bloodyastro import IndexedEngine
import boxcy, time, random, json, statistics, numpy as np
rng=np.random.default_rng(814)
order=random.Random(826)
engine=IndexedEngine('libkernel.so')
n=64795
t=np.arange(n)*.02043365+rng.uniform(-.0001,.0001,n)
f=1.+rng.normal(0,.0007,n)-.005*(np.abs(t/2.341-np.rint(t/2.341))<.07/2.341)
out={}
for name,lo,hi in [('mixed',2,100),('short',1,5)]:
    cases=np.column_stack([np.linspace(lo,hi,10000),rng.uniform(.09,.2,10000),rng.uniform(-1,1,10000)])
    def cy():
        return [boxcy.evaluate(t,f,p,d,e) for p,d,e in cases]
    curve=engine.prepare(t,f)
    fn={'cython':cy,'indexed':lambda:engine.measure_many(t,f,cases),'ready':lambda:curve.measure_many(cases),'setup':lambda:engine.prepare(t,f)}
    ref=cy()
    vals={k:[] for k in fn}
    err=0.
    for i in range(-1,5):
        ks=list(fn)
        order.shuffle(ks)
        for k in ks:
            start=time.perf_counter_ns()
            v=fn[k]()
            ms=(time.perf_counter_ns()-start)/1e6
            if i>=0: vals[k].append(ms)
            if k in ('indexed','ready'):
                assert len(v)==len(ref)
                for x,y in zip(ref,v):
                    assert x[1:]==(y.inside,y.outside)
                    err=max(err,abs(x[0]-y.depth))
                assert err<1e-10
    med={k:statistics.median(v) for k,v in vals.items()}
    out[name]=dict(ms=vals,median_ms=med,ratio=med['cython']/med['indexed'],error=err)
    print(name,med,out[name]['ratio'],err,flush=True)
    open('bench.json','w').write(json.dumps(out,indent=2))
