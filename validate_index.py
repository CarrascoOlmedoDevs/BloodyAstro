from indexed.bloodyastro import IndexedEngine
from bloodyastro import Engine
from pathlib import Path
import numpy as np,sys,json,time
a=Engine()
b=IndexedEngine()
err=0.
total=0
def check(t,f,tr):
    global total,err
    x=a.prepare(t,f).measure_many(tr)
    start=time.perf_counter()
    y=b.prepare(t,f).measure_many(tr)
    elapsed=time.perf_counter()-start
    assert len(x)==len(y)==len(tr)
    for u,v in zip(x,y):
        assert (u.inside,u.outside)==(v.inside,v.outside),(u,v)
        err=max(err,abs(u.depth-v.depth))
    assert err<1e-10
    total+=len(tr)
    return elapsed
edges=np.array([-2.125,-1.875,-.125,.125,1.875,2.125])
t=np.sort(np.r_[edges,edges,np.nextafter(edges,np.inf),np.nextafter(edges,-np.inf),0.,1.])
check(t,np.arange(len(t),dtype='d'),[(2,.25,0.)]*4097)
for t,f,tr in [([1,0],[1,1],(2,.25,0)),([0,1],[1,1],(1,.25,0)),([0,1],[1,1],(.001,.0001,0)),([0,1],[1,1],(2,.1,1e15))]:
    try:b.measure(t,f,*tr)
    except ValueError:pass
    else:raise AssertionError
files=sorted(Path(sys.argv[1]).glob('KIC_*.npz'))
assert files
rng=np.random.default_rng(814)
for j,file in enumerate(files):
    with np.load(file,allow_pickle=False) as z:t,f=z['time'],z['flux']
    ok=np.isfinite(t)&np.isfinite(f)
    t,f=t[ok],f[ok]
    if j==0:
        tr=np.column_stack([np.linspace(2,100,10000),rng.uniform(.09,.2,10000),rng.uniform(-1,1,10000)+t[0]])
        seconds=check(t,f,tr)
        print('10k',seconds,err,flush=True)
    check(t,f,[(p,.15,t[0]) for p in np.linspace(1,100,20)])
print(len(files),total,err)
Path('indexed/validation.json').write_text(json.dumps(dict(curves=len(files),trials_including_edges=total,max_abs_error=err,first_curve_10000_seconds=seconds),indent=2))
