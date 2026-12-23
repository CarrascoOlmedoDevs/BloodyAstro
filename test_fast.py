from bloodyastro import Engine
import numpy as np,sys
from concurrent.futures import ThreadPoolExecutor
engine=Engine(sys.argv[1] if len(sys.argv)>1 else None)
t=np.arange(4096,dtype='d')/64
f=np.where((np.arange(len(t))%64)==0,.99,1.)
trials=[(1,.01,0),(.5,.015,0),(2,.125,0)]
a=engine.measure_many(t,f,trials)
assert a[0].inside==64 and abs(a[0].depth-.01)<1.e-12
assert a[2].inside==224
assert [engine.measure(t,f,*x) for x in trials]==a
curve=engine.prepare(t,f)
assert curve.measure_many(trials*87)==a*87
assert engine.measure_many(t,f,trials*87)==a*87
assert engine.measure_many(t[::2],f[::2],trials)==engine.prepare(t[::2],f[::2]).measure_many(trials)
f[:]=1.
assert engine.measure(t,f,*trials[0]).depth==0
assert curve.measure_many(trials)==a
with ThreadPoolExecutor(4) as pool:
    assert all(v==a for v in pool.map(lambda _:curve.measure_many(trials),range(12)))
for cases in ([],[(1,0,0)],[(1,1,0)],[(1,.01,float("nan"))],[(1,.2)],[(1,.01,0),(.5,.001,.005)]):
    try:curve.measure_many(cases)
    except ValueError:continue
    raise AssertionError(cases)
print('OK: boundary, single, batch, 261 trials, strided input, mutation, shared snapshot, validation')
engine.clear_cache()
assert engine._local.scratch is None
assert curve.measure_many(trials)==a
engine.measure_many(t,f,trials)
def fail(*args):
    raise RuntimeError("injected failure")
engine._local.scratch.evaluate=fail
try:engine.measure_many(t,f,trials)
except RuntimeError:pass
else:raise AssertionError
assert engine._local.scratch is None
assert engine.measure_many(t,f,trials)[0].depth==0
curve._buffer.evaluate=fail
try:curve.measure_many(trials)
except RuntimeError:pass
else:raise AssertionError
assert curve._buffer is None
print("OK: cache reset, injected runtime failure and recovery")
