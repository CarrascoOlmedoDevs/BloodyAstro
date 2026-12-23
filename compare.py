"""Fixed-ephemeris, unweighted transit depth. No search for best period."""
import time,sys,platform,random,json,hashlib,csv,os,statistics
from pathlib import Path
from importlib.metadata import version
import numpy as np
from bloodyastro import Engine,Measurement
clock=time.perf_counter_ns
def stats(v):
 return {k:round(float(a),6) for k,a in [('median_ms',np.median(v)),('p95_ms',np.percentile(v,95)),('mean_ms',np.mean(v)),('std_ms',np.std(v)),('total_ms',np.sum(v))]}
def vector(t,f,p,d,e):
 x=(t-e)/p
 keep=np.abs(x-np.rint(x))<(d/p)*.5
 n=int(keep.sum())
 return Measurement(float(f[~keep].mean()-f[keep].mean()),n,len(t)-n)
def same(a,b):
 if (a.inside,a.outside)!=(b.inside,b.outside) or not abs(a.depth-b.depth)<1e-10:raise ArithmeticError((a,b))
 return abs(a.depth-b.depth)
def bench(cases,funcs,writer,case,reps=7):
 errors={k:0. for k in funcs}
 for trial in cases:
  ref=next(iter(funcs.values()))(*trial)
  for k,fn in funcs.items():errors[k]=max(errors[k],same(ref,fn(*trial)))
 order=list(funcs)
 for i in range(reps):
  rng.shuffle(order)
  for name in order:
   fn=funcs[name]
   start=clock()
   for trial in cases:fn(*trial)
   delta=(clock()-start)/1e6
   times[name].append(delta)
   writer.writerow([case,i,name,len(cases),round(delta,6)])
 return errors
def resident(engine,t,f):
 import wasmtime as w
 store=w.Store(engine.vm);ex=w.Instance(store,engine.mod,[]).exports(store)
 if '__wasm_call_ctors' in ex:ex['__wasm_call_ctors'](store)
 mem=ex['memory'];n=len(t);base=ex['blood_alloc'](store,n*16+48,16)
 if not base:raise MemoryError
 mid=base+n*8;end=mid+n*8
 mem.write(store,t.tobytes(),base);mem.write(store,f.tobytes(),mid)
 fn=ex['transit_depth']
 def measure(p,d,e):
  mem.write(store,np.array([p,d,e],dtype='<f8').tobytes(),end+24)
  rc=fn(store,base,n,mid,n,end+24,3,end,3)
  if rc:raise ValueError(rc)
  x=np.frombuffer(mem.read(store,end,end+24),dtype='<f8')
  return Measurement(float(x[0]),int(x[1]),int(x[2]))
 return measure
rng=random.Random(826)
times={}
if __name__=='__main__':
 from astropy.timeseries import BoxLeastSquares
 folder=Path(sys.argv[1])
 paths=sorted(folder.glob('KIC_*.npz'))
 assert paths
 start=clock();engine=Engine();init=(clock()-start)/1e6
 result=dict(machine=platform.processor(),platform=platform.platform(),python=platform.python_version(),versions={k:version(k) for k in ('numpy','astropy','wasmtime')},sha256=hashlib.sha256(Path('kernel.wasm').read_bytes()).hexdigest(),first_load_ms=init,curves=len(paths),samples=0,repetitions=7,skipped=[],errors={},trial_count=0)
 setup={'astropy':[],'resident':[]}
 with open('windows.csv','w',newline='') as dest:
  writer=csv.writer(dest);writer.writerow(['star','round','method','trials','ms'])
  for ix,path in enumerate(paths):
   with np.load(path,allow_pickle=False) as data:t,f=data['time'],data['flux']
   valid=np.isfinite(t)&np.isfinite(f);t=np.ascontiguousarray(t[valid],dtype='d');f=np.ascontiguousarray(f[valid],dtype='d')
   if len(t)<101:result['skipped'].append(path.stem);continue
   start=clock();model=BoxLeastSquares(t,f);setup['astropy'].append((clock()-start)/1e6)
   start=clock();reuse=resident(engine,t,f);setup['resident'].append((clock()-start)/1e6)
   def reference(p,d,e):
    mask=model.transit_mask(t,p,d,e);n=int(mask.sum())
    return Measurement(float(f[~mask].mean()-f[mask].mean()),n,len(t)-n)
   cases=[(2.341,.14,t[0]),(4.7501,.23,t[100]),(9.215,.35,t[120])]
   funcs=dict(astropy=reference,numpy=lambda *args:vector(t,f,*args),bloodyastro=lambda *args:engine.measure(t,f,*args),resident=reuse)
   for k in funcs:times.setdefault(k,[])
   errors=bench(cases,funcs,writer,path.stem)
   for k,v in errors.items():result['errors'][k]=max(v,result['errors'].get(k,0))
   result['samples']+=len(t);result['trial_count']+=len(cases)
 result['setup']={k:stats(v) for k,v in setup.items()}
 result['three_trials']={k:stats(v) for k,v in times.items()}
 result['batch_ms']={k:round(sum(v)/7+(sum(setup[k]) if k in setup else 0),3) for k,v in times.items()}
 Path('windows.json').write_text(json.dumps(result,indent=2))
 print(json.dumps(result))
