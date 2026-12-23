from pathlib import Path
import numpy as np,sys,json,random,csv,time,hashlib
from astropy.timeseries import BoxLeastSquares
from original.bloodyastro import Engine as V1
from bloodyastro import Engine
from compare import vector,stats,same,resident
clock=time.perf_counter_ns
v1=V1('original/kernel.wasm')
start=clock();v2=Engine('kernel.wasm');startup=(clock()-start)/1e6
rng=random.Random(826)
files=sorted(Path(sys.argv[1]).glob('KIC_*.npz'))
assert files
reps=int(sys.argv[2]) if len(sys.argv)>2 else 3
times={};err=0;points=0
with open('speed.csv','w',newline='') as fd:
 w=csv.writer(fd);w.writerow(['star','round','method','ms'])
 for idx,file in enumerate(files):
    with np.load(file,allow_pickle=False) as data:t,f=data['time'],data['flux']
    valid=np.isfinite(t)&np.isfinite(f);t=np.ascontiguousarray(t[valid],dtype='d');f=np.ascontiguousarray(f[valid],dtype='d')
    points+=len(t)
    cases=[(2.341,.14,t[0]),(4.7501,.23,t[100]),(9.215,.35,t[120])]
    model=BoxLeastSquares(t,f)
    ref=[]
    for p,d,e in cases:
        mask=model.transit_mask(t,p,d,e)
        from bloodyastro import Measurement
        ref.append(Measurement(float(f[~mask].mean()-f[mask].mean()),int(mask.sum()),int((~mask).sum())))
    curve=v2.prepare(t,f)
    funcs={'original':lambda:[v1.measure(t,f,*c) for c in cases],
           'numpy':lambda:[vector(t,f,*c) for c in cases],
           'single':lambda:[v2.measure(t,f,*c) for c in cases],
           'batch':lambda:v2.measure_many(t,f,cases),
           'prepared':lambda:curve.measure_many(cases)}
    order=list(funcs)
    for rep in range(-1,reps):
        rng.shuffle(order)
        for k in order:
            start=clock();out=funcs[k]();elapsed=(clock()-start)/1e6
            assert len(out)==len(ref)
            for x,y in zip(out,ref):err=max(err,same(x,y))
            if rep>=0:
                times.setdefault(k,[]).append(elapsed)
                w.writerow([file.stem,rep,k,elapsed])
    if idx%20==0:print(idx+1,flush=True)
summary=dict(curves=len(files),samples=points,trial_count=3*len(files),reps=reps,max_err=err,init_ms=startup,
             timings={k:stats(v) for k,v in times.items()},
             hash={k:hashlib.sha256(Path('kernel.wasm' if k=='fastbuild' else k+'/kernel.wasm').read_bytes()).hexdigest() for k in ['original','fastbuild']})
Path('speed.json').write_text(json.dumps(summary,indent=2))
print(summary)
