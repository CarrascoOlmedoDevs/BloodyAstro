"""Weighted fast BLS on numerical day arrays. See ASTROPY-LICENSE.rst."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
import threading
import numpy as np
import wasmtime as w
from astropy.timeseries.periodograms.bls.core import BoxLeastSquaresResults

@lru_cache(maxsize=1)
def _module():
    vm=w.Engine()
    return vm,w.Module.from_file(vm,str(Path(__file__).with_name("bls.wasm")))

class _Workspace:
    def __init__(self,size):
        vm,mod=_module()
        self.store=w.Store(vm)
        ex=w.Instance(self.store,mod,[]).exports(self.store)
        if '__wasm_call_ctors' in ex: ex['__wasm_call_ctors'](self.store)
        self.fn=ex['bls_power']
        self.mem=ex['memory']
        self.base=ex['blood_alloc'](self.store,size*8,16)
        self.capacity=size
        if self.base<=0 or self.base+8*size>self.mem.data_len(self.store):
            raise MemoryError("Blood allocation failed")
    def view(self,start,size):
        return np.frombuffer(self.mem.get_buffer_ptr(self.store,8*size,start),dtype='<f8')

_local=threading.local()

class BloodBLS:
    def __init__(self,t,y,dy=None,workers=1):
        t,y=np.asarray(t,dtype='d'),np.asarray(y,dtype='d')
        dy=np.ones_like(y) if dy is None else np.asarray(dy,dtype='d')
        if t.ndim!=1 or not t.size or t.shape!=y.shape or t.shape!=dy.shape or np.any(dy<=0):
            raise ValueError('Expected aligned arrays with positive uncertainties')
        weights=1./dy**2
        self.origin=t.min()
        self.data=np.concatenate((t-self.origin,(y-np.median(y))*weights,weights))
        if not np.isfinite(self.data).all() or not np.isfinite(dy).all():
            raise ValueError('Nonfinite BLS inputs')
        if not isinstance(workers,int) or not 1<=workers<=12: raise ValueError('Invalid worker count')
        _module()
        self.workers=workers
        self.pool=ThreadPoolExecutor(workers) if workers>1 else None
    def close(self):
        if self.pool: self.pool.shutdown()
    def _run(self,p,step,pad,widths):
        grid=np.r_[step,pad,len(widths),widths,p]
        size=2*(int(np.ceil(p.max()/step))+pad+1)
        n=self.data.size
        length=n+grid.size+size+5*p.size
        if length>32_000_000: raise MemoryError('Grid exceeds workspace limit')
        buf=getattr(_local,'buf',None)
        if buf is None or buf.capacity<length:
            buf=_local.buf=_Workspace(max(length,512000))
        a=buf.base
        b=a+8*n
        c=b+8*grid.size
        d=c+8*size
        buf.view(a,n)[:]=self.data
        buf.view(b,grid.size)[:]=grid
        try:
            rc=buf.fn(buf.store,a,n,b,grid.size,c,size,d,5*p.size)
            if rc: raise ArithmeticError(f'Blood BLS kernel error {rc}')
            out=buf.view(d,5*p.size).copy().reshape(-1,5)
            if not np.isfinite(out).all():raise ArithmeticError('Nonfinite BLS result')
            return out
        except BaseException:
            _local.buf=None
            raise
    def power(self,period,duration,objective='likelihood',oversample=10):
        p,d=[np.atleast_1d(np.asarray(x,dtype='d')) for x in (period,duration)]
        if objective!='likelihood' or not isinstance(oversample,int) or not 1<=oversample<=1000:
            raise ValueError('Use likelihood and integer oversampling from 1 to 1000')
        if any(x.ndim!=1 or not x.size or not np.isfinite(x).all() for x in (p,d)) or d.min()<=0 or d.max()>=p.min():
            raise ValueError('Invalid trial grid')
        step=d.min()/oversample
        if step<=0 or p.max()/step>1e7: raise ValueError('Too many phase bins')
        widths=np.floor(d/step+.5)
        if self.pool and p.size>=96:
            chunks=np.array_split(p,self.workers*3)
            out=np.vstack(list(self.pool.map(lambda q:self._run(q,step,oversample,widths),chunks)))
        else: out=self._run(p,step,oversample,widths)
        score,depth,var,dur,left=out.T
        err=np.sqrt(var)
        epoch=np.fmod(left+.5*dur,p)+self.origin
        return BoxLeastSquaresResults(objective,p,score,depth,err,dur,epoch,depth/err,score.copy())
