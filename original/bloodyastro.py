"""Blood 0.0.20 single-box photometry experiment. All times in one unit."""
from pathlib import Path
import math, ctypes as C
from dataclasses import dataclass
import numpy as np
@dataclass(frozen=True)
class Measurement:
    depth:float
    inside:int
    outside:int

class Engine:
    def __init__(self, path=None):
        path=Path(path or Path(__file__).with_name('kernel.wasm')).resolve()
        self.wasm=path.suffix=='.wasm'
        if self.wasm:
            import wasmtime as w
            self.vm=w.Engine()
            self.mod=w.Module.from_file(self.vm,str(path))
        else:
            self.lib=C.CDLL(str(path))
            arr=np.ctypeslib.ndpointer(np.float64,1,flags=('C_CONTIGUOUS','ALIGNED'))
            self.lib.transit_depth.argtypes=[arr,C.c_size_t,arr,C.c_size_t,arr,C.c_size_t,arr,C.c_size_t]
            self.lib.transit_depth.restype=C.c_int32
            self.lib.blood_last_trap_code.restype=C.c_int32
    def measure(self,time,flux,period,duration,epoch):
        t,f=[np.require(x,dtype=np.float64,requirements=['C','A']) for x in (time,flux)]
        if t.ndim!=1 or t.shape!=f.shape or not len(t) or not np.isfinite(t).all() or not np.isfinite(f).all():raise ValueError('Expected finite, equally sized vectors')
        p,d,e=map(float,(period,duration,epoch))
        if not (all(map(math.isfinite,(p,d,e))) and p>d>0):raise ValueError('Use finite times and 0 < duration < period')
        n=len(t)
        if self.wasm:
            import wasmtime as w
            store=w.Store(self.vm)
            ex=w.Instance(store,self.mod,[]).exports(store)
            if '__wasm_call_ctors' in ex:ex['__wasm_call_ctors'](store)
            mem=ex['memory']
            size=t.nbytes*2+48
            base=ex['blood_alloc'](store,size,16)
            if not base:raise MemoryError()
            mid=base+t.nbytes
            end=mid+t.nbytes
            mem.write(store,t.tobytes(),base);mem.write(store,f.tobytes(),mid)
            mem.write(store,np.array([p,d,e],dtype='<f8').tobytes(),end+24)
            rc=ex['transit_depth'](store,base,n,mid,n,end+24,3,end,3)
            out=np.frombuffer(mem.read(store,end,end+24),dtype='<f8')
        else:
            out=np.zeros(3)
            rc=self.lib.transit_depth(t,n,f,n,np.array([p,d,e]),3,out,3)
            if self.lib.blood_last_trap_code():raise RuntimeError('Blood runtime trap')
        if rc:raise ValueError('Trial needs both in-transit and baseline samples')
        if not np.isfinite(out).all() or out[1]+out[2]!=n:raise ArithmeticError('Invalid result')
        return Measurement(float(out[0]),int(out[1]),int(out[2]))
