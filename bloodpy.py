"""Fixed-window photometry in Blood 0.0.20. Curves and trials use the same time units."""
import ctypes as C
from dataclasses import dataclass
from pathlib import Path
import threading
import numpy as np

@dataclass(frozen=True)
class Measurement:
    depth: float
    inside: int
    outside: int

def _curve(time, flux):
    t, f = [np.require(a, dtype=np.float64, requirements=['A','C']) for a in (time, flux)]
    if t.ndim != 1 or t.shape != f.shape or not len(t) or not np.isfinite(t).all() or not np.isfinite(f).all():
        raise ValueError('Expected finite, equally sized vectors')
    return t, f

def _trials(cases):
    a = np.require(cases, dtype=np.float64, requirements=['A','C'])
    if a.ndim != 2 or a.shape[1] != 3 or not len(a):
        raise ValueError('Expected rows of (period, duration, epoch)')
    if not np.isfinite(a).all() or np.any(a[:,0] <= a[:,1]) or np.any(a[:,1] <= 0):
        raise ValueError('Use finite times and 0 < duration < period')
    return a

class _Buffer:
    def __init__(self, engine, n, rows):
        self.engine = engine
        self.n, self.rows = n, rows
        if engine.wasm:
            import wasmtime as w
            size = 16*n + 48*rows
            if size > 1<<30:
                raise MemoryError('Split the input into smaller batches')
            self.store = w.Store(engine.vm)
            ex = w.Instance(self.store, engine.mod, []).exports(self.store)
            if '__wasm_call_ctors' in ex:
                ex['__wasm_call_ctors'](self.store)
            self.fn = ex['transit_depth']
            self.mem = ex['memory']
            self.base = ex['blood_alloc'](self.store, size, 16)
            if not self.base or self.base+size > self.mem.data_len(self.store):
                raise MemoryError('Wasm allocation failed')
            self.mid = self.base+n*8
            self.args = self.mid+n*8
            self.out = self.args+rows*24

    def _copy(self, off, a):
        # The view does not escape this call. No Wasm execution during the copy.
        target = self.mem.get_buffer_ptr(self.store, a.nbytes, off)
        np.frombuffer(target, dtype='<f8')[:] = a.reshape(-1)

    def upload(self, t, f, snapshot=False):
        self.length = len(t)
        if self.engine.wasm:
            self._copy(self.base,t)
            self._copy(self.mid,f)
        elif snapshot:
            self.t, self.f = t.copy(), f.copy()

    def evaluate(self, trials, t=None, f=None):
        n = self.length
        output = np.empty_like(trials)
        for start in range(0,len(trials),self.rows):
            data = trials[start:start+self.rows].reshape(-1)
            part = output[start:start+self.rows].reshape(-1)
            if self.engine.wasm:
                self._copy(self.args,data)
                rc = self.fn(self.store,self.base,n,self.mid,n,self.args,data.size,self.out,data.size)
                if not rc:
                    part[:] = np.frombuffer(self.mem.get_buffer_ptr(self.store,data.nbytes,self.out),dtype='<f8')
            else:
                if t is None:
                    t, f = self.t, self.f
                rc = self.engine.lib.transit_depth(t,n,f,n,data,data.size,part,data.size)
                if self.engine.lib.blood_last_trap_code():
                    raise RuntimeError('Blood runtime trap')
            if rc:
                raise ValueError('Trial needs both in-transit and baseline samples' if rc==2 else 'Kernel rejected batch: '+str(rc))
        if not np.isfinite(output).all() or np.any(output[:,1]+output[:,2]!=n) or np.any(output[:,1:]<=0):
            raise ArithmeticError('Invalid result')
        return [Measurement(float(d),int(i),int(o)) for d,i,o in output]

class PreparedCurve:
    """Immutable snapshot. Repeated trials share one allocation."""
    def __init__(self, engine, t, f):
        self._lock = threading.Lock()
        self._buffer = _Buffer(engine,len(t),256)
        self._buffer.upload(t,f,True)
    def measure_many(self, cases):
        trials = _trials(cases)
        with self._lock:
            if self._buffer is None:
                raise RuntimeError('Prepare the curve again after a runtime failure')
            try:
                return self._buffer.evaluate(trials)
            except ValueError:
                raise
            except BaseException:
                self._buffer = None
                raise
    def measure(self, period, duration, epoch):
        return self.measure_many([(period,duration,epoch)])[0]

class Engine:
    def __init__(self, path=None):
        path = Path(path or Path(__file__).with_name('kernel.wasm')).resolve()
        self.wasm = path.suffix=='.wasm'
        self._local = threading.local()
        if self.wasm:
            import wasmtime as w
            self.vm = w.Engine()
            self.mod = w.Module.from_file(self.vm,str(path))
        else:
            self.lib = C.CDLL(str(path))
            arr = np.ctypeslib.ndpointer(np.float64,1,flags=('C_CONTIGUOUS','ALIGNED'))
            self.lib.transit_depth.argtypes = [arr,C.c_size_t]*4
            self.lib.transit_depth.restype = C.c_int32
            self.lib.blood_last_trap_code.restype = C.c_int32
    def prepare(self, time, flux):
        return PreparedCurve(self,*_curve(time,flux))
    def measure_many(self, time, flux, cases):
        t,f = _curve(time,flux)
        trials = _trials(cases)
        buf = getattr(self._local,'scratch',None)
        if buf is None or buf.n<len(t):
            buf = self._local.scratch = _Buffer(self,len(t),256)
        try:
            buf.upload(t,f)
            return buf.evaluate(trials,t,f)
        except ValueError:
            raise
        except BaseException:
            self.clear_cache()
            raise
    def clear_cache(self):
        """Release this thread's scratch buffer. Prepared snapshots are independent."""
        self._local.scratch = None
    def measure(self, time, flux, period, duration, epoch):
        return self.measure_many(time,flux,[(period,duration,epoch)])[0]
