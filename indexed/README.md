# BloodyAstro indexed photometry

From the repository root, install requirements.txt and run python test_index.py.

```python
from indexed.bloodyastro import IndexedEngine
import numpy as np
t = np.arange(64795) * .02043365
f = 1. - .005 * (np.abs(t/2.341 - np.rint(t/2.341)) < .07/2.341)
cases = np.column_stack([np.linspace(2,100,10000),np.full(10000,.14),np.zeros(10000)])
curve = IndexedEngine().prepare(t,f)
results = curve.measure_many(cases)
print(results[0])
```

Times must be sorted in nondecreasing order. Epoch, duration and period use the same units as time. Pass rows of period, duration and epoch. The indexed engine centers flux, builds a cumulative sum, then uses binary searches for the two strict boundaries in each cycle. Use the root Engine for unsorted curves, very short periods, or extreme epoch offsets. IndexedEngine rejects spans exceeding n cycles and absolute cycle indices above 1e12. Each trial requires samples both inside and outside. Floating-point cancellation is possible. This is fixed-window depth evaluation, not a phase or duration optimizer.

Use IndexedEngine('indexed/libkernel.so') on compatible Linux x86-64 hosts. Keep the two kernels separate. From indexed/ run bash build.sh with Blood 0.0.20 to rebuild. Run bash indexed/run.sh from the repository root with GCC, Python development headers, Cython and NumPy for the native comparison. This overwrites indexed/bench.json.

Linux, shared host, 90% CPU quota, one synthetic 64,795-point curve with cadence jitter. Each range has 10,000 fixed trials, one warmup, five timed rounds in randomized order. Medians include Python result creation. Indexed includes preparation. Cython scans every sample per trial. Results compare algorithms and implementations, not languages. Host scheduling can affect individual timings. See bench.json for all samples in ms. Mixed 2–100 days 28.94x and short 1–5 days 5.85x over boxcy.pyx. No data loading or engine construction timed.

On Windows, python validate_index.py CURVE_DIRECTORY checks both Wasm engines on KIC_*.npz files with time and flux. 10,000 trials on the first curve, 20 per curve across 162 files, 4097 repetitions of a strict-edge case spanning chunks. See validation.json. Raw curves not included.
