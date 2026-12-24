# BloodyAstro

Search for periodic transits across periods, phases and durations with [weighted box least squares](bloodyastro_bls/README.md). The new Blood kernel supports parallel WebAssembly execution.

Measure unweighted transit depths at fixed periods, durations and epochs using Python and Blood. Choose WebAssembly or native Linux. For sorted light curves and large trial grids, see the [indexed engine and reproducible benchmark](indexed/README.md).

## Quick start

Clone the repository and run the commands from its root using Python 3.11. The original `bloodpy` and `indexed.bloodpy` imports remain available for existing scripts.

```sh
git clone https://github.com/CarrascoOlmedoDevs/BloodyAstro.git
cd BloodyAstro
python -m pip install -r requirements.txt
python test_bls.py
python test_fast.py
python test_index.py
python verify.py
```

The included speed.csv uses anonymous curve labels. Raw observations are excluded. This independent experimental project is unaffiliated with the Blood language team.

## Direct engine

Use Python 3.11 and pip install -r requirements.txt. Run python test_bls.py
python test_fast.py and python verify.py kernel.wasm from this directory. The default engine loads WebAssembly. Engine('libkernel.so') loads the supplied native Linux x86-64 build. Load trusted binaries only. Rebuild with Blood 0.0.20 and bash build.sh on Linux.

```python
import numpy as np
from bloodyastro import Engine
engine = Engine()
t = np.arange(4096) / 64
f = np.where(np.arange(len(t)) % 64 == 0, .99, 1.)
cases = [(1., .01, 0.), (2., .125, 0.)]
print(engine.measure(t, f, *cases[0]))
print(engine.measure_many(t, f, cases))
curve = engine.prepare(t, f)
print(curve.measure_many(cases))
engine.clear_cache()
```

All times use the same units. Supply finite vectors, with each row giving period, duration and epoch. Strict half-width boundary. Returns mean outside minus mean inside, plus both counts. Empty groups invalidate the batch. No weighting or period search. Use prepare for repeated scans. Release the snapshot when done. clear_cache releases the calling thread's scratch allocation. Recreate a snapshot after a runtime failure. The native ABI changed, keep the Python wrapper and binary together.

## Measurements

Run python speed.py CURVE_DIRECTORY 7 with KIC_*.npz files containing time and flux, at least 121 valid observations and both groups for each trial. This overwrites speed.csv and speed.json. Raw curves are not distributed. Original and optimized kernels have different optimization flags. The speedup includes both wrapper and build changes. The measured wrapper before cache reset and exception handling is archived as measured/bloodyastro.py. For exact wrapper reproduction use it as bloodyastro.py in a separate copy.

Windows, 162 curves, 9,711,377 samples, 486 fixed trials. One warm-up and seven randomized rounds per curve. Three trials together, excluding file reads and engine initialization. Pooled median milliseconds were 20.1122 original, 7.23885 NumPy, 6.2844 optimized single calls, 2.6033 batch including upload and 1.5658 prepared excluding snapshot creation. Median of per-curve ratios of original to batch medians was 7.55x. All counts matched Astropy transit_mask, maximum absolute depth discrepancy across methods was 2.45e-14 or less. This is not a guarantee for boundary cases or an end-to-end application benchmark.

For the separate Linux synthetic comparison use bash native-bench.sh with the build dependencies specified there. native_batch.json contains raw durations in ms. CPU quota and shared-host scheduling can affect timings. Do not compare absolute timings across machines.
