# BloodyAstro

![BloodyAstro — Transit photometry in Blood](docs/bloodyastro.svg)

<p>
  <a href="bloodyastro_bls/kernel/main.blood"><img alt="Numerical kernels written in Blood" src="https://img.shields.io/badge/Kernels-Blood-b90b2e" height="26"></a>
  <a href="https://blood.tools/community/1509349948"><img alt="Blood Tools community package" src="https://img.shields.io/badge/Blood%20Tools-Community%20Package-c81c3c" height="26"></a>
  <a href="https://blood.tools/developers/CarrascoOlmedoDevs"><img alt="Blood Tools · The First 100 #002" src="https://blood.tools/badges/founder/002.svg" height="26"></a>
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/License-MIT-385579" height="26"></a>
</p>

**Find periodic dips in stellar brightness and measure their depth.** BloodyAstro runs the numerical work in [Blood](https://blood-lang.org/) and exposes it through Python and NumPy. The bundled WebAssembly modules let you try all three engines without installing the Blood compiler.

[First search](#recover-a-three-day-transit) · [Blood source](#powered-by-blood) · [Benchmarks](#performance) · [Build from source](#build-from-source)

## Where is the Blood code?

GitHub's [Linguist registry](https://github.com/github-linguist/linguist/blob/main/lib/linguist/languages.yml) currently omits `.blood` files from the language chart. The numerical kernels are written in Blood. Python handles the API, data preparation, worker scheduling, tests and benchmarks.

| Source | Files | Bytes in Git |
| --- | ---: | ---: |
| Python | 18 | 41,718 |
| **Blood** · [weighted BLS](bloodyastro_bls/kernel/main.blood) · [direct](kernel/main.blood) · [indexed](indexed/kernel/main.blood) · [original](original/kernel/main.blood) | **8** | **7,161** |
| Generated C headers | 2 | 3,464 |
| Shell | 6 | 1,838 |
| Cython | 1 | 575 |

Snapshot at [e377f99](https://github.com/CarrascoOlmedoDevs/BloodyAstro/tree/e377f99047af70dabeaae6759f69c20f333a89a7), counting tracked source and header blobs by extension. Four of the eight Blood files are package declarations. Byte counts measure source size, not execution time.

## Recover a three-day transit

A planet crossing its star can briefly block some of the light we receive. If the dip repeats, its spacing gives a candidate orbital period. This example creates 60 days of observations with a 1% dip every three days. It then asks the search to recover the period from 401 possibilities.

Use Python 3.11 in a fresh virtual environment. Run the following commands from a terminal.

```sh
git clone https://github.com/CarrascoOlmedoDevs/BloodyAstro.git
cd BloodyAstro
python -m pip install -r requirements.txt
```

Run this Python example from the repository root.

```python
import numpy as np
from bloodyastro_bls import BloodBLS

time = np.arange(0, 60, 0.02)  # days
phase = (time + 1.5) % 3.0 - 1.5
flux = 1.0 - 0.01 * (np.abs(phase) < 0.07)
errors = np.full_like(time, 0.001)

model = BloodBLS(time, flux, errors, workers=4)
try:
    result = model.power(np.linspace(2.5, 3.5, 401), [0.08, 0.14, 0.20])
    best = result.power.argmax()
    print(f"Best period: {result.period[best]:.3f} days")
finally:
    model.close()
```

Expected output is **`Best period: 3.000 days`**. The box least squares (BLS) search folds the observations at each trial period, slides a box across the folded curve and scores the best dip. Shorter error bars give an observation more weight. A peak can also come from an eclipsing binary, a harmonic or a systematic error. Confirming a planet requires additional evidence.

## Choose an engine

| Question | Python API | Execution |
| --- | --- | --- |
| Which period, duration and phase best fit the dips? | [BloodBLS](bloodyastro_bls/README.md) | Parallel Wasm, likelihood objective |
| How deep is a transit at a known epoch? | [Engine](bloodyastro.py) | Wasm or native Linux x86-64 |
| How can I evaluate many fixed windows on sorted times? | [IndexedEngine](indexed/README.md) | Wasm or native Linux x86-64 |

For a known transit, the direct engine subtracts the mean flux inside the window from the mean outside. The result also includes both sample counts.

```python
import numpy as np
from bloodyastro import Engine

time = np.arange(4096) / 64
flux = np.where(np.arange(len(time)) % 64 == 0, 0.99, 1.0)
cases = [(1.0, 0.01, 0.0), (2.0, 0.125, 0.0)]  # period, duration, epoch
engine = Engine()
print(engine.measure(time, flux, *cases[0]))
curve = engine.prepare(time, flux)
print(curve.measure_many(cases))
engine.clear_cache()
```

Use finite inputs and one time unit throughout. Fixed windows exclude points exactly on the half-width boundary. Each trial needs samples both inside and outside. For repeated scans, keep the prepared snapshot and recreate it after a runtime failure. The original `bloodpy` and `indexed.bloodpy` imports remain available.

## Powered by Blood

The [weighted kernel](bloodyastro_bls/kernel/main.blood) folds times into one period and adds two quantities to each phase bin. The first is centered flux multiplied by inverse variance. The second is inverse variance itself. Python divides the period grid among independent Wasm instances.

```blood
for i in 0u64..n {
    let time = data[i]
    let phase = time - p * (time / p).floor()
    let idx = (phase / step).to_u64() + 1
    scratch[idx] += data[n + i]
    scratch[offset + idx] += data[2 * n + i]
}
```

The [direct kernel](kernel/main.blood) instead measures the distance to the nearest transit center in cycles. This excerpt shows exactly how it classifies a sample.

```blood
let turns = (time[i] - epoch) / period
let delta = turns - (turns + 0.5).floor()
if delta.abs() < limit {
    inside += 1
    a += flux[i]
} else {
    b += flux[i]
}
```

The [indexed kernel](indexed/kernel/main.blood) uses binary searches and prefix sums to avoid scanning every sample for each trial. Very short periods can erode that advantage. Both snippets above are excerpts from the linked functions.

## Performance

![Median elapsed times for three independent workloads. Numerical values and conditions follow.](docs/benchmarks.svg)

| Workload | Comparison | BloodyAstro |
| --- | --- | --- |
| Three fixed trials per curve, Windows | Python + NumPy 7.24 ms | Batch 2.60 ms including upload, prepared 1.57 ms excluding setup |
| 10,000 fixed trials, Linux, 2–100 days | Cython scan 6,534.09 ms | Indexed native 225.77 ms including preparation |
| 10,000 fixed trials, Linux, 1–5 days | Cython scan 6,206.45 ms | Indexed native 1,060.45 ms including preparation |
| Weighted BLS in Umbra, Windows | Astropy 6.1.7 31.75 s | 36.30 s with one thread, 12.27 s with four, 9.59 s with six |

**What changes between rows?** The NumPy comparison measures data reuse and batching. The Cython comparison changes the algorithm. The Astropy comparison includes parallelism, with a slower single-thread median. These experiments cannot isolate a language or compiler speedup.

- **[Fixed windows](speed.json)** · 162 curves, 9,711,377 samples, one warmup and seven randomized rounds per curve. [Anonymized timings](speed.csv) exclude file reads and engine initialization. Counts matched Astropy's transit mask. Maximum absolute depth discrepancy was below 2.45 × 10⁻¹⁴.
- **[Indexed windows](indexed/bench.json)** · One synthetic 64,795-point curve, one warmup and five randomized rounds on a shared Linux host with a 90% CPU quota. See the [reproduction guide](indexed/README.md).
- **[Weighted search](bloodyastro_bls/README.md#integration-measurements)** · A separate Umbra integration measured 162 curves across seven Windows hosts. Six threads achieved a median paired speedup of 3.67× against Astropy. The private curves and integration pipeline are unavailable here. The bundled synthetic tests check numerical agreement independently.

## Build from source

The original build scripts target Blood 0.0.20. On Linux x86-64 with the local toolchain installed, run the scripts from their respective directories.

```sh
bash build.sh
(cd indexed && bash build.sh)
(cd bloodyastro_bls && bash build.sh)
```

The first two commands build native shared libraries and Wasm modules. The last builds the weighted Wasm module. Only load trusted binaries. Keep each wrapper paired with its own build. From the repository root, use `Engine('libkernel.so')` or `IndexedEngine('indexed/libkernel.so')` for native execution.

## Check the results

```sh
python test_bls.py
python test_fast.py
python test_index.py
python verify.py
```

The BLS suite compares weighted and unweighted periodograms against Astropy at one, four and six workers. The other tests cover strict boundaries, batching, repeated timestamps, invalid inputs and recovery from runtime failures.

For custom timing runs, use a separate checkout because the benchmark scripts overwrite their result files. Run `python speed.py CURVE_DIRECTORY 7` with local `KIC_*.npz` files containing finite `time` and `flux` arrays, at least 121 usable samples and valid groups for each trial. The [archived wrapper](measured/bloodyastro.py) predates cache recovery changes. The original and optimized builds also used different flags. For the Linux synthetic comparisons, see [native-bench.sh](native-bench.sh) and [indexed/run.sh](indexed/run.sh).

## License and attribution

Original BloodyAstro contributions are available under the [MIT License](LICENSE). The weighted BLS implementation follows Astropy 6.1.7. The [Astropy copyright and BSD license](bloodyastro_bls/ASTROPY-LICENSE.rst) continue to apply to the derived code and its binary distribution.

Built by [CarrascoOlmedoDevs](https://github.com/CarrascoOlmedoDevs). BloodyAstro is an independent community project, unaffiliated with the Blood language team.
