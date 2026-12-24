# Weighted box least squares

The Blood kernel bins observations by phase, accumulates weighted flux and inverse variance, and scans durations and phase offsets for a positive depth. It follows the fast BLS likelihood implementation in Astropy 6.1.7, including its boundary conventions. See [the Astropy license](ASTROPY-LICENSE.rst). Python partitions periods across independent Wasm instances. Only the likelihood objective on finite numeric arrays is supported. Use one time unit for the timestamps, durations and periods. Input uncertainties must be positive.

```python
import numpy as np
from bloodyastro_bls import BloodBLS

t = np.arange(0, 60, .02)
y = 1. - .01 * (np.abs((t + 1.5) % 3 - 1.5) < .07)
model = BloodBLS(t, y, np.full_like(t, .001), workers=4)
try:
    result = model.power(np.linspace(2.5, 3.5, 401), [.08, .14, .2])
    peak = result.power.argmax()
    print(result.period[peak], result.duration[peak], result.transit_time[peak])
finally:
    model.close()
```

From the repository root, run `python test_bls.py` for synthetic recovery and numerical comparisons against Astropy. Rebuild inside this directory using `bash build.sh` with Blood 0.0.20. The compiled WebAssembly module is included. This module returns the best tested box per period. Harmonic screening, candidate selection, refinement, automatic thread budgeting and fallback to Astropy are handled by the separate Umbra integration.

## Integration measurements

On 162 cached Kepler curves, Umbra compared Astropy with this backend at 1, 4 and 6 threads. Each star ran all four modes on the same host, rotating order across seven Windows hosts. Each initial grid used 30,000 geometric periods and five durations with adaptive refinement of up to 12 peaks and their eligible harmonics. Timing covered the search on loaded curves. It excluded downloads, initial module compilation, preprocessing and classification. The eight numerical arrays of the initial periodogram and the ordered candidate fields matched Astropy for every curve. The 3,361 returned candidates include aliases and are not confirmed planets.

| Backend | Median wall time (s) | Median paired speedup | Faster than Astropy |
| --- | ---: | ---: | ---: |
| Astropy 6.1.7 | 31.75 | 1.00× | — |
| Blood, 1 thread | 36.30 | 0.97× | 59/162 |
| Blood, 4 threads | 12.27 | 2.83× | 162/162 |
| Blood, 6 threads | 9.59 | 3.67× | 162/162 |

Ratios are computed per star before taking the median. Workload, hardware and background load varied. These are aggregate measurements from a separate integration run. The private curves and Umbra pipeline are not included. The synthetic tests reproduce the correctness checks on generated data, not these integration timings.
