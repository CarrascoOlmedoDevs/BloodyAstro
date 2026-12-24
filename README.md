# BloodyAstro

![BloodyAstro — Transit photometry in Blood](docs/bloodyastro.svg)

[![Written in Blood](https://img.shields.io/badge/Source-100%25%20Blood-b90b2e)](src/) [![Blood Tools community package](https://img.shields.io/badge/Blood%20Tools-Community%20Package-c81c3c)](https://blood.tools/community/1509349948) [![MIT](https://img.shields.io/badge/License-MIT-385579)](LICENSE)

<a href="https://blood.tools/developers/CarrascoOlmedoDevs"><img alt="Blood Tools · The First 100 #002" src="https://blood.tools/badges/founder/002.svg" height="26"></a>

**Search light curves for periodic dips and measure transit depths.** The library, command-line interface, CSV reader, parallel search, tests and benchmarks are written in [Blood](https://blood-lang.org/). The native executable runs without Python, NumPy, Astropy or a WebAssembly runtime.

**Coming from Python?** The [python-v1 branch](https://github.com/CarrascoOlmedoDevs/BloodyAstro/tree/python-v1) preserves the previous Python API, Wasm modules, Linux libraries and benchmarks. Pin [d36ccb0](https://github.com/CarrascoOlmedoDevs/BloodyAstro/commit/d36ccb081daafe4cc48c13d7f431871f5d99bb96) for reproducibility. The native CLI replaces the Python entry points on main.

## First transit search

Tested on Windows x86-64 with Blood 0.0.21 and Clang 20.1.8. Use a configured local Blood toolchain. The following commands run from PowerShell.

```powershell
git clone https://github.com/CarrascoOlmedoDevs/BloodyAstro.git
cd BloodyAstro
blood check
blood test --release
blood build bloodyastro.main --opt 3 -o bloodyastro.exe
.\bloodyastro.exe demo
```

The demo simulates a 1% dip every three days over 60 days. It evaluates 401 periods and three durations. The strongest period is **3.0 days**. A peak suggests a candidate. Stellar variability, eclipsing binaries and harmonics can also produce repeating dips.

## Analyze a CSV

Use the [sample curve](docs/example.csv) or supply UTF-8 numeric rows with an optional exact header of `time,flux` or `time,flux,error`. Keep all times in one unit. Each row must have the same number of columns. Quoted fields and missing values are unsupported. The program reads the complete file into memory.

```powershell
.\bloodyastro.exe search docs/example.csv "0.9,1,1.1" "0.1,0.2" 2 10
.\bloodyastro.exe direct docs/example.csv "1,0.1,0"
.\bloodyastro.exe indexed docs/example.csv "1,0.1,0"
```

| Command | Arguments after the curve path | Output |
| --- | --- | --- |
| `search` | Periods, durations, optional partitions (1–12, default 1), optional oversampling (1–1000, default 10) | One best box per period, preserving input order |
| `direct` | One or more period, duration, epoch triples | Depth, inside count, outside count |
| `indexed` | Same triples, with sorted timestamps | Same quantities using prefix sums and binary searches |

Pass comma-separated lists or a quoted file reference such as `"@periods.csv"`. Grid files contain numbers separated by commas or newlines, without a header. Keep each fixed-window triple on one line. The sample has three measurements inside the one-day transit and nine outside. Both fixed-window engines return a depth of approximately 0.01.

## How it works

The [Blood API](src/photometry.blood) exposes `power` and `measure`. Invalid inputs or an unsolvable trial reject the batch and return an empty vector. The CLI writes diagnostics to stderr and exits with status 2. A write failure returns 1.

- **[Weighted BLS](src/weighted.blood)** centers flux at the median, uses inverse-variance weights and folds observations by period. Missing errors select unit weights. Provided uncertainties must be finite and positive. The likelihood search uses the Blood task pool for independent period partitions. The runtime controls the physical thread count.
- **[Direct photometry](src/direct.blood)** scans each observation. The strict transit window excludes both endpoints. Depth is the unweighted mean outside minus the mean inside.
- **[Indexed photometry](src/indexed.blood)** centers flux and builds a prefix sum once per batch. For each cycle it finds the boundaries by binary search. Use the direct engine for unsorted data, extreme epoch offsets or very short periods.

The search returns eight numbers per period in CSV order, `period,power,depth,depth_err,duration,transit_time,depth_snr,log_likelihood`. The time is the fitted center relative to the first cycle starting at the minimum timestamp. Only the likelihood objective is implemented. Keep durations positive and shorter than every trial period. The search caps phase bins at ten million and applies a 32-million-element workspace estimate.

The following excerpt from the [parallel search](src/photometry.blood) partitions the period grid without changing output order.

```blood
let parts = std.tasks.par_map(indices.view_of(), |i: u64| -> Vec<f64> {
    chunk(data.view_of(), periods, durations, step, pad, origin, i * periods.len / jobs, (i + 1) * periods.len / jobs)
})
```

## Validation and timing

```sh
blood test --release
blood lint
blood bench --samples 11 --warmup-ms 100 --min-ms 50 src/bench.blood
```

[Six native tests](src/photometry_tests.blood) cover injected transit recovery, serial and parallel agreement, strict boundaries, repeated timestamps, invalid inputs, CSV parsing and 1,024 direct versus indexed trials.

![Native Blood benchmarks with median wall time in milliseconds](docs/benchmarks.svg)

| Native benchmark | Median | p95 | Peak RSS |
| --- | ---: | ---: | ---: |
| Direct, 256 windows | 4.546 ms | 4.636 ms | 3.7 MiB |
| Indexed, 256 windows | 1.137 ms | 1.147 ms | 4.1 MiB |
| Weighted BLS, 401 periods | 5.319 ms | 5.622 ms | 3.6 MiB |

Single Windows x86-64 run on a Ryzen 5 5600G with Blood 0.0.21, release optimization. [Direct and indexed](src/bench.blood) use the same 16,384 points and 256 trials. Indexed timing includes prefix preparation. BLS times one serial search chunk on 3,000 preprocessed samples and three durations. These microbenchmarks exclude CSV I/O. They do not measure a speedup over Python or end-to-end Umbra throughput.

### External cross-checks

The validation harness used the [previous bindings](https://github.com/CarrascoOlmedoDevs/BloodyAstro/tree/python-v1) outside this package. The comparison used all eight output fields, including the duplicate likelihood field.

- The [seeded synthetic case](https://github.com/CarrascoOlmedoDevs/BloodyAstro/blob/python-v1/test_bls.py) used 5,500 samples, 321 periods, four durations, weighted and unweighted inputs, oversampling 5 and 10, and 1, 4 and 6 partitions. All 30,816 values matched the previous implementation bit for bit and agreed with Astropy within absolute and relative tolerances of 1e-12.
- A local regression used 162 private curves with 9,711,377 measurements. Each curve used 97 geometrically spaced periods from 0.5 to 100 days, durations of 0.05, 0.10, 0.15 and 0.25 days, four partitions and oversampling 10. All 125,712 values matched the previous Wasm implementation bit for bit. Raw observations are excluded. This checks that specific grid only.

## License and attribution

Original contributions are [MIT licensed](LICENSE). The weighted BLS implementation follows Astropy 6.1.7. Preserve its [BSD license and attribution](ASTROPY-LICENSE.rst) with derived source and binaries.

Built by [CarrascoOlmedoDevs](https://github.com/CarrascoOlmedoDevs). Independent community project, unaffiliated with the Blood language team.
