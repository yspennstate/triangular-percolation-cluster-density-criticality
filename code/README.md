# Programs for "On the cluster density of planar percolation at criticality"

All programs use only the Python 3 standard library (tested with Python 3.8).
Run them from the directory containing `main.tex`; outputs go to `data/`.

| Command | Output | Used in |
|---|---|---|
| `python3 code/exact_checks.py data/exact_checks.json` | `data/exact_checks.json` | Remarks 2.2, 2.3, 3.4, 5.4: `p(1-p)^6 = 1/128` at 1/2; `phi(1/2+t) = -t/2 + 2t^3`, `phi'(1/2) = -1/2`, `phi''(1/2) = 0`, `phi''' = 12`; exponents 4/3, 8/3, `nu = 4/3`, `-1/3`; the constants 27/80 and 27/28; `sum C^(1+j)/j! = C e^C`; root test for `C^(j-2) delta^(-j) / j!` |
| `python3 code/series.py 10 data/series_n10.json` | `data/series_n10.json` | Remark 2.3: fixed-animal counts (OEIS A001207) and the series of `kappa(p)` to `p^10`, compared with `phi(p) + kappa(1-p)` |
| `python3 code/mc_torus.py 1024 100 20261208 0.5 --out data/mc_torus_p0.5_L1024.json` | `data/mc_torus_p0.5_L1024.json` | Remarks 2.2 and 2.6: `kappa(1/2)` on the torus; `E_{1/2} N(0)` (= 5/4 by Lemma 2.4) |
| `python3 code/mc_torus.py 1024 60 7 0.47 0.53 --out data/mc_torus_coupled_0.47_0.53_L1024.json` | `data/mc_torus_coupled_0.47_0.53_L1024.json` | Remarks 2.3 and 2.6: coupled difference `kappa(0.53) - kappa(0.47)` against `phi(0.53)`; torus derivatives at 0.47 and 0.53 |
| `python3 code/mc_large_clusters.py 2048 24 11 4 8 16 32 64 128 --out data/mc_large_clusters_N2048.json` | `data/mc_large_clusters_N2048.json` | Remark 4.5: `R^2 kappa_{>=R}(1/2)` |

Run times on one core: exact checks and series about 3 s; `mc_torus.py` about 80–130 s per run, depending on the machine;
`mc_large_clusters.py` about 50 s. Random seeds are fixed, so reruns reproduce the
outputs exactly with the same Python version (`random.Random` is stable across 3.x).
