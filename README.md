# SkewerJAX-hires

[![ci](https://github.com/daniellopezcano/SkewerJAX-hires/actions/workflows/ci.yml/badge.svg)](https://github.com/daniellopezcano/SkewerJAX-hires/actions/workflows/ci.yml)
[![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**What does the metal contamination of the Lyman-α forest look like on small scales, from k = 4 to 8 cMpc⁻¹, beyond the reach of DESI DR1?** This repository measures the one-dimensional power spectrum (P1D) of
Lyα, Si III 1206 and the Si II doublet (1190, 1193) in the simulation TNG50-2 at z = 3: every auto, every cross and the total, with the mean flux of each line set from DESI DR1.

![The total P1D against DESI DR1, and over the Lyα auto](docs/figures/P1D_totals.png)

| you want | go to |
|---|---|
| the P1D, to fit a model | [`products/`](products/README.md): text tables and one `.npz` |
| what was done, which mean flux, and why there are several versions | [`docs/method.md`](docs/method.md) |
| the figures and the code that makes them | [`notebooks/01_p1d_TNG50-2.ipynb`](notebooks/01_p1d_TNG50-2.ipynb), images in [`docs/figures/`](docs/figures) |
| the skewers (105 GB): copy, read, recompute | [`docs/data.md`](docs/data.md) |
| the definitions | [`docs/conventions.md`](docs/conventions.md) |

## Results

From 3 × 1024² skewers (the full lattice along each axis of the box).

- **From 4 to 8 cMpc⁻¹ the metals matter through themselves, not through Lyα.** The Lyα–metal crosses almost vanish there; the metal autos, Si III × Si II and the oscillation of the Si II doublet remain.
- **The metals' power falls with k much more slowly than Lyα's.** The Si III auto grows from 5 % of the Lyα auto at 4 cMpc⁻¹ to 13 % at 8 (`dr1`). A model where a metal is a constant times Lyα cannot follow that.
- **How much they add depends on the mean flux of the metals, which nobody has measured.** DR1 measures that of Lyα; for the metals it constrains their correlation with Lyα. Hence three versions
  ([why](docs/method.md)):

| version | mean flux of Lyα | of Si III, Si II 1193, 1190 | total / Lyα auto, 4–8 cMpc⁻¹ | at 8 cMpc⁻¹ |
|---|---|---|---|---|
| `dr1`: the metals at the mean flux derived from DR1's fit | 0.6831 | 0.9803, 0.9828, 0.9830 | 1.28 | 1.49 |
| `dr1_cross`: the metals at the correlation with Lyα that DR1 fits | 0.6831 | 0.9959, 0.9962, 0.9970 | 1.08 | 1.16 |
| `lya_only`: the metals as simulated | 0.6831 | 0.9976, 0.9994, 0.9995 | 1.03 | 1.05 |

The share of each term in the total of `dr1` (averages over 7 modes; the rest are products of lines):

| k [cMpc⁻¹] | Lyα auto | Si III auto | Si II auto (doublet) | Lyα × Si III | Lyα × Si II | Si III × Si II |
|---|---|---|---|---|---|---|
| 1 | 83.1 % | 4.3 % | 5.8 % | 0.6 % | 1.3 % | 5.3 % |
| 4 | 89.3 % | 4.3 % | 4.0 % | 0.1 % | 0.1 % | −4.5 % |
| 6 | 81.3 % | 6.0 % | 5.9 % | 0.0 % | −0.3 % | 0.3 % |
| 8 | 67.4 % | 9.0 % | 9.2 % | −0.2 % | −0.1 % | 8.3 % |

## Use the P1D

No installation needed:

```python
import numpy as np

d = np.load("products/p1d_TNG50-2_z3.01.npz")
k = d["k_cMpc"]                                              # cMpc^-1; d["k"] in s/km
total, lya = d["dr1_cross/total"], d["dr1_cross/Lya"]        # P1D in km/s; dr1/..., lya_only/... the other versions
error = d["dr1_cross/err_total"]
```

Read [`products/README.md`](products/README.md) before fitting: it explains every column, and the crosses must be modelled at exactly the tabulated k. The same numbers are in the text tables (`np.loadtxt`; the last line of the header names the columns).

## Installation

Linux, git and conda. Needed only to run the notebook or to compute.

```bash
git clone https://github.com/daniellopezcano/SkewerJAX-hires.git
cd SkewerJAX-hires
bash scripts/install.sh            # --env NAME: another environment name. Safe to run again
conda activate sjx-hires
```

It clones the three packages this one needs next to it when they are missing ([SkewerJAX-core](https://github.com/daniellopezcano/SkewerJAX-core): τ; [SkewerJAX-stats](https://github.com/daniellopezcano/SkewerJAX-stats): the
statistics and the DESI DR1 data; [SkewerJAX-convergence](https://github.com/daniellopezcano/SkewerJAX-convergence): the store of skewers), creates the conda environment `sjx-hires`, registers the notebook's kernel and runs the tests.

## Run the notebook

It reads stored skewers and computes no τ, on a CPU:

```bash
export SKEWERJAX_HIRES=/path/to/SKEWERS_hires      # where the skewers are (docs/data.md)
cd notebooks && jupyter lab                        # 01_p1d_TNG50-2.ipynb, kernel sjx-hires
```

`SKEWERJAX_HIRES_N_SK=64` in the environment uses 64² skewers per axis instead of 1024², for a quick look. With the statistics copied with the data, it runs in under a minute; without them it measures them first (23 minutes).
If the skewers belong to another user, permission to read them is enough: [`docs/data.md`](docs/data.md#use-a-copy-that-belongs-to-another-user), which also says how to compute them again.

**Separations of lines.** The box is shorter than most separations between the lines, so the correlation function of the total shows them in the wrong place (Lyα–Si III at 1692 km/s instead of 2270); the notebook warns of it. `XI_LAGS = "true"` in its
first cell shows every pair at its true separation: [`docs/conventions.md`](docs/conventions.md). The P1D is not affected.

| variable | default | what |
|---|---|---|
| `SKEWERJAX_HIRES` | `/home/STORAGE/SKEWERS_hires` | the skewers and the cached statistics |
| `SKEWERJAX_HIRES_XI_LAGS` | `folded` | `true`: the notebook shows ξ on the true separations of the lines |
| `SKEWERJAX_DATA` | `/home/STORAGE` | the TNG snapshots, read only; needed only to compute skewers |

## Layout

```
products/                        the P1D for a fit, and what each column is
notebooks/
├── 01_p1d_TNG50-2.ipynb         the mean flux, some skewers, the P1D, ξ (committed without outputs)
└── template/p1d.txt             its source
docs/                            method, conventions, data; figures/
skewerjax_hires/
├── config.py                    the simulation, the lines, the mean fluxes from DESI DR1
├── runs.py                      the stored skewers
├── measurements.py              the rescaling of τ in each version, P1D by terms, the errors
├── separations.py               the correlation functions, each pair of lines at its true separation (opt-in)
├── products.py                  the files of products/
├── plotting.py                  the figures
└── paths.py                     where the data are
scripts/
├── install.sh                   the installation
├── run_skewers.py               plan, run (GPU, resumable), stats, xi3d (optional)
├── run_all.sh                   everything in order, resumable
├── make_notebook.py             the notebook from its source
└── rsync_exclude.txt            what not to copy with the data
tests/                           on a small synthetic store
```

## Development

```bash
python -m pytest                          # seconds, on a CPU, no simulation needed
python scripts/make_notebook.py           # after editing notebooks/template/p1d.txt
pre-commit install && pre-commit run --all-files
```

GitHub Actions runs the hooks and the tests on every push.

## Citation and license

MIT ([LICENSE](LICENSE)). If you use this, please cite the repository ([CITATION.cff](CITATION.cff)) and the sources of its inputs, listed in [NOTICE](NOTICE): the IllustrisTNG simulations and the DESI DR1 P1D analysis.
