# The data: copy, read, recompute

The skewers are too large for git. They live in one folder, `$SKEWERJAX_HIRES` (105 GB); its paths are relative, so it works anywhere.

```
SKEWERS_hires/
├── README.md
├── _statistics/p1d_n1024_*.npz            # the measured P1D of the notebook (with it, the notebook runs in seconds)
├── _statistics/xi3d_n256_axis*_*.npz      # optional: the 3D correlation functions of its Part E
└── TNG50-2/snap_025/axis_{1,2,3}/2bcb0e9b4e/
    ├── config.json                        # everything about the run: box, redshift, lines, pixels, options, versions
    ├── runs/                              # one record per run
    └── skewers/batch_*.h5                 # about 1000 skewers each
```

Axis 1, 2, 3 = x, y, z. Each batch file holds, for its m skewers:

| dataset | shape | what |
|---|---|---|
| `tau/HI-LyA`, `tau/SiIII-1206`, `tau/SiII-1193`, `tau/SiII-1190` | (m, 1980) float32 | optical depth **as simulated: not rescaled** |
| `indices` | (m, 2) | the place on the lattice; divide by 4 to get 0 … 1023 |
| `positions` | (m, 3) | where the skewer starts [cMpc] |

Pixels: v = (i + ½) × 2.00078 km/s, periodic with 3961.55 km/s. All lines are on the velocity axis of Lyα: gas that absorbs in Lyα at v absorbs in line j at v − Δv_j.

## Read it

With h5py alone:

```python
import glob, h5py, numpy as np

A = {"HI-LyA": 0.404752, "SiIII-1206": 4.93547, "SiII-1193": 135.859, "SiII-1190": 135.859}   # dr1_cross; docs/method.md has the others
f = sorted(glob.glob("SKEWERS_hires/TNG50-2/snap_025/axis_3/2bcb0e9b4e/skewers/batch_*.h5"))[0]
with h5py.File(f) as h:
    F = {line: np.exp(-a * h[f"tau/{line}"][:]) for line, a in A.items()}
F_total = np.prod(list(F.values()), axis=0)
```

With this package, any sub-lattice (all four lines of 1024² skewers take 33 GB of memory):

```python
from skewerjax_hires.runs import open_dataset

s = open_dataset(axis=3).load(64)       # s.tau (4 lines, 64², 1980 pixels), s.v [km/s], s.positions [cMpc], s.line_ids
```

A regular sub-lattice, not a set of files, is a fair sample: each file covers one patch of the box.

## Copy it

From the machine that has it (`-n` first shows what would be copied; the same command resumes an interrupted copy):

```bash
rsync -avhP --chmod=D755,F644 --exclude-from=scripts/rsync_exclude.txt  "$SKEWERJAX_HIRES"/  USER@HOST:/path/to/SKEWERS_hires/
```

`scripts/rsync_exclude.txt` leaves out the logs, the lock files and the two small pixel tests. Then, where it was copied: `export SKEWERJAX_HIRES=/path/to/SKEWERS_hires`.

## Use a copy that belongs to another user

Permission to read it is enough, and no file of the repository has to change. In your own clone:

```bash
export SKEWERJAX_HIRES=/path/to/SKEWERS_hires      # in ~/.bashrc, to keep it
bash scripts/install.sh
conda activate sjx-hires
python -c "from skewerjax_hires.runs import open_datasets; print([d.axis for d in open_datasets()])"      # [1, 2, 3], or what is missing
```

A JupyterHub does not read `~/.bashrc`. Write the path into the kernel instead, once:

```bash
python -m ipykernel install --user --name sjx-hires --display-name sjx-hires --env SKEWERJAX_HIRES /path/to/SKEWERS_hires
```

The notebook reads the 1024² statistics from the copy. Any others (64², other mean fluxes) are computed and not saved, as the folder is not yours; to keep them,
`measurements.statistics(datasets, n, cache="/a/folder/of/yours")`.

## Compute it again

Needs snapshot 25 of TNG50-2 (350 GB, https://www.tng-project.org/data) in `$SKEWERJAX_DATA/TNG50-2/snapdir_025/` and an NVIDIA GPU. On an RTX 3060: 32 minutes per axis, then 23 minutes for the P1D (CPU).

```bash
conda activate sjx-hires
python scripts/run_skewers.py plan                 # what is stored, what is missing, the space needed
screen -dmS hires bash scripts/run_all.sh          # skewers, P1D and products, notebook and figures; run again to resume
```
