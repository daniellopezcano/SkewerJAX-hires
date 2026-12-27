# Changelog

## Unreleased

- `measurements.statistics` no longer fails where the data folder cannot be written (a copy of another user): it returns the result and says that it was not saved.
- `docs/data.md`: how to use a copy that belongs to another user.

## 0.1.0 (2026-12-26)

- The skewers of TNG50-2, snapshot 25: Lyα, Si III 1206, Si II 1193 and 1190, 1024² per axis, 2 km/s pixels (`scripts/run_skewers.py`).
- The mean flux of every line and P1D of the autos, crosses and total, in six treatments of the metals (`measurements.TREATMENTS`), with jackknife errors.
- The notebook, its figures (`docs/figures/`), and the products for a fit.
- `docs/`: the method and the choice of the mean flux of the metals, the conventions, the data.
- `scripts/run_all.sh`: the skewers, P1D and the notebook, one after the other, resumable.
