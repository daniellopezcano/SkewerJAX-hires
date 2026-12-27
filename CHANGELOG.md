# Changelog

## Unreleased

- **The correlation functions, each pair of lines at its true separation** (`separations.py`, opt-in; needs SkewerJAX-stats with `line_lags`). The box, 3961.5 km/s, is shorter than most separations of the lines, so ξ of the total shows them elsewhere
  (Lyα–Si III at 1692 km/s, not 2270). `xi1d` reads them from the stored spectra; `xi3d` from 256² skewers per axis, with `scripts/run_skewers.py xi3d`.
- The notebook has a Part E: the warnings of the box, and ξ on the separations of the box (`XI_LAGS = "folded"`, the default) or of the lines (`"true"`). The P1D, the products and the stored statistics do not change.
- `measurements.statistics` no longer fails where the data folder cannot be written (a copy of another user): it returns the result and says that it was not saved.
- `docs/data.md`: how to use a copy that belongs to another user.

## 0.1.0 (2026-12-26)

- The skewers of TNG50-2, snapshot 25: Lyα, Si III 1206, Si II 1193 and 1190, 1024² per axis, 2 km/s pixels (`scripts/run_skewers.py`).
- The mean flux of every line and P1D of the autos, crosses and total, in six treatments of the metals (`measurements.TREATMENTS`), with jackknife errors.
- The notebook, its figures (`docs/figures/`), and the products for a fit.
- `docs/`: the method and the choice of the mean flux of the metals, the conventions, the data.
- `scripts/run_all.sh`: the skewers, P1D and the notebook, one after the other, resumable.
