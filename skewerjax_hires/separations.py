"""The correlation functions of the lines in the periodic box, each pair at its true separation (opt-in; ``skewerjax_stats.line_lags``).

The period of the box, 3961.5 km/s, is shorter than most separations of the lines, so xi of the total shows them elsewhere: Si III, 2270 km/s from
Lya, at 1692; Si III and Si II 1190, 4024 km/s apart, at 62. ``box_check`` lists them and warns. ``xi1d`` and ``xi3d`` read each pair on the
period of lags centred on its own separation. P1D is not concerned: at the modes of the box it is that of the true separations.

``xi1d`` comes from the spectra of ``measurements.statistics``, no skewer is read: they hold ``N_MODES`` = 320 of the 990 modes and not k = 0, so xi1D is
known up to a constant and smoothed over about 2 pi / k_max = 12 km/s. ``xi3d`` reads the skewers of a coarser lattice (``N_3D``^2 per axis).

The terms are those of the total, F_j = delta_j / (1 + C). The autos and the crosses add up to its order 2, not to the total: the rest, terms
of three and more lines, has no separation of its own (``rest``).

``NO_LAGS``: "dr1_apart" moves the lines of Si II in the box, so its separations are not those of the lines; ``SELECTED`` leave skewers out,
which xi3D, a sum over whole lattices, cannot."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from skewerjax_hires.config import LINE_IDS
from skewerjax_hires.measurements import save
from skewerjax_hires.paths import STATS_DIR

NO_LAGS, SELECTED = ("dr1_apart",), ("dr1_nodla", "dr1_nowings")  # the treatments without true lags, and those without xi3D
VERSION_3D = 1  # of the content of the files of ``xi3d``
N_3D = 256  # skewers per side of the lattices of ``xi3d``: 0.2 cMpc apart
R_STEP, RPERP_STEP = 0.5, 0.5  # [cMpc]: the bins of |r| and of r_perp
MU_EDGES = (0.0, 0.5, 0.8, 0.95, 1.0)  # mu = r_par / r
AUTO_NAMES = {
    "HI-LyA": "Lya|Lya",
    "SiIII-1206": "SiIII|SiIII",
}  # the names of ``measurements.quantities``; the others "line|line"


def box_check(meta: dict, *, warn: bool = True) -> dict:
    """``skewerjax_stats.check_line_separations`` for the lines and the period of the box; ``meta``: that of ``measurements.statistics``."""
    from skewerjax_stats import check_line_separations

    return check_line_separations(LINE_IDS, [meta["delta_v"][x] for x in LINE_IDS], meta["period"], warn=warn)


def _summary(t: dict, meta: dict) -> dict:
    """The terms of a treatment (or of one of its axes) as the summary of ``skewerjax_stats.decompose_1d``: xi1D of the total and of every ordered
    pair of lines, xi_ab(r) = <a(v) b(v + r)>, on the centred lags of the box."""
    n, dv = int(meta["n_pix"]), float(meta["dv"])
    k = 2 * np.pi * np.arange(1, len(t["p1d"]["total"]) + 1) / meta["period"]

    def xi(P):  # xi = irfft(P^*) / dv (skewerjax_stats.fourier); the modes that are not stored: 0
        f = np.zeros(n // 2 + 1, np.complex128)
        f[1 : P.size + 1] = np.conj(P)
        return np.fft.fftshift(np.fft.irfft(f, n=n)) / dv

    pairs, terms = [], []
    for i, a in enumerate(LINE_IDS):
        for j, b in enumerate(LINE_IDS):
            if i == j:
                P = t["p1d"][AUTO_NAMES.get(a, f"{a}|{a}")]
            else:
                x, y = (a, b) if i < j else (b, a)
                q = f"{x}|{y}"
                P = (t["unshifted"][q] + 1j * t["unshifted_imag"][q]) * np.exp(1j * k * (meta["delta_v"][x] - meta["delta_v"][y]))
                P = P if i < j else P.conj()
            pairs.append((a, b))
            terms.append(xi(P))
    lags = (np.arange(n) - n // 2) * dv
    return dict(
        lags=lags,
        xi_total=xi(t["p1d"]["total"]),
        xi_terms=np.array(terms),
        pairs=np.array(pairs),
        pair_orders=np.full(len(pairs), 2),
    )


def xi1d(st: dict, treatment: str = "dr1", *, warn: bool = False) -> dict:
    """xi1D of a treatment of ``measurements.statistics``, each pair at its true separation (module docstring): the result of
    ``skewerjax_stats.line_xi1d`` (lags [km/s]; autos, crosses, order 2, rest), with ``crosses_err``, the jackknife of ``measurements``.
    ``warn``: the warnings of the box (``box_check``) again."""
    from skewerjax_stats import line_xi1d

    if treatment in NO_LAGS:
        raise ValueError(f'"{treatment}" moves the lines of Si II in the box: its separations are not those of the lines.')
    t, meta = st["treatments"][treatment], st["meta"]
    dv = [meta["delta_v"][x] for x in LINE_IDS]
    out = line_xi1d(_summary(t, meta), dv, line_ids=LINE_IDS, warn=warn)
    x = np.array([line_xi1d(_summary(s, meta), dv, line_ids=LINE_IDS, warn=False)["crosses"] for s in t["leave_one_out"]])
    return dict(out, crosses_err=np.sqrt((len(x) - 1) * np.mean((x - x.mean(0)) ** 2, 0)))


def grid_3d(meta: dict, n: int = N_3D):
    """The ``GridStatistics3D`` of ``xi3d``: the n x n lattice of an axis, the bins of this module."""
    from skewerjax_stats import lattice_grid, set_k_edges

    L = meta["L"]
    k_f, k_max = 2 * np.pi / L, np.pi * n / L
    k = set_k_edges(k_f, k_1=3.5 * k_f, k_2=k_max, k_max=k_max, dk_factor=1.0)
    e = lambda step: np.arange(0.0, L / 2 + step, step)  # noqa: E731 (lattice_grid cuts them at L / 2)
    return lattice_grid(
        n, n, meta["n_pix"], L, L / n, k_edges=k, r_edges=e(R_STEP), rperp_edges=e(max(RPERP_STEP, L / n)), xi_mu_edges=MU_EDGES
    )


def _path_3d(ds, meta: dict, n: int, scale: dict, cache) -> Path:
    key = dict(v=VERSION_3D, data=[ds.sim, ds.snap, ds.axis, ds.hash], n=n, scale=scale, r=R_STEP, rperp=RPERP_STEP, mu=MU_EDGES)
    return Path(cache) / f"xi3d_n{n}_axis{ds.axis}_{hashlib.sha1(json.dumps(key, sort_keys=True).encode()).hexdigest()[:10]}.npz"


def xi3d(
    datasets, st: dict, treatment: str = "dr1", n: int = N_3D, *, cache=STATS_DIR, compute: bool = True, log=print
) -> dict | None:
    """xi in 3D (the (r_par, r_perp) map and the wedges of mu) on the n x n lattice of every axis, each pair at its true separation:
    ``skewerjax_stats.line_xi3d``, the mean over the axes, tau rescaled by the factors of ``treatment``. One file per axis in ``cache``, so an
    interrupted run goes on where it was. An axis takes 1.5 minutes and 22 GB of memory with n = 256, 30 s and 7 GB with n = 128. The
    overflux is that of the mean flux of each axis (P1D: of the three together).

    compute=False: what is stored, or None if an axis is missing. Returns dict of the arrays of ``line_xi3d`` (r in cMpc; NaN where the box does
    not cover a bin), ``check``, and ``box_xi_map``, ``box_xi_mu``: the ordinary statistics of the total, on the separations of the box
    (``skewerjax_stats.measure_lattice``) in the bins of ``grid_3d``."""
    if treatment in (*NO_LAGS, *SELECTED):
        raise ValueError(
            f'"{treatment}" has no xi3D: the lines of Si II are moved, or skewers are left out (separations.NO_LAGS, SELECTED).'
        )
    meta, scale = st["meta"], st["treatments"][treatment]["scale"]
    each = []
    for ds in datasets:
        path = _path_3d(ds, meta, n, scale, cache) if cache else None
        if path is not None and path.exists():
            with np.load(path) as f:
                each.append({k: f[k] for k in f.files})
            continue
        if not compute:
            return None
        log(f"axis {ds.axis}: xi3D of {n}^2 skewers")
        each.append(_xi3d_axis(ds, meta, scale, n))
        if path is not None:
            save(path, log, **each[-1])
    out = {k: np.mean([x[k] for x in each], axis=0) if k.startswith(("xi_", "box_")) else each[0][k] for k in each[0]}
    out["terms"] = [tuple(map(int, p)) for p in out["terms"]]
    return dict(
        out,
        line_ids=list(LINE_IDS),
        kms_per_cMpc=float(out["kms_per_cMpc"]),
        period=float(out["period"]),
        check=box_check(meta, warn=False),
    )


def _xi3d_axis(ds, meta: dict, scale: dict, n: int) -> dict:
    from skewerjax_stats import line_xi3d, measure_lattice

    s = ds.load(n)
    F = np.empty((len(LINE_IDS) + 1, *s.tau.shape[1:]), np.float32)
    for j, x in enumerate(LINE_IDS):
        np.exp(-np.float32(scale[x]) * s.tau[j], out=F[j])
    dv = float(s.dv)
    del s
    np.prod(F[:-1], axis=0, out=F[-1])
    mean = F.mean((1, 2), dtype=np.float64)
    for f, m in zip(F, mean):  # the overflux of every line and of the total, in place
        f /= np.float32(m)
        f -= 1.0
    grid = grid_3d(meta, n)
    C = mean[-1] / np.prod(mean[:-1]) - 1
    r = line_xi3d(F[:-1], C, grid, dv, [meta["delta_v"][x] for x in LINE_IDS], line_ids=LINE_IDS, total=F[-1], warn=False)
    box = measure_lattice(F[-1], grid)
    keep = {
        k: np.asarray(v, np.float32) if k.startswith("xi_") else np.asarray(v)
        for k, v in r.items()
        if k not in ("check", "line_ids")
    }
    return dict(keep, box_xi_map=box["xi_map"], box_xi_mu=box["xi_mu"])
