"""The mean flux and the P1D of every line, of every pair of lines and of the total, over the skewers of the three axes.

**The rescaling.** tau_j -> A_j tau_j, one factor per line for every skewer of every axis, with <exp(-A_j tau_j)> = F_bar_j (``TREATMENTS``:
what F_bar_j and which skewers). Solved on histograms of tau (SkewerJAX-convergence's ``_tau_histogram`` and ``_solve_tau_scale``).

**P1D.** T_j = exp(-A_j tau_j), T = prod_j T_j the total; delta = T / T_bar - 1 with T_bar the mean over every skewer and pixel;
P_ab(k) = (dv / N_pix) <FFT(delta_a) FFT(delta_b)^*> [km/s] on the native modes k_m = 2 pi m / v_per [s/km], the convention of
``skewerjax_stats.lattice.skewer_p1d``.

**The terms.** 1 + C = T_bar / prod_j T_bar_j. The total is exactly sum_A F_A over the subsets A of the lines, F_A = prod_{j in A} delta_j / (1 + C)
(SkewerJAX-stats, docs/decomposition.md). Everything here is a term of the total: the auto of a line is that of F_j = delta_j / (1 + C), a cross is
2 Re P_ab / (1 + C)^2, both orderings; together they are ``order 2``. ``one_plus_C`` undoes it. An ion of two lines (Si II) is the sum of its lines:
its auto includes the cross of 1193 and 1190, its cross with another ion the crosses of both lines.

**The unshifted crosses** G_ab(k) = P_ab(k) exp(-i k (Dv_a - Dv_b)): the cross of the two lines with both on the velocity of the gas, without the
oscillation their separation makes. Real up to noise; it enters the total as 2 G_ab cos(k (Dv_a - Dv_b)).

**The errors**: a jackknife over ``BLOCKS``^2 square patches of the lattice of every axis, the A_j fixed. One box: they miss what the box misses."""

from __future__ import annotations

import concurrent.futures as cf
import hashlib
import json
import multiprocessing as mp
import os
import time
from pathlib import Path

import numpy as np

from skewerjax_hires.config import GROUPS, LINE_IDS, contamination, dr1_cross, mean_flux_targets
from skewerjax_hires.paths import STATS_DIR
from skewerjax_hires.runs import column_density

VERSION = 2
BLOCKS = 4  # the patches of the jackknife per side of a lattice
DLA = 10**20.3  # [cm^-2]: a skewer whose whole H I column exceeds it holds a damped absorber
N_MODES = 320  # the native modes kept, k up to 0.51 s/km
WORKERS = 8
# {treatment: (its name in the figures, what it does)}; tau of every line is multiplied by one factor in each
TREATMENTS = {
    "dr1": ("DR1 mean flux", "every line at its mean flux in DESI DR1 (measured for Lya, derived for the metals)"),
    "dr1_ion": (
        "one factor for Si II",
        "as dr1, with the factor of Si II 1193 for 1190 too: the doublet of one ion, as in the gas",
    ),
    "dr1_nodla": ("no DLAs", "as dr1, over the skewers without a damped absorber (N_HI < 10^20.3 cm^-2 along the whole skewer)"),
    "dr1_nowings": (
        "no blacked-out skewers",
        "as dr1, the same factors, without the skewers a metal line absorbs from end to end (BLACKOUT)",
    ),
    "dr1_cross": (
        "DR1 cross amplitude",
        "Lya at its mean flux in DESI DR1, the metals scaled until their crosses with Lya have the amplitude of DR1's best fit at low k",
    ),
    "lya_only": ("metals as simulated", "Lya at its mean flux in DESI DR1, the tau of the metals as computed"),
    "dr1_apart": (
        "Si II moved apart",
        "as dr1, both lines of Si II moved by APART_KMS: a test of the periodic box, not a product",
    ),
}
CROSS_K = (0.0015, 0.02)  # [s/km]: where "dr1_cross" matches the mean of G / P(Lya auto) to config.dr1_cross
CROSS_N = 64  # on this sub-lattice of every axis
# A skewer is blacked out when the rescaled tau of a metal line exceeds this in every pixel: the damping wings of one absorber whose tau was
# multiplied by thousands. No real metal line does it
BLACKOUT = 0.05
# In the box the offsets wrap: Si II 1190 and Si III, 4,024 km/s apart, end up 63 km/s apart. Moved by this, every pair is > 650 km/s apart
APART_KMS = -933.0


# --------------------------------------------------------------------------- one file of skewers (the workers)
def _hist_file(job):
    """The histograms of tau of the skewers of a file: all of them, and those without a DLA."""
    from skewerjax_convergence.convergence import _read, _tau_histogram

    f, rows, limit = job
    tau = _read(f, rows, LINE_IDS)
    keep = tau[0].sum(-1, dtype=np.float64) < limit
    out = _tau_histogram(tau), (_tau_histogram(tau[:, keep]) if keep.any() else None)
    return out, np.array([keep.size, keep.sum()])


def _power_file(job):
    """The sums of a file, per treatment and patch: the skewers, the transmissions (the lines and the total) and the products of their FFTs."""
    from scipy.fft import rfft
    from skewerjax_convergence.convergence import _read

    f, rows, block, limit, scales, rolls = job
    tau = _read(f, rows, LINE_IDS)
    nodla = tau[0].sum(-1, dtype=np.float64) < limit
    a, b = np.triu_indices(len(LINE_IDS) + 1)
    here = np.unique(block)
    n_t, n_f = len(scales), len(LINE_IDS) + 1
    count = np.zeros((n_t, here.size))
    T = np.zeros((n_t, here.size, n_f))
    S = np.zeros((n_t, here.size, a.size, N_MODES), np.complex128)
    keep = {"dr1_nodla": nodla, "dr1_nowings": ~blacked_out(tau, scales["dr1"])}
    for i, (name, A) in enumerate(scales.items()):
        flux = np.exp(-tau * np.asarray(A, np.float32)[:, None, None])
        for j, r in enumerate(rolls.get(name, ())):
            if r:
                flux[j] = np.roll(flux[j], r, axis=-1)
        flux = np.concatenate([flux, flux.prod(0)[None]])
        ft = rfft(flux, axis=-1)[..., 1 : N_MODES + 1]
        mean = flux.sum(-1, dtype=np.float64)
        for q, one in enumerate(here):
            use = (block == one) & keep.get(name, True)
            count[i, q] = use.sum()
            T[i, q] = mean[:, use].sum(1)
            x = ft[:, use]
            S[i, q] = np.einsum("fsk,fsk->fk", x[a], x[b].conj(), dtype=np.complex128)
    return here, count, T, S


def blacked_out(tau, scale) -> np.ndarray:
    """(N_sk,) bool: the skewers of tau (n_lines, N_sk, N_pix) with a metal line absorbing from end to end (``BLACKOUT``), tau times ``scale``."""
    return (np.min(tau[1:], axis=-1) * np.asarray(scale, dtype=np.float32)[1:, None] > BLACKOUT).any(0)


def _map(fn, jobs, workers, log, what):
    t0, n = time.perf_counter(), len(jobs)
    if workers <= 1:
        yield from map(fn, jobs)
        return
    with cf.ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as pool:
        for i, out in enumerate(pool.map(fn, jobs, chunksize=2), 1):
            if i % max(n // 5, 1) == 0:
                log(f"  {what}: {i}/{n} files, {time.perf_counter() - t0:.0f} s")
            yield out


# --------------------------------------------------------------------------- the metals at the amplitude of DR1's crosses
def cross_scales(datasets, n: int, A_lya: float, z: float) -> np.ndarray:
    """(n_lines,) the factors of "dr1_cross": tau of Lya times ``A_lya``; Si III and Si II 1193 times the factor that gives the unshifted cross with
    Lya over the Lya auto, averaged over the modes of ``CROSS_K``, its value in DR1's best fit (``config.dr1_cross``), on the n x n sub-lattices; Si II 1190
    with the factor of 1193. The ratio grows with the factor; found by bisection in its logarithm."""
    from scipy.fft import rfft
    from skewerjax.core import LineBundle

    s = [ds.load(n) for ds in datasets]
    k = 2 * np.pi * np.fft.rfftfreq(s[0].tau.shape[-1], s[0].dv)
    use = np.flatnonzero((k > CROSS_K[0]) & (k < CROSS_K[1]))
    off = np.asarray(LineBundle(list(LINE_IDS), ref_line_id=LINE_IDS[0]).delta_v, dtype=float)

    def fourier(j, a):
        F = np.concatenate([np.exp(-a * x.tau[j]) for x in s])
        return rfft(F, axis=-1)[..., use], F.mean(dtype=np.float64)

    lya, mean = fourier(0, np.float32(A_lya))
    auto = (np.abs(lya) ** 2).sum(0)

    def ratio(j, a):
        ft, m = fourier(j, np.float32(a))
        g = ((lya * ft.conj()).sum(0) * np.exp(1j * k[use] * off[j])).real  # the phase of the separation taken out
        return float((g / auto).mean() * mean / m)

    out = np.full(len(LINE_IDS), float(A_lya))
    for x in ("SiIII-1206", "SiII-1193"):
        j, want = LINE_IDS.index(x), float(dr1_cross(z, k[use])[x].mean())
        lo, hi = -3.0, 6.0  # log10 of the factor
        if not ratio(j, 10**lo) < want < ratio(j, 10**hi):
            raise ValueError(f"{x}: no factor of tau gives the cross with Lya the amplitude of DR1 ({want:.4f})")
        while hi - lo > 1e-3:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if ratio(j, 10**mid) < want else (lo, mid)
        out[j] = 10 ** (0.5 * (lo + hi))
    out[LINE_IDS.index("SiII-1190")] = out[LINE_IDS.index("SiII-1193")]
    return out


# --------------------------------------------------------------------------- the statistics of the three axes
def _key(datasets, n: int, targets: dict) -> str:
    """The identity of the statistics: the datasets, the lattice, the mean fluxes, the options of this module."""
    d = dict(
        v=VERSION, n=n, data=[[ds.sim, ds.snap, ds.axis, ds.hash] for ds in datasets], targets=targets, blocks=BLOCKS, dla=DLA
    )
    d.update(modes=N_MODES, treatments=sorted(TREATMENTS), apart=APART_KMS, cross=[CROSS_K, CROSS_N], blackout=BLACKOUT)
    return hashlib.sha1(json.dumps(d, sort_keys=True).encode()).hexdigest()[:10]


def _merge(acc, new):
    if new is None:
        return acc
    if acc is None:
        return {k: v.copy() for k, v in new.items()}
    return {k: np.minimum(acc[k], v) if k == "tmin" else acc[k] + v for k, v in new.items()}


def statistics(datasets, n: int, *, cache=STATS_DIR, recompute=False, workers=None, targets=None, log=print) -> dict:
    """The mean flux and P1D of the n x n lattices of ``datasets`` (one per axis) in every treatment, read from ``cache`` or computed and
    saved there (not saved, with a message, where this user cannot write).

    Returns dict(k (N_MODES,) [s/km], treatments {name: ``_terms``}, meta: dv, period [km/s], u [km/s per cMpc], L [cMpc], z, n, axes,
    n_skewers, delta_v {line: km/s}, targets {line: F_bar}, contamination {metal: A of DR1}, mean_flux_sim {line: as computed}, dla_fraction)."""
    from skewerjax.core import LineBundle
    from skewerjax_convergence.convergence import _lattice_plan, _solve_tau_scale

    datasets = list(datasets)
    snap, px = datasets[0].config["snapshot"], datasets[0].config["options"]["pixels"]
    z, dv, n_pix = float(snap["redshift"]), float(px["dv_kms"]), int(px["n_pix"])
    targets = dict(targets or mean_flux_targets(z))
    path = Path(cache) / f"p1d_n{n}_{_key(datasets, n, targets)}.npz" if cache else None
    if path is not None and path.exists() and not recompute:
        log(f"read: {path}")
        return _finish(*_load(path))
    workers = min(WORKERS, os.cpu_count() or 1) if workers is None else workers
    limit = DLA / float(column_density(np.ones(1), dv, LINE_IDS[0]))  # the sum of tau_Lya over the pixels at the DLA column
    jobs = []
    for i, ds in enumerate(datasets):
        plan, ind = _lattice_plan(ds, n)
        at = ind // (ds.n_ref // BLOCKS)
        block = i * BLOCKS**2 + at[:, 0] * BLOCKS + at[:, 1]
        jobs += [(f, rows, block[dest]) for f, rows, dest in plan]

    log(f"{len(datasets)} x {n}^2 skewers in {len(jobs)} files, {workers} processes: the mean flux")
    every, nodla, kept = None, None, np.zeros(2)
    for (h, hn), c in _map(_hist_file, [(f, r, limit) for f, r, _ in jobs], workers, log, "tau"):
        every, nodla, kept = _merge(every, h), _merge(nodla, hn), kept + c
    solve = lambda acc: np.array([_solve_tau_scale(acc, j, targets[x]) for j, x in enumerate(LINE_IDS)])  # noqa: E731
    A = solve(every)
    i93, i90 = LINE_IDS.index("SiII-1193"), LINE_IDS.index("SiII-1190")
    ion = A.copy()
    ion[i90] = A[i93]
    cross = cross_scales(datasets, min(n, CROSS_N), A[0], z)
    log(
        "the factors that give the crosses with Lya the amplitude of DR1: "
        + "; ".join(f"{x} {a:.5g}" for x, a in zip(LINE_IDS, cross))
    )
    scales = dict(
        dr1=A,
        dr1_ion=ion,
        dr1_nodla=solve(nodla),
        dr1_nowings=A,
        dr1_cross=cross,
        lya_only=np.where(np.arange(A.size) == 0, A, 1.0),
        dr1_apart=A,
    )
    roll = int(round(APART_KMS / dv))
    rolls = {"dr1_apart": [roll if x.startswith("SiII-") else 0 for x in LINE_IDS]}
    log("the factors of tau: " + "; ".join(f"{x} {a:.5g}" for x, a in zip(LINE_IDS, A)))

    nb, n_f = BLOCKS**2 * len(datasets), len(LINE_IDS) + 1
    count = np.zeros((len(scales), nb))
    T = np.zeros((len(scales), nb, n_f))
    S = np.zeros((len(scales), nb, n_f * (n_f + 1) // 2, N_MODES), np.complex128)
    for here, c, t, s in _map(_power_file, [(*j, limit, scales, rolls) for j in jobs], workers, log, "P1D"):
        count[:, here] += c
        T[:, here] += t
        S[:, here] += s
    lines = LineBundle(list(LINE_IDS), ref_line_id=LINE_IDS[0])
    meta = dict(
        dv=dv, n_pix=n_pix, period=float(px["period_kms"]), u=float(snap["u_kms_per_cMpc"]), L=float(snap["box_cMpc"]), z=z, n=n,
        axes=[ds.axis for ds in datasets], n_skewers=int(kept[0]), sim=datasets[0].sim, snap=datasets[0].snap, dla_fraction=1 - kept[1] / kept[0],
        delta_v=dict(zip(LINE_IDS, map(float, np.asarray(lines.delta_v)))), targets=targets, contamination=contamination(z),
        mean_flux_sim=dict(zip(LINE_IDS, map(float, every["sT"] / (kept[0] * n_pix)))),
        scales={t: dict(zip(LINE_IDS, map(float, a))) for t, a in scales.items()}, roll_kms=roll * dv,
        datasets=[str(ds.path) for ds in datasets],
    )  # fmt: skip
    raw = dict(count=count, T=T, S=S)
    if path is not None:
        save(path, log, meta=json.dumps(meta), **raw)
    return _finish(raw, meta)


def save(path: Path, log=print, **arrays) -> bool:
    """Write an .npz whole or not at all; where this user cannot write (the data of another), say so and go on. Returns whether it was written."""
    tmp = path.with_name(f".tmp_{os.getpid()}_{path.name}")
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(tmp, **arrays)
        os.replace(tmp, path)
    except PermissionError:  # the result stands, only the next call computes it again
        log(f"not saved, no permission to write in {path.parent}: cache=<a folder of yours> keeps it")
        return False
    log(f"written: {path}")
    return True


def _load(path):
    with np.load(path) as f:
        return {k: f[k] for k in ("count", "T", "S")}, json.loads(str(f["meta"]))


def quantities() -> tuple:
    """(the autos, the crosses) of the ions of ``GROUPS`` and of the lines: names "a|b", a and b ions or line ids; a = b an auto."""
    g = list(GROUPS)
    lines = [x for x in LINE_IDS if x not in {v[0] for v in GROUPS.values() if len(v) == 1}]
    ids = {k: k for k in g}
    autos = [f"{a}|{a}" for a in ids] + [f"{x}|{x}" for x in lines]
    crosses = [f"{a}|{b}" for i, a in enumerate(g) for b in g[i + 1 :]]
    crosses += [f"{a}|{x}" for a in g if len(GROUPS[a]) == 1 for x in lines] + ["|".join(lines)]
    return autos, crosses


def _members(name: str) -> tuple:
    return GROUPS.get(name, (name,))


def _terms(count, T, S, meta, roll: float = 0.0) -> dict:
    """The mean transmissions and the terms (module docstring) from the sums over a set of skewers: ``count``, ``T`` (F,), ``S`` (pairs, K)."""
    n_f = len(LINE_IDS) + 1
    mean = T / (count * meta["n_pix"])
    c1 = mean[-1] / np.prod(mean[:-1])  # 1 + C
    P = np.zeros((n_f, n_f, S.shape[-1]), np.complex128)
    a, b = np.triu_indices(n_f)
    P[a, b] = S * (meta["dv"] / meta["n_pix"] / count) / (mean[a] * mean[b])[:, None]
    P[b, a] = P[a, b].conj()
    P[:-1, :-1] /= c1**2  # the terms of the total
    pos = {x: i for i, x in enumerate(LINE_IDS)}
    p1d = {"total": P[-1, -1].real, "order 2": P[:-1, :-1].sum((0, 1)).real}
    autos, crosses = quantities()
    for q in (*autos, *crosses):
        x, y = q.split("|")
        s = sum(P[pos[i], pos[j]] for i in _members(x) for j in _members(y)).real
        p1d[q] = s if x == y else 2 * s
    k = 2 * np.pi * np.arange(1, S.shape[-1] + 1) / meta["period"]
    off = np.array([meta["delta_v"][x] - (roll if x.startswith("SiII-") else 0.0) for x in LINE_IDS])
    G = {}
    for i in range(len(LINE_IDS)):
        for j in range(i + 1, len(LINE_IDS)):
            G[f"{LINE_IDS[i]}|{LINE_IDS[j]}"] = P[i, j] * np.exp(-1j * k * (off[i] - off[j]))
    return dict(p1d=p1d, unshifted={q: g.real for q, g in G.items()}, unshifted_imag={q: g.imag for q, g in G.items()},
                mean_flux=dict(zip((*LINE_IDS, "total"), map(float, mean))), one_plus_C=float(c1), n_skewers=int(count))  # fmt: skip


def _finish(raw, meta) -> dict:
    """The terms of every treatment, with their jackknife errors (``err``, ``unshifted_err``), the terms without each patch (``leave_one_out``, a
    list) and those of every axis (``axis``)."""
    out = {}
    nb = BLOCKS**2
    for i, name in enumerate(meta["scales"]):
        c, T, S = raw["count"][i], raw["T"][i], raw["S"][i]
        roll = meta["roll_kms"] if name == "dr1_apart" else 0.0
        t = _terms(c.sum(), T.sum(0), S.sum(0), meta, roll)
        leave = [_terms(c.sum() - c[b], T.sum(0) - T[b], S.sum(0) - S[b], meta, roll) for b in range(c.size)]
        for part, err in (("p1d", "err"), ("unshifted", "unshifted_err")):
            t[err] = {}
            for q in t[part]:
                x = np.array([s[part][q] for s in leave])
                t[err][q] = np.sqrt((c.size - 1) * np.mean((x - x.mean(0)) ** 2, 0))
        t["leave_one_out"] = leave
        t["axis"] = {}
        for g, ax in enumerate(meta["axes"]):
            s = slice(g * nb, (g + 1) * nb)
            t["axis"][ax] = _terms(c[s].sum(), T[s].sum(0), S[s].sum(0), meta, roll)
        out[name] = {**t, "scale": meta["scales"][name], "label": TREATMENTS[name][0], "description": TREATMENTS[name][1]}
    return dict(k=2 * np.pi * np.arange(1, raw["S"].shape[-1] + 1) / meta["period"], treatments=out, meta=meta)


def total_apart(st: dict) -> np.ndarray:
    """The total P1D of "dr1" with its orders above 2 taken from "dr1_apart": without those that only the wrapping of the box makes, where Si III
    and Si II 1190 absorb side by side (63 km/s apart instead of 4,024)."""
    a, b = st["treatments"]["dr1"], st["treatments"]["dr1_apart"]
    return a["p1d"]["order 2"] + b["p1d"]["total"] - b["p1d"]["order 2"]


# --------------------------------------------------------------------------- some skewers to look at
def example_skewers(ds, scale: dict, n: int = 64) -> list:
    """Skewers of the n x n sub-lattice of a dataset, chosen by rule, each dict(kind, tau (n_lines, N_pix) as computed, v [km/s], position):
    ``typical``: the median mean transmission of Lya, among those whose metals are weak too; ``strong metals``: the 5th percentile of the mean
    transmission of the metals (rescaled by ``scale``) without a DLA; ``blacked out``: the lowest; ``DLA``: the median H I column of those with one."""
    s = ds.load(n)
    A = np.array([scale[x] for x in LINE_IDS], np.float32)
    F = np.stack([np.exp(-A[j] * s.tau[j]).mean(-1) for j in range(len(LINE_IDS))])
    N = column_density(s.tau[0], s.dv, LINE_IDS[0])
    metals = F[1:].prod(0)
    calm = np.flatnonzero((N < DLA) & (np.abs(metals - np.median(metals[metals < metals.mean()])) < 0.02))
    typical = calm[np.argmin(np.abs(F[0][calm] - np.median(F[0])))]
    clean = np.flatnonzero(N < DLA)
    clean = clean[np.argsort(metals[clean])]
    pick = {"typical": typical, "strong metals": clean[clean.size // 20], "blacked out": clean[0]}
    d = np.flatnonzero(N >= DLA)
    if d.size:
        pick["DLA"] = d[np.argsort(N[d])[d.size // 2]]
    return [
        dict(kind=k, tau=s.tau[:, i], v=s.v, position=s.positions[i], N_HI=float(N[i]), index=int(i)) for k, i in pick.items()
    ]
