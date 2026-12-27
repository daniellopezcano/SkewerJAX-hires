"""The figures of the notebook, in the style of SkewerJAX-metals (its ``plotting``, from which the helpers here are copied): large type, one
short title, no legends, every curve named where it is, in its colour.

One entity, one look: Lya blue, Si III red, Si II 1193 green, Si II 1190 yellow and dashed (the two lines nearly coincide), the crosses in colours of their own, the total a wide grey
band, order 2 a thin dashed line, measurements from elsewhere grey symbols. The quantities are the terms of the total
(``measurements``). Every function returns (fig, axes) and leaves the global style alone.

``plot_tau_flux`` one skewer, tau and transmission; ``plot_same_gas`` the same gas in every line; ``plot_p1d_autos``, ``plot_p1d_crosses`` the
P1D; ``plot_unshifted`` the crosses without the oscillation of the separation of the lines; ``plot_treatments`` the choices of the mean flux, ``plot_totals`` the main ones against DESI DR1;
``plot_xi_box`` the correlation function in the box (that on the true separations of the lines: ``skewerjax_stats.plotting.plot_xi1d_line_lags``)."""

from __future__ import annotations

import functools

import matplotlib as mpl
import matplotlib.patheffects  # noqa: F401  (mpl.patheffects)
import matplotlib.pyplot as plt
import numpy as np
from skewerjax.utils import plotting as _style
from skewerjax.utils.plotting import LABELS, PALETTE
from skewerjax_convergence.plotting import _residual_limit, save_figure  # noqa: F401
from skewerjax_stats.plotting import comoving_axis, line_names, line_style

from skewerjax_hires.config import GROUPS, K_RANGE_CMPC, LINE_IDS, dr1_cross

BG = DIM = FG = None
_style.register_themed(__name__)

FONT = dict(title=32, label=30, tick=25, name=28, note=23)  # [pt] on figures 16 to 20 inches wide
LINE = dict(thin=1.5, main=3.2, band=9.0)  # [pt]
DASHES = (0, (2.6, 1.3))
RES_MAX = 100.0  # [%]: the residual rows show at most this
DR1_K_MAX = 0.04  # [s/km]: DR1's fit is drawn up to here
DECADES = 3.0  # the log axes of the spectra, at most
CROSS_COLOURS = {  # none is that of a line
    "Lya|SiIII": PALETTE["cyan"],
    "Lya|SiII": PALETTE["purple"],
    "SiIII|SiII": "#EE7733",
    "SiII-1193|SiII-1190": "#8A5A2B",
}
PAIR_STYLES = {  # the pairs of lines
    "HI-LyA|SiIII-1206": ("Lya|SiIII", "-"),
    "HI-LyA|SiII-1193": ("Lya|SiII", "-"),
    "HI-LyA|SiII-1190": ("Lya|SiII", DASHES),
    "SiIII-1206|SiII-1193": ("SiIII|SiII", "-"),
    "SiIII-1206|SiII-1190": ("SiIII|SiII", DASHES),
    "SiII-1193|SiII-1190": ("SiII-1193|SiII-1190", "-"),
}
NAMES = {**dict(zip(LINE_IDS, line_names(LINE_IDS))), "Lya": "Lyα", "SiIII": "Si III", "SiII": "Si II"}
AUTOS = ("Lya|Lya", "SiIII|SiIII", "SiII-1193|SiII-1193", "SiII-1190|SiII-1190")  # the autos of the figure
CROSSES = tuple(CROSS_COLOURS)


def _large(f):
    """The sizes of ``FONT`` inside a figure function, without touching the global style."""
    rc = {
        "axes.labelsize": FONT["label"],
        "axes.titlesize": FONT["note"],
        "xtick.labelsize": FONT["tick"],
        "ytick.labelsize": FONT["tick"],
        "axes.linewidth": 2.0,
        "axes.labelpad": 8,
        "xtick.major.size": 10,
        "ytick.major.size": 10,
        "xtick.minor.size": 5,
        "ytick.minor.size": 5,
        "xtick.major.width": 2.0,
        "ytick.major.width": 2.0,
        "figure.constrained_layout.w_pad": 0.08,
        "figure.constrained_layout.h_pad": 0.08,
    }

    @functools.wraps(f)
    def wrapped(*args, **kw):
        with mpl.rc_context(rc):
            return f(*args, **kw)

    return wrapped


# --------------------------------------------------------------------------- names and styles
def quantity_name(q: str) -> str:
    """The label of a quantity of ``measurements``: "total", "order 2", "Lyα auto", "Lyα × Si III"."""
    if "|" not in q:
        return q
    a, b = q.split("|")
    if a == b:
        return f"{NAMES[a]} auto"
    return "1193 × 1190" if a.startswith("SiII-") and b.startswith("SiII-") else f"{NAMES[a]} × {NAMES[b]}"


def line_colour(name: str) -> str:
    """The colour of a line, or of an ion of ``GROUPS`` (that of its first line)."""
    lid = GROUPS[name][0] if name in GROUPS else name
    return line_style(lid, LINE_IDS.index(lid))["color"]


def quantity_style(q: str) -> dict:
    """The style of a quantity, the same in every figure (module docstring)."""
    if q == "total":
        return dict(color=DIM, alpha=0.55, lw=LINE["band"], zorder=3, solid_capstyle="round")
    if q == "order 2":
        return dict(color=FG, ls=DASHES, lw=0.8 * LINE["main"], zorder=6)
    a, b = q.split("|")
    if a == b:
        second = a == "SiII-1190"  # drawn over 1193, which it nearly repeats
        return dict(color=line_colour(a), ls=DASHES if second else "-", lw=LINE["main"], zorder=5 if second else 4)
    return dict(color=CROSS_COLOURS[q], lw=LINE["main"], zorder=5)


def _name_colour(q: str) -> str:
    return DIM if q == "total" else quantity_style(q)["color"]


def _title(fig_or_ax, text):
    if text:
        ax = fig_or_ax
        ax.set_title(text, loc="left", pad=16, weight="bold", fontsize=FONT["title"])


def _halo():
    return [mpl.patheffects.withStroke(linewidth=5, foreground=BG)]


def _note(ax, x, y, text, *, color=None, size="note", transform=None, box=False, **kw):
    """A text inside a panel (axes coordinates), readable over the data: with a halo, or in a ``box`` over an image."""
    if box:
        kw["bbox"] = dict(boxstyle="round,pad=0.25", fc=BG, ec="none", alpha=0.88)
    else:
        kw["path_effects"] = _halo()
    return ax.text(x, y, text, color=color or FG, fontsize=FONT[size], transform=transform or ax.transAxes, zorder=20, **kw)


def _end_names(ax, items, *, gap: float, x: float = 1.015):
    """The names of curves beside the right end of ``ax``: ``items`` (value, text, colour), each at the height of its value, moved apart
    to at least ``gap`` (a fraction of the axis) and kept inside it."""
    lo, hi = ax.get_ylim()
    f = np.log10 if ax.get_yscale() == "log" else (lambda v: v)
    items = sorted((it for it in items if np.isfinite(it[0])), key=lambda it: it[0])
    if not items:
        return
    at = np.array([(f(max(v, lo) if f is np.log10 else v) - f(lo)) / (f(hi) - f(lo)) for v, *_ in items])
    at = np.clip(at, 0.04, 0.96)
    for _ in range(200):  # push close neighbours apart, then back inside
        d = np.diff(at)
        close = d < gap - 1e-6
        if not close.any():
            break
        for i in np.flatnonzero(close):
            m = 0.5 * (gap - (at[i + 1] - at[i]))
            at[i] -= m
            at[i + 1] += m
        at += max(0.04 - at[0], 0) - max(at[-1] - 0.96, 0)
    for y, (_, text, colour) in zip(at, items):
        ax.text(x, y, text, color=colour, transform=ax.transAxes, va="center", weight="bold", fontsize=FONT["name"])


def _level(y, n: int = 8):
    """The level of the end of a curve: the median of its last ``n`` values."""
    y = np.asarray(y, dtype=float)
    y = y[np.isfinite(y)]
    return float(np.median(y[-n:])) if y.size else np.nan


def _curve(ax, x, y, st):
    ok = np.isfinite(y)
    ax.plot(x[ok], y[ok], **st)


def _residual_row(ax, lim: float) -> None:
    """A row of residuals [%]: +-``lim``, the zero line and a grey band at +-5 %, named when it is wide enough to see."""
    ax.set_ylim(-lim, lim)
    ax.axhline(0.0, color=DIM, lw=LINE["thin"], zorder=1)
    ax.axhspan(-5, 5, color=DIM, alpha=0.22, lw=0, zorder=0)
    step = max(b * 10.0**e for b in (1, 2, 5) for e in range(-3, 4) if b * 10.0**e <= 0.8 * lim)  # three ticks, none at a corner
    ax.set_yticks([-step, 0, step])
    ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda y, _: f"{y:+g}" if y else "0"))


# --------------------------------------------------------------------------- the skewers
@_large
def plot_tau_flux(skewer: dict, scale: dict, meta: dict, *, v_range=None, title=None, figsize=None):
    """One skewer (``measurements.example_skewers``): the optical depth of every line, rescaled by ``scale`` {line: A_j}, on one log axis; then
    the transmission of each line and of their product, the total, against v (below) and the comoving position (above). Every line is on the
    axis of Lya, so that one absorber appears in each line at its own place, -Dv_j away, wrapped into the period. Returns (fig, axs)."""
    v = np.asarray(skewer["v"], dtype=float)
    tau = np.stack([scale[x] * np.asarray(skewer["tau"][j], dtype=float) for j, x in enumerate(LINE_IDS)])
    rows = len(LINE_IDS) + 2
    fig, axs = plt.subplots(rows, 1, figsize=figsize or (20, 5.5 + 2.3 * (rows - 1)), layout="constrained", sharex=True,
                            height_ratios=[2.3] + [1.0] * (rows - 1))  # fmt: skip
    a = axs[0]
    for j, x in enumerate(LINE_IDS):
        a.plot(v, np.maximum(tau[j], 1e-6), color=line_colour(x), lw=2.2, zorder=4 - 0.1 * j)
    top = max(10.0, float(tau.max()))
    a.set(yscale="log", ylim=(1e-3, 3 * top), ylabel=r"$\tau$")
    a.axhline(1.0, color=DIM, lw=LINE["thin"], zorder=1)
    a.yaxis.set_major_locator(mpl.ticker.LogLocator(numticks=6))
    _end_names(
        a,
        [(top ** (1 - 0.25 * j) * 10 ** (-0.6 * j), NAMES[x], line_colour(x)) for j, x in enumerate(LINE_IDS)],
        gap=0.17,
        x=1.01,
    )
    for b, F, name, colour in zip(
        axs[1:], [*np.exp(-tau), np.exp(-tau.sum(0))], [*(NAMES[x] for x in LINE_IDS), "total"], [*map(line_colour, LINE_IDS), FG]
    ):
        b.plot(v, F, color=colour, lw=2.2)
        b.set(ylim=(-0.08, 1.12), yticks=[0, 1], ylabel=r"$e^{-\tau}$")
        b.text(1.01, 0.5, name, color=colour, transform=b.transAxes, va="center", weight="bold", fontsize=FONT["name"])
    axs[-1].set(xlim=v_range or (0, meta["period"]), xlabel="v [km/s]")
    comoving_axis(axs[0], meta["u"], "r", label="v / u [cMpc]")
    axs[0].tick_params(top=False, which="both")
    if title:
        fig.suptitle(title, x=0.01, ha="left", weight="bold", fontsize=FONT["title"])
    return fig, axs


@_large
def plot_same_gas(skewers: list, scale: dict, meta: dict, *, half: float = 200.0, title=None, figsize=None):
    """The same gas in every line, one column per skewer: tau (above) and transmission (below) within ``half`` km/s of the deepest absorption in
    Si II 1193, every line moved by its Dv_j onto the velocity of the gas. The widths differ: Lya is broad, the metals follow the
    narrow, dense gas. Returns (fig, axs (2, n))."""
    fig, axs = plt.subplots(2, len(skewers), figsize=figsize or (7.2 * len(skewers), 11), layout="constrained", sharex=True, sharey="row", squeeze=False)  # fmt: skip
    top = 1.0
    for c, s in enumerate(skewers):
        v, period = np.asarray(s["v"], dtype=float), meta["period"]
        j0 = LINE_IDS.index("SiII-1193")
        v0 = v[np.argmax(s["tau"][j0])] + meta["delta_v"]["SiII-1193"]
        for j, x in enumerate(LINE_IDS):
            t = scale[x] * np.asarray(s["tau"][j], dtype=float)
            at = (v + meta["delta_v"][x] - v0 + period / 2) % period - period / 2
            i = np.argsort(at)
            i = i[np.abs(at[i]) <= half]
            st = dict(color=line_colour(x), lw=LINE["main"], ls=DASHES if x == "SiII-1190" else "-")
            axs[0, c].plot(at[i], np.maximum(t[i], 1e-6), **st)
            axs[1, c].plot(at[i], np.exp(-t[i]), **st)
            top = max(top, float(t[i].max()))
        axs[0, c].set_title(s["kind"])
        axs[0, c].axhline(1.0, color=DIM, lw=LINE["thin"], zorder=1)
        axs[1, c].set(xlim=(-half, half), xlabel="v of the gas [km/s]")
    axs[0, 0].set(yscale="log", ylim=(1e-3, 5 * top), ylabel=r"$\tau$")
    axs[1, 0].set(ylim=(-0.05, 1.08), ylabel=r"$e^{-\tau}$")
    names = [(1.0 - 0.27 * j, NAMES[x], line_colour(x)) for j, x in enumerate(LINE_IDS)]
    _end_names(axs[1, -1], names, gap=0.12, x=1.03)
    if title:
        fig.suptitle(title, x=0.01, ha="left", weight="bold", fontsize=FONT["title"])
    return fig, axs


# --------------------------------------------------------------------------- P1D
def _p1d_axis(axs, meta: dict, x_max: float):
    """The k axis of the P1D figures: linear from 0, grey below the first native mode, the comoving axis above, and the range
    ``K_RANGE_CMPC`` between two thin lines."""
    for a in axs:
        a.axvspan(0, 2 * np.pi / meta["period"], color=DIM, alpha=0.22, lw=0)
        for k in K_RANGE_CMPC:
            a.axvline(k / meta["u"], color=DIM, lw=LINE["thin"], ls=(0, (6, 4)), zorder=1)
        a.set_xlim(0, x_max)
        a.xaxis.set_major_locator(mpl.ticker.MaxNLocator(6))
    axs[-1].set_xlabel(LABELS["k"])
    comoving_axis(axs[0], meta["u"], "k", label=r"$k_\parallel$ [cMpc$^{-1}$]")
    axs[0].tick_params(top=False, which="both")


def _band(ax, x, y, err, colour):
    if err is not None:
        ax.fill_between(x, y - err, y + err, color=colour, alpha=0.2, lw=0, zorder=2)


@_large
def plot_p1d_autos(st: dict, treatment: str = "dr1", *, x_max: float, reference=None, errors=True, residuals=("order 2", "Lya|Lya"),
                   title=None, figsize=None):  # fmt: skip
    """k P1D / pi of the total, of order 2 and of the auto of every line on one log axis; below, 100 (X - total) / total [%] for ``residuals``, a
    grey band at +-5 %; last, the auto of Lya over that of each metal line. ``st``: ``measurements.statistics``; ``reference``: a measured P1D
    (``skewerjax_stats.reference_data``) behind; ``errors``: the jackknife errors as bands. Returns (fig, axs (3,))."""
    t, k = st["treatments"][treatment], st["k"]
    use = k <= x_max
    k = k[use]
    P = {q: t["p1d"][q][use] for q in ("total", "order 2", *AUTOS)}
    fig, axs = plt.subplots(3, 1, figsize=figsize or (16, 14.2), layout="constrained", sharex=True, height_ratios=(2.6, 1, 1))
    main, res, rat = axs
    vals, ends = [], []
    for q, p in P.items():
        y = k * p / np.pi
        _curve(main, k, y, quantity_style(q))
        if errors and q != "order 2":
            _band(main, k, y, k * t["err"][q][use] / np.pi, _name_colour(q))
        vals.append(y)
        ends.append((_level(y), quantity_name(q), _name_colour(q)))
    if reference is not None:
        x, y, dy = (np.asarray(reference[q], dtype=float) for q in ("k", "kP_pi", "kP_pi_err"))
        main.errorbar(x, y, dy, fmt="s", ms=6, color=FG, mfc=BG, mew=1.4, elinewidth=1.4, zorder=7)
        top = np.argmax(y)
        _note(main, 1.02 * x[-1], 1.12 * y[-1], f"□ DESI DR1, z = {reference['z']:g}", transform=main.transData, va="bottom")
        vals.append(y[top : top + 1])
    y = np.concatenate(vals)
    y = y[np.isfinite(y) & (y > 0)]
    main.set(yscale="log", ylabel=LABELS["kP"], ylim=(max(y.min() / 1.4, y.max() / 10**DECADES), y.max() * 2.2))
    d = {q: 100 * (P[q] / P["total"] - 1) for q in residuals}
    for q in residuals:
        _curve(res, k, d[q], quantity_style(q))
    _residual_row(res, _residual_limit(list(d.values()), RES_MAX, None))
    res.set_ylabel("vs total [%]")
    r = {q: P["Lya|Lya"] / P[q] for q in AUTOS[1:]}
    for q, x in r.items():
        _curve(rat, k, x, quantity_style(q))
    every = np.concatenate(list(r.values()))
    rat.set(yscale="log", ylim=(np.nanmin(every) / 1.5, np.nanmax(every) * 1.8), ylabel="Lyα / metal")
    _p1d_axis(list(axs), st["meta"], x_max)
    _end_names(main, ends, gap=0.085)
    _end_names(rat, [(_level(x), NAMES[q.split("|")[0]], _name_colour(q)) for q, x in r.items()], gap=0.24)
    _title(main, title)
    return fig, axs


@_large
def plot_p1d_crosses(
    st: dict, treatment: str = "dr1", *, x_max: float, quantities=CROSSES, errors=True, title=None, figsize=None
):
    """P1D [km/s] of the crosses as they enter the total (with the factor 2 of a pair), one panel each, on a linear axis: above 0 a cross adds
    power to the total, below 0 it removes it. k P1D / pi, so that every scale shows. The dots are the native modes of the box: the separations
    of the Si II lines exceed half its period, so that between two modes the true curve oscillates (the line only guides the eye).
    Returns (fig, axs)."""
    t, k = st["treatments"][treatment], st["k"]
    use = k <= x_max
    k = k[use]
    n = len(quantities)
    fig, axs = plt.subplots(n, 1, figsize=figsize or (16, 3.4 * n + 2), layout="constrained", sharex=True, squeeze=False)
    axs = axs[:, 0]
    for a, q in zip(axs, quantities):
        s = quantity_style(q)
        y, e = k * t["p1d"][q][use] / np.pi, k * t["err"][q][use] / np.pi
        a.plot(k, y, color=s["color"], lw=0.7 * s["lw"], marker="o", ms=6, mew=0, zorder=5)
        a.fill_between(k, y, color=s["color"], alpha=0.18, lw=0)
        if errors:
            _band(a, k, y, e, FG)
        a.axhline(0.0, color=DIM, lw=LINE["thin"], zorder=1)
        top = float(np.nanmax(np.abs(y)))
        a.set_ylim(-1.2 * top, 1.2 * top)
        a.yaxis.set_major_locator(mpl.ticker.MaxNLocator(4))
        a.set_ylabel(LABELS["kP"])
        _note(a, 0.985, 0.94, quantity_name(q), color=s["color"], size="name", weight="bold", ha="right", va="top")
    _p1d_axis(list(axs), st["meta"], x_max)
    _title(axs[0], title)
    return fig, axs


@_large
def plot_unshifted(st: dict, treatment: str = "dr1", *, x_max: float, title=None, figsize=None):
    """How each pair of lines is related on the same gas, the separation of the lines taken out (``measurements``: G_ab). Above, over the Lya auto:
    G_ab / P_LyaLya with the errors as bands (the oscillation is 2 G_ab cos), the same in DR1's best fit short-dashed over the k it was fitted on
    (``config.dr1_cross``), and the autos of the metals dotted. Below, the correlation coefficient G_ab / sqrt(P_aa P_bb). Returns (fig, axs (2,))."""
    t, k, meta = st["treatments"][treatment], st["k"], st["meta"]
    use = k <= x_max
    k = k[use]
    auto = {x: t["p1d"]["|".join([next((g for g, v in GROUPS.items() if v == (x,)), x)] * 2)][use] for x in LINE_IDS}
    lya = auto[LINE_IDS[0]]
    fig, axs = plt.subplots(2, 1, figsize=figsize or (16, 15), layout="constrained", sharex=True)
    ends = []
    for q, (colour, ls) in PAIR_STYLES.items():
        a, b = q.split("|")
        g = t["unshifted"][q][use]
        c = CROSS_COLOURS[colour]
        if a == LINE_IDS[0]:
            axs[0].plot(k, g / lya, color=c, ls=ls, lw=LINE["main"], zorder=5)
            _band(axs[0], k, g / lya, t["unshifted_err"][q][use] / lya, c)
        r = g / np.sqrt(auto[a] * auto[b])
        axs[1].plot(k, r, color=c, ls=ls, lw=LINE["main"], zorder=5)
        ends.append((_level(r), quantity_name(q).replace("Si II 11", "11").replace("Si III × 11", "Si III × 11"), c))
    for x in LINE_IDS[1:3]:
        axs[0].plot(k, auto[x] / lya, color=line_colour(x), ls=":", lw=LINE["main"], zorder=4)
        kd = np.linspace(0, DR1_K_MAX, 100)
        c = CROSS_COLOURS["Lya|" + x.split("-")[0]]
        axs[0].plot(kd, dr1_cross(meta["z"], kd)[x], color=c, lw=2.4, ls=(0, (1.5, 1.5)), zorder=6)
    axs[0].axhline(0, color=DIM, lw=LINE["thin"], zorder=1)
    axs[1].axhline(0, color=DIM, lw=LINE["thin"], zorder=1)
    axs[0].set_ylabel("over the Lyα auto")
    axs[1].set(ylabel="correlation", ylim=(-0.45, 1.1))
    up = axs[0].get_ylim()
    at = np.interp(np.linspace(0.93, 0.25, 5), (0, 1), up)
    rows = [("Lyα × Si III", CROSS_COLOURS["Lya|SiIII"]), ("Lyα × Si II", CROSS_COLOURS["Lya|SiII"]), ("Si III auto ···", line_colour("SiIII-1206")),
            ("Si II auto ···", line_colour("SiII-1193")), ("DR1 fit - -", FG)]  # fmt: skip
    _end_names(axs[0], [(y, s, c) for y, (s, c) in zip(at, rows)], gap=0.1)
    _p1d_axis(list(axs), meta, x_max)
    _end_names(axs[1], ends, gap=0.075)
    _title(axs[0], title)
    return fig, axs


TREATMENT_COLOURS = {
    "dr1": None,
    "dr1_ion": "yellow",
    "dr1_nodla": "blue",
    "dr1_nowings": "green",
    "dr1_cross": "purple",
    "lya_only": "red",
}


@_large
def plot_treatments(st: dict, *, x_max: float, title=None, figsize=None):
    """The choices of the mean flux of the metals (``measurements.TREATMENTS``), one curve each, in four panels: the total over the Lya auto; the
    unshifted Lya - Si III cross over the Lya auto, with DR1's best fit in grey; the autos of Si III and of Si II 1193 as k P1D / pi.
    Returns (fig, axs (2, 2))."""
    k = st["k"]
    use = k <= x_max
    k = k[use]
    fig, axs = plt.subplots(2, 2, figsize=figsize or (24, 15), layout="constrained", sharex=True)
    kd = np.linspace(0, DR1_K_MAX, 100)
    axs[0, 1].plot(kd, dr1_cross(st["meta"]["z"], kd)["SiIII-1206"], color=DIM, lw=LINE["band"], alpha=0.55, zorder=3)
    _note(axs[0, 1], 0.96, 0.8, "wide grey: DR1's best fit", color=DIM, ha="right")
    ends = []
    for name, colour in TREATMENT_COLOURS.items():
        t = st["treatments"][name]
        lya = t["p1d"]["Lya|Lya"][use]
        s = dict(
            color=FG if colour is None else PALETTE[colour],
            lw=LINE["main"],
            ls=DASHES if name in ("dr1_ion", "dr1_nowings") else "-",
            zorder=5,
        )
        y = t["p1d"]["total"][use] / lya
        axs[0, 0].plot(k, y, **s)
        axs[0, 1].plot(k, t["unshifted"]["HI-LyA|SiIII-1206"][use] / lya, **s)
        axs[1, 0].plot(k, k * t["p1d"]["SiIII|SiIII"][use] / np.pi, **s)
        axs[1, 1].plot(k, k * t["p1d"]["SiII-1193|SiII-1193"][use] / np.pi, **s)
        ends.append(t["label"])
    for a, name in zip(axs.flat, ("total / Lyα auto", "Lyα × Si III, unshifted / Lyα auto", "Si III auto", "Si II 1193 auto")):
        a.set_title(name, fontsize=FONT["name"], weight="bold")
        for x in K_RANGE_CMPC:
            a.axvline(x / st["meta"]["u"], color=DIM, lw=LINE["thin"], ls=(0, (6, 4)), zorder=1)
    axs[0, 0].axhline(1, color=DIM, lw=LINE["thin"], zorder=1)
    axs[0, 1].axhline(0, color=DIM, lw=LINE["thin"], zorder=1)
    for a in axs[1]:
        a.set(yscale="log", ylabel=LABELS["kP"], xlabel=LABELS["k"])
    axs[0, 0].set(xlim=(0, x_max))
    axs[0, 0].xaxis.set_major_locator(mpl.ticker.MaxNLocator(6))
    at = np.interp(np.linspace(0.9, 0.3, len(ends)), (0, 1), axs[0, 1].get_ylim())
    colours = [FG if c is None else PALETTE[c] for c in TREATMENT_COLOURS.values()]
    _end_names(axs[0, 1], list(zip(at, ends, colours)), gap=0.1)
    if title:
        fig.suptitle(title, x=0.01, ha="left", weight="bold", fontsize=FONT["title"])
    return fig, axs


@_large
def plot_totals(
    st: dict, reference: dict, *, x_max: float, treatments=("dr1", "dr1_cross", "lya_only"), title=None, figsize=None
):
    """The total P1D of the main choices of the mean flux of the metals: left, k P1D / pi over the scales of DESI DR1, with its measurement
    ``reference`` (squares) and the Lya auto (thin, blue): the size of the oscillation is what the data constrain; right, the total over the
    Lya auto up to ``x_max`` [s/km]. Returns (fig, axs (2,))."""
    k, u = st["k"], st["meta"]["u"]
    lya = st["treatments"]["dr1"]["p1d"]["Lya|Lya"]
    fig, axs = plt.subplots(1, 2, figsize=figsize or (24, 9.5), layout="constrained")
    low, all_k = k <= DR1_K_MAX, k <= x_max
    x, y, dy = (np.asarray(reference[q], dtype=float) for q in ("k", "kP_pi", "kP_pi_err"))
    axs[0].errorbar(x, y, dy, fmt="s", ms=8, color=FG, mfc=BG, mew=1.6, elinewidth=1.6, zorder=7)
    axs[0].plot(k[low], (k * lya / np.pi)[low], color=line_colour("Lya"), lw=2, zorder=3)
    ends = []
    for name in treatments:
        t, colour = st["treatments"][name], TREATMENT_COLOURS[name]
        s = dict(color=DIM if colour is None else PALETTE[colour], lw=LINE["main"], zorder=5)
        axs[0].plot(k[low], (k * t["p1d"]["total"] / np.pi)[low], **s)
        r = (t["p1d"]["total"] / t["p1d"]["Lya|Lya"])[all_k]
        axs[1].plot(k[all_k], r, **s)
        ends.append((_level(r, 6), t["label"], s["color"]))
    axs[0].set(xlim=(0, DR1_K_MAX), ylim=(0, None), ylabel=LABELS["kP"], xlabel=LABELS["k"])
    axs[0].xaxis.set_major_locator(mpl.ticker.MaxNLocator(4))
    axs[0].set_title("the total, on the scales of DESI DR1", fontsize=FONT["name"], weight="bold")
    _note(axs[0], 0.96, 0.14, f"□ DESI DR1, z = {reference['z']:g}", ha="right")
    _note(axs[0], 0.96, 0.05, "Lyα auto", color=line_colour("Lya"), ha="right")
    axs[1].axhline(1, color=DIM, lw=LINE["thin"], zorder=1)
    for q in K_RANGE_CMPC:
        axs[1].axvline(q / u, color=DIM, lw=LINE["thin"], ls=(0, (6, 4)), zorder=1)
    axs[1].set(xlim=(0, x_max), xlabel=LABELS["k"])
    axs[1].set_title("total / Lyα auto", fontsize=FONT["name"], weight="bold")
    _end_names(axs[1], ends, gap=0.1)
    if title:
        fig.suptitle(title, x=0.01, ha="left", weight="bold", fontsize=FONT["title"])
    return fig, axs


@_large
def plot_xi_box(xi: dict, *, linthresh_frac: float = 0.02, title=None, figsize=(22, 10)):
    """xi1D of the total on the separations of the box, 0 to half its period (``separations.xi1d``): wide grey band, its order 2 dashed. A
    vertical line where the box shows each pair of lines, with its true separation beside the figure. Symmetric logarithmic axis, linear below
    ``linthresh_frac`` of the largest cross. Returns (fig, ax)."""
    P, ids = xi["period"], xi["line_ids"]
    x, use = xi["lags"], (xi["lags"] >= 0)
    fig, ax = plt.subplots(figsize=figsize, layout="constrained")
    ax.plot(x[use], xi["total"][use], **quantity_style("total"))
    ax.plot(x[use], (xi["total"] - xi["rest"])[use], **quantity_style("order 2"))
    _note(ax, 1.02, 0.97, "in the box  (true) [km/s]", color=DIM, va="top")
    pairs = sorted(xi["check"]["pairs"], key=lambda p: p["folded"])
    for n, p in enumerate(pairs):
        q = f"{ids[p['i']]}|{ids[p['j']]}"
        colour, ls = CROSS_COLOURS[PAIR_STYLES[q][0]], PAIR_STYLES[q][1]
        ax.axvline(p["folded"], color=colour, ls=ls, lw=0.8 * LINE["main"], zorder=2)
        text = f"{quantity_name(q)}\n{p['folded']:.0f}  ({p['separation']:.0f})"
        _note(ax, 1.02, 0.87 - 0.145 * n, text, color=colour, va="top", weight="bold")
    top = linthresh_frac * np.max(xi["crosses"])
    ax.axhline(0, color=DIM, lw=LINE["thin"], zorder=1)
    ax.set_yscale("symlog", linthresh=top, linscale=0.6)
    ax.set(xlim=(0, P / 2), xlabel=LABELS["lag"] + " in the box", ylabel=LABELS["xi"])
    _title(ax, title)
    return fig, ax
