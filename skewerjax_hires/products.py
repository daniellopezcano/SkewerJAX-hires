"""The files for a fit, written in ``products/`` (small; committed): for each treatment of ``WRITTEN`` one text table with the P1D of the ions, one
with those of the lines, and one ``.npz`` with everything. ``products/README.md`` explains them to who receives them."""

from __future__ import annotations

import json

import numpy as np

from skewerjax_hires.config import LINE_IDS
from skewerjax_hires.measurements import quantities, total_apart
from skewerjax_hires.paths import PRODUCTS

WRITTEN = ("dr1", "dr1_cross", "lya_only", "dr1_ion", "dr1_nodla", "dr1_nowings")
K_MAX = 0.2  # [s/km]: the tables, 15 cMpc^-1
IONS = ("Lya|Lya", "SiIII|SiIII", "SiII|SiII", "Lya|SiIII", "Lya|SiII", "SiIII|SiII")


def column(q: str) -> str:
    """The name of a quantity in the tables: "Lya|Lya" -> "Lya", "Lya|SiIII" -> "LyaxSiIII", "order 2" -> "order2"."""
    a, _, b = q.replace("HI-LyA", "Lya").replace("SiIII-1206", "SiIII").replace("SiII-", "SiII").replace(" ", "").partition("|")
    return a if b in ("", a) else f"{a}x{b}"


def _header(st: dict, name: str, what: str) -> str:
    m, t = st["meta"], st["treatments"][name]
    per_line = lambda d, f: ", ".join(f"{column(x + '|' + x)} {f(d[x])}" for x in LINE_IDS)  # noqa: E731
    return "\n".join(
        [
            f"P1D in {m['sim']}, snapshot {m['snap']}, z = {m['z']:.4f}: {what}. Mean flux of the lines: {t['label']} ({t['description']}).",
            f"{t['n_skewers']:,} skewers of {m['L']:.3f} cMpc along the axes {m['axes']}; pixels of {m['dv']:.4f} km/s; u = aH = {m['u']:.5f} km/s per cMpc.",
            f"mean flux: {per_line(t['mean_flux'], '{:.5f}'.format)}, total {t['mean_flux']['total']:.5f}",
            f"factors of tau: {per_line(t['scale'], '{:.6g}'.format)}; 1 + C = {t['one_plus_C']:.6f}",
            f"offsets from Lya, Dv = c ln(lambda_Lya / lambda) [km/s]: {per_line(m['delta_v'], '{:.3f}'.format)}",
            "P1D [km/s] of delta = F / <F> - 1, convention P = dv/N <|FFT delta|^2>. Every column is a term of the total: an auto and a cross as they add",
            "up in it (a cross has its factor 2; SiII is 1193 + 1190 with their mutual cross). order2 = the sum of the autos and crosses of the ions;",
            "times (1 + C)^2 they are those of the overflux of each line alone. err_ is the jackknife error over 16 patches per axis.",
            "k: the native modes of the box, 2 pi m / (3961.5 km/s). DO NOT interpolate the crosses between them: evaluate the model at these k.",
        ]
    )


def _table(path, header: str, columns: dict) -> None:
    head = header + "\n" + " ".join(f"{c:>15}" for c in columns)
    np.savetxt(path, np.column_stack(list(columns.values())), fmt="%15.7e", header=head, comments="# ")


def write(st: dict, folder=PRODUCTS) -> list:
    """Write the products of ``measurements.statistics``; returns the paths."""
    folder.mkdir(parents=True, exist_ok=True)
    m, use, out = st["meta"], st["k"] <= K_MAX, []
    k, stem = st["k"][use], f"p1d_{st['meta']['sim']}_z{st['meta']['z']:.2f}"
    base = {"k_s/km": k, "k_1/cMpc": k * m["u"]}
    autos, crosses = quantities()
    lines = ["Lya|Lya", "SiIII|SiIII", "SiII-1193|SiII-1193", "SiII-1190|SiII-1190"]
    lines += [q for q in crosses if "SiII-" in q or q == "Lya|SiIII"]
    everything = dict(k=k, k_cMpc=k * m["u"], meta=json.dumps(m))
    for name in WRITTEN:
        t = st["treatments"][name]
        p, e = ({q: v[use] for q, v in t[x].items()} for x in ("p1d", "err"))
        total = {"total": p["total"], "err_total": e["total"], "order2": p["order 2"]}
        if name == "dr1":
            total["total_apart"] = total_apart(st)[use]
        tab = lambda qs: {**{column(q): p[q] for q in qs}, **{"err_" + column(q): e[q] for q in qs}}  # noqa: E731, B023
        _table(folder / f"{stem}_{name}_ions.txt", _header(st, name, "the ions"), {**base, **total, **tab(IONS)})
        same = {f"G_{column(q)}": g[use] for q, g in t["unshifted"].items()}
        note = "\nG_axb: the cross of two lines without their separation (no factor 2): it enters the total as 2 G cos(k (Dv_a - Dv_b))"
        _table(
            folder / f"{stem}_{name}_lines.txt", _header(st, name, "the lines") + note, {**base, **total, **tab(lines), **same}
        )
        out += [folder / f"{stem}_{name}_ions.txt", folder / f"{stem}_{name}_lines.txt"]
        for q, v in {
            **total,
            **{column(q): p[q] for q in (*autos, *crosses)},
            **{"err_" + column(q): e[q] for q in (*autos, *crosses)},
        }.items():
            everything[f"{name}/{q}"] = v
        for q, g in t["unshifted"].items():
            everything[f"{name}/G_{column(q)}"], everything[f"{name}/err_G_{column(q)}"] = g[use], t["unshifted_err"][q][use]
        for ax, a in t["axis"].items():
            for q, v in a["p1d"].items():
                everything[f"{name}/axis{ax}/{column(q)}"] = v[use]
        everything[f"{name}/info"] = json.dumps(
            {x: t[x] for x in ("label", "description", "mean_flux", "scale", "one_plus_C", "n_skewers")}
        )
    np.savez_compressed(folder / f"{stem}.npz", **everything)
    return [*out, folder / f"{stem}.npz"]
