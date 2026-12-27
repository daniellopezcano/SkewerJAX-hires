"""The measurement on a synthetic store, the products, the figures, and the notebook against its source."""

import importlib.util
import json
import os
from pathlib import Path

import numpy as np
import pytest
from conftest import N

from skewerjax_hires import measurements as ms
from skewerjax_hires import separations as sep
from skewerjax_hires.config import LINE_IDS, contamination, dr1_cross, mean_flux_targets

REPO = Path(__file__).resolve().parents[1]


def test_the_mean_fluxes_of_dr1():
    t = mean_flux_targets(3.008131)
    assert t["HI-LyA"] == pytest.approx(0.68305, abs=1e-5) and t["SiIII-1206"] == pytest.approx(0.98027, abs=1e-5)
    assert t["SiII-1193"] == pytest.approx(0.98277, abs=2e-5) and t["SiII-1190"] == pytest.approx(0.98295, abs=2e-5)
    A = contamination(2.2)  # at a node: f / (1 - F_bar) with the f of the paper
    F = mean_flux_targets(2.2)["HI-LyA"]
    assert A["SiII-1193"] == pytest.approx(0.0252 / (1 - F))
    assert dr1_cross(2.2, 0.0)["SiII-1193"] == pytest.approx(A["SiII-1193"]) and dr1_cross(2.2, 0.1)["SiII-1193"] < 1e-9


def test_every_line_reaches_its_mean_flux(stats):
    for name in ("dr1", "dr1_nodla"):
        for x in LINE_IDS:
            assert stats["treatments"][name]["mean_flux"][x] == pytest.approx(stats["meta"]["targets"][x], abs=1e-6)
    ion, raw = stats["treatments"]["dr1_ion"]["scale"], stats["treatments"]["lya_only"]
    assert ion["SiII-1190"] == ion["SiII-1193"]
    assert raw["mean_flux"]["SiIII-1206"] == pytest.approx(stats["meta"]["mean_flux_sim"]["SiIII-1206"], abs=1e-6)


def test_the_crosses_at_the_amplitude_of_dr1(stats):
    t, k, z = stats["treatments"]["dr1_cross"], stats["k"], stats["meta"]["z"]
    use = (k > ms.CROSS_K[0]) & (k < ms.CROSS_K[1])
    for x in ("SiIII-1206", "SiII-1193"):
        got = (t["unshifted"][f"HI-LyA|{x}"][use] / t["p1d"]["Lya|Lya"][use]).mean()
        assert got == pytest.approx(dr1_cross(z, k[use])[x].mean(), rel=0.01)
    assert t["scale"]["SiII-1190"] == t["scale"]["SiII-1193"]


def test_the_spectra_against_a_direct_computation(datasets, stats):
    """The total and the autos with skewer_p1d of SkewerJAX-stats; a cross with FFTs; the two axes pooled."""
    from skewerjax_stats import skewer_p1d

    s = [d.load(N) for d in datasets]
    t = stats["treatments"]["dr1"]
    tau = np.concatenate([x.tau for x in s], 1).astype(float) * np.array([t["scale"][x] for x in LINE_IDS])[:, None, None]
    F = np.exp(-tau)
    F = np.concatenate([F, F.prod(0)[None]])
    d = F / F.mean((1, 2))[:, None, None] - 1
    k, P = skewer_p1d(d, s[0].dv)
    use = slice(1, ms.N_MODES + 1)
    c2 = t["one_plus_C"] ** 2
    np.testing.assert_allclose(stats["k"], k[use], rtol=1e-12)
    np.testing.assert_allclose(t["p1d"]["total"], P[-1, use], rtol=1e-3, atol=1e-6)
    np.testing.assert_allclose(t["p1d"]["Lya|Lya"] * c2, P[0, use], rtol=1e-3, atol=1e-6)
    np.testing.assert_allclose(t["p1d"]["SiII-1190|SiII-1190"] * c2, P[3, use], rtol=1e-3, atol=1e-6)
    ft = np.fft.rfft(d, axis=-1)
    x = 2 * s[0].dv / d.shape[-1] * (ft[0] * ft[1].conj()).mean(0).real[use]
    np.testing.assert_allclose(t["p1d"]["Lya|SiIII"] * c2, x, atol=2e-4 * np.abs(x).max())


def test_the_terms_add_up(stats):
    for t in stats["treatments"].values():
        p = t["p1d"]
        ions = sum(p[q] for q in ("Lya|Lya", "SiIII|SiIII", "SiII|SiII", "Lya|SiIII", "Lya|SiII", "SiIII|SiII"))
        np.testing.assert_allclose(ions, p["order 2"], rtol=1e-9)
        np.testing.assert_allclose(
            p["SiII|SiII"], p["SiII-1193|SiII-1193"] + p["SiII-1190|SiII-1190"] + p["SiII-1193|SiII-1190"], atol=1e-12
        )


def test_the_unshifted_crosses(stats):
    """The absorbers of the fake lines are at the same velocity of the gas: without the separation, the cross is real and positive, and the shift
    with cos(k (Dv_a - Dv_b)) gives the cross of the total back, wrapped or not."""
    t, dv, k = stats["treatments"]["dr1"], stats["meta"]["delta_v"], stats["k"]
    g, im = t["unshifted"]["SiIII-1206|SiII-1190"], t["unshifted_imag"]["SiIII-1206|SiII-1190"]
    assert (g[:60] > 0).all() and np.abs(im[:60]).max() < 0.05 * g[:60].max()
    phase = k * (dv["SiIII-1206"] - dv["SiII-1190"])
    np.testing.assert_allclose(2 * (g * np.cos(phase) - im * np.sin(phase)), t["p1d"]["SiIII|SiII-1190"], atol=1e-10)
    a = stats["treatments"]["dr1_apart"]["unshifted"]["SiIII-1206|SiII-1190"]  # moved in the box, taken back here
    np.testing.assert_allclose(a[:60], g[:60], rtol=0.1)


def test_blacked_out_skewers():
    tau = np.zeros((4, 3, 10), np.float32)
    tau[0] = 5.0  # Lya does not count
    tau[2, 1] = 1e-3
    tau[1, 2, :9] = 1.0  # one clear pixel is enough
    assert ms.blacked_out(tau, [1.0, 1.0, 100.0, 1.0]).tolist() == [False, True, False]


def test_the_cache(datasets, tmp_path):
    a = ms.statistics(datasets[:1], N, cache=tmp_path, workers=1, log=lambda *a: None)
    said = []
    b = ms.statistics(datasets[:1], N, cache=tmp_path, workers=1, log=said.append)
    assert said[0].startswith("read") and len(list(tmp_path.glob("*.npz"))) == 1
    np.testing.assert_array_equal(a["treatments"]["dr1"]["err"]["total"], b["treatments"]["dr1"]["err"]["total"])


def test_a_cache_of_another_user(datasets, stats, tmp_path):
    """Data that can be read but not written: the statistics come out all the same, and nothing is left behind."""
    if os.geteuid() == 0:
        pytest.skip("root writes everywhere")
    said = []
    tmp_path.chmod(0o555)
    try:
        out = ms.statistics(datasets, N, cache=tmp_path, workers=1, log=said.append)
    finally:
        tmp_path.chmod(0o755)
    assert said[-1].startswith("not saved") and not list(tmp_path.iterdir())
    np.testing.assert_allclose(out["treatments"]["dr1"]["p1d"]["total"], stats["treatments"]["dr1"]["p1d"]["total"])


def test_the_products(stats, tmp_path):
    from skewerjax_hires import products

    files = products.write(stats, tmp_path)
    text = next(f for f in files if f.name.endswith("_dr1_ions.txt")).read_text().splitlines()
    names = [x for x in text if x.startswith("#")][-1][1:].split()
    c = dict(zip(names, np.loadtxt(tmp_path / next(f for f in files if f.name.endswith("_dr1_ions.txt")).name).T))
    np.testing.assert_allclose(
        c["Lya"] + c["SiIII"] + c["SiII"] + c["LyaxSiIII"] + c["LyaxSiII"] + c["SiIIIxSiII"], c["order2"], rtol=1e-5
    )
    with np.load(files[-1]) as z:
        np.testing.assert_allclose(z["dr1/total"], c["total"], rtol=1e-6)
        assert json.loads(str(z["dr1/info"]))["n_skewers"] == 2 * N * N


def test_the_figures(datasets, stats):
    import matplotlib.pyplot as plt

    from skewerjax_hires import plotting as mp

    t, m = stats["treatments"]["dr1"], stats["meta"]
    s = datasets[0].load(N)
    one = dict(kind="one", tau=s.tau[:, 0], v=s.v)
    for fig, _ in (
        mp.plot_tau_flux(one, t["scale"], m),
        mp.plot_same_gas([one, one], t["scale"], m),
        mp.plot_p1d_autos(stats, x_max=0.1),
        mp.plot_p1d_crosses(stats, x_max=0.1),
        mp.plot_unshifted(stats, x_max=0.1),
        mp.plot_treatments(stats, x_max=0.1),
        mp.plot_totals(stats, dict(z=3.0, k=[0.01, 0.02], kP_pi=[0.06, 0.07], kP_pi_err=[0.001, 0.001]), x_max=0.1),
        mp.plot_xi_box(sep.xi1d(stats)),
    ):
        fig.canvas.draw()
        plt.close(fig)


def test_the_box_is_too_short_for_the_lines(stats):
    from skewerjax_stats import LineSeparationWarning

    with pytest.warns(LineSeparationWarning):
        c = sep.box_check(stats["meta"])
    assert {"folded", "mixed", "beyond", "overlap"} == set(c["flags"]) and len(c["pairs"]) == 6
    first = c["pairs"][0]
    assert first["separation"] == pytest.approx(2270.0, abs=0.1) and first["folded"] == pytest.approx(1691.6, abs=0.1)


def test_xi1d_at_the_true_separations(datasets, stats):
    """The peaks of the crosses of Lya within 2 pixels of the separations; the terms against the xi of the transmissions themselves, up to the
    constant and the modes that are not stored; the errors."""
    x, m, t = sep.xi1d(stats, "dr1"), stats["meta"], stats["treatments"]["dr1"]
    for D, lags, cross in zip(x["separations"], x["pair_lags"], x["crosses"]):
        assert abs(lags[np.argmax(cross)] - D) < 2 * m["dv"] + 10
        assert lags[0] == pytest.approx(D - m["period"] / 2, abs=m["dv"])
    tau = (
        np.concatenate([d.load(N).tau for d in datasets], 1).astype(float)
        * np.array([t["scale"][q] for q in LINE_IDS])[:, None, None]
    )
    F = np.exp(-tau)
    d = F / F.mean((1, 2))[:, None, None] - 1
    f = np.fft.rfft(d)
    f[..., 0] = f[..., ms.N_MODES + 1 :] = 0
    n, dv = d.shape[-1], m["dv"]
    direct = np.fft.irfft((f[1].conj() * f[0]).mean(0), n=n) / n / t["one_plus_C"] ** 2  # <SiIII(v) Lya(v + r)>, r = 0 .. period
    k = np.rint(x["pair_lags"][0] / dv).astype(int) % n
    np.testing.assert_allclose(x["crosses"][0], direct[k], atol=2e-3 * np.abs(direct).max())
    P2 = t["p1d"]["order 2"]
    r0 = np.flatnonzero(x["lags"] == 0)[0]
    np.testing.assert_allclose((x["total"] - x["rest"])[r0], 2 * P2.sum() / m["period"], rtol=1e-6)
    assert (x["crosses_err"] > 0).all()
    with pytest.raises(ValueError, match="moves the lines"):
        sep.xi1d(stats, "dr1_apart")


def test_xi3d_stored_and_read(datasets, stats, tmp_path):
    said, m = [], stats["meta"]
    assert sep.xi3d(datasets, stats, "dr1", N, cache=tmp_path, compute=False) is None
    a = sep.xi3d(datasets, stats, "dr1", N, cache=tmp_path, log=said.append)
    assert len(list(tmp_path.glob("xi3d_*.npz"))) == 2 and len(said) == 4
    b = sep.xi3d(datasets, stats, "dr1", N, cache=tmp_path, compute=False)
    assert a.keys() == b.keys() and a["terms"] == b["terms"]
    np.testing.assert_array_equal(a["xi_map"], b["xi_map"])
    assert sep.xi3d(datasets, stats, "dr1_cross", N, cache=tmp_path, compute=False) is None  # other mean fluxes, other files
    k = a["terms"].index((0, 1))
    los = a["xi_map"][k][:, 0]
    assert abs(a["rpar"][np.nanargmax(los)] * a["kms_per_cMpc"] - 2270.0) < 2 * m["dv"] + 10
    for t in (*sep.NO_LAGS, *sep.SELECTED):
        with pytest.raises(ValueError, match="no xi3D"):
            sep.xi3d(datasets, stats, t, N, cache=tmp_path)


def test_the_notebook_is_its_source():
    spec = importlib.util.spec_from_file_location("make_notebook", REPO / "scripts" / "make_notebook.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.sources(mod.NOTEBOOK.read_text()) == mod.sources(mod.render()), "python scripts/make_notebook.py"
