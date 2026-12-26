"""What is measured: the simulation, the lattices of skewers, the lines, and the mean flux each line is rescaled to.

Units: positions in comoving Mpc (cMpc), velocities in km/s, k in s/km. The skewers are those of the snapshot frame (one scale factor,
v = u y + v_pec, u = aH), periodic, every line on the velocity axis of Lya: the gas that absorbs in Lya at v absorbs in line j at v - Dv_j,
Dv_j = c ln(lambda_Lya / lambda_j).

The mean fluxes. DESI DR1 measures the mean flux of Lya only; those of the metals are DERIVED from the metal contamination fitted to its P1D
(Chaves-Montero et al. 2026, arXiv:2601.21432). Their model is delta_F = delta(v) + A delta(v + Dv), A = f / (1 - F_bar), so that a line that
is A times as deep as Lya has a mean flux F_bar^A (``skewerjax_stats.reference_data.mean_flux_desi_dr1``, which does it for Si III). Here the
same is done for the two lines of Si II: A_1193 = f_SiII / (1 - F_bar), and A_1190 = r A_1193 with r the ratio of the doublet in the paper,
its optically thin value times the fitted r_SiIIa."""

from __future__ import annotations

import numpy as np

SIM, SNAP = "TNG50-2", 25
AXES = (1, 2, 3)  # the lines of sight: x, y, z
N_PER_AXIS = 1024  # skewers per side of the lattice of an axis, L / 1024 = 0.0505 cMpc apart
SPACING_KMS = 2.0  # the requested pixel width (docs/conventions.md: converged to 0.1 % or better up to k = 0.18 s/km)
LINE_IDS = ("HI-LyA", "SiIII-1206", "SiII-1193", "SiII-1190")
GROUPS = {"Lya": ("HI-LyA",), "SiIII": ("SiIII-1206",), "SiII": ("SiII-1193", "SiII-1190")}  # the ions: Si II is the doublet
K_MAX = 0.115  # [s/km]: the right end of the figures, 8.8 cMpc^-1
K_RANGE_CMPC = (4.0, 8.0)  # [cMpc^-1]: the scales a fit of DR1 + high-resolution data adds

# arXiv:2601.21432, the table of the best-fitting parameters: the values at z = 2.2 and 4.2, a power law in 1 + z in between
METALS_DESI_DR1 = dict(
    ref="Chaves-Montero et al. 2026, arXiv:2601.21432",
    z=(2.2, 4.2),
    f_SiII=(0.0252, 0.0076),  # +0.0043 -0.0039; +0.0046 -0.0029: the flux contrast of Si II 1193 is f / (1 - F_bar) that of Lya
    r_SiIIa=(2.29, 1.82),  # +0.60 -0.49; +1.42 -0.80: the ratio 1190 / 1193 over its optically thin value
    k_SiIII=(7.44e-3, 7.6e-3),  # [s/km]: the scale beyond which each cross with Lya fades (``dr1_cross``)
    k_SiII=(3.50e-3, 1.56e-2),
    r_thin=0.277 * 1190.42 / (0.575 * 1193.28),  # f lambda of 1190 over that of 1193, the paper's oscillator strengths
)


def _node_law(z: float, nodes, values) -> float:
    """The power law in 1 + z through two nodes."""
    (z0, z1), (a, b) = nodes, values
    return float(a * ((1 + z) / (1 + z0)) ** (np.log(b / a) / np.log((1 + z1) / (1 + z0))))


def mean_flux_targets(z: float) -> dict:
    """{line id: the mean flux of DESI DR1 at redshift ``z``} (module docstring): Lya measured, the metals derived."""
    from skewerjax_stats.reference_data import mean_flux_desi_dr1

    mf, d = mean_flux_desi_dr1(z), METALS_DESI_DR1
    A = contamination(z)
    if abs(A["SiIII-1206"] - mf["A_siiii"]) > 1e-9 or d["z"] != (2.2, 4.2):
        raise RuntimeError("the amplitudes of Si III differ from SkewerJAX-stats'")
    return {"HI-LyA": mf["lya"], **{x: float(mf["lya"] ** a) for x, a in A.items()}}


def contamination(z: float) -> dict:
    """{metal line: A}, the flux contrast of the line over that of Lya of the same gas in DR1's model, on large scales."""
    from skewerjax_stats.reference_data import mean_flux_desi_dr1

    mf, d = mean_flux_desi_dr1(z), METALS_DESI_DR1
    a = _node_law(z, d["z"], d["f_SiII"]) / (1 - mf["lya"])
    r = d["r_thin"] * _node_law(z, d["z"], d["r_SiIIa"])
    return {"SiIII-1206": mf["A_siiii"], "SiII-1193": a, "SiII-1190": a * r}


def dr1_cross(z: float, k) -> dict:
    """{metal line: A D(k)}: the cross of the line with Lya over the Lya auto in DR1's best fit, the separation taken out, at ``k`` [s/km]; it enters
    their P1D as 2 A D(k) cos(k Dv), D(k) = 2 - 2 / (1 + exp(-k / k_x)). Fitted at k < 0.04 s/km: beyond, an extrapolation."""
    k, d = np.asarray(k, dtype=float), METALS_DESI_DR1
    D = {x: 2 - 2 / (1 + np.exp(-k / _node_law(z, d["z"], d[f"k_{x}"]))) for x in ("SiIII", "SiII")}
    return {x: a * D[x.split("-")[0]] for x, a in contamination(z).items()}
