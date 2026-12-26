"""The tests run on the CPU, draw without a display, and need no simulation: ``datasets`` is a small store written here."""

import os

os.environ.setdefault("JAX_PLATFORMS", "cpu")

import matplotlib  # noqa: E402

matplotlib.use("Agg")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

N, N_PIX, DV = 8, 1980, 2.0007808
Z = 3.008131


def fake_tau(rng, delta_v):
    """tau of the four lines (4, N^2, N_PIX): Gaussian absorbers at the same places in every line, each line moved by its -Dv_j (periodic) and
    the metals only in the densest absorbers."""
    period = N_PIX * DV
    v = (np.arange(N_PIX) + 0.5) * DV
    tau = np.full((4, N * N, N_PIX), 1e-4)
    for i in range(N * N):
        centre, depth = rng.uniform(0, period, 60), rng.lognormal(0, 1.2, 60)
        for j, (off, amp, b) in enumerate(zip(delta_v, (1.0, 0.02, 0.004, 0.002), (30.0, 8.0, 7.0, 7.0))):
            use = np.ones(60, bool) if j == 0 else depth > 2
            d = (v[:, None] - (centre[use] - off) + period / 2) % period - period / 2
            tau[j, i] += (amp * depth[use] * np.exp(-((d / b) ** 2))).sum(1)
    return tau.astype(np.float32)


@pytest.fixture(scope="session")
def datasets(tmp_path_factory):
    """Two axes of an N x N lattice in a store under a temporary folder."""
    from skewerjax.core import LineBundle
    from skewerjax_convergence.store import SkewerDataset, lattice_indices

    from skewerjax_hires.config import LINE_IDS, SIM, SNAP, SPACING_KMS

    root, out = tmp_path_factory.mktemp("store"), []
    delta_v = np.asarray(LineBundle(list(LINE_IDS), ref_line_id=LINE_IDS[0]).delta_v)
    for axis in (1, 2):
        cfg = dict(
            simulation=dict(name=SIM, path="none", snapshot=SNAP, axis=axis),
            preset="default",
            options=dict(
                lattice=dict(n_ref=N),
                lines=dict(line_ids=list(LINE_IDS), ref_line_id=LINE_IDS[0]),
                pixels=dict(n_pix=N_PIX, dv_kms=DV, period_kms=N_PIX * DV, spacing_kms=SPACING_KMS),
            ),
            snapshot=dict(redshift=Z, box_cMpc=51.668, u_kms_per_cMpc=76.6729),
        )
        ds = SkewerDataset.create(root, cfg)
        if len(ds.missing(N)):
            tau, ind = fake_tau(np.random.default_rng(axis), delta_v), lattice_indices(N, N)
            for q, half in enumerate(np.array_split(np.arange(N * N), 2)):
                ds.write_batch(ind[half], tau[:, half], name=f"{q}")
        out.append(ds)
    return out


@pytest.fixture(scope="session")
def stats(datasets):
    from skewerjax_hires.measurements import statistics

    return statistics(datasets, N, cache=None, workers=1, log=lambda *a: None)
