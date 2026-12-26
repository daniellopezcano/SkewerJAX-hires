"""The stored skewers: everything is SkewerJAX-convergence's (``extract``: one resumable command; ``store.SkewerDataset``), with the options
of ``config``: the ``default`` preset (cell crossings, integrated Voigt profile, snapshot frame). One dataset per line of sight. The command line is ``scripts/run_skewers.py``."""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np

from skewerjax_hires.config import AXES, LINE_IDS, N_PER_AXIS, SIM, SNAP, SPACING_KMS
from skewerjax_hires.paths import DATA_DIR, HIRES_DIR

FREE_MARGIN_GB = 20.0  # disk space a run must leave free
# skewers per pass over the snapshot. The memory model of ``extract`` counts the cells of every skewer apart; on the 1024^2 lattice neighbours
# share them, and it overestimates six times (63 GB for 29,120 skewers, 10 GB used). With 2^17, 8 passes per axis instead of 36
PASS_SKEWERS = 2**17


def _reader():
    from skewerjax.simulations import ArepoHDF5Reader

    return ArepoHDF5Reader(Path(DATA_DIR) / SIM, SNAP)


def dataset_config(reader, axis: int) -> dict:
    """The configuration of the dataset of a line of sight: its options are its identity."""
    from skewerjax_convergence import extraction as se

    o = se.dataset_options(reader.header, spacing_kms=SPACING_KMS, line_ids=LINE_IDS)
    return se.dataset_config(reader, SIM, SNAP, axis, o, preset="default")


def run_axis(axis: int, n: int = N_PER_AXIS, root=None, *, devices=None, device_name="cpu", log=print, dry_run=False) -> dict:
    """Fill the n x n lattice of a line of sight: the skewers stored are kept, so that a second call resumes an interrupted one. Refuses to
    start if it would leave less than ``FREE_MARGIN_GB`` on the disk. Returns the plan (``skewerjax_convergence.extraction.plan``)."""
    from skewerjax_convergence import extraction as se
    from skewerjax_convergence.store import SkewerDataset

    root = Path(root or HIRES_DIR)
    reader = _reader()
    cfg = dataset_config(reader, axis)
    p = se.plan(root, cfg, [n])
    n_pix = cfg["options"]["pixels"]["n_pix"]
    need = p["new_total"] * len(LINE_IDS) * n_pix * 4 / 1e9
    disk = root
    while not disk.exists():
        disk = disk.parent
    free = shutil.disk_usage(disk).free / 1e9
    log(
        f"axis {axis}: {p['new_total']:,} of {n * n:,} skewers to compute, {need:.1f} GB to write, {free:.0f} GB free; {p['path']}"
    )
    if dry_run or not p["new_total"]:
        return p
    if need > free - FREE_MARGIN_GB:
        raise RuntimeError(
            f"{need:.1f} GB to write, {free:.0f} GB free: free some space first ({FREE_MARGIN_GB:.0f} GB must be left)."
        )
    ds = SkewerDataset.create(root, cfg)
    se.extract(ds, reader, [n], devices=devices, device_name=device_name, skewers_per_pass=PASS_SKEWERS, log=log)
    return p


def open_dataset(axis: int, root=None):
    """The dataset (``skewerjax_convergence.store.SkewerDataset``) of a line of sight: the one in the store with the lines and the pixels of
    ``config``, found without the snapshot, so that the notebook needs the stored skewers only."""
    from skewerjax_convergence.store import SkewerDataset

    base = Path(root or HIRES_DIR) / SIM / f"snap_{SNAP:03d}" / f"axis_{axis}"
    hits = []
    for f in sorted(base.glob("*/config.json")):
        ds = SkewerDataset.open(root or HIRES_DIR, SIM, SNAP, axis, f.parent.name)
        px = ds.config["options"]["pixels"]
        if ds.line_ids == LINE_IDS and px.get("spacing_kms") == SPACING_KMS and ds.config.get("preset") == "default":
            hits.append(ds)
    if len(hits) != 1:
        raise FileNotFoundError(
            f"{len(hits)} datasets of {LINE_IDS} at {SPACING_KMS} km/s in {base}: python scripts/run_skewers.py run"
        )
    return hits[0]


def open_datasets(axes=AXES, n: int = N_PER_AXIS, root=None) -> list:
    """The datasets of ``axes``; an error if one lacks a skewer of its n x n lattice."""
    out = [open_dataset(a, root) for a in axes]
    for ds in out:
        if not ds.complete(n):
            raise RuntimeError(
                f"axis {ds.axis}: {len(ds.missing(n)):,} of {n * n:,} skewers missing: python scripts/run_skewers.py run"
            )
    return out


def column_density(tau, dv: float, line_id: str) -> np.ndarray:
    """The column density [cm^-2] of the absorbing ion along each skewer (its whole length) from tau (..., N_pix) as computed:
    N = int tau dv / (pi e^2 / (m_e c) f lambda)."""
    from skewerjax.core import get_line

    ln = get_line(line_id)
    return np.asarray(tau, dtype=np.float64).sum(-1) * dv / (2.654e-15 * ln.f_osc * ln.lambda0_A)
