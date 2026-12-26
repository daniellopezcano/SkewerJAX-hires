"""Where the data live, outside this repository: ``HIRES_DIR``, ``$SKEWERJAX_HIRES``, default ``/home/STORAGE/SKEWERS_hires``: the stored
skewers (``<sim>/snap_NNN/axis_a/<hash>/``, the layout of SkewerJAX-convergence's store) and the cached statistics (``_statistics/``). The
snapshots are ``skewerjax.utils.paths.DATA_DIR`` (``$SKEWERJAX_DATA``), read only."""

from __future__ import annotations

import os
from pathlib import Path

from skewerjax.utils.paths import DATA_DIR  # noqa: F401

REPO = Path(__file__).resolve().parents[1]
HIRES_DIR = Path(os.environ.get("SKEWERJAX_HIRES", "/home/STORAGE/SKEWERS_hires")).expanduser()
STATS_DIR = HIRES_DIR / "_statistics"
PRODUCTS = REPO / "products"
