"""P1D of Lyα, Si III 1206 and Si II 1193, 1190 at small scales (k = 4 to 8 cMpc^-1 and beyond) in TNG50-2 at z = 3, with every line at the
mean flux of DESI DR1. ``config``: the simulation, the lines and the mean fluxes; ``runs``: the stored skewers; ``measurements``: the
rescaling of tau and the P1D by terms; ``plotting``: the figures; ``products``: the files for a fit."""

__version__ = "0.1.0"

import os as _os

_os.environ.setdefault(
    "JAX_PLATFORMS", "cpu"
)  # only scripts/run_skewers.py run needs the GPU, and asks for it before importing this
