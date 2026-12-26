#!/usr/bin/env python
"""Compute and store the skewers of TNG50-2 (``skewerjax_hires.runs``), then measure their P1D and write the products.

    python scripts/run_skewers.py plan                    # what is stored, what is missing, the space it takes
    python scripts/run_skewers.py run --axis 1 2 3        # the 1024^2 lattices, on the GPU; the same command resumes
    python scripts/run_skewers.py stats                   # the mean flux and P1D of every treatment (cached), and products/

Run it in tmux or screen: about 32 minutes per axis on an RTX 3060, 33 GB each; stats, 23 minutes."""

import argparse
import functools
import os
import sys
import time

os.environ.setdefault("JAX_PLATFORMS", "cuda,cpu" if "run" in sys.argv[1:2] else "cpu")

from skewerjax_hires.config import AXES, N_PER_AXIS  # noqa: E402

log = functools.partial(print, flush=True)


def _stamped(*a):
    log(time.strftime("[%Y-%m-%d %H:%M:%S]"), *a)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=("plan", "run", "stats"))
    ap.add_argument("--axis", type=int, nargs="+", default=list(AXES), choices=AXES)
    ap.add_argument("--n", type=int, default=N_PER_AXIS, help="skewers per side (a power of two; nested lattices)")
    ap.add_argument("--device", choices=("gpu", "cpu"), default="gpu")
    a = ap.parse_args()
    if a.what == "stats":
        from skewerjax_hires import measurements, products
        from skewerjax_hires.runs import open_datasets

        st = measurements.statistics(open_datasets(a.axis, a.n), a.n, log=_stamped)
        for f in products.write(st):
            log(f"written: {f}")
        return 0
    from skewerjax_hires import runs

    devices = None
    if a.what == "run":
        import jax

        devices = jax.devices(a.device)
    for axis in a.axis:
        runs.run_axis(axis, a.n, devices=devices, device_name=a.device, log=_stamped, dry_run=a.what == "plan")
    return 0


if __name__ == "__main__":
    sys.exit(main())
