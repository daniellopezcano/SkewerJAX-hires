#!/usr/bin/env bash
# Everything after the installation, in order, each step keeping what is done: the skewers (GPU), P1D and products/, and the notebook
# executed into notebooks/01_p1d_TNG50-2.nbconvert.ipynb (not versioned), its figures copied to docs/figures/ (versioned). The same command resumes.
#
#   conda activate sjx-hires
#   screen -dmS hires-all bash scripts/run_all.sh                 # detached: survives the end of the ssh connection
#   screen -dmS hires-all bash scripts/run_all.sh --after PID     # the same, once the process PID has ended
#
# The log is $SKEWERJAX_HIRES/_logs/run_all.log; its last line is ALL DONE or FAILED.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${PYTHON:-python}"  # that of the active environment
LOGS="${SKEWERJAX_HIRES:-/home/STORAGE/SKEWERS_hires}/_logs"
mkdir -p "$LOGS"
exec > >(tee -a "$LOGS/run_all.log") 2>&1  # the terminal is kept: screen closes a window whose program lets go of it
cd "$REPO"
say() { echo "[$(date '+%F %T')] $*"; }
trap 'say "FAILED: see above; bash scripts/run_all.sh resumes"' ERR

say "start (pid $$)"
if [[ "${1:-}" == --after ]]; then
    say "waiting for the process $2"
    while kill -0 "$2" 2>/dev/null; do sleep 15; done
fi
say "the skewers"
"$PY" -u scripts/run_skewers.py run
say "P1D and the products"
"$PY" -u scripts/run_skewers.py stats
say "the notebook"
(cd notebooks && "$PY" -m jupyter nbconvert --to notebook --execute 01_p1d_TNG50-2.ipynb --output 01_p1d_TNG50-2.nbconvert.ipynb)
mkdir -p docs/figures && cp notebooks/figures/*.png docs/figures/
say "ALL DONE"
