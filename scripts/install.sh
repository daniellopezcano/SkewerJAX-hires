#!/usr/bin/env bash
# The installation of SkewerJAX-hires in one command (README: Installation). From anywhere in a clone:
#
#   bash scripts/install.sh                     # the conda environment sjx-hires and the notebooks' kernel
#   bash scripts/install.sh --env NAME          # another environment (and kernel) name
#
# 1. SkewerJAX-core, SkewerJAX-stats and SkewerJAX-convergence, next to this repository (../SkewerJAX-*): used as they
#    are when there (never modified), else cloned from https://github.com/daniellopezcano;
# 2. the conda environment of environment.yml (the four repositories editable); when it exists
#    already, the four repositories are installed into it again;
# 3. the Jupyter kernel of the notebooks;
# 4. the tests.
#
# Needs git and conda. Safe to run again.
set -euo pipefail

ENV=sjx-hires
while [[ $# -gt 0 ]]; do
    case "$1" in
        --env) ENV="${2:?--env needs a name}"; shift 2 ;;
        -h|--help) sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "unknown option: $1 (--help)" >&2; exit 2 ;;
    esac
done

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SIBLINGS=(SkewerJAX-core SkewerJAX-stats SkewerJAX-convergence)
step() { printf '\n==> %s\n' "$*"; }
die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
in_env() { conda run --no-capture-output -n "$ENV" "$@"; }

command -v git >/dev/null || die "git is not installed"
command -v conda >/dev/null || die "conda is not on PATH"
cd "$REPO"

for name in "${SIBLINGS[@]}"; do
    step "$name"
    if [[ -f "../$name/pyproject.toml" ]]; then
        echo "found: $(cd "../$name" && pwd)"
    else
        git clone "https://github.com/daniellopezcano/$name.git" "../$name"
    fi
done

step "the conda environment $ENV"
if conda env list | awk '{print $1}' | grep -qx "$ENV"; then
    echo "$ENV exists: installing the four repositories into it again"
    in_env pip install -e ../SkewerJAX-core -e ../SkewerJAX-stats -e ../SkewerJAX-convergence -e ".[dev,notebooks]"
else
    conda env create -f environment.yml -n "$ENV"
fi

step "the Jupyter kernel $ENV"
in_env python -m ipykernel install --user --name "$ENV" --display-name "$ENV"

step "the tests"
in_env python -m pytest

printf '\nDone. Next: conda activate %s\n' "$ENV"
