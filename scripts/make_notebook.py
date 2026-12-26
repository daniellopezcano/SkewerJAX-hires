#!/usr/bin/env python
"""Write notebooks/01_p1d_TNG50-2.ipynb from its source, notebooks/template/p1d.txt (cells opened by ``=== markdown <id>`` or ``=== code <id>``).

python scripts/make_notebook.py            # write it
python scripts/make_notebook.py --check    # exit status 1 if it is out of date"""

import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SOURCE, NOTEBOOK, KERNEL = REPO / "notebooks/template/p1d.txt", REPO / "notebooks/01_p1d_TNG50-2.ipynb", "sjx-hires"


def render() -> str:
    cells = []
    for part in re.split(r"^=== ", SOURCE.read_text(), flags=re.M)[1:]:
        head, body = part.split("\n", 1)
        kind, cid = head.split()
        cell = dict(cell_type=kind, id=cid.replace("_", "-"), metadata={}, source=body.strip("\n").splitlines(keepends=True))
        if kind == "code":
            cell.update(execution_count=None, outputs=[])
        cells.append(cell)
    meta = dict(kernelspec=dict(display_name=KERNEL, language="python", name=KERNEL), language_info=dict(name="python"))
    nb = dict(cells=cells, metadata=meta, nbformat=4, nbformat_minor=5)
    return json.dumps(nb, indent=1, sort_keys=True, ensure_ascii=False) + "\n"


def sources(text: str) -> list:
    return [(c["cell_type"], "".join(c["source"])) for c in json.loads(text)["cells"]]


def main() -> int:
    if "--check" in sys.argv[1:]:
        ok = NOTEBOOK.exists() and sources(NOTEBOOK.read_text()) == sources(render())
        print("up to date" if ok else f"out of date: {NOTEBOOK}")
        return 0 if ok else 1
    NOTEBOOK.write_text(render())
    print(f"written: {NOTEBOOK}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
