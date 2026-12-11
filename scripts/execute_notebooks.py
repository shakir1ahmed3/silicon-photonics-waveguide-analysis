"""Execute the analysis notebooks (they read data/ only; no Meep needed).

    python scripts/execute_notebooks.py           # run and save outputs + figures
    python scripts/execute_notebooks.py --check   # run only, fail on any error
    python scripts/execute_notebooks.py 01 04     # selected notebooks
"""

import argparse
import sys
from pathlib import Path

import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("only", nargs="*", help="notebook name prefixes, e.g. 01 03")
    ap.add_argument("--check", action="store_true", help="do not write results back")
    args = ap.parse_args()

    paths = sorted((ROOT / "notebooks").glob("[0-9][0-9]_*.ipynb"))
    if args.only:
        paths = [p for p in paths if any(p.name.startswith(o) for o in args.only)]
    for path in paths:
        nb = nbformat.read(path, as_version=4)
        NotebookClient(nb, timeout=900, kernel_name="python3",
                       resources={"metadata": {"path": str(path.parent)}}).execute()
        if not args.check:
            for cell in nb.cells:  # drop execution noise that makes diffs churn
                cell.get("metadata", {}).pop("execution", None)
            nbformat.write(nb, path)
        print(f"ok  {path.relative_to(ROOT)}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
