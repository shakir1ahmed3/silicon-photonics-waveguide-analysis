"""Shared settings for the MPB sweep scripts (run inside the Meep env)."""

from __future__ import annotations

import csv
import os
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DATA.mkdir(exist_ok=True)

WAVELENGTH = 1.55
N_WATER = 1.330
N_ANALYTE = 1.335
# Resolution (pixels/um) for the sweeps; chosen from data/convergence.csv.
RESOLUTION = int(os.environ.get("SIPH_RES", 128))


def resolution(default: int = 128) -> int:
    return int(os.environ.get("SIPH_RES", default))


def out_path(stem: str, res: int, default: int) -> Path:
    """data/<stem>.csv at the script's default resolution, else data/<stem>_res<R>.csv."""
    return DATA / (f"{stem}.csv" if res == default else f"{stem}_res{res}.csv")


def load_rows(path: Path) -> list[dict]:
    """Rows already saved by an earlier (possibly interrupted) run, so sweeps can resume."""
    if not path.exists():
        return []
    with open(path, newline="") as fh:
        return [{k: _num(v) for k, v in r.items()} for r in csv.DictReader(fh)]


def done(rows: list[dict], **key) -> bool:
    return any(all(abs(float(r[k]) - float(v)) < 1e-9 if isinstance(v, (int, float)) else r[k] == v
                   for k, v in key.items()) for r in rows)


def _num(v: str):
    try:
        return float(v)
    except ValueError:
        return v


def write_rows(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path.relative_to(ROOT)} ({len(rows)} rows)", flush=True)


class Timer:
    def __enter__(self):
        self.t = time.time()
        return self

    def __exit__(self, *exc):
        self.s = time.time() - self.t


def pick(modes, pol: str, order: int = 0):
    """The order-th mode of a polarisation (modes come sorted by n_eff)."""
    hits = [m for m in modes if m.pol == pol]
    return hits[order] if len(hits) > order else None
