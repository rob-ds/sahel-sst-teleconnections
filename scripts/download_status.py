#!/usr/bin/env python3
"""Progress monitor for the CDS download (C3S + ERA5).

Compares the expected files (same jobs as `01_download.py`) with those already
on disk, and summarises progress, volume, file in progress and failures from the log.

Usage (in a second terminal):
    python scripts/download_status.py              # one snapshot
    watch -n 30 python scripts/download_status.py  # refresh every 30 s
    python scripts/download_status.py --log download.log
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import load_config  # noqa: E402
from sahelsst.data.cds import c3s_jobs, era5_jobs  # noqa: E402

MIN_PER_FILE = 8  # queue+download estimate per file (s51 sst took ~8 min)
FAIL_TOKENS = ("FAILED", "FALLO")  # current and pre-2026-10-30 logs


def _gb(nbytes: float) -> float:
    return nbytes / (1024 ** 3)


def _summarize(jobs):
    present = [j for j in jobs if j.out_path.exists()]
    size = sum(j.out_path.stat().st_size for j in present)
    return present, size


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--log", default="download.log", help="download log (for failures)")
    args = ap.parse_args()

    cfg = load_config()
    c3s = c3s_jobs(cfg)
    era5 = era5_jobs(cfg)
    all_jobs = c3s + era5

    c3s_done, c3s_sz = _summarize(c3s)
    era5_done, era5_sz = _summarize(era5)
    n_done = len(c3s_done) + len(era5_done)
    n_tot = len(all_jobs)
    total_sz = c3s_sz + era5_sz
    pct = 100 * n_done / n_tot if n_tot else 0

    print("C3S + ERA5 download — progress")
    print(f"  C3S:   {len(c3s_done):>3}/{len(c3s):<3} files  ·  {_gb(c3s_sz):6.1f} GB")
    print(f"  ERA5:  {len(era5_done):>3}/{len(era5):<3} files  ·  {_gb(era5_sz):6.1f} GB")
    print(f"  TOTAL: {n_done:>3}/{n_tot:<3} ({pct:4.1f}%)   ·  {_gb(total_sz):6.1f} GB")

    # Files in progress (.part) in data/raw.
    raw = Path(cfg["paths"]["raw"])
    if not raw.is_absolute():
        raw = Path(__file__).resolve().parents[1] / raw
    parts = list(raw.rglob("*.part"))
    for p in parts:
        try:
            print(f"  In progress: {p.name} ({_gb(p.stat().st_size):.2f} GB)")
        except OSError:
            pass

    # Last completed (by mtime).
    done_paths = [j.out_path for j in (c3s_done + era5_done)]
    if done_paths:
        last = max(done_paths, key=lambda p: p.stat().st_mtime)
        print(f"  Last completed: {last.name}")

    # Remaining time estimate (very rough).
    remaining = n_tot - n_done
    if remaining and not parts:
        print(f"  Remaining: {remaining} files (~{remaining * MIN_PER_FILE / 60:.1f} h approx)")

    # Failures recorded in the log. Logs written before 2026-10-30 say FALLO instead of FAILED.
    logf = Path(args.log)
    if logf.exists():
        fails = [ln.strip() for ln in logf.read_text(errors="ignore").splitlines()
                 if "✗" in ln and (":" in ln or any(t in ln for t in FAIL_TOKENS))]
        uniq = sorted(set(fails))
        print(f"  Failed (in {logf.name}): {len(uniq)}")
        for f in uniq[:10]:
            print(f"    {f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
