#!/usr/bin/env python3
"""Benchmark B_file ASCII vs binary loading on a cube mesh.

Stages a channel case with B_profile=file, writes the field in each format, runs
it at the requested rank counts, and reports the solver's own timing line
(``B_file read ... bcast ... div/curl check ...``) plus the external wall time.

Usage:
  python3 tests/tools/bench_bfield_io.py --exe bin/CHAPSim [--mesh 100] [--ranks 1,2,4]
MPIEXEC may include launcher flags, e.g. MPIEXEC='mpirun --oversubscribe'.
"""

import argparse
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/tools"))
import run_mhd_bfield_file as h  # noqa: E402

LAYOUTS = {1: (1, 1), 2: (1, 2), 4: (2, 2)}
TIMING = re.compile(r"B_file read\s+([-+0-9.Ee]+)\s+s, bcast\s+([-+0-9.Ee]+)\s+s, "
                    r"div/curl check\s+([-+0-9.Ee]+)\s+s")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT / "bin/CHAPSim")
    parser.add_argument("--mesh", type=int, default=100, help="cube side (cells)")
    parser.add_argument("--ranks", default="1,2,4", help="comma-separated rank counts (1, 2 or 4)")
    parser.add_argument("--timeout", type=int, default=600, help="seconds per run")
    parser.add_argument("--workdir", type=Path, help="parent directory for scratch runs")
    parser.add_argument("--keep", action="store_true", help="retain scratch after success")
    args = parser.parse_args()
    args.exe = args.exe.resolve()
    mpiexec = shlex.split(os.environ.get("MPIEXEC", "mpirun"))
    ranks_requested = [int(value) for value in args.ranks.split(",") if value.strip()]
    if any(ranks not in LAYOUTS for ranks in ranks_requested):
        parser.error(f"supported --ranks values are {sorted(LAYOUTS)}")
    mesh = (args.mesh, args.mesh, args.mesh)
    work = Path(tempfile.mkdtemp(prefix="chapsim-bfield-bench-", dir=args.workdir)).resolve()
    print(f"mesh {mesh[0]}x{mesh[1]}x{mesh[2]} = {mesh[0]*mesh[1]*mesh[2]:,} cells; "
          f"scratch {work}", flush=True)

    rows = []
    try:
        for ranks in ranks_requested:
            for fmt in ("ascii", "binary"):
                name = f"bench_{fmt}_np{ranks}"
                case = h.stage(work, name, h.CHANNEL, layout=LAYOUTS[ranks], mesh=mesh,
                               unstretched=True, mhd={"B_file": "bfield.dat"})
                h.generate(case, mesh, "uniform", "--Bx", "0", "--By", "1", "--Bz", "0",
                           "--format", fmt)
                ini = (case / "input_chapsim.ini").read_text(encoding="utf-8")
                ini = re.sub(r"(?m)^niterflowlast\s*=.*$", "niterflowlast= 1", ini)
                (case / "input_chapsim.ini").write_text(ini, encoding="utf-8")
                started = time.time()
                log = h.capture([*mpiexec, "-np", str(ranks), str(args.exe)], case,
                                "solver.log", args.timeout)
                wall = time.time() - started
                match = TIMING.search(log)
                if match is None:
                    raise RuntimeError(f"{name}: missing B_file timing line")
                read, bcast, check = (float(value) for value in match.groups())
                rows.append((fmt, ranks, LAYOUTS[ranks], read, bcast, check, wall))
                print(f"  {fmt:6s} NP={ranks}: read {read:.4f} s, bcast {bcast:.4f} s, "
                      f"check {check:.4f} s, wall {wall:.1f} s", flush=True)
    finally:
        if not args.keep:
            shutil.rmtree(work, ignore_errors=True)

    print("\n| format | NP | layout | read (s) | bcast (s) | check (s) | wall (s) |", flush=True)
    print("|---|---|---|---|---|---|---|", flush=True)
    for fmt, ranks, layout, read, bcast, check, wall in rows:
        print(f"| {fmt} | {ranks} | {layout[0]}x{layout[1]} | {read:.4f} | {bcast:.4f} | "
              f"{check:.4f} | {wall:.1f} |", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
