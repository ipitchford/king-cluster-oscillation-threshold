"""Compile and run every computation of the paper and test it against the stated bounds.

    python3 run_all.py              the whole computation
    python3 run_all.py --quick      digests, controls and a small part, for continuous integration
    python3 run_all.py --part wide  only the depths outside [1.5, 2.5]; --part narrow: only [1.5, 2.5]

Options: --jobs N (default: number of processors), --cxx COMPILER, --out FOLDER (must not exist).
Every run computes afresh. `check_records.py` tests stored records without computing.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import checks as C
import controls

FLAGS = ["-std=c++17", "-O3", "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror"]


def build(cxx, folder, programs):
    version = subprocess.run([cxx, "--version"], capture_output=True, text=True, check=True).stdout.split("\n")[0]
    flags = FLAGS + (["-ffp-model=strict"] if "clang" in version else ["-Wno-psabi"])
    print("compiler:", version)
    print("flags:", " ".join(flags), flush=True)
    binaries = {}
    for p in programs:
        source = [str(C.SRC / (p + ".cpp"))] if p in C.OLD else [C.wide.flag(p), str(C.wide.SRC / (p[:-1] + ".cpp"))]
        subprocess.run([cxx, *flags, *source, "-o", str(folder / p)], check=True)
        binaries[p] = C.digest((folder / p).read_bytes())
    return binaries


def run_one(folder, records, binaries, job):
    p, a = job
    t = time.monotonic()
    r = subprocess.run([str(folder / p), *map(str, a)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    path = records / (C.name_of(p, a) + ".log")
    C.write_record(path, p, a, binaries[p], r.returncode, r.stdout)
    C.need(r.returncode == 0, f"{C.name_of(p, a)} ended with status {r.returncode}: {r.stdout[-300:].decode(errors='replace')}")
    C.CHECK[p](a, C.read_record(path.read_bytes(), p, a, binaries[p])[0])
    return C.name_of(p, a), time.monotonic() - t


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--quick", action="store_true")
    cli.add_argument("--part", choices=["all", "narrow", "wide"], default="all")
    cli.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    cli.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    cli.add_argument("--out", type=Path)
    o = cli.parse_args()
    sys.stdout.reconfigure(line_buffering=True)
    begin = time.monotonic()
    print("FRESH RUN", "(quick: a part of the computation)" if o.quick else f"(part: {o.part})")
    print("digests of", C.check_files(), "files agree")
    C.need(shutil.which(o.cxx), "compiler not found: " + o.cxx)
    if o.out is None:
        (C.ROOT / "work").mkdir(exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="run-", dir=C.ROOT / "work"))
    else:
        work = o.out
        work.mkdir(parents=True)
    records, programs = work / "records", work / "programs"
    records.mkdir()
    programs.mkdir()
    print("folder:", work)
    for f in ("theta.py", "constants.py"):
        subprocess.run([sys.executable, str(C.SRC / f)], check=True)
    C.check_inputs(o.part)
    jobs = C.jobs_of(o.part, o.quick)
    needed = ["period", *(p for p, _ in jobs)]
    binaries = build(o.cxx, programs, dict.fromkeys(needed))
    r = subprocess.run([str(programs / "period"), "16", "64"], capture_output=True, text=True)
    C.need(r.returncode == 1 and "failed" in r.stdout, "a mesh that is too coarse was not rejected")
    print("control: a coarse mesh is rejected by the period program", flush=True)
    if o.part != "narrow":
        for p, a in (("gap4", (4, 120, 127, 128, 96, 256, 32)), ("witness5", (5, "7.25", 4096, 65536, 6, 40, 1))):
            r = subprocess.run([str(programs / p), *map(str, a)], capture_output=True, text=True)
            C.need(r.returncode == 2 and re.search(r"^exact (norm|depth) ", r.stdout, re.M), "a mesh that is too coarse was not rejected by " + p)
            print("control: a coarse mesh is rejected by the program", p, flush=True)

    # Long runs first.
    kinds = ["period", "scalar", "mid", "residual", "sweep", "gap", "witness", "cover", "grouped"]
    order = sorted(jobs, key=lambda j: kinds.index(j[0].rstrip("012345")))
    with ThreadPoolExecutor(max(1, o.jobs)) as pool:
        waiting = [pool.submit(run_one, programs, records, binaries, j) for j in order]
        try:
            for i, w in enumerate(as_completed(waiting), 1):
                name, t = w.result()
                print(f"{i:4}/{len(jobs)} {name} {t:.1f} s", flush=True)
        except BaseException:
            pool.shutdown(cancel_futures=True)
            raise
    worst = C.check_all(records, jobs, binaries)
    for key, v in sorted(worst.items()):
        print(f"  {key}: {float(v):.12g}")
    print("controls rejected:", controls.run(records, o.part) + (1 if o.part == "narrow" else 3))
    print(f"elapsed {time.monotonic() - begin:.0f} s")
    if o.quick:
        print("QUICK RUN SUCCEEDED. It does not prove the inequalities of the paper.")
    elif o.part != "all":
        print(f"ALL {len(jobs)} COMPUTATIONS OF THE PART '{o.part}' SUCCEEDED (fresh run). The other part was not run.")
    else:
        print(f"ALL {len(jobs)} COMPUTATIONS AND ALL CHECKS SUCCEEDED (fresh run).")


if __name__ == "__main__":
    try:
        main()
    except (C.Rejected, subprocess.CalledProcessError, OSError) as e:
        sys.exit(f"FAILED: {e}")
