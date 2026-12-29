"""Test stored records of a full run without computing anything.

    python3 check_records.py FOLDER [narrow|wide|all]

This compares the records with the present source files and with the bounds of the paper, and tests
coverage. It cannot show that the records were produced by these programs; only a fresh run can.
"""
import subprocess
import sys
from pathlib import Path

import checks as C
import controls


def main():
    part = sys.argv[2] if len(sys.argv) == 3 else "all"
    C.need(len(sys.argv) in (2, 3) and part in ("narrow", "wide", "all"), "usage: check_records.py FOLDER [narrow|wide|all]")
    folder = Path(sys.argv[1])
    print("RECORD CHECK (nothing is recomputed)")
    print("digests of", C.check_files(), "files agree")
    C.check_inputs(part)
    for key, v in sorted(C.check_all(folder, C.jobs_of(part)).items()):
        print(f"  {key}: {float(v):.12g}")
    print("controls rejected:", controls.run(folder, part))
    print(f"PART: {part}")
    print("STORED RECORDS ARE CONSISTENT. No interval program was run.")


if __name__ == "__main__":
    try:
        main()
    except (C.Rejected, subprocess.CalledProcessError, OSError) as e:
        sys.exit(f"FAILED: {e}")
