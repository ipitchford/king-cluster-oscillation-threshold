# Replay receipt

All runs were made by the producer. They are not an independent reproduction. The 768 computations were made in two parts, each in a run of its own. There has been no single run of all 768.

| Run | System | Result |
|---|---|---|
| Part `narrow`, (N1) to (N5), complete | macOS, arm64, GCC 16.1 | all 169 computations |
| Part `wide`, (N6) to (N9), complete | macOS, arm64, GCC 16.1 | all 599 computations |
| Part `narrow`, complete | Linux (Debian), aarch64, GCC 14.2.0, CPython 3.14.11 | all 169 computations, 11,020 s with one job; all 225,072 numbers printed in hexadecimal equal to those of the run on macOS |
| Part `wide`, complete | Linux (Debian), aarch64, GCC 14.2.0, CPython 3.14.11 | all 599 computations, 6,254 s with one job; all 315,574 numbers printed in hexadecimal equal to those of the run on macOS |
| `check_records.py` on all 768 records from macOS, and on all 768 from Linux | macOS, arm64, CPython 3.14.7, plain and with `-O` | `STORED RECORDS ARE CONSISTENT. No interval program was run.` |
| `run_all.py --quick` with `python -O`, on the files unpacked from the release ZIP | macOS, arm64, CPython 3.14.7 | made before the release was published; the result is in the release notes on GitHub |
| Digests and `run_all.py --quick` by the research CI | Linux, x86-64, CPython 3.14, GCC 14 | on every push |

The records of the complete runs are not included. A check of stored records recomputes nothing, and only a new run establishes the values. The C++ sources of the four runs are byte for byte those of this package. The two runs of the part `narrow` were started by an earlier version of the Python driver and checker, before the part `wide` was added; the final checker accepts their records. After the runs of the part `wide` only sentences in `package/README.md` changed (see `PROVENANCE.md`).
