# Environment

- A C++17 compiler (GCC or Clang) for a machine with IEEE binary64 arithmetic, gradual underflow and rounding to nearest. `package/run_all.py` sets the flags, among them `-ffp-contract=off -fno-fast-math`. Only the standard library is needed.
- Python 3.9 or later without further packages.
- Complete runs of both parts were made on an Apple silicon computer with macOS (arm64, GCC 16.1) and on Linux (aarch64, Debian, GCC 14.2.0); see `REPLAY_RECEIPT.md`. The research CI makes the quick selection on GitHub's `ubuntu-24.04` (x86-64, GCC 14).
- Time: about four and a half hours of processor time in all; `--jobs N` divides it. The quick selection takes about eight minutes on one processor.
- No network access is needed. This is not a locked container.

## Platform differences

A run is accepted by exit status 0 and the last line of the driver. The programs prove one-sided inequalities with outward rounding, and the checker compares the printed values with the bounds that the paper uses. The complete runs on macOS and
Linux gave identical hexadecimal numbers. This is an observation and not a condition for acceptance. Both systems have ARM processors.
