# Verification programs for "When a star cluster stops ringing: a sharp transition in King's models"

The programs prove the nine groups of inequalities, (N1) to (N9), that the paper takes from computation. Everything else in the paper is proved by hand. Appendix A of the paper states what each test in the source has to prove, function by function.

| Statement | Program in `src/` | Least favourable value | Bound tested |
|---|---|---|---|
| (N1) curvature tests, depths 1.5 to 2.5 | `period.cpp` | margins 0.0200002 and 0.0381288 | at least 0.02 and 0.038 |
| (N2) norm of M at depth 1.5 | `grouped.cpp` | 1.0393985 | above 1.039 |
| (N2) squared Hilbert-Schmidt norm of M_2 at 1.5 | `grouped.cpp` | 1.6156244 | below 1.62 |
| (N3) norm of M at 2.03 | `scalar.cpp` | 1.0017352 | above 1.00173 |
| (N3) norm of M at 2.07, from three numbers | `scalar.cpp`, `grouped.cpp`, `residual.cpp` | 0.9954180 to 0.9978992; 1.3062721; 0.0003731 | 0.99541 to 0.99790; 1.30628; 0.0003733 |
| (N4) norm of M + 2 dM/dk, slabs 0-50, 51-89, 90-127 | `cover.cpp` | 0.9939016, 0.9654549, 0.9742203 | below 0.994, 0.966, 0.975 |
| (N5) 1 <= x <= 6 | `sweep.cpp` | 0.9621561 | at most 0.962157 |
| (N5) 6 <= x <= X | `mid.cpp` | 0.9700599 | at most 0.970060 |
| (N5) x >= X | `mid.cpp` | 0.8274575 | at most 0.827458 |
| (N5) depths 2.0234375 to 2.0703125, all x | `sweep.cpp`, `mid.cpp` | 0.9207132 | at most 0.920714 |
| (N6) norm of M, depths 0 to 1.5 | `wide/gap.cpp` | 1.0045371 | above 1.0045 |
| (N6) squared Hilbert-Schmidt norm minus squared norm of M, depths 0 to 1.5 | `wide/gap.cpp` | 0.9522063 | below 0.9523 |
| (N7) norm of M, depths 2.5 to 3 | `wide/gap.cpp` | 0.9944279 | below 0.99443 |
| (N7) norm of M, depths 3 to 4 | `wide/gap.cpp` | 0.9697024 | below 0.96971 |
| (N7) norm of M, depths 4 to 5 | `wide/gap.cpp` | 0.8566036 | below 0.85661 |
| (N7) norm of M, depths 5 to 6 | `wide/gap.cpp` | 0.9850412 | below 0.98505 |
| (N8) 1 <= x <= 6, depths 0 to 1.5 | `wide/sweep.cpp` | 0.9751524 | at most 0.9752 |
| (N8) 6 <= x <= X, depths 0 to 1.5 | `wide/mid.cpp` | 0.8985010 | at most 0.8986 |
| (N8) x >= X, depths 0 to 1.5 | `wide/mid.cpp` | 0.7273912 | at most 0.7274 |
| (N8) 1 <= x <= 6, depths 2.5 to 2.75 | `wide/sweep.cpp` | 0.8589614 | at most 0.8590 |
| (N8) 6 <= x <= X, depths 2.5 to 2.75 | `wide/mid.cpp` | 0.9590175 | at most 0.9591 |
| (N8) x >= X, depths 2.5 to 2.75 | `wide/mid.cpp` | 0.7871555 | at most 0.7872 |
| (N9) excess of the period at depths 7.25, 7.3125, 7.5, 8, 9 | `wide/witness.cpp` | 7.3035e-7, 8.3685e-6, 8.1305e-5, 3.6196e-4, 1.0366e-3 | above 7.3e-7, 8.3e-6, 8.1e-5, 3.6e-4, 1.0e-3 |

The programs test the last column. The third column comes from one complete computation, is rounded to the last decimal shown, is given for orientation, and is not tested.

In (N1) to (N5) slab `i` is the interval of depths from 1.5 + i/128 to 1.5 + (i+1)/128. (N6) to (N9) concern the other depths. Their programs are in `wide/`, and the ranges, slabs, groups and bounds are at the top of `wide.py`. In every run for (N6) and (N7) the program also requires a positive lower bound of (1 - Q)/(1 - b + a) on every cell, which shows that the radial orbit at the cutoff is the slowest.

Two first choices of groups were not sufficient in trial runs and were divided. The group of depths 2.703125 to 2.75 (slabs 26 to 31 of the range 2.5 to 3) gave the bound 1.152 for 6 <= x <= X, which proves nothing; it now runs as slabs 26 to 28 and 29 to 31. The group 1.421875 to 1.5 (slabs 91 to 95 of the range 0 to 1.5) gave only a norm above 0.9915; it now runs as slabs 91 to 93 and 94 to 95. Only the groups listed in `wide.py` belong to the proof.

## Run

Python 3.9 or later without further packages, and a C++17 compiler (GCC or Clang).

    python3 run_all.py --jobs 4

This takes about four and a half hours of processor time. `--part narrow` runs only (N1) to (N5) and `--part wide` only (N6) to (N9); the two together are the whole computation. `--cxx` selects the compiler. `python3 run_all.py --quick` runs a small part, with all controls, in about eight minutes on one processor, for continuous integration; it proves nothing.

A run with exit status 0 and the last line `ALL 768 COMPUTATIONS AND ALL CHECKS SUCCEEDED (fresh run).` has established the following.

- Every file named in `SHA256SUMS` agrees with its digest, and no other file is present. The list does not cover itself. Also left out of the search for unlisted files is every path, relative to this folder, that begins with `work/` or `.git` or contains `__pycache__`.
- Every program was compiled and every computation was run now. The digest of each executable is taken when it is built and stored with its results. It is not taken again after the runs.
- Every bound in the last column holds. The values are printed in hexadecimal and compared as exact rational numbers, so rounding of printed decimals does not enter. A bound weaker than the paper states is a failure.
- Nothing is missing. Each of the 128 slabs occurs once in each family of runs. In (N4) the 32 pieces of a slab cover it in order. Below x = 6 there are 11,530 parameter cells, counted over all groups of depths: cells in y = n/x, or in the parameter s0 of an orbit at the energy cutoff. Their end points are read back. Each cell begins exactly where the last one ended, and both ends of the range are reached. The intervals of x that belong to neighbouring cells may overlap. Above x = 6 there is one line for each of the 78,848 intervals of width 1/128.
- The same holds for the other depths: the ranges 0 to 1.5, 1.5 to 2.5, 2.5 to 3, 3 to 4, 4 to 5 and 5 to 6 join without a hole, each of their 480 new slabs occurs once in every family of runs it needs, and (N8) has 16,490 parameter cells and 107,776 intervals.

The records of a run are kept in `work/run-.../records`, one file for each computation. A second command tests stored records:

    python3 check_records.py work/run-.../records

A second argument `narrow` or `wide` restricts it to one part.

It applies the same bounds and the same tests of coverage, and it requires that the records name the present source files. It computes nothing and says so. It tests that no record is missing; that headers and digests agree with one another and with the source files; that every line has the form its program prints, in the right number and order; that every hexadecimal number is exactly a binary number, in any valid spelling; that for (N1) to (N8) depths, grids, labels and counts agree with the parameters of the run; and that coverage and the stated bounds hold. For (N9) it verifies that the reported interval of depths strictly contains the requested depth, it checks the turning parameter and the ratio of the periods, and it checks only the form of the line on the nodes. The digest of the output is taken over the stored bytes. It cannot show that a record was really produced by these programs. For a cell in s0 it reads the stored interval of x, and it reads the stored frequency of the circular cutoff orbit (s0 = 1); it does not derive them again. It tests only what must follow: x = j at s0 = 0, intervals of neighbouring cells that meet, a last interval that meets the circular orbit, and intervals that together cover the whole band. Decimals that repeat a bound are compared with it. Most other diagnostic output is tested for its form only. Only a fresh run establishes the values.

Digests detect accidental changes. They do not protect against someone who changes the files and the list together.

## Controls

Each run also applies damaged inputs that must be rejected, each for the reason named in `controls.py`. They are examples of errors that are caught, not a proof that every error would be:

- a stated bound slightly below the computed value, and a computed value slightly above the stated bound, for each line of (N4) to (N9) that occurs in the sample; for (N6) and (N7) also a lower bound of the period loss that is zero or negative;
- a missing, repeated or exchanged interval, also when the number of intervals stays right; end points not reached; a missing group of depths;
- a cell of parameters with a negative or zero left end, or whose interval of x is too short; end points of the grids that disagree with each other or leave their range;
- a wrong depth, grid, label, order of lines or number of cells;
- a malformed or altered digest of the sources, the executable or the output; an altered output, also by a change of line ends; a wrong exit status or command;
- a line that no program prints: extra text after a number, a wrong label, a number that is not an exact binary number, a blank, doubled or additional line;
- a mesh that is too coarse, which the programs for (N1), (N7) and (N9) must refuse.

## Arithmetic

Most quantities are computed in interval arithmetic: the result of each basic operation is enclosed by moving the computed end points outwards by one representable number. The other steps are listed in Appendix A.7 of the paper with their error budget:

- choices, such as test vectors and scale factors, which need no accuracy;
- table look-ups, widened by a fixed amount and by moving the index outwards;
- storage in single precision, moved by one unit in the safe direction;
- sums of nonnegative terms, with a relative allowance, and signed sums, with an absolute one, both larger than the accumulated error;
- underflow in these sums, covered by an absolute allowance.

This needs IEEE double precision with gradual underflow, rounding to nearest and no reordering of operations. The flags in `run_all.py` ask for this, and each program tests the rounding mode. No test in Python or C++ uses `assert`.

`polynomials.h`, `trialfield.h`, `wide/fits0.h` to `wide/fits4.h` and the coefficients in `src/profile.h` are fits from ordinary numerical work. Nothing is assumed about them. `profiles.h` holds bounds that `sweep` and `mid` use as input; `cover.cpp` proves each of them, and `checks.py` tests them again from the records. The files `wide/profiles0.h` to `wide/profiles4.h` have the same role for the other depths.

Used so far on macOS (Apple silicon) with GCC 16.1 and Apple Clang 21. On the runs compared, the two compilers gave identical values in every digit. Every computation has been run in full on macOS (Apple silicon) with GCC and on Linux (aarch64, Debian, GCC 14.2.0, Python 3.14.11), in two parts, never all 768 in one run. On macOS: (N1) to (N5) in 50 minutes, and (N6) to (N9) in about an hour on two processors. On Linux, with one job: (N1) to (N5) in about three hours, and (N6) to (N9) in about 1.5 hours. All 225,072 numbers printed in hexadecimal in the first part, and all 315,574 in the second, agree with those of the runs on macOS.

## Files

- `run_all.py`: the whole computation. `check_records.py`: stored records only.
- `checks.py`: the list of computations, the bounds, and the tests of every record. `controls.py`: the damaged inputs.
- `src/interval.h`, `profile.h`, `orbits.h`: interval arithmetic and King's density; a profile at one depth; orbits and the kernel of M.
- `src/grouped.h`, `residual.h`, `slope.h`, `trialfield.h`: norms by blocks; residuals; the derivative in depth; trial fields.
- `src/geometry.h`, `radial.h`, `finite.h`: groups of depths; phases and radial blocks; one harmonic on all orbits, for (N5).
- `src/theta.py`, `constants.py`: the sine estimate with the constant 1.46, and the numbers stored in binary, in exact arithmetic.

- `wide.py`: the list, bounds and tests of the computations for the other depths. `wide/`: their programs, compiled once for each range of depth; `cover.cpp` for the profiles, `gap.cpp` for (N6) and (N7), `sweep.cpp` and `mid.cpp` for (N8), `witness.cpp` for (N9). Headers with the names used in `src/` have the same role there.

The files are released under CC0 1.0.
