# Guide to the package

This package contains the paper *When a star cluster stops ringing: a sharp transition in King's models* ([`paper/paper.pdf`](paper/paper.pdf), 52 pages; source [`paper/paper.tex`](paper/paper.tex))
and the programs of its computer-assisted steps ([`package/`](package/README.md)).

Subject: the linearised Vlasov-Poisson equation at King's equilibria `f0 = (exp(E0-E)-1)_+` of central depth `k = E0-Phi(0)` (`W0`), for spherical perturbations supported on the occupied phase space with finite norm. `A` is the
Antonov operator on odd functions, `T0` the largest radial period, `Sigma = (2 pi/T0)^2`.

- Theorem A: for `0 < k <= 2.75` there is exactly one `k*`, and `2.03 < k* < 2.07`. For `k < k*`, `A` has exactly one eigenvalue, simple, in `(0, Sigma)`; for `k* <= k <= 2.75` none. The spectrum on `[Sigma, infinity)` is purely absolutely continuous. A solution is a stationary part, the oscillation if `k < k*`, and a remainder whose force tends to 0 strongly in `L^2(R^3)` and whose density tends to 0 weakly. With eigenvalue `(1-delta) Sigma`: `delta log(1/delta) ~ C0 (k*-k)`; no eigenfunction at the edge at `k*`.
- Theorem B: for laws with `F'(u) = u^(p-1) phi(u)`, `p > 1/2`, under Conditions (R) and a simple downward crossing: `k*-k` is asymptotically proportional to `delta^p` (`p < 1`), `delta log(1/delta)` (`p = 1`), `delta` (`p > 1`).
- Theorem C: for `(p, phi)` near `(1, exp)` and `1.5 <= k <= 2.5`: exactly one critical depth in `(2.03, 2.07)` for the mode in the gap. No size of the neighbourhood.
- Theorem D: for `p = 1`, a windowed sine coefficient of the kinetic energy after a uniform inward kick, times a logarithm, tends to `A*` from below and `A* exp(-tau)` from above; a joint limit in depth and time.
- Proposition 8.1: for `2.5 <= k <= 6` no eigenvalue in `(0, Sigma]`. For `k > 2.75` eigenvalues above `Sigma` are not excluded. At `k = 7.25, 7.3125, 7.5, 8, 9` the radial orbit at the cutoff is not the slowest orbit.
- Proposition B.1: at fixed angular momentum the radial period increases with the energy, at every depth. Earlier statement: abstract of Z. He, doi:10.5281/zenodo.24793364, which also states that at depth 10 a nonradial orbit has a longer period than the radial orbit at the cutoff.

Not claimed: any statement about real clusters; nonlinear stability; perturbations that are not spherical; a rate of decay at a fixed depth; complete results above depth 2.75; discovery of the oscillation or of the criterion.

Assurance: AI-assisted; computer-assisted proof; AI-assisted adversarial review; no human specialist. Not peer reviewed; not formally verified. Details:
[ASSURANCE.md](ASSURANCE.md).

Version 0.1.1-candidate (adds an omitted reference and corrects the search record of 0.1.0-candidate; theorems, proofs and programs unchanged), doi:[10.5281/zenodo.25756859](https://doi.org/10.5281/zenodo.25756859) (all versions: doi:[10.5281/zenodo.25741037](https://doi.org/10.5281/zenodo.25741037)); repository
https://github.com/ipitchford/king-cluster-oscillation-threshold; author: Anonymous (Evidence Press).

Start with [README.md](README.md), then [ASSURANCE.md](ASSURANCE.md) and [CLAIMS.json](CLAIMS.json). Appendix A of the paper says, function by function, what each computed test has to prove.

## Where each step is checked

| Paper | Content | Programs |
|---|---|---|
| (N1), Section 11.1 | curvature tests, depths 1.5 to 2.5 | [`src/period.cpp`](package/src/period.cpp) |
| (N2), (N3), Section 11.2 | norm of `M` at depths 1.5, 2.03, 2.07 | [`src/grouped.cpp`](package/src/grouped.cpp), [`src/scalar.cpp`](package/src/scalar.cpp), [`src/residual.cpp`](package/src/residual.cpp) |
| (N4), Section 11.3 | norm of `M + 2 dM/dk` | [`src/cover.cpp`](package/src/cover.cpp) |
| (N5), Section 11.4 | exclusion above the edge, depths 1.5 to 2.5 | [`src/sweep.cpp`](package/src/sweep.cpp), [`src/mid.cpp`](package/src/mid.cpp) |
| (N6), (N7), Section 11.5 | norm of `M` at the other depths up to 6 | [`wide/gap.cpp`](package/wide/gap.cpp), [`wide/cover.cpp`](package/wide/cover.cpp) |
| (N8), Section 11.5 | exclusion above the edge, depths 0 to 1.5 and 2.5 to 2.75 | [`wide/sweep.cpp`](package/wide/sweep.cpp), [`wide/mid.cpp`](package/wide/mid.cpp) |
| (N9), Section 11.5 | slower orbits at five larger depths | [`wide/witness.cpp`](package/wide/witness.cpp) |
| Sections 2, 5, 7, 9, 10, Appendix B | reduction, merging laws, absolute continuity, persistence, kinetic energy, period and energy | written proofs; no program checks them |

## Files

| File | Role |
|---|---|
| [`package/run_all.py`](package/run_all.py), [`package/check_records.py`](package/check_records.py) | compile, run and check everything; check the records of an earlier run only |
| [`package/checks.py`](package/checks.py), [`package/wide.py`](package/wide.py), [`package/controls.py`](package/controls.py) | list of computations, bounds and coverage; damaged inputs |
| [`paper/refs.bib`](paper/refs.bib) | bibliography |
| [`PROVENANCE.md`](PROVENANCE.md), [`RESEARCH_GATES.json`](RESEARCH_GATES.json) | provenance; comparison with earlier work |
| [`ENVIRONMENT.md`](ENVIRONMENT.md), [`REPLAY_RECEIPT.md`](REPLAY_RECEIPT.md) | environment and runs |
| [`LICENSE`](LICENSE), [`licences/FONTS.txt`](licences/FONTS.txt) | CC0-1.0 for everything; font licences |
| [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) | citation and archive metadata |
| [`.github/workflows/verify.yml`](.github/workflows/verify.yml) | research CI on Linux |
| [`SHA256SUMS`](SHA256SUMS) | checksums |

## Run

In `package/`: `python3 run_all.py --jobs 4` ends with `ALL 768 COMPUTATIONS AND ALL CHECKS SUCCEEDED (fresh run).` (about four and a half hours of processor time; `--part narrow` and `--part wide` run its two parts).
`python3 run_all.py --quick` ends with `QUICK RUN SUCCEEDED. It does not prove the inequalities of the paper.`
