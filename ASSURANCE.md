# Assurance

Status: unrefereed research candidate. AI-assisted. Computer-assisted proof. Not peer reviewed. Not formally verified.

## What rests on what

| Step (paper location) | Kind of argument | Programs in `package/` |
|---|---|---|
| Reduction to radial fields and the counting criterion (Sections 2 and 4.1) | written proof | none |
| The slowest orbit (Section 3) | written proof from tests on the profile, (N1), (N6), (N7) | `src/period.cpp`, `wide/gap.cpp` |
| One crossing between 2.03 and 2.07 (Section 4) | written proof from bounds of norms, (N2) to (N4), (N6), (N7) | `src/grouped.cpp`, `scalar.cpp`, `residual.cpp`, `cover.cpp`; `wide/gap.cpp` |
| Three laws of merging (Section 5; Theorem B) | written proof | none |
| No eigenvalue among the orbital frequencies (Section 6) | written proof from (N5) and (N8) | `src/sweep.cpp`, `mid.cpp`; `wide/sweep.cpp`, `mid.cpp` |
| Absolute continuity and the behaviour of all solutions (Section 7) | written proof | none |
| Deeper models (Section 8) | written proof from (N7); the five witnesses of a slower orbit, (N9) | `wide/gap.cpp`; `wide/witness.cpp` |
| Laws close to King's (Section 9; Theorem C) | written proof from (N1) to (N4) | as above |
| The kinetic energy (Section 10; Theorem D) | written proof | none |
| The period increases with the energy (Appendix B) | written proof; not used elsewhere | none |

A run stops with an error when an inequality fails. `checks.py` and `wide.py` compare the printed values with the bounds of the paper as exact rational numbers. No check uses an `assert` statement, so
`python -O` removes nothing. Every run also applies damaged inputs, and each must be rejected. These controls test the programs, not the arguments of the paper.

Not machine-checked: every written argument. The computation trusts the C++ compiler, a processor with IEEE binary64 arithmetic, and Python. The program that checks stored records cannot show that a record was
really produced by these programs. Only a new run establishes the values.

## A second calculation

The producer has recalculated what the proofs take from (N1) to (N8) with separately written programs, with other meshes, polynomials and trial fields. The bounds obtained are different numbers, and each is sufficient for its
use in the proofs. These programs rely on the same analytic reductions and are not in the package. They are a recalculation by the producer, not a reproduction by others. For (N9) there is only a comparison with
ordinary floating-point values.

## Review record

The reviews were AI-assisted and adversarial. They are internal checks, not peer review. No human specialist has read the paper or the programs.

1. **Parts.** Separate checks covered the parts of the argument, and later the extension from depths between 1.5 and 2.5 to the whole range. None found an error that overturns a result. They asked for repairs: a uniformity statement in a supporting estimate was too strong, and the program that checked the records did not enforce all the stated margins.
2. **First draft.** A review of the whole paper found that one comparison of matrices was printed the wrong way round in the text (the programs had it right), that an argument on the overlap of the frequency bands was missing, and that
   the condition on the cutoff allowed a jump. It also asked for changes in the proof on the kinetic energy.
3. **Second and third drafts.** The next review found no counterexample, but five of the sixteen earlier points were only partly repaired and the appendix on the computed tests was insufficient. After further repair
   the third review accepted the parts of the proof that it examined, given the computed inequalities. It found that the checker of stored records accepted several kinds of damaged or inconsistent records; the checker was changed.
4. **Last review.** A reviewer read the whole of the fifth draft, which covers the full range of depths, and reran 11 of the 768 computations. It asked for six small corrections, among them the exact domain of
   Proposition B.1. All were applied by the producer. The text was not read again by a reviewer after these corrections. Version 0.1.1-candidate adds two passages that credit earlier work; they were not reviewed.

## Prior art

Searches on 28 and 29 December 2026 covered arXiv listings, DataCite, OpenAlex, GitHub and the web. They found no earlier proof that an isotropic King model without a central mass has no undamped spherical modes, and
no earlier location of the critical depth by proof. The oscillation, its criterion and the numerical picture of the transition are earlier work, and so are four parts of the argument; Section 1.6 of the paper gives the credit.
Proposition B.1 is not new as a statement: the abstract of Z. He, doi:[10.5281/zenodo.24793364](https://doi.org/10.5281/zenodo.24793364), states it for every depth, and states that at depth 10 a nonradial orbit has a longer period than the radial orbit at the cutoff (compare Remark 8.2). Only the abstract was seen, in the DataCite record; the record is no longer available at Zenodo. Limits: zbMATH
and MathSciNet were not searched; many hits were judged by title or abstract; Kunze's monograph was not read; the volume and pages of Antonov's paper of 1961 were not verified; GitHub code search was unreliable at the time. A search of limited scope is not proof
of absence. `RESEARCH_GATES.json` lists the queries that bear on the claims, with date and service, and says how far the main sources were read. The search record of version 0.1.0-candidate was incorrect; `PROVENANCE.md` says how.

A separate December 2026 deposit (Maeda, [doi:10.5281/zenodo.25568063](https://doi.org/10.5281/zenodo.25568063)) concerns a different question: at which central depth relativistic clusters, King models among them, lose linear stability in the Einstein-Vlasov system. It is not cited in the paper.

## Runs

See `REPLAY_RECEIPT.md`. The research CI makes the quick selection on Linux at every push, and the full run on request.
