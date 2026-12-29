# When a star cluster stops ringing: a sharp transition in King's models

Release name: `king-cluster-oscillation-threshold` · version 0.1.1-candidate · author: Anonymous (Evidence Press) ·
doi:[10.5281/zenodo.25756859](https://doi.org/10.5281/zenodo.25756859) (all versions: doi:[10.5281/zenodo.25741037](https://doi.org/10.5281/zenodo.25741037)) · unrefereed: **not peer reviewed**.

A cluster of stars in equilibrium is slightly disturbed. Does it pulsate for ever, or does it settle down? In the idealised equations nothing is dissipated. The pull of a disturbance can still fade, because the
stars swing in and out at different rates and drift out of step. For King's models, the standard truncated models of star clusters, the paper proves where one behaviour gives way to the other.

The models depend, up to units, on one number: the depth k of the gravity well at the centre below the energy cutoff, in units of the squared velocity scale. Astronomers usually call it W₀.

## What this release proves

All statements are for the linearised collisionless (Vlasov-Poisson) equations, for spherical perturbations of an isolated cluster that are supported on the occupied phase space and have finite weighted norm.

- **Theorem A (King's models, 0 < k ≤ 2.75).** There is exactly one critical depth k\*, and 2.03 < k\* < 2.07. For k < k\* exactly one undamped oscillation is possible, with a single frequency below all radial
  orbital frequencies. Whether it is excited depends on the disturbance. For k\* ≤ k ≤ 2.75 there is none. Every solution is a stationary part, plus the oscillation if there is one, plus a remainder whose force tends
  to zero strongly in L²(R³) and whose density tends to zero weakly in L²(R³) as |t| → ∞. If (1 − δ)Σ is the squared frequency of the oscillation and Σ the lower edge of the squared orbital frequencies, then
  δ log(1/δ) is asymptotically proportional to k\* − k.
- **Theorem B (three laws of merging).** For general isotropic models whose phase-space density vanishes at the cutoff with exponent p > 1/2, under stated conditions, k\* − k is asymptotically proportional to
  δ^p for p < 1, to δ log(1/δ) for p = 1, and to δ for p > 1. King's law is the case p = 1.
- **Theorem C (laws close to King's).** For all laws in some neighbourhood of King's and 1.5 ≤ k ≤ 2.5 there is again exactly one critical depth in (2.03, 2.07) for the mode below the orbital frequencies.
  No size is given for the neighbourhood.
- **Theorem D (the kinetic energy).** For p = 1, after a uniform inward velocity kick, one coefficient of the first variation of the kinetic energy, at a frequency tuned to the model and times a
  logarithmic factor, tends to a constant A\* > 0 from below the critical depth and to A\* e^(−τ) from above. This is a joint limit in depth and time.
- **Deeper models.** For 2.5 ≤ k ≤ 6 no undamped oscillation has a frequency at or below the lowest radial orbital frequency. For k > 2.75 oscillations with higher frequencies are not excluded.

The proof combines written analysis with interval arithmetic.

## What it does not claim

- Anything about the behaviour of real clusters. Observed clusters are often fitted with larger depths.
- Anything about the nonlinear equations, about disturbances that are not spherical, or about collisions between stars.
- A rate of decay at a fixed depth. The decay is that of the force and the density, not of the distribution in phase space.
- Anything for depths above 2.75 beyond the partial statement above.
- Priority for Proposition B.1, that the radial period increases with the energy at fixed angular momentum. The abstract of Z. He (doi:[10.5281/zenodo.24793364](https://doi.org/10.5281/zenodo.24793364), 3 December 2026) states it for every depth, and also that at depth 10
  a nonradial orbit has a longer period than the radial orbit at the cutoff.
- Discovery of the oscillation, of the criterion that decides it, or of threshold laws of this kind. The simulations of Straub (2024) showed the transition. Section 1.6 of the paper gives the full account of earlier
  work and lists the four parts of the argument that follow unrefereed drafts of Flanagan.

## Assurance

The work is AI-assisted: the proof, the paper and the programs were developed with AI systems. It was checked by AI-assisted adversarial review. No
human specialist has checked it. **Not peer reviewed; not formally verified.** Details: [ASSURANCE.md](ASSURANCE.md).

## Checking the computation

The programs need a C++17 compiler (GCC or Clang) and Python 3.9 or later without further packages.

```
cd package
python3 run_all.py --quick
python3 run_all.py --jobs 4
```

The first command makes a small selection with all controls, takes about eight minutes on one processor, and proves nothing. The second runs all 768 computations, takes about four and a half hours of processor
time, and must end with `ALL 768 COMPUTATIONS AND ALL CHECKS SUCCEEDED (fresh run).` and exit status 0. `--part narrow` and `--part wide` run its two parts. The [README of the package](package/README.md) says which
program proves which statement. The records of the producer's runs are not included: only a new run establishes the values.

To check the files, run `shasum -a 256 -c SHA256SUMS` in the top folder.

## Change since version 0.1.0-candidate

Version 0.1.0-candidate (doi:10.5281/zenodo.25741038) omitted earlier work that the searches had found. On 28 December 2026 DataCite returned the abstract of Z. He, doi:10.5281/zenodo.24793364, dated 3 December 2026. It states the monotonicity of Proposition B.1 for every depth, and that at depth 10 a nonradial orbit has a longer period than the radial orbit at the cutoff, which bears on Remark 8.2. The paper now cites it in both places. Only the abstract was seen; the record is no longer available at Zenodo. The abstract says nothing about the subjects of Theorems A to D.

Version 0.1.0-candidate also contains an incorrect search record. Its file RESEARCH_GATES.json lists ten phrases as search queries and names every service against each of them. Eight of them were not sent to any service; they describe topics. The other two were sent to one or two services, not to all. In this version the file lists as queries only strings that were matched with a logged call that ran them, each with its date, its time and the one service it was sent to. Other searches are described by topic and service, without wording. The result stated beside each search was compared with the logged output. The list named sourcesReadInFull also contains sources read only in part, and the file now says so. Two sentences on the reviews in ASSURANCE.md said less than the reports, and were corrected; the file now also says that no reviewer read the text again after the last six corrections.

No theorem, proof or program is changed. Every file in package/ is identical to version 0.1.0-candidate. The text of the paper differs in the version, the DOI, two added passages on the abstract of Z. He and one added reference; later references have new numbers.

## Contents

| Path | What it is |
|---|---|
| `paper/paper.pdf` | The paper (52 pages) |
| `paper/paper.tex`, `paper/refs.bib`, `paper/paper.bbl` | LaTeX source and bibliography |
| `package/` | The programs, the bounds they must meet, the checker and the damaged inputs |
| `ASSURANCE.md` | What rests on what, the review record, and what is not checked |
| `CLAIMS.json` | The claims, their scope and what is not claimed, in machine-readable form |
| `PROVENANCE.md` | How the files were made, and the changes at publication |
| `RESEARCH_GATES.json` | Comparison with earlier work, sources read, and limitations (machine-readable) |
| `ENVIRONMENT.md`, `REPLAY_RECEIPT.md` | Environment, and runs before release |
| `AI_INDEX.md` | Guide for machine readers |
| `LICENSE`, `licences/FONTS.txt` | Licences |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |
| `.github/workflows/verify.yml` | Research CI: checksums and the quick selection on Linux (the full run on request) |
| `SHA256SUMS`, `package/SHA256SUMS` | SHA-256 checksums of every other file; the list that the programs check |

## Licence

Everything here, the programs included, is dedicated to the public domain under CC0-1.0 (`LICENSE`). The fonts embedded in the PDF keep their own
licences (`licences/FONTS.txt`). Cited works keep their own rights.

## Citation

Anonymous (2026). *When a star cluster stops ringing: a sharp transition in King's models.* Evidence Press, version
0.1.1-candidate (unrefereed). Zenodo. doi:[10.5281/zenodo.25756859](https://doi.org/10.5281/zenodo.25756859).
Repository: https://github.com/ipitchford/king-cluster-oscillation-threshold. Page: https://evidencepress.org/releases/king-cluster-oscillation-threshold/.
