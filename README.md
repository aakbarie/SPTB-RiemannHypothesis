# SPTB-RiemannHypothesis

**Akbar Akbari Esfahani**, independent researcher · akbar.esfahani@gmail.com

This repository holds a sequence of research drafts on one question: how much of an exponential sum's spectrum can be recovered from blockwise affine approximation residuals? The motivating case is the field built from the nontrivial zeros of the Riemann zeta function.

Nothing here proves the Riemann Hypothesis. At σ = 1/2 the main results are criteria equivalent to RH under stated hypotheses. They do not supply the independent bound that a proof would need.

## Start here: Paper III (December 2026)

**Spectral rigidity under observational compression: admissibility, obstruction and certified refinement.** Research draft v4, 15 December 2026.

[Manuscript v4 (PDF)](paper_spectral/Paper-III-v4.pdf) · [LaTeX source](paper_spectral/Paper-III-v4.tex) · [α = 1 verification supplement](paper_spectral/Paper-III-Alpha-One.pdf) · [Lean sources and build instructions](paper_spectral/README.md)

> A fixed exponential field and its spectrally truncated derivative determine three affine approximation scores. Each recovers twice the positive spectral edge as its logarithmic growth rate. Two interval averages control the infinite field under a square-summable bin condition. A single late cell isolates each growing mode. This includes reciprocal weights under a logarithmic count hypothesis. Lean verifies the mixed identity, including the case α = 1. Counterexamples and a separate two-grid argument clarify what values alone can reveal.

### Main results

- **Growth identity (Theorem 1).** For rate-admissible observation schedules, each of the three scores grows at exponential rate exactly 2d, where d is the positive spectral edge.
- **Exact cell comparison (Theorem 2).** The fitted score and the optimal score differ by an explicit projection gap, with a sharp comparison factor.
- **Two failures of observation (Section 3).** A field that grows exponentially yet is invisible to value and true-derivative residuals, and a bounded field whose score is inflated exponentially by a badly weighted final cell.
- **Confinement criterion (Section 9).** At reciprocal weight, under the schedule conditions and a bound on multiplicity in each unit bin, three statements are equivalent: every exponent has real part at most σ; a score is O(T); the score is O(T log T log log T). Under reflection symmetry of the support, real part at most 1/2 is equivalent to real part exactly 1/2.

### What Lean checks

122 theorems and lemmas across 33 modules, built with Lean 4.19.0 and Mathlib v4.19.0, with no `sorry`. The axiom reports list only `propext`, `Classical.choice` and `Quot.sound`. The counterexamples and the two-grid theorem are proved in the manuscript, not in Lean.

### What is not proved

- The unit-bin zero count for the actual zeta function is a hypothesis of the Lean development, not a theorem in it.
- No independent linear bound for the zeta score is proved, so the criterion does not establish RH.
- The reviews in this repository were carried out by AI agents. They are not human peer review.

### Reproduce

From `paper_spectral/`, on Linux with Git, Bash, GNU coreutils, Python 3 and elan:

```sh
sha256sum -c SHA256SUMS
set -o pipefail
bash check.sh | tee replay.log
python3 audit.py replay.log
```

## Earlier manuscripts

| Directory | Manuscript | Status |
| --- | --- | --- |
| [`paper_witness/`](paper_witness/README.md) | *Witness Functors: Representational Limits, Approximation, and Certified Refinement* (November 2026) | Revised. Separates observation loss from model error and corrects the earlier identification with SPTB. See the [revision record](paper_witness/REVISION_NOTES.md). |
| [`paper_amplitude/`](paper_amplitude/README.md) | *Complementary-Mesh Reconstruction and an Amplitude Criterion for Zeta-Zero Confinement* (September 2026) | Conditional equivalence for the fixed full field, α ≥ 1, on the exact mesh κ/log T, with finite-field numerics. No independent RH bound. |
| [`docs/research/`](docs/research/README.md) | Proof drafts and AI review record behind the amplitude paper | Development notes. |
| [`paper_clean/`](paper_clean/README.md) | *A Structural Spline-Penalized Tail Bound for L-Functions* (March 2026) | Historical. Superseded in part; see below. |
| [`archive/`](archive/README.md) | October 2025 manuscript and the [original March 2026 README](archive/README-2026-03.md) | Kept for history. Do not cite. |

### Status of the March 2026 claims

- **Detection theorem.** Review found that the lower-bound lemmas behind the March statement are false ([docs/research](docs/research/README.md), step 6), so the March proof does not stand as written. Paper III's growth identity is the corrected statement.
- **Horocycle Conjecture (the converse).** Proved in a narrowed form: fixed full field, α ≥ 1, exact mesh κ/log T ([paper_amplitude](paper_amplitude/README.md)). Paper III, Section 9 gives a reciprocal-weight version checked in Lean. A bound along an arbitrary comparable mesh width is not covered.
- **Convergence at α = 1.** The March claim of absolute convergence was incorrect. A unit-bin L² construction replaces it.
- **Numerics.** The bias-regime runs inject synthetic off-line zeros and recover their growth rate 2η. They test the implementation, not RH. The variance runs use about 80 zero ordinates with γ ≤ 200.
- **Comparison with Connes, Berry-Keating, Balazs-Voros and Li.** Not carried forward.

## Repository layout

```
paper_spectral/       Paper III: manuscript, Lean sources, build and audit scripts
paper_witness/        Witness Functors manuscript and verifier
paper_amplitude/      Amplitude confinement manuscript and numerics
docs/research/        Proof drafts and AI review reports
paper_clean/          March 2026 SPTB manuscript (historical)
numerical_analysis/   R code and outputs for the March 2026 manuscript
data/                 Odlyzko zero ordinates
archive/              October 2025 manuscript and the March 2026 README
```

## Data

`data/zeros_1.txt` holds the first 100,000 zero ordinates from A. M. Odlyzko's [tables of zeros of the Riemann zeta function](https://www-odlyzko.dtc.umn.edu/zeta_tables/).

## Citation

```bibtex
@misc{akbariesfahani2026spectral,
  title  = {Spectral Rigidity under Observational Compression: Admissibility, Obstruction and Certified Refinement},
  author = {Akbari Esfahani, Akbar},
  year   = {2026},
  note   = {Research draft v4, 15 December 2026. \url{https://github.com/aakbarie/SPTB-RiemannHypothesis}}
}
```

## License

Code: MIT ([LICENSE](LICENSE)). Papers and data: CC-BY-SA 4.0.
