# Paper III · Mixed growth at alpha one

Start with [Paper III v4](Paper-III-v4.pdf) or its [LaTeX source](Paper-III-v4.tex). Section 12 describes the pinned 32-module build with 120 results. This directory includes two further proofs in [V4Check.lean](V4Check.lean), bringing the total to 122 theorems and lemmas across 33 modules. The counterexamples and two-grid theorem remain manuscript proofs.

The [v3 manuscript](Paper-III-v3.pdf), [earlier verification report](Paper-III-Verification.pdf) and [alpha-one supplement](Paper-III-Alpha-One.pdf) remain available for comparison.

## Reproduce

Use Git, Bash, GNU coreutils, Python 3 and elan on Linux. Run these commands from this directory.

```sh
sha256sum -c SHA256SUMS
set -o pipefail
bash check.sh | tee replay.log
python3 audit.py replay.log
```

The script downloads Mathlib v4.19.0 and the needed caches. For an existing checkout set MATHLIB_DIR to its absolute path. Set USE_EXISTING_CACHE=1 when all required Mathlib objects are present. The checked log is build.log. The .olean files are deliberately omitted. The audit checks Lean's transitive axiom output and scans the project sources. It does not implement an independent kernel.

## Theorem map

All names below are in PaperIII.

* V4Check.lean proves Windows.v4Criterion, the three-way confinement criterion in Section 9 at reciprocal weight, and v4Reflection, the critical-line equivalence under reflection symmetry of the support.
* Identity.lean provides Windows.identity, Windows.mixedRateBins, Windows.alphaOne and Windows.linear. The existence theorem constructs a fixed value representative. The rate conclusion holds for each of the three channels and any such representative.
* Reciprocal.lean gives Windows.reciprocalIdentity, the finite cosine identity and Windows.linearIff. The input m is an abstract multiplicity function on complex numbers. UnitCount bounds total multiplicity in each unit bin. The hypotheses include the count budget in Windows separately.
* Endpoint.lean derives square summability of the logarithmic reciprocal majorant. Kernel.lean proves the discrete bilinear bound. Average.lean obtains the continuous estimate from a product of interval integrals.
* Height.lean and LocalField.lean use real height cutoffs with absolute imaginary part at most Y, completeness of L² on each positive interval, and agreement of the limits on overlaps. No global pointwise series convergence is required.
* Moments.lean bounds the intercept, slope and costs on one cell, then sums over disjoint half-open cells. MixedBound.lean and Full.lean combine these with the finite derivative and late-cell lower estimate.
* Canonical.lean states the window hypotheses. Grid.lean, Costs.lean and Confinement.lean specify the three scores. The current theorem uses Grid.observe. The older Grid.read and cutScore have different value inputs.

The zeta application requires arithmetic input. No theorem in this package establishes the zero count for the actual Riemann zeta function, proves an independent linear bound for its score or establishes RH. Neither the derivative of an infinite series nor an H¹ hypothesis enters the mixed result.
