# Paper III v3 — verification project

Start with the [verification supplement](Paper-III-Verification.pdf) for the current scope of the Lean results. It supersedes the earlier build summary in the [v3 manuscript](Paper-III-v3.pdf).

## Reproduction

On Linux with Git, elan, Bash and GNU coreutils installed, run the following commands from this directory

```sh
sha256sum -c SHA256SUMS
bash check.sh | tee replay.log
```

Lean 4.19.0 and Mathlib v4.19.0 are pinned. The script downloads Mathlib and its cache. Alternatively set MATHLIB_DIR to an absolute path to the pinned checkout. If all relevant oleans are present use USE_EXISTING_CACHE=1. The recorded compiler run used an existing pinned Mathlib cache and freshly built local modules. The archive deliberately excludes machine-specific binaries. The build log shows the axiom audit for each of the 71 theorems and lemmas. Three abstract results are axiom-free. The other 68 report only propext, Classical.choice and Quot.sound. This is a compiler check, not a replay with an independent kernel.

## Read the public interface before the proofs

* Main.lean defines positiveEdge by a real supremum, derives local finiteness and proves the confinement and two rate results. Start with PaperIII.Windows.horocycle, mixedRate and truncatedRate.
* Canonical.lean defines the window assumptions and proves that they imply the internal schedule. Counting.lean proves the count-to-loss conversion. Example.lean checks a concrete nonzero instance.
* Grid.lean and Costs.lean specify weighted interval integrals. Channel.valueFirst is the F score, Channel.penalty includes the weight, Channel.joint is the sum of affine infima. Upper bounds use explicit estimates on centered moments, with no assumed orthogonal projection identity.
* Isolation, Energy, Bridge, Rate and Synthesis construct the local shift argument and the abstract limit interface. Construct, Loss and EndToEnd build certificates from supported modes and fixed-target separation. The public rate results do not ask for certificates or an analytic envelope.
* Confinement and Polynomial generalize the lower bounds to arbitrary value observations. For applications use locally square-integrable inputs. Even though Lean defines integrals outside that domain, the lower estimate only needs nonnegativity of the value cost and cancellation of an arbitrary slope.
* Series and Estimate prove continuity and the upper bound for the absolutely summable case. Truncated obtains a different upper bound for bounded coefficients using finite sums. No claim that these two value fields coincide is made.
* Witness, Transfer and Admissibility include the abstract comparison and refinement results. The obstruction examples in the manuscript are still paper proofs.

## Consequence for the intended arithmetic application

Given a shifted mode w = (beta - sigma) + i gamma with nonzero combined coefficient, the conclusion of horocycle gives beta ≤ sigma. Instantiating that statement requires a verified spectral encoding and counting estimate for actual zeta zeros and a proof of the score hypothesis for the chosen application. The score bound is an antecedent, never inferred from the zero distribution in this implication. This archive does not prove RH.

The canonical missing result for the full mixed upper bound is the infinite unit-bin estimate in Section 4, followed by a local L² limit and L² control of the affine fits. The current upper bound uses absolute summability. Other unformalized claims are listed in the supplement.
