# Verification ledger

Historical evidence (not evidence for a later revision):
- Head: 14b7e9d9fa2ccf0446299d6c2017e50357b2c0cd
- Base: 14ba2b963ad4e2a81cdf8288507aae9da08e1f98
- Tested merge: 2f8d6cc96a74f3a3b2dae37c3cbd23b0065497be
- [CI job, 2026-11-21](https://github.com/aakbarie/SPTB-RiemannHypothesis/actions/runs/44919058105/job/136890870115)
- Lean 4.33.1; Mathlib 0df444a360eaa60ab8c11dca51a86af692955474
- 20/20 theorem declarations compiled and printed only propext, Classical.choice, Quot.sound.
- Two Lean lint warnings (unnecessary sequence focus and threshold hypothesis naming).

## New verification controls

Pending actual CI execution: fail-closed report validation, inventory coverage
under the restricted declaration convention, negative report fixtures and
real Lean negative fixtures, and archived evidence. No success is asserted
until the final revision's CI logs are inspected.

## Before merge

- Review the final head/base and actual CI evidence.
- Obtain independent mathematical approval of theorem statements and scope.
- Verify branch protection and dependency reproducibility; preserve the resolved manifest.
- No RH proof or construction of an arithmetic invariant metric is claimed.
- The broader analytic research notes are not covered by this verification.
