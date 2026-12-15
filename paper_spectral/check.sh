#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
root="$PWD"
lib="${MATHLIB_DIR:-$root/mathlib}"
if [ ! -d "$lib" ]; then
  git clone --depth 1 --branch v4.19.0 https://github.com/leanprover-community/mathlib4.git "$lib"
fi
cd "$lib"
test "$(git rev-parse HEAD)" = c44e0c8ee63ca166450922a373c7409c5d26b00b
if [ "${USE_EXISTING_CACHE:-0}" != 1 ]; then
  lake exe cache get Mathlib/MeasureTheory/Integral/IntervalIntegral/Basic.lean Mathlib/Analysis/SpecialFunctions/Log/Basic.lean Mathlib/Tactic/FieldSimp.lean Mathlib/Tactic/Linarith.lean Mathlib/Tactic/Ring.lean Mathlib/Analysis/NormedSpace/FunctionSeries.lean Mathlib/Analysis/SpecialFunctions/Pow/Asymptotics.lean Mathlib/Analysis/SpecialFunctions/ExpDeriv.lean Mathlib/Analysis/PSeries.lean Mathlib/MeasureTheory/Integral/IntervalIntegral/FundThmCalculus.lean Mathlib/MeasureTheory/Function/L2Space.lean
fi
export LEAN_PATH="$root:$(lake env printenv LEAN_PATH | tr ':' '\n' | while read -r path; do realpath -m "$path"; done | paste -sd ':')"
cd "$root"
lean --version
for unit in Witness Admissibility Isolation Energy Transfer Bridge Rate Synthesis Construct Loss Costs Estimate Series Grid EndToEnd Confinement Polynomial Truncated Counting Canonical Main Example Kernel Average Height LocalField Moments MixedBound Full Endpoint Identity Reciprocal V4Check; do
  echo "Checking $unit"
  lean -o "$unit.olean" "$unit.lean"
done
