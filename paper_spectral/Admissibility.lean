import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PaperIII
open Filter Topology
noncomputable section

/- A,B are the cell costs, U the common error, q the squared slope mismatch.
   This checks the reduced scalar optimization, not its L² derivation. -/
def witness (A B U q : ℝ) := U + A*B/(A+B)*q
def score (B U q : ℝ) := U + B*q

theorem completeSquare (A B x b g : ℝ) (ha : 0 < A) (hb : 0 < B) :
    A*(x-b)^2+B*(x-g)^2 =
    A*B/(A+B)*(b-g)^2+(A+B)*(x-(A*b+B*g)/(A+B))^2 := by
  have hs : 0 < A+B := add_pos ha hb
  field_simp
  ring

theorem gap (A B U q : ℝ) (ha : 0 < A) (hb : 0 < B) :
    score B U q - witness A B U q = B^2/(A+B)*q := by
  have hs : 0 < A+B := add_pos ha hb
  unfold score witness
  field_simp
  ring

theorem cell (A B U q : ℝ) (ha : 0 < A) (hb : 0 < B)
    (hu : 0 ≤ U) (hq : 0 ≤ q) :
    witness A B U q ≤ score B U q ∧
    score B U q ≤ (1+B/A)*witness A B U q := by
  have hs : 0 < A+B := add_pos ha hb
  constructor
  · apply sub_nonneg.mp
    rw [gap A B U q ha hb]
    positivity
  · have h : (1+B/A)*witness A B U q - score B U q = B/A*U := by
      unfold witness score
      field_simp
      ring
    apply sub_nonneg.mp
    rw [h]
    positivity

theorem localScale (l p C : ℝ) (hl : 0 < l) (hp : p ≤ C*l^2) :
    (p*l)/(l^3/12) ≤ 12*C := by
  apply (div_le_iff₀ (by positivity : 0 < l^3/12)).mpr
  nlinarith [mul_le_mul_of_nonneg_right hp hl.le]

/- A3 supplies one lower certificate. The rate bounds are inputs here.
   u ranges over fixed nonnegative growth rates (include zero). -/
theorem rateSqueeze (S : ℝ → ℝ) (d : ℝ) (targets : Set ℝ)
    (approx : ∀ ε : ℝ, 0 < ε → ∃ u ∈ targets, d-ε < u)
    (upper : ∀ ε : ℝ, 0 < ε → ∀ᶠ t in atTop, S t ≤ 2*d + ε)
    (lower : ∀ u ∈ targets, ∀ ε : ℝ, 0 < ε → ∀ᶠ t in atTop, 2*u - ε ≤ S t) :
    Tendsto S atTop (𝓝 (2*d)) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  obtain ⟨u,hu,hd⟩ := approx (ε/4) (by linarith)
  filter_upwards [upper (ε/2) (by linarith), lower u hu (ε/4) (by linarith)] with t ht hb
  rw [Real.dist_eq, abs_lt]
  constructor <;> linarith

#print axioms completeSquare
#print axioms gap
#print axioms cell
#print axioms localScale
#print axioms rateSqueeze
end
end PaperIII

namespace PaperIII
noncomputable section
/- Finite disjoint-cell costs after reduction to scalars. -/
theorem total {ι : Type} (s : Finset ι) (l p U q : ι → ℝ) (C : ℝ)
    (hl : ∀ i ∈ s, 0 < l i) (hp : ∀ i ∈ s, 0 < p i)
    (hu : ∀ i ∈ s, 0 ≤ U i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hc : ∀ i ∈ s, p i ≤ C*(l i)^2) :
    (∑ i ∈ s, score (p i*l i) (U i) (q i)) ≤
    (1+12*C)*(∑ i ∈ s, witness ((l i)^3/12) (p i*l i) (U i) (q i)) := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  have hl' := hl i hi
  have hp' := hp i hi
  have hu' := hu i hi
  have hq' := hq i hi
  have ha : 0 < l i ^ 3 / 12 := by positivity
  have hb : 0 < p i*l i := by positivity
  refine (cell _ _ _ _ ha hb hu' hq').2.trans ?_
  apply mul_le_mul_of_nonneg_right (add_le_add_left (localScale _ _ C hl' (hc i hi)) 1)
  unfold witness
  positivity

#print axioms total
end
end PaperIII
