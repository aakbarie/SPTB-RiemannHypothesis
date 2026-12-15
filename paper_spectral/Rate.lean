import Bridge
open Filter Topology
namespace PaperIII
noncomputable section
/- An arbitrary loss factor P, including both the cost of annihilation
   and the length/weight factors. The location may depend on the target. -/
theorem growthFromCells (S : ℝ → ℝ) (d : ℝ) (targets : Set ℝ)
    (approx : ∀ ε : ℝ, 0 < ε → ∃ u ∈ targets, d-ε < u)
    (hi : ∃ B : ℝ → ℝ, Tendsto (fun t => B t/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, 1+S t ≤ Real.exp (2*d*t+B t))
    (lo : ∀ u ∈ targets, ∃ P s : ℝ → ℝ,
      Tendsto (fun t => s t/t) atTop (𝓝 1) ∧
      Tendsto (fun t => Real.log (P t)/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, 0 < P t ∧ P t * Real.exp (2*u*s t) ≤ 1+S t)
    (nn : ∀ᶠ t in atTop, 0 ≤ S t) :
    Tendsto (rate S) atTop (𝓝 (2*d)) := by
  apply envelope S d targets approx hi _ nn
  intro u hu
  obtain ⟨P,s,hs,hP,h⟩ := lo u hu
  refine ⟨fun t => 2*u*t - 2*u*s t - Real.log (P t), ?_, ?_⟩
  · have ht := ((tendsto_const_nhds (x := 2*u)).sub
      ((tendsto_const_nhds (x := 2*u)).mul hs)).sub hP
    rw [mul_one, sub_self, sub_zero] at ht
    refine ht.congr' ?_
    filter_upwards [eventually_gt_atTop (0:ℝ)] with t hpos
    field_simp
  · filter_upwards [h] with t hh
    rw [show 2*u*t - (2*u*t - 2*u*s t - Real.log (P t)) =
      Real.log (P t) + 2*u*s t by ring, Real.exp_add, Real.exp_log hh.1]
    exact hh.2

/- Convert the squared lower bound on a cell into an envelope with
   the explicit prefactor. The input is the conclusion of oneCell
   written with r = norm of the surviving coefficient and g = gain base. -/
theorem prefactor (a b r g u L S E : ℝ) (m : ℕ) (hl : 0 ≤ L)
    (he : (b-a)*(r*g^m*Real.exp (u*a))^2 ≤ 9^m * E)
    (hs : L*E ≤ S) :
    (L*(b-a)*(r*g^m)^2/9^m)*Real.exp (2*u*a) ≤ 1+S := by
  rw [show 2*u*a = u*a + u*a by ring, Real.exp_add, div_mul_eq_mul_div]
  apply (div_le_iff₀ (by positivity : (0:ℝ) < 9^m)).mpr
  calc
    _ = L*((b-a)*(r*g^m*Real.exp (u*a))^2) := by ring
    _ ≤ L*(9^m*E) := mul_le_mul_of_nonneg_left he hl
    _ = (L*E)*9^m := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right (by linarith : L*E ≤ 1+S) (by positivity)
#print axioms growthFromCells
#print axioms prefactor
end
end PaperIII
