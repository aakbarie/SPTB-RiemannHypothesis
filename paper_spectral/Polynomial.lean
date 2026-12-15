import Confinement
namespace PaperIII
open Filter Topology
noncomputable section
lemma scheduleLog {A : ℂ → ℂ} {G : ℝ → Grid} (H : Schedule A G) :
    Tendsto (fun t => Real.log (G t).R/t) atTop (𝓝 0) := by
  apply squeeze_zero' _ _ H.cost
  · filter_upwards [H.regular,eventually_gt_atTop (0:ℝ)] with t ht h
    exact div_nonneg (Real.log_nonneg ht.scale) h.le
  · filter_upwards [H.regular,eventually_gt_atTop (0:ℝ)] with t ht h
    apply div_le_div_of_nonneg_right _ h.le
    nlinarith [Real.log_nonneg ht.scale,Nat.cast_nonneg (α := ℝ) (G t).modes.card]

theorem polynomialConfinement {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) {G : ℝ → Grid}
    (H : Schedule A G) (j : Channel) (f : ℝ → ℝ → ℂ)
    (C : ℝ) (hC : 0 < C) (k : ℕ)
    (poly : ∀ᶠ t in atTop, (G t).observe j A (f t) ≤ C*t^k) :
    ∀ w, A w ≠ 0 → w.re ≤ 0 := by
  apply confinement S H j f
  intro ε he
  have h0 := (tendsto_const_nhds (x := Real.log (1+C))).div_atTop
    (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
  have h := h0.add ((scheduleLog H).const_mul (k:ℝ))
  rw [mul_zero,add_zero] at h
  filter_upwards [H.regular,poly,eventually_ge_atTop (1:ℝ),h.eventually (gt_mem_nhds he)]
    with t ht hp ht1 hε
  have hr := ht.scale
  have hx : 1+(G t).observe j A (f t) ≤ (1+C)*(G t).R^k := by
    have h1 := pow_le_pow_left₀ (by linarith) ht.horizon k
    linarith [one_le_pow₀ (n := k) hr,mul_le_mul_of_nonneg_left h1 hC.le]
  have hn := (G t).nonnegAny ht j A (f t)
  have hl := Real.log_le_log (by linarith : 0 < 1+(G t).observe j A (f t)) hx
  have hpos : 0 < (G t).R := by linarith
  rw [Real.log_mul (by positivity) (by positivity),Real.log_pow] at hl
  apply lt_of_le_of_lt _ hε
  unfold rate
  convert div_le_div_of_nonneg_right hl (by linarith : 0 ≤ t) using 1
  ring
#print axioms polynomialConfinement
end
end PaperIII

#print axioms PaperIII.scheduleLog
