import Construct
open Filter Topology
namespace PaperIII
noncomputable section

theorem logLoss (R δ r : ℝ) (m : ℕ) (hR : 0 < R) (hd : 0 < δ) (hr : 0 < r) :
    Real.log (loss R δ r m) =
      2*Real.log r - 2*Real.log R +
      (m:ℝ)*(2*Real.log δ - 2*Real.log 4 - Real.log 9) -
      4*((m:ℝ)*Real.log R) := by
  unfold loss
  rw [Real.log_div (by positivity) (by positivity), Real.log_mul (by positivity) (by positivity),
    Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_mul hr.ne' (by positivity),
    Real.log_pow, Real.log_div (by positivity) (by positivity), Real.log_div (by positivity) (by positivity), Real.log_mul (by positivity) hd.ne',
    Real.log_div (by positivity) (by positivity), Real.log_pow,
    Real.log_pow, Real.log_one]
  push_cast
  ring

theorem negligible (R : ℝ → ℝ) (n : ℝ → ℕ) (δ r : ℝ)
    (hd : 0 < δ) (hr : 0 < r) (hR : ∀ᶠ t in atTop, 0 < R t)
    (hcost : Tendsto (fun t => ((n t:ℝ)+1)*(1+Real.log (R t))/t) atTop (𝓝 0))
    (hr1 : ∀ᶠ t in atTop, 1 ≤ R t) :
    Tendsto (fun t => Real.log (loss (R t) δ r (n t))/t) atTop (𝓝 0) := by
  have small (f : ℝ → ℝ) (hf : ∀ᶠ t in atTop, 0 ≤ f t ∧
      f t ≤ ((n t:ℝ)+1)*(1+Real.log (R t))) :
      Tendsto (fun t => f t / t) atTop (𝓝 0) := by
    apply squeeze_zero' _ _ hcost
    · filter_upwards [hf, eventually_gt_atTop (0:ℝ)] with t h ht
      exact div_nonneg h.1 ht.le
    · filter_upwards [hf, eventually_gt_atTop (0:ℝ)] with t h ht
      exact div_le_div_of_nonneg_right h.2 ht.le
  have H : ∀ᶠ t in atTop, 0 ≤ Real.log (R t) := hr1.mono (fun _ => Real.log_nonneg)
  have h1 := small (fun t => Real.log (R t)) (by
    filter_upwards [H] with t h
    exact ⟨h, by nlinarith [Nat.cast_nonneg (α := ℝ) (n t)]⟩)
  have h2 := small (fun t => (n t:ℝ)) (by
    filter_upwards [H] with t h
    exact ⟨by positivity, by nlinarith [Nat.cast_nonneg (α := ℝ) (n t)]⟩)
  have h3 := small (fun t => (n t:ℝ)*Real.log (R t)) (by
    filter_upwards [H] with t h
    exact ⟨by positivity, by nlinarith [Nat.cast_nonneg (α := ℝ) (n t)]⟩)
  have h0 := (tendsto_const_nhds (x := (2:ℝ)*Real.log r)).div_atTop
    (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
  have he := ((h0.sub (h1.const_mul 2)).add
    (h2.mul_const (2*Real.log δ - 2*Real.log 4 - Real.log 9))).sub (h3.const_mul 4)
  simp only [mul_zero,zero_mul,sub_zero,add_zero] at he
  refine he.congr' ?_
  filter_upwards [hR] with t ht
  rw [logLoss _ _ _ _ ht hd hr]
  ring
end
end PaperIII

#print axioms PaperIII.logLoss
#print axioms PaperIII.negligible
