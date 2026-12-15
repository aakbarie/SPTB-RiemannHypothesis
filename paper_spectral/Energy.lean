import Isolation
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
open MeasureTheory intervalIntegral
namespace PaperIII
noncomputable section

def energy (f : ℝ → ℂ) (a b : ℝ) := ∫ t in a..b, ‖f t‖^2

lemma step (f : ℝ → ℂ) (hf : Continuous f) (a b τ : ℝ) (hab : a ≤ b)
    (ht : 0 ≤ τ) (c : ℂ) (hc : ‖c‖ ≤ 2) :
    energy (fun t => f (t+τ)-c*f t) a b ≤ 9*energy f a (b+τ) := by
  have hi := (hf.norm.pow 2).intervalIntegrable (μ := volume) a (b+τ)
  have hn : 0 ≤ᵐ[volume.restrict (Set.Ioc a (b+τ))] (fun t => ‖f t‖^2) :=
    Filter.Eventually.of_forall (fun t => sq_nonneg _)
  have h1 := integral_mono_interval (le_refl a) hab (show b ≤ b+τ by linarith) hn hi
  have h2 := integral_mono_interval (show a ≤ a+τ by linarith)
    (show a+τ ≤ b+τ by linarith) (le_refl (b+τ)) hn hi
  have ht' : Continuous fun t => f (t+τ) := hf.comp (continuous_id.add continuous_const)
  have h3 : Continuous fun t => ‖f (t+τ)-c*f t‖^2 :=
    (ht'.sub (continuous_const.mul hf)).norm.pow 2
  have hi1 := ((continuous_const (y := (3:ℝ))).mul (ht'.norm.pow 2)).intervalIntegrable (μ := volume) a b
  have hi2 := ((continuous_const (y := (6:ℝ))).mul (hf.norm.pow 2)).intervalIntegrable (μ := volume) a b
  unfold energy
  refine le_trans (integral_mono_on hab (h3.intervalIntegrable a b) (hi1.add hi2) ?_) ?_
  · intro t _
    have hh := norm_sub_le (f (t+τ)) (c*f t)
    rw [norm_mul] at hh
    have h := mul_le_mul_of_nonneg_right hc (norm_nonneg (f t))
    have hx : ‖f (t+τ)-c*f t‖ ≤ ‖f (t+τ)‖ + 2*‖f t‖ := by linarith
    change ‖f (t+τ)-c*f t‖^2 ≤ 3*‖f (t+τ)‖^2 + 6*‖f t‖^2
    nlinarith [sq_le_sq' (by linarith [norm_nonneg (f (t+τ)-c*f t)] :
      -(‖f (t+τ)‖ + 2*‖f t‖) ≤ ‖f (t+τ)-c*f t‖) hx, mul_nonneg (by norm_num : (0:ℝ) ≤ 2) (sq_nonneg (‖f (t+τ)‖-‖f t‖))]
  · rw [integral_add hi1 hi2]
    change (∫ t in a..b, 3*‖f (t+τ)‖^2) + (∫ t in a..b, 6*‖f t‖^2) ≤ _
    rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, integral_comp_add_right (fun t => ‖f t‖^2) τ]
    linarith

theorem amplification (f : ℝ → ℂ) (hf : Continuous f) (a b τ : ℝ) (hab : a ≤ b)
    (ht : 0 ≤ τ) (vs : List ℂ) (hc : ∀ v ∈ vs, ‖wave v τ‖ ≤ 2) :
    energy (applyQ τ vs f) a b ≤ 9^vs.length * energy f a (b+vs.length*τ) := by
  have cont (l : List ℂ) : Continuous (applyQ τ l f) := by
    induction l with
    | nil => exact hf
    | cons v l ih => exact (ih.comp (continuous_id.add continuous_const)).sub (continuous_const.mul ih)
  induction vs generalizing b with
  | nil => simp [applyQ]
  | cons v vs ih =>
    refine (step _ (cont vs) a b τ hab ht _ (hc v (by simp))).trans ?_
    have h := ih (b+τ) (by linarith) (fun x hx => hc x (by simp [hx]))
    rw [List.length_cons, pow_succ', Nat.cast_add, Nat.cast_one,
      show b+((vs.length:ℝ)+1)*τ=b+τ+vs.length*τ by ring, mul_assoc]
    exact mul_le_mul_of_nonneg_left h (by norm_num)
#print axioms amplification
end
end PaperIII

namespace PaperIII
noncomputable section
theorem certificate (f : ℝ → ℂ) (hf : Continuous f) (a b τ δ : ℝ) (hab : a ≤ b)
    (ht : 0 ≤ τ) (hd : 0 ≤ δ) (w c : ℂ) (hw : 0 ≤ w.re)
    (vs : List ℂ) (s : Finset ℂ) (z : ℂ → ℂ)
    (hs : ∀ v ∈ s, v ∈ vs)
    (repr : ∀ t, f t = c * wave w t + ∑ v ∈ s, z v * wave v t)
    (hc : ∀ v ∈ vs, ‖wave v τ‖ ≤ 2)
    (sep : ∀ v ∈ vs, δ ≤ ‖wave w τ - wave v τ‖) :
    (b-a)*(‖c‖ * δ^vs.length * Real.exp (w.re*a))^2 ≤
      9^vs.length * energy f a (b+vs.length*τ) := by
  refine le_trans ?_ (amplification f hf a b τ hab ht vs hc)
  have hq : applyQ τ vs f = fun t => c*gain τ w vs*wave w t := by
    rw [funext repr]
    funext t
    exact isolate τ w c vs s z hs t
  rw [hq]
  let K := (‖c‖ * δ^vs.length * Real.exp (w.re*a))^2
  have hcont : Continuous (fun t => ‖c*gain τ w vs*wave w t‖^2) := by
    unfold wave
    exact (continuous_const.mul (Complex.continuous_exp.comp
      (continuous_const.mul Complex.continuous_ofReal))).norm.pow 2
  calc
    _ = ∫ _ in a..b, K := by rw [intervalIntegral.integral_const, smul_eq_mul]
    _ ≤ _ := by
      apply intervalIntegral.integral_mono_on hab
        (intervalIntegrable_const) (hcont.intervalIntegrable a b)
      intro t h
      dsimp [K]
      rw [norm_mul, norm_mul]
      apply pow_le_pow_left₀ (by positivity)
      apply mul_le_mul (mul_le_mul_of_nonneg_left (gainBound τ δ w vs hd sep) (norm_nonneg c)) _ (by positivity) (by positivity)
      simp only [wave, Complex.norm_exp, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero]
      exact Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left h.1 hw)
#print axioms certificate
end
end PaperIII

#print axioms PaperIII.step
