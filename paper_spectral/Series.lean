import Estimate
import Mathlib.Analysis.NormedSpace.FunctionSeries
open Filter Topology
namespace PaperIII
noncomputable section

def signal (A : ℂ → ℂ) (t : ℝ) : ℂ := ∑' w, A w * wave w t

lemma signalCont (A : ℂ → ℂ) (M : ℝ) (hM : 0 ≤ M)
    (strip : ∀ w, A w ≠ 0 → |w.re| ≤ M)
    (ha : Summable fun w => ‖A w‖) : Continuous (signal A) := by
  apply continuous_iff_continuousAt.mpr
  intro x
  let J := Set.Ioo (x-1) (x+1)
  have h : ContinuousOn (signal A) J := by
    apply continuousOn_tsum (f := fun w t => A w * wave w t) _
      (ha.mul_right (Real.exp (M*(|x|+1))))
    · intro w t ht
      by_cases hz : A w = 0
      · simp [hz]
      rw [norm_mul]
      apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
      simp only [wave, Complex.norm_exp, Complex.mul_re, Complex.ofReal_re,
        Complex.ofReal_im, mul_zero, sub_zero]
      apply Real.exp_le_exp.mpr
      have hab : |t| ≤ |x|+1 := by
        rw [abs_le]
        constructor <;> linarith [ht.1,ht.2,le_abs_self x,neg_le_abs x]
      apply (le_abs_self _).trans
      rw [abs_mul]
      exact mul_le_mul (strip w hz) hab (abs_nonneg _) hM
    · intro w
      exact (continuous_const.mul (Complex.continuous_exp.comp
        (continuous_const.mul Complex.continuous_ofReal))).continuousOn
  exact h.continuousAt (Ioo_mem_nhds (by linarith) (by linarith))

lemma signalBound (A : ℂ → ℂ) (d T t : ℝ) (hd : 0 ≤ d)
    (ha : Summable fun w => ‖A w‖) (edge : ∀ w, A w ≠ 0 → w.re ≤ d)
    (ht : 0 ≤ t) (htt : t ≤ T) :
    ‖signal A t‖ ≤ (∑' w, ‖A w‖) * Real.exp (d*T) := by
  have hb (w : ℂ) : ‖A w * wave w t‖ ≤ ‖A w‖ * Real.exp (d*T) := by
    by_cases hz : A w = 0
    · simp [hz]
    rw [norm_mul]
    apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
    simp only [wave, Complex.norm_exp, Complex.mul_re, Complex.ofReal_re,
      Complex.ofReal_im, mul_zero, sub_zero]
    exact Real.exp_le_exp.mpr ((mul_le_mul_of_nonneg_right (edge w hz) ht).trans
      (mul_le_mul_of_nonneg_left htt hd))
  have h := ha.mul_right (Real.exp (d*T))
  have hs := Summable.of_nonneg_of_le (fun w => norm_nonneg _) hb h
  unfold signal
  rw [← tsum_mul_right]
  exact (norm_tsum_le_tsum_norm hs).trans (hs.tsum_le_tsum hb h)

def derivField (A : ℂ → ℂ) (s : Finset ℂ) := field s (fun v => v*A v)

lemma derivBound (A : ℂ → ℂ) (s : Finset ℂ) (R d T t : ℝ) (hd : 0 ≤ d)
    (ha : Summable fun w => ‖A w‖) (edge : ∀ w, A w ≠ 0 → w.re ≤ d)
    (hr : 1 ≤ R) (hA : ∑' w, ‖A w‖ ≤ R) (hs : ∀ v ∈ s, 8*‖v‖ ≤ R)
    (ht : 0 ≤ t) (htt : t ≤ T) :
    ‖derivField A s t‖ ≤ R^2 * Real.exp (d*T) := by
  unfold derivField field
  apply (norm_sum_le _ _).trans
  calc
    _ ≤ ∑ v ∈ s, (R*‖A v‖)*Real.exp (d*T) := by
      apply Finset.sum_le_sum
      intro v hv
      by_cases hz : A v = 0
      · simp [hz]
      rw [norm_mul, norm_mul]
      refine mul_le_mul (mul_le_mul_of_nonneg_right (by linarith [hs v hv, norm_nonneg v]
        : ‖v‖ ≤ R) (norm_nonneg _)) ?_ (norm_nonneg _) (by have : 0 ≤ R := by linarith
                                                           positivity)
      simp only [wave, Complex.norm_exp, Complex.mul_re, Complex.ofReal_re,
        Complex.ofReal_im, mul_zero, sub_zero]
      exact Real.exp_le_exp.mpr ((mul_le_mul_of_nonneg_right (edge v hz) ht).trans
        (mul_le_mul_of_nonneg_left htt hd))
    _ ≤ _ := by
      rw [← Finset.sum_mul, ← Finset.mul_sum, sq]
      exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
        ((ha.sum_le_tsum s (fun i _ => norm_nonneg _)).trans hA) (by linarith)) (by positivity)
end
end PaperIII

#print axioms PaperIII.signalCont
#print axioms PaperIII.signalBound
#print axioms PaperIII.derivBound
