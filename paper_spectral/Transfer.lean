import Admissibility
import Witness
open Filter Topology
namespace PaperIII
noncomputable section

def rate (f : ℝ → ℝ) (t : ℝ) := Real.log (1+f t)/t

theorem transfer (w f k : ℝ → ℝ) (d : ℝ)
    (hw : ∀ᶠ t in atTop, 0 ≤ w t)
    (hk : ∀ᶠ t in atTop, 1 ≤ k t)
    (hcomp : ∀ᶠ t in atTop, w t ≤ f t ∧ f t ≤ k t*w t)
    (hlim : Tendsto (rate w) atTop (𝓝 d))
    (hloss : Tendsto (fun t => Real.log (k t)/t) atTop (𝓝 0)) :
    Tendsto (rate f) atTop (𝓝 d) := by
  have hsum := hlim.add hloss
  rw [add_zero] at hsum
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlim hsum ?_ ?_
  · filter_upwards [hw, hcomp, eventually_gt_atTop (0:ℝ)] with t h h' ht
    exact div_le_div_of_nonneg_right
      (Real.log_le_log (by linarith : 0 < 1+w t) (by linarith [h'.1] : 1+w t ≤ 1+f t)) ht.le
  · filter_upwards [hw,hk,hcomp,eventually_gt_atTop (0:ℝ)] with t h h' hh ht
    change Real.log (1+f t)/t ≤ Real.log (1+w t)/t + Real.log (k t)/t
    rw [← add_div, ← Real.log_mul (by linarith : 1+w t ≠ 0) (by linarith : k t ≠ 0)]
    apply div_le_div_of_nonneg_right _ ht.le
    exact Real.log_le_log (by linarith [hh.1]) (by nlinarith [hh.2])

theorem growthChain {X : Type} (e g : X → ℝ → ℝ) (d : X → ℝ)
    (growth : ∀ x, Tendsto (rate (g x)) atTop (𝓝 (2*d x)))
    (x y z : X) (exy : e x = e y) (dxy : d x ≠ d y)
    (eyz : e y = e z) (dyz : d y = d z) (hy : 0 < d y)
    (scale : ∀ t, g z t = 4*g y t) :
    Refines (pair e g) (pair e d) ∧ ¬ Refines (pair e d) (pair e g) ∧
    Refines (pair e d) e ∧ ¬ Refines e (pair e d) := by
  have dec : Refines g d := by
    intro i j hij
    have hi := growth i
    rw [hij] at hi
    linarith [tendsto_nhds_unique hi (growth j)]
  apply strict_chain e g d dec x y z exy dxy eyz dyz
  intro heq
  have hzero : rate (g y) = fun _ => 0 := by
    funext t
    have hv : g y t = 0 := by linarith [scale t, congrFun heq t]
    simp [rate, hv]
  have h := growth y
  rw [hzero] at h
  have bad : 2*d y = 0 := tendsto_nhds_unique h tendsto_const_nhds
  linarith

#print axioms transfer
#print axioms growthChain
end
end PaperIII
