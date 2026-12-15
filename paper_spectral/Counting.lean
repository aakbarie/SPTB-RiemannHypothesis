import Truncated
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
namespace PaperIII
open Filter Topology

/- Converting the paper's counting assumption into the loss budget for R=t.
The argument also works for counts not monotone in the horizon. -/
theorem countBudget (m X : ℝ → ℝ) (hm : ∀ᶠ t in atTop, 0 ≤ m t)
    (hX : ∀ᶠ t in atTop, 0 ≤ X t)
    (hcount : Tendsto (fun t => m t * Real.log (2+X t+m t)/t) atTop (𝓝 0)) :
    Tendsto (fun t => (m t+1)*(1+Real.log t)/t) atTop (𝓝 0) := by
  have h2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hm0 : Tendsto (fun t => m t/t) atTop (𝓝 0) := by
    have hc := hcount.div_const (Real.log 2)
    rw [zero_div] at hc
    apply squeeze_zero' _ _ hc
    · filter_upwards [hm,eventually_gt_atTop (0:ℝ)] with t ht h
      exact div_nonneg ht h.le
    · filter_upwards [hm,hX,eventually_gt_atTop (0:ℝ)] with t h hx ht
      have hlog := Real.log_le_log (by norm_num : (0:ℝ)<2) (show 2 ≤ 2+X t+m t by linarith)
      rw [le_div_iff₀ h2,div_mul_eq_mul_div]
      exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hlog h) ht.le
  have hlog : Tendsto (fun t : ℝ => Real.log t/t) atTop (𝓝 0) := by
    simpa using (isLittleO_log_rpow_atTop (by norm_num : (0:ℝ)<1)).tendsto_div_nhds_zero
  have hmLog : Tendsto (fun t => m t * Real.log t/t) atTop (𝓝 0) := by
    apply Metric.tendsto_nhds.mpr
    intro ε he
    have he2 : 0 < ε/2 := half_pos he
    have aux := hcount.sub (hm0.mul_const (Real.log (ε/2)))
    rw [zero_mul,sub_zero] at aux
    filter_upwards [hm,hX,eventually_ge_atTop (1:ℝ),aux.eventually (gt_mem_nhds he2)] with t hn hx ht hu
    have tp : 0 < t := by linarith
    have hpp : 0 < 2+X t+m t := by linarith
    have ha := Real.log_le_sub_one_of_pos (show 0 < ε/2*t/(2+X t+m t) by positivity)
    rw [Real.log_div (by positivity) hpp.ne', Real.log_mul he2.ne' tp.ne'] at ha
    have hb' : m t * (ε/2*t/(2+X t+m t)) ≤ ε/2*t := by
      rw [← mul_div_assoc,div_le_iff₀ hpp]
      nlinarith only [mul_le_mul_of_nonneg_right (show m t ≤ 2+X t+m t by linarith) (show 0 ≤ ε/2*t by positivity)]
    change m t*Real.log (2+X t+m t)/t - m t/t*Real.log (ε/2) < ε/2 at hu
    rw [div_mul_eq_mul_div,← sub_div,div_lt_iff₀ tp] at hu
    rw [Real.dist_eq, sub_zero,abs_of_nonneg (div_nonneg (mul_nonneg hn (Real.log_nonneg ht)) tp.le),
      div_lt_iff₀ tp]
    linarith only [mul_le_mul_of_nonneg_left ha hn,hb',hu,hn]
  have h1 := (tendsto_const_nhds (x := (1:ℝ))).div_atTop
    (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
  have h := ((hm0.add hmLog).add h1).add hlog
  simp only [add_zero] at h
  exact h.congr (fun t => by ring)
end PaperIII
#print axioms PaperIII.countBudget
