import Energy
import Transfer

namespace PaperIII
open Filter Topology
noncomputable section

/- The witness cell starts at a. Each competitor (including 0 for the fitted
   slope) occurs among vs. δ is a lower bound on distance in exponent space. -/
theorem oneCell (f : ℝ → ℂ) (hf : Continuous f) (a b τ δ : ℝ) (hab : a ≤ b)
    (ht : 0 ≤ τ) (hd : 0 ≤ δ) (w c : ℂ) (hw : 0 ≤ w.re)
    (vs : List ℂ) (s : Finset ℂ) (z : ℂ → ℂ)
    (hs : ∀ v ∈ s, v ∈ vs)
    (repr : ∀ t, f t = c * wave w t + ∑ v ∈ s, z v * wave v t)
    (hc : ∀ v ∈ vs, 1/2 ≤ ‖wave v τ‖ ∧ ‖wave v τ‖ ≤ 2)
    (sep : ∀ v ∈ vs, δ ≤ ‖w-v‖ ∧ ‖(w-v)*(τ:ℂ)‖ ≤ 1/4) :
    (b-a)*(‖c‖ * (τ*δ/4)^vs.length * Real.exp (w.re*a))^2 ≤
      9^vs.length * energy f a (b+vs.length*τ) := by
  apply certificate f hf a b τ _ hab ht (by positivity) w c hw vs s z hs repr
    (fun v hv => (hc v hv).2)
  exact fun v hv => separation τ δ w v ht (sep v hv).1 (sep v hv).2 (hc v hv).1

/- The lower and upper envelopes here are hypotheses, not analytic conclusions. -/
theorem envelope (S : ℝ → ℝ) (d : ℝ) (targets : Set ℝ)
    (approx : ∀ ε : ℝ, 0 < ε → ∃ u ∈ targets, d-ε < u)
    (hi : ∃ B : ℝ → ℝ, Tendsto (fun t => B t/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, 1+S t ≤ Real.exp (2*d*t+B t))
    (lo : ∀ u ∈ targets, ∃ L : ℝ → ℝ, Tendsto (fun t => L t/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, Real.exp (2*u*t-L t) ≤ 1+S t)
    (nn : ∀ᶠ t in atTop, 0 ≤ S t) :
    Tendsto (rate S) atTop (𝓝 (2*d)) := by
  refine rateSqueeze _ _ _ approx ?_ ?_
  · intro ε he
    obtain ⟨B,hB,h⟩ := hi
    filter_upwards [eventually_gt_atTop (0:ℝ), h, nn, hB.eventually (gt_mem_nhds he)] with t ht hb hn hε
    have hh := Real.log_le_log (by linarith : 0 < 1+S t) hb
    rw [Real.log_exp] at hh
    change Real.log (1+S t)/t ≤ _
    change B t/t < ε at hε
    rw [div_lt_iff₀ ht] at hε
    rw [div_le_iff₀ ht]
    linarith
  · intro u hu ε he
    obtain ⟨L,hL,h⟩ := lo u hu
    filter_upwards [eventually_gt_atTop (0:ℝ), h, hL.eventually (gt_mem_nhds he)] with t ht hl hε
    have hh := Real.log_le_log (Real.exp_pos _) hl
    rw [Real.log_exp] at hh
    change _ ≤ Real.log (1+S t)/t
    change L t/t < ε at hε
    rw [div_lt_iff₀ ht] at hε
    rw [le_div_iff₀ ht]
    linarith

#print axioms oneCell
#print axioms envelope
end
end PaperIII
