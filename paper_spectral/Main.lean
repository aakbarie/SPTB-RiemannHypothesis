import Canonical
namespace PaperIII
open Filter Topology
noncomputable section
open scoped Classical

def heights (A : ℂ → ℂ) : Set ℝ :=
  insert 0 {u : ℝ | ∃ v : ℂ, A v ≠ 0 ∧ u = v.re}

def positiveEdge (A : ℂ → ℂ) := sSup (heights A)

namespace Windows
variable {A : ℂ → ℂ} {G : ℝ → Grid} {X : ℝ → ℝ}

theorem edgeData (H : Windows A G X) : Edge A (positiveEdge A) := by
  obtain ⟨M,hM,hs⟩ := H.strip
  have hb : BddAbove (heights A) := by
    refine ⟨M, ?_⟩
    intro x hx
    rcases hx with rfl|⟨v,hv,rfl⟩
    · exact hM
    · exact (le_abs_self _).trans (hs v hv)
  have haz : 0 ∈ heights A := Or.inl rfl
  refine ⟨?_, le_csSup hb haz, ?_, ?_⟩
  · intro r
    obtain ⟨t,ht,hr⟩ := (H.retained.and (H.cutoff.eventually (eventually_ge_atTop r))).exists
    apply (Set.Finite.insert (0:ℂ) (G t).modes.finite_toSet).subset
    intro v hv
    by_cases hz : v = 0
    · exact Or.inl hz
    · exact Or.inr ((ht v).mpr ⟨hz,hv.1,(Complex.abs_im_le_norm v).trans (hv.2.trans hr)⟩)
  · intro w hw
    exact le_csSup hb (show w.re ∈ heights A from Or.inr ⟨w,hw,rfl⟩)
  · intro ε he
    by_cases h : positiveEdge A < ε
    · exact Or.inl h
    right
    have hn : 0 ≤ positiveEdge A - ε := sub_nonneg.mpr (le_of_not_gt h)
    obtain ⟨x,hx,hl⟩ := exists_lt_of_lt_csSup (show (heights A).Nonempty from ⟨0,haz⟩)
      (show positiveEdge A - ε < sSup (heights A) from sub_lt_self _ he)
    rcases hx with rfl | ⟨v,hv,rfl⟩
    · linarith
    · exact ⟨v,hv,hn.trans_lt hl,hl⟩

/-- The value input may be any function of the horizon. No series convergence
is assumed here. For the intended Hilbert space reading take locally L² values. -/
theorem horocycle (H : Windows A G X) (j : Channel) (f : ℝ → ℝ → ℂ)
    (C : ℝ) (hc : 0 < C)
    (h : ∀ᶠ t in atTop, (G t).observe j A (f t) ≤ C*t*Real.log t*Real.log (Real.log t)) :
    ∀ w, A w ≠ 0 → w.re ≤ 0 := by
  apply polynomialConfinement H.edgeData H.schedule j f C hc 3
  filter_upwards [h,eventually_gt_atTop (1:ℝ)] with t ht ht1
  have h0 : 0 < t := by linarith
  have hl := Real.log_pos ht1
  have h1 : Real.log t ≤ t := by linarith [Real.log_le_sub_one_of_pos h0]
  have h2 : Real.log (Real.log t) ≤ t := by linarith [Real.log_le_sub_one_of_pos hl]
  refine ht.trans ?_
  calc
    _ ≤ C*t*Real.log t*t := mul_le_mul_of_nonneg_left h2 (by positivity)
    _ ≤ C*t*t*t := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h1 (by positivity)) h0.le
    _ = _ := by ring

theorem mixedRate (H : Windows A G X) (j : Channel) (ha : Summable fun w => ‖A w‖) :
    Tendsto (rate (fun t => (G t).read j A)) atTop (𝓝 (2*positiveEdge A)) := by
  have e := H.edgeData
  exact fullRateAbs ⟨ha,H.strip,e.finite,e.nn,e.edge,e.approx⟩ H.schedule j

theorem truncatedRate (H : Windows A G X) (j : Channel) (C : ℝ) (ha : ∀ w, ‖A w‖ ≤ C) :
    Tendsto (rate (fun t => cutScore (G t) j A)) atTop (𝓝 (2*positiveEdge A)) :=
  fullRateCut H.edgeData H.schedule C ha j
#print axioms edgeData
#print axioms horocycle
#print axioms mixedRate
#print axioms truncatedRate
end Windows
end
end PaperIII
