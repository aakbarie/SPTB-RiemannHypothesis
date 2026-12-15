import Full
import Endpoint
namespace PaperIII
open Filter Topology
noncomputable section
variable {A : ℂ → ℂ} {G : ℝ → Grid} {X : ℝ → ℝ}
  {b : ℤ → ℝ} {s : ℝ → Finset ℂ} {f : ℝ → ℂ}

theorem Windows.mixedRateBins (H : Windows A G X) (B : Bins A b)
    (sep : ∀ᶠ t in atTop, (G t).Separated) (C : Cuts A s) (L : LocalLimit A s f)
    (j : Channel) :
    Tendsto (rate (fun t => (G t).observe j A f)) atTop (𝓝 (2*positiveEdge A)) := by
  obtain ⟨M,hm,hs⟩ := H.strip
  exact fullRate H.edgeData H.schedule B C L hm (fun w hw => (abs_le.mp (hs w hw)).1) sep j

theorem Windows.identity (H : Windows A G X) (B : Bins A b)
    (sep : ∀ᶠ t in atTop, (G t).Separated) :
    ∃ s f, Cuts A s ∧ LocalLimit A s f ∧ ∀ j : Channel,
      Tendsto (rate (fun t => (G t).observe j A f)) atTop (𝓝 (2*positiveEdge A)) := by
  obtain ⟨s,C⟩ := H.cuts
  obtain ⟨M,hm,hs⟩ := H.strip
  obtain ⟨f,L⟩ := existsField B C hm H.edgeData.nn (fun w hw =>
    ⟨(abs_le.mp (hs w hw)).1,H.edgeData.edge w hw⟩)
  exact ⟨s,f,C,L,H.mixedRateBins B sep C L⟩

theorem Windows.alphaOne (H : Windows A G X) (sep : ∀ᶠ t in atTop, (G t).Separated)
    {C : ℝ} (hc : 0 ≤ C)
    (bound : ∀ u k, mass A u k ≤ C * Real.log (2+|(k:ℝ)|) / (1+|(k:ℝ)|)) :
    ∃ s f, Cuts A s ∧ LocalLimit A s f ∧ ∀ j : Channel,
      Tendsto (rate (fun t => (G t).observe j A f)) atTop (𝓝 (2*positiveEdge A)) :=
  H.identity (b:=endpoint C) ⟨bound,endSq C hc⟩ sep

theorem Windows.linear (H : Windows A G X) (B : Bins A b)
    (sep : ∀ᶠ t in atTop, (G t).Separated) (C : Cuts A s) (L : LocalLimit A s f)
    (edge : positiveEdge A = 0) {D : ℝ} (hd : 1 ≤ D)
    (unif : ∀ᶠ t in atTop, ∀ I ∈ (G t).blocks,
      I.L*(1+X t)^2 ≤ D ∧ I.L ≤ D*I.l^2) :
    ∃ K : ℝ, 0 < K ∧ ∀ᶠ t in atTop, ∀ j : Channel, (G t).observe j A f ≤ K*t := by
  obtain ⟨M,hm,hs⟩ := H.strip
  have he : Edge A 0 := edge ▸ H.edgeData
  have hn := prefNN b M 0
  have hd' : 0 < D := by linarith
  refine ⟨1+(628*D+8*D)*pref b M 0*6,by positivity,?_⟩
  filter_upwards [H.schedule.regular,sep,H.retained,unif,eventually_ge_atTop (1:ℝ),
    H.cutoff.eventually (eventually_ge_atTop M)] with t h sp ha hw ht hx j
  have ht0 : 0 ≤ t := by linarith
  have hX : 0 < 1+X t := by linarith
  have hh := mixedEnergy B C L hm he.nn (fun w h' => ⟨(abs_le.mp (hs w h')).1,he.edge w h'⟩)
    h sp ht0 j (fun w h' => ((ha w).mp h').2.1) (by positivity : 0 ≤ 2*(1+X t))
    (fun w h' => by
      obtain ⟨_,hn',hz⟩ := (ha w).mp h'
      linarith [Complex.norm_le_abs_re_add_abs_im w,hs w hn'])
    D (D/(1+X t)^2) hd (by positivity)
    (fun I hi => ⟨(le_div_iff₀ (by positivity)).mpr (hw I hi).1,(hw I hi).2⟩)
  rw [show 2*(D/(1+X t)^2)*(2*(1+X t))^2 = 8*D by field_simp; ring,
    zero_mul,Real.exp_zero,one_pow,mul_one] at hh
  linarith only [hh,ht0,mul_le_mul_of_nonneg_left (by linarith : 2*t+4 ≤ 6*t)
    (by positivity : 0 ≤ (628*D+8*D)*pref b M 0)]

end
end PaperIII

#print axioms PaperIII.Windows.mixedRateBins
#print axioms PaperIII.Windows.identity
#print axioms PaperIII.Windows.alphaOne
#print axioms PaperIII.Windows.linear
