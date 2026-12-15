import Reciprocal
open Filter Topology
namespace PaperIII
noncomputable section
variable {m : ℂ → ℕ} {σ : ℝ} {G : ℝ → Grid} {X : ℝ → ℝ}

/-- Paper III v4, Section 9, at reciprocal weight. The three assertions
are equivalent for the same local limit and the same channel. -/
theorem Windows.v4Criterion (H : Windows (recipA m σ) G X)
    (sep : ∀ᶠ t in atTop, (G t).Separated) (h0 : m 0 = 0)
    {C : ℝ} (hc : 0 ≤ C) (count : UnitCount m C)
    {s f} (cs : Cuts (recipA m σ) s) (L : LocalLimit (recipA m σ) s f)
    {D : ℝ} (hd : 1 ≤ D)
    (unif : ∀ᶠ t in atTop, ∀ I ∈ (G t).blocks,
      I.L*(1+X t)^2 ≤ D ∧ I.L ≤ D*I.l^2) (j : Channel) :
    let S := fun t => (G t).observe j (recipA m σ) f
    let confined := ∀ ρ, m ρ ≠ 0 → ρ.re ≤ σ
    let linear := ∃ K : ℝ, 0 < K ∧ ∀ᶠ t in atTop, S t ≤ K*t
    let slow := ∃ K : ℝ, 0 < K ∧ ∀ᶠ t in atTop,
      S t ≤ K*t*Real.log t*Real.log (Real.log t)
    (confined ↔ linear) ∧ (linear ↔ slow) := by
  have e := H.linearIff sep h0 hc count cs L hd unif j
  refine ⟨e.symm,?_,?_⟩
  · rintro ⟨K,hk,h⟩
    refine ⟨K,hk,?_⟩
    filter_upwards [h,eventually_ge_atTop (0:ℝ),
      Real.tendsto_log_atTop.eventually (eventually_ge_atTop 1),
      (Real.tendsto_log_atTop.comp Real.tendsto_log_atTop).eventually
        (eventually_ge_atTop 1)] with t ht ht0 ha hb
    change 1 ≤ Real.log (Real.log t) at hb
    exact ht.trans ((le_mul_of_one_le_right (by positivity : 0 ≤ K*t) ha).trans
      (le_mul_of_one_le_right (mul_nonneg (by positivity : 0 ≤ K*t) (by linarith)) hb))
  · rintro ⟨K,hk,h⟩
    apply e.mpr
    intro ρ hρ
    have h' := H.horocycle j (fun _ => f) K hk h (ρ-σ)
      ((recipSupport h0 σ _).mpr (by simpa))
    simpa using h'

/-- Reflection symmetry is a hypothesis about the support. -/
theorem v4Reflection (sym : ∀ ρ, m ρ ≠ 0 → m (1-ρ) ≠ 0) :
    (∀ ρ, m ρ ≠ 0 → ρ.re ≤ 1/2) ↔ (∀ ρ, m ρ ≠ 0 → ρ.re = 1/2) := by
  constructor
  · intro h ρ hm
    have hr := h (1-ρ) (sym ρ hm)
    rw [Complex.sub_re, Complex.one_re] at hr
    linarith [h ρ hm]
  · exact fun h ρ hm => (h ρ hm).le

end
end PaperIII
#print axioms PaperIII.Windows.v4Criterion
#print axioms PaperIII.v4Reflection
