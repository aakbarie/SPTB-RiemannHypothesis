import Identity
open scoped ComplexConjugate
namespace PaperIII
open Filter Topology
noncomputable section

def recipA (m : ℂ → ℕ) (σ : ℝ) (w : ℂ) : ℂ :=
  (((m (w+σ):ℝ) / ‖w+(σ:ℂ)‖ : ℝ) : ℂ)

variable {m : ℂ → ℕ} {σ : ℝ} {G : ℝ → Grid} {X : ℝ → ℝ}

lemma recipSupport (h0 : m 0 = 0) (σ : ℝ) (w : ℂ) :
    recipA m σ w ≠ 0 ↔ m (w+σ) ≠ 0 := by
  by_cases h : w+(σ:ℂ) = 0
  · simp [recipA,h,h0]
  simp [recipA,h]

lemma recipEdge (h0 : m 0 = 0) (σ : ℝ) :
    positiveEdge (recipA m σ) = sSup (insert 0 {r : ℝ | ∃ ρ, m ρ ≠ 0 ∧ r = ρ.re-σ}) := by
  unfold positiveEdge heights
  congr 2
  ext x
  constructor
  · rintro ⟨w,hw,rfl⟩
    exact ⟨w+σ,(recipSupport h0 σ w).mp hw,by simp⟩
  · rintro ⟨w,hw,rfl⟩
    exact ⟨w-σ,(recipSupport h0 σ _).mpr (by simpa),by simp⟩

def UnitCount (m : ℂ → ℕ) (C : ℝ) :=
  ∀ u : Finset ℂ, ∀ k : ℤ, (∀ w ∈ u, idx w = k) →
    ∑ w ∈ u, (m w:ℝ) ≤ C*Real.log (2+|(k:ℝ)|)

lemma recipBins (H : Windows (recipA m σ) G X)
    {C : ℝ} (hc : 0 ≤ C) (count : UnitCount m C) :
    ∃ b, Bins (recipA m σ) b := by
  obtain ⟨δ,hd,gap⟩ := H.edgeData.gap (-(σ:ℂ))
  let D := 1+2/δ
  have hD : 0 < D := by unfold D; positivity
  refine ⟨endpoint (D*C),?_,endSq _ (by positivity)⟩
  intro u k
  let r := u.filter (fun w => idx w = k)
  have cnt : ∑ w ∈ r, (m (w+σ):ℝ) ≤ C*Real.log (2+|(k:ℝ)|) := by
    have h := count (r.image (fun w => w+(σ:ℂ))) k (by
      intro v hv
      obtain ⟨w,hw,rfl⟩ := Finset.mem_image.mp hv
      simpa [idx] using (Finset.mem_filter.mp hw).2)
    rw [Finset.sum_image (by intro x _ y _ hxy; exact add_right_cancel hxy)] at h
    exact h
  unfold endpoint
  rw [le_div_iff₀ (by positivity)]
  refine le_trans ?_ ((mul_le_mul_of_nonneg_left cnt hD.le).trans (le_of_eq (by ring)))
  unfold mass
  rw [Finset.sum_mul,Finset.mul_sum]
  apply Finset.sum_le_sum
  intro w hw
  by_cases hz : recipA m σ w = 0
  · rw [hz,norm_zero,zero_mul]; positivity
  have hn : w ≠ -(σ:ℂ) := by
    intro h
    simp [recipA,h] at hz
  have ge := gap w (Or.inr hz) hn
  rw [show -(σ:ℂ)-w = -(w+σ) by ring,norm_neg] at ge
  have hnorm := Complex.abs_im_le_norm (w+(σ:ℂ))
  simp only [Complex.add_im,Complex.ofReal_im,add_zero] at hnorm
  have hi : |(k:ℝ)| ≤ ‖w+(σ:ℂ)‖ + 1 := by
    rw [← (Finset.mem_filter.mp hw).2,idx,abs_le]
    constructor <;> linarith [Int.floor_le w.im,Int.lt_floor_add_one w.im,
      (abs_le.mp hnorm).1,(abs_le.mp hnorm).2]
  have hq : 1+|(k:ℝ)| ≤ D*‖w+(σ:ℂ)‖ := by
    have e := mul_le_mul_of_nonneg_left ge (by positivity : 0 ≤ 2/δ)
    rw [div_mul_cancel₀ _ hd.ne'] at e
    unfold D
    linarith
  rw [recipA,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (by positivity),
    div_mul_eq_mul_div,div_le_iff₀ (hd.trans_le ge)]
  linarith only [mul_le_mul_of_nonneg_left hq (Nat.cast_nonneg (α:=ℝ) (m (w+σ)))]


lemma waveCos (w : ℂ) (t : ℝ) :
    (wave w t + wave (conj w) t)/2 =
      ((Real.exp (w.re*t)*Real.cos (w.im*t):ℝ):ℂ) := by
  rw [Complex.ofReal_mul,Complex.ofReal_exp,Complex.ofReal_cos,Complex.cos,
    ← mul_div_assoc,mul_add,← Complex.exp_add,← Complex.exp_add]
  have e : w = (w.re:ℂ) + w.im*Complex.I := (Complex.re_add_im w).symm
  have e' : conj w = (w.re:ℂ) - w.im*Complex.I := by
    simpa [sub_eq_add_neg] using (Complex.re_add_im (conj w)).symm
  have h : w*t = ((w.re*t:ℝ):ℂ) + ((w.im*t:ℝ):ℂ)*Complex.I := by
    rw [Complex.ofReal_mul,Complex.ofReal_mul]
    calc
      _ = ((w.re:ℂ) + w.im*Complex.I)*t := congrArg (fun z : ℂ => z*t) e
      _ = _ := by ring
  have h' : conj w*t = ((w.re*t:ℝ):ℂ) + -((w.im*t:ℝ):ℂ)*Complex.I := by
    rw [Complex.ofReal_mul,Complex.ofReal_mul]
    calc
      _ = ((w.re:ℂ) - w.im*Complex.I)*t := congrArg (fun z : ℂ => z*t) e'
      _ = _ := by ring
  rw [wave,wave,h,h']

lemma cosineCuts {s : ℝ → Finset ℂ} (cs : Cuts (recipA m σ) s)
    (sym : ∀ ρ, m (conj ρ) = m ρ) (Y t : ℝ) :
    field (s Y) (recipA m σ) t = ∑ w ∈ s Y,
      recipA m σ w * ((Real.exp (w.re*t)*Real.cos (w.im*t):ℝ):ℂ) := by
  have eq (w : ℂ) : recipA m σ (conj w) = recipA m σ w := by
    have e : conj w + σ = conj (w+(σ:ℂ)) := by simp
    simp only [recipA,e,sym,RCLike.norm_conj]
  have mem (w : ℂ) : conj w ∈ s Y ↔ w ∈ s Y := by
    rw [cs.mem,cs.mem,eq,Complex.conj_im,abs_neg]
  have he : (s Y).image (conj : ℂ → ℂ) = s Y := by
    ext w
    constructor
    · intro h
      obtain ⟨v,hv,rfl⟩ := Finset.mem_image.mp h
      exact (mem v).mpr hv
    · intro hw
      exact Finset.mem_image.mpr ⟨conj w,(mem w).mpr hw,by simp⟩
  have hh := Finset.sum_image (s:=s Y) (g:=(conj : ℂ → ℂ))
    (f:=fun w => recipA m σ w * wave w t)
    (by intro x _ y _ h; simpa using congrArg (conj : ℂ → ℂ) h)
  rw [he] at hh
  simp_rw [eq] at hh
  simp_rw [← waveCos,← mul_div_assoc,mul_add]
  rw [← Finset.sum_div,Finset.sum_add_distrib,← hh]
  unfold field
  ring

theorem Windows.reciprocalIdentity (H : Windows (recipA m σ) G X)
    (sep : ∀ᶠ t in atTop, (G t).Separated) (h0 : m 0 = 0)
    (sym : ∀ ρ, m (conj ρ) = m ρ) {C : ℝ} (hc : 0 ≤ C) (count : UnitCount m C) :
    ∃ s f, Cuts (recipA m σ) s ∧ LocalLimit (recipA m σ) s f ∧
      (∀ Y t, field (s Y) (recipA m σ) t = ∑ w ∈ s Y,
        recipA m σ w * ((Real.exp (w.re*t)*Real.cos (w.im*t):ℝ):ℂ)) ∧
      ∀ j : Channel, Tendsto (rate (fun t => (G t).observe j (recipA m σ) f)) atTop
        (𝓝 (2 * sSup (insert 0 {r : ℝ | ∃ ρ, m ρ ≠ 0 ∧ r = ρ.re-σ}))) := by
  obtain ⟨b,B⟩ := recipBins H hc count
  obtain ⟨s,f,cs,hf,hr⟩ := H.identity B sep
  rw [recipEdge h0] at hr
  exact ⟨s,f,cs,hf,cosineCuts cs sym,hr⟩


theorem Windows.linearIff (H : Windows (recipA m σ) G X)
    (sep : ∀ᶠ t in atTop, (G t).Separated) (h0 : m 0 = 0)
    {C : ℝ} (hc : 0 ≤ C) (count : UnitCount m C)
    {s f} (cs : Cuts (recipA m σ) s) (L : LocalLimit (recipA m σ) s f)
    {D : ℝ} (hd : 1 ≤ D)
    (unif : ∀ᶠ t in atTop, ∀ I ∈ (G t).blocks,
      I.L*(1+X t)^2 ≤ D ∧ I.L ≤ D*I.l^2) (j : Channel) :
    (∃ K : ℝ, 0 < K ∧ ∀ᶠ t in atTop, (G t).observe j (recipA m σ) f ≤ K*t) ↔
      ∀ ρ, m ρ ≠ 0 → ρ.re ≤ σ := by
  constructor
  · rintro ⟨K,hk,hl⟩ ρ hρ
    have h := polynomialConfinement H.edgeData H.schedule j (fun _ => f) K hk 1
      (by simpa using hl) (ρ-σ) ((recipSupport h0 σ _).mpr (by simpa))
    simpa using h
  intro hr
  have he : positiveEdge (recipA m σ) = 0 := by
    refine le_antisymm ?_ H.edgeData.nn
    apply csSup_le (show (heights (recipA m σ)).Nonempty from ⟨0,Or.inl rfl⟩)
    rintro x (rfl|⟨w,hw,rfl⟩)
    · exact le_rfl
    have h := hr (w+σ) ((recipSupport h0 σ w).mp hw)
    simpa using h
  obtain ⟨b,B⟩ := recipBins H hc count
  obtain ⟨K,hk,h⟩ := H.linear B sep cs L he hd unif
  exact ⟨K,hk,h.mono (fun _ h' => h' j)⟩

end
end PaperIII

#print axioms PaperIII.recipSupport
#print axioms PaperIII.recipEdge
#print axioms PaperIII.recipBins
#print axioms PaperIII.waveCos
#print axioms PaperIII.cosineCuts
#print axioms PaperIII.Windows.reciprocalIdentity
#print axioms PaperIII.Windows.linearIff
