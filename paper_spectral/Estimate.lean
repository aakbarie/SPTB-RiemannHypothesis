import Costs
namespace PaperIII
noncomputable section
namespace Block
variable (I : Block)
lemma Fupper (f g : ℝ → ℂ) (hf : Continuous f) (hg : Continuous g)
    (K B : ℝ) (_hk : 0 ≤ K) (hb : 1 ≤ B) (hl : 0 < I.l) (hp : 0 ≤ I.L)
    (h1 : I.L ≤ B) (h2 : I.L ≤ B*I.l^2)
    (h : ∀ t ∈ Set.Icc I.a (I.a+I.l), ‖f t‖ ≤ K)
    (j : ∀ t ∈ Set.Icc I.a (I.a+I.l), ‖g t‖ ≤ K) :
    I.F f g ≤ I.l*(500*B*K^2) := by
  obtain ⟨hm,hs⟩ := I.fitBounds hl f K h
  have hv : I.val f (I.mean f,I.slope f) ≤ I.l*(14*K)^2 := by
    apply I.energyBound hl
    · exact hf.sub (continuous_const.add (continuous_const.mul
        (Complex.continuous_ofReal.comp (continuous_id.sub continuous_const))))
    intro t ht
    refine (norm_sub_le _ _).trans ?_
    apply le_trans (add_le_add (h t ht) (norm_add_le _ _))
    rw [norm_mul]
    dsimp
    linarith [mul_le_mul_of_nonneg_left (I.centerBound ht) (norm_nonneg (I.slope f))]
  have hd : energy (fun t => g t - I.slope f) I.a (I.a+I.l) ≤ I.l*(K+‖I.slope f‖)^2 :=
    I.energyBound hl (hg.sub continuous_const) _ (fun t ht =>
      (norm_sub_le _ _).trans (add_le_add_right (j t ht) _))
  have hs2 : I.L*‖I.slope f‖^2 ≤ B*(12*K)^2 := by
    have h3 := pow_le_pow_left₀ (by positivity) hs 2
    rw [mul_pow,mul_comm (‖I.slope f‖^2)] at h3
    exact (mul_le_mul_of_nonneg_right h2 (sq_nonneg _)).trans
      (by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left h3 (by linarith))
  have h4 : I.L*(K+‖I.slope f‖)^2 ≤ 290*B*K^2 := by
    have h5 : (K+‖I.slope f‖)^2 ≤ 2*K^2 + 2*‖I.slope f‖^2 := by
      nlinarith [sq_nonneg (K-‖I.slope f‖)]
    linarith only [mul_le_mul_of_nonneg_left h5 hp,hs2,mul_le_mul_of_nonneg_right h1 (sq_nonneg K)]
  unfold F cost pen
  change I.val f (I.mean f,I.slope f) + I.L * energy (fun t => g t - I.slope f) I.a (I.a+I.l) ≤ _
  linarith only [hv,mul_le_mul_of_nonneg_left hd hp,mul_le_mul_of_nonneg_left h4 hl.le,
    mul_le_mul_of_nonneg_right hb (show 0 ≤ I.l*K^2 by positivity), show 0 ≤ I.l*K^2 by positivity]

lemma compare (hl : 0 < I.l) (hp : 0 ≤ I.L) (f g : ℝ → ℂ) :
    0 ≤ I.W f g ∧ I.W f g ≤ I.F f g ∧ 0 ≤ I.D f g ∧ I.D f g ≤ I.F f g := by
  have hc (p : ℂ × ℂ) : 0 ≤ I.cost f g p :=
    add_nonneg (I.nonneg hl hp f g p).1 (I.nonneg hl hp f g p).2
  have hb : BddBelow (Set.range (I.cost f g)) := by
    refine ⟨0, ?_⟩
    rintro _ ⟨p,rfl⟩
    exact hc p
  have hv := I.nonneg hl hp f g (I.mean f,I.slope f)
  exact ⟨le_ciInf hc, ciInf_le hb _, hv.2, le_add_of_nonneg_left hv.1⟩

lemma liftLower (hl : 0 < I.l) (hp : 0 ≤ I.L) (f g : ℝ → ℂ) (x : ℝ)
    (hx : ∀ c, x ≤ 1+I.pen g c) :
    x ≤ 1+I.W f g ∧ x ≤ 1+I.D f g ∧ x ≤ 1+I.F f g := by
  have hw : x-1 ≤ I.W f g := by
    apply le_ciInf
    intro p
    unfold cost
    linarith only [hx p.2,(I.nonneg hl hp f g p).1]
  exact ⟨by linarith,hx _,by linarith [(I.compare hl hp f g).2.1]⟩
end Block
end
end PaperIII

#print axioms PaperIII.Block.Fupper
#print axioms PaperIII.Block.compare
#print axioms PaperIII.Block.liftLower
