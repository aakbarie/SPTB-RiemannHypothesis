import Kernel
open MeasureTheory intervalIntegral
open scoped ComplexConjugate
namespace PaperIII
noncomputable section
def J (z : ℂ) (a b : ℝ) := ∫ x in a..b, wave z x
lemma contW (z : ℂ) : Continuous (wave z) :=
  Complex.continuous_exp.comp (continuous_const.mul Complex.continuous_ofReal)
lemma primitive (z : ℂ) (a b : ℝ) : z * J z a b = wave z b - wave z a := by
  unfold J
  rw [← intervalIntegral.integral_const_mul]
  refine integral_eq_sub_of_hasDerivAt (f := wave z) (fun x _ => ?_)
    (((contW z).intervalIntegrable a b).const_mul z)
  simpa [wave,mul_comm] using (((hasDerivAt_id' x).ofReal_comp.const_mul z).cexp)

lemma boundJ (w v : ℂ) (a b C : ℝ) (hab : a ≤ b)
    (h : ∀ x ∈ Set.Icc a b, ‖wave (w+conj v) x‖ ≤ C) :
    (1+|((idx w-idx v:ℤ):ℝ)|)*‖J (w+conj v) a b‖ ≤ (2+2*(b-a))*C := by
  let z := w+conj v
  have hi : ‖J z a b‖ ≤ C*(b-a) := by
    have m := norm_integral_le_of_norm_le_const (a:=a) (b:=b) (f:=wave z) (C:=C) (by
      rw [Set.uIoc_of_le hab]
      exact fun x hx => h x ⟨hx.1.le,hx.2⟩)
    simpa [J,abs_of_nonneg (sub_nonneg.mpr hab),mul_comm] using m
  have h2 : ‖z‖*‖J z a b‖ ≤ 2*C := by
    rw [← norm_mul,primitive]
    exact (norm_sub_le _ _).trans (by linarith [h a ⟨le_rfl,hab⟩,h b ⟨hab,le_rfl⟩])
  have h3 : |((idx w-idx v:ℤ):ℝ)| ≤ ‖z‖ + 1 := by
    have hm := abs_le.mp (Complex.abs_im_le_norm z)
    rw [show z.im = w.im - v.im by simp [z,sub_eq_add_neg]] at hm
    unfold idx
    rw [Int.cast_sub,abs_le]
    constructor <;> linarith [Int.floor_le w.im,Int.floor_le v.im,
      Int.lt_floor_add_one w.im,Int.lt_floor_add_one v.im]
  linarith [mul_le_mul_of_nonneg_right h3 (norm_nonneg (J z a b))]

def pairSum (s : Finset ℂ) (A : ℂ → ℂ) (p : ℂ → ℂ) :=
  ∑ w ∈ s, ∑ v ∈ s, A w * conj (A v) * p (w+conj v)
lemma expand (s : Finset ℂ) (A : ℂ → ℂ) (x : ℝ) :
    ((‖field s A x‖^2:ℝ):ℂ) = pairSum s A (fun z => wave z x) := by
  rw [Complex.sq_norm, ← Complex.mul_conj]
  unfold field pairSum
  rw [map_sum,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro w _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro v _
  simp [wave,← Complex.exp_conj,add_mul,Complex.exp_add]
  ring

lemma pairsInt (s : Finset ℂ) (A p : ℂ → ℂ) (a b : ℝ) :
    (∫ x in a..b, pairSum s A (fun z => p z * wave z x)) =
      pairSum s A (fun z => p z * J z a b) := by
  have h (w v : ℂ) : Continuous fun x =>
      A w * conj (A v) * (p (w+conj v) * wave (w+conj v) x) :=
    continuous_const.mul (continuous_const.mul (contW _))
  unfold pairSum
  rw [intervalIntegral.integral_finset_sum (fun w _ =>
    (continuous_finset_sum s (fun v _ => h w v)).intervalIntegrable a b)]
  apply Finset.sum_congr rfl
  intro w _
  rw [intervalIntegral.integral_finset_sum (fun v _ => (h w v).intervalIntegrable a b)]
  simp only [intervalIntegral.integral_const_mul,J]


lemma average (s : Finset ℂ) (A : ℂ → ℂ) (T : ℝ) (ht : 0 ≤ T) :
    energy (field s A) 0 T ≤ ‖pairSum s A (fun z => J z 0 (T+1)*J z (-1) 0)‖ := by
  let f := field s A
  let g := fun x => energy f (0+x) (T+1+x)
  let p := fun z => J z 0 (T+1)
  have eq (x : ℝ) : (g x:ℂ) = pairSum s A (fun z => p z * wave z x) := by
    unfold g energy f
    rw [← integral_comp_add_right (fun t => ‖field s A t‖^2) x,← intervalIntegral.integral_ofReal]
    have hw (z : ℂ) (t : ℝ) : wave z (t+x) = wave z x * wave z t := by
      simp [wave,mul_add,Complex.exp_add,mul_comm]
    simp_rw [expand,hw]
    rw [pairsInt]
    simp only [p,mul_comm (wave _ x)]
  have cg : Continuous g := by
    have hc : Continuous fun x => (g x:ℂ) := by
      simp_rw [eq,pairSum]
      exact continuous_finset_sum _ (fun _ _ => continuous_finset_sum _ (fun _ _ =>
        continuous_const.mul (continuous_const.mul (contW _))))
    exact Complex.continuous_re.comp hc
  have hl (x : ℝ) (hx : x ∈ Set.Icc (-1:ℝ) 0) : energy f 0 T ≤ g x := by
    exact integral_mono_interval (by linarith [hx.2] : 0+x ≤ 0) ht
      (by linarith [hx.1] : T ≤ T+1+x) (Filter.Eventually.of_forall fun _ => sq_nonneg _)
      (((continuous_field s A).norm.pow 2).intervalIntegrable _ _)
  have le := integral_mono_on (by norm_num : (-1:ℝ) ≤ 0)
    (intervalIntegrable_const (μ:=volume) (c:=energy f 0 T)) (cg.intervalIntegrable _ _) hl
  rw [intervalIntegral.integral_const,smul_eq_mul] at le
  norm_num at le
  have e : ((∫ x in (-1:ℝ)..0, g x):ℂ) =
      pairSum s A (fun z => p z*J z (-1) 0) := by
    simp_rw [eq]
    exact pairsInt s A p _ _
  rw [← e,intervalIntegral.integral_ofReal,Complex.norm_real,Real.norm_eq_abs]
  exact le.trans (le_abs_self _)

def factor (M d T : ℝ) := 4*Real.exp (2*M)*((2+2*(T+1))*Real.exp (2*d*(T+1)))
lemma pairBound (M d T : ℝ) (hm : 0 ≤ M) (hd : 0 ≤ d) (ht : 0 ≤ T)
    (w v : ℂ) (h1 : -M ≤ w.re) (h2 : -M ≤ v.re) (h3 : w.re ≤ d) (h4 : v.re ≤ d) :
    ‖J (w+conj v) 0 (T+1)*J (w+conj v) (-1) 0‖ ≤ factor M d T * ker (idx w-idx v) := by
  have a := boundJ w v (-1) 0 (Real.exp (2*M)) (by norm_num) (by
    intro x hx
    simp only [wave,Complex.norm_exp,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,
      mul_zero,sub_zero,Complex.add_re,Complex.conj_re,Real.exp_le_exp]
    nlinarith [hx.1,hx.2])
  have b := boundJ w v 0 (T+1) (Real.exp (2*d*(T+1))) (by linarith) (by
    intro x hx
    simp only [wave,Complex.norm_exp,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,
      mul_zero,sub_zero,Complex.add_re,Complex.conj_re,Real.exp_le_exp]
    nlinarith [hx.1,hx.2])
  rw [norm_mul,ker,← mul_div_assoc,mul_one,le_div_iff₀ (by positivity)]
  unfold factor
  linarith only [mul_le_mul a b (by positivity) (by positivity)]


structure Bins (A : ℂ → ℂ) (b : ℤ → ℝ) : Prop where
  dom : ∀ s i, mass A s i ≤ b i
  sq : Summable (fun i => (b i)^2)

lemma localEnergy {A : ℂ → ℂ} {b : ℤ → ℝ} {M d T : ℝ} (hm : 0 ≤ M) (hd : 0 ≤ d)
    (ht : 0 ≤ T) (s : Finset ℂ) (u : Finset ℤ) (hu : ∀ w ∈ s, idx w ∈ u)
    (hs : ∀ w ∈ s, -M ≤ w.re ∧ w.re ≤ d) (dom : ∀ i, mass A s i ≤ b i) :
    energy (field s A) 0 T ≤ (∑ i ∈ u, (b i)^2)*(row*factor M d T) := by
  have hf : 0 ≤ factor M d T := by unfold factor; positivity
  have hr : 0 ≤ row := tsum_nonneg kn
  refine (average s A T ht).trans ?_
  have h := (grouped A s u hu).trans (mul_le_mul_of_nonneg_right
    (Finset.sum_le_sum (s:=u) (fun i _ => pow_le_pow_left₀
      (by unfold mass; positivity) (dom i) 2)) hr)
  rw [← mul_assoc]
  refine le_trans ?_ (mul_le_mul_of_nonneg_right h hf)
  unfold pairSum
  rw [Finset.sum_mul]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum (fun w hw => ?_))
  rw [Finset.sum_mul]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum (fun v hv => ?_))
  rw [norm_mul,norm_mul,RCLike.norm_conj, mul_assoc (‖A w‖ * ‖A v‖),mul_comm (ker _)]
  exact mul_le_mul_of_nonneg_left (pairBound M d T hm hd ht w v (hs w hw).1
    (hs v hv).1 (hs w hw).2 (hs v hv).2) (by positivity)


lemma finiteEnergy {A b} (B : Bins A b) {M d T : ℝ} (hm : 0 ≤ M) (hd : 0 ≤ d)
    (ht : 0 ≤ T) (s : Finset ℂ) (u : Finset ℤ) (hu : ∀ w ∈ s, idx w ∈ u)
    (hs : ∀ w ∈ s, -M ≤ w.re ∧ w.re ≤ d) :
    energy (field s A) 0 T ≤ (∑ i ∈ u, (b i)^2)*(row*factor M d T) :=
  localEnergy hm hd ht s u hu hs (B.dom s)

end
end PaperIII

#print axioms PaperIII.contW
#print axioms PaperIII.primitive
#print axioms PaperIII.boundJ
#print axioms PaperIII.expand
#print axioms PaperIII.pairsInt
#print axioms PaperIII.average
#print axioms PaperIII.pairBound
#print axioms PaperIII.localEnergy
#print axioms PaperIII.finiteEnergy
