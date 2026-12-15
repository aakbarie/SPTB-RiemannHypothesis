import LocalField
open MeasureTheory intervalIntegral
namespace PaperIII
noncomputable section
namespace Block
variable (I : Block)
def cellSet := Set.Ioc I.a (I.a+I.l)
def E (f : ℝ → ℂ) := energy f I.a (I.a+I.l)
def Two (f : ℝ → ℂ) := MemLp f 2 (volume.restrict I.cellSet)
lemma normE {f} (hl : 0 < I.l) (hf : I.Two f) :
    ‖MemLp.toLp f hf‖^2 = I.E f := by
  rw [normTwo,E,energy,intervalIntegral.integral_of_le (by linarith)]; rfl
lemma diffE {f g} (hl : 0 < I.l) (hf : I.Two f) (hg : I.Two g) :
    I.E (fun x => f x - g x) ≤ 2*I.E f + 2*I.E g := by
  change I.E (f-g) ≤ _
  rw [← I.normE hl (MemLp.sub hf hg),MemLp.toLp_sub,← I.normE hl hf,← I.normE hl hg]
  generalize MemLp.toLp f hf = x
  generalize MemLp.toLp g hg = y
  nlinarith [pow_le_pow_left₀ (norm_nonneg _) (norm_sub_le x y) 2,sq_nonneg (‖x‖-‖y‖)]

lemma fitTwo (hl : 0 < I.l) (f : ℝ → ℂ) (hf : I.Two f) :
    ∃ K : ℝ, 0 ≤ K ∧ I.l*K^2 ≤ I.E f ∧ ‖I.mean f‖ ≤ K ∧ ‖I.slope f‖*I.l ≤ 12*K := by
  have hab : I.a ≤ I.a+I.l := by linarith
  have hi : IntervalIntegrable (fun x => ‖f x‖) volume I.a (I.a+I.l) := by
    apply (intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mpr
    exact (MemLp.integrable (by norm_num : (1:ENNReal) ≤ 2)
      (show MemLp f 2 (volume.restrict (Set.Ioc I.a (I.a+I.l))) from hf)).norm
  have hi2 : IntervalIntegrable (fun x => ‖f x‖^2) volume I.a (I.a+I.l) :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mpr
      ((memLp_two_iff_integrable_sq_norm (MemLp.aestronglyMeasurable hf)).mp hf)
  let m := ∫ x in I.a..I.a+I.l, ‖f x‖
  have hm : 0 ≤ m := intervalIntegral.integral_nonneg hab fun _ _ => norm_nonneg _
  let K := m/I.l
  have eq : m = K*I.l := (div_mul_cancel₀ m hl.ne').symm
  have hK : 0 ≤ K := div_nonneg hm hl.le
  refine ⟨K,hK,?_,?_,?_⟩
  · have h := integral_mono_on hab ((hi.const_mul (2*K)).sub
      (intervalIntegrable_const (c:=K^2))) hi2 (fun x _ => by
        change 2*K*‖f x‖ - K^2 ≤ ‖f x‖^2
        nlinarith [sq_nonneg (‖f x‖-K)])
    rw [intervalIntegral.integral_sub (hi.const_mul _) intervalIntegrable_const,
      intervalIntegral.integral_const_mul,intervalIntegral.integral_const,
      smul_eq_mul,add_sub_cancel_left] at h
    change 2*K*m - I.l*K^2 ≤ I.E f at h
    rw [eq] at h
    linarith
  · unfold mean
    rw [norm_div,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hl,div_le_iff₀ hl,← eq]
    exact intervalIntegral.norm_integral_le_integral_norm hab
  · have H : ‖I.mom f‖ ≤ I.l*m := by
      refine (intervalIntegral.norm_integral_le_of_norm_le (f:=fun x => (I.cent x:ℂ)*f x)
        ?_ (hi.const_mul I.l)).trans ?_
      · rw [Set.uIoc_of_le hab]
        filter_upwards [ae_restrict_mem measurableSet_Ioc] with x hx
        rw [norm_mul]
        exact mul_le_mul_of_nonneg_right (I.centerBound ⟨hx.1.le,hx.2⟩) (norm_nonneg _)
      · rw [intervalIntegral.integral_const_mul,abs_of_nonneg (mul_nonneg hl.le hm)]
    rw [eq] at H
    unfold slope
    rw [norm_div,norm_mul,norm_pow,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hl]
    norm_num
    rw [div_mul_eq_mul_div,div_le_iff₀ (by positivity : 0 < I.l^3)]
    linarith [mul_le_mul_of_nonneg_right H hl.le]


lemma costTwo {f g} (hl : 0 < I.l) (hf : I.Two f) (hg : I.Two g)
    {B P : ℝ} (hb : 1 ≤ B) (hp : 0 ≤ I.L) (h1 : I.L ≤ P) (h2 : I.L ≤ B*I.l^2) :
    I.F f g ≤ 628*B*I.E f + 2*P*I.E g := by
  obtain ⟨K,hk,hE,hm,hs⟩ := I.fitTwo hl f hf
  let p := fun t => I.mean f + I.slope f*(I.cent t:ℂ)
  have hc : Continuous p := continuous_const.add (continuous_const.mul
    (Complex.continuous_ofReal.comp (continuous_id.sub continuous_const)))
  have hab : I.a ≤ I.a+I.l := by linarith
  have hv : I.E p ≤ I.l*(13*K)^2 := by
    apply I.energyBound hl hc
    intro t ht
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul]
    linarith [mul_le_mul_of_nonneg_left (I.centerBound ht) (norm_nonneg (I.slope f))]
  have hd : I.E (fun _ => I.slope f) ≤ I.l*‖I.slope f‖^2 :=
    I.energyBound hl continuous_const _ (fun _ _ => le_rfl)
  have h3 := pow_le_pow_left₀ (by positivity) hs 2
  have h4 : I.L*‖I.slope f‖^2 ≤ B*(12*K)^2 := by
    rw [mul_pow,mul_comm (‖I.slope f‖^2)] at h3
    exact (mul_le_mul_of_nonneg_right h2 (sq_nonneg _)).trans
      (by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left h3 (by linarith))
  have nn : 0 ≤ I.E g := by rw [← I.normE hl hg]; positivity
  have nf : 0 ≤ I.E f := le_trans (by positivity) hE
  have hval := I.diffE hl hf (contTwo hc hab)
  have hpen := I.diffE hl hg (contTwo (continuous_const (y:=I.slope f)) hab)
  change I.E (fun x => f x - p x) + I.L * I.E (fun x => g x - I.slope f) ≤ _
  linarith only [hval,hv,hE,mul_le_mul_of_nonneg_left hpen hp,
    mul_le_mul_of_nonneg_left hd hp,mul_le_mul_of_nonneg_left h4 hl.le,
    mul_le_mul_of_nonneg_right h1 nn,mul_le_mul_of_nonneg_right hb nf,
    mul_le_mul_of_nonneg_left hE (show 0 ≤ B by linarith)]
end Block

def Grid.Separated (G : Grid) :=
  (G.blocks : Set Block).Pairwise (fun i j => Disjoint i.cellSet j.cellSet)
namespace Grid
variable {G : Grid} {t : ℝ} {f : ℝ → ℂ}
lemma onCell (h : G.Regular t) (hf : MemLp f 2 (seg t)) (I : Block) (hi : I ∈ G.blocks) :
    I.Two f := by
  obtain ⟨_,h0,h1,_⟩ := h.cell I hi
  exact hf.mono_measure (Measure.restrict_mono (Set.Ioc_subset_Ioc h0 h1) le_rfl)

lemma pack (h : G.Regular t) (sep : G.Separated) (ht : 0 ≤ t) (hf : MemLp f 2 (seg t)) :
    ∑ I ∈ G.blocks, I.E f ≤ energy f 0 t := by
  have hi : IntegrableOn (fun x => ‖f x‖^2) (Set.Ioc 0 t) volume := (memLp_two_iff_integrable_sq_norm hf.1).mp hf
  have sub (I : Block) (hI : I ∈ G.blocks) : I.cellSet ⊆ Set.Ioc 0 t :=
    Set.Ioc_subset_Ioc (h.cell I hI).2.1 (h.cell I hI).2.2.1
  rw [energy,intervalIntegral.integral_of_le ht]
  have u : (⋃ I ∈ G.blocks, I.cellSet) ⊆ Set.Ioc 0 t :=
    Set.iUnion₂_subset sub
  have eq : ∑ I ∈ G.blocks, I.E f =
      ∑ I ∈ G.blocks, ∫ x in I.cellSet, ‖f x‖^2 := by
    apply Finset.sum_congr rfl
    intro I hI
    unfold Block.E energy Block.cellSet
    exact intervalIntegral.integral_of_le (le_add_of_nonneg_right (h.cell I hI).1.le)
  have eq2 := integral_finset_biUnion (μ:=volume) (f:=fun x => ‖f x‖^2) G.blocks
    (s:=Block.cellSet) (fun _ _ => measurableSet_Ioc) sep
    (fun i hi' => hi.mono_set (sub i hi'))
  rw [eq,← eq2]
  exact setIntegral_mono_set hi (Filter.Eventually.of_forall fun _ => sq_nonneg _)
    (Filter.Eventually.of_forall (fun _ hx => u hx))

end Grid
end
end PaperIII

#print axioms PaperIII.Block.normE
#print axioms PaperIII.Block.diffE
#print axioms PaperIII.Block.fitTwo
#print axioms PaperIII.Block.costTwo
#print axioms PaperIII.Grid.onCell
#print axioms PaperIII.Grid.pack
