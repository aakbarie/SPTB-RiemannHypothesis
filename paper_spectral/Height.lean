import Average
import Mathlib.MeasureTheory.Function.L2Space
open MeasureTheory Filter Topology
open scoped Classical
namespace PaperIII
noncomputable section
def seg (T : ℝ) := volume.restrict (Set.Ioc (0:ℝ) T)
lemma normTwo {f : ℝ → ℂ} {μ : Measure ℝ} (h : MemLp f 2 μ) :
    ‖h.toLp f‖^2 = ∫ x, ‖f x‖^2 ∂μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  apply integral_congr_ae
  filter_upwards [h.coeFn_toLp] with x hx
  rw [real_inner_self_eq_norm_sq,hx]

lemma contTwo {f : ℝ → ℂ} (hf : Continuous f) {a b : ℝ} (hab : a ≤ b) :
    MemLp f 2 (volume.restrict (Set.Ioc a b)) :=
  (memLp_two_iff_integrable_sq_norm hf.aestronglyMeasurable).mpr
    ((intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mp
      ((hf.norm.pow 2).intervalIntegrable a b))

lemma eTwo {T : ℝ} (ht : 0 ≤ T) {f : ℝ → ℂ} (h : MemLp f 2 (seg T)) :
    ‖h.toLp f‖^2 = energy f 0 T := by
  rw [normTwo,energy,intervalIntegral.integral_of_le ht]; rfl

structure Cuts (A : ℂ → ℂ) (s : ℝ → Finset ℂ) : Prop where
  mem : ∀ Y w, w ∈ s Y ↔ A w ≠ 0 ∧ |w.im| ≤ Y

lemma Windows.cuts {A G X} (H : Windows A G X) : ∃ s, Cuts A s := by
  have h (Y : ℝ) : {w : ℂ | A w ≠ 0 ∧ |w.im| ≤ Y}.Finite := by
    obtain ⟨t,ht,hr⟩ := (H.retained.and (H.cutoff.eventually (eventually_ge_atTop Y))).exists
    apply (Set.Finite.insert (0:ℂ) (G t).modes.finite_toSet).subset
    intro v hv
    by_cases hz : v = 0
    · exact Or.inl hz
    · exact Or.inr ((ht v).mpr ⟨hz,hv.1,hv.2.trans hr⟩)
  exact ⟨fun Y => (h Y).toFinset,⟨fun Y w => (h Y).mem_toFinset⟩⟩

def partialLp (A : ℂ → ℂ) (s : ℝ → Finset ℂ) {T : ℝ} (ht : 0 ≤ T) (Y : ℝ) :
    Lp ℂ 2 (seg T) := (contTwo (continuous_field (s Y) A) ht).toLp _

lemma cutLimit {A b s} (B : Bins A b) (C : Cuts A s) {M d : ℝ} (hm : 0 ≤ M)
    (hd : 0 ≤ d) (hs : ∀ w, A w ≠ 0 → -M ≤ w.re ∧ w.re ≤ d)
    {T : ℝ} (ht : 0 ≤ T) :
    ∃ f, ∃ hf : MemLp f 2 (seg T), Tendsto (partialLp A s ht) atTop (𝓝 (hf.toLp f)) := by
  suffices hc : CauchySeq (partialLp A s ht) by
    obtain ⟨f,hf⟩ := cauchySeq_tendsto_of_complete hc
    exact ⟨f,Lp.memLp f,by rwa [Lp.toLp_coeFn]⟩
  apply Metric.cauchySeq_iff'.mpr
  intro ε he
  let K := row * factor M d T
  have hk : 0 ≤ K := mul_nonneg (tsum_nonneg kn) (by unfold factor; positivity)
  obtain ⟨u,hu⟩ := summable_iff_vanishing.mp B.sq
    (Set.Iio (ε^2/(K+1))) (gt_mem_nhds (by positivity))
  obtain ⟨Y,hY⟩ := (u.finite_toSet.image (fun i : ℤ => |(i:ℝ)|+1)).bddAbove
  refine ⟨Y,fun Z hz => ?_⟩
  have sub : s Y ⊆ s Z := by
    intro w hw
    rw [C.mem] at *
    exact ⟨hw.1,hw.2.trans hz⟩
  let r := s Z \ s Y
  have eq : field (s Z) A - field (s Y) A = field r A := by
    ext1 x
    simp only [field,Pi.sub_apply,r,Finset.sum_sdiff_eq_sub sub]
  have dis : Disjoint (r.image idx) u := by
    rw [Finset.disjoint_left]
    intro k hk hku
    obtain ⟨w,hw,rfl⟩ := Finset.mem_image.mp hk
    obtain ⟨h1,h2⟩ := Finset.mem_sdiff.mp hw
    apply h2
    refine (C.mem _ _).mpr ⟨((C.mem _ _).mp h1).1,?_⟩
    have hy : |(idx w:ℝ)|+1 ≤ Y := hY ⟨idx w,hku,rfl⟩
    unfold idx at hy
    rw [abs_le]
    constructor <;> linarith [Int.floor_le w.im,Int.lt_floor_add_one w.im,
      le_abs_self (⌊w.im⌋:ℝ),neg_le_abs (⌊w.im⌋:ℝ)]
  have ht' := finiteEnergy B hm hd ht r (r.image idx) (fun w hw => Finset.mem_image_of_mem _ hw)
    (fun w hw => hs w (((C.mem Z w).mp (Finset.mem_sdiff.mp hw).1).1))
  have small : (∑ i ∈ r.image idx, (b i)^2)*(K+1) < ε^2 :=
    (lt_div_iff₀ (by positivity)).mp (hu _ dis)
  have est : energy (field r A) 0 T < ε^2 := ht'.trans_lt (by
    change _ * K < _
    linarith [show 0 ≤ ∑ i ∈ r.image idx, (b i)^2 by positivity])
  rw [dist_eq_norm,partialLp,partialLp,← MemLp.toLp_sub]
  apply lt_of_pow_lt_pow_left₀ 2 he.le
  rw [eTwo ht,eq]
  exact est

end
end PaperIII

#print axioms PaperIII.normTwo
#print axioms PaperIII.contTwo
#print axioms PaperIII.eTwo
#print axioms PaperIII.Windows.cuts
#print axioms PaperIII.cutLimit
