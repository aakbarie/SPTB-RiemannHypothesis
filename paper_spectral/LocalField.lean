import Height
open MeasureTheory Filter Topology
open scoped Classical
namespace PaperIII
noncomputable section
variable {A : ℂ → ℂ} {s : ℝ → Finset ℂ} {f : ℝ → ℂ} {T U : ℝ}

def LocalLimit (A : ℂ → ℂ) (s : ℝ → Finset ℂ) (f : ℝ → ℂ) :=
  ∀ T : ℝ, ∀ ht : 0 ≤ T, ∃ hf : MemLp f 2 (seg T),
    Tendsto (partialLp A s ht) atTop (𝓝 (hf.toLp f))

lemma segLe (h : T ≤ U) : seg T ≤ seg U :=
  Measure.restrict_mono (Set.Ioc_subset_Ioc le_rfl h) le_rfl

lemma restrictLimit (ht : 0 ≤ T) (hu : 0 ≤ U) (h : T ≤ U) (hf : MemLp f 2 (seg U))
    (hc : Tendsto (partialLp A s hu) atTop (𝓝 (hf.toLp f))) :
    Tendsto (partialLp A s ht) atTop (𝓝 ((hf.mono_measure (segLe h)).toLp f)) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  filter_upwards [Metric.tendsto_nhds.mp hc ε he] with Y hy
  refine lt_of_le_of_lt ?_ hy
  rw [dist_eq_norm,dist_eq_norm,partialLp,partialLp,← MemLp.toLp_sub,← MemLp.toLp_sub,
    Lp.norm_toLp,Lp.norm_toLp]
  exact ENNReal.toReal_mono (((contTwo (continuous_field (s Y) A) hu).sub hf).2.ne)
    (eLpNorm_mono_measure _ (segLe h))

lemma glue (hc : ∀ n : ℕ, ∃ g, ∃ hg : MemLp g 2 (seg n),
    Tendsto (partialLp A s (Nat.cast_nonneg n)) atTop (𝓝 (hg.toLp g))) :
    ∃ f, LocalLimit A s f := by
  choose g hg h using hc
  have agree (n m : ℕ) (hn : n ≤ m) : ∀ᵐ x : ℝ, x ∈ Set.Ioc 0 (n:ℝ) → g n x = g m x := by
    rw [← ae_restrict_iff' measurableSet_Ioc]
    have hnm : (n:ℝ) ≤ m := by exact_mod_cast hn
    exact ((hg n).toLp_eq_toLp_iff ((hg m).mono_measure (segLe hnm))).mp
      (tendsto_nhds_unique (h n) (restrictLimit _ _ hnm (hg m) (h m)))
  let F := fun x : ℝ => g ⌈x⌉₊ x
  refine ⟨F,fun T ht => ?_⟩
  let m := ⌈T⌉₊
  have htm : T ≤ (m:ℝ) := Nat.le_ceil T
  have hx : F =ᵐ[seg T] g m := by
    unfold seg
    rw [Filter.EventuallyEq,ae_restrict_iff' measurableSet_Ioc]
    have hall : ∀ᵐ x : ℝ, ∀ n : ℕ, n ≤ m → x ∈ Set.Ioc 0 (n:ℝ) → g n x = g m x := by
      refine ae_all_iff.mpr (fun n => ?_)
      by_cases hn : n ≤ m
      · exact (agree n m hn).mono fun _ hh _ => hh
      · exact Eventually.of_forall fun _ hnm => (hn hnm).elim
    filter_upwards [hall] with x h' hx
    exact h' _ (Nat.ceil_mono hx.2) ⟨hx.1,Nat.le_ceil x⟩
  have hm := (hg m).mono_measure (segLe htm)
  refine ⟨hm.ae_eq hx.symm,?_⟩
  rw [MemLp.toLp_congr _ hm hx]
  exact restrictLimit _ _ htm (hg m) (h m)

lemma existsField {b} (B : Bins A b) (C : Cuts A s) {M d : ℝ} (hm : 0 ≤ M)
    (hd : 0 ≤ d) (hs : ∀ w, A w ≠ 0 → -M ≤ w.re ∧ w.re ≤ d) :
    ∃ f, LocalLimit A s f :=
  glue fun n => cutLimit B C hm hd hs (Nat.cast_nonneg n)

def totalSq (b : ℤ → ℝ) := ∑' i, (b i)^2
lemma fieldEnergy {b} (B : Bins A b) (C : Cuts A s) (L : LocalLimit A s f)
    {M d : ℝ} (hm : 0 ≤ M) (hd : 0 ≤ d)
    (hs : ∀ w, A w ≠ 0 → -M ≤ w.re ∧ w.re ≤ d) (ht : 0 ≤ T) :
    energy f 0 T ≤ totalSq b * (row*factor M d T) := by
  obtain ⟨hf,h⟩ := L T ht
  rw [← eTwo ht hf]
  apply le_of_tendsto (h.norm.pow 2)
  refine Eventually.of_forall (fun Y => ?_)
  unfold partialLp
  rw [eTwo ht]
  refine (finiteEnergy B hm hd ht (s Y) ((s Y).image idx)
    (fun w hw => Finset.mem_image_of_mem _ hw) (fun w hw => hs w ((C.mem Y w).mp hw).1)).trans ?_
  exact mul_le_mul_of_nonneg_right (B.sq.sum_le_tsum _ (fun _ _ => sq_nonneg _))
    (mul_nonneg (tsum_nonneg kn) (by unfold factor; positivity))

end
end PaperIII

#print axioms PaperIII.segLe
#print axioms PaperIII.restrictLimit
#print axioms PaperIII.glue
#print axioms PaperIII.existsField
#print axioms PaperIII.fieldEnergy
