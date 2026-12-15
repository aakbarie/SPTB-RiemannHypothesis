import Counting
namespace PaperIII
open Filter Topology
noncomputable section

/- The exponent 0 contributes nothing to the derivative and is dropped.
A retained constant in the value field is allowed in the mixed theorem. -/
structure Windows (A : ℂ → ℂ) (G : ℝ → Grid) (X : ℝ → ℝ) : Prop where
  strip : ∃ M : ℝ, 0 ≤ M ∧ ∀ w, A w ≠ 0 → |w.re| ≤ M
  radius : ∀ᶠ t in atTop, (G t).R = t
  cutoff : Tendsto X atTop atTop
  slow : Tendsto (fun t => X t/t) atTop (𝓝 0)
  retained : ∀ᶠ t in atTop, ∀ v : ℂ, v ∈ (G t).modes ↔
    v ≠ 0 ∧ A v ≠ 0 ∧ |v.im| ≤ X t
  count : Tendsto (fun t => ((G t).modes.card:ℝ) *
    Real.log (2+X t+((G t).modes.card:ℝ))/t) atTop (𝓝 0)
  ratio : Tendsto (fun t => Real.log (G t).B/t) atTop (𝓝 0)
  late : Tendsto (fun t => (G t).late.a/t) atTop (𝓝 1)
  size : ∃ c : ℝ, 0 < c ∧ ∀ᶠ t in atTop,
    c ≤ (G t).late.l * Real.log t ∧ c ≤ (G t).late.L * (Real.log t)^2
  layout : ∀ᶠ t in atTop, 1 ≤ (G t).B ∧ (G t).late ∈ (G t).blocks ∧
    (∑ I ∈ (G t).blocks, I.l) ≤ t ∧
    ∀ I ∈ (G t).blocks, 0 < I.l ∧ 0 ≤ I.a ∧ I.a+I.l ≤ t ∧
      0 ≤ I.L ∧ I.L ≤ (G t).B ∧ I.L ≤ (G t).B*I.l^2

theorem Windows.schedule {A G X} (H : Windows A G X) : Schedule A G := by
  have hc := countBudget (fun t => ((G t).modes.card:ℝ)) X
    (Eventually.of_forall (fun t => Nat.cast_nonneg _))
    (H.cutoff.eventually (eventually_ge_atTop 0)) H.count
  have hcost : Tendsto (fun t => (((G t).modes.card:ℝ)+1)*(1+Real.log (G t).R)/t)
      atTop (𝓝 0) := by
    refine hc.congr' ?_
    filter_upwards [H.radius] with t ht
    rw [ht]
  refine ⟨?_,H.late,hcost,H.ratio,?_,?_⟩
  · obtain ⟨M,hm,hstrip⟩ := H.strip
    obtain ⟨c,hc0,hsize⟩ := H.size
    have hx := ((tendsto_const_nhds (x := M)).div_atTop
      (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)).add H.slow
    rw [zero_add] at hx
    have hl : Tendsto (fun t : ℝ => Real.log t/t) atTop (𝓝 0) := by
      simpa using (isLittleO_log_rpow_atTop (by norm_num : (0:ℝ)<1)).tendsto_div_nhds_zero
    have hl2 : Tendsto (fun t : ℝ => (Real.log t)^2/t) atTop (𝓝 0) := by
      simpa using (isLittleO_log_rpow_rpow_atTop (↑(2:ℕ)) (by norm_num : (0:ℝ)<1)).tendsto_div_nhds_zero
    filter_upwards [H.radius,H.layout,H.retained,hsize,eventually_gt_atTop (1:ℝ),
      hc.eventually (gt_mem_nhds zero_lt_one),hx.eventually (gt_mem_nhds (by norm_num : (0:ℝ)<1/8)),
      hl.eventually (gt_mem_nhds (half_pos hc0)),hl2.eventually (gt_mem_nhds hc0)]
      with t hr hg hs hw ht hn hx' h1 h2
    have ht0 : 0 < t := by linarith
    have htlog := Real.log_pos ht
    change M/t+X t/t < 1/8 at hx'
    change (((G t).modes.card:ℝ)+1)*(1+Real.log t)/t < 1 at hn
    change Real.log t/t < c/2 at h1
    change (Real.log t)^2/t < c at h2
    rw [← add_div,div_lt_iff₀ ht0] at hx'
    rw [div_lt_iff₀ ht0] at hn h1 h2
    refine ⟨by rw [hr]; exact ht.le,hr.ge,hg.1,?_,?_,?_,hg.2.2.1,hg.2.2.2,hg.2.1,?_,?_⟩
    · rw [hr]
      nlinarith [Nat.cast_nonneg (α := ℝ) (G t).modes.card]
    · intro v hv
      rw [hr]
      have hv' := (hs v).mp hv
      linarith only [hx',Complex.norm_le_abs_re_add_abs_im v,hstrip v hv'.2.1,hv'.2.2]
    · exact fun h => ((hs 0).mp h).1 rfl
    · rw [hr, div_le_iff₀ ht0]
      apply le_of_mul_le_mul_right _ htlog
      linarith only [h1,mul_le_mul_of_nonneg_right hw.1 ht0.le]
    · rw [hr, div_le_iff₀ ht0]
      apply le_of_mul_le_mul_right _ (sq_pos_of_pos htlog)
      linarith only [h2,mul_le_mul_of_nonneg_right hw.2 ht0.le]
  · filter_upwards [H.retained] with t ht
    exact fun w hw => ((ht w).mp hw).2.1
  · intro w hw hp
    filter_upwards [H.retained,H.cutoff.eventually (eventually_ge_atTop |w.im|)] with t ht h
    exact (ht w).mpr ⟨by intro hz; simp [hz] at hp,hw,h⟩
end
end PaperIII
#print axioms PaperIII.Windows.schedule
