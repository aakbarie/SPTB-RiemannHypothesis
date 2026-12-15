import Main
open Filter Topology
namespace PaperIII.Example
noncomputable section
open scoped Classical

def A (z : ℂ) : ℂ := if z = 1 then 1 else 0
def lastCell (t : ℝ) : Block :=
  ⟨t-1/Real.log t,1/Real.log t,(1/Real.log t)^2⟩
def G (t : ℝ) : Grid := ⟨{lastCell t}, lastCell t, {1},t,1⟩

lemma windows : Windows A G Real.log := by
  have hlog : Tendsto (fun t : ℝ => Real.log t/t) atTop (𝓝 0) := by
    simpa using (isLittleO_log_rpow_atTop (by norm_num : (0:ℝ)<1)).tendsto_div_nhds_zero
  have h1 := (tendsto_const_nhds (x := (1:ℝ))).div_atTop
      (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
  have h2 := (tendsto_const_nhds (x := (3:ℝ))).div_atTop
      (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
  have ev := Real.tendsto_log_atTop.eventually (eventually_gt_atTop (1:ℝ))
  refine ⟨⟨1,by norm_num,?_⟩,Eventually.of_forall (fun _ => rfl),Real.tendsto_log_atTop,
    hlog,?_,?_,?_,?_,⟨1,by norm_num,?_⟩,?_⟩
  · intro w hw
    by_cases h : w = 1
    · simp [h]
    · simp [A,h] at hw
  · filter_upwards [ev] with t ht
    intro v
    by_cases h : v = 1
    · simp [G,A,h,show 0 ≤ Real.log t by linarith]
    · simp [G,A,h]
  · have hu := h2.add hlog
    rw [zero_add] at hu
    apply squeeze_zero' _ _ hu
    · filter_upwards [ev,eventually_gt_atTop (0:ℝ)] with t ht ht0
      simp only [G, Finset.card_singleton, Nat.cast_one,one_mul]
      exact div_nonneg (Real.log_nonneg (by linarith)) ht0.le
    · filter_upwards [ev,eventually_gt_atTop (0:ℝ)] with t ht ht0
      simp only [G, Finset.card_singleton, Nat.cast_one,one_mul]
      rw [← add_div]
      apply div_le_div_of_nonneg_right _ ht0.le
      linarith [Real.log_le_sub_one_of_pos (show 0 < 2+Real.log t+1 by linarith)]
  · simp [G]
  · have hz : Tendsto (fun t : ℝ => (1/Real.log t)/t) atTop (𝓝 0) := by
      apply squeeze_zero' _ _ h1
      · filter_upwards [ev,eventually_gt_atTop (0:ℝ)] with t ht ht0
        have : 0 < Real.log t := by linarith
        positivity
      · filter_upwards [ev,eventually_gt_atTop (0:ℝ)] with t ht ht0
        exact div_le_div_of_nonneg_right (one_div_le_one_div_of_le zero_lt_one ht.le |>.trans
          (by norm_num)) ht0.le
    have hx := (tendsto_const_nhds (x := (1:ℝ))).sub hz
    rw [sub_zero] at hx
    refine hx.congr' ?_
    filter_upwards [eventually_gt_atTop (0:ℝ)] with t ht
    change 1 - 1/Real.log t/t = (t-1/Real.log t)/t
    rw [sub_div, div_self ht.ne']
  · filter_upwards [ev] with t ht
    have hn : 0 < Real.log t := by linarith
    change 1 ≤ 1/Real.log t*Real.log t ∧ 1 ≤ (1/Real.log t)^2*(Real.log t)^2
    rw [← mul_pow,div_mul_cancel₀ _ hn.ne']
    norm_num
  · filter_upwards [ev,eventually_gt_atTop (1:ℝ)] with t ht ht0
    have hn : 0 < Real.log t := by linarith
    have hb : 1/Real.log t ≤ 1 := (div_le_iff₀ hn).mpr (by linarith)
    have hp : 0 < 1/Real.log t := by positivity
    simp [G,lastCell]
    rw [one_div] at hb
    exact ⟨hb.trans ht0.le,hn,hb.trans ht0.le,sq_nonneg _,inv_le_one_of_one_le₀ (one_le_pow₀ ht.le)⟩

lemma edge : positiveEdge A = 1 := by
  apply le_antisymm
  · apply csSup_le (show (heights A).Nonempty from ⟨0,Or.inl rfl⟩)
    intro x hx
    rcases hx with rfl|⟨w,hw,rfl⟩
    · norm_num
    · by_cases h : w = 1
      · simp [h]
      · simp [A,h] at hw
  · simpa using windows.edgeData.edge 1 (by simp [A])

theorem growingMode (j : Channel) :
    Tendsto (rate (fun t => (G t).read j A)) atTop (𝓝 2) := by
  have hs : Summable (fun z => ‖A z‖) := by
    apply summable_of_ne_finset_zero (s := {1})
    intro b hb
    simp at hb
    simp [A,hb]
  simpa [edge] using windows.mixedRate j hs
end
end PaperIII.Example
#print axioms PaperIII.Example.windows
#print axioms PaperIII.Example.edge
#print axioms PaperIII.Example.growingMode
