import Grid
namespace PaperIII
noncomputable section
open Filter Topology
open scoped Classical

structure Spectrum (A : ℂ → ℂ) (d : ℝ) : Prop where
  absSum : Summable fun w => ‖A w‖
  strip : ∃ M : ℝ, 0 ≤ M ∧ ∀ w, A w ≠ 0 → |w.re| ≤ M
  finite : ∀ r : ℝ, {v : ℂ | A v ≠ 0 ∧ ‖v‖ ≤ r}.Finite
  nn : 0 ≤ d
  edge : ∀ w, A w ≠ 0 → w.re ≤ d
  approx : ∀ ε : ℝ, 0 < ε → d < ε ∨ ∃ w, A w ≠ 0 ∧ 0 < w.re ∧ d-ε < w.re

structure Schedule (A : ℂ →  ℂ) (G : ℝ → Grid) : Prop where
  regular : ∀ᶠ t in atTop, (G t).Regular t
  late : Tendsto (fun t => (G t).late.a/t) atTop (𝓝 1)
  cost : Tendsto (fun t => (((G t).modes.card:ℝ)+1)*(1+Real.log (G t).R)/t) atTop (𝓝 0)
  ratio : Tendsto (fun t => Real.log (G t).B/t) atTop (𝓝 0)
  support : ∀ᶠ t in atTop, ∀ w ∈ (G t).modes, A w ≠ 0
  retained : ∀ w : ℂ, A w ≠ 0 → 0 < w.re → ∀ᶠ t in atTop, w ∈ (G t).modes

theorem fixedGap {A : ℂ → ℂ} {d : ℝ} (S : Spectrum A d) (w : ℂ) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ v : ℂ, (v = 0 ∨ A v ≠ 0) → v ≠ w → δ ≤ ‖w-v‖ := by
  let s := (insert 0 (S.finite (‖w‖+1)).toFinset).erase w
  have good : ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1 ∧ ∀ v ∈ s, δ ≤ ‖w-v‖ := by
    by_cases h : s.Nonempty
    · obtain ⟨v,hv,hm⟩ := Finset.exists_min_image s (fun y => ‖w-y‖) h
      have hn : w ≠ v := (Finset.mem_erase.mp hv).1.symm
      exact ⟨min 1 ‖w-v‖,lt_min (by norm_num) (norm_pos_iff.mpr (sub_ne_zero.mpr hn)),
        min_le_left _ _,fun y hy => (min_le_right _ _).trans (hm y hy)⟩
    · exact ⟨1,by norm_num,le_rfl,fun v hv => False.elim (h ⟨v,hv⟩)⟩
  obtain ⟨δ,hd,h1,hm⟩ := good
  refine ⟨δ,hd,?_⟩
  intro v hv hn
  by_cases hx : 1 ≤ ‖w-v‖
  · exact h1.trans hx
  apply hm
  apply Finset.mem_erase.mpr
  refine ⟨hn,Finset.mem_insert.mpr ?_⟩
  rcases hv with hv|hv
  · exact Or.inl hv
  right
  rw [Set.Finite.mem_toFinset]
  have h := norm_sub_norm_le v w
  rw [norm_sub_rev] at h
  exact ⟨hv,by linarith⟩

theorem upperExp {A : ℂ → ℂ} {d : ℝ} (S : Spectrum A d) {G : ℝ → Grid}
    (H : Schedule A G) (j : Channel) :
    ∃ B : ℝ → ℝ, Tendsto (fun t => B t/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, 1+(G t).read j A ≤ Real.exp (2*d*t+B t) := by
  have hR : Tendsto (fun t => Real.log (G t).R/t) atTop (𝓝 0) := by
    apply squeeze_zero' _ _ H.cost
    · filter_upwards [H.regular,eventually_gt_atTop (0:ℝ)] with t ht h
      exact div_nonneg (Real.log_nonneg ht.scale) h.le
    · filter_upwards [H.regular,eventually_gt_atTop (0:ℝ)] with t ht h
      apply div_le_div_of_nonneg_right _ h.le
      nlinarith [Real.log_nonneg ht.scale,Nat.cast_nonneg (α := ℝ) (G t).modes.card]
  refine ⟨fun t => Real.log 501 + Real.log (G t).B + 5*Real.log (G t).R,?_,?_⟩
  · have h0 := (tendsto_const_nhds (x := Real.log 501)).div_atTop
      (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
    have hh := (h0.add H.ratio).add (hR.const_mul 5)
    simp only [add_zero,mul_zero] at hh
    exact hh.congr (fun t => by ring)
  · obtain ⟨M,hM,hh⟩ := S.strip
    have hf := signalCont A M hM hh S.absSum
    filter_upwards [H.regular,eventually_ge_atTop (0:ℝ),eventually_ge_atTop (∑' w, ‖A w‖)] with t ht ht0 hA
    have h := (G t).upper ht j A hf d S.nn S.absSum S.edge (hA.trans ht.horizon)
    have hr := ht.scale
    have hb := ht.amp
    have he : 1 ≤ Real.exp (d*t) := Real.one_le_exp (mul_nonneg S.nn ht0)
    have hx : 1 ≤ (G t).B * (G t).R^5 * (Real.exp (d*t))^2 :=
      one_le_mul_of_one_le_of_one_le (one_le_mul_of_one_le_of_one_le hb (one_le_pow₀ hr)) (one_le_pow₀ he)
    rw [Real.exp_add, Real.exp_add, Real.exp_add, Real.exp_log (by norm_num : (0:ℝ)<501),
      Real.exp_log (by linarith : 0 < (G t).B), show 5*Real.log (G t).R = ↑(5:ℕ)*Real.log (G t).R by norm_num,
      Real.exp_nat_mul,Real.exp_log (by linarith : 0 < (G t).R),
      show 2*d*t=d*t+d*t by ring, Real.exp_add]
    linarith only [h,hx]
end
end PaperIII

namespace PaperIII
open Filter Topology
theorem fullRateAbs {A : ℂ → ℂ} {d : ℝ} (S : Spectrum A d) {G : ℝ → Grid}
    (H : Schedule A G) (j : Channel) :
    Tendsto (rate (fun t => (G t).read j A)) atTop (𝓝 (2*d)) := by
  let U : Set ℝ := {u | u = 0 ∨ ∃ w : ℂ, A w ≠ 0 ∧ 0 < w.re ∧ u = w.re}
  have nn : ∀ᶠ t in atTop, 0 ≤ (G t).read j A :=
    H.regular.mono (fun t ht => (G t).nonneg ht j A)
  refine growthFromCells _ d U ?_ (upperExp S H j) ?_ nn
  · intro ε he
    rcases S.approx ε he with hd|⟨w,hw,hp,hm⟩
    · exact ⟨0, Or.inl rfl,by linarith⟩
    · exact ⟨w.re, Or.inr ⟨w,hw,hp,rfl⟩,hm⟩
  · intro u hu
    rcases hu with rfl|⟨w,hw,hp,rfl⟩
    · refine ⟨fun _ => 1, id, ?_, ?_, ?_⟩
      · exact tendsto_const_nhds.congr' (by
          filter_upwards [eventually_gt_atTop (0:ℝ)] with t ht
          exact (div_self ht.ne').symm)
      · simp
      · filter_upwards [nn] with t h
        simp [h]
    · obtain ⟨δ,hd,hs⟩ := fixedGap S w
      have hR := H.regular.mono (fun t ht => ht.scale)
      have hw0 : w ≠ 0 := by intro h; simp [h] at hp
      have hc := norm_pos_iff.mpr (mul_ne_zero hw0 hw)
      refine ⟨fun t => loss (G t).R δ ‖w*A w‖ (G t).modes.card,fun t => (G t).late.a,
        H.late,negligible _ _ _ _ hd hc (hR.mono (fun t ht => lt_of_lt_of_le zero_lt_one ht))
        H.cost hR, ?_⟩
      filter_upwards [H.regular,H.retained w hw hp,H.support] with t ht hmem hsup
      constructor
      · have : 0 < (G t).R := lt_of_lt_of_le zero_lt_one ht.scale
        unfold loss
        positivity
      · apply (G t).lower ht j A w hmem hp.le δ hd
        intro v hv hn
        exact hs v ((Finset.mem_insert.mp hv).imp_right (hsup v)) hn

#print axioms fullRateAbs
end PaperIII

#print axioms PaperIII.fixedGap
#print axioms PaperIII.upperExp
