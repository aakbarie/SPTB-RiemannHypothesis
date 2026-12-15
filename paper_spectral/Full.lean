import MixedBound
namespace PaperIII
open Filter Topology
noncomputable section
variable {A : ℂ → ℂ} {G : ℝ → Grid} {X : ℝ → ℝ}
  {b : ℤ → ℝ} {s : ℝ → Finset ℂ} {f : ℝ → ℂ} {d M : ℝ}

lemma upperFull (S : Edge A d) (H : Schedule A G) (B : Bins A b) (C : Cuts A s)
    (L : LocalLimit A s f) (hm : 0 ≤ M) (hs : ∀ w, A w ≠ 0 → -M ≤ w.re)
    (sep : ∀ᶠ t in atTop, (G t).Separated) (j : Channel) :
    ∃ q : ℝ → ℝ, Tendsto (fun t => q t/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, 1+(G t).observe j A f ≤ Real.exp (2*d*t+q t) := by
  let c := 1+3780*pref b M d
  have hn := prefNN b M d
  have hc : 0 < c := by unfold c; positivity
  have hR := scheduleLog H
  refine ⟨fun t => Real.log c + Real.log (G t).B + 3*Real.log (G t).R,?_,?_⟩
  · have h0 := (tendsto_const_nhds (x := Real.log c)).div_atTop
      (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
    have hh := (h0.add H.ratio).add (hR.const_mul 3)
    simp only [add_zero,mul_zero] at hh
    exact hh.congr (fun t => by ring)
  filter_upwards [H.regular,H.support,sep,eventually_ge_atTop (0:ℝ)] with t ht ha sp ht0
  have hr := ht.scale
  have hb := ht.amp
  have hr0 : 0 ≤ (G t).R := by linarith
  have hb0 : 0 ≤ (G t).B := by linarith
  have h := mixedEnergy B C L hm S.nn (fun w hw => ⟨hs w hw,S.edge w hw⟩)
    ht sp ht0 j ha hr0 (fun w hw => by linarith [ht.band w hw,norm_nonneg w])
    (G t).B (G t).B hb hb0 (fun I hi => (ht.cell I hi).2.2.2.2)
  have he : 1 ≤ Real.exp (d*t) := Real.one_le_exp (mul_nonneg S.nn ht0)
  have hx : 1 ≤ (G t).B * (G t).R^3 * (Real.exp (d*t))^2 :=
    one_le_mul_of_one_le_of_one_le (one_le_mul_of_one_le_of_one_le hb (one_le_pow₀ hr)) (one_le_pow₀ he)
  have hy : 628*(G t).B + 2*(G t).B*(G t).R^2 ≤ 630*(G t).B*(G t).R^2 := by
    linarith [mul_le_mul_of_nonneg_left (one_le_pow₀ (n:=2) hr) hb0]
  have hz : 2*t+4 ≤ 6*(G t).R := by linarith [ht.horizon]
  have h' := h.trans (mul_le_mul_of_nonneg_right
    (mul_le_mul (mul_le_mul_of_nonneg_right hy hn) hz (by positivity) (by positivity)) (sq_nonneg _))
  rw [Real.exp_add,Real.exp_add,Real.exp_add,Real.exp_log hc,
    Real.exp_log (by linarith : 0 < (G t).B),show 3*Real.log (G t).R = ↑(3:ℕ)*Real.log (G t).R by norm_num,
    Real.exp_nat_mul,Real.exp_log (by linarith : 0 < (G t).R),
    show 2*d*t=d*t+d*t by ring,Real.exp_add]
  unfold c
  linarith only [h',hx]

theorem fullRate (S : Edge A d) (H : Schedule A G) (B : Bins A b) (C : Cuts A s)
    (L : LocalLimit A s f) (hm : 0 ≤ M) (hs : ∀ w, A w ≠ 0 → -M ≤ w.re)
    (sep : ∀ᶠ t in atTop, (G t).Separated) (j : Channel) :
    Tendsto (rate (fun t => (G t).observe j A f)) atTop (𝓝 (2*d)) := by
  let U : Set ℝ := {u | u = 0 ∨ ∃ w : ℂ, A w ≠ 0 ∧ 0 < w.re ∧ u = w.re}
  have nn : ∀ᶠ t in atTop, 0 ≤ (G t).observe j A f :=
    H.regular.mono (fun t ht => (G t).nonnegAny ht j A _)
  refine growthFromCells _ d U ?_ (upperFull S H B C L hm hs sep j) ?_ nn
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
    · obtain ⟨P,hp',hh⟩ := lowerEnvelopes S H j (fun _ => f) w hw hp
      exact ⟨P,fun t => (G t).late.a,H.late,hp',hh⟩

end
end PaperIII

#print axioms PaperIII.upperFull
#print axioms PaperIII.fullRate
