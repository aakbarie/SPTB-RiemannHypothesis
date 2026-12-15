import Polynomial
namespace PaperIII
open Filter Topology
noncomputable section

lemma finiteBound {s : Finset ℂ} (a : ℂ → ℂ) (R d t x : ℝ)
    (hr : 1 ≤ R) (hd : 0 ≤ d) (hcount : (s.card:ℝ) ≤ R)
    (edge : ∀ v ∈ s, v.re ≤ d) (ha : ∀ v ∈ s, ‖a v‖ ≤ R^2)
    (hx : 0 ≤ x) (ht : x ≤ t) :
    ‖field s a x‖ ≤ R^3 * Real.exp (d*t) := by
  unfold field
  apply (norm_sum_le _ _).trans
  have h (v : ℂ) (hv : v ∈ s) : ‖a v * wave v x‖ ≤ R^2*Real.exp (d*t) := by
    rw [norm_mul]
    apply mul_le_mul (ha v hv) _ (norm_nonneg _) (sq_nonneg _)
    simp only [wave, Complex.norm_exp, Complex.mul_re, Complex.ofReal_re,
      Complex.ofReal_im, mul_zero, sub_zero]
    exact Real.exp_le_exp.mpr ((mul_le_mul_of_nonneg_right (edge v hv) hx).trans
      (mul_le_mul_of_nonneg_left ht hd))
  have hh := Finset.sum_le_card_nsmul s _ _ h
  rw [nsmul_eq_mul] at hh
  refine hh.trans ?_
  have hR : 0 < R := by linarith
  convert mul_le_mul_of_nonneg_right hcount (by positivity : 0 ≤ R^2*Real.exp (d*t)) using 1
  ring

def cutScore (G : Grid) (j : Channel) (A : ℂ → ℂ) :=
  G.observe j A (field G.modes A)

theorem cutUpper {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) (G : Grid)
    {t : ℝ} (h : G.Regular t) (j : Channel)
    (hs : ∀ w ∈ G.modes, A w ≠ 0) (hA : ∀ w, ‖A w‖ ≤ G.R) :
    cutScore G j A ≤ G.R * (500*G.B*(G.R^3*Real.exp (d*t))^2) := by
  have hr := h.scale
  have hb := h.amp
  have hb' : 0 < G.B := by linarith
  have hr' : 0 < G.R := by linarith
  have hv (w : ℂ) (hw : w ∈ G.modes) := S.edge w (hs w hw)
  refine le_trans ?_ (mul_le_mul_of_nonneg_right (h.total.trans h.horizon)
    (show 0 ≤ 500*G.B*(G.R^3*Real.exp (d*t))^2 by positivity))
  unfold cutScore Grid.observe
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro I hi
  obtain ⟨hl,h0,h1,hp,h2,h3⟩ := h.cell I hi
  refine (j.bounded I hl hp _ _).2.trans (I.Fupper _ _ (continuous_field _ _)
    (continuous_field _ _) _ _ (by positivity) hb hl hp h2 h3 ?_ ?_)
  · intro x hx
    exact finiteBound _ _ _ _ _ hr S.nn h.count hv
      (fun v _ => (hA v).trans (by nlinarith)) (h0.trans hx.1) (hx.2.trans h1)
  · intro x hx
    apply finiteBound (fun w => w*A w) _ _ _ _ hr S.nn h.count hv _ (h0.trans hx.1) (hx.2.trans h1)
    intro w hw
    rw [norm_mul,sq]
    exact mul_le_mul (by linarith [h.band w hw,norm_nonneg w]) (hA w) (norm_nonneg _) hr'.le

theorem upperCutExp {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) {G : ℝ → Grid}
    (H : Schedule A G) (C : ℝ) (bound : ∀ w, ‖A w‖ ≤ C) (j : Channel) :
    ∃ B : ℝ → ℝ, Tendsto (fun t => B t/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, 1+cutScore (G t) j A ≤ Real.exp (2*d*t+B t) := by
  have hR := scheduleLog H
  refine ⟨fun t => Real.log 501 + Real.log (G t).B + 7*Real.log (G t).R,?_,?_⟩
  · have h0 := (tendsto_const_nhds (x := Real.log 501)).div_atTop
      (show Tendsto (fun x : ℝ => x) atTop atTop from tendsto_id)
    have hh := (h0.add H.ratio).add (hR.const_mul 7)
    simp only [add_zero,mul_zero] at hh
    exact hh.congr (fun t => by ring)
  · filter_upwards [H.regular,H.support,eventually_ge_atTop (0:ℝ),eventually_ge_atTop C] with t ht hs ht0 hA
    have h := cutUpper S (G t) ht j hs (fun w => (bound w).trans (hA.trans ht.horizon))
    have hr := ht.scale
    have hb := ht.amp
    have he : 1 ≤ Real.exp (d*t) := Real.one_le_exp (mul_nonneg S.nn ht0)
    have hx : 1 ≤ (G t).B * (G t).R^7 * (Real.exp (d*t))^2 :=
      one_le_mul_of_one_le_of_one_le (one_le_mul_of_one_le_of_one_le hb (one_le_pow₀ hr)) (one_le_pow₀ he)
    rw [Real.exp_add, Real.exp_add, Real.exp_add, Real.exp_log (by norm_num : (0:ℝ)<501),
      Real.exp_log (by linarith : 0 < (G t).B), show 7*Real.log (G t).R = ↑(7:ℕ)*Real.log (G t).R by norm_num,
      Real.exp_nat_mul,Real.exp_log (by linarith : 0 < (G t).R),
      show 2*d*t=d*t+d*t by ring, Real.exp_add]
    linarith only [h,hx]

theorem fullRateCut {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) {G : ℝ → Grid}
    (H : Schedule A G) (C : ℝ) (bound : ∀ w, ‖A w‖ ≤ C) (j : Channel) :
    Tendsto (rate (fun t => cutScore (G t) j A)) atTop (𝓝 (2*d)) := by
  let U : Set ℝ := {u | u = 0 ∨ ∃ w : ℂ, A w ≠ 0 ∧ 0 < w.re ∧ u = w.re}
  have nn : ∀ᶠ t in atTop, 0 ≤ cutScore (G t) j A :=
    H.regular.mono (fun t ht => (G t).nonnegAny ht j A _)
  refine growthFromCells _ d U ?_ (upperCutExp S H C bound j) ?_ nn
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
    · obtain ⟨P,hp',hh⟩ := lowerEnvelopes S H j (fun t => field (G t).modes A) w hw hp
      exact ⟨P,fun t => (G t).late.a,H.late,hp',hh⟩
#print axioms fullRateCut
end
end PaperIII

#print axioms PaperIII.finiteBound
#print axioms PaperIII.cutUpper
#print axioms PaperIII.upperCutExp
