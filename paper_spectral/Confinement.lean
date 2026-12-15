import EndToEnd
open Filter Topology
namespace PaperIII
noncomputable section
open scoped Classical
structure Edge (A : ℂ → ℂ) (d : ℝ) : Prop where
  finite : ∀ r : ℝ, {v : ℂ | A v ≠ 0 ∧ ‖v‖ ≤ r}.Finite
  nn : 0 ≤ d
  edge : ∀ w, A w ≠ 0 → w.re ≤ d
  approx : ∀ ε : ℝ, 0 < ε → d < ε ∨ ∃ w, A w ≠ 0 ∧ 0 < w.re ∧ d-ε < w.re

theorem Edge.gap {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) (w : ℂ) :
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


namespace Grid
variable (G : Grid)
def observe (j : Channel) (A : ℂ → ℂ) (f : ℝ → ℂ) :=
  ∑ I ∈ G.blocks, j.read I f (derivField A G.modes)
theorem nonnegAny {t : ℝ} (h : G.Regular t) (j : Channel) (A : ℂ → ℂ) (f : ℝ → ℂ) : 0 ≤ G.observe j A f := by
  apply Finset.sum_nonneg
  intro I hi
  exact (j.bounded I (h.cell I hi).1 (h.cell I hi).2.2.2.1 _ _).1

theorem lowerAny {t : ℝ} (h : G.Regular t) (j : Channel) (A : ℂ → ℂ) (f : ℝ → ℂ)
    (w : ℂ) (hw : w ∈ G.modes) (hu : 0 ≤ w.re)
    (δ : ℝ) (hd : 0 < δ) (sep : ∀ v ∈ insert 0 G.modes, v ≠ w → δ ≤ ‖w-v‖) :
    loss G.R δ ‖w*A w‖ G.modes.card * Real.exp (2*w.re*G.late.a) ≤ 1+G.observe j A f := by
  have hi := h.cell _ h.selected
  have hh := G.late.liftLower hi.1 hi.2.2.2.1 f (derivField A G.modes)
    _ (fun c => construct G.modes (fun v => v*A v) w c G.late.a G.late.l G.R δ G.late.L
      h.scale h.length h.weight h.noDC hw hu h.count h.band hd sep)
  have hm : j.read G.late f (derivField A G.modes) ≤ G.observe j A f := by
    refine Finset.single_le_sum (f := fun I => j.read I f (derivField A G.modes)) ?_ h.selected
    exact fun I hi => (j.bounded I (h.cell I hi).1 (h.cell I hi).2.2.2.1 _ _).1
  refine le_trans ?_ (add_le_add_left hm 1)
  cases j
  · exact hh.2.2
  · exact hh.2.1
  · exact hh.1


end Grid

theorem lowerEnvelopes {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) {G : ℝ → Grid}
    (H : Schedule A G) (j : Channel) (f : ℝ → ℝ → ℂ)
    (w : ℂ) (hw : A w ≠ 0) (hp : 0 < w.re) :
    ∃ P : ℝ → ℝ, Tendsto (fun t => Real.log (P t)/t) atTop (𝓝 0) ∧
    ∀ᶠ t in atTop, 0 < P t ∧ P t * Real.exp (2*w.re*(G t).late.a) ≤
      1+(G t).observe j A (f t) := by
  obtain ⟨δ,hd,hs⟩ := Edge.gap S w
  have hR := H.regular.mono (fun t ht => ht.scale)
  have hw0 : w ≠ 0 := by intro h; simp [h] at hp
  have hc := norm_pos_iff.mpr (mul_ne_zero hw0 hw)
  refine ⟨fun t => loss (G t).R δ ‖w*A w‖ (G t).modes.card,
    negligible _ _ _ _ hd hc (hR.mono (fun t ht => lt_of_lt_of_le zero_lt_one ht))
    H.cost hR, ?_⟩
  filter_upwards [H.regular,H.retained w hw hp,H.support] with t ht hmem hsup
  constructor
  · have : 0 < (G t).R := lt_of_lt_of_le zero_lt_one ht.scale
    unfold loss
    positivity
  · apply (G t).lowerAny ht j A (f t) w hmem hp.le δ hd
    intro v hv hn
    exact hs v ((Finset.mem_insert.mp hv).imp_right (hsup v)) hn
theorem lowerRate {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) {G : ℝ → Grid}
    (H : Schedule A G) (j : Channel) (f : ℝ → ℝ → ℂ)
    (w : ℂ) (hw : A w ≠ 0) (hp : 0 < w.re) (ε : ℝ) (he : 0 < ε) :
    ∀ᶠ t in atTop, 2*w.re - ε ≤ rate (fun x => (G x).observe j A (f x)) t := by
  obtain ⟨P,hP,h⟩ := lowerEnvelopes S H j f w hw hp
  have hh := hP.add (H.late.const_mul (2*w.re))
  rw [mul_one,zero_add] at hh
  filter_upwards [h, eventually_gt_atTop (0:ℝ),
    hh.eventually (lt_mem_nhds (show 2*w.re-ε < 2*w.re by linarith))] with t ht ht0 he'
  have hx := Real.log_le_log (mul_pos ht.1 (Real.exp_pos _)) ht.2
  rw [Real.log_mul ht.1.ne' (Real.exp_pos _).ne',Real.log_exp] at hx
  refine le_trans (le_of_lt he') ?_
  unfold rate
  convert div_le_div_of_nonneg_right hx ht0.le using 1
  ring

theorem confinement {A : ℂ → ℂ} {d : ℝ} (S : Edge A d) {G : ℝ → Grid}
    (H : Schedule A G) (j : Channel) (f : ℝ → ℝ → ℂ)
    (subexp : ∀ ε : ℝ, 0 < ε →
      ∀ᶠ t in atTop, rate (fun x => (G x).observe j A (f x)) t < ε) :
    ∀ w, A w ≠ 0 → w.re ≤ 0 := by
  intro w hw
  by_contra! hp
  obtain ⟨t, ht, ht'⟩ := ((lowerRate S H j f w hw hp w.re hp).and (subexp _ hp)).exists
  linarith
end
end PaperIII

#print axioms PaperIII.Edge.gap
#print axioms PaperIII.Grid.nonnegAny
#print axioms PaperIII.Grid.lowerAny
#print axioms PaperIII.lowerEnvelopes
#print axioms PaperIII.lowerRate
#print axioms PaperIII.confinement
