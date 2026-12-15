import Series
namespace PaperIII
open Filter Topology
noncomputable section

inductive Channel where
 | valueFirst
 | penalty
 | joint

def Channel.read (j : Channel) (I : Block) (f g : ℝ → ℂ) :=
  match j with
  | .valueFirst => I.F f g
  | .penalty => I.D f g
  | .joint => I.W f g

theorem Channel.bounded (j : Channel) (I : Block) (hl : 0 < I.l) (hp : 0 ≤ I.L)
    (f g : ℝ → ℂ) : 0 ≤ j.read I f g ∧ j.read I f g ≤ I.F f g := by
  obtain ⟨h1,h2,h3,h4⟩ := I.compare hl hp f g
  cases j
  · exact ⟨h1.trans h2,le_rfl⟩
  · exact ⟨h3,h4⟩
  · exact ⟨h1,h2⟩

structure Grid where
  blocks : Finset Block
  late : Block
  modes : Finset ℂ
  R : ℝ
  B : ℝ

namespace Grid
variable (G : Grid)
def read (j : Channel) (A : ℂ → ℂ) :=
  ∑ I ∈ G.blocks, j.read I (signal A) (derivField A G.modes)

structure Regular (t : ℝ) : Prop where
  scale : 1 ≤ G.R
  horizon : t ≤ G.R
  amp : 1 ≤ G.B
  count : (G.modes.card : ℝ) ≤ G.R
  band : ∀ v ∈ G.modes, 8*‖v‖ ≤ G.R
  noDC : 0 ∉ G.modes
  total : ∑ I ∈ G.blocks, I.l ≤ t
  cell : ∀ I ∈ G.blocks, 0 < I.l ∧ 0 ≤ I.a ∧ I.a+I.l ≤ t ∧
    0 ≤ I.L ∧ I.L ≤ G.B ∧ I.L ≤ G.B*I.l^2
  selected : G.late ∈ G.blocks
  length : 2/G.R ≤ G.late.l
  weight : 1/G.R ≤ G.late.L

theorem nonneg {t : ℝ} (h : G.Regular t) (j : Channel) (A : ℂ → ℂ) : 0 ≤ G.read j A := by
  apply Finset.sum_nonneg
  intro I hi
  exact (j.bounded I (h.cell I hi).1 (h.cell I hi).2.2.2.1 _ _).1

theorem lower {t : ℝ} (h : G.Regular t) (j : Channel) (A : ℂ → ℂ)
    (w : ℂ) (hw : w ∈ G.modes) (hu : 0 ≤ w.re)
    (δ : ℝ) (hd : 0 < δ) (sep : ∀ v ∈ insert 0 G.modes, v ≠ w → δ ≤ ‖w-v‖) :
    loss G.R δ ‖w*A w‖ G.modes.card * Real.exp (2*w.re*G.late.a) ≤ 1+G.read j A := by
  have hi := h.cell _ h.selected
  have hh := G.late.liftLower hi.1 hi.2.2.2.1 (signal A) (derivField A G.modes)
    _ (fun c => construct G.modes (fun v => v*A v) w c G.late.a G.late.l G.R δ G.late.L
      h.scale h.length h.weight h.noDC hw hu h.count h.band hd sep)
  have hm : j.read G.late (signal A) (derivField A G.modes) ≤ G.read j A := by
    refine Finset.single_le_sum (f := fun I => j.read I (signal A) (derivField A G.modes)) ?_ h.selected
    exact fun I hi => (j.bounded I (h.cell I hi).1 (h.cell I hi).2.2.2.1 _ _).1
  refine le_trans ?_ (add_le_add_left hm 1)
  cases j
  · exact hh.2.2
  · exact hh.2.1
  · exact hh.1

theorem upper {t : ℝ} (h : G.Regular t) (j : Channel) (A : ℂ → ℂ)
    (hf : Continuous (signal A)) (d : ℝ) (hd : 0 ≤ d)
    (ha : Summable fun w => ‖A w‖) (edge : ∀ w, A w ≠ 0 → w.re ≤ d)
    (hA : ∑' w, ‖A w‖ ≤ G.R) :
    G.read j A ≤ G.R * (500*G.B*(G.R^2*Real.exp (d*t))^2) := by
  have hr := h.scale
  have hb := h.amp
  have hb' : 0 < G.B := by linarith
  refine le_trans ?_ (mul_le_mul_of_nonneg_right (h.total.trans h.horizon)
    (show 0 ≤ 500*G.B*(G.R^2*Real.exp (d*t))^2 by positivity))
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro I hi
  obtain ⟨hl,h0,h1,hp,h2,h3⟩ := h.cell I hi
  refine (j.bounded I hl hp _ _).2.trans (I.Fupper _ _ hf
    (continuous_field _ _) _ _ (by positivity) hb hl hp h2 h3 ?_ ?_)
  · intro x hx
    exact (signalBound A d t x hd ha edge (h0.trans hx.1) (hx.2.trans h1)).trans
      (mul_le_mul_of_nonneg_right (hA.trans (by nlinarith)) (by positivity))
  · intro x hx
    exact derivBound A _ G.R d t x hd ha edge hr hA h.band (h0.trans hx.1) (hx.2.trans h1)
end Grid
end
end PaperIII

#print axioms PaperIII.Channel.bounded
#print axioms PaperIII.Grid.nonneg
#print axioms PaperIII.Grid.lower
#print axioms PaperIII.Grid.upper
