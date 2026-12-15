import Moments
open MeasureTheory Filter Topology
namespace PaperIII
noncomputable section
variable {A : ℂ → ℂ} {b : ℤ → ℝ} {s : ℝ → Finset ℂ} {f : ℝ → ℂ}
  {M d t R : ℝ} {G : Grid}
lemma derivativeEnergy (B : Bins A b) (hm : 0 ≤ M) (hd : 0 ≤ d) (ht : 0 ≤ t)
    (hs : ∀ w ∈ G.modes, -M ≤ w.re ∧ w.re ≤ d)
    (hr : 0 ≤ R) (hv : ∀ w ∈ G.modes, ‖w‖ ≤ R) :
    energy (derivField A G.modes) 0 t ≤ R^2 * (totalSq b * (row*factor M d t)) := by
  let u := G.modes.image idx
  have dom (i : ℤ) : mass (fun w => w*A w) G.modes i ≤ R*b i := by
    refine le_trans ?_ (mul_le_mul_of_nonneg_left (B.dom G.modes i) hr)
    unfold mass
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro w hw
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_right (hv w (Finset.mem_filter.mp hw).1) (norm_nonneg _)
  refine (localEnergy (b:=fun i => R*b i) hm hd ht G.modes u
    (fun w hw => Finset.mem_image_of_mem _ hw) hs dom).trans ?_
  simp_rw [mul_pow,← Finset.mul_sum]
  rw [mul_assoc]
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right
    (B.sq.sum_le_tsum _ (fun _ _ => sq_nonneg _))
    (mul_nonneg (tsum_nonneg kn) (by unfold factor; positivity))) (sq_nonneg _)

lemma Grid.mixedBound (h : G.Regular t) (sep : G.Separated) (ht : 0 ≤ t)
    (j : Channel) (hf : MemLp f 2 (seg t)) (A : ℂ → ℂ)
    (B P : ℝ) (hb : 1 ≤ B) (hp : 0 ≤ P)
    (hw : ∀ I ∈ G.blocks, I.L ≤ P ∧ I.L ≤ B*I.l^2) :
    G.observe j A f ≤ 628*B*energy f 0 t + 2*P*energy (derivField A G.modes) 0 t := by
  have hg : MemLp (derivField A G.modes) 2 (seg t) := contTwo (continuous_field _ _) ht
  have hb' : 0 < B := by linarith
  refine le_trans ?_ (add_le_add (mul_le_mul_of_nonneg_left (Grid.pack h sep ht hf)
    (by positivity : 0 ≤ 628*B)) (mul_le_mul_of_nonneg_left (Grid.pack h sep ht hg)
      (by positivity : 0 ≤ 2*P)))
  rw [Finset.mul_sum,Finset.mul_sum,← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro I hi
  obtain ⟨hl,_,_,hL,_⟩ := h.cell I hi
  exact (j.bounded I hl hL _ _).2.trans (I.costTwo hl (Grid.onCell h hf I hi)
    (Grid.onCell h hg I hi) hb hL (hw I hi).1 (hw I hi).2)

def pref (b : ℤ → ℝ) (M d : ℝ) := totalSq b * row * 4 * Real.exp (2*M) * Real.exp (2*d)
lemma prefNN (b : ℤ → ℝ) (M d : ℝ) : 0 ≤ pref b M d := by
  have h : 0 ≤ totalSq b := tsum_nonneg fun _ => sq_nonneg _
  have hr : 0 ≤ row := tsum_nonneg kn
  unfold pref
  positivity

lemma mixedEnergy (B : Bins A b) (C : Cuts A s) (L : LocalLimit A s f)
    (hm : 0 ≤ M) (hd : 0 ≤ d) (hs : ∀ w, A w ≠ 0 → -M ≤ w.re ∧ w.re ≤ d)
    (h : G.Regular t) (sep : G.Separated) (ht : 0 ≤ t) (j : Channel)
    (ha : ∀ w ∈ G.modes, A w ≠ 0) (hr : 0 ≤ R) (hv : ∀ w ∈ G.modes, ‖w‖ ≤ R)
    (D P : ℝ) (hb : 1 ≤ D) (hp : 0 ≤ P)
    (hw : ∀ I ∈ G.blocks, I.L ≤ P ∧ I.L ≤ D*I.l^2) :
    G.observe j A f ≤ (628*D + 2*P*R^2)*pref b M d*(2*t+4)*(Real.exp (d*t))^2 := by
  obtain ⟨hf,_⟩ := L t ht
  have h1 := fieldEnergy B C L hm hd hs ht
  have h2 := derivativeEnergy (G:=G) B hm hd ht (fun w hw => hs w (ha w hw)) hr hv
  refine (Grid.mixedBound h sep ht j hf A D P hb hp hw).trans
    ((add_le_add (mul_le_mul_of_nonneg_left h1 (by linarith : 0 ≤ 628*D))
      (mul_le_mul_of_nonneg_left h2 (by positivity : 0 ≤ 2*P))).trans (le_of_eq ?_))
  unfold pref factor
  rw [show 2*d*(t+1)=2*d+(d*t+d*t) by ring,Real.exp_add,Real.exp_add]
  ring

end
end PaperIII

#print axioms PaperIII.derivativeEnergy
#print axioms PaperIII.Grid.mixedBound
#print axioms PaperIII.prefNN
#print axioms PaperIII.mixedEnergy
