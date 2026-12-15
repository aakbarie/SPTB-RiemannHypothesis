import Synthesis
open MeasureTheory
namespace PaperIII
noncomputable section
open scoped Classical

def field (s : Finset ℂ) (A : ℂ → ℂ) (t : ℝ) := ∑ v ∈ s, A v * wave v t

lemma continuous_field (s : Finset ℂ) (A : ℂ → ℂ) : Continuous (field s A) := by
  unfold field
  apply continuous_finset_sum
  intro i _
  exact continuous_const.mul (Complex.continuous_exp.comp (continuous_const.mul Complex.continuous_ofReal))

lemma smallStep {R : ℝ} (hr : 1 ≤ R) {v : ℂ} (hv : 8*‖v‖ ≤ R) :
    ‖v * ((1/R^2:ℝ):ℂ)‖ ≤ 1/8 := by
  have hp : 0 < R := by linarith
  rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by positivity), ← mul_div_assoc, mul_one]
  apply (div_le_iff₀ (by positivity : 0 < R^2)).mpr
  nlinarith

lemma waveBounds {R : ℝ} (hr : 1 ≤ R) {v : ℂ} (hv : 8*‖v‖ ≤ R) :
    1/2 ≤ ‖wave v (1/R^2)‖ ∧ ‖wave v (1/R^2)‖ ≤ 2 := by
  have h := smallStep hr hv
  have e := Complex.norm_exp_sub_one_le (h.trans (by norm_num))
  have h1 := norm_sub_norm_le (wave v (1/R^2)) 1
  have h2 := norm_sub_norm_le (1:ℂ) (wave v (1/R^2))
  rw [norm_sub_rev] at h2
  rw [norm_one] at h1 h2
  unfold wave at *
  constructor <;> linarith

def loss (R δ r : ℝ) (m : ℕ) :=
  (1/R)*(1/R)*(r*((1/R^2)*δ/4)^m)^2/9^m

theorem construct (s : Finset ℂ) (A : ℂ → ℂ) (w c : ℂ) (a l R δ L : ℝ)
    (hr : 1 ≤ R) (hl : 2/R ≤ l) (hlw : 1/R ≤ L)
    (hs : 0 ∉ s) (hw : w ∈ s) (hu : 0 ≤ w.re)
    (hm : (s.card:ℝ) ≤ R) (hb : ∀ v ∈ s, 8*‖v‖ ≤ R)
    (hd : 0 < δ) (hδ : ∀ v ∈ insert 0 s, v ≠ w → δ ≤ ‖w-v‖) :
    loss R δ ‖A w‖ s.card * Real.exp (2*w.re*a) ≤
      1 + L * energy (fun t => field s A t - c) a (a+l) := by
  have hp : 0 < R := by linarith
  have h0 : 0 ≠ w := fun h => hs (h.symm ▸ hw)
  let k := insert (0:ℂ) (s.erase w)
  let z := fun v : ℂ => if v = 0 then -c else A v
  have hz : 0 ∉ s.erase w := fun h => hs (Finset.mem_of_mem_erase h)
  have length : k.toList.length = s.card := by
    rw [Finset.length_toList]
    unfold k
    rw [Finset.card_insert_of_not_mem hz, Finset.card_erase_of_mem hw]
    have := Finset.card_pos.mpr (show s.Nonempty from ⟨w,hw⟩)
    omega
  have repr (t : ℝ) :
      field s A t - c = A w * wave w t + ∑ v ∈ k, z v * wave v t := by
    unfold k field
    rw [Finset.sum_insert hz, ← s.sum_erase_add (fun v => A v * wave v t) hw]
    have eq : (∑ v ∈ s.erase w, z v * wave v t) =
        ∑ v ∈ s.erase w, A v * wave v t := by
      apply Finset.sum_congr rfl
      intro v hv
      have hn : v ≠ 0 := fun h => hz (h ▸ hv)
      simp [z,hn]
    rw [eq]
    simp [z,wave]
    ring
  have mem (v : ℂ) (hv : v ∈ k.toList) : v ∈ insert 0 s ∧ v ≠ w := by
    simp only [Finset.mem_toList, k, Finset.mem_insert, Finset.mem_erase] at hv
    rcases hv with rfl | ⟨hn,hi⟩
    · exact ⟨Finset.mem_insert_self _ _, h0⟩
    · exact ⟨Finset.mem_insert_of_mem hi, hn⟩
  have bound (v : ℂ) (hv : v ∈ k.toList) : 8*‖v‖ ≤ R := by
    rcases Finset.mem_insert.mp (mem v hv).1 with h|h
    · simpa [h] using hp.le
    · exact hb v h
  have hsep (v : ℂ) (hv : v ∈ k.toList) :
      δ ≤ ‖w-v‖ ∧ ‖(w-v)*((1/R^2:ℝ):ℂ)‖ ≤ 1/4 := by
    refine ⟨hδ v (mem v hv).1 (mem v hv).2, ?_⟩
    rw [sub_mul]
    exact (norm_sub_le _ _).trans (by linarith [smallStep hr (hb w hw), smallStep hr (bound v hv)])
  have hcont := (continuous_field s A).sub (continuous_const (y := c))
  have hpos : 0 < 1/R := by positivity
  have H := oneCell _ hcont a (a+1/R) (1/R^2) δ (by linarith) (by positivity) hd.le
    w (A w) hu k.toList k z (fun v hv => Finset.mem_toList.mpr hv) repr
    (fun v hv => waveBounds hr (bound v hv)) hsep
  rw [length] at H
  have hh : a+1/R+s.card*(1/R^2) ≤ a+l := by
    have hu' := mul_le_mul_of_nonneg_right hm (show 0 ≤ 1/R^2 by positivity)
    rw [show R*(1/R^2) = 1/R by field_simp; ring] at hu'
    have hdiv : 2/R = 1/R+1/R := by ring
    linarith only [hu',hl,hdiv]
  unfold loss
  have hpref := prefactor a (a+1/R) ‖A w‖ (1/R^2*δ/4) w.re (1/R)
    (L * energy (fun t => field s A t - c) a (a+l)) _ _ hpos.le H
  rw [add_sub_cancel_left] at hpref
  apply hpref
  · have hi := (hcont.norm.pow 2).intervalIntegrable (μ := volume) a (a+l)
    have hn : 0 ≤ᵐ[volume.restrict (Set.Ioc a (a+l))] (fun t => ‖field s A t - c‖^2) :=
      Filter.Eventually.of_forall (fun t => sq_nonneg _)
    have ha : a ≤ a+1/R+s.card*(1/R^2) := by
      have : 0 ≤ (s.card:ℝ)*(1/R^2) := by positivity
      linarith
    exact mul_le_mul hlw (intervalIntegral.integral_mono_interval (le_refl a) ha hh hn hi)
      (intervalIntegral.integral_nonneg ha (fun t _ => sq_nonneg _)) (hpos.le.trans hlw)
end
end PaperIII

#print axioms PaperIII.continuous_field
#print axioms PaperIII.smallStep
#print axioms PaperIII.waveBounds
#print axioms PaperIII.construct
