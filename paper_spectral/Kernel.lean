import Main
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.PSeries
open MeasureTheory intervalIntegral
open scoped ComplexConjugate
namespace PaperIII
noncomputable section
def idx (w : ℂ) : ℤ := ⌊w.im⌋
def ker (i : ℤ) : ℝ := 1 / (1+|(i:ℝ)|)^2
def mass (A : ℂ → ℂ) (s : Finset ℂ) (i : ℤ) :=
  ∑ w ∈ s with idx w = i, ‖A w‖
def row := ∑' i, ker i
lemma kn (i : ℤ) : 0 ≤ ker i := by unfold ker; positivity
lemma ks : Summable ker := by
  have h : Summable (fun i : ℤ => 1 / (i:ℝ)^2) := Real.summable_one_div_int_pow.mpr (by decide)
  have h' : Summable (fun i : ℤ => if i = 0 then (1:ℝ) else 0) := (hasSum_ite_eq (0:ℤ) (1:ℝ)).summable
  refine Summable.of_nonneg_of_le kn (fun i => ?_) (h.add h')
  by_cases hi : i = 0
  · simp [hi,ker]
  simp only [hi,if_false,add_zero,ker]
  apply one_div_le_one_div_of_le (by positivity)
  nlinarith [sq_abs (i:ℝ),abs_nonneg (i:ℝ)]

lemma rowBound (s : Finset ℤ) (i : ℤ) : ∑ j ∈ s, ker (i-j) ≤ row := by
  have h := ks.sum_le_tsum (s.image (fun j => i-j)) (fun j _ => kn j)
  rw [Finset.sum_image (by intros; omega)] at h
  exact h

lemma schur (s : Finset ℤ) (b : ℤ → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, b i*b j*ker (i-j) ≤ (∑ i ∈ s, (b i)^2)*row := by
  let p := fun i j => (b i)^2*ker (i-j)
  have h : ∑ i ∈ s, ∑ j ∈ s, p i j ≤ (∑ i ∈ s, (b i)^2)*row := by
    rw [Finset.sum_mul]
    apply Finset.sum_le_sum
    intro i _
    unfold p
    rw [← Finset.mul_sum]
    exact mul_le_mul_of_nonneg_left (rowBound s i) (sq_nonneg _)
  have e : ∑ i ∈ s, ∑ j ∈ s, b i*b j*ker (i-j) ≤
      ∑ i ∈ s, ∑ j ∈ s, (p i j + p j i)/2 := by
    refine Finset.sum_le_sum (fun i _ => Finset.sum_le_sum (fun j _ => ?_))
    have eq : ker (j-i) = ker (i-j) := by simp [ker,abs_sub_comm (j:ℝ) (i:ℝ)]
    unfold p
    rw [eq]
    linarith [mul_nonneg (sq_nonneg (b i-b j)) (kn (i-j))]
  simp_rw [← Finset.sum_div, Finset.sum_add_distrib] at e
  rw [Finset.sum_comm (f := fun i j => p j i)] at e
  linarith

lemma grouped (A : ℂ → ℂ) (s : Finset ℂ) (u : Finset ℤ) (hu : ∀ w ∈ s, idx w ∈ u) :
    ∑ w ∈ s, ∑ v ∈ s, ‖A w‖*‖A v‖*ker (idx w-idx v) ≤
      (∑ i ∈ u, (mass A s i)^2)*row := by
  refine le_trans (le_of_eq ?_) (schur u (mass A s))
  rw [← Finset.sum_fiberwise_of_maps_to hu]
  apply Finset.sum_congr rfl
  intro i _
  unfold mass
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm (s := u)]
  apply Finset.sum_congr rfl
  intro w hw
  rw [← Finset.sum_fiberwise_of_maps_to hu]
  apply Finset.sum_congr rfl
  intro j _
  rw [Finset.mul_sum,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro v hv
  rw [(Finset.mem_filter.mp hw).2,(Finset.mem_filter.mp hv).2]

end
end PaperIII

#print axioms PaperIII.kn
#print axioms PaperIII.ks
#print axioms PaperIII.rowBound
#print axioms PaperIII.schur
#print axioms PaperIII.grouped
