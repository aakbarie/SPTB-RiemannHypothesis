import Loss
open MeasureTheory
namespace PaperIII
noncomputable section
structure Block where
  a : ℝ
  l : ℝ
  L : ℝ

namespace Block
variable (I : Block)

def cent (x : ℝ) := x-(I.a+I.l/2)
def mom (f : ℝ → ℂ) := ∫ x in I.a..I.a+I.l, (I.cent x:ℂ)*f x
def slope (f : ℝ → ℂ) := (12:ℂ)*I.mom f / (I.l:ℂ)^3
def mean (f : ℝ → ℂ) := (∫ x in I.a..I.a+I.l, f x)/(I.l:ℂ)
def val (f : ℝ → ℂ) (p : ℂ × ℂ) :=
  energy (fun t => f t - (p.1 + p.2 * (I.cent t:ℂ))) I.a (I.a+I.l)
def pen (g : ℝ → ℂ) (b : ℂ) :=
  I.L * energy (fun t => g t - b) I.a (I.a+I.l)
def cost (f g : ℝ → ℂ) (p : ℂ × ℂ) := I.val f p + I.pen g p.2
def D (f g : ℝ → ℂ) := I.pen g (I.slope f)
def F (f g : ℝ → ℂ) := I.cost f g (I.mean f,I.slope f)
def W (f g : ℝ → ℂ) := ⨅ p, I.cost f g p

lemma centerBound {t : ℝ} (ht : t ∈ Set.Icc I.a (I.a+I.l)) : ‖(I.cent t:ℂ)‖ ≤ I.l := by
  rw [Complex.norm_real, Real.norm_eq_abs, abs_le]
  unfold cent
  constructor <;> linarith [ht.1,ht.2]

lemma intBound (hl : 0 < I.l) (f : ℝ → ℂ) (K : ℝ)
    (h : ∀ t ∈ Set.Icc I.a (I.a+I.l), ‖f t‖ ≤ K) :
    ‖∫ t in I.a..I.a+I.l, f t‖ ≤ K*I.l := by
  have H := intervalIntegral.norm_integral_le_of_norm_le_const
    (a := I.a) (b := I.a+I.l) (f := f) (C := K) (by
      rw [Set.uIoc_of_le (by linarith)]
      exact fun t ht => h t ⟨ht.1.le,ht.2⟩)
  simpa [abs_of_pos hl,mul_comm] using H

lemma fitBounds (hl : 0 < I.l) (f : ℝ → ℂ) (K : ℝ)
    (h : ∀ t ∈ Set.Icc I.a (I.a+I.l), ‖f t‖ ≤ K) :
    ‖I.mean f‖ ≤ K ∧ ‖I.slope f‖*I.l ≤ 12*K := by
  have H : ‖I.mom f‖ ≤ (I.l*K)*I.l := by
    apply I.intBound hl
    intro t ht
    rw [norm_mul]
    exact mul_le_mul (I.centerBound ht) (h t ht) (norm_nonneg _) hl.le
  constructor
  · unfold mean
    rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hl, div_le_iff₀ hl]
    exact I.intBound hl f K h
  · unfold slope
    rw [norm_div, norm_mul, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hl]
    norm_num
    rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity : 0 < I.l^3)]
    nlinarith [mul_le_mul_of_nonneg_right H hl.le]

lemma energyBound {f : ℝ → ℂ} (hl : 0 < I.l) (hf : Continuous f) (K : ℝ)
    (h : ∀ t ∈ Set.Icc I.a (I.a+I.l), ‖f t‖ ≤ K) :
    energy f I.a (I.a+I.l) ≤ I.l*K^2 := by
  have H := intervalIntegral.integral_mono_on (show I.a ≤ I.a+I.l by linarith)
    ((hf.norm.pow 2).intervalIntegrable (μ := volume) I.a (I.a+I.l))
    (intervalIntegrable_const (c := K^2)) (fun t ht => pow_le_pow_left₀ (norm_nonneg _) (h t ht) 2)
  rw [intervalIntegral.integral_const,smul_eq_mul,add_sub_cancel_left] at H
  exact H

lemma nonneg (hl : 0 < I.l) (hL : 0 ≤ I.L) (f g : ℝ → ℂ) (p : ℂ × ℂ) :
    0 ≤ I.val f p ∧ 0 ≤ I.pen g p.2 := by
  constructor
  · exact intervalIntegral.integral_nonneg (by linarith : I.a ≤ I.a+I.l) (fun t _ => sq_nonneg _)
  · exact mul_nonneg hL (intervalIntegral.integral_nonneg (by linarith : I.a ≤ I.a+I.l) (fun t _ => sq_nonneg _))
end Block
end
end PaperIII

#print axioms PaperIII.Block.centerBound
#print axioms PaperIII.Block.intBound
#print axioms PaperIII.Block.fitBounds
#print axioms PaperIII.Block.energyBound
#print axioms PaperIII.Block.nonneg
