import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
namespace PaperIII
noncomputable section

def wave (w : ℂ) (t : ℝ) := Complex.exp (w * t)
def applyQ (τ : ℝ) : List ℂ → (ℝ → ℂ) → (ℝ → ℂ)
  | [], f => f
  | v::vs, f => fun t => applyQ τ vs f (t+τ) - wave v τ * applyQ τ vs f t
def gain (τ : ℝ) (w : ℂ) : List ℂ → ℂ
  | [] => 1
  | v::vs => (wave w τ - wave v τ) * gain τ w vs

theorem eigen (τ : ℝ) (w a : ℂ) (vs : List ℂ) (t : ℝ) :
    applyQ τ vs (fun r => a*wave w r) t = a*gain τ w vs*wave w t := by
  induction vs generalizing t with
  | nil => simp [applyQ,gain]
  | cons v vs ih =>
    have h : wave w (t+τ) = wave w t * wave w τ := by
      simp [wave, mul_add, Complex.exp_add]
    simp only [applyQ, gain, ih, h]
    ring

theorem vanishes (τ : ℝ) (w : ℂ) (vs : List ℂ) (hw : w ∈ vs) :
    gain τ w vs = 0 := by
  induction vs with
  | nil => simp at hw
  | cons v vs ih =>
    rcases List.mem_cons.mp hw with hv | hv
    · simp [gain,hv]
    · simp [gain,ih hv]

theorem isolate (τ : ℝ) (w a : ℂ) (vs : List ℂ)
    (s : Finset ℂ) (b : ℂ → ℂ) (hs : ∀ v ∈ s, v ∈ vs) (t : ℝ) :
    applyQ τ vs (fun r => a*wave w r + ∑ v ∈ s, b v * wave v r) t =
    a*gain τ w vs*wave w t := by
  have lin (l : List ℂ) (x : ℝ) :
      applyQ τ l (fun r => a*wave w r + ∑ v ∈ s, b v * wave v r) x =
      applyQ τ l (fun r => a*wave w r) x +
      ∑ v ∈ s, applyQ τ l (fun r => b v * wave v r) x := by
    induction l generalizing x with
    | nil => rfl
    | cons v l ih =>
      simp only [applyQ, ih, Finset.sum_sub_distrib, ← Finset.mul_sum]
      ring
  rw [lin, eigen, Finset.sum_eq_zero]
  · simp
  · intro v hv
    rw [eigen, vanishes τ v vs (hs v hv)]
    simp

theorem gainBound (τ η : ℝ) (w : ℂ) (vs : List ℂ) (hp : 0 ≤ η)
    (h : ∀ v ∈ vs, η ≤ ‖wave w τ - wave v τ‖) :
    η^vs.length ≤ ‖gain τ w vs‖ := by
  induction vs with
  | nil => simp [gain]
  | cons v vs ih =>
    rw [gain, norm_mul, List.length_cons, pow_succ']
    exact mul_le_mul (h v (by simp)) (ih (fun x hx => h x (by simp [hx])))
      (by positivity) (norm_nonneg _)

theorem smallExp (z : ℂ) (hz : ‖z‖ ≤ 1/4) :
    ‖z‖/2 ≤ ‖Complex.exp z - 1‖ := by
  have h := Complex.norm_exp_sub_one_sub_id_le (x := z) (by linarith)
  have h' := norm_sub_norm_le z (Complex.exp z - 1)
  rw [norm_sub_rev z] at h'
  nlinarith [norm_nonneg z]

#print axioms isolate
#print axioms gainBound
#print axioms smallExp
end
end PaperIII

namespace PaperIII
theorem separation (τ η : ℝ) (w v : ℂ) (ht : 0 ≤ τ)
    (hd : η ≤ ‖w-v‖) (hs : ‖(w-v)*(τ:ℂ)‖ ≤ 1/4)
    (hv : 1/2 ≤ ‖wave v τ‖) :
    τ*η/4 ≤ ‖wave w τ - wave v τ‖ := by
  have e : wave w τ - wave v τ = wave v τ * (Complex.exp ((w-v)*(τ:ℂ)) - 1) := by
    unfold wave
    rw [mul_sub, ← Complex.exp_add, mul_one]
    ring_nf
  rw [e, norm_mul]
  have h := smallExp _ hs
  rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg ht] at h
  have h1 := mul_le_mul_of_nonneg_right hd ht
  have h2 := mul_le_mul_of_nonneg_right hv (norm_nonneg (Complex.exp ((w-v)*(τ:ℂ))-1))
  linarith
#print axioms separation
end PaperIII

#print axioms PaperIII.eigen
#print axioms PaperIII.vanishes
