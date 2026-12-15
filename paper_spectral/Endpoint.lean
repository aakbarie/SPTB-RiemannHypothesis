import Average
namespace PaperIII
noncomputable section
def endpoint (C : ℝ) (k : ℤ) :=
  C * Real.log (2+|(k:ℝ)|) / (1+|(k:ℝ)|)

lemma endMajorant (C : ℝ) (hc : 0 ≤ C) (k : ℤ) :
    (endpoint C k)^2 ≤ (8*C)^2 * (1 / |(k:ℝ)+1/2| ^ (3/2:ℝ)) := by
  let x := 2+|(k:ℝ)|
  have hx : 0 < x := by unfold x; positivity
  have hy : 0 < |(k:ℝ)+1/2| := by
    apply abs_pos.mpr
    rcases le_or_gt 0 k with h|h
    · have hh : 0 ≤ (k:ℝ) := by exact_mod_cast h
      linarith
    · have hh : (k:ℝ) ≤ -1 := by exact_mod_cast (show k ≤ -1 by omega)
      linarith
  have hz : |(k:ℝ)+1/2| ≤ x := by
    unfold x
    linarith [abs_add_le (k:ℝ) (1/2),abs_of_pos (by norm_num : (0:ℝ)<1/2)]
  have hl := Real.log_le_rpow_div hx.le (by norm_num : (0:ℝ)<1/4)
  have hn : 0 ≤ Real.log x := Real.log_nonneg (by unfold x; linarith [abs_nonneg (k:ℝ)])
  have h : endpoint C k ≤ 8*C*x^(1/4:ℝ)/x := by
    change C*Real.log x/(1+|(k:ℝ)|) ≤ _
    have he : x ≤ 2*(1+|(k:ℝ)|) := by unfold x; linarith [abs_nonneg (k:ℝ)]
    rw [div_le_div_iff₀ (by positivity) hx]
    rw [le_div_iff₀ (by norm_num : (0:ℝ)<1/4)] at hl
    calc
      _ ≤ C*Real.log x*(2*(1+|(k:ℝ)|)) := mul_le_mul_of_nonneg_left he (by positivity)
      _ = Real.log x*(1/4)*(8*C*(1+|(k:ℝ)|)) := by ring
      _ ≤ x^(1/4:ℝ)*(8*C*(1+|(k:ℝ)|)) := mul_le_mul_of_nonneg_right hl (by positivity)
      _ = _ := by ring
  refine (pow_le_pow_left₀ (div_nonneg (mul_nonneg hc hn) (by positivity)) h 2).trans ?_
  rw [div_pow,mul_pow,mul_div_assoc]
  apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
  refine le_trans (le_of_eq ?_) (one_div_le_one_div_of_le
    (by positivity : 0 < |(k:ℝ)+1/2|^(3/2:ℝ)) (Real.rpow_le_rpow hy.le hz (by norm_num)))
  rw [div_eq_div_iff (by positivity) (by positivity),one_mul,← Real.rpow_mul_natCast hx.le,
    ← Real.rpow_add hx]
  norm_num

lemma endSq (C : ℝ) (hc : 0 ≤ C) : Summable fun k => (endpoint C k)^2 :=
  Summable.of_nonneg_of_le (fun _ => sq_nonneg _) (endMajorant C hc)
    (((Real.summable_one_div_int_add_rpow (1/2) (3/2)).mpr (by norm_num)).mul_left _)

end
end PaperIII

#print axioms PaperIII.endMajorant
#print axioms PaperIII.endSq
