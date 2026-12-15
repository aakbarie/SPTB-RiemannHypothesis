import Rate

namespace PaperIII
open Filter Topology
noncomputable section
/- All data for a target on one cell. Its left endpoint is a.
   The integration interval ends at b + vs.length * τ. -/
structure CellData where
  f : ℝ → ℂ
  a : ℝ
  b : ℝ
  τ : ℝ
  δ : ℝ
  weight : ℝ
  w : ℂ
  c : ℂ
  vs : List ℂ
  s : Finset ℂ
  z : ℂ → ℂ

namespace CellData
variable (p : CellData)

def factor : ℝ :=
  p.weight*(p.b-p.a)*(‖p.c‖*(p.τ*p.δ/4)^p.vs.length)^2/9^p.vs.length

structure Valid (u S : ℝ) : Prop where
  cont : Continuous p.f
  interval : p.a < p.b
  shift : 0 < p.τ
  gap : 0 < p.δ
  wt : 0 < p.weight
  re : p.w.re = u
  positive : 0 ≤ u
  nonzero : p.c ≠ 0
  cover : ∀ v ∈ p.s, v ∈ p.vs
  expansion : ∀ t, p.f t = p.c * wave p.w t + ∑ v ∈ p.s, p.z v * wave v t
  bounded : ∀ v ∈ p.vs, 1/2 ≤ ‖wave v p.τ‖ ∧ ‖wave v p.τ‖ ≤ 2
  separated : ∀ v ∈ p.vs, p.δ ≤ ‖p.w-v‖ ∧ ‖(p.w-v)*(p.τ:ℂ)‖ ≤ 1/4
  dominated : p.weight * energy p.f p.a (p.b+p.vs.length*p.τ) ≤ S

theorem lower {u S : ℝ} (h : p.Valid u S) :
    0 < p.factor ∧ p.factor * Real.exp (2*u*p.a) ≤ 1+S := by
  constructor
  · have ha := sub_pos.mpr h.interval
    have hb := h.shift
    have hc := h.gap
    have hd := h.wt
    have he := norm_pos_iff.mpr h.nonzero
    unfold factor
    positivity
  · have H := oneCell p.f h.cont p.a p.b p.τ p.δ h.interval.le h.shift.le
      h.gap.le p.w p.c (h.re.symm ▸ h.positive) p.vs p.s p.z h.cover h.expansion
      h.bounded h.separated
    rw [h.re] at H
    exact prefactor _ _ _ _ _ _ _ _ _ h.wt.le H h.dominated
end CellData

/- Conditional rate theorem. The actual upper envelope, construction
   of the late cells and asymptotic control of their factors remain inputs. -/
theorem rateOfCertificates (S : ℝ → ℝ) (d : ℝ) (targets : Set ℝ)
    (approx : ∀ ε : ℝ, 0 < ε → ∃ u ∈ targets, d-ε < u)
    (hi : ∃ B : ℝ → ℝ, Tendsto (fun t => B t/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, 1+S t ≤ Real.exp (2*d*t+B t))
    (cells : ∀ u ∈ targets, u = 0 ∨ ∃ p : ℝ → CellData,
      Tendsto (fun t => (p t).a/t) atTop (𝓝 1) ∧
      Tendsto (fun t => Real.log (p t).factor/t) atTop (𝓝 0) ∧
      ∀ᶠ t in atTop, (p t).Valid u (S t))
    (nn : ∀ᶠ t in atTop, 0 ≤ S t) :
    Tendsto (rate S) atTop (𝓝 (2*d)) := by
  apply growthFromCells S d targets approx hi _ nn
  intro u hu
  rcases cells u hu with rfl | ⟨p,hp,hq,hv⟩
  · refine ⟨fun _ => 1, id, ?_, ?_, ?_⟩
    · exact tendsto_const_nhds.congr' (by
        filter_upwards [eventually_gt_atTop (0:ℝ)] with t ht
        exact (div_self ht.ne').symm)
    · simp
    · filter_upwards [nn] with t h
      simp [h]
  · exact ⟨fun t => (p t).factor, fun t => (p t).a, hp, hq,
      hv.mono (fun t h => (p t).lower h)⟩
#print axioms CellData.lower
#print axioms rateOfCertificates
end
end PaperIII
