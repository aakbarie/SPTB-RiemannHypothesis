import Std

/- Paper III v2, Section 9. X is a class of inputs. E and D denote entire
histories. The analytic examples and edge decoder enter as hypotheses.
Refinement is defined by equality on fibers, hence on attained outputs. -/
namespace PaperIII
variable {X A B C Y : Type}

def Refines (r : X → A) (q : X → B) : Prop :=
  ∀ x y, r x = r y → q x = q y

def pair (e : X → A) (g : X → B) (x : X) := (e x, g x)

theorem least (r : X → Y) (e : X → A) (g : X → B) :
    Refines r (pair e g) ↔ Refines r e ∧ Refines r g := by
  constructor
  · intro h
    exact ⟨fun x y p => congrArg Prod.fst (h x y p),
           fun x y p => congrArg Prod.snd (h x y p)⟩
  · exact fun h x y p => Prod.ext (h.1 x y p) (h.2 x y p)

theorem unique_on_range (r : X → Y) (e : X → A) (g : X → B)
    (u : Y → A) (v : Y → B) (f : Y → A × B)
    (hu : ∀ x, u (r x) = e x) (hv : ∀ x, v (r x) = g x)
    (hf : ∀ x, f (r x) = pair e g x) :
    ∀ y, (∃ x, r x = y) → f y = (u y, v y) := by
  rintro y ⟨x, rfl⟩
  rw [hf, hu, hv]
  rfl

theorem strict_chain (e : X → A) (g : X → B) (d : X → C)
    (decode : Refines g d) (x y z : X)
    (exy : e x = e y) (dxy : d x ≠ d y)
    (eyz : e y = e z) (dyz : d y = d z) (gyz : g y ≠ g z) :
    Refines (pair e g) (pair e d) ∧ ¬ Refines (pair e d) (pair e g) ∧
    Refines (pair e d) e ∧ ¬ Refines e (pair e d) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro a b h
    exact Prod.ext (congrArg (@Prod.fst A B) h) (decode a b (congrArg Prod.snd h))
  · intro h
    exact gyz (congrArg Prod.snd (h y z (Prod.ext eyz dyz)))
  · exact fun a b h => congrArg Prod.fst h
  · exact fun h => dxy (congrArg Prod.snd (h x y exy))

#print axioms least
#print axioms unique_on_range
#print axioms strict_chain
end PaperIII
