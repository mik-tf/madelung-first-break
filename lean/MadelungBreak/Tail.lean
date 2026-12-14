import MadelungBreak.Basic
/-!
# Tail lemma algebra (S = 4900)

Beyond s = S the Riccati variable is compared with a*, the lower root of a^2 - a = c,
where c * S^2 = L * S^2 - 144 * G.  Here: the purely algebraic part.
-/
open Lean.Grind

namespace MadelungBreak
section Ring
variable {R : Type} [CommRing R] [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R]
  [OrderedRing R]

/-- The lower root a2 of a^2 - a = c lies below any a that passes the test
(1 <= 2a) or (a^2 - a <= c). -/
theorem tail_root (a a2 c : R) (hroot : a2 * a2 - a2 = c) (hlow : a2 + a2 ≤ 1)
    (h : 1 ≤ a + a ∨ a * a - a ≤ c) : a2 ≤ a := by
  rcases h with h | h
  · grind
  · refine Classical.byContradiction fun hc => ?_
    have hu : (0 : R) < a2 - a := by grind
    have hv : (0 : R) < 1 - a - a2 := by grind
    have := OrderedRing.mul_lt_mul_of_pos_left hu hv
    grind

theorem pos_S2 : (0 : R) < (S2 : R) := by
  have := cast_lt (R := R) 0 S2 (by decide); grind

/-- Integer data (A, Gn on the 10^-12 grid) to the real test. -/
theorem tail_nat (g : Grid R) (A Gn L : Nat) (a c : R) (ha : a = g.sc A)
    (hc : c * (S2 : R) = (L : R) * (S2 : R) - 144 * g.sc Gn)
    (hcrit : Mscale ≤ 2 * A ∨
      A * A * S2 + 144 * Gn * Mscale ≤ A * Mscale * S2 + L * Mscale * Mscale * S2) :
    1 ≤ a + a ∨ a * a - a ≤ c := by
  have hM := Mpos (R := R)
  have hS := pos_S2 (R := R)
  have e1 := g.sc_mul A
  have e2 := g.sc_mul Gn
  rcases hcrit with h | h
  · left
    have := cast_le (R := R) _ _ h
    have h3 : (1 : R) * (Mscale : R) ≤ (a + a) * (Mscale : R) := by grind
    exact lecancel _ _ _ hM h3
  · right
    have := cast_le (R := R) _ _ h
    have hMM : (0 : R) < (Mscale : R) * (Mscale : R) * (S2 : R) := by
      have h1 := OrderedRing.mul_lt_mul_of_pos_left hM hM
      have h2 := OrderedRing.mul_lt_mul_of_pos_left hS (show (0 : R) < (Mscale : R) * (Mscale : R) by grind)
      grind
    have h5 : (A : R) * A * S2 + 144 * Gn * Mscale ≤ A * Mscale * S2 + L * Mscale * Mscale * S2 := by
      grind
    subst ha
    have q1 : (g.sc A * g.sc A - g.sc A) * ((Mscale : R) * (Mscale : R) * (S2 : R))
        = (A : R) * A * S2 - A * Mscale * S2 := by
      have : (g.sc A * (Mscale : R)) * (g.sc A * (Mscale : R)) * (S2 : R)
          - (g.sc A * (Mscale : R)) * (Mscale : R) * (S2 : R)
          = (A : R) * A * S2 - A * Mscale * S2 := by rw [e1]
      grind
    have q2 : c * ((Mscale : R) * (Mscale : R) * (S2 : R))
        = (L : R) * Mscale * Mscale * S2 - 144 * Gn * Mscale := by
      have : (c * (S2 : R)) * (Mscale : R) * (Mscale : R)
          = ((L : R) * (S2 : R) - 144 * g.sc Gn) * (Mscale : R) * (Mscale : R) := by rw [hc]
      have : (g.sc Gn * (Mscale : R)) * (Mscale : R) = (Gn : R) * Mscale := by rw [e2]
      grind
    have h4 : (g.sc A * g.sc A - g.sc A) * ((Mscale : R) * (Mscale : R) * (S2 : R))
        ≤ c * ((Mscale : R) * (Mscale : R) * (S2 : R)) := by grind
    exact lecancel _ _ _ hMM h4

end Ring
end MadelungBreak
