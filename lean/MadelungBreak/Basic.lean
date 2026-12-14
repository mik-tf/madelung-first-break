/-!
# Madelung first break: basic definitions and order lemmas

Standalone Lean 4, core only (no Mathlib).  The ordered ring R is abstract: it is any
commutative ring with a linear order compatible with the ring operations (the classes of
core Lean grind).  The real numbers are one instance; so is Rat.
-/
open Lean.Grind

attribute [instance] Lean.Grind.Semiring.natCast

namespace MadelungBreak

/-- One tabulated level: quantum numbers (n, l), the integer bracket [lo, hi] for the
threshold coupling G(n,l) in units of 10^-12, and A, the integer lower bound for
w_hi * S * 10^12 (tail data). -/
structure Lev where
  n : Nat
  l : Nat
  lo : Nat
  hi : Nat
  A : Nat
  deriving Repr, DecidableEq

def Mscale : Nat := 1000000000000
def S : Nat := 4900
def S2 : Nat := S * S

/-- Madelung order: smaller n+l first, ties broken by smaller n. -/
def madeOrd (e f : Lev) : Prop :=
  e.n + e.l < f.n + f.l ∨ (e.n + e.l = f.n + f.l ∧ e.n < f.n)

instance (e f : Lev) : Decidable (madeOrd e f) := by unfold madeOrd; infer_instance

/-- Threshold coupling as a predicate (no infimum): g is the point where the Sturm count
of zeros crosses k + 1. -/
def IsThreshold {R : Type} [LE R] [LT R] (nu : Nat → R → Nat) (l k : Nat) (g : R) : Prop :=
  (∀ G : R, G < g → nu l G ≤ k) ∧ (∀ G : R, g < G → k + 1 ≤ nu l G)

section Ring
variable {R : Type} [CommRing R] [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R]
  [OrderedRing R]

theorem lecancel (x y k : R) (hk : 0 < k) (h : x * k ≤ y * k) : x ≤ y := by
  refine Classical.byContradiction fun hc => ?_
  have := OrderedRing.mul_lt_mul_of_pos_right (show y < x by grind) hk
  grind

theorem ltcancel (x y k : R) (hk : 0 < k) (h : x * k < y * k) : x < y := by
  refine Classical.byContradiction fun hc => ?_
  rcases Classical.em (y < x) with h1 | h1
  · have := OrderedRing.mul_lt_mul_of_pos_right h1 hk
    grind
  · have : x = y := by grind
    grind

theorem cast_nonneg (d : Nat) : (0 : R) ≤ (d : R) := by
  induction d with
  | zero => grind
  | succ d ih => have : ((d + 1 : Nat) : R) = (d : R) + 1 := by grind
                 have : (0 : R) < 1 := by grind
                 grind

theorem cast_lt (m n : Nat) (h : m < n) : (m : R) < (n : R) := by
  obtain ⟨d, rfl⟩ : ∃ d, n = m + d + 1 := ⟨n - m - 1, by omega⟩
  have h1 : ((m + d + 1 : Nat) : R) = (m : R) + (d : R) + 1 := by grind
  have h2 := cast_nonneg (R := R) d
  have : (0 : R) < 1 := by grind
  grind

theorem cast_le (m n : Nat) (h : m ≤ n) : (m : R) ≤ (n : R) := by
  rcases Nat.lt_or_eq_of_le h with h | rfl
  · have := cast_lt (R := R) m n h; grind
  · grind

/-- Grid: sc n is the real number n / 10^12. -/
structure Grid (R : Type) [CommRing R] where
  sc : Nat → R
  sc_mul : ∀ n, sc n * (Mscale : R) = (n : R)

theorem Mpos : (0 : R) < (Mscale : R) := by
  have := cast_lt (R := R) 0 Mscale (by decide)
  grind

theorem Grid.lt (g : Grid R) {a b : Nat} (h : a < b) : g.sc a < g.sc b := by
  have h1 := cast_lt (R := R) a b h
  have := g.sc_mul a
  have := g.sc_mul b
  exact ltcancel _ _ _ (Mpos (R := R)) (by grind)

/-- Bracket lemmas: counts at the two ends of a bracket pin down the threshold. -/
theorem thr_ge {nu : Nat → R → Nat} {l k : Nat} {g : R} (h : IsThreshold nu l k g)
    {G : R} (hG : nu l G ≤ k) : G ≤ g := by
  refine Classical.byContradiction fun hc => ?_
  have := h.2 G (by grind)
  omega

theorem thr_le {nu : Nat → R → Nat} {l k : Nat} {g : R} (h : IsThreshold nu l k g)
    {G : R} (hG : k + 1 ≤ nu l G) : g ≤ G := by
  refine Classical.byContradiction fun hc => ?_
  have := h.1 G (by grind)
  omega

end Ring
end MadelungBreak
