import MadelungBreak.Tail
import MadelungBreak.Table
/-!
# Theorems A and B (Madelung order and the first break)

Everything about the Thomas-Fermi operator that is not pure order/arithmetic enters through
the fields of Setup, each one a named hypothesis (see lean/README.md).
-/
open Lean.Grind

namespace MadelungBreak

def L30 : List Lev := table.filter (fun e => decide (e.n + e.l ≤ 10))
def L42 : List Lev := table.filter (fun e => decide (e.n + e.l ≤ 12))

/-- Integer test of the tail lemma for one row. -/
def tailOK (e : Lev) : Prop :=
  Mscale ≤ 2 * e.A ∨
    e.A * e.A * S2 + 144 * e.hi * Mscale ≤ e.A * Mscale * S2 + (e.l * (e.l + 1)) * Mscale * Mscale * S2

instance (e : Lev) : Decidable (tailOK e) := by unfold tailOK; infer_instance

section Ring
variable {R : Type} [CommRing R] [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R]
  [OrderedRing R]

/-- c * S^2 = L * S^2 - 144 * G with G the upper end of the bracket. -/
def IsC (g : Grid R) (e : Lev) (c : R) : Prop :=
  c * (S2 : R) = ((e.l * (e.l + 1) : Nat) : R) * (S2 : R) - 144 * g.sc e.hi

/-- The named hypotheses on the Thomas-Fermi atom.  Nothing here is proved in Lean:
these are the interval-arithmetic and Sturm-theory inputs of the paper. -/
structure Setup (R : Type) [CommRing R] [LE R] [LT R] where
  grid : Grid R
  /-- Sturm count: number of zeros of the regular solution of H_l(G). -/
  nu : Nat → R → Nat
  /-- Same count truncated to s <= S. -/
  nuS : Nat → R → Nat
  /-- Threshold couplings. -/
  G : Nat → Nat → R
  thr : ∀ n l, l < n → IsThreshold nu l (n - l - 1) (G n l)
  /-- Lemma 4: G is monotone in n_r = n - l - 1 and in l. -/
  mono : ∀ n l n2 l2, l < n → l2 < n2 → n - l ≤ n2 - l2 → l ≤ l2 → G n l ≤ G n2 l2
  /-- 640-bit/Arb bracket-end evaluation, lower end: truncated count at lo is at most k. -/
  lo_trunc : ∀ e ∈ table, nuS e.l (grid.sc e.lo) ≤ e.n - e.l - 1
  /-- 640-bit/Arb bracket-end evaluation, upper end: count at hi is at least k + 1. -/
  hi_count : ∀ e ∈ table, e.n - e.l ≤ nu e.l (grid.sc e.hi)
  /-- Lower enclosure of the Riccati variable w S at s = S for the upper bracket end. -/
  aS : Lev → R
  encl : ∀ e ∈ table, grid.sc e.A ≤ aS e
  /-- Riccati/Sturm comparison beyond S: if every lower root a* of a^2 - a = c is at most
  aS, the full count at lo equals the truncated one (no zeros beyond S). -/
  tail_comp : ∀ e ∈ table,
    (∀ c a2, IsC grid e c → a2 * a2 - a2 = c → a2 + a2 ≤ 1 → a2 ≤ aS e) →
    nu e.l (grid.sc e.lo) ≤ nuS e.l (grid.sc e.lo)

variable (s : Setup R)

/-- Data checks (pure computation on the table). -/
theorem table_ok : table.all (fun e => decide (e.l < e.n) && decide (tailOK e)
    && decide (576 * e.hi ≤ S2 * Mscale)) = true := by decide +kernel

theorem lt_of_mem {e : Lev} (he : e ∈ table) : e.l < e.n := by
  have := List.all_eq_true.1 table_ok e he
  simp at this; exact this.1.1

theorem tail_of_mem {e : Lev} (he : e ∈ table) : tailOK e := by
  have := List.all_eq_true.1 table_ok e he
  simp at this; exact this.1.2

/-- Tail lemma: every lower root is below the enclosure. -/
theorem tail_applies {e : Lev} (he : e ∈ table) :
    ∀ c a2, IsC s.grid e c → a2 * a2 - a2 = c → a2 + a2 ≤ 1 → a2 ≤ s.aS e := by
  intro c a2 hc hr hl
  have h1 := tail_nat s.grid e.A e.hi (e.l * (e.l + 1)) (s.grid.sc e.A) c rfl hc (tail_of_mem he)
  have h2 := tail_root (s.grid.sc e.A) a2 c hr hl h1
  have := s.encl e he
  grind

theorem lo_le_G {e : Lev} (he : e ∈ table) : s.grid.sc e.lo ≤ s.G e.n e.l := by
  have h1 := s.tail_comp e he (tail_applies s he)
  have h2 := s.lo_trunc e he
  have := lt_of_mem he
  exact thr_ge (s.thr e.n e.l this) (show s.nu e.l (s.grid.sc e.lo) ≤ e.n - e.l - 1 by omega)

theorem G_le_hi {e : Lev} (he : e ∈ table) : s.G e.n e.l ≤ s.grid.sc e.hi := by
  have := lt_of_mem he
  have h := s.hi_count e he
  exact thr_le (s.thr e.n e.l this) (show e.n - e.l - 1 + 1 ≤ s.nu e.l (s.grid.sc e.hi) by omega)

/-- Core ordering step: disjoint brackets order the thresholds. -/
theorem G_lt {e f : Lev} (he : e ∈ table) (hf : f ∈ table) (h : e.hi < f.lo) :
    s.G e.n e.l < s.G f.n f.l := by
  have h1 := G_le_hi s he
  have h2 := lo_le_G s hf
  have h3 := s.grid.lt h
  grind

/-! ### Enumeration of the N <= 10 levels -/

theorem L30_length : L30.length = 30 := by decide +kernel

theorem L30_sound : ∀ e ∈ L30, e ∈ table ∧ e.l < e.n ∧ e.n + e.l ≤ 10 := by
  intro e he
  simp only [L30, List.mem_filter, decide_eq_true_eq] at he
  exact ⟨he.1, lt_of_mem he.1, he.2⟩

theorem L30_complete : ∀ n l, l < n → n + l ≤ 10 → ∃ e ∈ L30, e.n = n ∧ e.l = l := by
  have h : (List.range 11).all (fun n => (List.range n).all (fun l =>
      !decide (n + l ≤ 10) || L30.any (fun e => e.n == n && e.l == l))) = true := by
    decide +kernel
  intro n l hl hn
  have h1 := (List.all_eq_true.1 h) n (List.mem_range.2 (by omega))
  have h2 := (List.all_eq_true.1 h1) l (List.mem_range.2 hl)
  simp [hn] at h2
  obtain ⟨e, he, h3, h4⟩ := h2
  exact ⟨e, he, h3, h4⟩

theorem L30_nodup : (L30.all fun e => L30.all fun f =>
    decide (e.n = f.n ∧ e.l = f.l → e = f)) = true := by decide +kernel

/-! ### Enumeration of the N <= 12 levels -/

theorem L42_length : L42.length = 42 := by decide +kernel

theorem L42_sound : ∀ e ∈ L42, e ∈ table ∧ e.l < e.n ∧ e.n + e.l ≤ 12 := by
  intro e he
  simp only [L42, List.mem_filter, decide_eq_true_eq] at he
  exact ⟨he.1, lt_of_mem he.1, he.2⟩

theorem L42_complete : ∀ n l, l < n → n + l ≤ 12 → ∃ e ∈ L42, e.n = n ∧ e.l = l := by
  have h : (List.range 13).all (fun n => (List.range n).all (fun l =>
      !decide (n + l ≤ 12) || L42.any (fun e => e.n == n && e.l == l))) = true := by
    decide +kernel
  intro n l hl hn
  have h1 := (List.all_eq_true.1 h) n (List.mem_range.2 (by omega))
  have h2 := (List.all_eq_true.1 h1) l (List.mem_range.2 hl)
  simp [hn] at h2
  obtain ⟨e, he, h3, h4⟩ := h2
  exact ⟨e, he, h3, h4⟩

theorem L42_nodup : (L42.all fun e => L42.all fun f =>
    decide (e.n = f.n ∧ e.l = f.l → e = f)) = true := by decide +kernel

/-! ### Theorem A -/

theorem pairs30 : (L30.all fun e => L30.all fun f =>
    decide (madeOrd e f → e.hi < f.lo)) = true := by decide +kernel

theorem total30 : (L30.all fun e => L30.all fun f =>
    decide ((e.n = f.n ∧ e.l = f.l) ∨ madeOrd e f ∨ madeOrd f e)) = true := by decide +kernel

/-- Theorem A: every pair of the 30 levels with N <= 10 is in exact Madelung order. -/
theorem theoremA {e f : Lev} (he : e ∈ L30) (hf : f ∈ L30) (h : madeOrd e f) :
    s.G e.n e.l < s.G f.n f.l := by
  have h1 := (List.all_eq_true.1 ((List.all_eq_true.1 pairs30) e he)) f hf
  simp only [decide_eq_true_eq] at h1
  exact G_lt s (L30_sound e he).1 (L30_sound f hf).1 (h1 h)

/-- Theorem A, converse form: for distinct levels the order of thresholds IS the Madelung
order (so the 30 thresholds are strictly increasing along the Madelung filling). -/
theorem theoremA_iff {e f : Lev} (he : e ∈ L30) (hf : f ∈ L30) (hne : ¬ (e.n = f.n ∧ e.l = f.l)) :
    s.G e.n e.l < s.G f.n f.l ↔ madeOrd e f := by
  have h1 := (List.all_eq_true.1 ((List.all_eq_true.1 total30) e he)) f hf
  simp only [decide_eq_true_eq] at h1
  constructor
  · intro h
    rcases h1 with h1 | h1 | h1
    · exact absurd h1 hne
    · exact h1
    · have := theoremA s hf he h1
      grind
  · exact theoremA s he hf

/-! ### Theorem B: the first break -/

theorem B1_data : (table.all fun e => table.all fun f =>
    decide (e.n = 7 ∧ e.l = 5 ∧ f.n = 11 ∧ f.l = 0 → e.hi < f.lo)) = true := by decide +kernel

theorem has_level (n l : Nat) (hn : n = 7 ∧ l = 5 ∨ n = 11 ∧ l = 0 ∨ n = 8 ∧ l = 4) :
    ∃ e ∈ table, e.n = n ∧ e.l = l := by
  have h : ∃ e ∈ table, (e.n = 7 ∧ e.l = 5) := by decide +kernel
  have h2 : ∃ e ∈ table, (e.n = 11 ∧ e.l = 0) := by decide +kernel
  have h3 : ∃ e ∈ table, (e.n = 8 ∧ e.l = 4) := by decide +kernel
  rcases hn with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · exact h
  · exact h2
  · exact h3

/-- B1: the level 7h lies strictly below 11s, although Madelung puts 11s (N=11) before
7h (N=12). -/
theorem theoremB1 : s.G 7 5 < s.G 11 0 := by
  obtain ⟨e, he, h1, h2⟩ := has_level 7 5 (Or.inl ⟨rfl, rfl⟩)
  obtain ⟨f, hf, h3, h4⟩ := has_level 11 0 (Or.inr (Or.inl ⟨rfl, rfl⟩))
  have := (List.all_eq_true.1 ((List.all_eq_true.1 B1_data) e he)) f hf
  simp only [decide_eq_true_eq] at this
  have := G_lt s he hf (this ⟨h1, h2, h3, h4⟩)
  rw [h1, h2, h3, h4] at this; exact this

theorem pairs42 : (L42.all fun e => L42.all fun f =>
    decide (madeOrd e f → e.hi < f.lo ∨ (e.n = 11 ∧ e.l = 0 ∧ f.n = 7 ∧ f.l = 5))) = true := by
  decide +kernel

/-- B3: among all 42 levels with N <= 12, the pair (11s, 7h) is the only Madelung
inversion; every other Madelung-ordered pair has strictly increasing thresholds. -/
theorem theoremB3 {e f : Lev} (he : e ∈ L42) (hf : f ∈ L42) (h : madeOrd e f)
    (hx : ¬ (e.n = 11 ∧ e.l = 0 ∧ f.n = 7 ∧ f.l = 5)) : s.G e.n e.l < s.G f.n f.l := by
  have h1 := (List.all_eq_true.1 ((List.all_eq_true.1 pairs42) e he)) f hf
  simp only [decide_eq_true_eq] at h1
  have hm : ∀ x ∈ L42, x ∈ table := fun x hx => (List.mem_filter.1 hx).1
  rcases h1 h with h1 | h1
  · exact G_lt s (hm e he) (hm f hf) h1
  · exact absurd h1 hx

/-- Reference levels for N >= 13: after clamping (n - l, l) to (12, 6), some tabulated
level at or below it in both coordinates is 8g or lies strictly above 8g. -/
def refOK (m l : Nat) : Bool :=
  table.any fun e => decide (e.n - e.l ≤ m) && decide (e.l ≤ l) &&
    ((decide (e.n = 8) && decide (e.l = 4)) ||
      table.any fun g => decide (g.n = 8) && decide (g.l = 4) && decide (g.hi < e.lo))

theorem ref_all : ((List.range 13).all fun m => (List.range 7).all fun l =>
    !(decide (1 ≤ m) && (decide (13 ≤ m + 2 * l) || (decide (m = 12) && decide (l = 0))))
      || refOK m l) = true := by decide +kernel

/-- B4: every level with N >= 13 lies at or above 8g, so 8g is the earliest possible
partner and the first break is not preceded by any other break. -/
theorem theoremB4 (n l : Nat) (hl : l < n) (hN : 13 ≤ n + l) : s.G 8 4 ≤ s.G n l := by
  have hcl : 1 ≤ min (n - l) 12 := by omega
  have hbd : min (n - l) 12 < 13 := by omega
  have hbd2 : min l 6 < 7 := by omega
  have hcase : 13 ≤ min (n - l) 12 + 2 * min l 6 ∨ (min (n - l) 12 = 12 ∧ min l 6 = 0) := by omega
  have h1 := (List.all_eq_true.1 ref_all) (min (n - l) 12) (List.mem_range.2 hbd)
  have h2 := (List.all_eq_true.1 h1) (min l 6) (List.mem_range.2 hbd2)
  have hg : (decide (1 ≤ min (n - l) 12) && (decide (13 ≤ min (n - l) 12 + 2 * min l 6) ||
      (decide (min (n - l) 12 = 12) && decide (min l 6 = 0)))) = true := by
    simp only [Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq]
    omega
  have hr : refOK (min (n - l) 12) (min l 6) = true := by
    rw [hg] at h2; simpa using h2
  simp only [refOK, List.any_eq_true, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at hr
  obtain ⟨e, he, ⟨hc1, hc2⟩, hc3⟩ := hr
  have hle := lt_of_mem he
  have hGe : s.G e.n e.l ≤ s.G n l :=
    s.mono e.n e.l n l hle hl (by omega) (by omega)
  have h8 : s.G 8 4 ≤ s.G e.n e.l := by
    rcases hc3 with ⟨h3, h4⟩ | ⟨g, hg, ⟨⟨h5, h6⟩, h7⟩⟩
    · rw [h3, h4]; exact Std.le_refl _
    · have := G_lt s hg he h7
      rw [h5, h6] at this; grind
  grind

end Ring
end MadelungBreak
