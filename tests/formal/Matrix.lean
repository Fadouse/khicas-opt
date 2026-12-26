import Std

/- An entry is one left coefficient paired with the right row's value at
   an arbitrary column. All arithmetic in this file is unbounded. -/
namespace Matrix

abbrev Term := Int × Int

def value (a : Term) := a.1 * a.2

def dot : List Term → Int
  | [] => 0
  | a :: rest => value a + dot rest

-- The row kernel drops a leading zero and consumes at most two nonzero
-- coefficients at a time. A zero second coefficient is consumed immediately.
def drive (s : Int) : List Term → Int
  | [] => s
  | [a] => if a.1 = 0 then s else s + value a
  | a :: b :: rest =>
    if a.1 = 0 then drive s (b :: rest)
    else if b.1 = 0 then drive (s + value a) rest
    else drive (s + (value a + value b)) rest

theorem drive_exact (s : Int) (xs : List Term) : drive s xs = s + dot xs := by
  cases xs with
  | nil => simp [drive, dot]
  | cons a rest =>
    cases rest with
    | nil =>
      simp only [drive, dot, value, Int.add_zero]
      split
      · rename_i hz
        simp [hz]
      · rfl
    | cons b tail =>
      rw [drive]
      split
      · rename_i hz
        rw [drive_exact s (b :: tail)]
        simp [dot, value, hz]
      split
      · rename_i hz
        rw [drive_exact _ tail]
        simp [dot, value, hz, Int.add_assoc]
      · rw [drive_exact _ tail]
        simp [dot, Int.add_assoc]
termination_by xs.length

theorem dot_append (xs ys : List Term) : dot (xs ++ ys) = dot xs + dot ys := by
  induction xs with
  | nil => simp [dot]
  | cons a l ih => simp only [List.cons_append, dot, ih, Int.add_assoc]

def Bounded (l r : Nat) (xs : List Term) :=
  ∀ a ∈ xs, a.1.natAbs ≤ l ∧ a.2.natAbs ≤ r

theorem term_bound {a : Term} {l r : Nat}
    (h : a.1.natAbs ≤ l ∧ a.2.natAbs ≤ r) : (value a).natAbs ≤ l*r := by
  rw [value, Int.natAbs_mul]
  exact Nat.mul_le_mul h.1 h.2

theorem dot_bound {xs : List Term} {l r : Nat} (h : Bounded l r xs) :
    (dot xs).natAbs ≤ xs.length * (l*r) := by
  induction xs with
  | nil => simp [dot]
  | cons a rest ih =>
    have h₁ := term_bound (h a (by simp))
    have h₂ := ih (fun b hb => h b (by simp [hb]))
    rw [dot, List.length_cons, Nat.add_mul, Nat.one_mul, Nat.add_comm]
    exact Nat.le_trans (Int.natAbs_add_le _ _) (Nat.add_le_add h₁ h₂)

-- With a zero input bound the checked, zero-filled destination is final.
theorem zero_product {xs : List Term} {l r : Nat}
    (h : Bounded l r xs) (zero : l = 0 ∨ r = 0) : dot xs = 0 := by
  have bound := dot_bound h
  rcases zero with h₀ | h₀ <;> simp [h₀] at bound <;> exact bound

theorem partial_bound {xs : List Term} {l r n : Nat}
    (h : Bounded l r xs) (hlen : xs.length ≤ n) (fit : (l*r)*n ≤ 2147483647) :
    (dot xs).natAbs ≤ 2147483647 := by
  rw [Nat.mul_comm (l*r) n] at fit
  exact Nat.le_trans (dot_bound h) (Nat.le_trans (Nat.mul_le_mul_right _ hlen) fit)

theorem prefix_exact {xs : List Term} {l r n : Nat}
    (h : Bounded l r xs) (hlen : xs.length ≤ n) (fit : (l*r)*n ≤ 2147483647) :
    drive 0 xs = dot xs ∧ (drive 0 xs).natAbs ≤ 2147483647 := by
  rw [drive_exact, Int.zero_add]
  exact ⟨rfl, partial_bound h hlen fit⟩

-- These four inequalities are the signed preconditions in row_cell.c.
theorem pair_safe {xs : List Term} {a b : Term} {l r n : Nat}
    (h : Bounded l r (xs ++ [a,b])) (hlen : xs.length + 2 ≤ n)
    (fit : (l*r)*n ≤ 2147483647) :
    (value a).natAbs ≤ 2147483647 ∧ (value b).natAbs ≤ 2147483647 ∧
    (value a + value b).natAbs ≤ 2147483647 ∧
    (dot xs + (value a + value b)).natAbs ≤ 2147483647 := by
  have ht : l*r ≤ 2147483647 := Nat.le_trans
    (Nat.le_mul_of_pos_right (l*r) (by omega : n > 0)) fit
  have hs : Bounded l r [a,b] := fun t hm => h t (List.mem_append_right xs hm)
  have hp := partial_bound hs (n := n) (by simp; omega) fit
  have ha := partial_bound h (n := n) (by simpa using hlen) fit
  rw [dot_append] at ha
  simp only [dot, Int.add_zero] at hp ha
  exact ⟨Nat.le_trans (term_bound (hs a (by simp))) ht,
         Nat.le_trans (term_bound (hs b (by simp))) ht, hp, ha⟩

theorem single_safe {xs : List Term} {a : Term} {l r n : Nat}
    (h : Bounded l r (xs ++ [a])) (hlen : xs.length + 1 ≤ n)
    (fit : (l*r)*n ≤ 2147483647) :
    (value a).natAbs ≤ 2147483647 ∧ (dot xs + value a).natAbs ≤ 2147483647 := by
  have ht : l*r ≤ 2147483647 := Nat.le_trans
    (Nat.le_mul_of_pos_right (l*r) (by omega : n > 0)) fit
  have ha := partial_bound h (n := n) (by simpa using hlen) fit
  rw [dot_append] at ha
  simp only [dot, Int.add_zero] at ha
  exact ⟨Nat.le_trans (term_bound (h a (by simp))) ht, ha⟩

-- SH4 computes the two 32x32 products separately. The low product
-- contributes a carry to the upper limb of the 96-bit bound.
theorem wide_guard (n hi lo : Nat) :
    hi*n*4294967296 + lo*n = n*(hi*4294967296 + lo) ∧
    (hi*n + lo*n/4294967296 ≤ 2147483647 ↔
      n*(hi*4294967296 + lo) ≤ 9223372036854775807) := by
  have h : hi*n*4294967296 + lo*n = n*(hi*4294967296 + lo) := by
    rw [Nat.mul_add]
    ac_rfl
  refine ⟨h, ?_⟩
  rw [← h]
  omega

-- Each prefix includes at most n terms. The summation order is the
-- order of the coefficients in the input row, with no dropped signs.
theorem wide_safe {xs : List Term} {a : Term} {l r n : Nat}
    (h : Bounded l r (xs ++ [a])) (hlen : xs.length + 1 ≤ n)
    (fit : (l*r)*n ≤ 9223372036854775807) :
    (value a).natAbs ≤ 9223372036854775807 ∧
    (dot xs + value a).natAbs ≤ 9223372036854775807 := by
  have ht := Nat.le_trans (Nat.le_mul_of_pos_right (l*r) (by omega : n > 0)) fit
  have ha := dot_bound h
  rw [dot_append, List.length_append, List.length_singleton, dot, dot, Int.add_zero] at ha
  rw [Nat.mul_comm (l*r) n] at fit
  exact ⟨Nat.le_trans (term_bound (h a (by simp))) ht,
         Nat.le_trans ha (Nat.le_trans (Nat.mul_le_mul_right _ hlen) fit)⟩

-- Both lanes use this bound independently. INT64_MIN is available to
-- signal an interrupted pair and cannot collide with a completed sum.
theorem wide_sentinel {xs : List Term} {l r n : Nat}
    (h : Bounded l r xs) (hlen : xs.length ≤ n) (fit : (l*r)*n ≤ 9223372036854775807) :
    dot xs ≠ -9223372036854775808 := by
  rw [Nat.mul_comm (l*r) n] at fit
  have hb := Nat.le_trans (dot_bound h) (Nat.le_trans (Nat.mul_le_mul_right _ hlen) fit)
  omega

-- A structural justification for the tag filters in cas_visit.inc.
-- A walker state can include the accumulated list and any early exit.
theorem skip_inert {α σ : Type} (keep : α → Bool) (step : σ → α → σ)
    (inert : ∀ s a, keep a = false → step s a = s) (s : σ) (xs : List α) :
    (xs.filter keep).foldl step s = xs.foldl step s := by
  induction xs generalizing s with
  | nil => rfl
  | cons a tail ih =>
    cases h : keep a with
    | false => simp [h, inert s a h, ih]
    | true => simp [h, ih]

end Matrix
