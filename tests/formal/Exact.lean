import Std

/- Exact scalar fast paths. Naturals have no width bound. Int.tdiv models
   signed division with truncation toward zero, including negative inputs. -/
namespace Exact

def euclid (x y : Nat) : Nat :=
  if y < 2 then (if y = 0 then x else 1)
  else euclid y (x % y)
termination_by y
decreasing_by exact Nat.mod_lt x (by omega)

theorem euclid_correct (x y : Nat) : euclid x y = Nat.gcd x y := by
  induction y using Nat.strongRecOn generalizing x with
  | ind y ih =>
    rw [euclid]
    split
    · have : y = 0 ∨ y = 1 := by omega
      rcases this with rfl | rfl <;> simp
    · rw [ih _ (Nat.mod_lt x (by omega))]
      rw [Nat.gcd_comm x y, Nat.gcd_rec y x, Nat.gcd_comm (x % y)]

def common (n d : Nat) := if n < d then euclid d n else euclid n d

theorem common_correct (n d : Nat) : common n d = n.gcd d := by
  unfold common
  split
  · rw [euclid_correct, Nat.gcd_comm]
  · apply euclid_correct

abbrev Pair := Int × Int

def orient (p : Pair) : Pair := if p.2 < 0 then (-p.1, -p.2) else p

def divisor (p : Pair) := p.1.natAbs.gcd p.2.natAbs

def cancel (p : Pair) (g : Nat) : Pair := (p.1.tdiv g, p.2.tdiv g)

def reduce (p : Pair) : Pair :=
  let q := orient p
  let g := common q.1.natAbs q.2.natAbs
  if g = 1 then q else cancel q g

def Canonical (p : Pair) := 0 < p.2 ∧ divisor p = 1

-- The raw pair is a single nonzero integer multiple of the returned pair.
def Represents (p raw : Pair) :=
  ∃ k : Int, k ≠ 0 ∧ raw.1 = p.1 * k ∧ raw.2 = p.2 * k

theorem represents_refl (p : Pair) : Represents p p := by
  exact ⟨1, by decide, by simp, by simp⟩

theorem represents_trans {a b c : Pair} (h : Represents a b) (k : Represents b c) :
    Represents a c := by
  obtain ⟨x, hx, h₁, h₂⟩ := h
  obtain ⟨y, hy, k₁, k₂⟩ := k
  exact ⟨x*y, Int.mul_ne_zero hx hy, by rw [k₁, h₁, Int.mul_assoc],
    by rw [k₂, h₂, Int.mul_assoc]⟩

theorem orient_positive (p : Pair) (hd : p.2 ≠ 0) : 0 < (orient p).2 := by
  unfold orient
  split <;> omega

theorem orient_exact (p : Pair) : Represents (orient p) p := by
  unfold orient
  split
  · exact ⟨-1, by decide, by simp, by simp⟩
  · exact represents_refl p

theorem skip_unit (p : Pair) : reduce p = cancel (orient p) (divisor (orient p)) := by
  simp only [reduce, common_correct, divisor]
  split
  · rename_i h
    simp [h, cancel, Int.tdiv_one]
  · rfl

theorem divisor_bounds (p : Pair) (h : 0 < p.2) :
    0 < divisor p ∧ (divisor p : Int) ≤ p.2 := by
  have hpos : 0 < p.2.natAbs := by omega
  unfold divisor
  have hl := Nat.gcd_le_right (m := p.1.natAbs) p.2.natAbs hpos
  exact ⟨Nat.gcd_pos_of_pos_right _ hpos, by omega⟩

theorem cancel_exact (p : Pair) (h : 0 < p.2) :
    Represents (cancel p (divisor p)) p := by
  have hx : (divisor p : Int) ∣ p.1 := by
    apply Int.natAbs_dvd_natAbs.mp
    simpa [divisor] using Nat.gcd_dvd_left p.1.natAbs p.2.natAbs
  have hy : (divisor p : Int) ∣ p.2 := by
    apply Int.natAbs_dvd_natAbs.mp
    simpa [divisor] using Nat.gcd_dvd_right p.1.natAbs p.2.natAbs
  have hp := (divisor_bounds p h).1
  exact ⟨divisor p, by omega, (Int.tdiv_mul_cancel hx).symm, (Int.tdiv_mul_cancel hy).symm⟩

theorem reduce_exact (p : Pair) (hd : p.2 ≠ 0) : Represents (reduce p) p := by
  rw [skip_unit]
  exact represents_trans (cancel_exact _ (orient_positive p hd)) (orient_exact p)

theorem cross_product {p q : Pair} (h : Represents p q) : p.1 * q.2 = q.1 * p.2 := by
  obtain ⟨k, _, h₁, h₂⟩ := h
  rw [h₁, h₂]
  ac_rfl

theorem cancel_positive (p : Pair) (h : 0 < p.2) :
    0 < (cancel p (divisor p)).2 := by
  have hg := divisor_bounds p h
  change 0 < p.2.tdiv (divisor p)
  rw [Int.tdiv_eq_ediv (by omega) (by omega)]
  have hp : 1 ≤ p.2 / (divisor p : Int) :=
    (Int.le_ediv_iff_mul_le (by omega)).mpr (by simpa using hg.2)
  omega

theorem cancel_primitive (p : Pair) (h : 0 < p.2) :
    divisor (cancel p (divisor p)) = 1 := by
  have hg := (divisor_bounds p h).1
  simp only [divisor, cancel, Int.natAbs_tdiv, Int.natAbs_ofNat]
  change Nat.gcd (p.1.natAbs / divisor p) (p.2.natAbs / divisor p) = 1
  unfold divisor
  rw [Nat.gcd_div (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _)]
  exact Nat.div_self hg

theorem normal_form (p : Pair) (hd : p.2 ≠ 0) : Canonical (reduce p) := by
  have h := orient_positive p hd
  rw [skip_unit]
  exact ⟨cancel_positive _ h, cancel_primitive _ h⟩

theorem canonical_fixed {p : Pair} (h : Canonical p) : reduce p = p := by
  have ho : orient p = p := if_neg (by have := h.1; omega)
  rw [skip_unit, ho, h.2]
  simp [cancel, Int.tdiv_one]

theorem idempotent (p : Pair) (hd : p.2 ≠ 0) : reduce (reduce p) = reduce p :=
  canonical_fixed (normal_form p hd)

theorem unique {a b : Pair} (ha : Canonical a) (hb : Canonical b)
    (heq : a.1 * b.2 = b.1 * a.2) : a = b := by
  have hscale (p : Pair) (h : Canonical p) (k : Int) :
      (p.1*k).natAbs.gcd (p.2*k).natAbs = k.natAbs := by
    rw [Int.natAbs_mul, Int.natAbs_mul, Nat.gcd_mul_right]
    change divisor p * k.natAbs = k.natAbs
    rw [h.2, Nat.one_mul]
  have he := hscale a ha b.2
  rw [heq, Int.mul_comm a.2 b.2, hscale b hb] at he
  have hpa := ha.1
  have hpb := hb.1
  have hd : a.2 = b.2 := by omega
  rw [hd] at heq
  exact Prod.ext (Int.eq_of_mul_eq_mul_right (by omega : b.2 ≠ 0) heq) hd

inductive Op where
  | add | sub | mul | div

-- Ideal fraction arithmetic, with unbounded intermediates and no reductions.
def raw (op : Op) (a b : Pair) : Pair :=
  match op with
  | .add => (a.1*b.2 + b.1*a.2, a.2*b.2)
  | .sub => (a.1*b.2 - b.1*a.2, a.2*b.2)
  | .mul => (a.1*b.1, a.2*b.2)
  | .div => (a.1*b.2, a.2*b.1)

def candidate (op : Op) (a b : Pair) : Pair :=
  match op with
  | .add => if a.2 = b.2 then (a.1 + b.1, a.2) else raw op a b
  | .sub => if a.2 = b.2 then (a.1 - b.1, a.2) else raw op a b
  | _ => raw op a b

-- Only these two operations reorder a plain integer and a fraction.
theorem mixed_order (x : Int) (p : Pair) (op : Op) (h : op = .add ∨ op = .mul) :
    raw op (x, 1) p = raw op p (x, 1) := by
  rcases h with rfl | rfl <;> simp [raw, Int.add_comm, Int.mul_comm]

theorem same_denominator (op : Op) (a b : Pair) (hd : a.2 ≠ 0) :
    Represents (candidate op a b) (raw op a b) := by
  cases op
  · simp only [candidate]
    split
    · rename_i he
      exact ⟨a.2, hd, by simp [raw, he, Int.add_mul], by simp [raw, he]⟩
    · apply represents_refl
  · simp only [candidate]
    split
    · rename_i he
      exact ⟨a.2, hd, by simp [raw, he, Int.sub_mul], by simp [raw, he]⟩
    · apply represents_refl
  · apply represents_refl
  · apply represents_refl

theorem raw_composes (op : Op) {a b x y : Pair}
    (ha : Represents a x) (hb : Represents b y) :
    Represents (raw op a b) (raw op x y) := by
  obtain ⟨s, hs, ax, ay⟩ := ha
  obtain ⟨t, ht, bx, by'⟩ := hb
  refine ⟨s*t, Int.mul_ne_zero hs ht, ?_, ?_⟩
  · cases op <;> simp only [raw, ax, ay, bx, by', Int.add_mul, Int.sub_mul]
    · congr 1 <;> ac_rfl
    · congr 1 <;> ac_rfl
    · ac_rfl
    · ac_rfl
  · cases op <;> simp only [raw, ax, ay, bx, by'] <;> ac_rfl

inductive Expr where
  | leaf (p : Pair)
  | node (op : Op) (left right : Expr)

def ideal : Expr → Pair
  | .leaf p => p
  | .node op l r => raw op (ideal l) (ideal r)

def Fits (p : Pair) : Prop :=
  p.2 ≠ 0 ∧ p.1.natAbs ≤ 2147483647 ∧ p.2.natAbs ≤ 2147483647

-- Only successful machine steps are in this relation. A refused operation
-- transfers to generic Giac, for which no correctness axiom is assumed.
inductive Fast : Expr → Pair → Prop where
  | leaf (p : Pair) (ok : Fits p) : Fast (.leaf p) (reduce p)
  | node {l r a b} (op : Op) (left : Fast l a) (right : Fast r b)
      (ok : Fits (candidate op a b)) :
      Fast (.node op l r) (reduce (candidate op a b))

theorem expression_sound {e : Expr} {p : Pair} (h : Fast e p) :
    Canonical p ∧ Represents p (ideal e) := by
  induction h with
  | leaf q ok => exact ⟨normal_form q ok.1, reduce_exact q ok.1⟩
  | node op _ _ ok ihl ihr =>
    refine ⟨normal_form _ ok.1, represents_trans (reduce_exact _ ok.1) ?_⟩
    exact represents_trans (same_denominator op _ _ (Int.ne_of_gt ihl.1.1))
      (raw_composes op ihl.2 ihr.2)

theorem expression_value {e : Expr} {p : Pair} (h : Fast e p) :
    (ideal e).2 ≠ 0 ∧ p.1 * (ideal e).2 = (ideal e).1 * p.2 := by
  obtain ⟨hp, hr⟩ := expression_sound h
  refine ⟨?_, cross_product hr⟩
  obtain ⟨k, hk, _, hd⟩ := hr
  rw [hd]
  exact Int.mul_ne_zero (Int.ne_of_gt hp.1) hk

theorem expression_normal_form {e : Expr} {p : Pair} (h : Fast e p) :
    p = reduce (ideal e) := by
  obtain ⟨hp, hr⟩ := expression_sound h
  have hd := (expression_value h).1
  have hi := normal_form (ideal e) hd
  have hx := cross_product hr
  have hy := cross_product (reduce_exact (ideal e) hd)
  apply unique hp hi
  apply Int.eq_of_mul_eq_mul_right hd
  calc
    _ = (p.1 * (ideal e).2) * (reduce (ideal e)).2 := by ac_rfl
    _ = ((ideal e).1 * p.2) * (reduce (ideal e)).2 := by rw [hx]
    _ = ((ideal e).1 * (reduce (ideal e)).2) * p.2 := by ac_rfl
    _ = ((reduce (ideal e)).1 * (ideal e).2) * p.2 := by rw [hy]
    _ = _ := by ac_rfl

end Exact
