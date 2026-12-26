import Std

/- Exact scalar fast paths. Naturals have no width bound. Int.tdiv models
   signed division with truncation toward zero, including negative inputs. -/
namespace Exact

-- Split a positive number into a shift and an odd part. The machine
-- implementation finds the same factorization with one low-bit lookup.
def splitTwos (n : Nat) : Nat × Nat :=
  if n = 0 ∨ n % 2 = 1 then (0, n)
  else let p := splitTwos (n / 2)
       (p.1 + 1, p.2)
termination_by n
decreasing_by omega

theorem factor_twos (n : Nat) (hn : 0 < n) :
    n = 2 ^ (splitTwos n).1 * (splitTwos n).2 ∧ (splitTwos n).2 % 2 = 1 := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    rw [splitTwos]
    split
    · simp; omega
    · obtain ⟨h, ho⟩ := ih (n/2) (by omega) (by omega)
      refine ⟨?_, ho⟩
      change n = 2 ^ ((splitTwos (n/2)).1 + 1) * (splitTwos (n/2)).2
      rw [Nat.pow_succ, Nat.mul_comm _ 2, Nat.mul_assoc, ← h]
      omega

theorem split_le (n : Nat) (h : 0 < n) : (splitTwos n).2 ≤ n := by
  exact Nat.le_trans (Nat.le_mul_of_pos_left _ (Nat.pow_pos (by decide : 0 < 2)))
    (Nat.le_of_eq (factor_twos n h).1.symm)

theorem split_unique {n a x : Nat} (h : n = 2^a * x) (hx : x % 2 = 1) :
    splitTwos n = (a, x) := by
  induction a generalizing n with
  | zero =>
    simp at h
    rw [h, splitTwos, if_pos (Or.inr hx)]
  | succ a ih =>
    rw [Nat.pow_succ, Nat.mul_comm _ 2, Nat.mul_assoc] at h
    have hp := Nat.mul_pos (Nat.pow_pos (n := a) (by decide : 0 < 2)) (by omega : 0 < x)
    rw [splitTwos, if_neg (by omega), ih (n := n/2) (by omega)]

theorem strip_twos (x y s : Nat) (hx : x % 2 = 1) :
    x.gcd (2 ^ s * y) = x.gcd y := by
  have h : x.gcd 2 = 1 := by rw [Nat.gcd_comm, Nat.gcd_rec, hx, Nat.gcd_one_left]
  induction s with
  | zero => simp
  | succ s ih =>
    rw [Nat.pow_succ, Nat.mul_comm _ 2, Nat.mul_assoc]
    apply Nat.dvd_antisymm
    · have hd := Nat.gcd_mul_dvd_mul_gcd x 2 (2 ^ s * y)
      rwa [h, Nat.one_mul, ih] at hd
    · rw [← ih]
      exact Nat.gcd_dvd_gcd_mul_left_right _ _ _

theorem scale_gcd {a b x y : Nat} (ha : a ≤ b) (hx : x % 2 = 1) :
    Nat.gcd (2^a*x) (2^b*y) = 2^a * x.gcd y := by
  have h : 2^b*y = 2^a * (2^(b-a)*y) := by
    rw [← Nat.mul_assoc, ← Nat.pow_add, Nat.add_sub_of_le ha]
  rw [h, Nat.gcd_mul_left, strip_twos _ _ _ hx]

theorem odd_step {x y : Nat} (hx : x % 2 = 1) (h : x < y) :
    x.gcd (splitTwos (y-x)).2 = x.gcd y := by
  have hd := (factor_twos (y-x) (by omega)).1
  rw [← strip_twos _ _ (splitTwos (y-x)).1 hx, ← hd]
  have he := Nat.gcd_add_mul_self x (y-x) 1
  rw [Nat.one_mul, Nat.sub_add_cancel (by omega : x ≤ y)] at he
  exact he.symm

def oddGcd (x y : Nat) : Nat :=
  if x = y then x
  else if x ≤ 1 ∨ y ≤ 1 then 1
  else if x < y then oddGcd x (splitTwos (y-x)).2
  else oddGcd y (splitTwos (x-y)).2
termination_by x + y
decreasing_by
  · have := split_le (y-x) (by omega); omega
  · have := split_le (x-y) (by omega); omega

theorem odd_correct (x y : Nat) (hx : x % 2 = 1) (hy : y % 2 = 1) :
    oddGcd x y = x.gcd y := by
  rw [oddGcd]
  split
  · subst y; simp
  split
  · have h : x = 1 ∨ y = 1 := by omega
    rcases h with rfl | rfl <;> simp
  split
  · rw [odd_correct _ _ hx (factor_twos (y-x) (by omega)).2, odd_step hx (by omega)]
  · rw [odd_correct _ _ hy (factor_twos (x-y) (by omega)).2, odd_step hy (by omega),
        Nat.gcd_comm]
termination_by x + y
decreasing_by
  · have := split_le (x-y) (by omega); omega
  · have := split_le (y-x) (by omega); omega

def common (n d : Nat) : Nat :=
  if n = 0 ∨ d = 1 then d
  else if d = 0 ∨ n = 1 then n
  else 2 ^ min (splitTwos n).1 (splitTwos d).1 * oddGcd (splitTwos n).2 (splitTwos d).2

theorem common_correct (n d : Nat) : common n d = n.gcd d := by
  unfold common
  split
  · rename_i h
    rcases h with rfl | rfl <;> simp
  split
  · rename_i h
    rcases h with rfl | rfl <;> simp
  obtain ⟨hn, hx⟩ := factor_twos n (by omega)
  obtain ⟨hd, hy⟩ := factor_twos d (by omega)
  rw [odd_correct _ _ hx hy]
  conv => rhs; rw [hn, hd]
  cases Nat.le_total (splitTwos n).1 (splitTwos d).1 with
  | inl h => rw [Nat.min_eq_left h, scale_gcd h hx]
  | inr h => rw [Nat.min_eq_right h, Nat.gcd_comm (splitTwos n).2,
                 Nat.gcd_comm (2 ^ (splitTwos n).1 * (splitTwos n).2), scale_gcd h hy]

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

-- Product pairs are enumerated by diagonal, then by increasing column.
-- The inverse is unique, including the singleton and rectangular cases.
def onDiagonal (a b k j : Nat) :=
  k + 1 - a ≤ j ∧ j < min (k + 1) b

theorem pair_in_range {a b k j : Nat} (h : onDiagonal a b k j) :
    k - j < a ∧ j < b ∧ (k - j) + j = k := by
  unfold onDiagonal at h
  omega

theorem pair_once {a b i j : Nat} (hi : i < a) (hj : j < b) :
    i + j < a + b - 1 ∧ onDiagonal a b (i+j) j ∧
    ∀ k, onDiagonal a b k j → k - j = i → k = i+j := by
  unfold onDiagonal
  refine ⟨by omega, by omega, ?_⟩
  intro k h e
  omega

-- A run contains coefficients of a single power. The key can encode any
-- multi-index. Sorting is assumed to keep equal keys together.
abbrev Run := Nat × List Int

def expandRuns : List Run → List (Nat × Int)
  | [] => []
  | (k, cs) :: tail => cs.map (fun c => (k,c)) ++ expandRuns tail

def collect : List Run → List (Nat × Int)
  | [] => []
  | (k, cs) :: tail =>
      let s := cs.foldl (· + ·) 0
      if s = 0 then collect tail else (k,s) :: collect tail

def coefficient (q : Nat) (ts : List (Nat × Int)) :=
  (ts.map (fun t => if t.1 = q then t.2 else 0)).sum

theorem run_sum (q k : Nat) (cs : List Int) (start : Int) :
    start + coefficient q (cs.map (fun c => (k,c))) =
    if k = q then cs.foldl (· + ·) start else start := by
  induction cs generalizing start with
  | nil => simp [coefficient]
  | cons c tail ih =>
    rw [List.map_cons, List.foldl_cons]
    by_cases h : k = q
    · simpa [coefficient, h, Int.add_assoc] using ih (start+c)
    · simpa [coefficient, h] using ih start

theorem collect_exact (q : Nat) (runs : List Run) :
    coefficient q (collect runs) = coefficient q (expandRuns runs) := by
  induction runs with
  | nil => rfl
  | cons head rest ih =>
    obtain ⟨k,cs⟩ := head
    have h := run_sum q k cs 0
    rw [Int.zero_add] at h
    have ha (xs ys) : coefficient q (xs ++ ys) = coefficient q xs + coefficient q ys := by
      induction xs with
      | nil => simp [coefficient]
      | cons x xs step =>
        simpa [coefficient, Int.add_assoc] using congrArg (fun a =>
          (if x.1 = q then x.2 else 0) + a) step
    rw [expandRuns, ha, h, ← ih, collect]
    split
    · rename_i hz
      simp [hz]
    · simp [coefficient]

-- Each pair gives the source and destination words read at a column,
-- from least to most significant. Neither list length nor multiplier is
-- bounded in the column identity. The machine bounds are separate.
def wordBase : Nat := 2 ^ 32

theorem limb_bounds {a b c z : Nat}
    (ha : a < wordBase) (hb : b < wordBase) (hc : c < wordBase) (hz : z < wordBase) :
    a * b + c ≤ wordBase ^ 2 - wordBase ∧
    a * b + c + z < wordBase ^ 2 ∧
    (a * b + c + z) / wordBase < wordBase := by
  have h := Nat.mul_le_mul (Nat.le_pred_of_lt ha) (Nat.le_pred_of_lt hb)
  change a * b ≤ 18446744065119617025 at h
  unfold wordBase at *
  omega

def limbValue : List Nat → Nat
  | [] => 0
  | x :: xs => x + wordBase * limbValue xs

def limbChain (b : Nat) : List (Nat × Nat) → Nat → List Nat × Nat
  | [], c => ([], c)
  | (x, z) :: xs, c =>
    let v := x * b + c + z
    let rest := limbChain b xs (v / wordBase)
    (v % wordBase :: rest.1, rest.2)

theorem limb_length (b : Nat) (xs : List (Nat × Nat)) (c : Nat) :
    (limbChain b xs c).1.length = xs.length := by
  induction xs generalizing c with
  | nil => rfl
  | cons p xs ih => simp [limbChain, ih]

theorem limb_value (b : Nat) (xs : List (Nat × Nat)) (c : Nat) :
    limbValue (limbChain b xs c).1 + wordBase ^ xs.length * (limbChain b xs c).2 =
      limbValue (xs.map Prod.fst) * b + c + limbValue (xs.map Prod.snd) := by
  induction xs generalizing c with
  | nil => simp [limbChain, limbValue]
  | cons p xs ih =>
    rcases p with ⟨x, z⟩
    let v := x * b + c + z
    simp only [limbChain, limbValue, List.map_cons, List.length_cons, Nat.pow_succ]
    rw [Nat.add_assoc, Nat.mul_comm (wordBase ^ xs.length), Nat.mul_assoc, ← Nat.mul_add, ih]
    have h := Nat.mod_add_div v wordBase
    dsimp [v] at h
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_assoc]
    omega

end Exact
