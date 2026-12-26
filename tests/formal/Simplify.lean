import Std

/- Structural contracts for the simplifier. No expression examples or
   axioms about Giac. A row records an arbitrary possible callback outcome.
   The trace is observable even when a transaction discards its scratch. -/
namespace Simplify

structure Row (α : Type) where
  source : α
  held : Bool
  cancelled : Bool
  result : Option α

variable {α β : Type}

def chosen (r : Row α) : α :=
  if r.held then r.source else r.result.getD r.source

def ready (r : Row α) : Bool :=
  !r.cancelled && (r.held || r.result.isSome)

def run (stop : Bool) : List (Row α) → Option (List α) × List (Row α)
  | [] => (if stop then none else some [], [])
  | r :: rs =>
    if r.cancelled then (none, [])
    else if r.held then
      let tail := run stop rs
      (tail.1.map (r.source :: ·), tail.2)
    else match r.result with
      | none => (none, [r])
      | some y =>
        let tail := run stop rs
        (tail.1.map (y :: ·), r :: tail.2)

def publish (stop : Bool) (rs : List (Row α)) : List α :=
  (run stop rs).1.getD (rs.map Row.source)

theorem run_spec (stop : Bool) (rs : List (Row α)) :
    (run stop rs).1 =
      if !stop && rs.all ready then some (rs.map chosen) else none := by
  induction rs with
  | nil => cases stop <;> rfl
  | cons r rs ih =>
    rcases r with ⟨x, h, c, y⟩
    cases c <;> cases h <;> cases y <;>
      simp [run, ih, ready, chosen] <;> split <;> simp_all

theorem protected_not_called (stop : Bool) (rs : List (Row α)) :
    ∀ r ∈ (run stop rs).2, r.held = false ∧ r.cancelled = false := by
  induction rs with
  | nil => simp [run]
  | cons r rs ih =>
    rcases r with ⟨x, h, c, y⟩
    cases c <;> cases h <;> cases y <;> simp [run] <;> exact ih

theorem publish_spec (stop : Bool) (rs : List (Row α)) :
    publish stop rs =
      if !stop && rs.all ready then rs.map chosen else rs.map Row.source := by
  rw [publish, run_spec]
  split <;> rfl

theorem rollback (stop : Bool) (rs : List (Row α))
    (failure : stop = true ∨ ∃ r ∈ rs, ready r = false) :
    publish stop rs = rs.map Row.source := by
  rw [publish_spec]
  split
  · rename_i h
    simp only [Bool.and_eq_true, Bool.not_eq_true', List.all_eq_true] at h
    rcases failure with hstop | ⟨r, hr, hbad⟩
    · simp [hstop] at h
    · have := h.2 r hr
      simp [hbad] at this
  · rfl

theorem same_length (stop : Bool) (rs : List (Row α)) :
    (publish stop rs).length = rs.length := by
  rw [publish_spec]
  split <;> simp

theorem same_position (stop : Bool) (rs : List (Row α)) (i : Nat)
    (r : Row α) (atIndex : rs[i]? = some r) :
    (publish stop rs)[i]? =
      some (if !stop && rs.all ready then chosen r else r.source) := by
  rw [publish_spec]
  split <;> simp [atIndex]

theorem held_unchanged (stop : Bool) (rs : List (Row α)) (i : Nat)
    (r : Row α) (atIndex : rs[i]? = some r) (held : r.held = true) :
    (publish stop rs)[i]? = some r.source := by
  rw [same_position stop rs i r atIndex]
  simp [chosen, held]

-- This is relative correctness. The theorem does not assume that an
-- unspecified Giac rule is correct at a branch cut or an undefined point.
theorem semantics (meaning : α → β) (stop : Bool) (rs : List (Row α))
    (localRule : ∀ r ∈ rs, r.held = false →
                  ∀ y, r.result = some y → meaning y = meaning r.source) :
    (publish stop rs).map meaning = (rs.map Row.source).map meaning := by
  rw [publish_spec]
  split
  · simp only [List.map_map]
    apply List.map_congr_left
    intro r hr
    simp only [Function.comp_apply, chosen]
    cases hh : r.held with
    | true => rfl
    | false =>
      cases hy : r.result with
      | none => rfl
      | some y => exact localRule r hr hh y hy
  · rfl

-- A vector of arbitrary arity is encoded by cons and nil. A held call
-- anywhere inside a candidate scalar must prevent evaluation of that row.
inductive SyntaxTree where
  | atom
  | held
  | unary (a : SyntaxTree)
  | pair (a b : SyntaxTree)

def pureTree : SyntaxTree → Bool
  | .atom => true
  | .held => false
  | .unary a => pureTree a
  | .pair a b => pureTree a && pureTree b

inductive ContainsHeld : SyntaxTree → Prop
  | here : ContainsHeld .held
  | unary {a} : ContainsHeld a → ContainsHeld (.unary a)
  | left {a b} : ContainsHeld a → ContainsHeld (.pair a b)
  | right {a b} : ContainsHeld b → ContainsHeld (.pair a b)

theorem nested_protection {t : SyntaxTree} (h : ContainsHeld t) :
    pureTree t = false := by
  induction h <;> simp_all [pureTree]

theorem calls_from_input (stop : Bool) (rs : List (Row α)) :
    ∀ r ∈ (run stop rs).2, r ∈ rs := by
  induction rs with
  | nil => simp [run]
  | cons r rs ih =>
    rcases r with ⟨x, h, c, y⟩
    cases c <;> cases h <;> cases y <;> simp [run]
    all_goals
      intro a ha
      exact Or.inr (ih a ha)

theorem no_nested_call (stop : Bool) (rs : List (Row SyntaxTree))
    (guard : ∀ r ∈ rs, r.held = false → pureTree r.source = true) :
    ∀ r ∈ (run stop rs).2, ¬ ContainsHeld r.source := by
  intro r hr bad
  have called := protected_not_called stop rs r hr
  have pure := guard r (calls_from_input stop rs r hr) called.1
  rw [nested_protection bad] at pure
  contradiction

-- A typed vector is a cons spine ending in its original subtype, so empty,
-- singleton and ragged rows remain distinguishable. Only atoms can change.
inductive DataTree (α : Type) where
  | item (x : α)
  | empty (tag : Int)
  | cons (head tail : DataTree α)

namespace DataTree

def transform (f : α → β) : DataTree α → DataTree β
  | .item x => .item (f x)
  | .empty tag => .empty tag
  | .cons h t => .cons (transform f h) (transform f t)

def allReady : DataTree (Row α) → Bool
  | .item r => ready r
  | .empty _ => true
  | .cons h t => allReady h && allReady t

def build : DataTree (Row α) → Option (DataTree α)
  | .item r => if ready r then some (.item (chosen r)) else none
  | .empty tag => some (.empty tag)
  | .cons h t => do
    let head ← build h
    let tail ← build t
    pure (.cons head tail)

def commit (abort : Bool) (t : DataTree (Row α)) : DataTree α :=
  if abort then transform Row.source t else (build t).getD (transform Row.source t)

theorem build_spec (t : DataTree (Row α)) :
    build t = if allReady t then some (transform chosen t) else none := by
  induction t with
  | item r => simp [build, allReady, transform]
  | empty => rfl
  | cons h t ih it =>
    cases hh : allReady h <;> cases ht : allReady t <;>
      simp [build, ih, it, allReady, hh, ht, transform]

theorem commit_spec (abort : Bool) (t : DataTree (Row α)) :
    commit abort t =
    if !abort && allReady t then transform chosen t else transform Row.source t := by
  cases abort <;> cases hr : allReady t <;> simp [commit, build_spec, hr]

def shape : DataTree α → DataTree Unit := transform (fun _ => ())

theorem shape_transform (f : α → β) (t : DataTree α) :
    shape (transform f t) = shape t := by
  induction t with
  | item | empty => rfl
  | cons h t ih it => simp [shape, transform] at *; exact ⟨ih, it⟩

theorem nested_shape (abort : Bool) (t : DataTree (Row α)) :
    shape (commit abort t) = shape t := by
  rw [commit_spec]
  split <;> apply shape_transform

def read : DataTree α → List Bool → Option α
  | .item x, [] => some x
  | .cons h _, false :: p => read h p
  | .cons _ t, true :: p => read t p
  | _, _ => none

theorem read_transform (f : α → β) (t : DataTree α) (p : List Bool) :
    read (transform f t) p = (read t p).map f := by
  induction p generalizing t with
  | nil => cases t <;> rfl
  | cons b p ih => cases t <;> cases b <;> simp [transform, read, ih]

theorem nested_held (abort : Bool) (t : DataTree (Row α)) (p : List Bool) (r : Row α)
    (h : read t p = some r) (hr : r.held = true) :
    read (commit abort t) p = some r.source := by
  rw [commit_spec]
  split <;> simp [read_transform, h, chosen, hr]

theorem ready_at (t : DataTree (Row α)) (p : List Bool) (r : Row α)
    (h : read t p = some r) (ok : allReady t = true) : ready r = true := by
  induction p generalizing t with
  | nil =>
    cases t <;> simp [read, allReady] at *
    subst r
    exact ok
  | cons b p ih =>
    cases t <;> cases b <;> simp [read, allReady] at *
    · exact ih _ h ok.1
    · exact ih _ h ok.2

theorem nested_rollback (abort : Bool) (t : DataTree (Row α)) (p : List Bool) (r : Row α)
    (h : read t p = some r) (fail : ready r = false) :
    commit abort t = transform Row.source t := by
  rw [commit_spec]
  split
  · rename_i yes
    have := ready_at t p r h (Bool.and_eq_true _ _ |>.mp yes).2
    simp [fail] at this
  · rfl

def pack (tag : Int) : List α → DataTree α
  | [] => .empty tag
  | r :: rs => .cons (.item r) (pack tag rs)

theorem transform_pack (tag : Int) (f : α → β) (rs : List α) :
    transform f (pack tag rs) = pack tag (rs.map f) := by
  induction rs <;> simp [pack, transform, *]

theorem ready_pack (tag : Int) (rs : List (Row α)) :
    allReady (pack tag rs) = rs.all ready := by
  induction rs <;> simp [pack, allReady, *]

theorem flat_agreement (tag : Int) (abort : Bool) (rs : List (Row α)) :
    commit abort (pack tag rs) = pack tag (publish abort rs) := by
  rw [commit_spec, publish_spec, ready_pack]
  split <;> apply transform_pack

end DataTree

-- The series code may supply fewer values than keys. A missing value
-- denotes the identity substitution. There is no phantom tail for extras.
def align : List α → List α → List (α × α)
  | [], _ => []
  | k :: ks, vs => (k, vs.headD k) :: align ks vs.tail

theorem align_keys (ks vs : List α) : (align ks vs).map Prod.fst = ks := by
  induction ks generalizing vs with
  | nil => rfl
  | cons k ks ih => simp [align, ih]

theorem align_index (ks vs : List α) (i : Nat) (k : α) (hk : ks[i]? = some k) :
    (align ks vs)[i]? = some (k, vs[i]?.getD k) := by
  induction ks generalizing vs i with
  | nil => simp at hk
  | cons x xs ih =>
    cases i with
    | zero =>
      simp at hk
      subst k
      cases vs <;> simp [align, List.headD]
    | succ i =>
      rw [align, List.getElem?_cons_succ]
      rw [List.getElem?_cons_succ] at hk
      rw [ih vs.tail i hk, List.getElem?_tail]

-- The C loop inserts the first pair into the already sorted suffix,
-- using adjacent swaps. This permutation theorem needs no comparator law.
def place (less : α → α → Bool) (p : α × β) : List (α × β) → List (α × β)
  | [] => [p]
  | q :: qs =>
    if less q.1 p.1 then q :: place less p qs else p :: q :: qs

def sortPairs (less : α → α → Bool) : List (α × β) → List (α × β)
  | [] => []
  | p :: ps => place less p (sortPairs less ps)

theorem place_perm (less : α → α → Bool) (p : α × β) (xs : List (α × β)) :
    (place less p xs).Perm (p :: xs) := by
  induction xs with
  | nil => exact List.Perm.refl _
  | cons q qs ih =>
    rw [place]
    split
    · exact (ih.cons q).trans (List.Perm.swap p q qs)
    · exact List.Perm.refl _

theorem pairs_stay_together (less : α → α → Bool) (xs : List (α × β)) :
    (sortPairs less xs).Perm xs := by
  induction xs with
  | nil => exact List.Perm.refl _
  | cons p ps ih => exact (place_perm less p _).trans (ih.cons p)

theorem aligned_length (less : α → α → Bool) (ks vs : List α) :
    (sortPairs less (align ks vs)).length = ks.length := by
  rw [(pairs_stay_together less _).length_eq]
  simpa using congrArg List.length (align_keys ks vs)

def byKey [DecidableEq α] (k : α) (p : α × β) : Bool := decide (p.1 = k)

theorem place_stable [DecidableEq α] (less : α → α → Bool)
    (irrefl : ∀ k, less k k = false) (k : α) (p : α × β) (xs : List (α × β)) :
    (place less p xs).filter (byKey k) = (p :: xs).filter (byKey k) := by
  induction xs with
  | nil => rfl
  | cons q qs ih =>
    rw [place]
    split
    · rename_i h
      rw [List.filter_cons, ih]
      by_cases hp : p.1 = k
      · have hq : q.1 ≠ k := by
          intro eq
          rw [eq, hp, irrefl] at h
          contradiction
        simp [byKey, hp, hq]
      · simp [byKey, hp, List.filter_cons]
    · rfl

theorem duplicates_stable [DecidableEq α] (less : α → α → Bool)
    (irrefl : ∀ k, less k k = false) (k : α) (xs : List (α × β)) :
    (sortPairs less xs).filter (byKey k) = xs.filter (byKey k) := by
  induction xs with
  | nil => rfl
  | cons p ps ih =>
    rw [sortPairs, place_stable less irrefl, List.filter_cons, List.filter_cons, ih]

def inOrder (less : α → α → Bool) (p q : α × β) : Prop := less q.1 p.1 = false

theorem place_sorted (less : α → α → Bool)
    (asymm : ∀ a b, less a b = true → less b a = false)
    (trans : ∀ a b c, less b a = false → less c b = false → less c a = false)
    (p : α × β) (xs : List (α × β)) (h : xs.Pairwise (inOrder less)) :
    (place less p xs).Pairwise (inOrder less) := by
  induction xs with
  | nil => simp [place]
  | cons q qs ih =>
    rw [List.pairwise_cons] at h
    rw [place]
    cases eq : less q.1 p.1 with
    | true =>
      simp only [if_true, List.pairwise_cons]
      refine ⟨?_, ih h.2⟩
      intro r hr
      have := (place_perm less p qs).mem_iff.mp hr
      rcases List.mem_cons.mp this with heq | hm
      · subst r
        exact asymm _ _ eq
      · exact h.1 _ hm
    | false =>
      simp only [Bool.false_eq_true, if_false, List.pairwise_cons]
      refine ⟨?_, h⟩
      intro r hr
      rcases List.mem_cons.mp hr with heq | hm
      · subst r
        exact eq
      · exact trans _ _ _ eq (h.1 r hm)

theorem ordered_lookup_domain (less : α → α → Bool)
    (asymm : ∀ a b, less a b = true → less b a = false)
    (trans : ∀ a b c, less b a = false → less c b = false → less c a = false)
    (xs : List (α × β)) : (sortPairs less xs).Pairwise (inOrder less) := by
  induction xs with
  | nil => simp [sortPairs]
  | cons p ps ih => exact place_sorted less asymm trans p _ ih

-- Entering an already active simplifier never restarts fuel. Model the
-- scanner as arbitrary finite fan-out, including a cycle in the input.
inductive Walk : Nat → Nat → Nat → Nat → Prop
  | pop (used left) : Walk (used + 1) left used left
  | push (used left) : Walk used (left + 1) (used + 1) left

def rank (used left : Nat) : Nat := 2 * left + used

theorem scan_decreases {d f d' f' : Nat} (step : Walk d f d' f') :
    rank d' f' + 1 = rank d f := by
  cases step <;> simp [rank] <;> omega

inductive Steps : Nat → Nat → Nat → Prop
  | done (used left) : Steps used left 0
  | next {d f d' f' n} : Walk d f d' f' → Steps d' f' n → Steps d f (n + 1)

theorem scan_terminates {d f n : Nat} (steps : Steps d f n) : n ≤ rank d f := by
  induction steps with
  | done => omega
  | next step _ ih =>
    have := scan_decreases step
    omega

-- Induction on a trace of balanced calls, allowing arbitrary branching.
-- Each successful nested entry consumes one unit, an exit never refunds it.
inductive Calls : Nat → Nat → Nat → Nat → Nat → Prop
  | done (d f) : Calls d f d f 0
  | enter {d f d' f' n} : Calls (d + 1) f d' f' n → Calls d (f + 1) d' f' (n + 1)
  | retry {d f d' f' n} : Calls d f d' f' n → Calls d (f + 1) d' f' (n + 1)
  | leave {d f d' f' n} : Calls d f d' f' n → Calls (d + 1) f d' f' (n + 1)

theorem call_fuel {d f d' f' n : Nat} (calls : Calls d f d' f' n) :
    f' ≤ f ∧ n + rank d' f' ≤ rank d f := by
  induction calls with
  | done => simp
  | enter _ ih => simp only [rank] at *; omega
  | retry _ ih => simp only [rank] at *; omega
  | leave _ ih => simp only [rank] at *; omega

-- A saturated estimate never wraps to a smaller value. This counts the
-- distributive arithmetic recurrence, not Giac heap allocations.
def satPow (a : Nat) : Nat → Nat
  | 0 => 1
  | n + 1 => min 257 (satPow a n * a)

theorem saturated_power (a n : Nat) :
    satPow a n = min 257 (a ^ n) := by
  induction n with
  | zero => simp [satPow]; decide
  | succ n ih =>
    rw [satPow, ih, Nat.pow_succ]
    by_cases h : 257 ≤ a ^ n
    · rw [Nat.min_eq_left h]
      have ge := Nat.mul_le_mul_right a h
      cases a with
      | zero => simp
      | succ a =>
        have := Nat.mul_le_mul_left 257 (Nat.succ_pos a)
        omega
    · rw [Nat.min_eq_right (by omega : a ^ n ≤ 257)]

theorem shortcut (a n : Nat) (base : 2 ≤ a) (high : 9 ≤ n) :
    satPow a n = 257 := by
  have lo := Nat.pow_le_pow_left base 9
  have hi := Nat.pow_le_pow_right (by omega : 0 < a) high
  rw [saturated_power, Nat.min_eq_left]
  omega

-- Replacing a whole family of bases changes neither argument nor order.
theorem rebase (b x δ : Int) : (b + δ) + (x - δ) = b + x := by omega

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => fact n * (n + 1)

def rising (b : Nat) : Nat → Nat
  | 0 => 1
  | n + 1 => rising b n * (b + (n + 1))

theorem factorial_shift (b n : Nat) : fact (b + n) = fact b * rising b n := by
  induction n with
  | zero => simp [rising]
  | succ n ih =>
    rw [← Nat.add_assoc, fact, ih, rising, Nat.mul_assoc, Nat.add_assoc]

-- The digamma recurrence is a premise on the common domain. The operation
-- "increment" is the scalar update y ↦ y + 1/(base + j).
def accumulate (inc : Nat → α → α) (v : α) : Nat → α
  | 0 => v
  | n + 1 => inc n (accumulate inc v n)

theorem scalar_shift (f : Nat → α) (inc : Nat → α → α) (n : Nat)
    (step : ∀ j < n, f (j + 1) = inc j (f j)) :
    f n = accumulate inc (f 0) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [step n (by omega), accumulate, ih (by intro j hj; exact step j (by omega))]

-- A vector is a concatenation of its children (empty is a cost-zero
-- leaf). Opaque objects contribute taille but expose no operator bits.
inductive SyntaxSpan where
  | leaf (cost : Nat)
  | apply (mask : Nat) (arg : SyntaxSpan)
  | join (left right : SyntaxSpan)

namespace SyntaxSpan

def nodes : SyntaxSpan → Nat
  | .leaf _ => 1
  | .apply _ x => 1 + x.nodes
  | .join x y => x.nodes + y.nodes

def size : SyntaxSpan → Nat
  | .leaf n => n
  | .apply _ x => 1 + x.size
  | .join x y => x.size + y.size

def has (bit : Nat) : SyntaxSpan → Bool
  | .leaf _ => false
  | .apply op x => op.testBit bit || x.has bit
  | .join x y => x.has bit || y.has bit

def summary : SyntaxSpan → Nat × Nat
  | .leaf n => (min n 257, 0)
  | .apply op x => (1 + x.summary.1, op ||| x.summary.2)
  | .join x y => (x.summary.1 + y.summary.1, x.summary.2 ||| y.summary.2)

theorem operator_bits (t : SyntaxSpan) (bit : Nat) :
    t.summary.2.testBit bit = t.has bit := by
  induction t <;> simp_all [summary, has, Nat.testBit_or]

theorem capped_size (t : SyntaxSpan) :
    min t.summary.1 257 = min t.size 257 := by
  induction t <;> simp only [summary, size] <;> omega

theorem cutoff (t : SyntaxSpan) (k : Nat) (hk : k ≤ 256) :
    t.summary.1 ≤ k ↔ t.size ≤ k := by
  have := capped_size t
  omega

-- The original vector traversal can stop as soon as its partial sum
-- exceeds the limit. All remaining contributions are nonnegative.
theorem early_exit (partialSum rest k : Nat) :
    (if k + 1 < partialSum then partialSum else partialSum + rest) ≤ k ↔
    partialSum + rest ≤ k := by
  split <;> omega

theorem cost_bound (t : SyntaxSpan) : t.summary.1 ≤ 257 * t.nodes := by
  induction t <;> simp only [summary, nodes] <;> omega

theorem cost_fits (t : SyntaxSpan) (h : t.nodes ≤ 2048) :
    t.summary.1 < 2 ^ 32 := by
  have := cost_bound t
  omega

end SyntaxSpan

end Simplify
