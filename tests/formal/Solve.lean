import Std

/- A run is an arbitrary finite forest of solver calls. An entering node
   first evaluates its children and then its siblings. Neither the number
   of children nor a particular equation is fixed. The machine transition
   and the C++ ownership boundary are checked separately by CBMC. -/
namespace Solve

inductive Run (limit : Nat) :
    Nat → Nat → Bool → Nat → Nat → Bool → Nat → Prop where
  | done (d f : Nat) (stopped : Bool) :
      Run limit d f stopped d f stopped 0
  | refuse {d f : Nat} {stopped : Bool} (reason : stopped ∨ d ≥ limit ∨ f = 0) :
      Run limit d f stopped d f true 0
  | cancel (d f : Nat) (stopped : Bool) :
      Run limit d f stopped d f true 0
  | enter {d f childDepth childFuel n finalDepth finalFuel m : Nat} {bad stopped : Bool}
      (room : d < limit)
      (children : Run limit (d + 1) f false childDepth childFuel bad n)
      (siblings : Run limit (childDepth - 1) childFuel bad finalDepth finalFuel stopped m) :
      Run limit d (f + 1) false finalDepth finalFuel stopped (n + m + 1)

variable {limit d f d' f' n : Nat} {stopped stopped' : Bool}

theorem balanced (r : Run limit d f stopped d' f' stopped' n) : d' = d := by
  induction r with
  | enter _ _ _ a b => omega
  | _ => rfl

theorem fuel (r : Run limit d f stopped d' f' stopped' n) : f' + n = f := by
  induction r with
  | enter _ _ _ a b => omega
  | _ => rfl

theorem finite_calls (r : Run limit d f stopped d' f' stopped' n) : n ≤ f := by
  have := fuel r
  omega

theorem sticky (r : Run limit d f true d' f' stopped' n) :
    stopped' = true ∧ f' = f ∧ n = 0 := by
  cases r <;> simp

theorem no_room (r : Run limit d f stopped d' f' stopped' n) (h : d ≥ limit ∨ f = 0) :
    n = 0 := by
  cases r with
  | enter room _ _ => omega
  | _ => rfl

theorem exhausted (d limit : Nat) : Run limit d 0 false d 0 true 0 :=
  Run.refuse (.inr (.inr rfl))

theorem at_capacity (f limit : Nat) : Run limit limit f false limit f true 0 :=
  Run.refuse (.inr (.inl (Nat.le_refl limit)))

variable {α β : Type}

/- none models the evaluator's interruption channel, while some [] is
   an actual empty mathematical solution set. -/
def publish (failed : Bool) (solutions : List α) : Option (List α) :=
  if failed then none else some solutions

theorem refuse_ne_empty (solutions : List α) : publish true solutions ≠ some [] := by
  simp [publish]

theorem exact_success (solutions : List α) : publish false solutions = some solutions := rfl

theorem branch_propagation {k l q : Nat} (r : Run limit k l true d' f' stopped' q)
    (solutions : List α) : publish stopped' solutions = none := by
  rw [(sticky r).1]
  rfl

/- The first variable index is no longer materialized across all
   equations. Derivative values may even be asymmetric. -/
def allZero (equations : List α) (vars : List β) (zero : α → β → β → Bool) : Bool :=
  vars.all fun k => vars.all fun j => equations.all fun e => zero e j k

def columns (equations : List α) (vars : List β) (zero : α → β → β → Bool) : Bool :=
  vars.all fun j => vars.all fun k => equations.all fun e => zero e j k

theorem columns_equivalent (equations : List α) (vars : List β) (zero : α → β → β → Bool) :
    columns equations vars zero = allZero equations vars zero := by
  rw [Bool.eq_iff_iff]
  simp only [allZero, columns, List.all_eq_true]
  constructor
  · intro h k hk j hj e he
    exact h j hj k hk e he
  · intro h j hj k hk e he
    exact h k hk j hj e he

theorem detects_mixed (equations : List α) (vars : List β) (zero : α → β → β → Bool)
    {e : α} {j k : β} (he : e ∈ equations) (hj : j ∈ vars) (hk : k ∈ vars)
    (nonzero : zero e j k = false) : columns equations vars zero = false := by
  cases h : columns equations vars zero with
  | false => rfl
  | true =>
    simp only [columns, List.all_eq_true] at h
    have bad := h j hj k hk e he
    simp [nonzero] at bad

theorem column_cells (m n : Nat) : m * n ≤ m * n * n := by
  cases n with
  | zero => simp
  | succ n => exact Nat.le_mul_of_pos_right _ (Nat.succ_pos n)

/- Accepted joint branch costs multiply once per participating order,
   without changing the solutions carried on the successful path. -/
def product : List Nat → Nat
  | [] => 1
  | x :: xs => x * product xs

def costs (cap cost : Nat) : List Nat → Option Nat
  | [] => some cost
  | order :: tail =>
    if order = 0 ∨ cap < cost * order then none
    else costs cap (cost * order) tail

theorem bounded_product (cap start : Nat) (orders : List Nat) (out : Nat)
    (h : start ≤ cap) (accepted : costs cap start orders = some out) :
    out = start * product orders ∧ out ≤ cap := by
  induction orders generalizing start with
  | nil =>
    simp [costs] at accepted
    simp [← accepted, h, product]
  | cons head tail ih =>
    simp only [costs] at accepted
    split at accepted
    · contradiction
    · rename_i bound
      have next := ih (start * head) (by omega) accepted
      simpa [product, Nat.mul_assoc] using next

theorem branch_refusal (cap : Nat) (orders : List Nat) (positive : 1 ≤ cap)
    (over : cap < product orders) : costs cap 1 orders = none := by
  cases h : costs cap 1 orders with
  | none => rfl
  | some out =>
    obtain ⟨exactCost, le⟩ := bounded_product cap 1 orders out positive h
    simp at exactCost
    omega

-- Only skip a first-derivative column when each component is constant
-- with respect to every identifier in this system.
def streamed (eqs : List α) (vars : List β)
    (zero : α → β → β → Bool) (constant : β → Bool) :=
  vars.all fun j => constant j || vars.all fun k => eqs.all fun e => zero e j k

theorem constant_skip (eqs : List α) (vars : List β) (zero : α → β → β → Bool)
    (constant : β → Bool)
    (correct : ∀ j ∈ vars, constant j = true →
                 ∀ k ∈ vars, ∀ e ∈ eqs, zero e j k = true) :
    streamed eqs vars zero constant = allZero eqs vars zero := by
  rw [← columns_equivalent, Bool.eq_iff_iff]
  simp only [streamed, columns, List.all_eq_true, Bool.or_eq_true]
  constructor
  · intro run j hj
    rcases run j hj with skip | checked
    · exact correct j hj skip
    · exact checked
  · intro run j hj
    exact .inr (run j hj)

-- Before transposition the last row is the solution vector and all other
-- rows form I. After direct construction the last column holds that vector.
def oldRows (x : Nat → Int) (n i j : Nat) :=
  if i = n then x j else if i = j then 1 else 0

def direct (x : Nat → Int) (n i j : Nat) :=
  if j = n then x i else if i = j then 1 else 0

theorem augmented_equivalent (x : Nat → Int) (n i j : Nat) :
    direct x n i j = oldRows x n j i := by
  simp [direct, oldRows, eq_comm]

theorem augmented_bounds {n i : Nat} (hi : i < n) (fit : n < 4294967295) :
    i < n + 1 ∧ n < n + 1 ∧ n + 1 ≤ 4294967295 := by
  omega

theorem row_bounds {actual expected width vars i j : Nat} (rows : actual = expected)
    (row : i < expected) (nonempty : 0 < width) (size : width - 1 = vars) (col : j ≤ vars) :
    i < actual ∧ j < width ∧ vars < width := by
  omega

inductive Sign where
  | neg | zero | pos
  deriving DecidableEq

def times : Sign → Sign → Sign
  | .zero, _ | _, .zero => .zero
  | .neg, .neg | .pos, .pos => .pos
  | _, _ => .neg

def powSign (s : Sign) : Nat → Sign
  | 0 => .pos
  | n + 1 => times s (powSign s n)

theorem negative_power (n : Nat) :
    powSign .neg n = if n % 2 = 0 then .pos else .neg := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [powSign, ih]
    split <;> split
    · omega
    · rfl
    · rfl
    · omega

theorem positive_power (n : Nat) : powSign .pos n = .pos := by
  induction n with
  | zero => rfl
  | succ n ih => rw [powSign, ih]; rfl

def candidates (n : Nat) : Sign → List Sign
  | .zero => [.zero]
  | .pos => if n % 2 = 0 then [.neg, .pos] else [.pos]
  | .neg => if n % 2 = 0 then [] else [.neg]

-- For positive exponent every admissible sign occurs exactly once.
-- The magnitude is the nonnegative real principal nth root of |rhs|.
theorem sign_complete {n : Nat} (positive : 0 < n) (s rhs : Sign) :
    s ∈ candidates n rhs ↔ powSign s n = rhs := by
  have z : powSign .zero n = .zero := by
    cases n with
    | zero => omega
    | succ n => rw [powSign]; cases powSign .zero n <;> rfl
  cases s <;> cases rhs <;> by_cases parity : n % 2 = 0 <;>
    simp [candidates, z, negative_power, positive_power, parity]

theorem signs_unique (n : Nat) (rhs : Sign) : (candidates n rhs).Nodup := by
  cases rhs <;> by_cases parity : n % 2 = 0 <;> simp [candidates, parity]

/- A frame can lack a table, contain no binding for the requested name, or
   supply its value. A missing table stops lookup. A miss advances outward.
   The global option already accounts for quoted global names. -/
inductive Frame (α : Type) where
  | unavailable
  | miss
  | found (v : α)

def nearest (global : Option α) : List (Frame α) → Option α
  | [] => global
  | .unavailable :: _ => none
  | .found v :: _ => some v
  | .miss :: rest => nearest global rest

-- Count the local frames inspected, not the links skipped to reach global.
def lookupLocal (global : Option α) : Nat → List (Frame α) → Option α × Nat
  | 0, _ => (global, 0)
  | _ + 1, [] => (global, 0)
  | _ + 1, .unavailable :: _ => (none, 1)
  | _ + 1, .found v :: _ => (some v, 1)
  | k + 1, .miss :: rest =>
    let r := lookupLocal global k rest
    (r.1, r.2 + 1)

theorem lookup_prefix (global : Option α) (k : Nat) (locals : List (Frame α)) :
    (lookupLocal global k locals).1 = nearest global (locals.take k) := by
  induction k generalizing locals with
  | zero => simp [lookupLocal, nearest]
  | succ k ih =>
    cases locals with
    | nil => simp [lookupLocal, nearest]
    | cons head tail => cases head <;> simp [lookupLocal, nearest, ih]

theorem lookup_bound (global : Option α) (k : Nat) (locals : List (Frame α)) :
    (lookupLocal global k locals).2 ≤ min k locals.length := by
  induction k generalizing locals with
  | zero => simp [lookupLocal]
  | succ k ih =>
    cases locals with
    | nil => simp [lookupLocal]
    | cons head tail =>
      have h := ih tail
      cases head <;> simp only [lookupLocal, List.length_cons] <;> omega

theorem lookup_all (global : Option α) (locals : List (Frame α)) :
    (lookupLocal global locals.length locals).1 = nearest global locals := by
  rw [lookup_prefix, List.take_length]

theorem lookup_python (global : Option α) (first second : Frame α)
    (deeper : List (Frame α)) :
    (lookupLocal global 2 (first :: second :: deeper)).1 = nearest global [first, second] := by
  rw [lookup_prefix]
  rfl

-- The local-value stack stores (protection level, value) pairs. Popping
-- one pair preserves parity, decreases the cursor, and reads in range.
theorem lookup_pair (size cursor : Nat) (h : cursor ≤ size) (pos : 0 < cursor)
    (even : cursor % 2 = 0) :
    2 ≤ cursor ∧ cursor - 2 < size ∧ cursor - 1 < size ∧
    (cursor - 2) % 2 = 0 ∧ cursor - 2 < cursor := by
  omega

end Solve
