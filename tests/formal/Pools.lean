import Std

/- A slot denotes one whole object (pool and index, numbered globally).
   An owner is the unique allocation handle, independent of how many gens
   refer to it. The machine bitmap is the occupied projection of 'atSlot'.
   CBMC checks single-bit transitions, offsets and the migration adapter. -/
namespace Pools

abbrev Map := Nat → Option Nat
structure State where
  held : Map
  atSlot : Map

def write (m : Map) (i : Nat) (v : Option Nat) : Map :=
  fun j => if j = i then v else m j

def Valid (s : State) :=
  ∀ i a, s.held i = some a ↔ s.atSlot a = some i

def empty : State := ⟨fun _ => none, fun _ => none⟩
def reserve (s : State) (i a : Nat) : State :=
  ⟨write s.held i (some a), write s.atSlot a (some i)⟩
def release (s : State) (i a : Nat) : State :=
  ⟨write s.held i none, write s.atSlot a none⟩

theorem empty_valid : Valid empty := by
  intro i a
  simp [empty]

theorem reserve_valid {s : State} {i a : Nat} (h : Valid s)
    (unused : s.held i = none) (free : s.atSlot a = none) :
    Valid (reserve s i a) := by
  intro j b
  by_cases hj : j = i
  · subst j
    by_cases hb : b = a
    · subst b; simp [reserve, write]
    · simp [reserve, write, hb, Ne.symm hb, ← h i b, unused]
  · by_cases hb : b = a
    · subst b; simp [reserve, write, hj, Ne.symm hj, h j a, free]
    · simpa [reserve, write, hj, hb] using h j b

theorem release_valid {s : State} {i a : Nat} (h : Valid s)
    (live : s.held i = some a) : Valid (release s i a) := by
  have owner := (h i a).mp live
  intro j b
  by_cases hj : j = i
  · subst j
    by_cases hb : b = a
    · subst b; simp [release, write]
    · simp [release, write, hb, Ne.symm hb, ← h i b, live]
  · by_cases hb : b = a
    · subst b; simp [release, write, hj, Ne.symm hj, h j a, owner]
    · simpa [release, write, hj, hb] using h j b

theorem exclusive {s : State} (h : Valid s) {i j a : Nat}
    (hi : s.held i = some a) (hj : s.held j = some a) : i = j := by
  exact Option.some.inj (((h i a).mp hi).symm.trans ((h j a).mp hj))

-- A temporary handle owns the destination while memcpy still reads the
-- source. No release or ownership transfer occurs on failed allocation.
theorem copy_live {s : State} (h : Valid s) {i t a b : Nat}
    (src : s.held i = some a) (fresh : s.held t = none) (free : s.atSlot b = none) :
    a ≠ b ∧ (reserve s t b).held i = some a ∧ (reserve s t b).held t = some b := by
  have hi : i ≠ t := by intro e; subst t; simp [src] at fresh
  have ha : a ≠ b := by intro e; subst b; simp [(h i a).mp src] at free
  simp [ha, reserve, write, hi, src]

def grow (s : State) (i a : Nat) (dst : Option Nat) :=
  match dst with
  | none => s
  | some b => reserve (release s i a) i b

theorem failed_unchanged (s : State) (i a : Nat) : grow s i a none = s := rfl

theorem grow_valid {s : State} (h : Valid s) {i a : Nat} {dst : Option Nat}
    (src : s.held i = some a) (free : ∀ b, dst = some b → s.atSlot b = none) :
    Valid (grow s i a dst) := by
  cases dst with
  | none => exact h
  | some b =>
    apply reserve_valid (release_valid h src)
    · simp [release, write]
    · simp [release, write, free b rfl]

theorem neighbour {s : State} {i j a : Nat} (dst : Option Nat) (different : j ≠ i) :
    (grow s i a dst).held j = s.held j := by
  cases dst <;> simp [grow, reserve, release, write, different]

inductive History : State → Prop where
  | init : History empty
  | take {s i a} : History s → s.held i = none → s.atSlot a = none → History (reserve s i a)
  | drop {s i a} : History s → s.held i = some a → History (release s i a)
  | resize {s i a dst} : History s → s.held i = some a →
      (∀ b, dst = some b → s.atSlot b = none) → History (grow s i a dst)

theorem history_valid {s : State} (r : History s) : Valid s := by
  induction r with
  | init => exact empty_valid
  | take _ u f h => exact reserve_valid h u f
  | drop _ a h => exact release_valid h a
  | resize _ a f h => exact grow_valid h a f

theorem never_reused {s : State} (r : History s) {i a : Nat} (src : s.held i = some a) :
    s.atSlot a ≠ none := by
  simp [((history_valid r) i a).mp src]

theorem separated {stride i j offset : Nat} (order : i < j) (inside : offset < stride)
    (base : Nat) : base + i*stride + offset < base + j*stride := by
  have bound := Nat.mul_le_mul_right stride order
  rw [Nat.succ_mul] at bound
  omega

/- The edit buffer is borrowed and excluded. Each committed console line
   owns one buffer. A full log may reuse the oldest buffer for short input,
   or acquire a replacement and release the old one. Refusal is atomic. -/
inductive Console (capacity : Nat) : Nat → Nat → Nat → Nat → Prop where
  | init {n} (fits : n ≤ capacity) : Console capacity n n 0 0
  | append {n k a f} (h : Console capacity n k a f) (room : k < capacity) :
      Console capacity n (k + 1) (a + 1) f
  | reuse {n a f} (h : Console capacity n capacity a f) :
      Console capacity n capacity a f
  | replace {n a f} (h : Console capacity n capacity a f) :
      Console capacity n capacity (a + 1) (f + 1)
  | refuse {n k a f} (h : Console capacity n k a f) : Console capacity n k a f

theorem console_owners {cap n k a f : Nat} (h : Console cap n k a f) :
    n + a = k + f ∧ n ≤ k ∧ k ≤ cap := by
  induction h <;> omega

theorem console_plateau {cap k a f : Nat} (h : Console cap cap k a f) :
    k = cap ∧ a = f := by
  have := console_owners h
  omega

end Pools
