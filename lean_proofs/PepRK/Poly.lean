import PepRK.FreeTree

/-!
# Polynomials with rational coefficients, evaluated by the kernel

`Poly` is a naive representation of polynomials in the atoms `0, 1, 2, …`.  It is used to verify identities between
the free-tree functionals `E(T)` and the rows of the referee's tables, see `PepRK/Bridge.lean`.

* `pairP val x y` is `E(T)`, for the tree `T` obtained from `x` and `y` by merging the roots, as a polynomial, if the
  elementary weight of the tree number `i` is the polynomial `val i`;
* `valV p`: the atoms are the coefficients `v` of its modified vector field.
-/

namespace PepRK
open RTree

/-- Polynomials with rational coefficients: lists of terms (monomial, coefficient), sorted by monomials.  A monomial is
a sorted list of atoms. -/
abbrev Poly := List (List Nat × Rat)

namespace Poly

/-- Equality of monomials. -/
def meq : List Nat → List Nat → Bool
  | [], [] => true
  | a :: l, b :: m => Nat.beq a b && meq l m
  | _, _ => false

/-- The lexicographic order of monomials. -/
def mle : List Nat → List Nat → Bool
  | [], _ => true
  | _ :: _, [] => false
  | a :: l, b :: m => bif Nat.beq a b then mle l m else Nat.ble a b

/-- Merge the term `(m, x)` into a polynomial and continue with `f`. -/
def merge (m : List Nat) (x : Rat) (f : Poly → Poly) : Poly → Poly
  | [] => (m, x) :: f []
  | (n, y) :: b =>
    bif meq m n then (bif x + y == 0 then f b else (n, x + y) :: f b)
    else bif mle m n then (m, x) :: f ((n, y) :: b)
    else (n, y) :: merge m x f b

/-- `r a + b` -/
def add (r : Rat) : Poly → Poly → Poly
  | [] => fun b => b
  | (m, x) :: a => merge m (r * x) (add r a)

/-- `x m a + acc` for a monomial `m`. -/
def mulTerm (m : List Nat) (x : Rat) : Poly → Poly → Poly
  | [], acc => acc
  | (n, y) :: a, acc => mulTerm m x a (merge (m.foldr ins n) (x * y) (fun b => b) acc)

/-- `a b + acc` -/
def mul : Poly → Poly → Poly → Poly
  | [], _, acc => acc
  | ([], x) :: a, b, acc => mul a b (add x b acc)
  | (k :: m, x) :: a, b, acc => mul a b (mulTerm (k :: m) x b acc)

section Sound
variable {K : Type*} [Field K]

/-- Value of a polynomial at the point `w`. -/
def pval (w : ℕ → K) (a : Poly) : K := (a.map fun t => (t.2 : K) * (t.1.map w).prod).sum

theorem pval_nil (w : ℕ → K) : pval w [] = 0 := rfl

theorem pval_cons (w : ℕ → K) (t : List ℕ × ℚ) (a : Poly) :
    pval w (t :: a) = t.2 * (t.1.map w).prod + pval w a := by simp [pval]

theorem meq_eq : ∀ {l m : List ℕ}, meq l m = true → l = m
  | [], [], _ => rfl
  | [], _ :: _, h => by simp [meq] at h
  | _ :: _, [], h => by simp [meq] at h
  | a :: l, b :: m, h => by
    rw [meq, Bool.and_eq_true] at h
    rw [Nat.eq_of_beq_eq_true h.1, meq_eq h.2]

variable [CharZero K]

theorem pval_merge (w : ℕ → K) (m : List ℕ) (x : ℚ) {f : Poly → Poly} {F : K} (hf : ∀ b, pval w (f b) = F + pval w b) :
    ∀ b, pval w (merge m x f b) = x * (m.map w).prod + F + pval w b
  | [] => by rw [merge, pval_cons, hf]; ring
  | (n, y) :: b => by
    rw [merge]
    cases h : meq m n with
    | true =>
      have h1 := meq_eq h
      subst h1
      rw [Bool.cond_true]
      cases h2 : (x + y == 0) with
      | true =>
        have h3 : (x : K) + y = 0 := by exact_mod_cast (eq_of_beq h2 : x + y = 0)
        rw [Bool.cond_true, hf, pval_cons]; linear_combination -(m.map w).prod * h3
      | false => rw [Bool.cond_false, pval_cons, hf, pval_cons]; push_cast; ring
    | false =>
      rw [Bool.cond_false]
      cases mle m n
      · rw [Bool.cond_false, pval_cons, pval_merge w m x hf b, pval_cons]; ring
      · rw [Bool.cond_true, pval_cons, hf]; ring

theorem pval_add (w : ℕ → K) (r : ℚ) : ∀ a b, pval w (add r a b) = r * pval w a + pval w b
  | [], b => by rw [add, pval_nil]; ring
  | (m, x) :: a, b => by
    rw [add, pval_merge w m (r * x) (fun b => pval_add w r a b), pval_cons]; push_cast; ring

omit [CharZero K] in
theorem prod_foldr_ins (w : ℕ → K) (n : List ℕ) : ∀ m : List ℕ,
    ((m.foldr ins n).map w).prod = (m.map w).prod * (n.map w).prod
  | [] => by simp
  | a :: m => by
    rw [List.foldr_cons, ((ins_perm a _).map w).prod_eq, List.map_cons, List.prod_cons, prod_foldr_ins w n m,
      List.map_cons, List.prod_cons]; ring

theorem pval_mulTerm (w : ℕ → K) (m : List ℕ) (x : ℚ) : ∀ a acc,
    pval w (mulTerm m x a acc) = x * (m.map w).prod * pval w a + pval w acc
  | [], acc => by rw [mulTerm, pval_nil]; ring
  | (n, y) :: a, acc => by
    rw [mulTerm, pval_mulTerm w m x a, pval_merge w _ _ (F := 0) (fun b => by ring), prod_foldr_ins, pval_cons]
    push_cast; ring

theorem pval_mul (w : ℕ → K) (b : Poly) : ∀ a acc, pval w (mul a b acc) = pval w a * pval w b + pval w acc
  | [], acc => by rw [mul, pval_nil]; ring
  | ([], x) :: a, acc => by rw [mul, pval_mul w b a, pval_add, pval_cons]; simp; ring
  | (k :: m, x) :: a, acc => by rw [mul, pval_mul w b a, pval_mulTerm, pval_cons]; ring

end Sound
end Poly

/-! ## `E(T)` as a polynomial -/

open Table

/-- Position of the number `k` in a list, counted from `i`. -/
def findKey (k : Nat) : List Nat → Nat → Option Nat
  | [], _ => none
  | a :: l, i => bif Nat.beq a k then some i else findKey k l (i + 1)

/-- Index of the first tree of order `r` in the table. -/
def firstOf (r : Nat) : Nat := [0, 0, 1, 2, 4, 8, 17, 37, 85].getD r 200

/-- Index of a rooted tree in the table. -/
def treeIdx (t : RTree) : Option Nat := findKey t.key (allKeys.drop (firstOf t.order)) (firstOf t.order)

/-- A product of elementary weights as a polynomial. -/
def prodP (val : Nat → Poly) : List RTree → Option Poly
  | [] => some [([], 1)]
  | t :: l => match treeIdx t, prodP val l with
    | some i, some r => some (Poly.mul (val i) r [])
    | _, _ => none

/-- A signed sum of products of elementary weights as a polynomial. -/
def termsP (val : Nat → Poly) : List BTerm → Option Poly
  | [] => some []
  | (sg, l) :: ts => match prodP val l, termsP val ts with
    | some a, some r => some (Poly.add (bif sg then 1 else -1) a r)
    | _, _ => none

/-- `E(T)` as a polynomial, for the tree `T` obtained from `x` and `y` by merging the roots. -/
def pairP (val : Nat → Poly) (x y : RTree) : Option Poly := termsP val (epairT x y)

/-- A monomial of the table in the coefficients `v(τⱼ)` of the modified vector field of a method of order `p`: `none` if
it vanishes, because `v(τ) = 0` for `2 ≤ |τ| ≤ p`; the factors `v(•) = 1` are omitted. -/
def monoV (p : Nat) : List (Nat × Nat) → Option (List Nat)
  | [] => some []
  | (j, k) :: l => match monoV p l with
    | none => none
    | some m =>
      bif Nat.beq j 0 || Nat.beq k 0 then some m
      else bif Nat.ble (rec j).order p then none
      else some ((List.replicate k j).foldr ins m)

/-- Add monomials of the table to a polynomial. -/
def addTermsV (p : Nat) : List Term → Poly → Poly
  | [], acc => acc
  | t :: l, acc => match monoV p t.factors with
    | none => addTermsV p l acc
    | some m => addTermsV p l (Poly.merge m ((t.num : Rat) / t.den) (fun b => b) acc)

/-- `v(τᵢ)` itself. -/
def atomV (p i : Nat) : Poly :=
  bif Nat.beq i 0 then [([], 1)] else bif Nat.ble (rec i).order p then [] else [([i], 1)]

/-- The elementary weight of the tree number `i` as a polynomial in the coefficients of the modified vector field. -/
def valV (p i : Nat) : Poly := addTermsV p (rec i).terms (atomV p i)

section Sound
open Poly
variable {K : Type*} [Field K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K}

theorem findKey_sound {k : ℕ} : ∀ {l : List ℕ} {i j : ℕ}, findKey k l i = some j → ∃ m, j = i + m ∧ l[m]? = some k
  | [], i, j, h => by simp [findKey] at h
  | a :: l, i, j, h => by
    rw [findKey, cond_beq] at h
    split_ifs at h with h1
    · rw [Option.some.injEq] at h; subst h1; exact ⟨0, by omega, rfl⟩
    · obtain ⟨m, h2, h3⟩ := findKey_sound h
      exact ⟨m + 1, by omega, by simpa using h3⟩

theorem treeIdx_sound {t : RTree} {i : ℕ} (h : treeIdx t = some i) : i < 200 ∧ Iso (tree i) t := by
  obtain ⟨m, h1, h2⟩ := findKey_sound h
  rw [List.getElem?_drop, ← h1, allKeys, List.getElem?_map] at h2
  obtain ⟨r, hr, hk⟩ := Option.map_eq_some_iff.1 h2
  obtain ⟨h3, h4⟩ := List.getElem?_eq_some_iff.1 hr
  have h5 : i < 200 := by rw [recs_length] at h3; exact h3
  refine ⟨h5, key_eq_iff_iso.1 ?_⟩
  obtain ⟨h6, h7⟩ := rec_eq h5
  rw [tree, h7, h4]; exact hk

variable [CharZero K] {val : ℕ → Poly} {w : ℕ → K}

theorem prodP_sound (hval : ∀ i < 200, pval w (val i) = Phi A b (tree i)) : ∀ (l : List RTree) (r : Poly),
    prodP val l = some r → pval w r = (l.map (Phi A b)).prod
  | [], r, h => by rw [prodP, Option.some.injEq] at h; subst h; simp [pval]
  | t :: l, r, h => by
    unfold prodP at h
    split at h
    · rename_i i r' hi hr'
      rw [Option.some.injEq] at h; subst h
      obtain ⟨h1, h2⟩ := treeIdx_sound hi
      rw [pval_mul, hval i h1, prodP_sound hval l r' hr', Phi_invariant A b h2, List.map_cons, List.prod_cons, pval_nil,
        add_zero]
    · exact absurd h (by simp)

theorem termsP_sound (hval : ∀ i < 200, pval w (val i) = Phi A b (tree i)) : ∀ (l : List BTerm) (r : Poly),
    termsP val l = some r → pval w r = (l.map (bval (Phi A b))).sum
  | [], r, h => by rw [termsP, Option.some.injEq] at h; subst h; rfl
  | (sg, l) :: ts, r, h => by
    unfold termsP at h
    split at h
    · rename_i a r' ha hr'
      rw [Option.some.injEq] at h; subst h
      rw [pval_add, prodP_sound hval l a ha, termsP_sound hval ts r' hr', List.map_cons, List.sum_cons, bval]
      cases sg <;> simp
    · exact absurd h (by simp)

theorem pairP_sound (hval : ∀ i < 200, pval w (val i) = Phi A b (tree i)) {x y : RTree} {r : Poly}
    (h : pairP val x y = some r) : pval w r = epair A b x y := by
  rw [epair_eq, termsP_sound hval _ r h]

variable {p : ℕ}

/-- The coefficients of the modified vector field, by index. -/
def vOf (A : Fin s → Fin s → K) (b : Fin s → K) (j : ℕ) : K := modified (Phi A b) (tree j)

omit [CharZero K] in
theorem vOf_zero (hp : 1 ≤ p) (H : HasOrder A b p) : vOf A b 0 = 1 := by
  rw [vOf, tree_zero, modified_leaf, H leaf (by rw [order_leaf]; exact hp)]; simp

omit [CharZero K] in
theorem vOf_small (H : HasOrder A b p) {j : ℕ} (hj : j < 200) (h0 : j ≠ 0) (hp : (rec j).order ≤ p) : vOf A b j = 0 := by
  have h3 := (tables_scalars hj).1
  rw [vOf, modified_of_hasOrder H (by rw [h3]; exact hp), unit, ite_eq_right]
  intro h4
  refine h0 (tree_key_inj hj (by norm_num) ?_)
  rw [eq_leaf_of_order h4, tree_zero]

omit [CharZero K] in
theorem monoV_sound (hp : 1 ≤ p) (H : HasOrder A b p) : ∀ l : List (ℕ × ℕ), (∀ f ∈ l, f.1 < 200) →
    (l.map fun f => vOf A b f.1 ^ f.2).prod = match monoV p l with
      | none => 0
      | some m => (m.map (vOf A b)).prod
  | [], _ => by simp [monoV]
  | (j, k) :: l, hl => by
    have ih := monoV_sound hp H l fun f hf => hl f (by simp [hf])
    rw [List.map_cons, List.prod_cons, ih, monoV]
    cases monoV p l with
    | none => simp
    | some m =>
      simp only
      cases h1 : (Nat.beq j 0 || Nat.beq k 0) with
      | true =>
        rw [Bool.cond_true]
        rw [Bool.or_eq_true] at h1
        rcases h1 with h1 | h1
        · rw [Nat.eq_of_beq_eq_true h1, vOf_zero hp H]; simp
        · rw [Nat.eq_of_beq_eq_true h1]; simp
      | false =>
        have hj : j ≠ 0 := by rintro rfl; simp at h1
        have hk : k ≠ 0 := by rintro rfl; simp at h1
        rw [Bool.cond_false]
        cases h2 : Nat.ble (rec j).order p with
        | true =>
          rw [Bool.cond_true, vOf_small H (hl (j, k) (by simp)) hj (Nat.le_of_ble_eq_true h2)]; simp [hk]
        | false =>
          rw [Bool.cond_false]; simp only
          rw [prod_foldr_ins, List.map_replicate, List.prod_replicate]

theorem addTermsV_sound (hp : 1 ≤ p) (H : HasOrder A b p) : ∀ (l : List Term) (acc : Poly),
    (∀ t ∈ l, ∀ f ∈ t.factors, f.1 < 200) →
    pval (vOf A b) (addTermsV p l acc) = (l.map fun t => termVal t (vOf A b)).sum + pval (vOf A b) acc
  | [], acc, _ => by simp [addTermsV]
  | t :: l, acc, hl => by
    have h1 := monoV_sound hp H t.factors (hl t (by simp))
    have ih := fun acc => addTermsV_sound hp H l acc fun t ht => hl t (by simp [ht])
    rw [List.map_cons, List.sum_cons, termVal, h1, addTermsV]
    cases monoV p t.factors with
    | none => simp only; rw [ih]; ring
    | some m =>
      simp only
      rw [ih, pval_merge _ _ _ (F := 0) (fun b => by ring)]; push_cast; ring

theorem valV_sound (hp : 1 ≤ p) (H : HasOrder A b p) (i : ℕ) (hi : i < 200) :
    pval (vOf A b) (valV p i) = Phi A b (tree i) := by
  have hf : ∀ t ∈ (rec i).terms, ∀ f ∈ t.factors, f.1 < 200 := fun t ht f hf => by
    have h1 := allB_iff.1 (allB_iff.1 (allB_iff.1 factorsLt i (List.mem_range.2 hi)) t ht) f hf
    have := Nat.le_of_ble_eq_true h1; omega
  rw [valV, addTermsV_sound hp H _ _ hf]
  have h1 := tables_modEq_sound hi (Phi_invariant A b)
  have h2 : pval (vOf A b) (atomV p i) = vOf A b i := by
    rw [atomV, cond_beq]
    split_ifs with h0
    · subst h0; rw [vOf_zero hp H]; simp [pval]
    · cases h3 : Nat.ble (rec i).order p with
      | true => rw [Bool.cond_true, vOf_small H hi h0 (Nat.le_of_ble_eq_true h3)]; rfl
      | false => simp [pval]
  rw [h2, vOf, h1]
  show ((rec i).terms.map fun t => termVal t fun j => modified (Phi A b) (tree j)).sum + _ = _
  ring

end Sound
end PepRK
