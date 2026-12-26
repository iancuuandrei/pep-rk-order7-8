/-
# Rooted trees: the computational core

Everything in this file is plain structural recursion over core Lean (no Mathlib import), so that the
Lean *kernel* can evaluate it quickly.  The mathematics built on top of it lives in
`PepRK/RootedTrees.lean`.

A rooted tree is a node with a list of subtrees.  Rooted trees are considered up to reordering of
children; instead of a canonical representative we use a complete isomorphism invariant
`RTree.key : RTree → ℕ` (`RTree.key_eq_iff_iso` in `PepRK/Basic.lean` proves that two trees have
the same key exactly when they are isomorphic).
-/

namespace PepRK

/-- Rooted trees: a root together with the list of its child subtrees. -/
inductive RTree : Type
  | node : List RTree → RTree

namespace RTree

/-- The one-vertex tree `•`. -/
def leaf : RTree := .node []

/-- The child subtrees of the root. -/
def children : RTree → List RTree
  | .node cs => cs

/-! ## Order, density -/

mutual
/-- `|τ|`: the number of vertices. -/
def order : RTree → Nat
  | .node cs => orderL cs + 1
/-- Total number of vertices of a forest. -/
def orderL : List RTree → Nat
  | [] => 0
  | c :: cs => order c + orderL cs
end

mutual
/-- `γ(τ)`: the density, `γ([τ₁,…,τₘ]) = |τ| γ(τ₁)⋯γ(τₘ)`. -/
def density : RTree → Nat
  | .node cs => (orderL cs + 1) * densityL cs
/-- Product of the densities of a forest. -/
def densityL : List RTree → Nat
  | [] => 1
  | c :: cs => density c * densityL cs
end

end RTree

/-! ## Isomorphism keys -/

/-- An injective pairing `ℕ × ℕ → ℕ` that never takes the value `0`
(see `mix_inj` in `PepRK/Basic.lean`). -/
def mix (a b : Nat) : Nat := (a + b) * (a + b) + a + 1

/-- An injective encoding of lists of naturals. -/
def combine : List Nat → Nat
  | [] => 0
  | k :: ks => mix k (combine ks)

/-- Insertion into a list, before the first element that is at least as large. -/
def ins (a : Nat) : List Nat → List Nat
  | [] => [a]
  | b :: bs => bif Nat.ble a b then a :: b :: bs else b :: ins a bs

/-- Insertion sort. -/
def isort : List Nat → List Nat
  | [] => []
  | a :: as => ins a (isort as)

/-- Key of a node from the list of keys of its children. -/
def nodeKey (ks : List Nat) : Nat := combine (isort ks)

namespace RTree

mutual
/-- Isomorphism key: invariant under reordering of children at every vertex, and complete. -/
def key : RTree → Nat
  | .node cs => nodeKey (keys cs)
/-- Keys of a forest. -/
def keys : List RTree → List Nat
  | [] => []
  | c :: cs => key c :: keys cs
end

/-- How many entries of `ks` equal `k`. -/
def countKey (k : Nat) : List Nat → Nat
  | [] => 0
  | a :: as => bif Nat.beq a k then countKey k as + 1 else countKey k as

mutual
/-- `σ(τ)`: the symmetry coefficient (order of the automorphism group),
`σ([τ₁^{m₁},…,τₖ^{mₖ}]) = ∏ mᵢ! σ(τᵢ)^{mᵢ}` for pairwise non-isomorphic `τᵢ`. The factorials are produced
one child at a time: a child contributes the number of isomorphic siblings in the remaining list, plus one. -/
def symmetry : RTree → Nat
  | .node cs => symmetryL cs
/-- Symmetry coefficient of a forest. -/
def symmetryL : List RTree → Nat
  | [] => 1
  | c :: cs => symmetry c * (countKey (key c) (keys cs) + 1) * symmetryL cs
end

end RTree

/-! ## Cutting edges

`t.cuts` runs through all `2^(|t|-1)` subsets of the edges of `t`. Deleting the edges in the subset splits
`t` into a forest of connected components, each rooted at its vertex closest to the root of `t`; contracting
every component to a point turns `t` into the *skeleton* tree.  -/

/-- The result of cutting a set of edges of a tree (or forest). -/
structure Cut where
  /-- children, in the component of the root, of the root -/
  kept : List RTree
  /-- all components that do not contain the root -/
  others : List RTree
  /-- children of the root of the skeleton -/
  skel : List RTree

namespace Cut
/-- The connected component that contains the root. -/
def top (p : Cut) : RTree := .node p.kept
/-- The skeleton: every component contracted to one vertex. -/
def skeleton (p : Cut) : RTree := .node p.skel
/-- All connected components. -/
def forest (p : Cut) : List RTree := p.top :: p.others
end Cut

mutual
/-- All ways of cutting edges of a tree. The first entry is the empty cut. -/
def RTree.cuts : RTree → List Cut
  | .node cs => cutsL cs
/-- All ways of cutting edges in the tree obtained by joining a forest to a new root. For every child the
edge to the root is either kept (the component of the child is merged with that of the root) or cut. -/
def cutsL : List RTree → List Cut
  | [] => [⟨[], [], []⟩]
  | c :: cs =>
    (RTree.cuts c).flatMap fun p => (cutsL cs).flatMap fun q =>
      [⟨.node p.kept :: q.kept, p.others ++ q.others, p.skel ++ q.skel⟩,
       ⟨q.kept, .node p.kept :: (p.others ++ q.others), .node p.skel :: q.skel⟩]
end

/-! ## Spines: trees with a distinguished leaf

A pair (tree `τ`, leaf `ℓ` at distance `m` from the root) is the same thing as the list
`[F₀, …, F_{m-1}]` of side forests along the path from the root to `ℓ`: `Fᵢ` consists of the children of the
`i`-th vertex of the path that are not on the path. -/

/-- The tree with side forests `S` along a path that ends in a leaf. -/
def ofSpine : List (List RTree) → RTree
  | [] => .leaf
  | F :: S => .node (ofSpine S :: F)

/-- The energy-preserving conjugate `τ*(ℓ)` of Celledoni, McLachlan, Owren and Quispel (2010): move the leaf
`ℓ` from its parent to the root, and make the former parent of `ℓ` the new root.  This reverses the path from
the root to `ℓ` and leaves all side forests where they are. -/
def conjSpine (S : List (List RTree)) : RTree := ofSpine S.reverse

/-! ## Enumeration of all plane trees and spines of a given size -/

/-- All lists of trees with `n` vertices in total (`fuel ≥ n` suffices). -/
def forests : (fuel n : Nat) → List (List RTree)
  | _, 0 => [[]]
  | 0, _ + 1 => []
  | f + 1, n + 1 =>
    (List.range (n + 1)).flatMap fun k => (forests f k).flatMap fun cs =>
      (forests f (n - k)).map fun ds => .node cs :: ds

/-- The path vertices together with their side forests, seen as a forest, give back the spine. -/
def spineOf (cs : List RTree) : List (List RTree) := cs.map RTree.children

end PepRK
