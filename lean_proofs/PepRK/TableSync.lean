import PepRK.Table
import Lean.Data.Json
import Lean.Elab.Command

/-!
# The Lean tables are the referee's tables

`PepRK/Table.lean` is a transcription of `referee/tables_order8.json`.  When this file is compiled, the JSON file is
read again and compared with the Lean data entry by entry: order, density, symmetry coefficient, children and
modified-equation monomials of all 200 trees, and all annihilator rows.  Any difference is a build error.

This is a test of the transcription only; no theorem depends on it.  That the tables are *correct* is proved in
`PepRK/RootedTrees.lean`.
-/

namespace PepRK.TableSync
open Lean Table

/-- Reads the JSON file and returns the list of differences. -/
def differences (path : System.FilePath) : IO (Array String) := do
  let json ← IO.ofExcept (Json.parse (← IO.FS.readFile path))
  let get {α : Type} [FromJson α] (j : Json) (key : String) : IO α := IO.ofExcept (j.getObjValAs? α key)
  let trees : Array Json ← get json "trees"
  let monomials : Array (Array Json) ← get json "mod_eq_terms"
  let conditions : Json ← get json "ep_by_order"
  let mut diffs : Array String := #[]
  unless trees.size == recs.length && monomials.size == recs.length do
    diffs := diffs.push s!"number of trees: {trees.size}, {monomials.size} instead of {recs.length}"
  for (r, i) in recs.zipIdx do
    let t := trees[i]!
    let data : List Nat := [← get t "order", ← get t "gamma", ← get t "sigma"]
    let children : List Nat ← get t "children"
    unless data == [r.order, r.gamma, r.sigma] && children == r.children do
      diffs := diffs.push s!"tree {i}"
    let mut terms : List (Nat × Nat × List (Nat × Nat)) := []
    for m in monomials[i]! do
      let factors : List (Array Nat) ← get m "factors"
      terms := (← get m "num", ← get m "den", factors.map fun f => (f[0]!, f[1]!)) :: terms
    unless terms.reverse == r.terms.map fun x => (x.num, x.den, x.factors) do
      diffs := diffs.push s!"modified equation of tree {i}"
  for r in List.range' 2 7 do
    let rows : List Json ← get (← get conditions (toString r)) "annihilator_sparse"
    let rows' : List (List (Nat × Int)) ← rows.mapM fun row => do
      let entries : List (Array Int) ← get row "w_sparse"
      return entries.map fun e => (e[0]!.toNat, e[1]!)
    unless rows' == ann r do
      diffs := diffs.push s!"annihilator of order {r}"
  return diffs

run_cmd do
  let file : System.FilePath := ← getFileName
  let root := (← IO.FS.realPath file).parent.bind (·.parent) |>.bind (·.parent)
  let path := (root.getD ".") / "referee" / "tables_order8.json"
  let diffs ← differences path
  unless diffs.isEmpty do throwError "the Lean tables differ from {path}: {diffs}"

end PepRK.TableSync
