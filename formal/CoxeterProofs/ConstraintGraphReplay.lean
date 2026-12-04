import CoxeterProofs.ConstraintGraphCertificate
import Lean.Data.Json

/-!
Replay the named compact and compact arithmetic certificates in the LP paper.
The catalogue supplies the geometric meaning of its slots, the applicable
inequalities, the local exclusions and the exhaustiveness of its classes.
The graph theorem applies to the very rows returned by this reader.
-/

namespace CoxeterProofs.ConstraintGraph.Replay

open Lean

private def check (ok : Bool) (message : String) : Except String Unit :=
  if ok then pure () else throw message

private def rational (s : String) : Except String Rat := do
  match s.splitOn "/" with
  | [n] =>
    let some a := n.toInt? | throw s!"invalid integer {s}"
    return Rat.ofInt a
  | [n, d] =>
    let some a := n.toInt? | throw s!"invalid numerator in {s}"
    let some b := d.toNat? | throw s!"invalid denominator in {s}"
    check (b != 0) s!"zero denominator in {s}"
    return mkRat a b
  | _ => throw s!"invalid rational {s}"

/-- The published files use compact JSON with sorted keys and a final newline.
Round-tripping this encoding also rejects repeated object keys: Lean's JSON
parser alone would silently keep the last value. -/
private def publishedJson (text : String) : Except String Json := do
  let j ← Json.parse text
  check (j.compress ++ "\n" == text) "noncanonical published JSON or duplicate object key"
  return j

private def indexRows (branch : Json) : Except String (Std.HashMap String Json) := do
  let mut rows : Std.HashMap String Json := {}
  for row in (← branch.getObjValAs? (Array Json) "rows") do
    let key ← row.getObjValAs? String "key"
    check (!rows.contains key) s!"duplicate catalogue row {key}"
    rows := rows.insert key row
  return rows

/-- Each energy verdict carries the proposition required by the graph theorem.
The other branch names the catalogue's geometric exclusion premise. -/
inductive Verdict where
  | energy (slots : List String) (selected : List Row) (valid : accepts slots selected = true)
  | excluded (premise : String)

section

open Std Lean.Grind

variable {E : Type u} [AddCommMonoid E] [LE E] [IsPreorder E] [OrderedAdd E]
  [LT E] [LawfulOrderLT E]

/-- The geometric data needed for the two verdicts. In the local case the
named proposition states the exclusion, so a realization would violate it.
In the energy case every row is evaluated on the same energy assignment. -/
def Verdict.Realization (v : Verdict) (f : FloorMap E) (energy : String → E)
    (exclusion : String → Prop) : Prop :=
  match v with
  | .excluded premise => ¬ exclusion premise
  | .energy slots rows _ =>
    (∀ s ∈ slots, 0 ≤ energy s) ∧
    (∀ r ∈ rows, f.value r.lower ≤ energySum energy r.support) ∧
    energySum energy slots < f.value 1

/-- A branch returned by the reader precludes a realization, conditional on
its own local exclusion when the catalogue dispatches to that case. -/
theorem Verdict.no_realization (v : Verdict) (f : FloorMap E) (energy : String → E)
    (exclusion : String → Prop)
    (localProof : match v with | .excluded p => exclusion p | .energy .. => True) :
    ¬ v.Realization f energy exclusion := by
  cases v with
  | excluded premise => exact fun counterexample => counterexample localProof
  | energy slots rows valid =>
    intro h
    exact accepted_excludes f energy slots rows valid h.1 h.2.1 h.2.2

end

private def readBranch (branch choice premises : Json) : Except String Verdict := do
  let exitInfo ← branch.getObjVal? "exit"
  let fields ← choice.getObj?
  let localPremises ← premises.getObj?
  if !exitInfo.isNull then
    let premise ← exitInfo.getObjValAs? String "theorem"
    let named ← choice.getObjValAs? String "local_exclusion"
    check (fields.size == 1 && named == premise && localPremises.contains premise)
      s!"unmatched local exclusion {named}"
    return .excluded premise
  let selected ← choice.getObjValAs? (List String) "selected_rows"
  check (fields.size == 2 && decide selected.Nodup) "incorrect or repeated row selection"
  let slots ← (← branch.getObjValAs? (List Json) "slots").mapM (·.getObjValAs? String "key")
  let rows ← indexRows branch
  let selectedRows ← selected.mapM fun key => do
    let some row := rows.get? key | throw s!"unknown selected row {key}"
    let premise ← row.getObjValAs? String "theorem"
    check (localPremises.contains premise) s!"unknown local inequality {premise}"
    let support ← row.getObjValAs? (List String) "support"
    check (!support.isEmpty) s!"empty support in {key}"
    let lower ← rational (← row.getObjValAs? String "lower")
    return ({ support, lower } : Row)
  let claimed ← rational (← choice.getObjValAs? String "total")
  check ((selectedRows.map (·.lower)).sum == claimed) "incorrect stated sum"
  if valid : accepts slots selectedRows = true then
    return .energy slots selectedRows valid
  else
    throw "selection fails the disjoint-support graph certificate"

structure Census where
  compactEnergy : Nat := 0
  compactExcluded : Nat := 0
  arithmeticEnergy : Nat := 0
  arithmeticExcluded : Nat := 0
  deriving BEq, Repr

structure CheckedClass where
  key : String
  dimension : Nat
  verdict : Verdict

/-- Take all branches from the saved catalogue and look up the corresponding
named entry in the witness. Distinctness, membership and equal cardinality
give a bijection between the catalogue keys and the witness keys. -/
def readCatalogue (catalogueText witnessText : String) : Except String (Array CheckedClass) := do
  let cat ← publishedJson catalogueText
  let witness ← publishedJson witnessText
  check ((← cat.getObjValAs? String "schema") == "existing-proof-global-energy-catalogue-v1")
    "incorrect catalogue schema"
  check ((← witness.getObjValAs? String "schema") == "compact-energy-disjoint-rows-v1")
    "incorrect witness schema"
  check ((← witness.getObjValAs? String "archive") ==
    "results/existing_proof_arithmetic15_energy_master01_20261118") "incorrect catalogue archive"
  let hashes ← witness.getObjVal? "sha256"
  check ((← hashes.getObjValAs? String "catalogue.json") ==
    "2e1f2efb7fa254ce81b953ad86bb1ef87704f91097b7d59eb1fcd3a7ff1fc558") "incorrect catalogue identifier"
  let choices ← (← witness.getObjVal? "classes").getObj?
  let branches ← cat.getObjValAs? (Array Json) "branches"
  let premises ← cat.getObjVal? "premises"
  check (branches.size == choices.size) "unequal catalogue and witness class counts"
  let mut seen : Std.HashSet String := {}
  let mut classes := #[]
  for branch in branches do
    let key ← branch.getObjValAs? String "key"
    check (!seen.contains key) s!"duplicate class {key}"
    seen := seen.insert key
    let some choice := choices.get? key | throw s!"missing class {key}"
    let n ← branch.getObjValAs? Nat "dimension"
    check (16 <= n && n <= 29) s!"dimension outside the catalogue in {key}"
    let verdict ← (readBranch branch choice premises).mapError (fun error => s!"{key}: {error}")
    classes := classes.push { key, dimension := n, verdict }
  return classes

/-- Bytes embedded in the reader. The importing module compares these with
the two files to detect a stale reader object on an incremental build. -/
def publishedCatalogueText : String :=
  include_str "../../results/existing_proof_arithmetic15_energy_master01_20261118/catalogue.json"

def publishedWitnessText : String :=
  include_str "../../repro/lp_dimension_bounds/disjoint_supports.json"

/-- The same checked class values feed the census and the dimension argument. -/
def publishedClasses : Except String (Array CheckedClass) :=
  readCatalogue publishedCatalogueText publishedWitnessText

def countClasses (classes : Array CheckedClass) : Census :=
  classes.foldl (init := {}) fun census c =>
    match decide (c.dimension < 18), c.verdict with
      | true,  .energy .. => { census with arithmeticEnergy := census.arithmeticEnergy + 1 }
      | false, .energy .. => { census with compactEnergy := census.compactEnergy + 1 }
      | true,  .excluded _ => { census with arithmeticExcluded := census.arithmeticExcluded + 1 }
      | false, .excluded _ => { census with compactExcluded := census.compactExcluded + 1 }

-- Executed at elaboration. The separate module audit repeats the replay even
-- when the kernel and the reader already have cached .olean files.
#eval show IO Unit from do
  match publishedClasses with
  | .error message => throw (IO.userError message)
  | .ok classes =>
    let census := countClasses classes
    unless census == ⟨678, 151, 72, 16⟩ do
      throw (IO.userError s!"unexpected class counts: {repr census}")
    IO.println s!"graph certificate replay: {repr census}"

#print axioms Verdict.no_realization

end CoxeterProofs.ConstraintGraph.Replay
