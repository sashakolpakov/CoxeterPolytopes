import CoxeterProofs.ConstraintGraphReplay

/-!
The final dimension deductions for the compact and compact arithmetic cases
of the LP manuscript. A hypothetical polytope must be assigned a class at its
own dimension by the geometric catalogue. The local estimates for that class
use the projections of one farthest vector. Vinberg's theorem, the geometric
classification and the local estimates enter as hypotheses.
-/

namespace CoxeterProofs.ConstraintGraph.Dimension

open Std Lean.Grind Replay

-- Check the input bytes carried by the imported module against this checkout.
#guard publishedCatalogueText == (include_str "../../results/existing_proof_arithmetic15_energy_master01_20261118/catalogue.json")
#guard publishedWitnessText == (include_str "../../repro/lp_dimension_bounds/disjoint_supports.json")

/-- Membership refers to the catalogue and selections parsed from the two
published JSON files. -/
def Published (b : CheckedClass) : Prop :=
  ∃ classes, publishedClasses = .ok classes ∧ b ∈ classes

variable {E : Type u} [AddCommMonoid E] [LE E] [IsPreorder E] [OrderedAdd E]
  [LT E] [LawfulOrderLT E]

/-- Geometric inputs for one hypothetical polytope. The projection estimates
are required only under the hypotheses of a class containing that polytope.
The local exclusion propositions are indexed by class and by theorem name. -/
structure GeometricLift (f : FloorMap E) where
  belongs : String → Prop
  energy : CheckedClass → String → E
  exclusion : String → String → Prop
  realizes : ∀ b, Published b → belongs b.key →
    b.verdict.Realization f (energy b) (exclusion b.key)
  localTheorems : ∀ b, Published b → match b.verdict with
    | .excluded id => exclusion b.key id
    | .energy .. => True

/-- The exhaustiveness premise at a given dimension. It supplies a class,
its dimension label and the geometric hypotheses identifying the polytope. -/
def Covered {f : FloorMap E} (g : GeometricLift f) (n : Nat) : Prop :=
  ∃ b, Published b ∧ b.dimension = n ∧ g.belongs b.key

private theorem covered_impossible {f : FloorMap E} (g : GeometricLift f)
    {n : Nat} (covered : Covered g n) : False := by
  obtain ⟨b, published, _, belongs⟩ := covered
  exact b.verdict.no_realization f (g.energy b) (g.exclusion b.key)
    (g.localTheorems b published) (g.realizes b published belongs)

/-- Vinberg gives the upper endpoint. The compact catalogue covers the
remaining dimensions from 18 through 29. -/
theorem compact_le_seventeen {f : FloorMap E} (g : GeometricLift f) (n : Nat)
    (vinberg : n ≤ 29) (compactCover : 18 ≤ n → n ≤ 29 → Covered g n) : n ≤ 17 := by
  by_cases h : n ≤ 17
  · exact h
  · exact (covered_impossible g (compactCover (by omega) vinberg)).elim

/-- A compact arithmetic polytope first satisfies the compact bound. The
additional arithmetic catalogue covers dimensions 16 and 17. -/
theorem compact_arithmetic_le_fifteen {f : FloorMap E} (g : GeometricLift f) (n : Nat)
    (vinberg : n ≤ 29) (compactCover : 18 ≤ n → n ≤ 29 → Covered g n)
    (arithmeticCover : 16 ≤ n → n ≤ 17 → Covered g n) : n ≤ 15 := by
  have compactBound := compact_le_seventeen g n vinberg compactCover
  by_cases h : n ≤ 15
  · exact h
  · exact (covered_impossible g (arithmeticCover (by omega) compactBound)).elim

end CoxeterProofs.ConstraintGraph.Dimension

#print axioms CoxeterProofs.ConstraintGraph.Dimension.compact_le_seventeen
#print axioms CoxeterProofs.ConstraintGraph.Dimension.compact_arithmetic_le_fifteen
