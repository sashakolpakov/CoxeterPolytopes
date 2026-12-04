import Std

/-!
The support intersection graph in the compact cases of the LP manuscript.
One coordinate of `energy` is used for each catalogue slot, including slots
which group several component projections of the same farthest vector.
The local geometric inequalities and the strict upper bound enter as hypotheses.
-/

namespace CoxeterProofs.ConstraintGraph

open Std Lean.Grind

structure Row where
  support : List String
  lower : Rat

/-- No two distinct positions of the selection are adjacent in the intersection
graph: no slot of one support coincides with a slot of the other. -/
def Independent (selected : List Row) : Prop :=
  selected.Pairwise (fun r t => ∀ x ∈ r.support, ∀ y ∈ t.support, x ≠ y)

/-- The executable duplicate test checks both the individual supports and
independence of the selected vertices. -/
theorem nodup_iff_independent (selected : List Row) :
    (selected.flatMap Row.support).Nodup ↔
      (∀ r ∈ selected, r.support.Nodup) ∧ Independent selected :=
  List.pairwise_flatMap

/-- The rational and incidence tests for a selected family of graph vertices.
A duplicate in the concatenated supports would count one projection twice. -/
def accepts (slots : List String) (selected : List Row) : Bool :=
  decide (slots.Nodup ∧ (selected.flatMap Row.support).Nodup ∧
    (∀ s ∈ selected.flatMap Row.support, s ∈ slots) ∧
    (1 : Rat) ≤ (selected.map Row.lower).sum)

def energySum {E : Type u} [Zero E] [Add E]
    (energy : String → E) (slots : List String) : E :=
  (slots.map energy).sum

section

variable {E : Type u} [AddCommMonoid E]

private theorem sum_append (energy : String → E) (xs ys : List String) :
    energySum energy (xs ++ ys) = energySum energy xs + energySum energy ys := by
  induction xs with
  | nil => simp [energySum, AddCommMonoid.zero_add]
  | cons s xs ih =>
    change energy s + energySum energy (xs ++ ys) =
      (energy s + energySum energy xs) + energySum energy ys
    rw [ih, AddCommMonoid.add_assoc]

private theorem sum_erase (energy : String → E) {s : String} {slots : List String}
    (hs : s ∈ slots) : energySum energy slots = energy s + energySum energy (slots.erase s) := by
  obtain ⟨left, right, _, hslots, herase⟩ := List.exists_erase_eq hs
  rw [herase, hslots, sum_append, sum_append]
  exact AddCommMonoid.add_left_comm _ _ _

variable [LE E] [IsPreorder E] [OrderedAdd E]

private theorem sum_nonneg (energy : String → E) (slots : List String)
    (h : ∀ s ∈ slots, 0 ≤ energy s) : 0 ≤ energySum energy slots := by
  induction slots with
  | nil => exact le_refl 0
  | cons s slots ih =>
    have ht := ih (fun x hx => h x (List.mem_cons_of_mem _ hx))
    change 0 ≤ energy s + energySum energy slots
    simpa only [AddCommMonoid.zero_add] using
      OrderedAdd.add_le_add (h s List.mem_cons_self) ht

private theorem sum_subset (energy : String → E) (used slots : List String)
    (hn : ∀ s ∈ slots, 0 ≤ energy s) (hd : used.Nodup)
    (hs : used ⊆ slots) : energySum energy used ≤ energySum energy slots := by
  induction used generalizing slots with
  | nil => exact sum_nonneg energy slots hn
  | cons s used ih =>
    obtain ⟨hfresh, htail⟩ := List.nodup_cons.mp hd
    have hmem : s ∈ slots := hs List.mem_cons_self
    have hsub : used ⊆ slots.erase s := by
      intro x hx
      have hne : x ≠ s := fun h => hfresh (h ▸ hx)
      exact (List.mem_erase_of_ne hne).mpr (hs (List.mem_cons_of_mem _ hx))
    have ht := ih (slots.erase s) (fun x hx => hn x (List.mem_of_mem_erase hx)) htail hsub
    rw [sum_erase energy hmem]
    exact OrderedAdd.add_le_right _ ht

/-- Interpret the rational floors in the ordered additive space of energies.
The energies themselves can take irrational values. -/
structure FloorMap (E : Type u) [AddCommMonoid E] [LE E] where
  value : Rat → E
  map_zero : value 0 = 0
  map_add : ∀ x y, value (x + y) = value x + value y
  monotone : ∀ {x y}, x ≤ y → value x ≤ value y

private theorem sum_local_rows (f : FloorMap E) (energy : String → E)
    (selected : List Row)
    (localBound : ∀ r ∈ selected, f.value r.lower ≤ energySum energy r.support) :
    f.value (selected.map Row.lower).sum ≤ energySum energy (selected.flatMap Row.support) := by
  induction selected with
  | nil =>
    change f.value 0 ≤ 0
    rw [f.map_zero]
    exact le_refl 0
  | cons r selected ih =>
    have ht := ih (fun t h => localBound t (List.mem_cons_of_mem _ h))
    simp only [List.map_cons, List.sum_cons, f.map_add, List.flatMap_cons, sum_append]
    exact OrderedAdd.add_le_add (localBound r List.mem_cons_self) ht

/-- The sum of floors on independent row vertices is bounded by the total
energy, including any unused slots. This is the manuscript's disjoint sum. -/
theorem independent_sum_le_total (f : FloorMap E) (energy : String → E)
    (slots : List String) (selected : List Row)
    (hn : ∀ s ∈ slots, 0 ≤ energy s)
    (supports : ∀ r ∈ selected, r.support.Nodup) (independent : Independent selected)
    (inside : selected.flatMap Row.support ⊆ slots)
    (localBound : ∀ r ∈ selected, f.value r.lower ≤ energySum energy r.support) :
    f.value (selected.map Row.lower).sum ≤ energySum energy slots :=
  le_trans (sum_local_rows f energy selected localBound)
    (sum_subset energy _ slots hn ((nodup_iff_independent selected).mpr ⟨supports, independent⟩)
      inside)

/-- An accepted selection contradicts the strict energy budget of the class.
The case of a rational floor total exactly one is included. -/
theorem accepted_excludes [LT E] [LawfulOrderLT E] (f : FloorMap E) (energy : String → E)
    (slots : List String) (selected : List Row) (checked : accepts slots selected = true)
    (hn : ∀ s ∈ slots, 0 ≤ energy s)
    (localBound : ∀ r ∈ selected, f.value r.lower ≤ energySum energy r.support)
    (budget : energySum energy slots < f.value 1) : False := by
  obtain ⟨_, hd, hs, hfloor⟩ := _root_.of_decide_eq_true checked
  obtain ⟨supports, independent⟩ := (nodup_iff_independent selected).mp hd
  exact not_le_of_gt budget (le_trans (f.monotone hfloor)
    (independent_sum_le_total f energy slots selected hn supports independent
      (fun {_} h => hs _ h) localBound))

end
end CoxeterProofs.ConstraintGraph

#print axioms CoxeterProofs.ConstraintGraph.nodup_iff_independent
#print axioms CoxeterProofs.ConstraintGraph.independent_sum_le_total
#print axioms CoxeterProofs.ConstraintGraph.accepted_excludes
