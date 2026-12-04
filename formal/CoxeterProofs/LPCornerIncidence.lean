import Std

/-! Finite-volume part of the LP manuscript. Each corner has a single weight.
Face sums and vertex sums list the same incidences in different orders. -/

namespace CoxeterProofs.LPCornerIncidence

structure Incidences (Corner : Type u) where
  /-- Each two-face lists its corners in boundary order. -/
  faces : List (List Corner)
  /-- Each vertex lists its incident corners and its allowance b_n(v). -/
  vertices : List (List Corner × Rat)
  sameCorners : (faces.flatMap id).Perm (vertices.flatMap Prod.fst)

def total (w : α → Rat) (xs : List α) : Rat := (xs.map w).sum

def faceDefect (corners : List α) : Rat := 5 - (corners.length : Rat)

/-- The geometric estimates for the rational weight chosen in dimension n. -/
structure CornerBounds (p : Incidences α) (w : α → Rat) : Prop where
  polygon : ∀ f ∈ p.faces, 3 ≤ f.length
  nonnegative : ∀ f ∈ p.faces, ∀ c ∈ f, 0 ≤ w c
  triangle : ∀ f ∈ p.faces, f.length = 3 → 2 ≤ total w f
  quadrilateral : ∀ f ∈ p.faces, f.length = 4 → 1 ≤ total w f
  vertex : ∀ v ∈ p.vertices, total w v.1 ≤ v.2

private theorem total_mono (x y : α → Rat) (xs : List α)
    (h : ∀ a ∈ xs, x a ≤ y a) : total x xs ≤ total y xs := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons a xs ih =>
    exact Lean.Grind.OrderedAdd.add_le_add (h a List.mem_cons_self)
      (ih (fun b hb => h b (List.mem_cons_of_mem _ hb)))

private theorem total_nonneg (w : α → Rat) (xs : List α)
    (h : ∀ c ∈ xs, 0 ≤ w c) : 0 ≤ total w xs := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons a xs ih =>
    change 0 ≤ w a + total w xs
    have ht := ih (fun b hb => h b (List.mem_cons_of_mem _ hb))
    simpa only [Rat.zero_add] using Lean.Grind.OrderedAdd.add_le_add (h a List.mem_cons_self) ht

private theorem total_flatMap (w : α → Rat) (group : β → List α) (xs : List β) :
    total w (xs.flatMap group) = total (fun a => total w (group a)) xs := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    simpa only [total, List.flatMap_cons, List.map_append, List.sum_append,
      List.map_cons, List.sum_cons] using congrArg (total w (group a) + ·) ih

private theorem total_perm (w : α → Rat) {xs ys : List α} (h : xs.Perm ys) :
    total w xs = total w ys := by
  induction h with
  | nil => rfl
  | cons a _ ih => exact congrArg (w a + ·) ih
  | swap _ _ _ => exact Rat.add_left_comm _ _ _
  | trans _ _ ih₁ ih₂ => exact ih₁.trans ih₂

private theorem face_lower {p : Incidences α} {w : α → Rat} (h : CornerBounds p w)
    (f : List α) (hf : f ∈ p.faces) : faceDefect f ≤ total w f := by
  by_cases h₃ : f.length = 3
  · unfold faceDefect
    have hs := Rat.intCast_sub (a := (5 : Int)) (b := (3 : Int))
    change ((2 : Int) : Rat) = ((5 : Int) : Rat) - ((3 : Int) : Rat) at hs
    rw [h₃, Rat.natCast_ofNat, show (5 : Rat) - 3 = 2 by
      simpa only [Rat.intCast_ofNat] using hs.symm]
    exact h.triangle f hf h₃
  by_cases h₄ : f.length = 4
  · unfold faceDefect
    have hs := Rat.intCast_sub (a := (5 : Int)) (b := (4 : Int))
    change ((1 : Int) : Rat) = ((5 : Int) : Rat) - ((4 : Int) : Rat) at hs
    rw [h₄, Rat.natCast_ofNat, show (5 : Rat) - 4 = 1 by
      simpa only [Rat.intCast_ofNat] using hs.symm]
    exact h.quadrilateral f hf h₄
  have hsize := h.polygon f hf
  have h₅ : 5 ≤ f.length := by omega
  have hcast : (5 : Rat) ≤ (f.length : Rat) := Rat.natCast_le_natCast.mpr h₅
  have nonpos : faceDefect f ≤ 0 := Rat.le_add_iff_sub_le.mp (by simpa only [Rat.zero_add] using hcast)
  exact Rat.le_trans nonpos (total_nonneg w f (h.nonnegative f hf))

/-- Sum the face inequalities, reorder the very same corners, then sum the
vertex inequalities. -/
theorem defect_le_vertex_allowance (p : Incidences α) (w : α → Rat) (h : CornerBounds p w) :
    total faceDefect p.faces ≤ total Prod.snd p.vertices := by
  have balance := total_perm w p.sameCorners
  rw [total_flatMap, total_flatMap] at balance
  calc
    total faceDefect p.faces ≤ total (total w) p.faces :=
      total_mono faceDefect (total w) p.faces (face_lower h)
    _ = total (fun v => total w v.1) p.vertices := balance
    _ ≤ total Prod.snd p.vertices := total_mono _ _ _ h.vertex

/-- The incidence theorem is strict in every dimension at least 58. The
uniform local estimates supply the weights in the same dimension. -/
theorem finite_volume_le_fifty_seven (p : Incidences α) (n : Nat)
    (uniform : 58 ≤ n → ∃ w, CornerBounds p w)
    (incidenceExcess : 58 ≤ n → total Prod.snd p.vertices < total faceDefect p.faces) : n ≤ 57 := by
  by_cases upper : n ≤ 57
  · exact upper
  · have tail : 58 ≤ n := by omega
    obtain ⟨w, bounds⟩ := uniform tail
    exact ((Rat.not_le.mpr (incidenceExcess tail)) (defect_le_vertex_allowance p w bounds)).elim

end CoxeterProofs.LPCornerIncidence

#print axioms CoxeterProofs.LPCornerIncidence.defect_le_vertex_allowance
#print axioms CoxeterProofs.LPCornerIncidence.finite_volume_le_fifty_seven
