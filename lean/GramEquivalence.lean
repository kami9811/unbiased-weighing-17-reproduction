import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith

/-! Soundness of the signed Gram and basis-partition orbit certificate.
The manuscript uses six orthogonal bases of row norm three; below their
vectors are normalized to norm one, and the integer Gram has scale nine. -/
noncomputable section
namespace Weighing17
open scoped InnerProductSpace
abbrev Space := EuclideanSpace ℝ (Fin 17)
abbrev Family := Fin 6 → OrthonormalBasis (Fin 17) ℝ Space
abbrev Label := Fin 6 × Fin 17 × Bool

def oriented (A : Family) (i : Label) : Space :=
  if i.2.2 then -(A i.1 i.2.1) else A i.1 i.2.1

def block (A : Family) (k : Fin 6) : Set Space :=
  {x | ∃ i : Label, i.1 = k ∧ oriented A i = x}

/-- An isometry realizes the certificate's exact permutation of all rows. -/
theorem isometry_of_gram (A B : Family) (p : Label ≃ Label)
    (gram : ∀ i j, ⟪oriented A i, oriented A j⟫_ℝ = ⟪oriented B (p i), oriented B (p j)⟫_ℝ) :
    ∃ U : Space ≃ₗᵢ[ℝ] Space, ∀ i, U (oriented A i) = oriented B (p i) := by
  let anchor (j : Fin 17) : Label := (0,j,false)
  let v (j : Fin 17) := oriented B (p (anchor j))
  have hv : Orthonormal ℝ v := by
    rw [orthonormal_iff_ite]
    intro i j
    calc
      _ = ⟪A 0 i, A 0 j⟫_ℝ := (gram (anchor i) (anchor j)).symm
      _ = _ := orthonormal_iff_ite.mp (A 0).orthonormal i j
  have hdim : Fintype.card (Fin 17) = Module.finrank ℝ Space := by simp [Space]
  let b := OrthonormalBasis.mk hv (hv.linearIndependent.span_eq_top_of_card_eq_finrank' hdim).ge
  have hb (i : Fin 17) : b i = v i := congrFun (OrthonormalBasis.coe_mk ..) i
  let U := (A 0).equiv b (Equiv.refl _)
  refine ⟨U, fun i => b.repr.injective ?_⟩
  ext j
  simp only [OrthonormalBasis.repr_apply_apply]
  have hj : U (A 0 j) = b j := (A 0).equiv_apply_basis b (Equiv.refl _) j
  calc
    ⟪b j, U (oriented A i)⟫_ℝ = ⟪A 0 j, oriented A i⟫_ℝ := by
      rw [← hj, U.inner_map_map]
    _ = ⟪v j, oriented B (p i)⟫_ℝ := gram (anchor j) i
    _ = _ := by rw [hb]

/-- The integer entries are the signed inner products of the norm-three rows. -/
def Represents (G : Label → Label → ℤ) (A : Family) : Prop :=
  ∀ i j, (G i j : ℝ) = 9 * ⟪oriented A i, oriented A j⟫_ℝ

/-- A passing Gram/partition comparison supplies a single orthogonal map
on all six bases. With a marked coordinate basis the map fixes that block
as a set, hence permutes its vectors up to signs. -/
theorem certificate_sound (A B : Family) (G H : Label → Label → ℤ)
    (hG : Represents G A) (hH : Represents H B)
    (p : Label ≃ Label) (q : Fin 6 ≃ Fin 6)
    (entries : ∀ i j, G i j = H (p i) (p j))
    (partition : ∀ i, (p i).1 = q i.1)
    (marked : Bool) (mark : marked = true → q 0 = 0) :
    ∃ U : Space ≃ₗᵢ[ℝ] Space,
      (∀ i, U (oriented A i) = oriented B (p i)) ∧
      (∀ k, U '' block A k = block B (q k)) ∧
      (marked = true → U '' block A 0 = block B 0) := by
  obtain ⟨U, hU⟩ := isometry_of_gram A B p (by
    intro i j
    have h := congrArg (fun z : ℤ => (z:ℝ)) (entries i j)
    change (G i j : ℝ) = (H (p i) (p j) : ℝ) at h
    rw [hG i j, hH (p i) (p j)] at h
    linarith)
  have blocks (k : Fin 6) : U '' block A k = block B (q k) := by
    ext x
    constructor
    · rintro ⟨_, ⟨i, hi, rfl⟩, rfl⟩
      exact ⟨p i, (partition i).trans (congrArg q hi), (hU i).symm⟩
    · rintro ⟨j,hj,rfl⟩
      let i := p.symm j
      have hij : p i = j := p.apply_symm_apply j
      have hik : i.1 = k := q.injective (by rw [← partition i,hij,hj])
      exact ⟨oriented A i, ⟨i,hik,rfl⟩, (hU i).trans (congrArg (oriented B) hij)⟩
  exact ⟨U,hU,blocks,fun h => (blocks 0).trans (congrArg (block B) (mark h))⟩

#print axioms isometry_of_gram
#print axioms certificate_sound
end Weighing17
