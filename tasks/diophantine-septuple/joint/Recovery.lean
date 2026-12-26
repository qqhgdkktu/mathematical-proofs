import Std
/-! Label q_ij by the decimal integer 10*i+j (1 ≤ i < j ≤ 7).
    This direction of the equivalence works for arbitrary rational edge values.
    Only the entries used as divisors need to be nonzero. -/
namespace Recovery

def Sq (a : Rat) : Prop := ∃ x : Rat, a = x*x

theorem step {a b : Rat} (ha : a ≠ 0) (sa : Sq a) (sp : Sq (a*b)) : Sq b := by
  obtain ⟨x, hx⟩ := sa
  obtain ⟨y, hy⟩ := sp
  have hn : x ≠ 0 := by intro h; apply ha; rw [hx, h]; grind
  have ih := Rat.mul_inv_cancel x hn
  refine ⟨y/x, ?_⟩
  rw [Rat.div_def]
  calc
    b = b * ((x*x⁻¹)*(x*x⁻¹)) := by rw [ih]; grind
    _ = (a*b)*(x⁻¹*x⁻¹) := by rw [hx]; grind
    _ = y*x⁻¹*(y*x⁻¹) := by rw [hy]; grind

theorem back {a b : Rat} (hb : b ≠ 0) (sb : Sq b) (sp : Sq (a*b)) : Sq a := by
  rw [Rat.mul_comm] at sp
  exact step hb sb sp

def tests (q : Nat → Rat) (xy xd yd xe ye : Nat) : Prop :=
  Sq (q xy) ∧ Sq (q xd*q yd) ∧ Sq (q xe*q ye)

theorem recover (q : Nat → Rat)
    (nz : ∀ i ∈ [13,14,15,16,24,25,26,35,36,37,45,46,47,56,57], q i ≠ 0)
    (A : tests q 46 24 26 45 56)
    (B : tests q 25 24 45 27 57)
    (C : tests q 36 23 26 35 56)
    (D : tests q 34 13 14 37 47)
    (E : tests q 35 13 15 37 57)
    (L : tests q 12 14 24 16 26 ∨ tests q 12 15 25 16 26)
    (H : tests q 67 16 17 46 47 ∨ tests q 67 16 17 36 37) :
    Sq (q 12) ∧ Sq (q 13) ∧ Sq (q 14) ∧ Sq (q 15) ∧ Sq (q 16) ∧ Sq (q 17) ∧
    Sq (q 23) ∧ Sq (q 24) ∧ Sq (q 25) ∧ Sq (q 26) ∧ Sq (q 27) ∧
    Sq (q 34) ∧ Sq (q 35) ∧ Sq (q 36) ∧ Sq (q 37) ∧
    Sq (q 45) ∧ Sq (q 46) ∧ Sq (q 47) ∧ Sq (q 56) ∧ Sq (q 57) ∧ Sq (q 67) := by
  have s56 := step (nz 35 (by decide)) E.1 C.2.2
  have s45 := back (nz 56 (by decide)) s56 A.2.2
  have s24 := back (nz 45 (by decide)) s45 B.2.1
  have s26 := step (nz 24 (by decide)) s24 A.2.1
  have s23 := back (nz 26 (by decide)) s26 C.2.1
  have s12 : Sq (q 12) := L.elim (fun h => h.1) (fun h => h.1)
  have s16 := back (nz 26 (by decide)) s26
    (L.elim (fun h => h.2.2) (fun h => h.2.2))
  have s13 : Sq (q 13) := by
    rcases L with l | l
    · have a := back (nz 24 (by decide)) s24 l.2.1
      exact back (nz 14 (by decide)) a D.2.1
    · have a := back (nz 25 (by decide)) B.1 l.2.1
      exact back (nz 15 (by decide)) a E.2.1
  have s14 := step (nz 13 (by decide)) s13 D.2.1
  have s15 := step (nz 13 (by decide)) s13 E.2.1
  have s67 : Sq (q 67) := H.elim (fun h => h.1) (fun h => h.1)
  have s17 := step (nz 16 (by decide)) s16
    (H.elim (fun h => h.2.1) (fun h => h.2.1))
  have s37 : Sq (q 37) := by
    rcases H with h | h
    · have a := step (nz 46 (by decide)) A.1 h.2.2
      exact back (nz 47 (by decide)) a D.2.2
    · exact step (nz 36 (by decide)) C.1 h.2.2
  have s47 := step (nz 37 (by decide)) s37 D.2.2
  have s57 := step (nz 37 (by decide)) s37 E.2.2
  have s27 := back (nz 57 (by decide)) s57 B.2.2
  exact ⟨s12,s13,s14,s15,s16,s17,s23,s24,B.1,s26,s27,D.1,E.1,C.1,
         s37,s45,A.1,s47,s56,s57,s67⟩

#check recover
#print axioms step
#print axioms back
#print axioms recover
end Recovery
