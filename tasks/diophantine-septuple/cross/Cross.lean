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

theorem recoverZero (q : Nat → Rat)
    (nz : ∀ i ∈ [13,14,15,24,25,26,27,35,36,37,47,56], q i ≠ 0)
    (A : tests q 24 25 45 27 47)
    (B : tests q 34 13 14 37 47)
    (C : tests q 25 23 35 26 56)
    (D : tests q 35 13 15 36 56)
    (Z : tests q 17 13 37 15 57 ∨ tests q 17 14 47 15 57)
    (L : tests q 12 14 24 16 26 ∨ tests q 12 15 25 16 26)
    (H : tests q 67 26 27 46 47 ∨ tests q 67 36 37 46 47) :
    Sq (q 12) ∧ Sq (q 13) ∧ Sq (q 14) ∧ Sq (q 15) ∧ Sq (q 16) ∧ Sq (q 17) ∧
    Sq (q 23) ∧ Sq (q 24) ∧ Sq (q 25) ∧ Sq (q 26) ∧ Sq (q 27) ∧
    Sq (q 34) ∧ Sq (q 35) ∧ Sq (q 36) ∧ Sq (q 37) ∧
    Sq (q 45) ∧ Sq (q 46) ∧ Sq (q 47) ∧ Sq (q 56) ∧ Sq (q 57) ∧ Sq (q 67) := by
  have s12 : Sq (q 12) := L.elim (fun h => h.1) (fun h => h.1)
  have s17 : Sq (q 17) := Z.elim (fun h => h.1) (fun h => h.1)
  have s67 : Sq (q 67) := H.elim (fun h => h.1) (fun h => h.1)
  have s13 : Sq (q 13) := by
    rcases L with l | l
    · have h := back (nz 24 (by decide)) A.1 l.2.1
      exact back (nz 14 (by decide)) h B.2.1
    · have h := back (nz 25 (by decide)) C.1 l.2.1
      exact back (nz 15 (by decide)) h D.2.1
  have s14 := step (nz 13 (by decide)) s13 B.2.1
  have s15 := step (nz 13 (by decide)) s13 D.2.1
  have s57 := step (nz 15 (by decide)) s15
    (Z.elim (fun h => h.2.2) (fun h => h.2.2))
  have s47 : Sq (q 47) := by
    rcases Z with z | z
    · have h := step (nz 13 (by decide)) s13 z.2.1
      exact step (nz 37 (by decide)) h B.2.2
    · exact step (nz 14 (by decide)) s14 z.2.1
  have s37 := back (nz 47 (by decide)) s47 B.2.2
  have s27 := back (nz 47 (by decide)) s47 A.2.2
  have s46 := back (nz 47 (by decide)) s47
    (H.elim (fun h => h.2.2) (fun h => h.2.2))
  have s56 : Sq (q 56) := by
    rcases H with h | h
    · have j := back (nz 27 (by decide)) s27 h.2.1
      exact step (nz 26 (by decide)) j C.2.2
    · have j := back (nz 37 (by decide)) s37 h.2.1
      exact step (nz 36 (by decide)) j D.2.2
  have s26 := back (nz 56 (by decide)) s56 C.2.2
  have s36 := back (nz 56 (by decide)) s56 D.2.2
  have s16 := back (nz 26 (by decide)) s26
    (L.elim (fun h => h.2.2) (fun h => h.2.2))
  have s23 := back (nz 35 (by decide)) D.1 C.2.1
  have s45 := step (nz 25 (by decide)) C.1 A.2.1
  exact ⟨s12,s13,s14,s15,s16,s17,s23,A.1,C.1,s26,s27,B.1,D.1,s36,
         s37,s45,s46,s47,s56,s57,s67⟩

theorem leadingSquare (u v w : Rat) :
    (u^2-1)*(v^2-1)*(w^2-1)+(1+u*v+v*w+w*u)^2 = (u*v*w+u+v+w)^2 := by
  grind

theorem commonSecant (a b c d e f L : Rat)
    (h : a*L^2+b*L+c=0) (j : d*L^2+e*L+f=0) :
    (a*f-c*d)^2-(a*e-b*d)*(b*f-c*e)=0 := by
  have hc : c = -(a*L^2+b*L) := by grind
  have hf : f = -(d*L^2+e*L) := by grind
  rw [hc, hf]
  grind

#check recoverZero
#print axioms step
#print axioms back
#print axioms recoverZero
#print axioms leadingSquare
#print axioms commonSecant
end Recovery

namespace Threshold

/- The counts s, p, a and b are respectively the number of individual
   squares, equal-class pairs, successful groups distinguishing z, and
   the number of symbols in nonsingleton blocks. The hypotheses bound
   these cardinalities. Their derivation is in Section 10. -/
theorem limitedSupport (s p a b : Nat)
    (support : b ≤ 4)
    (squares : 0 < s → s+1 ≤ b)
    (pairs : 2*p ≤ (b - (if s = 0 then 0 else s+1)) *
        (b - (if s = 0 then 0 else s+1) - 1) + s*(s-1))
    (partner : 2*a ≤ s*(s-1)*(s-2)+2*(s-1)) :
    90+4*p+a ≤ 114 ∧ (90+4*p+a = 114 → s=0 ∧ p=6) := by
  have cases : s = 0 ∨ s = 1 ∨ s = 2 ∨ s = 3 := by omega
  have vals : b = 0 ∨ b = 1 ∨ b = 2 ∨ b = 3 ∨ b = 4 := by omega
  rcases cases with rfl | rfl | rfl | rfl <;>
    rcases vals with rfl | rfl | rfl | rfl | rfl <;>
    simp_all <;> omega

#print axioms limitedSupport
end Threshold
