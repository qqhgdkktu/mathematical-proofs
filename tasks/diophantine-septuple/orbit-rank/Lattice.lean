import Std
/- Integer consequences of the arithmetic and geometric lemmas in §§12–14.
   The hypotheses retain the external height and Selmer computations. -/
namespace OrbitRank

theorem descentFloors (even odd : Nat) (he : even % 2 = 0)
    (ho : odd % 2 = 1) (base : 3 ≤ even) (extension : 4 ≤ odd) :
    4 ≤ even ∧ 5 ≤ odd := by omega

theorem successiveBounds (a b c d e f r s : Nat)
    (ha : a = b + 2 * r) (hb : b = c + s) (hd : d = e + s)
    (he : ∃ t : Nat, e = f + 2 * t) (h : 2 ≤ c + f) :
    (a + d - 2) % 2 = (c + f - 2) % 2 ∧ c + f ≤ a + d := by
  obtain ⟨t, ht⟩ := he
  omega

/-- After multiplying the height pairing by two, the Gram matrix on the
    three original sections has entries 32,64,64. Use twice the coordinates
    of the new sections to avoid any rational arithmetic. -/
abbrev V := Int × Int × Int
def form (a b : V) : Int :=
  32*a.1*b.1 + 64*a.2.1*b.2.1 + 64*a.2.2*b.2.2
def twice : List V := [(2,0,0), (0,1,-1), (0,1,1)]
theorem newGram :
    twice.map (fun x => twice.map (form x)) =
    [[128,0,0],[0,128,0],[0,0,128]] := by decide +kernel

/-- Odd index and half-integral Gram entries, with determinant 16^3 on
    the proposed basis, force index one. -/
theorem indexOne (m D : Nat) (odd : m % 2 = 1)
    (det : m * m * D = 2^15) : m = 1 := by
  have cop : Nat.Coprime m 2 := by
    rw [Nat.coprime_comm]
    unfold Nat.Coprime
    rw [Nat.gcd_rec, odd]
    decide
  have dvd : m ∣ 2^15 := ⟨m * D, by rw [← det, Nat.mul_assoc]⟩
  have eq := (cop.pow_right 15)
  unfold Nat.Coprime at eq
  rwa [Nat.gcd_eq_left dvd] at eq

#print axioms descentFloors
#print axioms successiveBounds
#print axioms newGram
#print axioms indexOne
end OrbitRank
