import Std
/- The group ranks, height computations and p-adic estimates are mathematical
   inputs, not Lean theorems in this file. -/
namespace Septuple.S3892
theorem inverseColumn (a b : Nat) (ha : a < 47) (hb : b < 47)
    (h₁ : (5*a + 24*b) % 47 = 1) (h₂ : (15*a + 3*b) % 47 = 0) :
    a = 38 ∧ b = 45 := by
  have inv₁ : (38 * ((5*a+24*b)%47) + 25 * ((15*a+3*b)%47))%47 = a := by omega
  have inv₂ : (45 * ((5*a+24*b)%47) + 32 * ((15*a+3*b)%47))%47 = b := by omega
  rw [h₁,h₂] at inv₁ inv₂
  exact ⟨inv₁.symm,inv₂.symm⟩
theorem obstruction (a b : Nat) (ha : a < 47) (hb : b < 47)
    (h₁ : (5*a + 24*b) % 47 = 1) (h₂ : (15*a + 3*b) % 47 = 0)
    (coincide : (2*24*a + 38*b + 2*21)%47 = (12 + (24+31)*b)%47) : False := by
  obtain ⟨rfl,rfl⟩ := inverseColumn a b ha hb h₁ h₂
  revert coincide
  decide
theorem residue : (2*24*38 + (47+38-24-31)*45)%47 = 25 ∧
    (47+12-2*21)%47 = 17 ∧ (25-17)%47 = 8 := by decide
#print axioms inverseColumn
#print axioms obstruction
#print axioms residue
#check obstruction
end Septuple.S3892
