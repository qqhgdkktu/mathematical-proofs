import Std
/-! Identities for the genus-two maps and the split design away from branch values. -/
namespace Covers

theorem clear (a b t z w : Rat) (h : w * (1 + b*z) = 1 + a*z) :
    (1+t*z) * (b*w-a) = (b-t)*w+t-a := by
  grind

theorem inverse (a b z w : Rat) (h : w * (1 + b*z) = 1 + a*z) :
    z * (b*w-a) = 1-w := by
  grind

theorem denominator (a b z w : Rat) (hab : b ≠ a)
    (h : w * (1 + b*z) = 1 + a*z) : b*w-a ≠ 0 := by
  have ht := clear a b b z w h
  intro he
  rw [he] at ht
  grind

def cols : List (Nat × Nat × Nat) :=
  [(0,1,2),(1,0,3),(2,3,4),(3,2,5),(4,1,5),(5,0,4)]

def size (k : Nat) := ((List.range 6).filter (fun i => k.testBit i)).length

set_option maxRecDepth 8192
set_option maxHeartbeats 8000000
theorem fourTwo : ∀ k : Fin 64, size k.val = 2 →
  cols.any (fun (m,a,b) => !(k.val.testBit m || k.val.testBit a || k.val.testBit b)) = true := by
  decide +kernel

theorem threeThree : ∀ k : Fin 64, size k.val = 3 →
  cols.any (fun (m,a,b) => (k.val.testBit a == k.val.testBit b) &&
    (k.val.testBit m != k.val.testBit b)) = true := by
  decide +kernel

#print axioms clear
#print axioms inverse
#print axioms denominator
#print axioms fourTwo
#print axioms threeThree
end Covers
