import Std
/-! Two-slot logic, the quartic reduction, and the finite checks for the example.
No claim of a formal proof of elliptic reduction or of the 355-row census. -/
namespace Orbit
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

theorem twoSlots {I X : Type} (ok : I → X → Prop) (i j : I) (x : X)
    (diff : i ≠ j) (one : ∀ k, k ≠ i → ok k x)
    (two : ∀ k, k ≠ j → ok k x) : ∀ k, ok k x := by
  intro k
  by_cases h : k = i
  · subst k
    exact two i diff
  · exact one k h

theorem tangent (r s t : Rat) :
    (r^2*s^2+r^2*t^2+s^2*t^2)^2 - 4*r^2*s^2*t^2*(r^2+s^2+t^2)
      = (s*t-r*s-r*t)*(s*t+r*s+r*t)*(s*t+r*s-r*t)*(s*t-r*s+r*t) := by
  grind

theorem quartic (a b c r z : Rat)
    (h₁ : 1+a*c = r^2*(z+1)^2) (h₂ : (1+b*c)*z^2 = r^2*(z+1)^2) :
    (b*z^2-a)*r^2*(z+1)^2 = (b-a)*z^2 := by
  calc
    _ = b*z^2*(1+a*c)-a*((1+b*c)*z^2) := by rw [h₁,h₂]; grind
    _ = _ := by grind

theorem cancelZero (u v z : Rat) :
    (v*z^2-u)*(z+1)^2-4*(v-u)*z^2 = (z-1)*(v*z^2*(z+3)+u*(3*z+1)) := by
  grind

def suc (a b n d : Int) : Bool :=
  let v := (a*n+b*d)*(b*d)
  decide (0 ≤ v) && (v.toNat.sqrt)^2 == v.toNat

def atLeastTwo (n d : Int) : Bool :=
  let a := suc (-55) 36 n d
  let b := suc (-27) 20 n d
  let c := suc 5 9 n d
  (a && b) || (a && c) || (b && c)

def test (i j : Nat) : Bool :=
  let n : Int := (i : Int) - 9
  let d : Int := (j : Int) + 1
  n == 0 || !atLeastTwo n d || 9*n == 5*d || 4*n == -7*d

theorem exampleBox : ((List.range 19).all fun i =>
    (List.range 9).all fun j => test i j) = true := by decide +kernel

def residue (v : Nat) : Bool :=
  (List.range 13).any fun r => r*r % 13 == v % 13

theorem examplePrime : ((List.range 13).all fun t =>
    !(residue (1+t) && residue (1+11*t) && residue (1+2*t) && residue (1+8*t))
    || t == 0) = true := by decide +kernel

#print axioms twoSlots
#print axioms tangent
#print axioms quartic
#print axioms cancelZero
#print axioms exampleBox
#print axioms examplePrime
end Orbit
