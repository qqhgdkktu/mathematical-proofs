import Std
/- The final obstruction, conditional on the logarithm and height equations.
No geometry or p-adic approximation is asserted by this file. -/
namespace OrbitCriterion
open Lean.Grind
set_option maxHeartbeats 1500000

theorem excluded {R : Type} [CommRing R]
    (a b c d e t h₀ h₁ hs hE lJ lE x y z : R)
    (u : a*x + b*y = 1) (v : c*x + d*y = 0) (w : e*z = t)
    (slope : 2*h₀*x + (hs-h₀-h₁)*y - 4*hE*z = lJ-2*lE)
    (different : (2*h₀*d - (hs-h₀-h₁)*c)*e - 4*hE*t*(a*d-b*c)
      ≠ (lJ-2*lE)*(a*d-b*c)*e) : False := by
  have hx : (a*d-b*c)*x = d := by grind
  have hy : (a*d-b*c)*y = -c := by grind
  apply different
  rw [← slope, ← w]
  grind

#print axioms excluded
end OrbitCriterion

namespace OrbitCriterion

theorem v15 (x y z : Nat)
    (hx : x < 71) (hy : y < 71) (hz : z < 71)
    (u : (x+15*y)%71=1) (v : (50*x)%71=0) (w : (36*52*z)%71=1)
    (slope : (2*59*x+42*y+2*21)%71 = ((59+28)*y+4*4*z+10)%71) :
    False := by
  have inv₁ : (27*((50*x)%71))%71 = x := by
    clear slope u w hy hz
    omega
  rw [v] at inv₁
  have rx : x = 0 := inv₁.symm
  subst x
  have inv₂ : (19*((0+15*y)%71))%71 = y := by
    clear slope w hz
    omega
  have inv₃ : (41*((36*52*z)%71))%71 = z := by
    clear slope u inv₂ hy
    omega
  rw [u] at inv₂
  rw [w] at inv₃
  have ry : y = 19 := inv₂.symm
  have rz : z = 41 := inv₃.symm
  subst y
  subst z
  contradiction

#print axioms v15
end OrbitCriterion
