import Std
/- Finite arithmetic and polynomial identities used in the contact argument.
   No statement about divisors or number fields is assumed or formalized. -/
namespace Contact
open Lean.Grind
set_option maxHeartbeats 3000000

theorem primitive (n m : Nat) (hn : 1 ≤ n) (hm : n ≤ m)
    (coprime : Nat.gcd n m = 1) (bound : n*n + m*m ≤ 8) :
    n = 1 ∧ (m = 1 ∨ m = 2) := by
  have sm : m ≤ 2 := by
    by_cases small : m ≤ 2
    · exact small
    have := Nat.mul_le_mul (show 3 ≤ m by omega) (show 3 ≤ m by omega)
    omega
  by_cases h : n = 2
  · have e : m = 2 := by omega
    subst n
    subst m
    exact absurd coprime (by decide)
  · omega

theorem equalFactor {R : Type} [CommRing R] (A B C t : R) :
    t^4-C*t^3+B*t^2-A*t - (1+C*t+B*t^2+A*t^3) =
       (t^2+1)*(t^2-(A+C)*t-1) := by grind

theorem inverseImage {R : Type} [CommRing R] (a b c t : R) :
    t*(t-a)*(t-b)*(t-c) =
      t^4-(a+b+c)*t^3+(a*b+b*c+c*a)*t^2-a*b*c*t := by grind

theorem imaginary {R : Type} [CommRing R] (a b c i : R)
    (hi : i*i = -1) (ha : a*(1-b*c) = b+c) :
    (1+a*i)*(1+b*i)*(1+c*i) = (1-b*c)*(1+a*i)^2 := by grind

theorem translate {R : Type} [CommRing R] (a b c d t u : R)
    (h : a*b*c*d = 1) :
    (a*b*c)*t*u*d + 1 = t*u+1 ∧
    (b*c)*(1+a*t)*(1+a*u)*(1+a*d) =
    (1+a*t)*(1+a*u)*(1+b*c) := by
  constructor
  · grind
  · have e : b*c*(1+a*d) = 1+b*c := by grind
    rw [← e]
    grind

theorem quartic {R : Type} [CommRing R] (u a b d k z : R)
    (hab : a*b = -1) (hk : k = (a-b)*d) (hz : z*a = 4*k) :
    (1+(u+a)*a)*(u^2-k)^2 + (u+a)*4*k*u*(u+a-b)*(u+d)
      = a*(u+a-b)*((u^2-k)^2 + z*(u+a)*u*(u+d)) := by
  have e : 1+(u+a)*a = a*(u+a-b) := by grind
  rw [e]
  grind

theorem coefficients {R : Type} [CommRing R] (a b d k s : R)
    (hab : a*b = -1) (hk : k = (a-b)*d)
    (hd : a*d = s*k) (hs : s*s = 1) :
    d * (2*a^2+1) = 0 := by
  have h : a^2*d = s*(a^2+1)*d := by grind
  have hh : a^4*d = (a^2+1)^2*d := by
    calc
      _ = a^2*(a^2*d) := by grind
      _ = a^2*(s*(a^2+1)*d) := by rw [h]
      _ = s*(a^2+1)*(a^2*d) := by grind
      _ = s*(a^2+1)*(s*(a^2+1)*d) := by rw [h]
      _ = _ := by grind
  grind

#print axioms primitive
#print axioms equalFactor
#print axioms inverseImage
#print axioms imaginary
#print axioms translate
#print axioms quartic
#print axioms coefficients
end Contact
