import Std
/- The rational secant inequality in the addendum to Proposition 4.
   No elliptic curve library is used. -/
namespace SixPairs
set_option maxHeartbeats 4000000

def rad (a b c z : Rat) := (1+a*z)*(1+b*z)*(1+c*z)

def gap (a b c x y : Rat) :=
    (1+a*b)*(1+x*y)*((1+c*x)+(1+c*y))
    + (x-a)*(b-x)*(1+c*y) + (y-a)*(b-y)*(1+c*x)

def shift (a b c x y : Rat) := a*b+a*c+b*c+a*b*c*(x+y)

theorem identity (a b c x y u v : Rat)
    (hu : u^2 = rad a b c x) (hv : v^2 = rad a b c y) :
    (u+v)^2 - (1+shift a b c x y)*(x-y)^2 = gap a b c x y + 2*u*v := by
  have hp : (u+v)^2 = u^2+v^2+2*u*v := by grind
  rw [hp,hu,hv]
  unfold shift rad gap
  grind

theorem interior (a b c x y : Rat)
    (hab : 0 ≤ 1+a*b) (hp : 0 ≤ 1+x*y)
    (hx : a < x) (hx' : x < b) (hy : a < y) (hy' : y < b)
    (hc : 0 < 1+c*x) (hd : 0 < 1+c*y) :
    0 < gap a b c x y := by
  have h₁ := Rat.mul_nonneg (Rat.mul_nonneg hab hp)
    (Rat.add_nonneg (Rat.le_of_lt hc) (Rat.le_of_lt hd))
  have h₂ := Rat.mul_pos (Rat.mul_pos (show 0 < x-a by grind)
    (show 0 < b-x by grind)) hd
  have h₃ := Rat.mul_pos (Rat.mul_pos (show 0 < y-a by grind)
    (show 0 < b-y by grind)) hc
  unfold gap
  grind

theorem secant_gt_one (a b c x y u v : Rat)
    (hab : 0 ≤ 1+a*b) (hp : 0 ≤ 1+x*y)
    (hx : a < x) (hx' : x < b) (hy : a < y) (hy' : y < b)
    (hc : 0 < 1+c*x) (hd : 0 < 1+c*y) (hne : x ≠ y)
    (hu : u^2 = rad a b c x) (hv : v^2 = rad a b c y)
    (hu' : 0 < u) (hv' : 0 < v) :
    1 < (u+v)^2/(x-y)^2 - shift a b c x y := by
  have eq := identity a b c x y u v hu hv
  have pos := interior a b c x y hab hp hx hx' hy hy' hc hd
  have pos' := Rat.mul_pos (Rat.mul_pos (show (0:Rat)<2 by decide) hu') hv'
  have den : 0 < (x-y)^2 := by
    by_cases h : x < y
    · have h' : 0 < y-x := by grind
      have hh := Rat.mul_pos h' h'
      have e : (x-y)^2 = (y-x)*(y-x) := by grind
      rw [e]
      exact hh
    · have h' : 0 < x-y := by grind
      have e : (x-y)^2 = (x-y)*(x-y) := by grind
      rw [e]
      exact Rat.mul_pos h' h'
  have bound : 1+shift a b c x y < (u+v)^2/(x-y)^2 := by
    apply (Rat.lt_div_iff den).2
    grind
  grind

theorem regularIdentity (s t k z p : Rat) :
    (s+z-k*p)^2 - 4*((1+t)*(1+p)+(s+k)*z) =
    (z-s-k*p-2*k)^2 - 4*(1+t+k*s+k^2)*(1+p) := by grind

theorem anchor_sign (a b c d : Rat) (ha : a < d) (hb : d < b)
    (hs : c^2 ≤ d^2) (hne : c ≠ d) :
    d*(d-a)*(d-b)*(d-c) < 0 := by
  have hp : 0 < (d-c)^2 := by
    by_cases h : d < c
    · have h' : 0 < c-d := by grind
      have eq : (d-c)^2 = (c-d)*(c-d) := by grind
      rw [eq]
      exact Rat.mul_pos h' h'
    · have h' : 0 < d-c := by grind
      have eq : (d-c)^2 = (d-c)*(d-c) := by grind
      rw [eq]
      exact Rat.mul_pos h' h'
  have eq : 2*(d*(d-c)) = (d-c)^2 + d^2 - c^2 := by grind
  have ht : 0 < d*(d-c) := by grind
  have hh := Rat.mul_pos (Rat.mul_pos ht (show 0 < d-a by grind))
    (show 0 < b-d by grind)
  have he : d*(d-a)*(d-b)*(d-c) = -(d*(d-c)*(d-a)*(b-d)) := by grind
  grind

theorem regularFinal (s t k z p r : Rat)
    (hr : r^2 = 1+t+k*s+k^2) (hr0 : r ≠ 0)
    (h : (s+z-k*p)^2 - 4*((1+t)*(1+p)+(s+k)*z) = 0) :
    ∃ q : Rat, q^2 = 1+p := by
  rw [regularIdentity] at h
  have hd : 2*r ≠ 0 := by grind
  let q := (z-s-k*p-2*k)/(2*r)
  have hq : q*(2*r) = z-s-k*p-2*k := Rat.div_mul_cancel hd
  refine ⟨q, ?_⟩
  have e : (q^2-(1+p))*(2*r)^2=0 := by
    have e' : (q*(2*r))^2 = 4*r^2*(1+p) := by rw [hq,hr]; grind
    grind
  grind

#print axioms identity
#print axioms interior
#print axioms secant_gt_one
#print axioms regularIdentity
#print axioms anchor_sign
#print axioms regularFinal
end SixPairs
