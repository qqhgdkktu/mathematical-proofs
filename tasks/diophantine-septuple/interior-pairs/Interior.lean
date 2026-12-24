import Std
/- The rational secant inequality for interior pairs.
   No elliptic curve library is used. -/
namespace Interior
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

def sameSide (a b c x y : Rat) :=
    (2+b*(x+y))*((b-x)*(b-y)+x*y*((1+a*b)*(1+b*c))) +
    ((1+a*b)+(1+b*c))*(x*(b-y)+y*(b-x)+b*(x*y)*((b-x)+(b-y)))

theorem sameSide_identity (a b c x y : Rat) :
    b^2 * gap a b c x y = sameSide a b c x y := by
  unfold gap sameSide
  grind

private theorem sum_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a+b := by grind

theorem sameSide_pos (a b c x y : Rat)
    (hx : 0 < x) (hy : 0 < y) (hx' : x < b) (hy' : y < b)
    (hab : 0 ≤ 1+a*b) (hbc : 0 ≤ 1+b*c) :
    0 < gap a b c x y := by
  have hb : 0 < b := by grind
  have hbx : 0 < b-x := by grind
  have hby : 0 < b-y := by grind
  have hxy := Rat.mul_pos hx hy
  have h1 := Rat.mul_pos hb (sum_pos hx hy)
  have h2 := Rat.mul_pos hbx hby
  have h3 := Rat.mul_nonneg (Rat.le_of_lt hxy) (Rat.mul_nonneg hab hbc)
  have h4 := Rat.mul_pos (show 0 < 2+b*(x+y) by grind)
    (show 0 < (b-x)*(b-y)+x*y*((1+a*b)*(1+b*c)) by grind)
  have h5 := sum_pos (sum_pos (Rat.mul_pos hx hby) (Rat.mul_pos hy hbx))
    (Rat.mul_pos (Rat.mul_pos hb hxy) (sum_pos hbx hby))
  have h6 := Rat.mul_nonneg (Rat.add_nonneg hab hbc) (Rat.le_of_lt h5)
  have pos : 0 < sameSide a b c x y := by unfold sameSide; grind
  rw [← sameSide_identity] at pos
  apply Classical.byContradiction
  intro h
  have hb2 : 0 < b^2 := by have := Rat.mul_pos hb hb; grind
  have h7 := Rat.mul_nonneg (Rat.le_of_lt hb2) (show 0 ≤ -gap a b c x y by grind)
  grind

def G (k U V W t : Rat) := k^2*U+k*t*V+t^2*W

theorem common (k U V W d e : Rat) (hd : G k U V W d = 0)
    (he : G k U V W e = 0) (hne : d ≠ e) :
    d*e*W = k^2*U ∧ k*V = -(d+e)*W := by
  unfold G at hd he
  have h₁ : (e-d)*(k^2*U-d*e*W) = 0 := by
    calc
      _ = e*(k^2*U+k*d*V+d^2*W)-d*(k^2*U+k*e*V+e^2*W) := by grind
      _ = 0 := by rw [hd, he]; grind
  have h₂ : (e-d)*(k*V+(d+e)*W) = 0 := by grind
  grind

theorem separating (k U V W d e t : Rat) (hd : G k U V W d = 0)
    (he : G k U V W e = 0) (hne : d ≠ e) :
    G k U V W t = (t-d)*(t-e)*W ∧ k^2*U+W = (1+d*e)*W := by
  obtain ⟨h₁,h₂⟩ := common k U V W d e hd he hne
  unfold G
  have h₃ : k*t*V = t*(k*V) := by grind
  rw [h₃, h₂, ← h₁]
  grind

theorem noCollision (k U V W d e t : Rat)
    (hd : G k U V W d = 0) (he : G k U V W e = 0)
    (ht : 0 ≤ G k U V W t) (hdt : d < t) (hte : t < e)
    (hde : 0 ≤ 1+d*e) (hf : 0 < k^2*U+W) : False := by
  obtain ⟨eq,eq'⟩ := separating k U V W d e t hd he (by grind)
  have hw : 0 < W := by
    apply Classical.byContradiction
    intro hn
    have := Rat.mul_nonneg hde (show 0 ≤ -W by grind)
    grind
  have pos := Rat.mul_pos (Rat.mul_pos (show 0 < t-d by grind)
    (show 0 < e-t by grind)) hw
  grind

#print axioms noCollision
#print axioms identity
#print axioms interior
#print axioms secant_gt_one
#print axioms anchor_sign
#print axioms sameSide_identity
#print axioms sameSide_pos
#print axioms common
#print axioms separating
end Interior
