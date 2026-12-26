import Std
/- Auxiliary identities over Q. No rank computation is assumed by these identities. -/
namespace Midpoints
set_option maxHeartbeats 6000000

theorem product (k d x y U V W : Rat)
    (hv : V = U*k*(x+y)) (hw : W = U*k^2*x*y) :
    k^2*U + k*d*V + d^2*W = k^2*U*(1+d*x)*(1+d*y) := by
  rw [hv,hw]; grind

theorem anchor (a b n m r w : Rat)
    (hc : w^2 = r*(r+n)*(r+m)) (h : a^2=b) :
    (w*a)^2 = r*(r+n)*(r+m)*b := by
  calc
    _ = w^2 * a^2 := by grind
    _ = _ := by rw [hc,h]

theorem quotient (C a b c t z : Rat) (h : z^2=C*t*(a*t^2+b*t+c)) :
    (C*a*z)^2 = (C*a*t)*((C*a*t)^2+(C*b)*(C*a*t)+C^2*a*c) := by
  calc
    _ = (C*a)^2*z^2 := by grind
    _ = _ := by rw [h]; grind

theorem noRoot (C a b c t z : Rat) (hc : C ≠ 0) (ha : a ≠ 0)
    (ht : t ≠ 0) (h : z^2=C*t*(a*t^2+b*t+c))
    (hr : ∀ X Y : Rat, Y^2=X*(X^2+(C*b)*X+C^2*a*c) → X=0) :
    False := by
  have hp := hr _ _ (quotient C a b c t z h)
  grind

theorem swap (p q r u v : Rat)
    (hp : (p-r)*(q-r)=u) (hq : (p-r)*(v-r)=u)
    (h : p ≠ r) : q=v := by
  have eq : (p-r)*(q-v)=0 := by grind
  grind

theorem gap (X Y Z b c d u : Int)
    (hx : X^2-Z^2 = u*(b-d)) (hy : Y^2-Z^2 = u*(c-d)) :
    ((X-Y)^2)^2 + (u*(b-c))^2 + u*(4*d-2*(b+c))*(X-Y)^2 =
      (2*Z*(X-Y))^2 := by
  have he : u*(b-c)=(X-Y)*(X+Y) := by grind
  have hi : u*(4*d-2*(b+c))=4*Z^2-2*(X^2+Y^2) := by grind
  rw [he,hi]; grind

def f (s t k z : Rat) := z^3+t*z^2+k*s*z+k^2
def H (s t k z : Rat) := (z^2-k*s)^2-4*k^2*(2*z+t)
def D (s t k z : Rat) :=
  -2*((4*z*(z^2-k*s)-8*k^2)*f s t k z-H s t k z*(3*z^2+2*t*z+k*s))

theorem determinant (s t k z : Rat) :
    D s t k z ^ 2 =
      4*H s t k z ^ 3 + 16*t*H s t k z ^ 2 * f s t k z +
      64*k*s*H s t k z*f s t k z ^ 2 + 256*k^2*f s t k z ^ 3 := by
  unfold D H f
  grind

theorem crossDisc (s t k n : Rat) :
    (-2*(k*s*n+k^2*n+2*k^2))^2 -
      4*(n^2+k^2)*(k^2*n^2+k^2*s^2-4*k^2*(n+t)) =
      4*k^2*(4*f s t k n-H s t k n) := by
  unfold H f
  grind

theorem extraDisc (s t k n d : Rat) :
    (-2*k^2*n+2*k*d*(n^2+2*n*t+k*s)-2*d^2*(k*s*n+2*k^2))^2 -
      4*(k+d*n)^2*(k^2*n^2+2*k*d*(k*s*n+2*k^2)+d^2*(k^2*s^2-4*k^2*(n+t))) =
      16*k^2*f s t k n*d*(d^3-s*d^2+t*d-k) := by
  unfold f
  grind

theorem regularFive (s t k p q : Rat) :
    ((p*q-k*s)^2-4*k^2*(p+q+t)) -
      2*(p*q*(p+q+2*t)+k*s*(p+q)+2*k^2)+(p-q)^2 =
    (k*s+p+q-p*q)^2-4*((1+t)*(k^2+p*q)+k*(s+k)*(p+q)) := by
  grind

theorem duplicate (s t k m n : Rat) :
    (2*(m*n*(m+n+2*t)+k*s*(m+n)+2*k^2))^2 -
      4*(m-n)^2*((m*n-k*s)^2-4*k^2*(m+n+t)) =
      16*f s t k m*f s t k n := by
  unfold f
  grind

theorem conic (a b c z w m : Rat)
    (hg : w^2 = a^2*m^2 + b*m + c) (hz : z=w-a*m) :
    (2*a*z-b)*m=c-z^2 := by grind

theorem cubic (a b c m r z u : Rat)
    (hv : u^2 = a^2*r^2 - b*r + c)
    (hm : (2*a*z-b)*m=c-z^2) :
    (m+r)*(2*a*z-b)^2 =
      -(2*a*z-b)*(z-a*r-u)*(z-a*r+u) := by
  have hx : (m+r)*(2*a*z-b) = -(z-a*r-u)*(z-a*r+u) := by grind
  grind

theorem fourth (k d x y L V w a b : Rat)
    (ha : a^2=1+d*x) (hb : b^2=1+d*y)
    (hv : V=k*L^2*(x+y)) (hw : w=k*L*a*b) :
    k*(2*k*L^2+d*V+2*L*w)=(k*L*(a+b))^2 := by
  grind

#print axioms conic
#print axioms cubic
#print axioms fourth
#print axioms product
#print axioms anchor
#print axioms quotient
#print axioms noRoot
#print axioms swap
#print axioms gap
#print axioms determinant
#print axioms crossDisc
#print axioms extraDisc
#print axioms regularFive
#print axioms duplicate
end Midpoints
