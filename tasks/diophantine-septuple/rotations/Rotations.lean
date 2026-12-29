import Std
/- Polynomial identities over the rationals. This file does not
   formalize the number-theoretic or computational exclusions. -/
namespace RotationChecks
set_option maxHeartbeats 6000000

theorem dot (x y : Rat) :
   (1+x^2)*(1+y^2) = (1+x*y)^2+(x-y)^2 := by grind

theorem norm_mul (x y a b : Rat) :
   (x*a+y*b)^2+(y*a-x*b)^2 = (x^2+y^2)*(a^2+b^2) := by grind

theorem four (a b u v : Rat) :
   a*((u^2-v^2)^2-(2*u*v)^2)-b*(2*(u^2-v^2)*(2*u*v))
    = a*(u^4-6*u^2*v^2+v^4)-4*b*u*v*(u^2-v^2) := by grind

theorem triangle (a b c d e f : Rat) :
   (a*c+b*d)*(c*e+d*f)-(b*c-a*d)*(d*e-c*f)
     = (c^2+d^2)*(a*e+b*f) ∧
   (a*c+b*d)*(d*e-c*f)+(b*c-a*d)*(c*e+d*f)
     = (c^2+d^2)*(b*e-a*f) := by grind

theorem spin (a b x y t : Rat) (h : a^2+b^2=t^2) (g : x^2+y^2=t^2) :
   ((t+a)*(t+x)+b*y)^2=2*(t+a)*(t+x)*(t^2+a*x+b*y) := by
   have p : b^2=t^2-a^2 := by grind
   have q : y^2=t^2-x^2 := by grind
   have k : (b*y)^2=(t^2-a^2)*(t^2-x^2) := by rw [← p, ← q]; grind
   grind

theorem sign_flip (a b x y : Rat) :
   (a^2+b^2+x*a+y*b)*(a^2+b^2+x*a-y*b)
     = (a^2+b^2)*(a+x)^2 + b^2*((a^2+b^2)-(x^2+y^2)) := by grind

theorem twist (r w : Rat) :
   (r*w)^2 = (0-r^2 : Rat)^3-(r^4+w^2)*(0-r^2 : Rat) := by grind

theorem cover (x y z d : Rat) (h : x^2=y^2+z^2) (g : d=z^2-y^2) :
   (2*x*y*z)^2=(x^2)^3-d^2*x^2 := by
   rw [g]
   have p : (2*x*y*z)^2=4*x^2*y^2*z^2 := by grind
   rw [p, h]
   grind

theorem tangentA (X Z W a b D : Rat)
    (h : D=2*b^2-a^2) (g : D*W^2=2*Z^2-X^2) :
    (2*b*Z-a*X-D*W)*(2*b*Z-a*X+D*W)=2*(b*X-a*Z)^2 := by
    have q : (D*W)^2=(2*b^2-a^2)*(2*Z^2-X^2) := by rw [← h, ← g]; grind
    grind

theorem tangentB (X Y W c d D : Rat)
    (h : D=c^2-2*d^2) (g : D*W^2=X^2-2*Y^2) :
    (c*X-2*d*Y-D*W)*(c*X-2*d*Y+D*W)=2*(c*Y-d*X)^2 := by
    have q : (D*W)^2=(c^2-2*d^2)*(X^2-2*Y^2) := by rw [← h, ← g]; grind
    grind

#print axioms dot
#print axioms norm_mul
#print axioms four
#print axioms triangle
#print axioms spin
#print axioms sign_flip
#print axioms twist
#print axioms cover
#print axioms tangentA
#print axioms tangentB
end RotationChecks
