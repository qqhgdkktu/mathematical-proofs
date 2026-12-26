import Std

/-! Rational identities for an interior entry z and endpoints l,h.
    These statements require neither elliptic curves nor a choice of square roots. -/
namespace Joint
set_option maxHeartbeats 4000000

def Phi (l a b z h : Rat) : Rat :=
  a+b+z+(2+l*h)*a*b*z-l-h

def J (x z a b c : Rat) : Rat :=
  2+(a+b+c)*(x+z)+2*(a*b+a*c+b*c)*x*z+a*b*c*x*z*(x+z)-(x-z)^2

def f (v a b c : Rat) : Rat := (1+a*v)*(1+b*v)*(1+c*v)

theorem left_identity (l a b z h : Rat) :
    J l z a b h = (l-z)*Phi l a b z h + 2*(1+a*z)*(1+b*z)*(1+l*h) := by
  unfold J Phi
  grind

theorem right_identity (l a b z h : Rat) :
    J h z a b l = (h-z)*Phi l a b z h + 2*(1+a*z)*(1+b*z)*(1+l*h) := by
  rw [left_identity]
  unfold Phi
  grind

theorem left_pos (l a b z h : Rat) (hlz : l < z)
    (hp : Phi l a b z h < 0) (ha : 0 < 1+a*z) (hb : 0 < 1+b*z)
    (he : 0 ≤ 1+l*h) : 0 < J l z a b h := by
  have ht := Rat.mul_pos (show 0 < z-l by grind) (show 0 < -Phi l a b z h by grind)
  have he' := Rat.mul_nonneg (Rat.le_of_lt (Rat.mul_pos
    (Rat.mul_pos (show (0:Rat) < 2 by decide) ha) hb)) he
  rw [left_identity]
  grind

theorem right_pos (l a b z h : Rat) (hzh : z < h)
    (hp : 0 < Phi l a b z h) (ha : 0 < 1+a*z) (hb : 0 < 1+b*z)
    (he : 0 ≤ 1+l*h) : 0 < J h z a b l := by
  have ht := Rat.mul_pos (show 0 < h-z by grind) hp
  have he' := Rat.mul_nonneg (Rat.le_of_lt (Rat.mul_pos
    (Rat.mul_pos (show (0:Rat) < 2 by decide) ha) hb)) he
  rw [right_identity]
  grind

theorem slope_identity (l a b h : Rat) :
    1+(2+l*h)*a*b = (1+l*h)^2+(2+l*h)*(a*b-l*h) := by
  grind

theorem slope_pos (l a b h : Rat) (he : 0 ≤ 1+l*h) (hab : l*h < a*b) :
    0 < 1+(2+l*h)*a*b := by
  rw [slope_identity]
  have hs := Rat.mul_nonneg he he
  have ht := Rat.mul_pos (show 0 < 2+l*h by grind) (show 0 < a*b-l*h by grind)
  grind

theorem phi_strict_mono (l a b h z w : Rat) (he : 0 ≤ 1+l*h)
    (hab : l*h < a*b) (hzw : z < w) : Phi l a b z h < Phi l a b w h := by
  have ht := Rat.mul_pos (slope_pos l a b h he hab) (show 0 < w-z by grind)
  have eq : Phi l a b w h - Phi l a b z h = (1+(2+l*h)*a*b)*(w-z) := by
    unfold Phi
    grind
  grind

theorem slope_at_a (l a b h : Rat) :
    1+(2+l*h)*a*b+a*(l+h-a-b) = (1+l*h)*(1+a*b)+(a-l)*(h-a) := by
  grind

theorem discriminant (l a b z h : Rat) :
    (J l z a b h)^2-4*f l a b h*f z a b h =
      (l-z)^2*((Phi l a b z h)^2-4*(1+l*h)*(1+a*b)*(1+a*z)*(1+b*z)) := by
  unfold J f Phi
  grind

def P (l a b h : Rat) : Rat := 1+(2+l*h)*a*b

def D (l a b h t : Rat) : Rat := P l a b h+t*(l+h-a-b)

def R (l a b z h : Rat) : Rat :=
  (Phi l a b z h)^2-4*(1+l*h)*(1+a*b)*(1+a*z)*(1+b*z)

def Rprime (l a b z h : Rat) : Rat :=
  2*Phi l a b z h*P l a b h-4*(1+l*h)*(1+a*b)*(a+b+2*a*b*z)

/-- This polynomial expansion identifies the linear coefficient at z. -/
theorem R_expansion (l a b z h w : Rat) :
    R l a b w h = R l a b z h + Rprime l a b z h*(w-z) +
      (1-l*h*a*b)^2*(w-z)^2 := by
  unfold R Rprime Phi P
  grind

theorem D_a_pos (l a b h : Rat) (hla : l < a) (hah : a < h)
    (he : 0 ≤ 1+l*h) (hab : 0 ≤ 1+a*b) : 0 < D l a b h a := by
  unfold D P
  rw [slope_at_a]
  have h₁ := Rat.mul_nonneg he hab
  have h₂ := Rat.mul_pos (show 0 < a-l by grind) (show 0 < h-a by grind)
  grind

theorem D_b_pos (l a b h : Rat) (hlb : l < b) (hbh : b < h)
    (he : 0 ≤ 1+l*h) (hab : 0 ≤ 1+a*b) : 0 < D l a b h b := by
  have eq : D l a b h b = D l b a h b := by unfold D P; grind
  rw [eq]
  exact D_a_pos l b a h hlb hbh he (by grind)

theorem Rprime_identity (l a b z h : Rat) :
    (1+a*z)*(1+b*z)*Rprime l a b z h =
      Phi l a b z h*(D l a b h a*(1+b*z)+D l a b h b*(1+a*z)) +
      R l a b z h*(a+b+2*a*b*z) := by
  unfold Rprime R D P Phi
  grind

theorem Rprime_at_root (l a b z h : Rat) (hr : R l a b z h = 0) :
    (1+a*z)*(1+b*z)*Rprime l a b z h =
      Phi l a b z h*(D l a b h a*(1+b*z)+D l a b h b*(1+a*z)) := by
  rw [Rprime_identity, hr]
  grind

theorem R_at_phi_zero (l a b z h : Rat) (hp : Phi l a b z h = 0)
    (he : 0 ≤ 1+l*h) (hab : 0 ≤ 1+a*b) (ha : 0 ≤ 1+a*z) (hb : 0 ≤ 1+b*z) :
    R l a b z h ≤ 0 := by
  have ht := Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg
    (Rat.mul_nonneg (show (0:Rat) ≤ 4 by decide) he) hab) ha) hb
  unfold R
  rw [hp]
  grind

theorem R_neg_at_phi_zero (l a b z h : Rat) (hp : Phi l a b z h = 0)
    (he : 0 < 1+l*h) (hab : 0 < 1+a*b) (ha : 0 < 1+a*z) (hb : 0 < 1+b*z) :
    R l a b z h < 0 := by
  have ht := Rat.mul_pos (Rat.mul_pos (Rat.mul_pos
    (Rat.mul_pos (show (0:Rat) < 4 by decide) he) hab) ha) hb
  unfold R
  rw [hp]
  grind

theorem Rprime_sign_at_root (l a b z h : Rat) (hr : R l a b z h = 0)
    (hla : l < a) (hah : a < h) (hlb : l < b) (hbh : b < h)
    (he : 0 ≤ 1+l*h) (hab : 0 ≤ 1+a*b) (ha : 0 < 1+a*z) (hb : 0 < 1+b*z) :
    (Rprime l a b z h < 0 ↔ Phi l a b z h < 0) ∧
    (0 < Rprime l a b z h ↔ 0 < Phi l a b z h) := by
  have ha' := Rat.mul_pos (D_a_pos l a b h hla hah he hab) hb
  have hb' := Rat.mul_pos (D_b_pos l a b h hlb hbh he hab) ha
  have hd : 0 < D l a b h a*(1+b*z)+D l a b h b*(1+a*z) := by grind
  have hf := Rat.mul_pos ha hb
  constructor
  · rw [← Rat.mul_lt_mul_left hf, Rat.mul_zero, Rprime_at_root l a b z h hr]
    simpa only [Rat.zero_mul] using
      (Rat.mul_lt_mul_right (a := Phi l a b z h) (b := 0) hd)
  · rw [← Rat.mul_lt_mul_left hf, Rat.mul_zero, Rprime_at_root l a b z h hr]
    simpa only [Rat.zero_mul] using
      (Rat.mul_lt_mul_right (a := 0) (b := Phi l a b z h) hd)

#check left_identity
#check right_identity
#check left_pos
#check right_pos
#check slope_identity
#check slope_pos
#check phi_strict_mono
#check slope_at_a
#check discriminant
#check R_expansion
#check D_a_pos
#check D_b_pos
#check Rprime_identity
#check Rprime_at_root
#check R_at_phi_zero
#check R_neg_at_phi_zero
#check Rprime_sign_at_root

#print axioms left_identity
#print axioms right_identity
#print axioms left_pos
#print axioms right_pos
#print axioms slope_identity
#print axioms slope_pos
#print axioms phi_strict_mono
#print axioms slope_at_a
#print axioms discriminant
#print axioms R_expansion
#print axioms D_a_pos
#print axioms D_b_pos
#print axioms Rprime_identity
#print axioms Rprime_at_root
#print axioms R_at_phi_zero
#print axioms R_neg_at_phi_zero
#print axioms Rprime_sign_at_root
end Joint

namespace Joint
set_option maxHeartbeats 4000000

theorem nonneg_square (v : Rat) : 0 ≤ v^2 := by
  by_cases hv : 0 ≤ v
  · have := Rat.mul_nonneg hv hv
    grind
  · have := Rat.mul_nonneg (show 0 ≤ -v by grind) (show 0 ≤ -v by grind)
    grind

/-- Two distinct interior replacements making the same quartet regular. -/
theorem two_roots (l a b h r s : Rat)
    (hla : l < a) (hah : a < h) (hlb : l < b) (hbh : b < h)
    (he : 0 ≤ 1+l*h) (hab : 0 < 1+a*b)
    (har : 0 < 1+a*r) (hbr : 0 < 1+b*r)
    (has : 0 < 1+a*s) (hbs : 0 < 1+b*s)
    (hrs : r < s) (hr : R l a b r h = 0) (hs : R l a b s h = 0) :
    Phi l a b r h < 0 ∧ 0 < Phi l a b s h := by
  have ep : 0 < 1+l*h := by
    by_cases hz : 1+l*h = 0
    · have hp : Phi l a b s h - Phi l a b r h = (1+a*b)*(s-r) := by
        unfold Phi
        rw [show 2+l*h = 1 by grind]
        grind
      have pos := Rat.mul_pos hab (show 0 < s-r by grind)
      unfold R at hr hs
      rw [hz] at hr hs
      have r0 : Phi l a b r h * Phi l a b r h = 0 := by grind
      have s0 : Phi l a b s h * Phi l a b s h = 0 := by grind
      rw [Rat.mul_eq_zero] at r0 s0
      grind
    · grind
  have rs := Rprime_sign_at_root l a b r h hr hla hah hlb hbh he (Rat.le_of_lt hab) har hbr
  have ss := Rprime_sign_at_root l a b s h hs hla hah hlb hbh he (Rat.le_of_lt hab) has hbs
  have hn := nonneg_square (1-l*h*a*b)
  constructor
  · have hnz : Phi l a b r h ≠ 0 := by
      intro h0
      have := R_neg_at_phi_zero l a b r h h0 ep hab har hbr
      grind
    have hex := R_expansion l a b r h s
    have hm := Rat.mul_nonneg hn (nonneg_square (s-r))
    by_cases h0 : 0 < Phi l a b r h
    · have := Rat.mul_pos (rs.2.mpr h0) (show 0 < s-r by grind)
      grind
    · grind
  · have hnz : Phi l a b s h ≠ 0 := by
      intro h0
      have := R_neg_at_phi_zero l a b s h h0 ep hab has hbs
      grind
    have hex := R_expansion l a b s h r
    have hm := Rat.mul_nonneg hn (nonneg_square (r-s))
    by_cases h0 : Phi l a b s h < 0
    · have := Rat.mul_pos (show 0 < -Rprime l a b s h by have := ss.1.mpr h0; grind)
        (show 0 < s-r by grind)
      have eq : -Rprime l a b s h * (s-r) = Rprime l a b s h * (r-s) := by grind
      grind
    · grind

#check two_roots
#print axioms nonneg_square
#print axioms two_roots
end Joint
