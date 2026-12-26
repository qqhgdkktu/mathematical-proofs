import Std
/-! Local algebra and arithmetic certificates for the sign-profile obstruction.
    No imported claim about the completeness of an external search. -/
namespace SeptupleSigns
set_option maxHeartbeats 6000000


/-- Pair quotient with projective sign modulus |m d| and R = 2 Q / lambda. -/
theorem projective (x y a b r m d u v : Int)
    (hx : x^2 = r^2 + 4*(m*d)*a) (hy : y^2 = r^2 + 4*(m*d)*b)
    (hne : m*d ≠ 0) (hd : x-y = 2*m*u) (hs : x+y = 2*d*v) :
    u*v = a-b ∧ r^2 = u^2*m^2 - 2*(a+b)*m*d + v^2*d^2 := by
  have he : 4*(m*d)*(u*v - (a-b)) = 0 := by
    calc
      _ = (2*m*u)*(2*d*v) - 4*(m*d)*(a-b) := by grind
      _ = (x-y)*(x+y) - 4*(m*d)*(a-b) := by rw [hd,hs]
      _ = 0 := by grind
  have huv : u*v = a-b := by
    have := (Int.mul_eq_zero.mp he).resolve_left (by omega)
    omega
  refine ⟨huv, ?_⟩
  have hxy : x = m*u+d*v := by
    rw [Int.mul_assoc] at hd
    rw [Int.mul_assoc] at hs
    omega
  rw [hxy] at hx
  grind

theorem homDiscriminant (a b c m d : Int) (e : a*m^2-2*b*m*d+c*d^2=0) :
    (a*m-b*d)^2=(b^2-a*c)*d^2 := by
  calc
    _ = (b^2-a*c)*d^2 + a*(a*m^2-2*b*m*d+c*d^2) := by grind
    _ = _ := by rw [e]; grind

#print axioms projective
#print axioms homDiscriminant

/-- Equal coefficients force equal unordered pairs of labels. -/
theorem pairs (a b c d u v s t : Int)
    (h1 : a-b = u*v) (h2 : c-d = s*t)
    (ha : u^2 = s^2) (hb : a+b = c+d) (hc : v^2 = t^2) :
    (a=c ∧ b=d) ∨ (a=d ∧ b=c) := by
  have hsq : (a-b)^2 = (c-d)^2 := by
    rw [h1,h2,Int.mul_pow,Int.mul_pow,ha,hc]
  have hmul : (a-b-(c-d))*(a-b+(c-d))=0 := by grind
  cases Int.mul_eq_zero.mp hmul <;> omega

/-- For log weights in the tail argument, written over the rationals. -/
theorem cover (L A E B C w : Rat) (hA : 2*A ≤ L+B)
    (hW : A ≤ 8*w) (hC : 2*(L-E-A+w) ≤ L+C) :
    L ≤ 7*B+8*C+16*E := by grind

theorem numerical :
    7^7 < (29*32)^2 ∧
    28^7 ≤ 4^15 * 6^8 ∧
    4^5 * 360360^6 ≤ 96^15 * 6^10 ∧
    18^7 * 392^8 ≤ 96^15 ∧
    (List.range 14).all (fun i => 360360 % (i+1) == 0) = true := by
  decide +kernel


/-- The mask bit on row i is one for a negative sign. -/
def dot (m : Nat) (z : List Int) : Int :=
  ((List.range z.length).map fun i =>
    if m.testBit i then -z[i]! else z[i]!).sum

def meets (cols : List Nat) (z : List Int) (n : Nat) : Bool :=
  cols.length == 13 && cols.eraseDups.length == 13 &&
  cols.all (· < 64) && z.length == 7 &&
  z.any (· != 0) && z.all (fun a => a.natAbs ≤ 1) &&
  ((cols.filter fun m => dot m z == 0).length == n) && (n ≥ 8)

/-- Representatives only. The reduction to these orbits is checked in Python. -/
theorem representatives :
    meets [0,1,2,12,20,27,31,39,41,46,50,53,56] [-1,-1,0,-1,-1,1,1] 10 = true ∧
    meets [0,1,3,12,20,26,31,38,40,47,50,53,57] [-1,0,1,1,1,1,1] 10 = true ∧
    meets [0,1,6,10,19,28,29,36,41,47,48,55,58] [0,-1,1,1,1,-1,-1] 11 = true ∧
    meets [1,2,4,8,19,28,31,37,42,47,48,54,57] [-1,1,1,-1,1,1,0] 8 = true ∧
    meets [1,2,4,9,18,28,31,36,42,47,49,55,56] [-1,1,1,0,0,0,1] 9 = true := by
  decide +kernel

/-- A bit-mask check for the six-row kernel argument in Section 2. -/
def wt (i : Nat) : Nat := ((List.range 6).filter fun j => i.testBit j).length

theorem heavy_words :
    ((List.range 64).filter (fun i => 5 ≤ wt i)).all (fun i =>
      ((List.range 64).filter (fun j => 5 ≤ wt j)).all (fun j =>
        wt (i ^^^ j) ≤ 2)) = true := by
  decide +kernel


/-- The order-three square-root truncation, with the factor 16 cleared. -/
theorem truncation (t e1 e2 e3 e4 e5 e6 : Int) :
    let a := 8*e1
    let b := 2*(4*e2-e1^2)
    let c := 8*e3-4*e1*e2+e1^3
    256*(1+e1*t+e2*t^2+e3*t^3+e4*t^4+e5*t^5+e6*t^6) -
      (16+a*t+b*t^2+c*t^3)^2 =
       t^4*((256*e4-b^2-2*a*c)+(256*e5-2*b*c)*t+(256*e6-c^2)*t^2) := by
  dsimp
  grind

theorem parity_constants :
    128 * 63 ≤ 5^6 ∧ 256 * (15 + 62^2) < 1000000 ∧ 1000000^2 ≤ 5^21 := by
  decide +kernel

#print axioms truncation
#print axioms parity_constants

#print axioms heavy_words
#print axioms representatives

#print axioms pairs
#print axioms cover
#print axioms numerical
end SeptupleSigns
