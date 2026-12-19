import Std

/- Rows of the indicated minor of the restricted second pairing.
   Bit j carries the entry in column j, starting with j = 0.
   The certificates concern the stated matrix and dimension arithmetic.
   The arithmetic geometry supplying the matrix is external. -/
namespace OrbitRank
set_option maxHeartbeats 4000000
set_option maxRecDepth 8192

def minor : List Nat := [16508, 128253, 171358, 53873, 187884, 128434, 7850, 117496, 98171, 186469, 218452, 63262, 199358, 107132, 167765, 202830, 218463, 163894]
def inverse : List Nat := [96396, 239269, 117416, 252457, 185132, 176409, 174207, 204366, 157429, 161317, 251918, 216977, 209441, 90429, 56010, 142336, 115155, 139832]

def combine (row : Nat) : List Nat → Nat
  | [] => 0
  | b :: bs => (if row % 2 = 1 then b else 0) ^^^ combine (row / 2) bs

def product (a b : List Nat) : List Nat := a.map (fun x => combine x b)
def identityRows : List Nat := (List.range 18).map (fun i => 2^i)

theorem sizes : minor.length = 18 ∧ inverse.length = 18 ∧
    (minor ++ inverse).all (fun n => decide (n < 2 ^ 18)) = true := by decide +kernel
theorem inverseLeft : product inverse minor = identityRows := by decide +kernel
theorem inverseRight : product minor inverse = identityRows := by decide +kernel

theorem upper (r u v a b t : Nat) (rank : r + 2 = u + v)
    (first : a + 4 = 27) (dual : b = 20) (sub : u + t ≤ a)
    (other : v + t ≤ b) (minorBound : 18 ≤ t) : r ≤ 5 := by omega

theorem gap (r c : Nat) (low : 3 ≤ r) (size : r + c = 5) :
    (r = 3 ∧ c = 2) ∨ (r = 4 ∧ c = 1) ∨ (r = 5 ∧ c = 0) := by omega

#print axioms sizes
#print axioms inverseLeft
#print axioms inverseRight
#print axioms upper
#print axioms gap
end OrbitRank
