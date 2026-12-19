import Std

/- Binary matrices are packed by rows, with bit 0 for the first column.
   The columns of the mixed array are stored as rows of its transpose.
   Input correspondence and arithmetic geometry remain external. -/
namespace Orbit13
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def first : List Nat := [325413620, 176423864, 1997181857, 1997181794, 3, 207, 780502953, 780502887, 206, 207, 192, 1, 12, 1, 1, 204, 193, 12, 195, 12, 0, 1, 1, 194, 13, 207, 204, 194, 13, 204, 12, 0]
def firstEight : List Nat := [244, 184, 161, 98, 3, 207, 169, 103, 206, 207, 192, 1, 12, 1, 1, 204, 193, 12, 195, 12, 0, 1, 1, 194, 13, 207, 204, 194, 13, 204, 12, 0]
def secondTranspose : List Nat := [631509, 966373, 173925, 108693, 723045, 1292067, 911524, 829205, 839681, 1109662, 2095229, 2090958, 1122584, 1048934, 1795038, 1988383, 1324498, 543355, 127805, 711242, 214742, 1187357, 1134784, 1069564, 1580226, 2018940, 1608048, 891615, 133980, 247266, 1539442, 46944]
def preEight : List Nat := [224, 240, 104, 68, 162, 215, 47, 51]
def preNineteen : List Nat := [74728188, 1145040128, 1219542828, 1212699932, 1075181308, 205572556, 210175760, 1085988352, 1283427120, 1212259868, 1276281612, 141818592, 1217092316, 134359776, 1291673360, 1082520524, 138210076, 1076221148, 1283640892]
def classes : List Nat := [3727293168, 367671276]
def combine (row : Nat) : List Nat → Nat
  | [] => 0
  | x :: xs => (if row % 2 = 1 then x else 0) ^^^ combine (row / 2) xs

def product (a b : List Nat) := a.map (fun x => combine x b)
def identityRows (n : Nat) := (List.range n).map (fun i => 2^i)

theorem sizes : first.length = 32 ∧ firstEight.length = 32 ∧ secondTranspose.length = 32 ∧
    preEight.length = 8 ∧ preNineteen.length = 19 ∧
    (preEight ++ preNineteen ++ classes).all (fun n => decide (n < 2 ^ 32)) = true := by
  decide +kernel

theorem firstSurjection : product preEight firstEight = identityRows 8 := by decide +kernel
theorem inFirstKernel : product preNineteen first = List.replicate 19 0 := by decide +kernel
theorem mixedSurjection :
    (product preNineteen secondTranspose).map (fun x => x % (2^19)) = identityRows 19 := by
  decide +kernel
theorem twoProjections :
    product classes first = [0,0] ∧ product classes secondTranspose = [0,0] := by
  decide +kernel

/-- Expansion along the last row of the logarithm matrix, with
    direction (x,1,1,x), in the prescribed order of embeddings. -/
def minor3 (a b c d e f g h i : Int) : Int :=
  a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

def logDet (x : Int) : Int :=
  -x * minor3 20 67 30 50 97 43 43 98 1 +
       minor3 16 67 30 57 97 43 61 98 1 -
       minor3 16 20 30 57 50 43 61 43 1 +
   x * minor3 16 20 67 57 50 97 61 43 98

theorem both_disks : logDet 1 % 103 = 63 ∧ logDet 102 % 103 = 14 := by
  decide +kernel

/-- Conversion of one Hilbert-symbol count to its sign. -/
theorem one_pair : ((-1 : Int)^23 * (-1)^0 * 1) = -1 := by decide +kernel

/-- Dimension count, conditional on the descent inequalities and a nonzero
    alternating form on the residual right kernel. -/
theorem rank_three (r l h t m u v : Nat) (known : 3 ≤ r) (mw : r + 2 = l + h)
    (firstRank : 8 ≤ t) (mixedRank : 19 ≤ m) (left : u + m = 21)
    (right : v + m + t = 32) (sub : l ≤ u) (last : h + 2 ≤ v) : r = 3 := by omega

theorem no_extension (r : Nat) (h : r = 3) (Ext : Prop)
    (criterion : Ext → 4 ≤ r) : ¬ Ext := by
  intro candidate
  have := criterion candidate
  omega

#print axioms sizes
#print axioms firstSurjection
#print axioms inFirstKernel
#print axioms mixedSurjection
#print axioms twoProjections
#print axioms both_disks
#print axioms one_pair
#print axioms rank_three
#print axioms no_extension
end Orbit13
