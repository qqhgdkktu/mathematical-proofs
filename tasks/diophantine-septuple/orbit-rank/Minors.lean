import Std
/- Witnesses for the rank lower bounds on six evaluation matrices.
   Bit 0 indexes the first column. Extraction of the minors is external. -/
namespace OrbitRank
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def minors : List (Nat × List Nat × List Nat) := [
  (8, [138, 137, 209, 73, 245, 237, 242, 207], [228, 231, 83, 218, 234, 71, 54, 60]), -- 01
  (13, [676, 3733, 1685, 3709, 7041, 8113, 5681, 1243, 4518, 6339, 6554, 5481, 1739], [53, 143, 6005, 5162, 7925, 6316, 3361, 429, 459, 3701, 1641, 6, 3632]), -- 23
  (8, [122, 130, 18, 121, 150, 125, 92, 24], [55, 62, 40, 186, 58, 87, 232, 60]), -- 02
  (13, [5568, 6336, 1472, 1847, 5885, 7769, 7571, 6385, 2754, 5074, 3457, 3319, 2941], [5141, 378, 4038, 1882, 1343, 4520, 7769, 4118, 2162, 125, 1593, 3656, 5]), -- 13
  (14, [16327, 3483, 4507, 7111, 4097, 4823, 5674, 6883, 1422, 11086, 4981, 11340, 10438, 13127], [6186, 6673, 9860, 13430, 10698, 6536, 3229, 14397, 16260, 8655, 3674, 5734, 6202, 3667]), -- 03
  (7, [49, 81, 116, 64, 103, 30, 4], [77, 30, 64, 57, 71, 11, 8]) -- 12
]
def linear (r : Nat) : List Nat → Nat
 | [] => 0
 | x :: xs => (if r % 2 = 1 then x else 0) ^^^ linear (r / 2) xs

def inverseCheck (a : Nat × List Nat × List Nat) : Bool :=
 let (n, v, w) := a
 let ids := (List.range n).map fun i => 2^i
 n == v.length && n == w.length && (v ++ w).all (fun t => t < 2^n) &&
   (w.map fun r => linear r v) == ids

theorem sixInverses : minors.all inverseCheck = true := by decide +kernel
theorem sizes : minors.map Prod.fst = [8, 13, 8, 13, 14, 7] := by decide +kernel

theorem rankCeiling (d e r : Nat) (he : e + 13 ≤ 16 ∨ e + 7 ≤ 10)
    (hd : d + 8 ≤ 10 ∨ d + 14 ≤ 16) (iso : r + 2 = d + e) : r ≤ 3 := by
  omega

#print axioms sixInverses
#print axioms sizes
#print axioms rankCeiling
end OrbitRank
