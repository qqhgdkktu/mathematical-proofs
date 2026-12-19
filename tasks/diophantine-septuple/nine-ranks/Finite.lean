import Std
/- Finite arithmetic implications. No assertion here of a local descent,
   an isogeny argument, or an arithmetic rank calculation. -/
namespace NineRanks

set_option maxHeartbeats 32000000
set_option maxRecDepth 8192

theorem tateResidue (n : Int)
    (test : (1 + 103 * (57 + 41 * n)) % (103^2) = 1) :
    (1+4*n) % 412 = 317 ∧ (1+4*n) % 206 = 111 := by
  omega

theorem discriminants :
    (4*61-2^2 = 15*4^2) ∧ (4*61-10^2 = 12^2) ∧
    (4*61-6^2 = 13*4^2) ∧ (4*8573-30^2 = 2087*4^2) ∧
    (4*8573-90^2 = 1637*4^2) := by decide +kernel

theorem kernelType (a b : Nat) (size : 2*a+b=8) (killedByTwo : a+b=6) :
    a = 2 ∧ b = 4 := by omega

def bit (x : Bool) : Nat := if x then 1 else 0
def row (h : Nat) : List Nat :=
  let c := bit (h%5==1 || h%5==4)
  let d := bit (h%3!=0)
  let a := bit ([3,9,15,33,39,45].contains (h%48))
  let b := bit ([5,7].contains (h%12))
  let u := bit ([17,23,29,35,41,47].contains (h%48))
  let v := bit ([1,3].contains (h%12))
  let x := bit ([1,7,13,19,25,31].contains (h%48))
  let y := bit ([9,11].contains (h%12))
  [(a+c+d)%2,(1+b+c+d)%2,(1+b+c)%2,u,1-v,v,x,1-y,y]

def rows : List (List Nat) := (List.range 120).map fun i => row (2*i+1)
def frequencies : List Nat := [2,3,4,5].map fun k =>
  (rows.filter fun r => r.sum == k).length

theorem distribution : rows.length = 120 ∧ rows.eraseDups.length = 22 ∧
    frequencies = [12,12,42,54] := by decide +kernel

theorem leastPeriod :
    ((List.range 119).all fun i => rows != rows.rotateLeft (i+1)) = true := by
  decide +kernel

theorem atSeventeen : row 17 = [1,1,0,1,1,0,0,1,0] := by decide +kernel

theorem oneBound (s : Nat) (jump : 4 ≤ s) : 4 + s%2 ≤ s := by omega

theorem newEntryBound (n : Int)
    (ordinary : n ≠ 0 ∧ n ≠ 1 ∧ n ≠ 2 ∧ n ≠ 3)
    (sieve : n % 1329490092321532587045600 ≤ 3) :
    1329490092321532587045597 ≤ n ∨ n ≤ -1329490092321532587045597 := by
  omega

#print axioms tateResidue
#print axioms discriminants
#print axioms kernelType
#print axioms distribution
#print axioms leastPeriod
#print axioms atSeventeen
#print axioms oneBound
#print axioms newEntryBound
end NineRanks
