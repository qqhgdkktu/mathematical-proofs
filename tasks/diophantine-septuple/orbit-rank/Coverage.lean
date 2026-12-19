import Std
/- Finite arithmetic for the orbit rank conditions. Input polynomials are
   normalized to be monic. Each pair of complementary labels gives the
   same rows. The geometry and the derivation of the inputs are external. -/
namespace OrbitRank
set_option maxHeartbeats 24000000
set_option maxRecDepth 8192
structure Test where
  label : Nat
  b : Nat
  a3 : Nat
  a2 : Nat
  a1 : Nat
  a0 : Nat
  roots : List Nat

structure Cubic where
  label : Nat
  h : Nat
  p : Nat
  period : Nat
  a : Nat
  b : Nat
  c : Nat

def primary : List Test := [
  ⟨0, 1, 1, 89, 2, 64, [21]⟩,
  ⟨0, 5, 1, 82, 44, 23, []⟩,
  ⟨1, 1, 0, 0, 0, 1, []⟩,
  ⟨1, 5, 1, 40, 23, 48, []⟩,
  ⟨2, 1, 0, 1, 65, 55, [9, 29]⟩,
  ⟨2, 5, 1, 84, 27, 73, [61, 64, 100]⟩,
  ⟨3, 1, 1, 26, 93, 17, [16]⟩,
  ⟨3, 5, 1, 88, 39, 83, []⟩,
  ⟨4, 1, 0, 1, 3, 21, [25, 75]⟩,
  ⟨4, 5, 1, 36, 79, 73, [9]⟩,
  ⟨5, 1, 0, 1, 66, 33, [18, 19]⟩,
  ⟨5, 5, 1, 48, 44, 87, [7]⟩,
  ⟨6, 1, 1, 32, 102, 88, [16, 61, 97]⟩,
  ⟨6, 5, 1, 17, 84, 15, [24]⟩,
  ⟨7, 1, 0, 1, 47, 74, [63, 96]⟩,
  ⟨7, 5, 1, 94, 30, 39, [9]⟩,
  ⟨8, 1, 0, 1, 16, 39, [90, 100]⟩,
  ⟨8, 5, 1, 27, 82, 29, [2]⟩]

def extra : List Cubic := [
  ⟨0, 169, 3797, 412, 2580, 684, 307⟩,
  ⟨2, 73, 74419, 824, 11140, 42165, 39129⟩,
  ⟨2, 233, 74419, 824, 21065, 8575, 127⟩,
  ⟨2, 493, 3797, 412, 2737, 1589, 3784⟩,
  ⟨2, 517, 74419, 824, 5059, 69245, 71834⟩,
  ⟨2, 805, 74419, 824, 60182, 14149, 47398⟩,
  ⟨3, 129, 3797, 412, 588, 748, 2427⟩,
  ⟨4, 77, 2467, 1236, 1911, 248, 1352⟩,
  ⟨4, 201, 74419, 824, 27462, 250, 32709⟩,
  ⟨4, 601, 74419, 824, 36758, 73473, 41960⟩,
  ⟨4, 901, 48079, 1236, 40477, 25837, 38267⟩,
  ⟨4, 1725, 18713, 1236, 6718, 11478, 17155⟩,
  ⟨5, 61, 8573, 412, 2167, 7774, 5665⟩,
  ⟨5, 145, 7487, 2472, 683, 1778, 2779⟩,
  ⟨5, 153, 74419, 824, 67372, 51951, 48137⟩,
  ⟨5, 969, 2467, 1236, 2235, 1643, 308⟩,
  ⟨5, 1793, 18713, 1236, 10223, 11539, 4482⟩,
  ⟨6, 129, 8573, 412, 2418, 3148, 5496⟩,
  ⟨6, 197, 1945319, 412, 719608, 1462989, 1663502⟩,
  ⟨6, 489, 3797, 412, 1618, 622, 3504⟩,
  ⟨6, 777, 1945319, 412, 735562, 188497, 511338⟩,
  ⟨7, 77, 74419, 824, 16912, 14180, 24963⟩,
  ⟨7, 505, 3797, 412, 3661, 1634, 2522⟩,
  ⟨7, 769, 74419, 824, 43427, 23675, 66518⟩,
  ⟨8, 21, 2467, 1236, 364, 721, 2062⟩,
  ⟨8, 721, 74419, 824, 58992, 52147, 9845⟩,
  ⟨8, 801, 2467, 1236, 1446, 2324, 1893⟩,
  ⟨8, 845, 2467, 1236, 642, 597, 1138⟩,
  ⟨8, 1625, 18713, 1236, 16918, 10883, 5655⟩,
  ⟨8, 1669, 101747, 2472, 67213, 3523, 60481⟩,
  ⟨8, 2449, 2467, 1236, 2424, 1414, 1677⟩]

def Test.check (t : Test) : Bool :=
  ((List.range 103).filter fun n =>
    (((t.a3*n + t.a2)*n + t.a1)*n + t.a0) % 103 == 0) == t.roots

def Test.covered (t : Test) : Bool :=
  t.roots.all fun n => [0,1,2].all fun u =>
    extra.any fun g => g.label == t.label && 2472 % g.period == 0 &&
      (t.b + 8*n + 824*u) % g.period == g.h % g.period

theorem primaryZeros : primary.all Test.check = true := by decide +kernel
theorem allLifts : primary.all Test.covered = true := by decide +kernel

structure Vec where
  x : Nat
  y : Nat
  z : Nat

/-- Multiply two representatives in the basis 1, X, X² modulo
    X³ + a X² + b X + c, reducing the X⁴ term first. -/
def mul (f : Cubic) (u v : Vec) : Vec :=
  let p := f.p
  let k := u.z*v.z % p
  let m := (u.y*v.z + u.z*v.y + k*(p-f.a)) % p
  ⟨(u.x*v.x + m*(p-f.c)) % p,
   (u.x*v.y + u.y*v.x + k*(p-f.c) + m*(p-f.b)) % p,
   (u.x*v.z + u.y*v.y + u.z*v.x + k*(p-f.b) + m*(p-f.a)) % p⟩

def X : Vec := ⟨0,1,0⟩
def xp (f : Cubic) (n : Nat) : Nat → Vec
  | 0 => ⟨1,0,0⟩
  | i+1 =>
    if n == 0 then ⟨1,0,0⟩ else
    let a := xp f (n/2) i
    let b := mul f a a
    if n%2 == 0 then b else mul f b X

def Cubic.check (f : Cubic) : Bool :=
  let p := f.p
  let v := xp f p 22
  let u : Vec := ⟨v.x,(v.y+p-1)%p,v.z⟩
  let w := mul f X u
  let r := mul f X w
  let d := u.x*w.y*r.z + u.y*w.z*r.x + u.z*w.x*r.y
  let e := u.z*w.y*r.x + u.y*w.x*r.z + u.x*w.z*r.y
  p < 2^22 && f.a < p && f.b < p && f.c < p && d%p != e%p

/-- Multiplication by X^p-X has nonzero determinant for each supplied cubic. -/
theorem extraDeterminants : extra.all Cubic.check = true := by decide +kernel

theorem dimensions : primary.length = 18 ∧ extra.length = 31 ∧
  (primary.map (fun t => t.roots.length)).sum = 23 := by decide +kernel

#print axioms primaryZeros
#print axioms allLifts
#print axioms extraDeterminants
#print axioms dimensions
end OrbitRank
