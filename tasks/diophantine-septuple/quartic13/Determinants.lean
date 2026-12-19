import Std
/- The two input matrices are transposes of logarithm columns in the paper.
   This checks their determinants for all residues. No p-adic theory is assumed. -/
namespace Quartic
set_option maxHeartbeats 4000000
set_option maxRecDepth 8192

structure Row where
  a : Int
  b : Int
  c : Int
  d : Int

def minor (a b c d e f g h i : Int) : Int :=
  a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

def det (x y z w : Row) : Int :=
    x.a * minor y.b y.c y.d z.b z.c z.d w.b w.c w.d
  - x.b * minor y.a y.c y.d z.a z.c z.d w.a w.c w.d
  + x.c * minor y.a y.b y.d z.a z.b z.d w.a w.b w.d
  - x.d * minor y.a y.b y.c z.a z.b z.c w.a w.b w.c

def first (n : Int) : Int :=
  det ⟨79+n, 5+4*n, 28+44*n, 74+50*n⟩
      ⟨24+37*n, 10+37*n, 54+43*n, 82+21*n⟩
      ⟨1,1,1,1⟩ ⟨45,21,69,45⟩

def second (n : Int) : Int :=
  det ⟨28+n,7+4*n,50+44*n,99+50*n⟩
      ⟨38+21*n,86+79*n,43+39*n,6+70*n⟩
      ⟨94+37*n,23+66*n,79+60*n,41+21*n⟩
      ⟨1,1,1,1⟩

def poly (n : Int) : Int := 5+26*n+90*n*n+28*n*n*n

theorem confluent : ∀ i : Fin 103, first i.val % 103 = 70 := by decide +kernel
theorem ordinary : ∀ i : Fin 103, second i.val % 103 = poly i.val % 103 := by decide +kernel
theorem noRoot : ∀ i : Fin 103, poly i.val % 103 ≠ 0 := by decide +kernel

#print axioms confluent
#print axioms ordinary
#print axioms noRoot
end Quartic
