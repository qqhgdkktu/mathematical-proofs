import Std

/- S0045 at p=137. The list T comes from the two auxiliary reductions.
   C encodes -5/2, -1, 0, 3, 7/2 modulo 137. The arithmetic geometry
   furnishing those lists and the three coefficients remains external. -/
namespace Septuple.S0045
def T : List Nat := [0,19,46,47,50,93,98,109,115,116,119,131]
def C : List Nat := [66,136,0,3,72]
def pairs := T.flatMap fun t => C.map fun c => (t,c)
def test (a : Nat × Nat) : Bool :=
  (30*a.1 + 42*a.1*a.1 + 119*a.2) % 137 == 0

theorem fermatQuotient : (3^136 + 137*119) % (137*137) = 1 := by decide
theorem curvature : (130 + 137 - 88) % 137 = 42 ∧
                    (116 + 137 - 86) % 137 = 30 := by decide

set_option maxRecDepth 8192 in
theorem survivingPairs : pairs.filter test = [(0, 0)] := by
  decide

theorem quadraticDigit (t c : Nat) (ht : t ∈ T) (hc : c ∈ C)
    (h : (30*t + 42*t*t + 119*c) % 137 = 0) : t = 0 ∧ c = 0 := by
  have hm : (t,c) ∈ pairs.filter test :=
    List.mem_filter.mpr ⟨List.mem_flatMap.mpr ⟨t,ht,List.mem_map.mpr ⟨c,hc,rfl⟩⟩, by simp [test,h]⟩
  rw [survivingPairs] at hm
  simpa using hm

#print axioms fermatQuotient
#print axioms curvature
#print axioms survivingPairs
#print axioms quadraticDigit
#check quadraticDigit
end Septuple.S0045
