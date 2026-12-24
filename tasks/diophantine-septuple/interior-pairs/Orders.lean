import Std
/- Enumerate all choices of zero, base and pair in a linearly ordered
   set of size eight. The interpretation of the masks is proved on paper. -/
namespace Orders
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

def choose : Nat → List Nat → List (List Nat)
  | 0, _ => [[]]
  | _+1, [] => []
  | n+1, a :: l => ((choose n l).map (a :: ·)) ++ choose (n+1) l

def low (base : List Nat) (i : Nat) : Nat := (base.filter (· < i)).length

def record (base pair rest : List Nat) : Nat × Nat × Nat :=
  let interior := pair.all fun i => low base i > 0 && low base i < 4
  let outside := rest.filter (fun v => !pair.contains v)
  let oddCount := (outside.filter fun i => low base i % 2 == 1).length
  let separated := (outside.map (low base)).eraseDups.length == 2
  if !interior then (0,0,0)
  else (1,if oddCount > 0 || separated then 1 else 0,if oddCount == 2 then 1 else 0)

def marks (z : Nat) :=
  let l := (List.range 8).erase z
  (choose 3 l).flatMap fun t =>
    let rest := l.filter fun i => !t.contains i
    (choose 2 rest).map fun pair => record (z :: t) pair rest

def counts (z : Nat) : Nat × Nat × Nat × Nat :=
  (marks z).foldl (fun (n,a,b,c) (x,y,w) => (n+1,a+x,b+y,c+w)) (0,0,0,0)

theorem zero : counts 0 = (210,126,105,45) := by decide
theorem one : counts 1 = (210,81,68,10) := by decide
theorem two : counts 2 = (210,66,53,16) := by decide
theorem three : counts 3 = (210,63,56,19) := by decide
#print axioms zero
#print axioms one
#print axioms two
#print axioms three
end Orders
