import Leaf
namespace Erdos169F3
def seedAux (k mult v : ℕ) : ℕ :=
  prefixLowerAux [1] 1 0 0 1 0 21523360 (List.replicate k (2,0)) mult v 0
lemma seed_step (k mult v : ℕ) :
    seedAux (k+1) mult v = seedAux k (mult*3) v + seedAux k (mult*3) (v+mult) := by
  simp [seedAux, List.replicate_succ, prefixLowerAux, List.range_succ, Tnat]
end Erdos169F3
