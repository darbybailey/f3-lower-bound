import SeedSplit
namespace Erdos169F3
def fastSeed : ℕ → ℕ → ℕ → ℕ
  | 0, _, v => SCALE / (1 + min v 21523360)
  | k+1, m, v => fastSeed k (m*3) v + fastSeed k (m*3) (v+m)
theorem seed_fast_eq (k m v : ℕ) : seedAux k m v = fastSeed k m v := by
  induction k generalizing m v with
  | zero => simp [seedAux, prefixLowerAux, leafBound, fastSeed]
  | succ k ih => rw [seed_step, fastSeed, ih, ih]
end Erdos169F3
