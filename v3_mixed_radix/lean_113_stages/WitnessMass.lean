import Harmonic
import Table
namespace Erdos169F3
theorem total_mass_le :
    ((∑ i ∈ Finset.range witness16.length, (witness16.getD i defaultWin).lower : ℕ) : ℝ) / SCALE ≤
      ∑ n ∈ assembled witness16, (n : ℝ)⁻¹ := by
  rw [Nat.cast_sum, Finset.sum_div, assembled, Finset.sum_biUnion (assembled_disjoint all_dp_ok witness16_strict)]
  apply Finset.sum_le_sum
  intro i hi
  obtain ⟨ha, hb⟩ := WindowSpec.bounds_of_checkDP (all_dp_ok i (Finset.mem_range.mp hi))
  exact prefixLower_le_sum_inv _ _ _ _ _ _ ha hb
#print axioms total_mass_le
end Erdos169F3
