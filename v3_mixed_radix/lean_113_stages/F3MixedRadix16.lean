import WitnessMass
import CertifiedTotal
namespace Erdos169F3
theorem f3_113stage_exact_floor :
    (300859489450096930894 : ℝ) / 10^20 ≤ ∑ n ∈ assembled witness16, (n : ℝ)⁻¹ := by
  have h := total_mass_le
  rw [← totalLower_eq_sum, exact_total] at h
  convert h using 1 <;> norm_num [SCALE]
theorem f3_113stage_witness :
    (∀ n ∈ assembled witness16, 0 < n) ∧
    (¬∃ a d : ℕ, 0 < d ∧ ∀ t < 3, a + t*d ∈ (assembled witness16 : Set ℕ)) ∧
    ((30085948945 : ℝ) / 10^10) ≤ ∑ n ∈ assembled witness16, (n : ℝ)⁻¹ := by
  refine ⟨assembled_pos all_dp_ok, witness_geometry, ?_⟩
  exact le_trans (by norm_num) f3_113stage_exact_floor
#print axioms f3_113stage_witness
end Erdos169F3
