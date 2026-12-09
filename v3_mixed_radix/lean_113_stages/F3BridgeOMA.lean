import F3MixedRadix16
import F3BridgeFromWitness

open Erdos169F3
theorem erdos_169_f3_ge_30085948945 :
    ENNReal.ofReal ((30085948945 : ℝ) / 10^10) ≤ OMA.S_erdos_169.f 3 := by
  obtain ⟨hpos, hap, hsum⟩ := f3_113stage_witness
  exact F3Review.lower_from_admissible ⟨hpos, hap⟩ hsum

theorem erdos_169_f3_113stage_exact_floor :
    ENNReal.ofReal ((300859489450096930894 : ℝ) / 10^20) ≤ OMA.S_erdos_169.f 3 := by
  exact F3Review.lower_from_admissible ⟨assembled_pos all_dp_ok, witness_geometry⟩ f3_113stage_exact_floor

#print axioms erdos_169_f3_ge_30085948945
#print axioms erdos_169_f3_113stage_exact_floor
