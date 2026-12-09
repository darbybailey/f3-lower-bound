import OMAStatements.S_erdos_169
open Finset OMA.S_erdos_169
namespace F3Review

private theorem sum_weights_le {s : Finset ℕ} {k : ℕ}
    (h : (∀ n ∈ s, 0 < n) ∧ ¬HasAP (↑s) k) :
    ENNReal.ofReal (∑ n ∈ s, (n : ℝ)⁻¹) ≤ f k := by
  classical
  calc ENNReal.ofReal (∑ n ∈ s, (n : ℝ)⁻¹)
      = ∑ n ∈ s, ENNReal.ofReal ((n : ℝ)⁻¹) := by
          apply ENNReal.ofReal_sum_of_nonneg
          intro i _
          positivity
    _ = ∑ n ∈ s, (1 : ENNReal) / (n : ℕ) := by
          apply sum_congr rfl
          intro n hn
          rw [ENNReal.ofReal_inv_of_pos (by exact_mod_cast h.1 n hn),
              ENNReal.ofReal_natCast, one_div]
    _ = ∑' n : (↑s : Set ℕ), (1 : ENNReal) / (n : ℕ) := by
          simp [tsum_fintype]
          exact (Finset.sum_attach s (fun x : ℕ => ((x : ENNReal)⁻¹))).symm
    _ ≤ f k := le_iSup_of_le (↑s : Set ℕ) (le_iSup_of_le h le_rfl)

/-- The board conclusion follows from a verified finite witness. -/
theorem f3_from_witness (s : Finset ℕ)
    (hpos : ∀ n ∈ s, 0 < n)
    (hap : ¬HasAP (↑s) 3)
    (hsum : (30085455488 : ℝ) / 10^10 ≤ ∑ n ∈ s, (n : ℝ)⁻¹) :
    ENNReal.ofReal ((30085455488 : ℝ) / 10^10) ≤ OMA.S_erdos_169.f 3 := by
  exact (ENNReal.ofReal_le_ofReal hsum).trans (sum_weights_le ⟨hpos, hap⟩)

theorem lower_from_admissible {s : Finset ℕ} {x : ℝ} (hd : (∀ n ∈ s, 0 < n) ∧ ¬HasAP (↑s) 3) (hs : x ≤ ∑ n ∈ s, (n : ℝ)⁻¹) : ENNReal.ofReal x ≤ f 3 :=
  (ENNReal.ofReal_le_ofReal hs).trans (sum_weights_le hd)

#print axioms f3_from_witness
end F3Review
