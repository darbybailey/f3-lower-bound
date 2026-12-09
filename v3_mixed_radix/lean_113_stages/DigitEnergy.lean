import Mathlib.Algebra.Ring.Parity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Union

namespace Erdos169F3

abbrev Spec := List (ℕ × ℕ)

def SCALE : ℕ := 100000000000000000000
def TARGET : ℕ := 300854554880000000000

def Tnat (c d : ℕ) : ℕ :=
  if c ≤ d then (d - c) * (d - c - 1) / 2
  else (c - d) * (c - d + 1) / 2

private lemma two_mul_div_two_mul_succ (n : ℕ) :
    2 * (n * (n + 1) / 2) = n * (n + 1) := by
  rcases Nat.even_or_odd n with ⟨k, rfl⟩ | ⟨k, rfl⟩
  · have h : (k + k) * (k + k + 1) = 2 * (k * (2 * k + 1)) := by ring
    rw [h, Nat.mul_div_cancel_left _ (by decide : 0 < 2)]
  · have h : (2 * k + 1) * (2 * k + 1 + 1) = 2 * ((2 * k + 1) * (k + 1)) := by ring
    rw [h, Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

lemma two_mul_Tnat (c d : ℕ) :
    2 * (Tnat c d : ℤ) = ((d : ℤ) - c) * ((d : ℤ) - c - 1) := by
  by_cases h : c ≤ d
  · simp only [Tnat, if_pos h]
    by_cases heq : d = c
    · subst heq; simp
    · let m := d - c - 1
      have hdm : d - c = m + 1 := by omega
      have hprod : (d - c) * (d - c - 1) = m * (m + 1) := by
        change (d - c) * m = m * (m + 1)
        exact (congrArg (fun t : ℕ => t * m) hdm).trans (Nat.mul_comm _ _)
      have h2 := two_mul_div_two_mul_succ m
      rw [hprod]
      have h2Z : 2 * ((m * (m + 1) / 2 : ℕ) : ℤ) = (m : ℤ) * ((m : ℤ) + 1) := by
        exact_mod_cast h2
      have hdZ : (d : ℤ) = (c : ℤ) + (m : ℤ) + 1 := by omega
      rw [h2Z, hdZ]; ring
  · simp only [Tnat, if_neg h]
    let m := c - d
    have h2Z : 2 * ((m * (m + 1) / 2 : ℕ) : ℤ) = (m : ℤ) * ((m : ℤ) + 1) := by
      exact_mod_cast two_mul_div_two_mul_succ m
    have hcZ : (c : ℤ) = (d : ℤ) + (m : ℤ) := by omega
    rw [h2Z, hcZ]; ring

lemma Tnat_convex (c x y z : ℕ) (h : x + z = 2 * y) :
    4 * ((Tnat c x : ℤ) + (Tnat c z : ℤ) - 2 * (Tnat c y : ℤ)) = ((x : ℤ) - (z : ℤ)) ^ 2 := by
  have hx := two_mul_Tnat c x
  have hy := two_mul_Tnat c y
  have hz := two_mul_Tnat c z
  have hZ : (x : ℤ) + (z : ℤ) = 2 * (y : ℤ) := by exact_mod_cast h
  linear_combination 2 * hx + 2 * hz - 4 * hy +
    ((x : ℤ) + z + 2 * y - 2 * (2 * (c : ℤ) + 1)) * hZ

#print axioms Tnat_convex

end Erdos169F3
