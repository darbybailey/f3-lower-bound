import Partition
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
namespace Erdos169F3
private lemma nat_div_scale_le_sum_inv {s : Finset ℕ} {U : ℕ}
    (hU : 0 < U) (hpos : ∀ n ∈ s, 0 < n) (hle : ∀ n ∈ s, n ≤ U) :
    (((SCALE * s.card) / U : ℕ) : ℝ) / (SCALE : ℝ) ≤ ∑ n ∈ s, (n : ℝ)⁻¹ := by
  have hSpos : (0 : ℝ) < SCALE := by norm_num [SCALE]
  have hUpos : (0 : ℝ) < U := by exact_mod_cast hU
  have hdiv : (((SCALE * s.card) / U : ℕ) : ℝ) * (U : ℝ) ≤ (SCALE : ℝ) * (s.card : ℝ) := by
    exact_mod_cast Nat.div_mul_le_self (SCALE * s.card) U
  have h1 : (((SCALE * s.card) / U : ℕ) : ℝ) / (SCALE : ℝ) ≤ (s.card : ℝ) / (U : ℝ) := by
    rw [div_le_div_iff₀ hSpos hUpos]; simpa only [mul_comm (s.card : ℝ)] using hdiv
  have h2 : (s.card : ℝ) / (U : ℝ) ≤ ∑ n ∈ s, (n : ℝ)⁻¹ := by
    calc
      _ = ∑ _n ∈ s, (U : ℝ)⁻¹ := by simp [div_eq_mul_inv]
      _ ≤ _ := by
        apply Finset.sum_le_sum
        intro n hn
        exact inv_anti₀ (by exact_mod_cast hpos n hn) (by exact_mod_cast hle n hn)
  exact h1.trans h2

private lemma leaf_le {t p : Spec} {r a l u : ℕ} {dp : List ℕ}
    (ha : 0 < a) (hb : ∀ x ∈ blockFinset (t++p) r, l ≤ x ∧ x ≤ u)
    (hp : dp ∈ validLists p) :
    ((leafBound (dpCount t) (baseProd t) (maxBox t) r a l u (eval p dp) (energy p dp) : ℕ) : ℝ) / SCALE ≤
    ∑ n ∈ fiber t p r a l dp, (n : ℝ)⁻¹ := by
  by_cases he : energy p dp ≤ r
  case neg => simp [leafBound, fiber, he]
  let s := blockFinset t (r-energy p dp)
  let vp := baseProd t * eval p dp
  let U := a + min (vp + maxBox t) u - l
  have bounds (x : ℕ) (hx : x ∈ s) : l ≤ x+vp ∧ x+vp ≤ u := hb _ (join_mem hp he hx)
  have card : (fiber t p r a l dp).card = (dpCount t).getD (r-energy p dp) 0 := by
    rw [fiber, if_pos he, Finset.card_image_of_injOn, card_blockFinset]
    intro x hx y hy hxy
    have bx := (bounds x hx).1
    have by' := (bounds y hy).1
    change a+(x+vp-l) = a+(y+vp-l) at hxy
    omega
  by_cases hzero : (dpCount t).getD (r-energy p dp) 0 = 0
  · simp only [leafBound, if_pos he, if_pos hzero, Nat.cast_zero, zero_div]
    exact Finset.sum_nonneg (fun _ _ => by positivity)
  simp only [leafBound, if_pos he, if_neg hzero]
  rw [← card]
  have limits : ∀ n ∈ fiber t p r a l dp, 0 < n ∧ n ≤ U := by
    intro n hn
    rw [fiber, if_pos he] at hn
    obtain ⟨x,hx,rfl⟩ := Finset.mem_image.mp hn
    have ⟨bx,bx'⟩ := bounds x hx
    obtain ⟨ds, hm, rfl⟩ := Finset.mem_image.mp hx
    have ht := eval_le_maxBox (Finset.mem_filter.mp hm).1
    change 0 < a + (eval t ds + vp - l) ∧ a + (eval t ds + vp - l) ≤ a + min (vp+maxBox t) u - l
    omega
  obtain ⟨n, hn⟩ := Finset.card_pos.mp (show 0 < (fiber t p r a l dp).card by omega)
  exact nat_div_scale_le_sum_inv (lt_of_lt_of_le (limits n hn).1 (limits n hn).2)
    (fun n hn => (limits n hn).1) (fun n hn => (limits n hn).2)

theorem prefixLower_le_sum_inv (t p : Spec) (r a l u : ℕ) (ha : 0 < a)
    (hb : ∀ x ∈ blockFinset (t++p) r, l ≤ x ∧ x ≤ u) :
    (prefixLower t p r a l u : ℝ) / SCALE ≤ ∑ n ∈ shiftedBlock (t++p) r a l, (n : ℝ)⁻¹ := by
  rw [prefixLower, prefixLowerAux_eq_sum, Nat.cast_sum, Finset.sum_div, partition,
    Finset.sum_biUnion (fiber_disjoint (fun x hx => (hb x hx).1))]
  simp only [zero_add, one_mul]
  exact Finset.sum_le_sum (fun dp hp => leaf_le ha hb hp)
#print axioms prefixLower_le_sum_inv
end Erdos169F3
