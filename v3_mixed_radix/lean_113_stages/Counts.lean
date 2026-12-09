import MixedBlock
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.List.GetD
namespace Erdos169F3
def addList : List ℕ → List ℕ → List ℕ
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => (x + y) :: addList xs ys
def dpStep (p c : ℕ) (prev : List ℕ) : List ℕ :=
  (List.range p).foldl (fun acc d => addList acc (List.replicate (Tnat c d) 0 ++ prev)) []
def dpCount : Spec → List ℕ
  | [] => [1]
  | (p, c) :: rest => dpStep p c (dpCount rest)
private lemma getD_addList (xs ys : List ℕ) (r : ℕ) :
    (addList xs ys).getD r 0 = xs.getD r 0 + ys.getD r 0 := by
  induction xs generalizing ys r with
  | nil => simp [addList]
  | cons x xs ih =>
    cases ys with
    | nil => simp [addList]
    | cons y ys =>
      cases r with
      | zero => simp [addList]
      | succ r => simpa [addList] using ih ys r
private lemma getD_shiftList (k : ℕ) (xs : List ℕ) (r : ℕ) :
    (List.replicate k 0 ++ xs).getD r 0 = if k ≤ r then xs.getD (r - k) 0 else 0 := by
  induction k generalizing r with
  | zero => simp
  | succ k ih =>
    cases r with
    | zero => simp [List.replicate_succ]
    | succ r =>
      rw [List.replicate_succ, List.cons_append, List.getD_cons_succ, ih r]
      by_cases h : k ≤ r
      · rw [if_pos h, if_pos (by omega), show r + 1 - (k + 1) = r - k by omega]
      · rw [if_neg h, if_neg (by omega)]
private lemma getD_dpStep_aux (c : ℕ) (prev : List ℕ) (n r : ℕ) (init : List ℕ) :
    ((List.range n).foldl (fun acc d => addList acc (List.replicate (Tnat c d) 0 ++ prev)) init).getD r 0 =
      init.getD r 0 + ∑ d ∈ Finset.range n, if Tnat c d ≤ r then prev.getD (r - Tnat c d) 0 else 0 := by
  induction n generalizing init with
  | zero => simp
  | succ n ih =>
    rw [List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil,
        getD_addList, getD_shiftList, ih, Finset.sum_range_succ, Nat.add_assoc]

theorem card_blockFinset (S : Spec) (r : ℕ) :
    (blockFinset S r).card = (dpCount S).getD r 0 := by
  have hcard : (blockFinset S r).card = (blockLists S r).card := by
    apply Finset.card_image_of_injOn
    intro x hx y hy hxy
    exact eval_injOn_validLists S (Finset.mem_filter.mp hx).1 (Finset.mem_filter.mp hy).1 hxy
  rw [hcard]
  clear hcard
  induction S generalizing r with
  | nil =>
    cases r with
    | zero => simp [blockLists, validLists, energy, dpCount]
    | succ r => simp [blockLists, validLists, energy, dpCount]
  | cons entry rest ih =>
    rcases entry with ⟨p, c⟩
    have hpart : blockLists ((p, c) :: rest) r =
        (Finset.range p).biUnion fun d =>
          if Tnat c d ≤ r then (blockLists rest (r - Tnat c d)).image (fun ds => d :: ds) else ∅ := by
      ext l
      simp only [blockLists, Finset.mem_filter, mem_validLists_cons, Finset.mem_biUnion,
        Finset.mem_range]
      constructor
      · rintro ⟨⟨d, hd, ds, hds, rfl⟩, he⟩
        simp only [energy] at he
        refine ⟨d, hd, ?_⟩
        rw [if_pos (by omega)]
        exact Finset.mem_image.mpr ⟨ds, Finset.mem_filter.mpr ⟨hds, by omega⟩, rfl⟩
      · rintro ⟨d, hd, hl⟩
        split_ifs at hl with hle
        · obtain ⟨ds, hm, rfl⟩ := Finset.mem_image.mp hl
          obtain ⟨hds, he⟩ := Finset.mem_filter.mp hm
          exact ⟨⟨d, hd, ds, hds, rfl⟩, by simp only [energy]; omega⟩
        · simp at hl
    rw [hpart, Finset.card_biUnion]
    · simp only [dpCount, dpStep, getD_dpStep_aux, List.getD_nil, zero_add]
      apply Finset.sum_congr rfl
      intro d _
      split_ifs with hle
      · rw [Finset.card_image_of_injective _ (fun _ _ h => (List.cons.inj h).2), ih]
      · simp
    · intro d₁ _ d₂ _ hne
      apply Finset.disjoint_left.mpr
      intro l hl₁ hl₂
      dsimp only at hl₁ hl₂
      split_ifs at hl₁ <;> split_ifs at hl₂
      · obtain ⟨_, _, rfl⟩ := Finset.mem_image.mp hl₁
        obtain ⟨_, _, heq⟩ := Finset.mem_image.mp hl₂
        exact hne (List.cons.inj heq).1.symm
      · simp at hl₂
      · simp at hl₁
      · simp at hl₁
#print axioms card_blockFinset
end Erdos169F3
