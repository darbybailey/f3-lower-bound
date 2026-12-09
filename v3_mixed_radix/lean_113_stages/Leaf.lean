import Counts
import Windows
namespace Erdos169F3
def leafBound (cnts : List ℕ) (baseT maxT r a minB maxB vp ep : ℕ) : ℕ :=
  if ep ≤ r then
    let cnt := cnts.getD (r - ep) 0
    if cnt = 0 then 0
    else
      let upper := min (baseT * vp + maxT) maxB
      (SCALE * cnt) / (a + upper - minB)
  else 0
def prefixLowerAux (cnts : List ℕ) (baseT maxT r a minB maxB : ℕ) :
    Spec → ℕ → ℕ → ℕ → ℕ
  | [], _, vp, ep => leafBound cnts baseT maxT r a minB maxB vp ep
  | (p, c) :: rest, mult, vp, ep =>
    (List.range p).foldl (fun acc d =>
      acc + prefixLowerAux cnts baseT maxT r a minB maxB rest
        (mult * (2 * p - 1)) (vp + mult * d) (ep + Tnat c d)) 0
def prefixLower (S_tail S_pref : Spec) (r a minB maxB : ℕ) : ℕ :=
  prefixLowerAux (dpCount S_tail) (baseProd S_tail) (maxBox S_tail) r a minB maxB S_pref 1 0 0
def WindowSpec.lower (w : WindowSpec) := prefixLower w.sTail w.sPref w.r w.a w.minB w.maxB
lemma foldl_add_list_range (n : ℕ) (f : ℕ → ℕ) (init : ℕ) :
    (List.range n).foldl (fun acc d => acc + f d) init = init + ∑ d ∈ Finset.range n, f d := by
  induction n generalizing init with
  | zero => simp
  | succ n ih =>
    rw [List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil, ih,
        Finset.sum_range_succ, Nat.add_assoc]
lemma prefixLowerAux_eq_sum (cnts : List ℕ) (baseT maxT r a minB maxB : ℕ)
    (S_pref : Spec) (mult vp ep : ℕ) :
    prefixLowerAux cnts baseT maxT r a minB maxB S_pref mult vp ep =
      ∑ dp ∈ validLists S_pref,
        leafBound cnts baseT maxT r a minB maxB (vp + mult * eval S_pref dp) (ep + energy S_pref dp) := by
  induction S_pref generalizing mult vp ep with
  | nil => simp [prefixLowerAux, validLists, eval, energy]
  | cons entry rest ih =>
    rcases entry with ⟨p, c⟩
    simp only [prefixLowerAux, foldl_add_list_range, zero_add, validLists]
    rw [Finset.sum_biUnion]
    · apply Finset.sum_congr rfl
      intro d _
      rw [ih, Finset.sum_image (fun _ _ _ _ h => (List.cons.inj h).2)]
      apply Finset.sum_congr rfl
      intro dp _
      have hv : vp + mult * d + mult * (2 * p - 1) * eval rest dp =
          vp + mult * (d + (2 * p - 1) * eval rest dp) := by ring
      have he : ep + Tnat c d + energy rest dp = ep + (Tnat c d + energy rest dp) := by ring
      simp only [eval, energy, hv, he]
    · intro d₁ _ d₂ _ hne
      apply Finset.disjoint_left.mpr
      intro l hl₁ hl₂
      obtain ⟨_, _, rfl⟩ := Finset.mem_image.mp hl₁
      obtain ⟨_, _, heq⟩ := Finset.mem_image.mp hl₂
      exact hne (List.cons.inj heq).1.symm
end Erdos169F3
