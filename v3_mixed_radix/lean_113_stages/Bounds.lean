import MixedBlock
import Mathlib.Data.List.GetD
namespace Erdos169F3
def mergeOpt : Option (ℕ × ℕ) → Option (ℕ × ℕ) → Option (ℕ × ℕ)
  | none, b => b
  | a, none => a
  | some (lo1, hi1), some (lo2, hi2) => some (min lo1 lo2, max hi1 hi2)
@[simp] private lemma mergeOpt_none_left (b : Option (ℕ × ℕ)) : mergeOpt none b = b := rfl
@[simp] private lemma mergeOpt_none_right (a : Option (ℕ × ℕ)) : mergeOpt a none = a := by
  cases a <;> rfl
def addOptList : List (Option (ℕ × ℕ)) → List (Option (ℕ × ℕ)) → List (Option (ℕ × ℕ))
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => mergeOpt x y :: addOptList xs ys
def mapAffineOpt (d B : ℕ) : Option (ℕ × ℕ) → Option (ℕ × ℕ)
  | none => none
  | some (lo, hi) => some (d + B * lo, d + B * hi)
def dpMinMaxStep (p c : ℕ) (prev : List (Option (ℕ × ℕ))) : List (Option (ℕ × ℕ)) :=
  (List.range p).foldl (fun acc d =>
    addOptList acc (List.replicate (Tnat c d) none ++ prev.map (mapAffineOpt d (2 * p - 1)))) []
def dpMinMax : Spec → List (Option (ℕ × ℕ))
  | [] => [some (0, 0)]
  | (p, c) :: rest => dpMinMaxStep p c (dpMinMax rest)
def InOpt (x : ℕ) : Option (ℕ × ℕ) → Prop
  | none => False
  | some (lo, hi) => lo ≤ x ∧ x ≤ hi
private lemma inOpt_mergeOpt_left {x : ℕ} {a b : Option (ℕ × ℕ)} (h : InOpt x a) :
    InOpt x (mergeOpt a b) := by
  cases a with
  | none => cases h
  | some ab =>
    cases b with
    | none => exact h
    | some cd => exact ⟨le_trans (min_le_left _ _) h.1, le_trans h.2 (le_max_left _ _)⟩
private lemma inOpt_mergeOpt_right {x : ℕ} {a b : Option (ℕ × ℕ)} (h : InOpt x b) :
    InOpt x (mergeOpt a b) := by
  cases a with
  | none => exact h
  | some ab =>
    cases b with
    | none => cases h
    | some cd => exact ⟨le_trans (min_le_right _ _) h.1, le_trans h.2 (le_max_right _ _)⟩
private lemma getD_addOptList (xs ys : List (Option (ℕ × ℕ))) (r : ℕ) :
    (addOptList xs ys).getD r none = mergeOpt (xs.getD r none) (ys.getD r none) := by
  induction xs generalizing ys r with
  | nil => simp [addOptList]
  | cons x xs ih =>
    cases ys with
    | nil => simp [addOptList]
    | cons y ys =>
      cases r with
      | zero => simp [addOptList]
      | succ r => simpa [addOptList] using ih ys r
private lemma getD_shiftOptList (k : ℕ) (xs : List (Option (ℕ × ℕ))) (r : ℕ) :
    (List.replicate k none ++ xs).getD r none = if k ≤ r then xs.getD (r - k) none else none := by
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
private lemma getD_mapAffineOpt (d B : ℕ) (xs : List (Option (ℕ × ℕ))) (r : ℕ) :
    (xs.map (mapAffineOpt d B)).getD r none = mapAffineOpt d B (xs.getD r none) := by
  induction xs generalizing r with
  | nil => simp [mapAffineOpt]
  | cons x xs ih =>
    cases r with
    | zero => simp
    | succ r => simpa using ih r
private lemma inOpt_mapAffineOpt {d B x : ℕ} {o : Option (ℕ × ℕ)} (h : InOpt x o) :
    InOpt (d + B * x) (mapAffineOpt d B o) := by
  cases o with
  | none => cases h
  | some lh =>
    exact ⟨Nat.add_le_add_left (Nat.mul_le_mul_left B h.1) d,
           Nat.add_le_add_left (Nat.mul_le_mul_left B h.2) d⟩
private lemma inOpt_foldl_dpMinMax {p c n d r x : ℕ} {prev init : List (Option (ℕ × ℕ))}
    (hd : d < n) (hle : Tnat c d ≤ r)
    (hx : InOpt x (prev.getD (r - Tnat c d) none)) :
    InOpt (d + (2 * p - 1) * x)
      (((List.range n).foldl (fun acc k =>
        addOptList acc (List.replicate (Tnat c k) none ++ prev.map (mapAffineOpt k (2 * p - 1)))) init).getD r none) := by
  induction n generalizing init with
  | zero => omega
  | succ n ih =>
    rw [List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil, getD_addOptList]
    by_cases hlt : d < n
    · exact inOpt_mergeOpt_left (ih hlt)
    · have heq : d = n := by omega
      subst heq
      apply inOpt_mergeOpt_right
      rw [getD_shiftOptList, if_pos hle, getD_mapAffineOpt]
      exact inOpt_mapAffineOpt hx

theorem bounds_blockFinset (S : Spec) (r x : ℕ) (hx : x ∈ blockFinset S r) :
    InOpt x ((dpMinMax S).getD r none) := by
  obtain ⟨ds, hds, rfl⟩ := Finset.mem_image.mp hx
  simp only [blockLists, Finset.mem_filter] at hds
  suffices h : ∀ (S' : Spec) (ds' : List ℕ) (r' : ℕ),
      ds' ∈ validLists S' → energy S' ds' = r' → InOpt (eval S' ds') ((dpMinMax S').getD r' none) by
    exact h S ds r hds.1 hds.2
  intro S'
  induction S' with
  | nil =>
    intro ds' r' hmem he
    simp [validLists] at hmem; subst hmem
    simp [energy] at he; subst he
    simp [eval, dpMinMax, InOpt]
  | cons entry rest ih =>
    intro ds' r' hmem he
    rcases entry with ⟨p, c⟩
    obtain ⟨d, hd, ds1, hds1, rfl⟩ := mem_validLists_cons.mp hmem
    simp only [energy] at he
    have hrest := ih ds1 (r' - Tnat c d) hds1 (by omega)
    simpa [eval, dpMinMax, dpMinMaxStep] using
      inOpt_foldl_dpMinMax (p := p) (c := c) (init := []) hd (by omega) hrest
#print axioms bounds_blockFinset
end Erdos169F3
