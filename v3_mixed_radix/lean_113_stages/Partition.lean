import Leaf
namespace Erdos169F3
lemma eval_append {t p : Spec} {dt dp : List ℕ} (ht : dt ∈ validLists t) :
    eval (t ++ p) (dt ++ dp) = eval t dt + baseProd t * eval p dp := by
  induction t generalizing dt with
  | nil => simp [validLists] at ht; subst ht; simp [eval, baseProd]
  | cons entry rest ih =>
    rcases entry with ⟨b, c⟩
    obtain ⟨d, _, dt', hdt', rfl⟩ := mem_validLists_cons.mp ht
    simp only [List.cons_append, eval, baseProd]
    rw [ih hdt']; ring
lemma energy_append {t p : Spec} {dt dp : List ℕ} (ht : dt ∈ validLists t) :
    energy (t ++ p) (dt ++ dp) = energy t dt + energy p dp := by
  induction t generalizing dt with
  | nil => simp [validLists] at ht; subst ht; simp [energy]
  | cons entry rest ih =>
    rcases entry with ⟨b, c⟩
    obtain ⟨d, _, dt', hdt', rfl⟩ := mem_validLists_cons.mp ht
    simp only [List.cons_append, energy]
    rw [ih hdt']; ring
lemma mem_validLists_append {t p : Spec} {l : List ℕ} :
    l ∈ validLists (t ++ p) ↔ ∃ dt ∈ validLists t, ∃ dp ∈ validLists p, l = dt ++ dp := by
  induction t generalizing l with
  | nil => simp [validLists]
  | cons entry rest ih =>
    rcases entry with ⟨b, c⟩
    simp only [List.cons_append, mem_validLists_cons, ih]
    constructor
    · rintro ⟨d, hd, l', ⟨dt', hdt', dp, hdp, rfl⟩, rfl⟩
      exact ⟨d :: dt', ⟨d, hd, dt', hdt', rfl⟩, dp, hdp, rfl⟩
    · rintro ⟨dt, ⟨d, hd, dt', hdt', rfl⟩, dp, hdp, rfl⟩
      exact ⟨d, hd, dt' ++ dp, ⟨dt', hdt', dp, hdp, rfl⟩, rfl⟩

def fiber (t p : Spec) (r a l : ℕ) (dp : List ℕ) : Finset ℕ :=
  if energy p dp ≤ r then (blockFinset t (r-energy p dp)).image
    (fun x => a+(x+baseProd t * eval p dp-l)) else ∅
lemma join_mem {t p : Spec} {r x : ℕ} {dp : List ℕ}
    (hp : dp ∈ validLists p) (he : energy p dp ≤ r) (hx : x ∈ blockFinset t (r-energy p dp)) :
    x + baseProd t * eval p dp ∈ blockFinset (t++p) r := by
  obtain ⟨dt, hm, rfl⟩ := Finset.mem_image.mp hx
  obtain ⟨ht, hE⟩ := Finset.mem_filter.mp hm
  apply Finset.mem_image.mpr
  refine ⟨dt++dp, Finset.mem_filter.mpr ⟨mem_validLists_append.mpr ⟨_,ht,_,hp,rfl⟩, ?_⟩, eval_append ht⟩
  rw [energy_append ht]; omega
lemma partition (t p : Spec) (r a l : ℕ) :
    shiftedBlock (t++p) r a l = (validLists p).biUnion (fiber t p r a l) := by
  ext n
  constructor
  · intro hn
    obtain ⟨_,hx,rfl⟩ := Finset.mem_image.mp hn
    obtain ⟨ds,hd,rfl⟩ := Finset.mem_image.mp hx
    obtain ⟨hv,he⟩ := Finset.mem_filter.mp hd
    obtain ⟨dt,ht,dp,hp,rfl⟩ := mem_validLists_append.mp hv
    rw [energy_append ht] at he
    apply Finset.mem_biUnion.mpr
    refine ⟨dp,hp,?_⟩
    rw [fiber, if_pos (by omega)]
    exact Finset.mem_image.mpr ⟨eval t dt, Finset.mem_image.mpr ⟨dt,Finset.mem_filter.mpr ⟨ht,by omega⟩,rfl⟩, by rw [eval_append ht]⟩
  · intro hn
    obtain ⟨dp,hp,hn⟩ := Finset.mem_biUnion.mp hn
    unfold fiber at hn
    split at hn
    next he =>
      obtain ⟨x,hx,rfl⟩ := Finset.mem_image.mp hn
      exact Finset.mem_image.mpr ⟨_,join_mem hp he hx,rfl⟩
    next => simp at hn
lemma fiber_disjoint {t p : Spec} {r a l : ℕ}
    (hl : ∀ x ∈ blockFinset (t++p) r, l ≤ x) :
    Set.PairwiseDisjoint (↑(validLists p) : Set (List ℕ)) (fiber t p r a l) := by
  intro dp hp dq hq hne
  apply Finset.disjoint_left.mpr
  intro n hn hn'
  unfold fiber at hn hn'
  split at hn <;> try simp at hn
  next he =>
    split at hn' <;> try simp at hn'
    next he' =>
      obtain ⟨x,hx,rfl⟩ := hn
      obtain ⟨y,hy,eq⟩ := hn'
      have hxL := hl _ (join_mem hp he hx)
      have hyL := hl _ (join_mem hq he' hy)
      have hval : x + baseProd t * eval p dp = y + baseProd t * eval p dq := by omega
      obtain ⟨dt,hm,rfl⟩ := Finset.mem_image.mp hx
      obtain ⟨du,hn,rfl⟩ := Finset.mem_image.mp hy
      have hdig := (mix_div_mod_unique (eval_lt_baseProd (Finset.mem_filter.mp hm).1)
        (eval_lt_baseProd (Finset.mem_filter.mp hn).1) hval).2
      exact hne (eval_injOn_validLists p hp hq hdig)
end Erdos169F3
