import Bounds
namespace Erdos169F3
def shiftedBlock (S : Spec) (r a minB : ℕ) : Finset ℕ :=
  (blockFinset S r).image (fun x => a + (x - minB))
structure WindowSpec where
  sTail : Spec
  sPref : Spec
  r : ℕ
  a : ℕ
  minB : ℕ
  maxB : ℕ
def defaultWin : WindowSpec := ⟨[], [], 0, 1, 0, 0⟩
def WindowSpec.fullSpec (w : WindowSpec) := w.sTail ++ w.sPref
def WindowSpec.lo (w : WindowSpec) := w.a
def WindowSpec.hi (w : WindowSpec) := w.a + (w.maxB - w.minB)
def WindowSpec.finset (w : WindowSpec) := shiftedBlock w.fullSpec w.r w.a w.minB
def WindowSpec.checkDP (w : WindowSpec) : Bool :=
  (0 < w.a) && (w.minB ≤ w.maxB) && ((dpMinMax w.fullSpec).getD w.r none == some (w.minB, w.maxB))
lemma WindowSpec.bounds_of_checkDP {w : WindowSpec} (h : w.checkDP = true) :
    0 < w.a ∧ ∀ x ∈ blockFinset w.fullSpec w.r, w.minB ≤ x ∧ x ≤ w.maxB := by
  simp only [WindowSpec.checkDP, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at h
  refine ⟨h.1.1, fun x hx => ?_⟩
  have hopt := bounds_blockFinset w.fullSpec w.r x hx
  rw [h.2] at hopt
  exact hopt
lemma WindowSpec.mem_bounds {w : WindowSpec} (h : w.checkDP = true) {n : ℕ}
    (hn : n ∈ w.finset) : w.lo ≤ n ∧ n ≤ w.hi := by
  obtain ⟨_, hb⟩ := w.bounds_of_checkDP h
  obtain ⟨x, hx, rfl⟩ := Finset.mem_image.mp hn
  have hxb := hb x hx
  simp only [WindowSpec.lo, WindowSpec.hi]; omega
lemma WindowSpec.ap_free {w : WindowSpec} (h : w.checkDP = true) {x y z : ℕ}
    (hx : x ∈ w.finset) (hy : y ∈ w.finset) (hz : z ∈ w.finset)
    (hap : x + z = 2 * y) : x = z := by
  obtain ⟨_, hb⟩ := w.bounds_of_checkDP h
  obtain ⟨x', hx', rfl⟩ := Finset.mem_image.mp hx
  obtain ⟨y', hy', rfl⟩ := Finset.mem_image.mp hy
  obtain ⟨z', hz', rfl⟩ := Finset.mem_image.mp hz
  have hx'b := hb x' hx'; have hy'b := hb y' hy'; have hz'b := hb z' hz'
  have hap' : x' + z' = 2 * y' := by omega
  rw [blockFinset_ap_free w.fullSpec w.r hx' hy' hz' hap']
def checkStrictAll (hi_i : ℕ) : List (ℕ × ℕ) → Bool
  | [] => true
  | (lo_j, _) :: rest => decide (hi_i < lo_j) && checkStrictAll hi_i rest

def checkStrictPairs : List (ℕ × ℕ) → Bool
  | [] => true
  | (_, hi_i) :: rest => checkStrictAll hi_i rest && checkStrictPairs rest

def checkStrict (ws : List WindowSpec) : Bool :=
  checkStrictPairs (ws.map fun w => (w.lo, w.hi))

def checkCondWK (lo_i hi_i lo_j hi_j : ℕ) : List (ℕ × ℕ) → Bool
  | [] => true
  | (lo_k, hi_k) :: rest =>
    (decide (hi_i + hi_k < 2 * lo_j) || decide (2 * hi_j < lo_i + lo_k)) &&
    checkCondWK lo_i hi_i lo_j hi_j rest

def checkCondWJ (lo_i hi_i : ℕ) : List (ℕ × ℕ) → Bool
  | [] => true
  | (lo_j, hi_j) :: rest =>
    checkCondWK lo_i hi_i lo_j hi_j ((lo_j, hi_j) :: rest) &&
    checkCondWJ lo_i hi_i rest

def checkCondWPairs : List (ℕ × ℕ) → Bool
  | [] => true
  | (lo_i, hi_i) :: rest =>
    checkCondWK lo_i hi_i lo_i hi_i rest &&
    checkCondWJ lo_i hi_i rest &&
    checkCondWPairs rest

def checkCondW (ws : List WindowSpec) : Bool :=
  checkCondWPairs (ws.map fun w => (w.lo, w.hi))

def assembled (ws : List WindowSpec) : Finset ℕ :=
  (Finset.range ws.length).biUnion fun i => (ws.getD i defaultWin).finset

private lemma checkStrictAll_get {hi_i : ℕ} {l : List (ℕ × ℕ)} (h : checkStrictAll hi_i l = true)
    {j : ℕ} (hj : j < l.length) : hi_i < l[j].1 := by
  induction l generalizing j with
  | nil => simp at hj
  | cons p rest ih =>
    rcases p with ⟨lo_j, hi_j⟩
    simp only [checkStrictAll, Bool.and_eq_true, decide_eq_true_eq] at h
    cases j with
    | zero => exact h.1
    | succ j' => exact ih h.2 (Nat.lt_of_succ_lt_succ hj)

private lemma checkStrictPairs_get {l : List (ℕ × ℕ)} (h : checkStrictPairs l = true)
    {i j : ℕ} (hi : i < l.length) (hj : j < l.length) (hij : i < j) :
    l[i].2 < l[j].1 := by
  induction l generalizing i j with
  | nil => simp at hi
  | cons p rest ih =>
    rcases p with ⟨lo_i, hi_i⟩
    simp only [checkStrictPairs, Bool.and_eq_true] at h
    cases i with
    | zero =>
      cases j with
      | zero => omega
      | succ j' => exact checkStrictAll_get h.1 (Nat.lt_of_succ_lt_succ hj)
    | succ i' =>
      cases j with
      | zero => omega
      | succ j' =>
        exact ih h.2 (Nat.lt_of_succ_lt_succ hi) (Nat.lt_of_succ_lt_succ hj) (Nat.lt_of_succ_lt_succ hij)

lemma strict_of_checkStrict {ws : List WindowSpec} (h : checkStrict ws = true)
    {i j : ℕ} (hi : i < ws.length) (hj : j < ws.length) (hij : i < j) :
    (ws.getD i defaultWin).hi < (ws.getD j defaultWin).lo := by
  have hget := checkStrictPairs_get h (by simpa using hi) (by simpa using hj) hij
  simpa [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi, List.getElem?_eq_getElem hj] using hget

private lemma checkCondWK_get {lo_i hi_i lo_j hi_j : ℕ} {l : List (ℕ × ℕ)}
    (h : checkCondWK lo_i hi_i lo_j hi_j l = true) {k : ℕ} (hk : k < l.length) :
    hi_i + l[k].2 < 2 * lo_j ∨ 2 * hi_j < lo_i + l[k].1 := by
  induction l generalizing k with
  | nil => simp at hk
  | cons p rest ih =>
    rcases p with ⟨lo_k, hi_k⟩
    simp only [checkCondWK, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at h
    cases k with
    | zero => exact h.1
    | succ k' => exact ih h.2 (Nat.lt_of_succ_lt_succ hk)

private lemma checkCondWJ_get {lo_i hi_i : ℕ} {l : List (ℕ × ℕ)}
    (h : checkCondWJ lo_i hi_i l = true) {j k : ℕ} (hjk : j ≤ k) (hk : k < l.length) :
    hi_i + l[k].2 < 2 * l[j].1 ∨ 2 * l[j].2 < lo_i + l[k].1 := by
  induction l generalizing j k with
  | nil => simp at hk
  | cons p rest ih =>
    rcases p with ⟨lo_j, hi_j⟩
    simp only [checkCondWJ, Bool.and_eq_true] at h
    cases j with
    | zero => exact checkCondWK_get h.1 hk
    | succ j' =>
      cases k with
      | zero => omega
      | succ k' => exact ih h.2 (Nat.le_of_succ_le_succ hjk) (Nat.lt_of_succ_lt_succ hk)

private lemma checkCondWPairs_get {l : List (ℕ × ℕ)} (h : checkCondWPairs l = true)
    {i j k : ℕ} (h1 : i ≤ j) (h2 : j ≤ k) (h3 : i < k) (hk : k < l.length) :
    l[i].2 + l[k].2 < 2 * l[j].1 ∨ 2 * l[j].2 < l[i].1 + l[k].1 := by
  induction l generalizing i j k with
  | nil => simp at hk
  | cons p rest ih =>
    rcases p with ⟨lo_i, hi_i⟩
    simp only [checkCondWPairs, Bool.and_eq_true] at h
    cases i with
    | zero =>
      cases k with
      | zero => omega
      | succ k' =>
        cases j with
        | zero => exact checkCondWK_get h.1.1 (Nat.lt_of_succ_lt_succ hk)
        | succ j' => exact checkCondWJ_get h.1.2 (Nat.le_of_succ_le_succ h2) (Nat.lt_of_succ_lt_succ hk)
    | succ i' =>
      cases j with
      | zero => omega
      | succ j' =>
        cases k with
        | zero => omega
        | succ k' =>
          exact ih h.2 (Nat.le_of_succ_le_succ h1) (Nat.le_of_succ_le_succ h2)
            (Nat.lt_of_succ_lt_succ h3) (Nat.lt_of_succ_lt_succ hk)

lemma condW_of_checkCondW {ws : List WindowSpec} (h : checkCondW ws = true)
    {i j k : ℕ} (hi : i < ws.length) (hj : j < ws.length) (hk : k < ws.length)
    (h1 : i ≤ j) (h2 : j ≤ k) (h3 : i < k) :
    (ws.getD i defaultWin).hi + (ws.getD k defaultWin).hi < 2 * (ws.getD j defaultWin).lo ∨
    2 * (ws.getD j defaultWin).hi < (ws.getD i defaultWin).lo + (ws.getD k defaultWin).lo := by
  have hget := checkCondWPairs_get h h1 h2 h3 (by simpa using hk)
  simpa [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi,
         List.getElem?_eq_getElem hj, List.getElem?_eq_getElem hk] using hget

theorem assembled_disjoint {ws : List WindowSpec}
    (hDP : ∀ i < ws.length, (ws.getD i defaultWin).checkDP = true)
    (hS : checkStrict ws = true) :
    Set.PairwiseDisjoint (↑(Finset.range ws.length) : Set ℕ)
      (fun i => (ws.getD i defaultWin).finset) := by
  intro i hi j hj hne
  rw [Finset.mem_coe, Finset.mem_range] at hi hj
  apply Finset.disjoint_left.mpr
  intro n hni hnj
  have bi := WindowSpec.mem_bounds (hDP i hi) hni
  have bj := WindowSpec.mem_bounds (hDP j hj) hnj
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have := strict_of_checkStrict hS hi hj hlt; omega
  · have := strict_of_checkStrict hS hj hi hgt; omega
theorem assembled_pos {ws : List WindowSpec}
    (hDP : ∀ i < ws.length, (ws.getD i defaultWin).checkDP = true) :
    ∀ n ∈ assembled ws, 0 < n := by
  intro n hn
  obtain ⟨i, hi, hni⟩ := Finset.mem_biUnion.mp hn
  rw [Finset.mem_range] at hi
  have hpos := (WindowSpec.bounds_of_checkDP (hDP i hi)).1
  have hb := WindowSpec.mem_bounds (hDP i hi) hni
  simp only [WindowSpec.lo] at hb; omega
theorem assembled_ap_free {ws : List WindowSpec}
    (hDP : ∀ i < ws.length, (ws.getD i defaultWin).checkDP = true)
    (hS : checkStrict ws = true) (hW : checkCondW ws = true) :
    ¬∃ a d : ℕ, 0 < d ∧ ∀ t < 3, a + t * d ∈ (assembled ws : Set ℕ) := by
  rintro ⟨a, d, hd, hAP⟩
  have hx : a ∈ assembled ws := by simpa using hAP 0 (by decide)
  have hy : a + d ∈ assembled ws := by simpa using hAP 1 (by decide)
  have hz : a + 2 * d ∈ assembled ws := by simpa using hAP 2 (by decide)
  obtain ⟨i, hi, hxi⟩ := Finset.mem_biUnion.mp hx
  obtain ⟨j, hj, hyj⟩ := Finset.mem_biUnion.mp hy
  obtain ⟨k, hk, hzk⟩ := Finset.mem_biUnion.mp hz
  rw [Finset.mem_range] at hi hj hk
  have bi := WindowSpec.mem_bounds (hDP i hi) hxi
  have bj := WindowSpec.mem_bounds (hDP j hj) hyj
  have bk := WindowSpec.mem_bounds (hDP k hk) hzk
  have hij : i ≤ j := by
    by_contra! hlt
    have := strict_of_checkStrict hS hj hi hlt; omega
  have hjk : j ≤ k := by
    by_contra! hlt
    have := strict_of_checkStrict hS hk hj hlt; omega
  by_cases hik : i = k
  · have hij' : i = j := by omega
    subst j k
    have heq := WindowSpec.ap_free (hDP i hi) hxi hyj hzk (by omega)
    omega
  · have hlt : i < k := by omega
    rcases condW_of_checkCondW hW hi hj hk hij hjk hlt with h1 | h2 <;> omega
end Erdos169F3
