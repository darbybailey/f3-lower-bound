import DigitEnergy

namespace Erdos169F3
def eval : Spec → List ℕ → ℕ
  | [], _ => 0
  | (p, _) :: rest, d :: ds => d + (2 * p - 1) * eval rest ds
  | _ :: _, [] => 0

def energy : Spec → List ℕ → ℕ
  | [], _ => 0
  | (_, c) :: rest, d :: ds => Tnat c d + energy rest ds
  | _ :: _, [] => 0

def baseProd : Spec → ℕ
  | [] => 1
  | (p, _) :: rest => (2 * p - 1) * baseProd rest

def maxBox : Spec → ℕ
  | [] => 0
  | (p, _) :: rest => (p - 1) + (2 * p - 1) * maxBox rest

def validLists : Spec → Finset (List ℕ)
  | [] => {[]}
  | (p, _) :: rest =>
    (Finset.range p).biUnion fun d => (validLists rest).image (fun ds => d :: ds)

def blockLists (S : Spec) (r : ℕ) : Finset (List ℕ) :=
  (validLists S).filter (fun ds => energy S ds = r)

def blockFinset (S : Spec) (r : ℕ) : Finset ℕ :=
  (blockLists S r).image (eval S)

lemma mem_validLists_cons {p c : ℕ} {rest : Spec} {l : List ℕ} :
    l ∈ validLists ((p, c) :: rest) ↔ ∃ d < p, ∃ ds ∈ validLists rest, l = d :: ds := by
  simp only [validLists, Finset.mem_biUnion, Finset.mem_range, Finset.mem_image]
  constructor
  · rintro ⟨d, hd, ds, hds, rfl⟩; exact ⟨d, hd, ds, hds, rfl⟩
  · rintro ⟨d, hd, ds, hds, rfl⟩; exact ⟨d, hd, ds, hds, rfl⟩

lemma length_of_mem_validLists {S : Spec} {ds : List ℕ} (h : ds ∈ validLists S) :
    ds.length = S.length := by
  induction S generalizing ds with
  | nil => simp [validLists] at h; subst h; rfl
  | cons entry rest ih =>
    rcases entry with ⟨p, c⟩
    obtain ⟨d, _, ds', hds', rfl⟩ := mem_validLists_cons.mp h
    simp [ih hds']

lemma mix_div_mod_unique {B a b q₁ q₂ : ℕ} (ha : a < B) (hb : b < B)
    (h : a + B * q₁ = b + B * q₂) : a = b ∧ q₁ = q₂ := by
  have hq : q₁ = q₂ := by
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have : B * (q₁ + 1) ≤ B * q₂ := Nat.mul_le_mul_left B hlt
      rw [Nat.mul_add, Nat.mul_one] at this; omega
    · have : B * (q₂ + 1) ≤ B * q₁ := Nat.mul_le_mul_left B hgt
      rw [Nat.mul_add, Nat.mul_one] at this; omega
  subst hq
  exact ⟨by omega, rfl⟩

lemma eval_injOn_validLists (S : Spec) : Set.InjOn (eval S) (validLists S) := by
  induction S with
  | nil =>
    intro x hx y hy _
    simp [validLists] at hx hy; rw [hx, hy]
  | cons entry rest ih =>
    rcases entry with ⟨p, c⟩
    intro x hx y hy hxy
    obtain ⟨dx, hdx, xs, hxs, rfl⟩ := mem_validLists_cons.mp hx
    obtain ⟨dy, hdy, ys, hys, rfl⟩ := mem_validLists_cons.mp hy
    simp only [eval] at hxy
    obtain ⟨hd, htail⟩ := mix_div_mod_unique (by omega : dx < 2 * p - 1)
      (by omega : dy < 2 * p - 1) hxy
    exact congrArg₂ List.cons hd (ih hxs hys htail)

lemma eval_le_maxBox {S : Spec} {ds : List ℕ} (h : ds ∈ validLists S) :
    eval S ds ≤ maxBox S := by
  induction S generalizing ds with
  | nil => simp [validLists] at h; subst h; simp [eval, maxBox]
  | cons entry rest ih =>
    rcases entry with ⟨p, c⟩
    obtain ⟨d, hd, ds', hds', rfl⟩ := mem_validLists_cons.mp h
    simp only [eval, maxBox]
    have hrest := ih hds'
    have hmul := Nat.mul_le_mul_left (2 * p - 1) hrest
    omega

lemma two_mul_maxBox_add_one {S : Spec} (hS : ∀ e ∈ S, 1 ≤ e.1) :
    2 * maxBox S + 1 = baseProd S := by
  induction S with
  | nil => simp [maxBox, baseProd]
  | cons entry rest ih =>
    rcases entry with ⟨p, c⟩
    have hp : 1 ≤ p := hS (p, c) (by simp)
    have hrest := ih (fun e he => hS e (by simp [he]))
    simp only [maxBox, baseProd]
    have h1 : 2 * (p - 1) + 1 = 2 * p - 1 := by omega
    calc
      2 * (p - 1 + (2 * p - 1) * maxBox rest) + 1
          = (2 * (p - 1) + 1) + (2 * p - 1) * (2 * maxBox rest) := by ring
      _ = (2 * p - 1) * (2 * maxBox rest + 1) := by rw [h1]; ring
      _ = (2 * p - 1) * baseProd rest := by rw [hrest]

lemma eval_lt_baseProd {S : Spec} {ds : List ℕ} (h : ds ∈ validLists S) :
    eval S ds < baseProd S := by
  have hS : ∀ e ∈ S, 1 ≤ e.1 := by
    induction S generalizing ds with
    | nil => intro e he; simp at he
    | cons entry rest ih =>
      rcases entry with ⟨p, c⟩
      obtain ⟨d, hd, ds', hds', rfl⟩ := mem_validLists_cons.mp h
      intro e he
      rcases List.mem_cons.mp he with rfl | he'
      · omega
      · exact ih hds' e he'
  have h1 := eval_le_maxBox h
  have h2 := two_mul_maxBox_add_one hS
  omega

theorem mixed_radix_ap_free {S : Spec} {r : ℕ} {xs ys zs : List ℕ}
    (hx : xs ∈ blockLists S r) (hy : ys ∈ blockLists S r) (hz : zs ∈ blockLists S r)
    (hap : eval S xs + eval S zs = 2 * eval S ys) : xs = zs := by
  simp only [blockLists, Finset.mem_filter] at hx hy hz
  have hdiff : 4 * ((energy S xs : ℤ) + (energy S zs : ℤ) - 2 * (energy S ys : ℤ)) = 0 := by
    rw [hx.2, hy.2, hz.2]; ring
  suffices h : ∀ (S' : Spec) (xs' ys' zs' : List ℕ),
      xs' ∈ validLists S' → ys' ∈ validLists S' → zs' ∈ validLists S' →
      eval S' xs' + eval S' zs' = 2 * eval S' ys' →
      0 ≤ 4 * ((energy S' xs' : ℤ) + (energy S' zs' : ℤ) - 2 * (energy S' ys' : ℤ)) ∧
      (4 * ((energy S' xs' : ℤ) + (energy S' zs' : ℤ) - 2 * (energy S' ys' : ℤ)) = 0 → xs' = zs') by
    exact (h S xs ys zs hx.1 hy.1 hz.1 hap).2 hdiff
  intro S'
  induction S' with
  | nil =>
    intro xs' ys' zs' hx' hy' hz' _
    simp [validLists] at hx' hy' hz'
    subst hx' hy' hz'
    simp [energy]
  | cons entry rest ih =>
    intro xs' ys' zs' hx' hy' hz' hap'
    rcases entry with ⟨p, c⟩
    obtain ⟨dx, hdx, xs1, hxs1, rfl⟩ := mem_validLists_cons.mp hx'
    obtain ⟨dy, hdy, ys1, hys1, rfl⟩ := mem_validLists_cons.mp hy'
    obtain ⟨dz, hdz, zs1, hzs1, rfl⟩ := mem_validLists_cons.mp hz'
    simp only [eval] at hap'
    have hlin : (dx + dz) + (2 * p - 1) * (eval rest xs1 + eval rest zs1) =
        (2 * dy) + (2 * p - 1) * (2 * eval rest ys1) := by
      calc
        (dx + dz) + (2 * p - 1) * (eval rest xs1 + eval rest zs1)
            = (dx + (2 * p - 1) * eval rest xs1) + (dz + (2 * p - 1) * eval rest zs1) := by ring
        _ = 2 * (dy + (2 * p - 1) * eval rest ys1) := hap'
        _ = (2 * dy) + (2 * p - 1) * (2 * eval rest ys1) := by ring
    obtain ⟨hd, htail⟩ := mix_div_mod_unique (by omega : dx + dz < 2 * p - 1)
      (by omega : 2 * dy < 2 * p - 1) hlin
    obtain ⟨hnn_tail, heq_tail⟩ := ih xs1 ys1 zs1 hxs1 hys1 hzs1 htail
    have hhead := Tnat_convex c dx dy dz hd
    have hsplit : 4 * ((energy ((p, c) :: rest) (dx :: xs1) : ℤ) +
        (energy ((p, c) :: rest) (dz :: zs1) : ℤ) -
        2 * (energy ((p, c) :: rest) (dy :: ys1) : ℤ)) =
        ((dx : ℤ) - (dz : ℤ)) ^ 2 +
        4 * ((energy rest xs1 : ℤ) + (energy rest zs1 : ℤ) - 2 * (energy rest ys1 : ℤ)) := by
      simp only [energy, Nat.cast_add]; linarith
    have hsq_nn : 0 ≤ ((dx : ℤ) - (dz : ℤ)) ^ 2 := sq_nonneg _
    refine ⟨by linarith, fun hz0 => ?_⟩
    have hsq0 : ((dx : ℤ) - (dz : ℤ)) ^ 2 = 0 := by linarith
    have htail0 : 4 * ((energy rest xs1 : ℤ) + (energy rest zs1 : ℤ) -
        2 * (energy rest ys1 : ℤ)) = 0 := by linarith
    have hdxz : dx = dz := by
      have : (dx : ℤ) - (dz : ℤ) = 0 := sq_eq_zero_iff.mp hsq0
      omega
    exact congrArg₂ List.cons hdxz (heq_tail htail0)

theorem blockFinset_ap_free (S : Spec) (r : ℕ) {x y z : ℕ}
    (hx : x ∈ blockFinset S r) (hy : y ∈ blockFinset S r) (hz : z ∈ blockFinset S r)
    (hap : x + z = 2 * y) : x = z := by
  obtain ⟨xs, hxs, rfl⟩ := Finset.mem_image.mp hx
  obtain ⟨ys, hys, rfl⟩ := Finset.mem_image.mp hy
  obtain ⟨zs, hzs, rfl⟩ := Finset.mem_image.mp hz
  exact congrArg (eval S) (mixed_radix_ap_free hxs hys hzs hap)
#print axioms blockFinset_ap_free
end Erdos169F3
