import Mathlib

namespace MidpointDeltaGap

/-- Step 1a: If `l, r > 0` on `[0, 1)` satisfy the reflected Wronskian inequality
`l' r - l r' > 0`, then `(l - r) / (l + r)` is strictly increasing on `[0, 1)`. -/
theorem reflected_ratio_order
    (l r l' r' : ℝ → ℝ)
    (hl_pos : ∀ x ∈ Set.Ico (0 : ℝ) 1, 0 < l x)
    (hr_pos : ∀ x ∈ Set.Ico (0 : ℝ) 1, 0 < r x)
    (hl_deriv : ∀ x ∈ Set.Ico (0 : ℝ) 1, HasDerivAt l (l' x) x)
    (hr_deriv : ∀ x ∈ Set.Ico (0 : ℝ) 1, HasDerivAt r (r' x) x)
    (hW : ∀ x ∈ Set.Ico (0 : ℝ) 1, 0 < l' x * r x - l x * r' x) :
    StrictMonoOn (fun x => (l x - r x) / (l x + r x)) (Set.Ico 0 1) := by
  let f : ℝ → ℝ := fun x => (l x - r x) / (l x + r x)
  have hf_deriv : ∀ x ∈ Set.Ico (0 : ℝ) 1,
      HasDerivAt f (((l' x - r' x) * (l x + r x) - (l x - r x) * (l' x + r' x)) / (l x + r x) ^ 2) x := by
    intro x hx
    have hsum_ne : l x + r x ≠ 0 := ne_of_gt (add_pos (hl_pos x hx) (hr_pos x hx))
    exact ((hl_deriv x hx).sub (hr_deriv x hx)).div ((hl_deriv x hx).add (hr_deriv x hx)) hsum_ne
  have hf_cont : ContinuousOn f (Set.Ico 0 1) := by
    intro x hx
    exact (hf_deriv x hx).continuousAt.continuousWithinAt
  apply strictMonoOn_of_deriv_pos (convex_Ico (0 : ℝ) 1) hf_cont
  intro x hx
  have hx' : x ∈ Set.Ico (0 : ℝ) 1 := interior_subset hx
  rw [(hf_deriv x hx').deriv]
  have hsum_pos : 0 < (l x + r x) ^ 2 := sq_pos_of_pos (add_pos (hl_pos x hx') (hr_pos x hx'))
  have hnum : (l' x - r' x) * (l x + r x) - (l x - r x) * (l' x + r' x) =
      2 * (l' x * r x - l x * r' x) := by ring
  rw [hnum]
  exact div_pos (by linarith [hW x hx']) hsum_pos

/-- Step 1b: If `Z` is continuous on `[0, 1]`, vanishes at both endpoints, and has
derivative `h * w` on `(0, 1)` with `w > 0` and `h` strictly decreasing, then `Z ≥ 0`
on `[0, 1]`. -/
theorem single_crossing_flux
    (Z Z' h w : ℝ → ℝ)
    (hZ_cont : ContinuousOn Z (Set.Icc 0 1))
    (hZ0 : Z 0 = 0)
    (hZ1 : Z 1 = 0)
    (hZ_deriv : ∀ x ∈ Set.Ioo (0 : ℝ) 1, HasDerivAt Z (Z' x) x)
    (hZ_eq : ∀ x ∈ Set.Ioo (0 : ℝ) 1, Z' x = h x * w x)
    (hw_pos : ∀ x ∈ Set.Ioo (0 : ℝ) 1, 0 < w x)
    (hh_anti : StrictAntiOn h (Set.Ioo 0 1)) :
    ∀ x ∈ Set.Icc (0 : ℝ) 1, 0 ≤ Z x := by
  intro x hx
  rcases eq_or_lt_of_le hx.1 with rfl | hx_pos
  · simp [hZ0]
  rcases eq_or_lt_of_le hx.2 with rfl | hx_lt1
  · simp [hZ1]
  have hx_oo : x ∈ Set.Ioo (0 : ℝ) 1 := ⟨hx_pos, hx_lt1⟩
  by_cases hhx : 0 ≤ h x
  · have hmono : MonotoneOn Z (Set.Icc 0 x) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc 0 x)
      · exact hZ_cont.mono (Set.Icc_subset_Icc_right hx.2)
      · intro t ht
        have ht_oo : t ∈ Set.Ioo (0 : ℝ) 1 := by
          rw [interior_Icc] at ht
          exact ⟨ht.1, lt_trans ht.2 hx_lt1⟩
        exact (hZ_deriv t ht_oo).differentiableAt.differentiableWithinAt
      · intro t ht
        rw [interior_Icc] at ht
        have ht_oo : t ∈ Set.Ioo (0 : ℝ) 1 := ⟨ht.1, lt_trans ht.2 hx_lt1⟩
        rw [(hZ_deriv t ht_oo).deriv, hZ_eq t ht_oo]
        have hht : h x ≤ h t := (hh_anti.antitoneOn ht_oo hx_oo (le_of_lt ht.2))
        exact mul_nonneg (le_trans hhx hht) (le_of_lt (hw_pos t ht_oo))
    have h0x : Z 0 ≤ Z x := hmono (Set.left_mem_Icc.mpr hx.1) (Set.right_mem_Icc.mpr hx.1) hx.1
    linarith [hZ0]
  · have hhx_neg : h x < 0 := lt_of_not_ge hhx
    have hanti : AntitoneOn Z (Set.Icc x 1) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc x 1)
      · exact hZ_cont.mono (Set.Icc_subset_Icc_left hx.1)
      · intro t ht
        have ht_oo : t ∈ Set.Ioo (0 : ℝ) 1 := by
          rw [interior_Icc] at ht
          exact ⟨lt_trans hx_pos ht.1, ht.2⟩
        exact (hZ_deriv t ht_oo).differentiableAt.differentiableWithinAt
      · intro t ht
        rw [interior_Icc] at ht
        have ht_oo : t ∈ Set.Ioo (0 : ℝ) 1 := ⟨lt_trans hx_pos ht.1, ht.2⟩
        rw [(hZ_deriv t ht_oo).deriv, hZ_eq t ht_oo]
        have hht : h t ≤ h x := (hh_anti.antitoneOn hx_oo ht_oo (le_of_lt ht.1))
        exact mul_nonpos_of_nonpos_of_nonneg (le_trans hht (le_of_lt hhx_neg)) (le_of_lt (hw_pos t ht_oo))
    have hx1 : Z 1 ≤ Z x := hanti (Set.left_mem_Icc.mpr hx.2) (Set.right_mem_Icc.mpr hx.2) hx.2
    linarith [hZ1]

/-- Step 1c: If `s ≥ 0` and `p > 0` on `[0, 1)` with continuous extensions to `[0, 1]`,
`s / p` is monotone on `[0, 1)`, and `∫_0^1 s^2 ≤ ∫_0^1 p^2`, then `s(0) ≤ p(0)`. -/
theorem midpoint_trace_le
    (s p : ℝ → ℝ)
    (hs_cont : ContinuousOn s (Set.Icc 0 1))
    (hp_cont : ContinuousOn p (Set.Icc 0 1))
    (hs_nonneg : ∀ x ∈ Set.Icc (0 : ℝ) 1, 0 ≤ s x)
    (hp_pos : ∀ x ∈ Set.Ico (0 : ℝ) 1, 0 < p x)
    (hp_nonneg : ∀ x ∈ Set.Icc (0 : ℝ) 1, 0 ≤ p x)
    (hmono : MonotoneOn (fun x => s x / p x) (Set.Ico 0 1))
    (hint_le : (∫ x in (0 : ℝ)..1, (s x) ^ 2) ≤ ∫ x in (0 : ℝ)..1, (p x) ^ 2) :
    s 0 ≤ p 0 := by
  have h0_ico : (0 : ℝ) ∈ Set.Ico (0 : ℝ) 1 := ⟨le_rfl, zero_lt_one⟩
  have hp0 : 0 < p 0 := hp_pos 0 h0_ico
  have hs0 : 0 ≤ s 0 := hs_nonneg 0 ⟨le_rfl, zero_le_one⟩
  have hp_sq_cont : ContinuousOn (fun x => (p x) ^ 2) (Set.Icc 0 1) := hp_cont.pow 2
  have hs_sq_cont : ContinuousOn (fun x => (s x) ^ 2) (Set.Icc 0 1) := hs_cont.pow 2
  have hp_int_able : IntervalIntegrable (fun x => (p x) ^ 2) MeasureTheory.volume 0 1 :=
    hp_sq_cont.intervalIntegrable_of_Icc zero_le_one
  have hs_int_able : IntervalIntegrable (fun x => (s x) ^ 2) MeasureTheory.volume 0 1 :=
    hs_sq_cont.intervalIntegrable_of_Icc zero_le_one
  have hp_int_pos : 0 < ∫ x in (0 : ℝ)..1, (p x) ^ 2 := by
    have hp0_sq : 0 < (p 0) ^ 2 := sq_pos_of_pos hp0
    have hlim : ContinuousWithinAt (fun x => (p x) ^ 2) (Set.Icc 0 1) 0 :=
      hp_sq_cont 0 ⟨le_rfl, zero_le_one⟩
    rcases Metric.continuousWithinAt_iff.mp hlim ((p 0) ^ 2 / 2) (half_pos hp0_sq) with ⟨δ, hδ, hδ_prop⟩
    let d : ℝ := min (δ / 2) 1
    have hd_pos : 0 < d := lt_min (half_pos hδ) zero_lt_one
    have hd_le1 : d ≤ 1 := min_le_right _ _
    have hlow : ∀ x ∈ Set.Icc (0 : ℝ) d, (p 0) ^ 2 / 2 ≤ (p x) ^ 2 := by
      intro x hx
      have hx01 : x ∈ Set.Icc (0 : ℝ) 1 := ⟨hx.1, le_trans hx.2 hd_le1⟩
      have hdist : dist x 0 < δ := by
        rw [Real.dist_eq, sub_zero, abs_of_nonneg hx.1]
        have : x ≤ δ / 2 := le_trans hx.2 (min_le_left _ _)
        linarith
      have hsub := hδ_prop hx01 hdist
      rw [Real.dist_eq] at hsub
      linarith [(abs_lt.mp hsub).1]
    have hp_int_0d : IntervalIntegrable (fun x => (p x) ^ 2) MeasureTheory.volume 0 d :=
      (hp_sq_cont.mono (Set.Icc_subset_Icc_right hd_le1)).intervalIntegrable_of_Icc (le_of_lt hd_pos)
    have hp_int_d1 : IntervalIntegrable (fun x => (p x) ^ 2) MeasureTheory.volume d 1 :=
      (hp_sq_cont.mono (Set.Icc_subset_Icc_left (le_of_lt hd_pos))).intervalIntegrable_of_Icc hd_le1
    have h0d_pos : 0 < ∫ x in (0 : ℝ)..d, (p x) ^ 2 := by
      have hc_le : (∫ _ in (0 : ℝ)..d, (p 0) ^ 2 / 2) ≤ ∫ x in (0 : ℝ)..d, (p x) ^ 2 := by
        apply intervalIntegral.integral_mono_on (le_of_lt hd_pos) intervalIntegrable_const hp_int_0d
        exact hlow
      have hc_val : (∫ _ in (0 : ℝ)..d, (p 0) ^ 2 / 2) = d * ((p 0) ^ 2 / 2) := by
        simp [intervalIntegral.integral_const, smul_eq_mul]
        ring
      rw [hc_val] at hc_le
      have hmul : 0 < d * ((p 0) ^ 2 / 2) := mul_pos hd_pos (half_pos hp0_sq)
      linarith
    have hd1_nonneg : 0 ≤ ∫ x in d..1, (p x) ^ 2 := by
      apply intervalIntegral.integral_nonneg hd_le1
      intro x _
      exact sq_nonneg (p x)
    have hsplit := intervalIntegral.integral_add_adjacent_intervals hp_int_0d hp_int_d1
    linarith
  have hpoint : ∀ x ∈ Set.Icc (0 : ℝ) 1, (s 0) ^ 2 * (p x) ^ 2 ≤ (p 0) ^ 2 * (s x) ^ 2 := by
    intro x hx
    have hbase : s 0 * p x ≤ p 0 * s x := by
      rcases eq_or_lt_of_le hx.2 with rfl | hx_lt1
      · have hlim_s : Filter.Tendsto s (nhdsWithin 1 (Set.Ico 0 1)) (nhds (s 1)) :=
          (hs_cont 1 ⟨zero_le_one, le_rfl⟩).mono_left
            (nhdsWithin_mono 1 Set.Ico_subset_Icc_self)
        have hlim_p : Filter.Tendsto p (nhdsWithin 1 (Set.Ico 0 1)) (nhds (p 1)) :=
          (hp_cont 1 ⟨zero_le_one, le_rfl⟩).mono_left
            (nhdsWithin_mono 1 Set.Ico_subset_Icc_self)
        have hlim_le : Filter.Tendsto (fun y => s 0 * p y) (nhdsWithin 1 (Set.Ico 0 1)) (nhds (s 0 * p 1)) :=
          tendsto_const_nhds.mul hlim_p
        have hlim_ge : Filter.Tendsto (fun y => p 0 * s y) (nhdsWithin 1 (Set.Ico 0 1)) (nhds (p 0 * s 1)) :=
          tendsto_const_nhds.mul hlim_s
        have h_ev : ∀ y ∈ Set.Ico (0 : ℝ) 1, s 0 * p y ≤ p 0 * s y := by
          intro y hy
          have hratio : s 0 / p 0 ≤ s y / p y := hmono h0_ico hy hy.1
          have := (div_le_div_iff₀ hp0 (hp_pos y hy)).mp hratio
          linarith
        have hne : Filter.NeBot (nhdsWithin (1 : ℝ) (Set.Ico 0 1)) := by
          rw [← mem_closure_iff_nhdsWithin_neBot]
          simp [closure_Ico zero_ne_one]
        exact le_of_tendsto_of_tendsto hlim_le hlim_ge (eventually_nhdsWithin_of_forall h_ev)
      · have hy : x ∈ Set.Ico (0 : ℝ) 1 := ⟨hx.1, hx_lt1⟩
        have hratio : s 0 / p 0 ≤ s x / p x := hmono h0_ico hy hx.1
        have := (div_le_div_iff₀ hp0 (hp_pos x hy)).mp hratio
        linarith
    have hprod_nonneg : 0 ≤ s 0 * p x := mul_nonneg hs0 (hp_nonneg x hx)
    have hsq : (s 0 * p x) ^ 2 ≤ (p 0 * s x) ^ 2 := by nlinarith
    linarith [show (s 0 * p x) ^ 2 = (s 0) ^ 2 * (p x) ^ 2 by ring,
              show (p 0 * s x) ^ 2 = (p 0) ^ 2 * (s x) ^ 2 by ring]
  have hint_mul :
      (∫ x in (0 : ℝ)..1, (s 0) ^ 2 * (p x) ^ 2) ≤ ∫ x in (0 : ℝ)..1, (p 0) ^ 2 * (s x) ^ 2 := by
    apply intervalIntegral.integral_mono_on zero_le_one
      (hp_int_able.const_mul _) (hs_int_able.const_mul _) hpoint
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul] at hint_mul
  have hsq_le : (s 0) ^ 2 * (∫ x in (0 : ℝ)..1, (p x) ^ 2) ≤
      (p 0) ^ 2 * (∫ x in (0 : ℝ)..1, (p x) ^ 2) := by
    have hp0_sq_nonneg : 0 ≤ (p 0) ^ 2 := sq_nonneg (p 0)
    linarith [mul_le_mul_of_nonneg_left hint_le hp0_sq_nonneg]
  have hsq_s_p : (s 0) ^ 2 ≤ (p 0) ^ 2 := le_of_mul_le_mul_right hsq_le hp_int_pos
  nlinarith

/-- Step 2: Given `g(a, 0) ≥ g(0, 0)`, the Hellmann-Feynman barrier-strength identity
`∂_c [g(a, c) - g(0, c)] = v(0)^2 + p(0)^2 - u(0)^2`, and `0 ≤ u(0) ≤ p(0)`,
integration over `[0, c]` yields `g(a, c) ≥ g(0, c)` for all `c ≥ 0`. -/
theorem affine_gap_compare
    (c : ℝ) (ga g0 u0 p0 v0 : ℝ → ℝ)
    (hc : 0 ≤ c)
    (h_base : g0 0 ≤ ga 0)
    (h_cont : ContinuousOn (fun t => ga t - g0 t) (Set.Icc 0 c))
    (h_deriv : ∀ t ∈ Set.Ioo 0 c,
      HasDerivAt (fun s => ga s - g0 s) ((v0 t) ^ 2 + (p0 t) ^ 2 - (u0 t) ^ 2) t)
    (h_trace : ∀ t ∈ Set.Ioo 0 c, 0 ≤ u0 t ∧ u0 t ≤ p0 t) :
    g0 c ≤ ga c := by
  let Δ : ℝ → ℝ := fun t => ga t - g0 t
  have hmono : MonotoneOn Δ (Set.Icc 0 c) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc 0 c) h_cont
    · intro t ht
      rw [interior_Icc] at ht
      exact (h_deriv t ht).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Icc] at ht
      rw [(h_deriv t ht).deriv]
      rcases h_trace t ht with ⟨hu0, hup⟩
      have hsq : (u0 t) ^ 2 ≤ (p0 t) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (v0 t)]
  have h0c : Δ 0 ≤ Δ c := hmono (Set.left_mem_Icc.mpr hc) (Set.right_mem_Icc.mpr hc) hc
  dsimp [Δ] at h0c
  linarith

/-- Step 3: For an `M`-Lipschitz convex potential `V` on `[-1, 1]`, a zero-mean density
difference `f` with sign pattern `(+, -, +)` across `x1 < x2`, and the affine chord
`m * x + q` through `(x1, V x1)` and `(x2, V x2)`, the slope is feasible (`|m| ≤ M`),
`(V x - (m * x + q)) * f x ≥ 0` everywhere on `[-1, 1]`, and the descent derivative
`-(∫_{-1}^1 (V x - (m * x + q)) * f x dx) - ε` is strictly negative. -/
theorem convex_chord_descent
    (V f : ℝ → ℝ) (M ε x1 x2 m q : ℝ)
    (hε : 0 < ε)
    (hx1 : -1 ≤ x1) (hx12 : x1 < x2) (hx2 : x2 ≤ 1)
    (hm : m = (V x2 - V x1) / (x2 - x1))
    (hq : q = V x1 - m * x1)
    (hV_conv : ConvexOn ℝ (Set.Icc (-1 : ℝ) 1) V)
    (hV_lip : ∀ x ∈ Set.Icc (-1 : ℝ) 1, ∀ y ∈ Set.Icc (-1 : ℝ) 1,
      |V x - V y| ≤ M * |x - y|)
    (hf_int : IntervalIntegrable (fun x => (V x - (m * x + q)) * f x)
      MeasureTheory.volume (-1) 1)
    (hf_sign : ∀ x ∈ Set.Icc (-1 : ℝ) 1,
      ((x < x1 ∨ x2 < x) → 0 ≤ f x) ∧ (x1 ≤ x ∧ x ≤ x2 → f x ≤ 0)) :
    |m| ≤ M ∧
    (∀ x ∈ Set.Icc (-1 : ℝ) 1, 0 ≤ (V x - (m * x + q)) * f x) ∧
    -(∫ x in (-1 : ℝ)..1, (V x - (m * x + q)) * f x) - ε < 0 := by
  have _ := hf_int
  have hx1_mem : x1 ∈ Set.Icc (-1 : ℝ) 1 := ⟨hx1, le_trans (le_of_lt hx12) hx2⟩
  have hx2_mem : x2 ∈ Set.Icc (-1 : ℝ) 1 := ⟨le_trans hx1 (le_of_lt hx12), hx2⟩
  have hdx_pos : 0 < x2 - x1 := sub_pos.mpr hx12
  have hm_bound : |m| ≤ M := by
    have hlip := hV_lip x2 hx2_mem x1 hx1_mem
    rw [abs_of_pos hdx_pos] at hlip
    rw [hm, abs_div, abs_of_pos hdx_pos]
    exact (div_le_iff₀ hdx_pos).mpr hlip
  have hprod_nonneg : ∀ x ∈ Set.Icc (-1 : ℝ) 1, 0 ≤ (V x - (m * x + q)) * f x := by
    intro x hx
    have hsign := hf_sign x hx
    have hm_def : m * (x2 - x1) = V x2 - V x1 := by
      rw [hm]
      field_simp [ne_of_gt hdx_pos]
    have hq_def : q = V x1 - m * x1 := hq
    rcases lt_trichotomy x x1 with hx_lt1 | hx_eq1 | hx_gt1
    · have hf_nonneg : 0 ≤ f x := hsign.1 (Or.inl hx_lt1)
      have hconv_val : 0 ≤ V x - (m * x + q) := by
        let t : ℝ := (x1 - x) / (x2 - x)
        have hdx2x_pos : 0 < x2 - x := by linarith
        have ht_pos : 0 < t := div_pos (by linarith) hdx2x_pos
        have h1mt_eq : 1 - t = (x2 - x1) / (x2 - x) := by
          dsimp [t]
          rw [one_sub_div (ne_of_gt hdx2x_pos)]
          ring
        have h1mt_pos : 0 < 1 - t := by
          rw [h1mt_eq]
          exact div_pos hdx_pos hdx2x_pos
        have ht_sum : (1 - t) + t = 1 := by ring
        have hcomb : (1 - t) • x + t • x2 = x1 := by
          rw [smul_eq_mul, smul_eq_mul, h1mt_eq]
          dsimp [t]
          field_simp [ne_of_gt hdx2x_pos]
          ring
        have hcv := hV_conv.2 hx hx2_mem (le_of_lt h1mt_pos) (le_of_lt ht_pos) ht_sum
        rw [hcomb, smul_eq_mul, smul_eq_mul, h1mt_eq] at hcv
        have hcv_mul : (x2 - x) * V x1 ≤ (x2 - x1) * V x + (x1 - x) * V x2 := by
          dsimp [t] at hcv
          have := mul_le_mul_of_nonneg_left hcv (le_of_lt hdx2x_pos)
          field_simp [ne_of_gt hdx2x_pos] at this
          linarith
        have hdiff_eq : (x2 - x1) * (V x - (m * x + q)) =
            (x2 - x1) * V x + (x1 - x) * V x2 - (x2 - x) * V x1 := by
          rw [hq_def]
          calc
            (x2 - x1) * (V x - (m * x + (V x1 - m * x1)))
              = (x2 - x1) * V x - (x2 - x1) * V x1 + (m * (x2 - x1)) * (x1 - x) := by ring
            _ = (x2 - x1) * V x - (x2 - x1) * V x1 + (V x2 - V x1) * (x1 - x) := by rw [hm_def]
            _ = (x2 - x1) * V x + (x1 - x) * V x2 - (x2 - x) * V x1 := by ring
        have hnonneg_mul : 0 ≤ (x2 - x1) * (V x - (m * x + q)) := by linarith
        exact nonneg_of_mul_nonneg_right hnonneg_mul hdx_pos
      exact mul_nonneg hconv_val hf_nonneg
    · rw [hx_eq1, hq_def]
      have hzero : V x1 - (m * x1 + (V x1 - m * x1)) = 0 := by ring
      rw [hzero, zero_mul]
    · rcases lt_trichotomy x x2 with hx_lt2 | hx_eq2 | hx_gt2
      · have hf_nonpos : f x ≤ 0 := hsign.2 ⟨le_of_lt hx_gt1, le_of_lt hx_lt2⟩
        have hconv_val : V x - (m * x + q) ≤ 0 := by
          let t : ℝ := (x - x1) / (x2 - x1)
          have ht_pos : 0 < t := div_pos (by linarith) hdx_pos
          have h1mt_eq : 1 - t = (x2 - x) / (x2 - x1) := by
            dsimp [t]
            rw [one_sub_div (ne_of_gt hdx_pos)]
            ring
          have h1mt_pos : 0 < 1 - t := by
            rw [h1mt_eq]
            exact div_pos (by linarith) hdx_pos
          have ht_sum : (1 - t) + t = 1 := by ring
          have hcomb : (1 - t) • x1 + t • x2 = x := by
            rw [smul_eq_mul, smul_eq_mul, h1mt_eq]
            dsimp [t]
            field_simp [ne_of_gt hdx_pos]
            ring
          have hcv := hV_conv.2 hx1_mem hx2_mem (le_of_lt h1mt_pos) (le_of_lt ht_pos) ht_sum
          rw [hcomb, smul_eq_mul, smul_eq_mul, h1mt_eq] at hcv
          have hrhs : ((x2 - x) / (x2 - x1)) * V x1 + t * V x2 = m * x + q := by
            dsimp [t]
            rw [hq_def]
            field_simp [ne_of_gt hdx_pos]
            have hstep : (x2 - x) * V x1 + (x - x1) * V x2 =
                (x2 - x1) * V x1 + (V x2 - V x1) * (x - x1) := by ring
            rw [hstep, ← hm_def]
            ring
          linarith
        exact mul_nonneg_of_nonpos_of_nonpos hconv_val hf_nonpos
      · rw [hx_eq2, hq_def]
        have hzero : V x2 - (m * x2 + (V x1 - m * x1)) = 0 := by
          have hstep : V x2 - (m * x2 + (V x1 - m * x1)) = (V x2 - V x1) - m * (x2 - x1) := by ring
          rw [hstep, ← hm_def, sub_self]
        rw [hzero, zero_mul]
      · have hf_nonneg : 0 ≤ f x := hsign.1 (Or.inr hx_gt2)
        have hconv_val : 0 ≤ V x - (m * x + q) := by
          let t : ℝ := (x2 - x1) / (x - x1)
          have hdx_x1_pos : 0 < x - x1 := by linarith
          have ht_pos : 0 < t := div_pos hdx_pos hdx_x1_pos
          have h1mt_eq : 1 - t = (x - x2) / (x - x1) := by
            dsimp [t]
            rw [one_sub_div (ne_of_gt hdx_x1_pos)]
            ring
          have h1mt_pos : 0 < 1 - t := by
            rw [h1mt_eq]
            exact div_pos (by linarith) hdx_x1_pos
          have ht_sum : (1 - t) + t = 1 := by ring
          have hcomb : (1 - t) • x1 + t • x = x2 := by
            rw [smul_eq_mul, smul_eq_mul, h1mt_eq]
            dsimp [t]
            field_simp [ne_of_gt hdx_x1_pos]
            ring
          have hcv := hV_conv.2 hx1_mem hx (le_of_lt h1mt_pos) (le_of_lt ht_pos) ht_sum
          rw [hcomb, smul_eq_mul, smul_eq_mul, h1mt_eq] at hcv
          have hcv_mul : (x - x1) * V x2 ≤ (x - x2) * V x1 + (x2 - x1) * V x := by
            dsimp [t] at hcv
            have := mul_le_mul_of_nonneg_left hcv (le_of_lt hdx_x1_pos)
            field_simp [ne_of_gt hdx_x1_pos] at this
            linarith
          have hdiff_eq : (x2 - x1) * (V x - (m * x + q)) =
              (x - x2) * V x1 + (x2 - x1) * V x - (x - x1) * V x2 := by
            rw [hq_def]
            calc
              (x2 - x1) * (V x - (m * x + (V x1 - m * x1)))
                = (x2 - x1) * V x - (x2 - x1) * V x1 - (m * (x2 - x1)) * (x - x1) := by ring
              _ = (x2 - x1) * V x - (x2 - x1) * V x1 - (V x2 - V x1) * (x - x1) := by rw [hm_def]
              _ = (x - x2) * V x1 + (x2 - x1) * V x - (x - x1) * V x2 := by ring
          have hnonneg_mul : 0 ≤ (x2 - x1) * (V x - (m * x + q)) := by linarith
          exact nonneg_of_mul_nonneg_right hnonneg_mul hdx_pos
        exact mul_nonneg hconv_val hf_nonneg
  have hint_nonneg : 0 ≤ ∫ x in (-1 : ℝ)..1, (V x - (m * x + q)) * f x := by
    apply intervalIntegral.integral_nonneg (by norm_num)
    exact hprod_nonneg
  exact ⟨hm_bound, hprod_nonneg, by linarith⟩

end MidpointDeltaGap
