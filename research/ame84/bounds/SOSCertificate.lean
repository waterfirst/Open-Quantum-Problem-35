import Mathlib.Tactic.Linarith
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/- A conditional certificate checker, NOT an AME nonexistence proof.
The missing ingredients are actual g,h,epsilon and a proved polynomial identity,
plus the bridge from normalized AME states to P x = 0. -/
theorem sos_excludes_zero_on_constraint
    {X : Type*} {ι : Type*} [Fintype ι]
    (P C h : X → ℝ) (g : ι → X → ℝ) (ε : ℝ)
    (hε : 0 < ε)
    (certificate : ∀ x, P x - ε = (∑ i, (g i x)^2) + h x * C x) :
    ¬ ∃ x, C x = 0 ∧ P x = 0 := by
  rintro ⟨x, hc, hp⟩
  have hs : 0 ≤ ∑ i, (g i x)^2 :=
    Finset.sum_nonneg (fun i _ => sq_nonneg (g i x))
  have hid := certificate x
  rw [hc, hp] at hid
  nlinarith

#print axioms sos_excludes_zero_on_constraint
