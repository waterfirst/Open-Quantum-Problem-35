import Mathlib.LinearAlgebra.Lagrange

/-!
For a nine-site cut, one record contains the branch constant and the nine
retained evaluations. Interpolating this record at ten distinct nodes and
evaluating at the ten distinct complementary nodes labels the column of its
unique nonzero entry. The unnormalized row inner products below are integers.
-/

namespace NineteenPartyCut

open Polynomial

variable {K : Type*} [Field K]

/-- Encode a row of values as its polynomial's evaluations on the complement. -/
noncomputable def column (rowNodes colNodes : Fin 10 → K) (row : Fin 10 → K) : Fin 10 → K :=
  fun i => (Lagrange.interpolate Finset.univ rowNodes row).eval (colNodes i)

theorem column_injective (rowNodes colNodes : Fin 10 → K)
    (hRow : Function.Injective rowNodes) (hCol : Function.Injective colNodes) :
    Function.Injective (column rowNodes colNodes) := by
  classical
  intro x y h
  have hpoly : Lagrange.interpolate Finset.univ rowNodes x =
      Lagrange.interpolate Finset.univ rowNodes y := by
    apply Polynomial.eq_of_degrees_lt_of_eval_index_eq Finset.univ hCol.injOn
    · exact Lagrange.degree_interpolate_lt x hRow.injOn
    · exact Lagrange.degree_interpolate_lt y hRow.injOn
    · intro i _
      exact congrFun h i
  funext i
  have hval := congrArg (fun p : Polynomial K => p.eval (rowNodes i)) hpoly
  simpa only [Lagrange.eval_interpolate_at_node _ hRow.injOn (Finset.mem_univ i)] using hval

/-- Tracing out the column register gives a Kronecker delta for the full row,
including its branch label. This is the counting identity before normalization. -/
theorem traced_entry [Fintype K] [DecidableEq K]
    (rowNodes colNodes : Fin 10 → K)
    (hRow : Function.Injective rowNodes) (hCol : Function.Injective colNodes)
    (x y : Fin 10 → K) :
    (∑ z : Fin 10 → K, (if column rowNodes colNodes x = z then 1 else 0 : ℕ) *
      (if column rowNodes colNodes y = z then 1 else 0 : ℕ)) =
      (if x = y then 1 else 0) := by
  classical
  simp [(column_injective rowNodes colNodes hRow hCol).eq_iff, eq_comm]

#print axioms traced_entry

end NineteenPartyCut
