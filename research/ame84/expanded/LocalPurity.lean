import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Data.Complex.Basic

/-- Algebraic core of purity invariance under local unitary conjugation.
For a unitary U, take V = conjugateTranspose U. This does NOT prove AME existence. -/
theorem local_conjugation_preserves_trace_square
    {n : Type*} [Fintype n] [DecidableEq n]
    (U V rho : Matrix n n ℂ) (h : V * U = 1) :
    Matrix.trace ((U * rho * V) * (U * rho * V)) = Matrix.trace (rho * rho) := by
  have hp : (U * rho * V) * (U * rho * V) = U * (rho * rho) * V := by
    calc
      _ = U * rho * (V * U) * rho * V := by simp only [Matrix.mul_assoc]
      _ = _ := by simp only [h, Matrix.mul_one, Matrix.mul_assoc]
  rw [hp, Matrix.trace_mul_comm (U * (rho * rho)) V]
  rw [← Matrix.mul_assoc, h, Matrix.one_mul]

#print axioms local_conjugation_preserves_trace_square
