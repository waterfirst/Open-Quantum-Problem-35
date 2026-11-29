import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-- Interpolating two endpoint scores above the same floor preserves the floor. -/
private theorem segment_floor {x a b floor : ℝ}
    (hx : 0 ≤ x) (hx' : x ≤ 1) (ha : floor ≤ a) (hb : floor ≤ b) :
    floor ≤ (1 - x) * a + x * b := by
  calc
    floor = (1-x)*floor + x*floor := by ring
    _ ≤ (1-x)*a + x*b := add_le_add
      (mul_le_mul_of_nonneg_left ha (sub_nonneg.mpr hx')) (mul_le_mul_of_nonneg_left hb hx)

/-- The analytic corner bound used after the stabilizer-character reduction.
    The reduction of the physical loss to this interpolant and the values
    of its four corners are inputs to the application. -/
theorem ame84_bilinear_corner_bound {u v floor a b c d : ℝ}
    (hu : 0 ≤ u) (hu' : u ≤ 1) (hv : 0 ≤ v) (hv' : v ≤ 1)
    (ha : floor ≤ a) (hb : floor ≤ b) (hc : floor ≤ c) (hd : floor ≤ d) :
    floor ≤ (1-u)*(1-v)*a + u*(1-v)*b + (1-u)*v*c + u*v*d := by
  have h := segment_floor hv hv' (segment_floor hu hu' ha hb) (segment_floor hu hu' hc hd)
  calc
    floor ≤ (1-v)*((1-u)*a+u*b) + v*((1-u)*c+u*d) := h
    _ = _ := by ring

#print axioms ame84_bilinear_corner_bound
