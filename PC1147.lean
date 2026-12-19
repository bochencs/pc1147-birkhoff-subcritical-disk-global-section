import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Phase velocity and inversion of the Fourier blocks. All coordinates are real. -/

namespace DiskSection

/-- Complex multiplication in the angular numerator. -/
theorem phase_product (a b x y X Y p q : ℝ) :
    (a*x-b*y)*(a*(X*y+Y*x+q)+b*(X*x-Y*y+p)) -
    (a*y+b*x)*(a*(X*x-Y*y+p)-b*(X*y+Y*x+q)) =
    (a^2+b^2)*(Y*(x^2+y^2)+x*q-y*p) := by ring

/-- The Riccati derivative at u=(P+x,Q+y) is compared with the
periodic graph (P,Q). The two binding equations cancel the zeroth
order terms exactly, leaving the quadratic rotation and variations. -/
theorem phase_reduction (P Q x y k k₀ g g₀ h h₀ Pt Qt : ℝ)
    (hx : -k₀*Q - P^2 + Q^2 - g₀ - 2*Q*Pt = 0)
    (hy : k₀*P - 2*P*Q - h₀ - 2*Q*Qt = 0) :
    (Q+y)*(x^2+y^2) +
      x*(k*(P+x)-h-2*(P+x)*(Q+y)-2*(Q+y)*Qt) -
      y*(-k*(Q+y)-g-(P+x)^2+(Q+y)^2-2*(Q+y)*Pt) =
    (k-Q)*(x^2+y^2) +
      x*((k-k₀)*P-(h-h₀)-2*y*Qt) -
      y*(-(k-k₀)*Q-(g-g₀)-2*y*Pt) := by
  linear_combination x*hy - y*hx

/-- Nonzero Fourier determinant gives a unique solution in each mode. -/
theorem mode_inverse (n L D F H U V : ℝ) (hd : n^2-L*D ≠ 0) :
    n*U-L*V = F ∧ D*U-n*V = H ↔
      U = (n*F-L*H)/(n^2-L*D) ∧ V = (D*F-n*H)/(n^2-L*D) := by
  constructor
  · rintro ⟨hF,hH⟩
    constructor
    · apply (eq_div_iff hd).2
      linear_combination n*hF - L*hH
    · apply (eq_div_iff hd).2
      linear_combination D*hF - n*hH
  · rintro ⟨rfl,rfl⟩
    constructor
    · rw [← mul_div_assoc, ← mul_div_assoc, ← sub_div, div_eq_iff hd]
      ring
    · rw [← mul_div_assoc, ← mul_div_assoc, ← sub_div, div_eq_iff hd]
      ring

/-- The radial Kepler coefficient is increasing. -/
theorem radial_monotone (t u : ℝ) (ht : 0 ≤ t) (hu : t ≤ u) :
    (3+t)^2 / (3*(6+t)) ≤ (3+u)^2 / (3*(6+u)) := by
  apply (div_le_div_iff₀ (by linarith) (by linarith)).2
  have h : 0 ≤ 27+6*t+6*u+t*u := by nlinarith
  linarith only [mul_nonneg (sub_nonneg.mpr hu) h]


/-- The cost in the outer test must use the entire enclosing interval,
including variation of the center of the velocity graph. -/
theorem interval_cost (l u ξ p q weight : ℝ) (hξ : -1 ≤ ξ)
    (hl : 0 ≤ weight) (hu : weight ≤ 1)
    (hleft : ξ*l^2+p*l+q+((u-l)/2)^2 < 0)
    (hright : ξ*u^2+p*u+q+((u-l)/2)^2 < 0) :
    let w := (1-weight)*l + weight*u
    ξ*w^2+p*w+q < 0 := by
  dsimp
  let L := ξ*l^2+p*l+q+((u-l)/2)^2
  let R := ξ*u^2+p*u+q+((u-l)/2)^2
  have hm : (1-weight)*L + weight*R < 0 := by
    rcases eq_or_lt_of_le hl with h | h
    · subst weight
      simpa [L] using hleft
    · exact add_neg_of_nonpos_of_neg
        (mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hu) hleft.le)
        (mul_neg_of_pos_of_neg h hright)
  have he : 0 ≤ (ξ+1)*weight*(1-weight)*(u-l)^2 :=
    mul_nonneg (mul_nonneg (mul_nonneg (by linarith) hl)
      (sub_nonneg.mpr hu)) (sq_nonneg _)
  dsimp [L,R] at hm
  linarith only [hm, he, sq_nonneg ((weight-1/2)*(u-l))]

/-- Square completion controlling the radial term in the inner phase test.
The input c bounds |delta| plus twice the radial graph coefficient. -/
theorem inner_quadratic (x y P Q c b q : ℝ)
    (hq : 0 < q) (hQ : q ≤ Q) (hb : b^2 = x^2+y^2)
    (hlinear : -y*(x^2+y^2+2*P*x) ≤ c*b*|y|) :
    -y*(x^2+y^2+2*P*x+2*Q*y) ≤ c^2/(8*q)*(x^2+y^2) := by
  rw [← hb] at hlinear ⊢
  rw [div_mul_eq_mul_div]
  apply (le_div_iff₀ (by linarith : 0 < 8*q)).mpr
  have h : -y*(b^2+2*P*x+2*Q*y) ≤ c*b*|y|-2*q*y^2 := by
    linarith only [hlinear, mul_nonneg (sub_nonneg.mpr hQ) (sq_nonneg y)]
  have hsq := sq_nonneg (c*b-4*q*|y|)
  rw [sub_sq, mul_pow (4*q), sq_abs] at hsq
  linarith only [hsq, mul_le_mul_of_nonneg_right h (by linarith : 0 ≤ 8*q)]

#print axioms interval_cost
#print axioms inner_quadratic
#print axioms phase_product
#print axioms phase_reduction
#print axioms mode_inverse
#print axioms radial_monotone

end DiskSection

