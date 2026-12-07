import Lean

/- Nonnegative polynomial form of the weighted product-minus-mixture identity.
   Moving the cross term to the other side recovers r*s*(a1-a0)*(b1-b0)
   over any ring. This file does not formalize probabilities or entropy. -/

theorem weighted_product_mixture_identity
    (r s a₀ a₁ b₀ b₁ : Nat) :
    (r+s)*(r*a₀*b₀+s*a₁*b₁) + r*s*(a₁*b₀+a₀*b₁) =
      (r*a₀+s*a₁)*(r*b₀+s*b₁) + r*s*(a₁*b₁+a₀*b₀) := by
  simp only [Nat.mul_add, Nat.add_mul]
  simp only [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  simp only [Nat.add_assoc, Nat.add_comm, Nat.add_left_comm]

theorem fair_product_mixture_identity (a₀ a₁ b₀ b₁ : Nat) :
    2*(a₀*b₀+a₁*b₁) + (a₁*b₀+a₀*b₁) =
      (a₀+a₁)*(b₀+b₁) + (a₁*b₁+a₀*b₀) := by
  have h := weighted_product_mixture_identity 1 1 a₀ a₁ b₀ b₁
  simp only [Nat.one_mul] at h
  exact h

#print axioms weighted_product_mixture_identity
#print axioms fair_product_mixture_identity
