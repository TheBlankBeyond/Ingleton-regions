import Lean
/-
  Independent support-product rectangle lemma.
  This file formalizes only a set-theoretic step, not any entropy inequality.
-/

universe u v

/-- Two subsets have no common point. -/
def DisjointPred {α : Type u} (s t : α → Prop) : Prop :=
  ∀ x, ¬ (s x ∧ t x)

/-- Two product rectangles are disjoint exactly when at least one pair of
    their coordinate supports is disjoint. No finiteness is required. -/
theorem disjoint_product_iff {α : Type u} {β : Type v}
    (s₀ s₁ : α → Prop) (t₀ t₁ : β → Prop) :
    (∀ x y, ¬ ((s₀ x ∧ t₀ y) ∧ (s₁ x ∧ t₁ y))) ↔
      DisjointPred s₀ s₁ ∨ DisjointPred t₀ t₁ := by
  constructor
  · intro h
    cases Classical.em (DisjointPred s₀ s₁) with
    | inl hs => exact Or.inl hs
    | inr hs =>
      apply Or.inr
      intro y hy
      apply hs
      intro x hx
      exact h x y ⟨⟨hx.1, hy.1⟩, ⟨hx.2, hy.2⟩⟩
  · intro h x y hxy
    cases h with
    | inl hs => exact hs x ⟨hxy.1.1, hxy.2.1⟩
    | inr ht => exact ht y ⟨hxy.1.2, hxy.2.2⟩

/-- With two source classes, disjoint conditional-support rectangles force
    one coordinate observation to determine the class on its support. -/
theorem binary_observer_support_split {α : Type u} {β : Type v}
    (c₀ c₁ : α → Prop) (d₀ d₁ : β → Prop)
    (h : ∀ x y, ¬ ((c₀ x ∧ d₀ y) ∧ (c₁ x ∧ d₁ y))) :
    DisjointPred c₀ c₁ ∨ DisjointPred d₀ d₁ :=
  (disjoint_product_iff c₀ c₁ d₀ d₁).mp h

#print axioms disjoint_product_iff
#print axioms binary_observer_support_split
