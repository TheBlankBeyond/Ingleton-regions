# Verification

The six principal theorems have analytical proofs. An independent AI-based review reconstructed the decisive dependencies and returned a pass with required corrections. The corrections repaired misnumbered literal expressions and clarified the scope of appendix verification. Additional assertions and derivations introduced during final preparation received a targeted internal analytical check. The paper has received neither human peer review nor manuscript-wide formal verification.

| Scope | Mathematical basis | Review and reproduction |
|---|---|---|
| Theorems 1–2, support, and rigidity | Analytical proof including unrestricted finite support, compactness, and staircase exclusion | Independent AI-based analytical reconstruction. Witness and numerical searches corroborate the proof. |
| Theorem 3 and Conjecture 3 | Analytical proof, with prior qualitative implication credited | Independent AI-based analytical reconstruction. Two limited Lean files establish selected finite rectangle and product-mixture lemmas. |
| Theorem 4 | Analytical proof of normalized AND-cost monotonicity and true midpoint maximality | Independent AI-based analytical reconstruction. A historical interval calculation is corroborative. |
| Theorems 5–6 | Analytical clipping, entropy, and posterior-likelihood arguments | Independent AI-based analytical reconstruction, with numerical witnesses as corroboration. |
| Appendix A | Analytical fixed one-sided channel reduction | Independent AI-based analytical check of the one-sided argument. |
| Appendix B.1 | Mathematical reduction plus directed-rounding Arb coverage for the likelihood bound and its coercivity | Independent computational reproduction. Final preparation added an internal audit of root enclosure, derivative and symmetry reductions, subdivision, and singular cases. |
| Appendix B.2 | Analytical implication from B.1 coercivity and class rounding, with analytical sharpness witness | The external AI referee classified this as plausible with verification incomplete. Final preparation independently reconstructed the implication and internally audited the computational dependency. |
| Appendix C | Analytical product-box and rare-state grouped-exponent arguments | Independent AI-based review of the multiobserver material. The general unbalanced constant remains open. |
| Appendix D.1 | Analytical expansion along moving endpoint splits | Independent AI-based analytical reconstruction. |
| Appendix D.2 | Analytical expansion and controlled remainder at fixed interior splits | Independent high-precision numerical review, followed by targeted internal analytical derivation. |
| Appendix E | Analytical Bayes-overlap lower bound and matching corner construction | Independent AI-based lower-bound check and partial symbolic construction review. Final preparation supplied a uniform mixed-derivative and inversion argument for E.2. |

The public driver checks finite witnesses, interval certificates, numeric candidate bounds, and independent arithmetic spot checks. The last numerical witness grid is optional. Libraries and the Linux Lean executable are external dependencies. No Lean claims extend beyond the declarations in the supplied source files.

The build compiles native `amsart` LaTeX directly. Three regression tests check literal constants and function arguments, asymptotic notation, theorem and bibliography structure, and actual label renumbering under insertion of a numbered equation. The converged build checks the log for unresolved references, missing characters, and overfull boxes. All pages of the release candidate were inspected.

The historical full suite and the clean standalone release suite each reproduced 15 checks including both limited Lean checks. The archival sanitized baseline reproduced 11 additional driver steps. The supplemental script also passed exact algebraic checks and an asymmetric-rate numerical stress check. An independently reproduced interval result is distinguished from the internal inspection of the certificate implementation.
