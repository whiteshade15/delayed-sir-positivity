# When does a delayed SIR model keep positive populations?

Cyrus White (whiteshade15), 30 December 2026. Prepared with the help of an AI system (Claude).

R. Altmann and A. Rupp ([arXiv:2612.20985v1](https://arxiv.org/abs/2612.20985), "Positivity of an SIR model with delay") study an SIR model whose infection term β S(t−τ)I(t−τ) is delayed in both factors. The number of susceptibles can then become negative. Their conclusion asks to narrow the gap between their sufficient condition Λβ ≤ 4μ² and the conjectured obstruction R0 ≤ 4, to prove the latter, and to find criteria suited to the epidemic regime.

**This is a partial answer.** With a = μ_S, b = γ+μ_I, R0 = βΛ/(ab), r = max(a/b, b/a):

- **Theorems A and E:** starting near the disease-free state with a small enough infection, S stays positive for all time, whatever the delay, if R0 < max((1+r)^{1+1/r}/r, 2 − a/b). For the second bound the admissible initial infection depends on the delay.
- **Theorem C:** the constant 2 is optimal as b/a → ∞: for every R0 ≥ 2 and every fixed initial infection level η > 0 (defined in PROOF.md), S becomes negative for τ = 1/√(ab) once b/a is large enough, depending on R0 and η.
- **Theorem B:** for R0 > 4 positivity fails at large delay for suitable histories (their formal argument, made rigorous).
- **Theorem D:** (a + eβN̄)τ ≤ 1 suffices for any R0, if S on the history does not exceed S(0). Here N̄ is the larger of the maximum of S+I on the history and Λ/min(a,b).

**Still open:** the exact threshold at fixed b/a, and a sharp criterion involving τ. The Ebola and COVID-19 parameter sets of the paper are not covered at the delays used there.

Exact statements and proofs: [PROOF.md](PROOF.md).

## Programs

`python3 verify.py` (numpy, scipy; fixed seed; about 20 seconds; expected output in `verify.out`). It tests the theorems in floating point on random parameters (with random histories for Theorem A only). It supports the proofs and does not replace them. `sim.py` is the integrator.

`review/` holds the programs of the first review (own integrator, optimised histories, symbolic check of the identity), with French comments.

## Review and caveats

- Two reviews by separate AI agents. The first used its own programs and found no false theorem and no counterexample, but over-wide corollaries and one ill-posed definition; these were corrected. The second rechecked every proof step of the corrected text, found no mathematical error, and asked for narrower wording in the summaries, which was applied.
- Not reviewed by a specialist, not formalised.
- Literature searched on 30 December 2026: web, arXiv, OpenAlex, GitHub, reading titles and a few abstracts. Nothing found beyond the paper; this is not a proof of novelty. Zenodo was seen only through OpenAlex; MathSciNet, zbMATH and Google Scholar were not searched.
