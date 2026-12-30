# Positivity of a delayed SIR model: statements and proofs

Cyrus White (whiteshade15). Prepared with the help of an AI system (Claude). Hand-written proofs, checked by two separate AI reviewers with their own programs; not reviewed by a specialist, not formalised.

Source of the question: R. Altmann, A. Rupp, "Positivity of an SIR model with delay", [arXiv:2612.20985v1](https://arxiv.org/abs/2612.20985) (13 December 2026), Section 5, called [AR] below. Statements marked "numerical" are floating-point observations, not proofs.

## 1. Model and notation

    S'(t) = Λ − β S(t−τ) I(t−τ) − μ_S S(t),     I'(t) = β S(t−τ) I(t−τ) − (γ+μ_I) I(t),     τ > 0,

with Λ, β > 0 (except where Λ = 0 is stated) and continuous histories S > 0, I > 0 on [−τ, 0]. Put a = μ_S > 0, b = γ+μ_I > 0, ρ = b/a, r = max(ρ, 1/ρ), R0 = βΛ/(ab). The removed class satisfies R' = γI − μ_R R, is decoupled, and stays non-negative when I > 0 and R(0) ≥ 0; μ_R = 0 and μ_I = 0 are allowed.

"Positive" means S > 0 and I > 0 for all t ≥ 0. While S, I > 0 on [−τ, t−τ] we have I' ≥ −bI, hence I(t) > 0. So positivity can only be lost at a first zero of S. Solutions exist for all t (method of steps, linear equations on each step).

Known [AR, Theorem 2]: positivity for every τ if Λβ ≤ 4μ², μ = min(μ_S, μ_I, μ_R), and N = S+I+R < 2√(Λ/β) on the history. [AR] conjecture, from a formal τ → ∞ argument, the obstruction Λβ ≤ 4μ_S(γ+μ_I), i.e. R0 ≤ 4.

## 2. Theorem A (every delay, comparable rates)

Let h(r) = (1+r)^{1+1/r}/r and M = 1/h(r). Units: s = aS/Λ, i = bI/Λ, u = R0 s i, so that s' = a(1 − u(t−τ) − s), i' = b(u(t−τ) − i).

**Theorem A.** Let δ = max(s(0)−1, 0), i0 = i(0). If u ≤ 1 on [−τ, 0] and R0 (M + δ + i0(1+δ)) ≤ 1, the solution is positive for all t ≥ 0. In particular, R0 < h(r) suffices for every delay when s(0) ≤ 1 and the history of I is small enough.

**Lemma.** Let v be measurable with values in [0,1], x' = a(v−x), y' = b(v−y), x(0) = y(0) = 0. Then (1−x)y ≤ M.

*Proof.* Case b ≥ a, r = b/a. Let z = 1−x ∈ (0,1] and D = 1 − y − z^r. Since z' = a(1−v) − az and ra = b,
D' = b(1−v) − b(1−y) − b(1−v)z^{r−1} + b z^r = −bD + b(1−v)(1−z^{r−1}) ≥ −bD, and D(0) = 0, so D ≥ 0. Hence zy ≤ z(1−z^r), whose maximum, at z^r = 1/(1+r), is (1+r)^{−1/r} r/(1+r) = M.
Case b < a, r = a/b. D = x − y^r satisfies D' = a(v−x) − a y^{r−1}(v−y) = −aD + av(1−y^{r−1}) ≥ −aD, so y^r ≤ x and (1−x)y ≤ y(1−y^r) ≤ M. ∎

*Proof of Theorem A.* Induction on [kτ, (k+1)τ]: v(t) = u(t−τ) ∈ [0,1]. By linearity 1−s = (1−s(0))e^{−at} + x_0 and i = i0 e^{−bt} + y_0, with (x_0, y_0) the solution of the lemma. So s ≤ 1−x_0+δ, i ≤ y_0+i0, and s i ≤ (1−x_0)y_0 + δy_0 + i0(1−x_0+δ) ≤ M + δ + i0(1+δ), i.e. u ≤ 1. Also s' ≥ −as, so s > 0. ∎

*Comparison with [AR].* μ ≤ min(a,b) gives 4μ²/(ab) ≤ 4/r. For r ≥ 1, (1+r)^{1+1/r} ≥ 4: equality at r = 1, and its logarithm has derivative 1/r − ln(1+r)/r² ≥ 0. So the parameter condition of [AR] implies R0 ≤ h(r), strictly if r > 1. The history conditions are not comparable, and the limit case a = b, R0 = 4, allowed by [AR, Theorem 2], is not covered here. Theorem A does not contain their theorem.

## 3. Theorem B (R0 > 4, made rigorous)

The argument is the formal one of [AR, Section 4.2]; only the rigorous form is added.

**Theorem B.** If R0 > 4 there are constant histories with S+I < 2√(Λ/β), and τ*, such that for every τ ≥ τ* S takes negative values before or at t = 2τ.

*Proof.* Take S = I = √(Λ/(2β)); then u = 1/2 and S+I = √2 √(Λ/β). On [0,τ], s and i tend to 1/2 exponentially at rates independent of τ, so |u(t) − R0/4| ≤ Ce^{−ct} on [0,τ] with C, c > 0 independent of τ. By the variation of constants formula, valid whatever the sign of S,
s(2τ) = e^{−aτ}s(τ) + 1 − e^{−aτ} − a∫_τ^{2τ} e^{−a(2τ−t)} u(t−τ) dt → 1 − R0/4 < 0 as τ → ∞. ∎

## 4. Theorem E (every delay, epidemic regime)

Units: S and I divided by Λ/a. Then S' = a(1−S) − p, I' = p − bI, p(t) = bR0 S(t−τ)I(t−τ). Let δ = max(S(0)−1, 0), σ = max(1−S(0), 0), ε = I(0), η = τ sup_{[−τ,0]} bR0 S I.

**Theorem E.** Suppose ρ = b/a > 1/2 and

    (★)   η + σ + R0[(δ+ε) + (δ+ε)²/2] < 1 − R0 ρ/(2ρ−1).

Then the solution is positive for all t ≥ 0. In particular, starting from S(0) = Λ/a (disease-free level) with R0 < 2 − a/b, positivity holds for all time once the initial infection is small enough; how small depends on τ through η. An S(0) far from Λ/a can violate (★).

*Without demography* (Λ = a = 0, first wave): use S(0) as unit instead of Λ/a, R0 = βS(0)/b, and below a = 0, w = 1, with ρ/(2ρ−1) replaced by 1/2. The condition becomes η + R0(ε+ε²/2) < 1 − R0/2, which requires R0 < 2.

**Identity.** With w = e^{at},

    b∫_0^T wSI = a∫_0^T w[S − S²/2 + I − (ρ−1/2)I²] + (S(0)+ε)²/2 − w(T)(S(T)+I(T))²/2.

*Proof.* bI = p − I' and (wS)' = w(a−p). So ∫wSp = a∫wS − ∫S(wS)' = a∫w(S−S²/2) − [wS²/2], and −∫wSI' = −[wSI] + a∫wI − ∫wpI with ∫wpI = ∫w(II'+bI²) = [wI²/2] − (a/2)∫wI² + b∫wI². Add. ∎

*Proof of Theorem E.* Suppose S vanishes and let t0 be its first zero. Put c = ρ/(2ρ−1) ≥ 1/2. Integrating (wS)': ∫_0^{t0} wp = e^{at0} − (1−S(0)).
- If t0 ≤ τ: ∫_0^{t0} wp ≤ e^{at0}η, so e^{at0}(1−η) ≤ 1−S(0). But 1−η > σ ≥ 1−S(0) and 1−η > 0 by (★), so e^{at0}(1−η) > 1−S(0): impossible.
- If t0 > τ, let T = t0−τ. Shifting time by τ, e^{at0} − (1−S(0)) = e^{aτ} bR0 ∫_{−τ}^T wSI. The part over [−τ,0] is at most e^{aτ}η, so e^{aT} ≤ σ + η + R0 b∫_0^T wSI. Since S−S²/2 ≤ 1/2 and I−(ρ−1/2)I² ≤ 1/(4ρ−2), with sum c, the identity gives b∫_0^T wSI ≤ c(e^{aT}−1) + (1+δ+ε)²/2 ≤ c e^{aT} + (δ+ε) + (δ+ε)²/2. Hence e^{aT}(1−cR0) ≤ σ + η + R0[(δ+ε)+(δ+ε)²/2] < 1−cR0, a contradiction because e^{aT} ≥ 1 and 1−cR0 > 0. ∎

## 5. Theorem C (the constant 2 is optimal)

**Theorem C.** Let R0 ≥ 2 and c > 0. There is ρ0 such that for every ρ = b/a ≥ ρ0, with τ = 1/√(ab), the solution with constant history S = Λ/a, I = (Λ/a)c/(bτ) takes negative values of S.

In the units of Theorem E this history has S(0) = 1, ε = c/(bτ) → 0 and η = R0 c, as small as desired. So no condition "R0 ≤ C and η ≤ η0" with C ≥ 2 and η0 > 0 is sufficient for all parameters and delays, while for R0 < 2 Theorem E gives positivity once c is small and ρ large. In this precise sense 2 is the exact constant as b/a → ∞. [AR] already observed numerically that R0 ≤ 4 is not sufficient at finite delay.

Limits: ρ0 depends on c. For large ρ this history violates N < 2√(Λ/β), as the disease-free state itself does.

*Proof.* Measure time in units of τ: α = aτ = ρ^{−1/2} → 0, κ = bτ = ρ^{1/2} → ∞, V = κI:
S' = α(1−S) − p, V' = κ(p−V), p(t) = R0 S(t−1)V(t−1), history S = 1, V = c.

*Limit.* Let S_*' = −p_*, S_*(0) = 1, p_* = R0 c on (0,1], p_*(t) = R0 S_*(t−1)p_*(t−1) for t > 1. On each [0,n], S → S_* uniformly, p → p_* in L¹ and p stays bounded. Induction: if p → p_* in L¹(0,n) and is bounded, then V = e^{−κt}c + κe^{−κ·}∗p → p_* in L¹(0,n) (approximate identity) and is bounded, and S → S_* uniformly on [0,n], so p → p_* in L¹(n,n+1).

*S_* becomes strictly negative.* Otherwise S_* ≥ 0, so p_* ≥ 0, S_* decreases to some L ∈ [0,1), and ∫_0^∞ p_* = 1−L. But ∫_1^∞ p_* = R0∫_0^∞ S_* p_* = −R0∫_0^∞ S_* S_*' = R0(1−L²)/2. So 1−L = R0 c + R0(1−L)(1+L)/2 ≥ R0 c + (1−L), absurd. Hence S_*(t1) < 0 at some finite t1, and S(t1) < 0 for ρ large. ∎

## 6. Theorem D (a criterion involving τ, any R0)

Original units, a > 0. Let N̄ = max(sup_{[−τ,0]}(S+I), Λ/min(a,b)); if Λ = a = 0, let N̄ = sup_{[−τ,0]}(S+I).

**Theorem D.** If S(θ) ≤ S(0) on [−τ,0] and (a + eβN̄)τ ≤ 1, the solution is positive for all t ≥ 0.

*Proof.* Suppose S vanishes, first at t*. On [0,t*), (S+I)' ≤ Λ − min(a,b)(S+I), so I ≤ N̄. Let q(t) = S(t−τ)/S(t); q(0) ≤ 1. If q reaches e on [0,t*), let t1 be the first time. On [0,t1], S'/S = Λ/S − a − βI(t−τ)q ≥ −(a+eβN̄) ≥ −1/τ, and the first inequality is strict before t1. If t1 ≤ τ, q(t1) ≤ S(0)/S(t1) < e^{t1/τ} ≤ e; if t1 > τ, q(t1) < e: contradiction. So q < e and S'/S ≥ −1/τ on [0,t*), which excludes S(t*) = 0. ∎

This resembles 1/e-type non-oscillation criteria for delay equations; I have not consulted a source for that comparison.

## 7. What is known now, and what stays open

Starting near the disease-free state (S ≈ Λ/a, infection small enough):
- positive for all time, whatever the delay, if R0 < max(h(r), 2 − a/b) (Theorems A and E); for E the admissible initial infection shrinks as τ grows;
- positive for any R0 if (a + eβN̄)τ ≤ 1 and S(θ) ≤ S(0) on the history (Theorem D);
- positivity can fail for R0 ≥ 2: for each fixed infection level η > 0, it fails with τ = 1/√(ab) once b/a is large enough, depending on R0 and η (Theorem C).

From some other histories, not close to the disease-free state, positivity fails for every R0 > 4 at large τ (Theorem B).

**Open:** the exact threshold at fixed b/a, and a sharp criterion involving τ, which [AR] ask for. At b/a = 1, Theorem A covers R0 < 4 and Theorem B gives failure above 4, but only from its own histories.

Numerical only: smallest R0 at which S became negative, over 14 delays and small initial infection (`verify.py`; in brackets, the first reviewer's own integrator with its own search over delays):

| b/a | loss observed from | guaranteed below |
|---|---|---|
| 2 | 3.735 (3.733) | 2.598 |
| 10 | 2.876 (2.876) | 1.900 |
| 100 | 2.292 (2.291) | 1.990 |

**The data sets of [AR] are not covered at the delays they use.** Theorem E needs R0 < 1.99973 for their Ebola set, where R0 = 2.0, and their COVID-19 set has R0 ≈ 3.06. With S+I ≤ 1 on the history, Theorem D covers only delays up to about 1.839 days (Ebola) and 0.919 days (COVID-19), against 10 and 5 days.
