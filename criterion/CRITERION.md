# When finitely many levels decide positivity

Setting: residues, up to a positive factor, R_n(x) = ∏_{i=1..N}(κx/2 + g/2 + i − (N+1)/2). For the hypergeometric family N = n,
κ = n − 3m², g = 1+m²+2r. Put σ = κ − N (here −3m²), d = D−1, c(n,j) = Gegenbauer coefficient (index (D−3)/2), and

**α = (1+g+σ)/2 = 1 + r − m².**

α is the value at x = 1 of the smallest factor of R_n, so R_n(1) = (α)_N.

## 1. Results

| | Statement | Status |
|---|---|---|
| Theorem 1 | for fixed (m², r) the sign of α decides whether finitely many levels are enough, for every g ≥ 0 and D ≥ 3 | PROVED (by hand) |
| Corollary 2 | one N, locally uniform in (m², r) and valid for all D ≥ 3 at once, decides positivity | PROVED; N is not explicit |
| Theorem 3 | the same criterion for sums of such residues, read off a "symbol" E(z) | PROVED |
| Corollaries 4, 5 | satellite terms; closed-string (product) residues | PROVED |
| Proposition 6 | D_c ≤ (12+6√3+o(1)) g² | PROVED |
| Lemma 0 | a residue that vanishes at a point x₀ ≥ 1, or beyond the last Gegenbauer zero, has a negative coefficient | PROVED, one line |
| Theorem 7 | D_c grows linearly: 10 ≤ liminf D_c/g ≤ limsup D_c/g ≤ 11.06 as g → ∞ | PROVED, computer-assisted (`linear.py`, `linear_lower.log`: 192 of 192 parts) |
| Exact constant | D_c(g)/g → 11.0567, binding level ≈ 3.2 g, spin ≈ 1.5 g | NUMERICAL |

"PROVED" means a complete written argument below. It was re-derived line by line in a second pass, with separate code for the signs in 1(a), 1(b)
and for the two contour inequalities of step 6; no outside reviewer has checked it.

**Theorem 1.** Let r not be a negative integer and D ≥ 3 real.
- (a) If g ≥ 0 and α > 0, only finitely many coefficients c(n,j) are negative. More precisely, for every compact set K of (m², g, D) inside
  {g ≥ 0, α > 0, D ≥ 3} there is N(K) such that c(n,j) ≥ 0 for all n > N(K), all 0 ≤ j ≤ n and all parameters in K.
- (b) If α ≤ 0 (any g), then in every D ≥ 3 **every** level n > 3m², n ≥ 1, has a negative coefficient. For g ≥ 0, α < 0 and large n
  they include spins j ~ √μ·√n·log n for any μ > 0 with 1/Γ(α+μ) < 0.
- (c) If g < 0, c(n,n−1) < 0 at every level with κ > 0 (or c(n,n) < 0 if (1+r)_n < 0). (Known.)

So D enters only through N, and m² is not restricted to [−1, 1/3]. For r = 0 (Veneziano) the condition is −1 ≤ m² < 1.

**Lemma 0 (zero test).** Let R be a polynomial of degree N with R(x₀) = 0, x₀ ≥ x_N, where x_N is the largest zero of the degree-N Gegenbauer polynomial of
dimension D. If x₀ > x_N, or x₀ = x_N and R is not a multiple of that polynomial, then R has a negative coefficient or its leading one is ≤ 0.
*Proof.* Largest zeros increase with the degree, so C_j(x₀) ≥ 0 for j ≤ N, and C_j(x₀) > 0 except possibly at j = N, x₀ = x_N. If all coefficients were ≥ 0 and the leading one
> 0, R(x₀) = Σ c_j C_j(x₀) = 0 would force R ∝ C_N and x₀ = x_N. ∎

**Proof of 1(b).** The smallest factor of R_n vanishes at x₀ = 1 − 2α/κ ≥ 1, and all C_j(x) > 0 for x ≥ 1. If (1+r)_n < 0 then c(n,n) < 0; otherwise use Lemma 0. ∎
This settles the "islands" of arXiv:2409.09561 without any asymptotics. The Hankel analysis of step 7 is needed only to say *which* spins are negative.

**Corollary 2.** For every compact K0 inside {g ≥ 0, α > 0} there is N(K0) such that for all (m², r) in K0 and **every** D ≥ 3: the
amplitude is positive in D if and only if its levels ≤ N(K0) are. D_c is finite, and is attained whenever levels ≤ N(K0) are positive at D = 3.
There it is the minimum of finitely many roots of explicit polynomials in D, so it is an algebraic number when m² and r are rational.
*Proof.* As D → ∞, c(n,n−2) has the sign of g²/2 − (n+1)/6 (step 4), so some fixed level n* is negative for all D ≥ D*, uniformly on K0. For
3 ≤ D ≤ D* apply Theorem 1(a) on K0 × [3, D*]. Take the larger of the two levels. Positivity at D implies it at lower D ≥ 3
(connection formula), so the positive set is an interval. ∎

**Theorem 3 (symbol criterion).** Let E(z) = Σ_a w_a e^{g_a z} be a finite sum with real w_a, g_a, and
R_n = Σ_a w_a ∏_{i=1..N}(κx/2 + g_a/2 + i − (N+1)/2), κ = N+σ, n − N fixed. Put E_±(z) = (E(z) ± E(−z))/2, G_± = the largest |exponent| in E_±,
α_± = (1+σ+G_±)/2. The coefficients with N−j even (odd) are governed by E_+ (E_−). Fix D ≥ 3.
- If, for each sign, E_± is identically 0 or satisfies E_±(z) > 0 for all z > 0 and α_± > 0, then only finitely many coefficients are negative.
- If E_+(a) < 0 or E_−(a) < 0 for one a > 0, or E_± ≢ 0 has α_± < 0, then every sufficiently high level has a negative coefficient.

Not decided: a symbol that touches 0 at some a > 0 without changing sign, and α_± = 0. Theorem 1 is E = e^{gz}: E_+ = cosh gz, E_− = sinh gz.
Example: for e^{g₁z} + w e^{g₂z}, g₁ > g₂ > 0, (1+σ+g₁) > 0, the condition is w ≥ −1 exactly, since cosh g₁z/cosh g₂z increases from 1
(E_− alone would allow w ≥ −g₁/g₂). At w = −1, E_+ vanishes only at z = 0, which is allowed.

**Corollary 4 (satellites).** Γ(m²−s)Γ(m²−t)/Γ(2m²+l−s−t), l = 0, 1, 2, ..., has residue (up to a sign independent of n) with N = n−l, σ = l−3m²,
g = 1+m²−l. So only finitely many coefficients are negative in each D iff m² ≥ l−1 and m² < 1, that is l ≤ 1+m² < 2: l = 0 with −1 ≤ m² < 1, or l = 1 with
0 ≤ m² < 1. (l = 1, m² = 0 is the type-I superstring value.)

**Corollary 5 (products, closed strings).** If two families satisfy the condition of Theorem 1(a) (or 3), the products R_n⁽¹⁾R_n⁽²⁾ have
only finitely many levels with a negative coefficient in each D ≥ 3, and for hypergeometric factors one finite N decides positivity for all D ≥ 3.
*Proof.* A product of two Gegenbauer polynomials of the same index ≥ 0 expands positively, so all levels above both thresholds are positive.
For large D the coefficient of x^{2n−2} in the product decides: it is ½[(e₁+e₁')² − p₂ − p₂'] up to a positive factor, with e₁, e₁' = O(n) the sums of the
constants g/2+i−(n+1)/2 and p₂, p₂' ~ n³/12 the sums of their squares, so it is negative for large n. Then argue as in Corollary 2. ∎
Example: Virasoro–Shapiro with massless legs, Γ(−s)Γ(−t)Γ(−u)/(Γ(1+s)Γ(1+t)Γ(1+u)), s+t+u = 0, has residue ∝ [(t+1)_{n−1}]² at s = n, t = n(x−1)/2. This is the
square of the case N = n−1, σ = 1, g = 0, α = 1. The converse direction (negativity) does not transfer to products.

**Proposition 6.** For n+1 > 3g² and κ > 0, D_c ≤ 5 − 2n + 3κ²/(n+1−3g²). Taking n ≈ (3+3√3) g² gives D_c ≤ (12+6√3+o(1)) g² as
g → ∞ at fixed m². *Proof.* This is the zero in d of c(n,n−2) ∝ g²/2 + κ²/(4(n−2+d/2)) − (n+1)/6. ∎ (n = 2, m² = −1, g = 0 gives 26.)

## 2. Notation for the proof

ν = j+d/2−1 ≥ 0, y = ν/κ, k = N−j, S(z) = E_±(z) with the sign (−1)^k (for Theorem 1: cosh gz, or sinh(gz)/g, which is z at g = 0; the factor
g ≥ 0 is split off). Write n for N. Only levels with κ > 0 matter; the others are finitely many. For α > 0, g ≥ 0 we have 2+3r = α+g > 0, so (1+r)_n > 0. By PROOF.md step 1,

c(n,j) = positive · T, T = [z^k] S(z) (z/sinh z)^{n+1} Φ(κz), Φ(Z) = ₀F₁(;ν+1;Z²/4) = Γ(ν+1)(Z/2)^{−ν} I_ν(Z).

**Reduction to sequences.** If 1(a) fails there are n → ∞, spins j and parameters in K with T < 0. Pass to a subsequence along which the parameters converge (stars denote limits)
and one of these holds:
- A: k is constant;
- B: k → ∞ and j/n → y* with a* ≤ 5/4;
- C1: a* ≥ 5/4 (possibly ∞) and ν²/(κ log²n) → ∞;
- C2: ν²/(κ log²n) → μ* < ∞.

Here a* in [0,∞] solves y* = a*/sinh a*, a decreasing bijection. In each case T > 0 eventually, a contradiction. Overlaps (a* = 5/4) do no harm:
the strict inequalities in B and C1 hold in a neighbourhood of 5/4.

## 3. Contour

z^{n+1}/z^{k+1} = z^j, and z^jΦ(κz) = Γ(ν+1)(2/κ)^ν z^{1−d/2}I_ν(κz) on Re z > 0. The integrand S(z) z^j Φ(κz)/sinh^{n+1}z is odd, so the two halves of a
rectangle |Re z| ≤ X, |Im z| ≤ π/2 (only the pole z = 0 inside) contribute equally:

T = Γ(ν+1)(2/κ)^ν · J, J = (1/πi) ∫_Γ S(z) z^{1−d/2} I_ν(κz) / sinh^{n+1}z dz,

Γ from −iπ/2 to X−iπ/2 to X+iπ/2 to iπ/2.

**Bessel facts.**
- (F1) |I_ν(Z)| ≤ 2e^{Re Z} for ν ≥ 0, Re Z ≥ 0 (Schläfli's integral; the second term is at most |sin νπ|/(πν) ≤ 1).
- (F2) With η = √(ν²+Z²) + ν log(Z/(ν+√(ν²+Z²))): I_ν(Z) = (2π)^{−1/2}(ν²+Z²)^{−1/4}e^η(1+o(1)) as |Z| → ∞ in |arg Z| ≤ π/2−δ, uniformly in ν ≥ 0. For ν → ∞ this is
  Olver's expansion (DLMF 10.41.3), whose error is O(1/ν) uniformly in Z. For bounded ν it is Hankel's (DLMF 10.40.1, 10.40.5), as η = Z+O(1/Z).
  Choose ν₀ for the first, then |Z| large for the second.
- (F3) For p = Z I_ν'/I_ν, Z > 0, s = √(Z²+ν²): √(Z²+(ν+1)²) − 1 ≤ p ≤ s − Z²/(2s(s+1)). *Proof.* p solves Zp' = s²−p², p(0) = ν.
  The left side q satisfies Zq' ≤ s²−q² (it reduces to Z²/s₁ ≤ 2(s₁−ν−1), s₁ = √(Z²+(ν+1)²), which holds). The right side u = s−h, h = Z²/(2s(s+1)), satisfies Zu' = Z²/s − Zh' ≥ Z²/s − 2h = 2sh ≥ s²−u²
  because h/Z² decreases. If w = p−u, Zw' ≤ −(p+u)w, so w·exp∫(p+u)dZ/Z is non-increasing and is 0 at Z = 0; hence w ≤ 0. Same for q. ∎

## 4. Case A: n−j = k fixed

Coefficient by coefficient, log[(z/sinh z)^{n+1}Φ(κz)] = z²(κ²/(4(ν+1)) − (n+1)/6) + O(n)z⁴ + O(n)z⁶ + ..., and κ²/(4(ν+1)) = n/4 + O(1). So
[z^{2p}] of the exponential is (n/12)^p/p!·(1+O(1/n)). If S = γz^e(1+...), then T = γ(n/12)^P/P!·(1+O(1/n)) with P = (k−e)/2 ≥ 0, uniformly on K, and T = 0 for k < e. For
S = cosh gz, sinh(gz)/g we have γ = 1. In general γ > 0 because S > 0 on z > 0. ∎

## 5. Case B: circle through the saddle

In w = z², S(z) = z^e Ŝ(w), H(w) = (z/sinh z)^{n+1}Φ(κz) = ∏_m(1+κ²w/j²_{ν,m}) / ∏_m(1+w/(π²m²))^{n+1}, T = [w^P] ŜH, P = (k−e)/2 → ∞. Here ν → ∞. For w = ρ = a²,

ρ(log H)' = B − (n+1)(a coth a − 1)/2, B = (p−ν)/2 at Z = κa.

*Saddle.* By (F3) B = ½(√(κ²a²+ν²)−ν)(1+O(1/ν)), so [ρ(log H)' − P]/n → ½(√(a²+y*²) − a coth a), which has the sign of y*² − a²/sinh²a. This increases through 0 at
a = a*. By continuity there is an exact solution ρ_n = a_n² of ρ(log H)' = P with a_n → a*.

*Decay on the circle.* Let w = ρe^{iψ}, s = sin(ψ/2). For t > 0, |1+tw|² = (1+tρ)²(1 − 4tρs²/(1+tρ)²). In the numerator use log(1−u) ≤ −u; the exponent sums to
−2s²·ρB'(ρ), and ρB' = (s_Z²−p²)/4 ≥ ¼(Z²/s_Z)(1−O(1/ν)) by (F3) (s_Z = √(Z²+ν²)). In the denominator tρ < 1, and convexity of −log(1−us²) in s² gives
−½log(1−4tρs²/(1+tρ)²) ≤ s² log((1+tρ)/(1−tρ)); these sum to s² log(sinh a/sin a). Since Z²/s_Z = κa²/√(a²+y²) and √(a_n²+y_n²) → a* coth a*,

|H(w)|/H(ρ) ≤ exp(−n s² a² [q(a)+o(1)]), q(a) = (½ a tanh a − log(sinh a/sin a))/a².

tanh(a)/a decreases, and log(sinh a/sin a)/a² = 2Σ_m Σ_{i odd} (a²/π²m²)^i/(i a²) increases, so q decreases from q(0) = 1/6, and
q(5/4)·(5/4)² = 0.0066 > 0. Hence q ≥ q(5/4) > 0 on [0, 5/4].

*Conclusion.* Let λ = n a_n². P ≤ B ≤ Z²/(4ν) gives λ ≥ cP → ∞. Write log H(ρe^{iψ}) − log H(ρ) − iPψ = −½Vψ² + O(λ|ψ|³) for |ψ| ≤ 1: the linear term cancels exactly, V ≥ cλ by the decay bound as ψ → 0,
and the second and third derivatives are O(B+n a²) = O(λ), since |1+tρe^{iψ}| ≥ c(1+tρ) there. With ψ = φ/√λ and dominated convergence, √λ ρ^P T/H(ρ) − (1/2π)∫Ŝ(a*²)e^{−Vφ²/(2λ)}dφ → 0. Now Ŝ(a*²) > 0 and V/λ lies in
a compact subset of (0,∞), so T > 0. ∎

## 6. Case C1: the rectangle with X = a

Let a = a_n solve a/sinh a = y = ν/κ. By (F2) the integrand is (2πκ)^{−1/2} A(z)e^{κψ(z)}(1+o(1)) with

ψ(z) = √(z²+y²) + y log(z/(y+√(z²+y²))) − log sinh z, ψ'(z) = √(1+y²/z²) − coth z, A = S(z)z^{1−d/2}(z²+y²)^{−1/4}sinh^{σ−1}z.

At z = a: √(a²+y²) = a coth a, so ψ'(a) = 0 and ψ''(a) = (1 − tanh(a)/a)/sinh²a > 0. Let λ = κ/sinh²a.

*λ → ∞.* Clear if a* < ∞. Otherwise ν ≥ √κ log n eventually, so sinh a = aκ/ν ≤ a√κ, hence a ≤ log n for large n, and λ = ν²/(κa²) ≥ ν²/(κ log²n) → ∞.

*Vertical side.* Claim: Re ψ(a+iθ) ≤ ψ(a) − cθ²/sinh²a for a ≥ 5/4, |θ| ≤ π/2, with a universal c > 0. Let θ > 0 and √(1+y²/z²) = p−iq (p > 0; never on the cut for Re z > 0). Then
pq = y²aθ/(a²+θ²)², p² ≥ 1 + y²(a²−θ²)/(a²+θ²)². So p ≥ 1 if θ ≤ a, and always p ≥ p₀ = 0.971 (y² ≤ 0.609, θ²−a² ≤ 0.905, (a²+θ²)² ≥ (2·25/16)² when θ ≥ a). Integrating q, with y = a/sinh a and
|sinh(a+iθ)|² = sinh²a+sin²θ,

2sinh²a·[ψ(a) − Re ψ(a+iθ)] ≥ sinh²a·log(1+sin²θ/sinh²a) − aθ²/(p(a²+θ²)).

The first term increases with a, so it is ≥ L(θ) = Σ log(1+sin²θ/Σ), Σ = sinh²(5/4) = 2.566.
- (i) θ ≤ 5/4: p ≥ 1 and a/(a²+θ²) ≤ (5/4)/(25/16+θ²). With u = 1−θ²/3+2θ⁴/45−θ⁶/315 ≤ sin²θ/θ², L/θ² ≥ u − θ²u²/(2Σ). The difference is
  0.2 at θ = 0 and ≥ 0.07 throughout (one-variable inequality, checked in interval arithmetic: `check.py constants`).
- (ii) θ ≥ 5/4: a/(a²+θ²) ≤ 1/(2θ), so the subtracted term is ≤ θ/(2p₀). On [1.25, 1.45] it is ≤ 0.747 < 0.771 ≤ L(1.25); on [1.45, π/2] it is ≤ 0.809 < 0.833 ≤ L(1.45). ∎

*Horizontal sides.* z = x+iπ/2, 0 ≤ x ≤ a. Since Re√(1+u) ≥ √(1−|u|) for |u| < 1 and Re coth z = tanh x = √(1−sech²x), d/dx Re ψ ≥ √(1−y²/|z|²) − √(1−sech²x). This is positive: y sinh x = a sinh x/sinh a ≤ x, so
y²cosh²x ≤ 1+x² < π²/4+x² = |z|². So Re ψ increases along the side and is ≤ ψ(a) − c/sinh²a. If moreover a ≥ 3 and x ≤ a−1, monotonicity of sinh x/x gives y sinh x ≤ e^{−0.3}x,
hence |z|²−y²cosh²x ≥ c(1+x²) and d/dx Re ψ ≥ c/cosh²x. So for x ≤ a−2, κ(ψ(a)−Re ψ) ≥ cλ + cλe^{2(a−x)}.

*Height.* ψ(a) = a coth a − y log coth(a/2) − log sinh a. Along the saddle curve dψ/da = y'(a)·log tanh(a/2) > 0, and ψ → 1−log 2 as a → 0. So ψ(a) > 0.3.

*Sizes.* |S(z)| ≤ C S(a) for 0 ≤ Re z ≤ a, |Im z| ≤ π/2: for sinh(gz)/g use |sinh g(x+iθ)| ≤ sinh gx + gθ and sinh(ga)/g ≥ a. |z²+y²| = |z+iy||z−iy| ≥ (Re z)², and ≥ c for Im z = π/2. So |A(z)/A(a)| is bounded on the vertical side and
≤ C e^{C(a−x)} on the horizontal ones.

*Conclusion.* Normalise by A(a)e^{κψ(a)}(2πκ)^{−1/2}. On the vertical side κ(ψ(a+iθ)−ψ(a)) = −½κψ''(a)θ² + O(λ|θ|³), because ψ''' = O(1/sinh²a) there. A(a+iφ/√λ)/A(a) → 1 (for sinh use coth(ga) sin(gθ) ≤ θ/a+gθ). With the
Gaussian bound e^{−cλθ²}, the vertical side gives (1/π)√(2π/(λ(1−tanh(a)/a)))·(1+o(1)) > 0. Horizontal part x ≥ 0.1: O(e^{−cλ}) = o(λ^{−1/2}). Part x ≤ 0.1: by (F1) and |sinh z| ≥ 1 it is O(e^{0.1κ}), against e^{0.3κ} times a power of κ
(a = O(log κ) since λ → ∞). So J > 0. ∎

## 7. Case C2: Hankel contour

Let L = log n, μ = ν²/(κL²) → μ*, X = L/2, t = n e^{−2z}, so z = (L−log t)/2 and dz = −dt/(2t). Γ becomes the Hankel contour: from −n below the cut to |t| = 1, round 0, and back to −n above it. So
(1/πi)∫_Γ F dz = (1/2πi)∫F dt/t.

*|t| ≤ L².* Here |log t| = O(log L), κz → ∞ in a fixed sector and ν/(κ|z|) → 0, so by (F2), with η = Z − ν²/(2Z) + O(ν⁴/|Z|³) and ν⁴/(κL)³ → 0,
I_ν(κz) = (2πκz)^{−1/2}exp(κz − ν²/(2κz))(1+o(1)), and ν²/(2κz) = μL²/(L−log t) = μL + μ log t + o(1). Also sinh^{−(n+1)}z = 2^{n+1}e^{−(n+1)z}(1−t/n)^{−(n+1)}, (1−t/n)^{−(n+1)} = e^t(1+o(1)), e^{(κ−n−1)z} = (n/t)^{(σ−1)/2}, and S(z)/S(L/2) → t^{−G/2}
pointwise, where G = g* (for sinh(gz)/g check gL → ∞ and gL bounded separately; in the second case g* = 0 and the ratio → 1). It is bounded because Re z ≤ L/2. The integrand is thus, up to the positive factor
𝒩 = 2^{n+1}n^{(σ−1)/2}S(L/2)(L/2)^{(1−d)/2}(2πκ)^{−1/2}e^{−μL}, e^t t^{−1−(σ−1)/2−G/2−μ*} dt = e^t t^{−α*−μ*} dt, and it is dominated by C|t|^C 2^{−|t|} (as log(1+u) ≥ u log 2 on [0,1]).

*|t| ≥ L².* By (F1) the integrand is at most 𝒩·n^C·2^{−|t|}, so this part is o(𝒩).

Therefore **J/𝒩 → 1/Γ(α*+μ*)**, α* = (1+σ*+G)/2. (∗)

In Theorem 1(a) α* > 0 and μ* ≥ 0, so T > 0 eventually. This completes the proof of 1(a), and the same argument proves the first part of Theorem 3. There S = E_± is fixed,
S(z) ~ Ce^{Gz} with C > 0, and |S(z)| ≤ C'e^{G Re z} ≤ C''S(a) for a ≥ 5/4. ∎

**Which spins (the last sentence of 1(b)).** Take (1+r)_n > 0 and α < 0, and μ > 0 with 1/Γ(α+μ) < 0. Let j = √μ·√κ·L+O(1) with n−j even. Then ν²/(κL²) → μ and (∗), which did not use
α > 0, gives c(n,j) < 0 for all large n. ∎

**Proof of the second part of Theorem 3.** If E_±(a) < 0 with a > 0, move a slightly so that a ≠ 5/4, and choose j of the right parity with ν/κ → a/sinh a. Cases B and C1 with a_n → a use the sign of S only through S(a) in the
final limit, so T has the sign of E_±(a). If E_± ~ Ce^{Gz} with C < 0, that already applies at large a. If C > 0 and α_± < 0, use (∗) as above. ∎

**Why it works.** In the bulk the two saddles ±a have equal height and contribute e^{ga} ± e^{−ga}: that is the symbol. At j ≲ √n log n the
saddle spreads into a Hankel contour, and j shifts the argument of 1/Γ from α up to α+μ. For α < 0 the shift passes through a negative interval of 1/Γ.

## 8. Growth of D_c with g

**Theorem 7.** Let m² stay in a compact set. Then 10 ≤ liminf D_c/g ≤ limsup D_c/g ≤ 11.06 as g → ∞.

Lemma 0 alone gives a bound of the right order by hand. The largest zero of R_n is x₀ = (n−1−g)/κ, and for index λ = (D−3)/2 the largest Gegenbauer zero is at most
√(1−λ²/(n+λ)²)(1+o(1)) when n and λ are of order g. With n = tg this gives D_c/g ≤ 2ts/(1−s) + o(1), s = √(2t−1)/t. The minimum over t is **14.83**, at t ≈ 6.2.

*Notation.* γ = g/n, δ = d/(2n), y = ν/κ, and

Ψ(z) = √(z²+y²) + y log(z/(y+√(z²+y²))) − log sinh z + γz − δ log z.

As in step 3, T is a positive factor times the integral of A(z)e^{nΨ(z)} over a contour in Re z ≥ 0 from the imaginary axis to its mirror image, around 0 and inside |Im z| < π. A grows at most polynomially. The factor cosh gz or
sinh gz is e^{gz}(1 ± e^{−2gz})/2. If n ≤ g+1, all constants g/2+i−(n+1)/2 are ≥ 0 and R_n is positive in every D, so take γ ≤ 1.

*Lemma 8 (up to the imaginary axis).* For y in a compact subset of (0,∞) and z in a compact subset of {Re z ≥ 0, z ≠ 0}, |I_ν(κz)| ≤ e^{κ Re η(z)+o(κ)} uniformly, with η the first two terms of Ψ.
*Proof.* (F2) gives this in |arg z| ≤ π/2−ε. The function κ^{−1}log|I_ν(κz)| is subharmonic, symmetric under z → −z̄, and bounded above by (F1). Average over a disc of radius ρ about a point near the axis. The part of the disc outside the
sector has area fraction O(ε/ρ), so the bound is Re η+O(ρ')+O(ε/ρ)+o(1), with ρ' the oscillation of Re η on the disc. Let ε → 0, then ρ → 0. ∎

**Upper bound.** Take D = 11.06 g, n = 3.22 g, j = 1.471 g+O(1). `linear.py upper` proves in ball arithmetic that Ψ' = 0 at z₀ = 0.75414+2.01336i, and gives a closed contour (z₀, then a+1.5i, then a = 3.5951 on the
real axis; on the other side 0.03+2.2i and 2.2i) with these properties. Re Ψ < Re Ψ(z₀) off a segment through z₀, and on that segment Re Ψ has negative second derivative. So T is a positive factor times Re(A₀e^{inθ}+o(1)), from z₀ and its mirror images.
Changing j by 2 multiplies the leading term by (z₀/(y+√(z₀²+y²)))², whose argument is 1.8890, strictly between 0 and π. Hence within a bounded number of steps the real part is negative and bounded away from 0, and c(n,j) < 0.
Positivity at D implies positivity at lower D ≥ 3, so D_c ≤ 11.06 g for all large g. ∎

**Lower bound.** Put D = 10g+1, so δ = 5γ. Suppose T < 0 along a sequence with g → ∞. As in step 2, pass to a subsequence along which γ, y and the saddle a converge.

*Saddle.* Ψ'(a) = 0 on the real axis reads √(a²+y²) = a coth a + γ(5−a). A root exists: the difference of the two sides is −k/n+O(1/n) at a = 0 and tends to +∞ like γa. Also 5γ ≤ y ≤ 1+5γ in the limit, because 0 ≤ j ≤ n. "Void" below means that no y in this range exists.

*(i) k = n−j bounded.* Without cosh gz or sinh gz, the exponential in step 4 is exp(Bz²+O(n)z⁴+...), B = κ²/(4(ν+1))−(n+1)/6. If n = O(g), then T = g^k/k!·(1+O(1/g)) (for sinh(gz)/g, g^{k−1}/k!). If n/g → ∞, then B = (n/12)(1+o(1)) > 0
and all leading terms are positive.

*(ii) k → ∞ and a → a* ≤ 0.15, or (a*, γ*) marked `circle*`.* Use the circle of step 5. In w = z², cosh gz and sinh(gz)/(gz) have only negative zeros, so they join the numerator. They add ¼ga(1+o(1)) to ρB' when ga → ∞, and at least c·min(g²a²,ga) always. The bound of step 5 becomes
|H(w)|/H(ρ) ≤ exp(−2s²n[F+o(1)]) with F = ½(a²/(a coth a+γ(5−a)) + γa) − log(sinh a/sin a).
For a ≤ 0.15 the first term is ≥ a²(0.495−2.46γ) and the last is ≤ 0.334a², so F ≥ 0.16a²+0.13γa. (If ga stays bounded, F can lose at most O(na²) and only when γ > 0.1. Then na² = O(1/g) times (ga)², which is negligible.) The rest is step 5 with
λ = na²+ga·min(1,ga) → ∞.

*(iii) 0.15 ≤ a* ≤ 8 otherwise.* `linear.py lower` covers [0.15,8]×[0,1] in (a,γ) by boxes. On each box there is no admissible y, or F > 0, or there is an explicit contour (ellipse a cos t+ib sin t, or rectangle of height h < π) with Re Ψ < Ψ(a) off the saddle and
negative second derivative there. Here y > 0 stays away from 0, since y = 0 needs coth a+γ(5/a−1) = 1 and also γ = 0. With Lemma 8, T is a positive factor times a positive Gaussian integral.

*(iv) a* > 8, or a → ∞.* Put δ = 5γ. The saddle gives √(1+y²/a²) = coth a−γ(1−5/a) ≥ 1. So y sinh a ≤ a and γ(1−5/a) ≤ 2/(e^{2a}−1). Hence n/sinh²a ≥ cg → ∞ and a = O(log n). Use the rectangle of height π/2.
- *Vertical side.* The claim of step 6 holds a fortiori. Its subtracted term carries y²sinh²a ≤ a² in place of a², and −δ log|z| only helps.
- *Horizontal side.* The derivative of step 6 is still ≥ 0 because y sinh x ≤ x, and γ(1−5x/|z|²) is added. That is negative only on 0.555 < x < 4.445, where it loses at most 1.32γ ≤ 8·10⁻⁷. On 5 ≤ x ≤ 6 the first part gains at least 3.7·10⁻⁵.
  For x ≥ 6 the derivative is ≥ 0.2γ, which with nγ = g → ∞ beats the amplitude ratio e^{C(a−x)}.
- *Corner x ≤ 0.1.* By (F1) the exponent is at most 0.1+O(γ), against Ψ(a) ≥ 0.3−O(aγ), since η(a) grows as y falls below its value in step 6.

So T > 0 in every case, a contradiction. ∎

**How close.** A floating-point scan of circles, ellipses and rectangles finds a dominating contour everywhere up to D = 10.8 g, so the lower bound can probably be pushed close to 11.06. The exact limit is not proved.

### Numerical data

Exact arithmetic, levels ≤ max(16, 5g+8), D_c to 0.02 (`growth.py exact`):

| m² = −1: g | 0 | 2 | 4 | 8 | 12 | 16 | 20 | 28 |
|---|---|---|---|---|---|---|---|---|
| D_c | 26 | 45.5 | 67.1 | 111.5 | 156.0 | 200.4 | 244.5 | 332.9 |
| first negative (n,j) | (2,0),(3,1) | (8,3) | (15,8) | (31,20) | (42,21) | (61,36) | (65,31) | (93,45) |

| m² = 0: g | 1 | 4 | 8 | 16 | 24 |
|---|---|---|---|---|---|
| D_c | 10 | 37.1 | 80.6 | 168.8 | 257.4 |

These values assume no higher level is negative earlier. The last slopes are 11.05 (m² = −1) and 11.07 (m² = 0).

Heuristic prediction: scale n, j, d/2 with g. The positive real saddle of √(κ²z²+ν²)+ν log(z/(ν+√·))+gz−n log sinh z−(d/2)log z then competes with a complex pair, and a sign change becomes possible when their heights are equal. Minimising d over
(n/g, j/g) gives **D_c/g → 11.0567 at n/g = 3.220, j/g = 1.471** (`growth.py saddle`), independent of m². The minimum is flat in n (d/2g stays within 5.53 to 5.57 for n/g from 3 to 4 at the best j), which fits the irregular
binding level. Theorem 7 proves the constant to within 10%; the exact limit is OPEN. Proposition 6 is weaker for large g but explicit.

## 9. Relation to prior work

| Piece | Where |
|---|---|
| fixed j, n → ∞ (even D): the case μ = 0 of (∗) | arXiv:2409.09561 Theorem 10 |
| fixed n−j, n → ∞: case A | arXiv:2409.09561 Theorem 11 |
| all but finitely many trajectories n−j, for m² ≤ (4−D̃)/6 | arXiv:2409.09561 Theorem 5. With its Theorem 11 this already gives 1(a) in that region (m² = −1: D ≤ 10) |
| saddle x = τ/sinh τ and the exponential rate of c(n,j) at fixed j/n, Veneziano; that this saddle dominates is **assumed** there, with "no uniform control as J/n → 0" | arXiv:2612.21148 Sec. 3.2 |
| fixed j and fixed n−j asymptotics for the superstring (type-I) amplitude | arXiv:2201.11575 Sec. 4.3 |
| logarithmic growth law for j ≪ n | arXiv:1607.04253 eq. 4.23, quoted there |
| negativity for m² > r+1 when 6m² is odd, or k < m²−r < k+1 with k odd; the rest left open as "potentially unitary islands" (Conjecture 3), with "large-n asymptotics where j varies as some carefully-chosen function of n" suggested as a route | arXiv:2409.09561 Theorems 2, 10 and conclusions |
| finitely many levels suffice at m² = −1, r = 0, D ≤ 26 | arXiv:2608.25183 (recurrence; explicit cutoff) |
| levels 1 to 12 suffice for −1 ≤ m² ≤ 1/3, 0 ≤ g ≤ 2 | HYPERGEOMETRIC.md (computer-assisted; explicit cutoff) |

Not found in the papers read or in two web searches (not exhaustive): the uniform statement 1(a) for all g ≥ 0 and all D ≥ 3; 1(b), which excludes the remaining islands
in every D ≥ 3 without using Conjecture 3 (the conjecture itself, on roots, is not proved here); Corollary 2; Theorem 3; Theorem 7. The proof of 1(b) is one line, so it may be known to experts.

## 10. Self-attack and limits

`check.py PART`, each under a minute:

| Part | Result |
|---|---|
| `constants` | the explicit numbers of steps 5 and 6 in ball arithmetic |
| `exact` | T has the sign of the product form at 60 random rational points (levels 6 to 40, −1.5 ≤ m² ≤ 1.5, g ≤ 4, 2 ≤ D ≤ 41, four spins each); the contour J equals T to 8 digits at four points |
| `saddle` | T/leading term: 0.530, 0.860, 0.963 at n = 100, 400, 1600 (m² = −1, g = 1, D = 26); −0.354, 0.342, 0.807 (m² = 2, g = 2, D = 4) |
| `hankel` | T/𝒩 approaches 1/Γ(α+μ) at the expected 1/log n rate, including negative limits |
| `signs` | α ≤ 0: a negative coefficient at every level 3m²+6 to 60, at four points in D = 3, 10, 26, with α = −3/2, −3/2, −7/2, −1 |
| `linear.py zero` | Lemma 0: 696 exact cases with α ≤ 0, each with a negative coefficient |
| `linear.py upper`, `linear.py lower i n` | the certificates of Theorem 7 |
| `symbol` | e^{3z}+w e^z, n−j even: w = −2 gives 0, 1, 3 negative coefficients at n = 40, 80, 160; w = −1 gives none |

- **N is not explicit.** The proof is by compactness, so target (A) is not reached. An effective version needs explicit constants in (F2) and in every o(1).
- **N can be large.** Corrections are O(1/log n) at small j and grow with D. Above D_c the negatives last long: at m² = −1, D = 40, r = 0 there are still 58 at level 600; at m² = 0, g = 1, D = 14 there are 10 at level 50, 2 at level 100, and
  none at 200, 300, 450 or 600. N must blow up as α → 0, by 1(b).
- **Edges.** g = 0 is included: odd n−j give T·g = 0. The corner m² = 1/3, g = 0 is α = 0, so it falls under 1(b): there finitely many levels do not suffice in any D ≥ 3.
- **D ≥ 3** is used for ν ≥ 0 in (F1) and (F3) and for the connection formula.
- **Weakest step:** the domination on the horizontal sides in C1 when a → ∞ with λ growing slowly, that is, where C1 meets C2. It rests on (F2). In C1 ν → ∞, so
  only Olver's expansion is used there; the combination with Hankel's expansion is needed only in C2 when ν stays bounded.
- **Not covered:** Coon (q-deformed) residues, whose factors are not equally spaced; more than four particles.
