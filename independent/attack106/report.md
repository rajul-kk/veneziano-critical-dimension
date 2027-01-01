# Hostile review of SIGMA.md: Lemma A, Lemma B, Theorem Σ

Marks: **[C]** computed here (`python -B -X utf8 check.py`, about 20 s), **[H]** by hand, **[S]** read in a source.

## Verdict

- **Lemma A:** the statement is right as far as I can see. The proof is wrong at step 3: the moments it uses are infinite. A shorter proof without moments works and is given below.
- **Lemma B:** false as worded. L1 is assumed at each P separately, and then positivity cannot be used after the average. I construct an amplitude that obeys (L), contains the tower, has positive norms, and has no pole. One clause in L1 repairs it.
- **Theorem Σ:** its step 2 inherits this gap. With the clause added I found no other break in the logic. But parts 1 to 3 already follow from Σ1, Σ2 and Σ4 with the quoted theorems. Neither lemma is needed for them. The lemmas matter only for a bound without anomalies, and for part 4.
- No fatal error remains after the repairs. As the file stands, one serious gap is open in each lemma.

## Findings

### 1. SERIOUS. Lemma B is false as worded: L1 must be uniform in P [H, one ingredient C]
**Where.** Proof, step 4: "Drop everything above T".

**The gap.** At each P the regulated sum rule holds. To drop the part above T one must first exchange ∫dP and ∫dt up to infinity, since the integrand is positive only *after* the average. The regulator gives e^{−ηt}, but the constant in L1 may grow without limit as P → 0. Dominated convergence was checked for the residues on the line (L2), not for this exchange. It is the gap that attack101 found in Theorem I, now moved from L2 to L1.

**Counterexample.** Build Im A in steps. Choose p₁ > p₂ > ... → 0 and T₁ < T₂ < ... → ∞. Write K(z', y) = 1/(z'(z' + y²)) for the kernel that gives A(−y²)/y² from Im A, up to a constant.
1. Let I_n(P, t) be the sum so far. It starts with the full tower. For P ≥ p_n its transform with K is continuous in P and y, and vanishes as y → ∞.
2. Functions of t supported in [T_n, T_n + 1] have transforms that are dense among the continuous functions of y that vanish at infinity. (A measure that annihilates them has a Stieltjes transform that is zero on an interval, hence everywhere.) So there is a finite sum h_n = Σc_ij χ_i(t)e^{−m_jP²}, χ_i ≥ 0, whose transform is −(transform of I_n) for p_n ≤ P ≤ p_{n−1}, up to 2^{−n} *for all y at once*. Fix the χ_i first. Then approximate the P profiles so well that h_n itself is below 2^{−n} for P well above p_{n−1}. In the thin transition region I_n is already compensated.
3. h_n has negative partial waves. Add g_n(t)e^{−M_nP²} with M_n larger than all m_j and g_n large. In impact parameter it is the wider Gaussian, so it dominates h_n and all ρ_l ≥ 0. Take M_n so large that this term is below 2^{−n} for P ≥ p_n.

**What it obeys.**
- Unitarity: ρ ≥ 0 at every t, the tower included. I argued this for continuous impact parameter, as in attack101.
- L1: at each fixed P > 0, Im A tends to 0 at large t after finitely many steps.
- L2: at each P, A = o(t²) on the line, with C(P) bounded.
- I3: c(P) stays bounded, so there is no pole.
- But the averaged integral over E < t < T grows with T at least like the tower's share, ~1/λ². The inequality of Lemma B fails.

The ingredient in step 2 is seen numerically. Unit strength at t = 1 is hidden on the whole line t = iy by signed strength at 3 ≤ t ≤ 4. With 2, 4, 8, 14 sources the error is 0.22, 0.064, 0.0058, 1.6·10⁻⁴, at total strengths 9·10¹ to 2·10¹⁶ [C]. The huge numbers near the real axis are what L2 does not see. This is a counterexample to the hypotheses for one amplitude in this channel, not a theory.

**Smallest repair.** In L1 write |A| ≤ C_ε(P)e^{ε|t|} for |t| ≥ 1 with **∫₀C_ε(P)P⁵dP finite** for every ε > 0 (arc averages allowed). Close the contour at the same T for all P. The arcs are at most C_ε(P)e^{(ε−η)T}, up to powers, so dominated convergence works, and all steps go through [H]. The clause is mild: any e^{ε|t|} is allowed. It should also be added to the paragraph "growth on one line only", which is otherwise too strong.

### 2. SERIOUS for the proof, not for the statement: the moments in Lemma A are infinite [C, H]
**Where.** Steps 3 to 5.

At fixed t > 0 the cut with one or two massless gluons contains 1/(q²(q − P)²) in eight transverse dimensions. So D(t, P) has a term P⁴ ln P² at small P. Hence **D_k = ∞ for every k ≥ 2 and every t > 0**.
- Partial-wave sums of the two-gluon cut up to l = 50, 100, ..., 800: k = 0 and 1 converge, k = 2 grows by a constant per doubling, k = 3 grows by a factor 4 [C].
- The same in the moduli: ∫dμ(−Y)^k δ(X − ·) ~ ∫dL L^{k−3} at large L.
- The factor t^m does not help. The derivative in X acts on ln(L/X) and leaves the same power of L. With m = 2 the integral at k = 2 is 0.105, 0.182, 0.259 for L < 10³, 10⁴, 10⁵, and at k = 3 it is 6, 70, 713 [C].

So "all moments" are not available, and two moments do not determine the distribution.

**Repair: no moments, no partial waves** [H, limit C].
1. Fix s and set P² = s/ln T. For P > 0 and t > P² the discontinuity comes from ∫_{X>0}dμ e^{tX+P²Y}. (Treat the box of four massless lines separately, since it has overlapping cuts. It grows like t up to logarithms and does not matter.)
2. At X = x/T the closed end gives ρ_P(X) = (1/4π²X)e^{−s/2}(1 + o(1)). Numerically the Laplace transform over e^{−s/2} tends to 1: for s = 2 it is 0.930, 0.984, 0.993, 1.003 at ln T = 10, 30, 100, 300 [C].
3. Average over P < λ with λ² = τ/ln T. Now the measures dt ⟨D⟩/t² are positive for t > const·λ², and their Laplace transforms converge for every x > 0. The continuity theorem for Laplace transforms, for a family of measures, gives (1/4π)⟨e^{−P²τ/2λ²}⟩ on every range [aT, bT]. That is what step 6 needs.

The liminf then gives the full R₂: the compact range in τ is exact and everything else is ≥ 0 [H]. The factors in step 6 check: (1/π)·2·(1/4π)·2⟨1/P²⟩ = ⟨1/(π²P²)⟩, equal to the closed-channel pole (1/2π²)∫dℓ e^{−P²ℓ/2} [H].

### 3. SERIOUS for the claim of novelty, not for validity: Σ4 makes the loop argument unnecessary for parts 1 to 3 [H]
Take Σ1, Σ2, Σ4 and nothing about growth or poles.
- Ten-dimensional super-Yang-Mills is anomalous. The term trF⁶ and factorisation leave SO(32), and the remainder needs a massless two-form ("with the help of the massless forms", as Σ4 says).
- The two-form lies in a multiplet (8_v + 8_s) ⊗ R of the 16 supercharges. With spin at most 2 the choices are R = 1, 8_v, 8_s, 8_c. For R = 1 there is no two-form. For 8_c there are a vector and a three-form. For 8_v (gravity) and 8_s (extra gravitino) there is one, and both contain a spin-3/2 state.
- By the theorem quoted in step 3, that means local supersymmetry, hence gravity. Then steps 4 and 5 give so(32) and κ²α'²/g⁴ = 1/(2⁹π⁷).

So "gluon trees give gravity" is not what carries Theorem Σ. That anomalous ten-dimensional gauge theory needs supergravity is textbook. **Repair of the presentation:** split the theorem.
- (a) Without Σ4: gravity exists and κ² ≥ 2R₂ (for SO(N)). This uses the lemmas and is the new content.
- (b) With Σ4 and without Σ3: the group and the exact number.
- (c) Both: saturation.

The alternative Σ4 → O3′ has the same problem, since O1 of Ω′ assumes gravity.

### 4. MODERATE: "no other tower can exist" is more than is proved [H]
Part 4 says that the other states contribute o(λ⁻²). This is correct after repairs 1 and 2. It does not exclude other coloured strings.
- Any states whose averaged Im A grows more slowly than t²/(ln t)^a, a > 0, and any finite number of particles are allowed.
- That a second tower contributes at order λ⁻² needs its couplings to gluons. For unknown strings this is the exchange rule (R_X), which the file says is not used.
- A coloured tower that does not couple to the chosen gluons at this order is invisible.

**Repair:** in part 4 define a second tower as one with the same trees with gluons as v or s, or assume (R_X). In the opening paragraph replace "So no other tower of coloured strings can exist" by the sum-rule statement.

### 5. MODERATE: step 3 silently excludes extra massless gravitino multiplets [H, C]
Only states seen in the pole of A are discussed. Σ2 allows more massless multiplets, (8_v + 8_s) ⊗ 8_s or 8_c, as in type IIB or IIA. They do not appear in A at leading order, and step 4 then uses an anomaly list for a smaller field content.

**Repair, one line.** The trR⁶ coefficients are +496 for the gravity multiplet, −1 for a vector multiplet and **−496 for either gravitino multiplet** [C]. With one graviton, the number of vector multiplets is 496(1 − n). There are gluons, so n = 0. One graviton: several massless gravitons do not interact with each other. This should be quoted, and it is also used in "R = κ²".

### 6. MODERATE: the string is not shown to obey (L), but it nearly can be [H]
SIGMA.md admits that L1 is open for P > 0. It can be closed, in the uniform form needed by finding 1.
- For X > 0 and P > 0, with the massless box split off, the function is a once-subtracted integral over D(t', P)/t'².
- Positivity gives |D(t', P)| ≤ D(t', 0), and D(t', 0)/t'² has bounded averages by the k = 0 part of Lemma A.
- So |A| ≤ K|t|² ln|t| on average over arcs, with K uniform for P < λ up to the closed-end factor 1/P².

This is a sketch. It should be written out, since without it the theorem might be empty.

### 7. MINOR
- **Order of limits.** Step 2 of Σ says "T → ∞ after λ". That gives nothing: at fixed T the integral stays finite as λ → 0. It must be η → 0, then T → ∞, then λ → 0, with a positivity threshold in λ that does not depend on T. It does not [H].
- **Dimension count.** Lemma A, step 5 speaks of a Gaussian "in seven dimensions". The SO(7) functions live on S⁶, so impact parameter space has **six**: P_l'(1) = l(l + 5)/6, so ⟨b²⟩ is matched with d = 6 [C]. `sigma.py` uses six. The restriction from full ten-dimensional waves to SO(7) with fixed polarisations keeps positivity [H].
- **Residues.** Step 3 of Lemma B bounds the residues at iy_k by O(η²)A/k³. With A ~ k²/η² the sum over k would diverge. The true factor is η²/k⁵ (pole of 1/cosh: k; 1/(1 + η²x²): k⁻²; kernel: k⁻⁴), so the sum converges [H]. The identity with all residues was checked on A = −(−z)^0.9 for η = 0.5, 0.1, 0.02, to 10⁻¹³ [C].
- **Prefactor.** For P > 0 the prefactor is −tu = t(t − P²), not t². Harmless.
- **Definition of A at P > 0.** For the order 1,3,2,4 the original integral converges for no t when P² > 0. It is defined by continuation from P² < 0 or by the rotated contour. Say so.
- **I1 is only partly in Σ.** "No other species piling up at zero mass" is missing, and step 6 of Theorem I needs the averaged Im A at fixed energy to stay bounded as λ → 0.
- **Order in g.** "A is the coefficient of g⁴" presumes that nothing appears earlier, so κ² = O(g⁴). Σ1 excludes order g² (single traces). State the expansion: g → 0 at fixed α'. Dilaton independence is then part of the quoted supergravity.
- **SU(4) and SU(5).** There trF⁶ is not independent, so the usual one-line exclusion fails. They still fail through (trF³)², with coefficients −52/3 and −50/3 [C].

## Attacks that failed

| Attack | Result |
|---|---|
| Laplace step at P = 0 (Lemma A, step 2) | Correct, k = 0 converges at both ends [H] |
| Kernel at fixed t although z' depends on P | Correction 1 + O(P²/t) + O(ηP²), small against the main transform for t > E [H] |
| Region t < E | Only t up to a multiple of λ² is not positive. There only massless loops, vanishing contribution [H] |
| Phragmén–Lindelöf step | Opening below π/2, type zero, correct. The bound for every ε is sharp: cosh-type functions of t are bounded on the line and entire [H] |
| Regulator k_η | Even in x, positive for real x, all poles on the line of L2, both signs of x treated together [H] |
| Is (L) weaker than I2? | Yes as a hypothesis, also with the repair: cos((−z)^{a/2}), a < 1, obeys (L) but not I2. With unitarity the averages obey the same sum rule in the end [H] |
| Step 6 of Theorem I | Valid with the repaired L1. As η → 0 the averaged sum rule is an equality (monotone convergence), and the same holds for the next difference [H] |
| Contour deformation, L ≥ 1 | Stays off singularities. Finite ε = 0.02 and 0.1, small gaps, both kinds of order: Im X ≥ 0.87 ε(ac + bd)/L; the real part of the exponent stays below 0 at yε = 4P² [C] |
| Corners, mismatch between orders | Each order can be deformed alone: a face (gap = 0) moves within itself, where the volume form vanishes [H] |
| h not constant, boundary L = 1 | Im X is the first-order rate times h. h = 0 for L < 16, since ac + bd ≤ L²/4 [H] |
| Riemann–Lebesgue | Fine: X is real-analytic and not constant, and the majorant is integrable for P > 0 [H] |
| Weights w = 1 and 2, Möbius and planar pieces | Tr over SO(N) with gluons in U(N/2): factor 2. Single traces vanish for these colours [H] |
| 1/(2⁹π⁷) | 2 × 2 × 1/2¹¹ = (1/2¹¹)/(1/4) [H]; from earlier reviews, not derived again |
| Circularity in part 4 | Logically sound. In the type I string it is a known consistency of loop, disk and anomaly |

## Novelty (short search, 30 December 2026; "not found" is weak evidence)

- **[2202.08280](https://arxiv.org/abs/2202.08280)** [S, abstract and parts of the text]: two-subtraction dispersion relations for gravity from analyticity, *subexponentiality* in the upper half-plane, unitarity and Phragmén–Lindelöf, at fixed and smeared momentum transfer. L1 is its subexponentiality. Lemma B is a variant: growth on the imaginary line replaces its input about large impact parameters. Must be cited. Older root: Jin and Martin 1964, cited there.
- **[2403.07064](https://arxiv.org/abs/2403.07064)** [S, search summary]: Regge limits of one-loop string amplitudes from unitarity cuts and saddle points. Closest to Lemma A.
- **[2310.10710](https://arxiv.org/abs/2310.10710)** [S, search summary]: four-point type I uniqueness from monodromy. **[2603.04485](https://arxiv.org/abs/2603.04485)** [S, search summary]: rigidity under factorisation. Trees only.
- **[1006.1352](https://arxiv.org/abs/1006.1352)** [S, search summary]: anomaly-free groups with supersymmetry. **[hep-th/9510173](https://arxiv.org/abs/hep-th/9510173)** [S in attack102]: the F⁴ coefficient.
- Not found: a lower bound on gravity from gluon unitarity, or completeness of open strings from saturation.

## Ratings (10 Nobel; 8-9 field-defining; 6-7 strong top venue; 4-5 solid; 1-3 incremental)

| | Overall | Novelty | Comment |
|---|---|---|---|
| Lemma A | 3.5 with the new proof (as written: not proved) | 3 | Regge behaviour of a known loop, by positivity from the open channel |
| Lemma B | 3.5 with uniform L1 (as written: false) | 3 | Known mechanism with a useful change of input |
| Theorem Σ | 4.5 after the repairs, 4 as written | 4 | Better packaging of Theorem I with Ω′. Gravity follows from Σ4 alone; the new part is saturation |

It does not exceed Theorem 43 (5.5) or clearly exceed Theorem I (4.5).

**What would raise Σ to 6.5.** Two of these together, and I do not think any is near:
1. (R) from a physical principle, or for few gluons only, so that Σ1 is no longer nearly the string itself.
2. (L) from general principles for the order-g⁴ amplitude.
3. True completeness: show that *any* further coloured state violates something, not only that it is subleading. Or a quantitative bound on what is left over at finite λ.
4. The same with less supersymmetry or in lower dimension, where the answer is not known beforehand.

Writing out the split (a), (b), (c) and the L1 proof for the string would make it a clean 5.

## Not checked
- Theorem 40, Lemma 1 of LOOP.md for the gluinos, and the quoted uniqueness of ten-dimensional supergravity.
- The normalisation of the disk F⁴ term and of the anomaly.
- The counterexample was not coded in full. Only its approximation step was tested, and positivity was argued for continuous impact parameter.
- Full texts of the cited papers, except parts of 2202.08280.
- This review comes from the same kind of source as earlier ones, so it is not fully independent.
