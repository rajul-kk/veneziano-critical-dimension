# Hostile review of REGGE.md (Theorem LL, comparison lemma)

"Computed": `check.py` here (seconds). "Argued": by hand, unverified.

## Verdict

Theorem LL survives; no fatal error. The average over positions should go. I propose a derivation of E2 with q = 2; it needs review.

| Point | Verdict |
|---|---|
| Steps 1, 2, 3, 6 | survive |
| Step 4: splitting, factor q | survives, two lines missing |
| Lemma, fixed separated sheets | survives |
| Lemma, averaged positions | **line fails**, repairable |
| "The averaged images give exactly F_T" | repairable |
| "They are \|∫g\|²" (E1 at x = 0) | **false as argued**, repairable |
| E1 at x > 0 | assumption; carries the content |
| E2 | plausible; replaceable by a gap (proposed) |
| "Is q real? Yes" | not shown for q ≥ 2 |
| Repairs of Theorem KK | right, one gap in R1 |

## 1. The proof

- *Step 2.* The masses of ρ_x are bounded because F(x, P₀) is, so a weak limit ρ₀ exists, and P²c → ρ₀({0}). So κ² is a true atom, not an accumulation.
- *Step 4.* Add: (a) E1 must hold up to λ, to bound F for P₀ < P < λ; (b) F(x, 0) ≥ F_T(x, 0) = kα'/2x, so 1/F(x, 0) < P₀² for small x. Large F(x, 0) is harmless.
- *E2* is needed only along one sequence of x: q = lim inf ln F(x, 0)/ln(1/x). The relation to t²(ln t)^{q−1} is right.

## 2. The average over positions

**The line that fails:** "The weight keeps them positive." This holds only for t' ≥ λ². With all positions, W pairs exist down to t' = 0. *Computed:* averaged partial waves there are hugely negative. M4 also loses its uniform gap.

For the images the damage is finite. At fixed z the forward W loop grows like 1/m² (integrand by hand, integral computed), integrable against m⁵dm. For unknown states it is a new assumption. "Exactly" should read "up to bounded terms": the Lemma has corrections of order α'P² and fails for m ≲ P. Reflections are harmless.

*Avoiding coincidence.* For couplings e^{iqy}, a weight that makes E1 true has a non-negative Fourier transform, so it is largest at coincidence. A matrix over sheets has this on its diagonal. A symmetry relating two sheets fixes only |g|, not the relative phase.

**Smallest repair: drop the average.** In the string example (argued) c ∝ Σ_q e^{iq·y}/(P² + q²). For M below the smallest q ≠ 0 only the graviton is left, and the image sum is already k/(P² + 2x/α') + bounded. *Price:* E1 then says, without motivation from squares, that no light state couples with opposite signs.

## 3. E1

*At x = 0.* **The line that fails:** "the two sheets are copies of each other". M4 uses scalars a on one sheet and b on the other, so the averaged coupling is g_aa g_bb, not a square. Repair (argued): with 16 supercharges the amplitude is tu·f, and with a = b it is (tu − s²)f, s = −P²; the leading t² coefficient is the same. W pairs exchanged between the sheets depend on both positions; at fixed separation they are massive and go into H. Scalars and gauge bosons drop out.

*At x > 0.* F is the exchange partial wave divided by s^J (even signature) plus bounded terms, since Q_J(1 + 2t'/s) differs from its leading power by relative order s²/t'². Harmless (argued).

*Integer spins do not imply real spins.* Take the file's example 2 plus the images. *Computed* (a = 1.1, α' = 2): below μ² = 0.8 there are no states at x = 0, 2, 4, so E1 holds trivially there. At x = 0.01 there is a pole of strength −2 at μ² = 0.009. (Some heavier poles are negative, so this is no full theory.) **So exchange unitarity at x = 0 does not support E1 where it is used.** I found no applicable positivity theorem for real spin.

*Circular?* No. A continuum with κ² = 0 satisfies E1. But it excludes exactly the known ways to cancel the pole. It replaces M5.

## 4. E2: a proposed derivation

Froissart-type bounds at finite coupling do not control order g⁴. A substitute:

**G:** *at one x₁ > 0, F(x₁, P) is analytic in P² at 0*: nothing massless is exchanged at spin 2 + x₁. The images satisfy it.

**Claim (argued, not reviewed).** *Fixed sheets, E1, G, and F(x, 0) finite for x > 0 give F(x, 0) ≤ C x⁻² ln²(1/x). So κ₄² ≥ K₀/(2V) without E2.*

*Proof.* Write φ(x) = F(x, 0), b = 2l/√t'.
1. By E1, F(x, P) ≤ K/P² for 0 < x ≤ x₁, P < P₀. (F(x, P₀) is continuous on [0, x₁].)
2. At −P² = m² > 0 Legendre polynomials are positive and grow like e^{c'mb}. By G and positivity their sum converges at x₁. So the part of φ(x₁) from b > B is at most Ce^{−c'mB}.
3. For y < x < x₁, Hölder's inequality bounds the part of φ(x) from b > B by Cφ(y)e^{−c'mBθ}, θ = (x − y)/(x₁ − y).
4. For b ≤ B and P = 1/(2B) the Legendre factor exceeds ½. So φ(x) ≤ 2F(x, P) + 3·(part from b > B) + C. (The P-dependence of the kernel is of relative order P²/t', so it adds a bounded amount.)
5. With B proportional to ln φ(y)/(x − y): φ(x) ≤ C(ln φ(y))²/(x − y)² for all y < x.
6. Start at x and step down by η = √(C/φ) ln 2φ. Each step doubles φ, and the steps sum to at most C'φ(x)^{−1/2} ln φ(x). If that were below x, φ would be infinite at a positive point. So it is at least of order x. ∎

*Soft spots:* constants in 1, kernel in 2 and 4.

*Test:* the file's (k/q)/(P² + x^q) must then be excluded for every q > 2. It is: it violates I2 (poles at Re x > 0) and positivity (log-convexity in x fails), *computed* for q = 2.1, 2.5, 3. At q = 2, I2 fails marginally.

*The ½ is sharp (argued).* Take α' = 2 and F = (k/2)/((x + P²)² + P²), with the images alone for u = ln t' < 3.42, a bounded change. For larger u it exceeds the images at every impact parameter (*computed* at four u). Its pole at x = 0 is exactly k/2; the negative partner sits at μ² ≈ 1, in H. Crossing is untested.

q = 1 holds if the lightest exchanged mass² vanishes linearly in x.

## 5. LL or KK?

Neither contains the other: R1 + R2 allow negative light residues, E1 + E2 allow cuts and continua. With q = 1 the bounds are equal. Main statement: LL for fixed sheets, K₀/V with q = 1, and K₀/(2V) under G once the Claim is checked.

*KK repairs* are right, except: Landau's lemma needs analyticity at P = 0, which R2 gives only up to x₀. Require R1 at some x ≤ x₀.

## 6. Novelty

Short generic searches, summaries only: Cite [2006.08221](https://arxiv.org/abs/2006.08221) (unitarity continued in spin) and [2202.08280](https://arxiv.org/abs/2202.08280) (growth with gravity). [2002.12390](https://arxiv.org/abs/2002.12390) (positivity at continuous spin, conformal theories) may help to derive E1. No lower bound on gravity from absorption was found.

## 7. Rating

- **LL as written: 4.** Without the average and with the Claim confirmed: 4.5.
- **Whole chain: 5.5, unchanged.** M1 and M3 still nearly say "D-branes on a torus".

To raise it: derive E1 near J = 2 from factorisation (about 6); remove M3 or finite volume (6 to 6.5); remove M1 (higher).
