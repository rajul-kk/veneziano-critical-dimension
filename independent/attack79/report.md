# Hostile review of STRETCH.md (Lemma, Theorems GG and HH)

[C] = computed in `check.py` (seconds), [A] = argued by hand. "Text" = `tendim/STRETCH.md`.

**Result.** Nothing fatal. The algebra, K₀, the sharp count, the rigidity proof and the Tauberian theorem are right. Four statements are wrong or unproved as written: the limit z₁, z₂ → 0, the use of GG for a single theory, "finite range" in HH, and the polarisations in d = 4. All have short repairs. S1 and S2 fix c(P) completely, S3 says it is a sum of poles, and GG equates the two.

| point | verdict |
|---|---|
| 1. K₀ and G_k | survives |
| 1. "c for z₁, z₂ → 0" with a massless tower | **repairable: the limit is infinite** |
| 1. Lemma at ℓ = 0 | holds only for k = 1; say so |
| 2. S3, S4 and the identity | repairable: a limit theorem, stated as exact |
| 2. "J4 is no longer needed" | true, but traded for S1 and S2; J3 is still inside S4 |
| 3. GG 1 to 5 | survive in the limit; "sharp" only at ℓ₁ = L |
| 4. HH, Tauberian theorem and constant | survives, and needs less than S4 |
| 4. "Fixed finite range" | **wrong**, repairable |
| 4. Polarisations in d = 4 | **do not exist**, repairable |
| 4. P²c → κ² means a graviton | repairable: one hypothesis missing |
| 5. Orientifolds, branes, Wilson lines, B-field | mostly survives; GG needs both pairs on one stack |
| 6. Citations | correct; closest prior work missing |
| 7. Strengthening | four cheap ones |

## 1. The Lemma

- *K₀* [C]. The box of one massive multiplet, g⁴∫dT T³(4πT)^{−d/2}e^{−m²T}, with T = π²α'²/s gives G_k at P = 0 and K₀ = g⁴(π²α'²)^{4−d/2}(4π)^{5−d}. This equals the text's K₀ for d = 9, 8, 4: g⁴/(2⁸π⁵α'), g⁴/(64π³), 4π⁵α'⁴g⁴.
- *Corrections* [A]. With one boson and one fermion tower the numerator is exactly constant, also with an offset. What remains is the factor |2 sin πx|^{α'P²} on each edge. At large w it averages to Φ(P²) = [Γ(1+a)/Γ(1+a/2)²]², a = α'P², so Φ = 1 + π²a²/12 + .... Further terms are down by e^{−πw}. For ℓ ≫ √α' the region w → 0 is cut off by e^{−ℓ²/4s}.
- *ℓ = 0* [A]. G_k(0; P) diverges at w → 0 for k ≥ 2. For k = 1 that region is a relative α'P². So the Lemma needs "ℓ > 0 or k = 1".

**Failing line:** "for z₁, z₂ → 0" (Setting). At fixed P > 0 the two cuts of the massless loop overlap at z = 0. Near x = i0 the loop has a term linear in x = √z. The orderings add there; they do not cancel [A]. So c contains g⁴P³/|z|^{1/2}, which is infinite in the limit. *Repair:* z_i = −ηP⁴ with fixed η > 0; the term is then a relative α'P². Towers with 2m_j > P/√2 have no such problem, so HH is not affected.

## 2. What S3 and S4 do

- *One theory or a family.* S4 is a limit at fixed ℓ_jP. In one theory the ℓ_j are fixed, so P√α' → 0 sends every ℓ_jP to 0. The identity is therefore proved only for a family with √α'/L → 0, as a limit of rescaled measures. **Failing line:** "Under S1 to S4 with d = 9", followed by exact statements, "for every M > 0" and "the spectrum is exactly". *Repair:* say "in the limit √α'/L → 0", or use point 7a. Item 2 is different: only P → 0 is needed, and it holds in one theory if H is bounded.
- *H.* Heavy spin above 2 can enter with either sign, and S3 allows this. "H negligible" is J3 again: H ≤ hC√α' with h ≪ L/√α'. The text should say so. The assumption can be dropped (7a).
- *S3 is not literally true with a massless tower* [A]. The gluon pair gives a cut in P² starting at 0, of relative size α'P². H must allow it.
- *Is the answer already in S1 + S3?* The closed formula is the assumption; no unitarity or growth is used any more. An offset m_j with ten-dimensional trees is kinematically a momentum or winding in a flat extra direction. So flat transverse directions are put in through S1. The result is that the offsets fill them with a density. "Neither the closed strings nor the compact space is assumed" is too strong.
- S1 must also say that Y and X have the *same* offset (a gluon never changes the tower). The factor e^{−m²T} needs it.

## 3. Theorem GG

- *1, 2.* Correct. Both sides are tempered, since Σr_i/(1 + μ_i²) converges.
- *3.* Constants are right. The Selberg functions decay like 1/μ² and their transform vanishes at ±ℓ₁. This suffices after a slight dilation and smoothing.
- *Sharpness.* Equality is reached at ℓ₁ = L (circle). For ℓ₁ < L only the slope L/π is shown to be sharp.
- *4, 5.* Correct. The bound on μ₁ is not optimal (7b). In 5 a state that does not couple to these gluons is invisible, as the text's own interval shows. Write "the spectrum seen by the gluons".
- *Counterexamples tried.* Weighted averages of circles of different lengths obey every hypothesis with non-integer n_j, and obey all bounds. Intervals with y = ½ − ε have ℓ₁ = (1 − 2ε)L and integer n_j, so there is no gap below ℓ₁ = L. Rigidity is stable: Σ_{i≥1} r_i sinc²(ℓ₁μ_i/2) ≤ L/ℓ₁ − 1. With n₀ massless towers (gluons at the end of an interval: 2) replace L/ℓ₁ by n₀L/ℓ₁ in item 3.

## 4. Theorem HH

- *Tauberian theorem* [A]. The kernel falls with ℓ, so P²c bounded gives N(ℓ) = O(ℓ^k). Near 0 it behaves like ℓ^{2−k}, integrable against ℓ^{k−1}dℓ. The Mellin transform on Re s = k is Γ(s/2)Γ((s−k+2)/2) up to an exponential factor: convergent, no zeros. Both directions hold, also for κ² = 0 and for k = 1.
- *Constant.* 3/(8π⁴) is right.
- *S4 is not needed* [A]. With all m_j > 0, the corrections to P²c vanish as P → 0 in a single theory.
- *Infrared.* At order g⁴ only stretched pairs run in the loop, with threshold 2m₁. No problem.

**Failing line 1:** "attract with a fixed finite range". G₆(ℓ; P) contains P⁴ ln P [C]. In position space each tower gives a potential ∝ (r² + ℓ²)^{−7/2}: a power, not a finite range. *Repair:* "the potential falls like 1/r⁷, the ten-dimensional law, instead of 1/r".

**Failing line 2:** c "is the t² coefficient of Theorem I". That needs ε₁ ⟂ ε₃, both orthogonal to all momenta. In d = 4 with P ≠ 0 the momenta span three dimensions and leave one direction. *Repair:* take all ε equal to that direction, or use scalars. The maximally supersymmetric prefactor has the same x² coefficient, up to terms of order P⁴.

**Failing line 3:** "a massless graviton ... exists if and only if". The theorem is about P²c. *Repair:* assume that c is a Källén–Lehmann integral over μ², absolutely convergent. Then P²c → κ² is exactly the weight at μ = 0, with or without a gapless continuum. Massless scalars and vectors do not reach t².

*Is it trivial?* For a flat torus, yes: density of windings = 1/volume. The converse, without a lattice, is a short addition.

## 5. Other backgrounds [A]

- *Orientifolds.* Image strings give the 2nL ± 2y terms. The Möbius strip has no trace for disjoint colours. The identity holds.
- *Several branes.* With pairs 1,2 and 3,4 on different stacks the closed residues are products of two different couplings and may be negative. S3 fails, and GG with it. HH survives.
- *Wilson lines* shift the ℓ_j; n_j stays a count of states, so never negative.
- *B-field on tori.* The identity holds in the open-string metric, with g the measured gluon coupling.
- *Fractional branes, intersecting branes, curvature.* Incomplete or shifted towers: S1 fails.

## 6. Prior work (abstracts and search summaries only)

- 1312.6884 (Lev, Olevskii) and 1905.01319 (Hartman, Mazáč, Rastelli) are what the text says.
- **Missing and closest:** [2112.00750](https://arxiv.org/abs/2112.00750) (Collier, Mazáč, Wang). It bounds brane tensions from open-closed consistency of the annulus and notes the link to sphere packing. ℓ₁ ≤ L is that kind of bound in a limit.
- [2406.00095](https://arxiv.org/abs/2406.00095): Weyl law of spin-2 masses from the short-distance force. Named in the previous review, still not cited.
- [hep-th/9702203](https://arxiv.org/abs/hep-th/9702203): finitely many degrees of freedom cannot reproduce supergravity on curved spaces. Relevant to HH.

## 7. Cheap strengthening

**a. Finite α', without S4** [A, sketch]. By point 1 each tower gives K₀Φ(P²)G_k plus a function analytic in P² for |P²| < 1/α' (apart from its own open-string cut from −4m_j²). On P = iμ, a real function of P² times P is imaginary and drops out of the even extension. So for d = 9 and μ < 1/√α' the identity holds for **any** analytic H, large or small, with κ_i² replaced by κ_i²/Φ(−μ_i²). The only extra term is the gluon-pair cut, a smooth background of relative order α'μ². The bounds then need test functions cut off at 1/√α'; I expect errors of about √α'/ℓ₁ but did not derive them.

**b. Better gap** [A; tested on intervals, C]. The best test function of type ℓ₁ gives, for π/ℓ₁ < μ₁ < 2π/ℓ₁, **μ₁(L − ℓ₁)/2 ≤ −tan(μ₁ℓ₁/2)**. For ℓ₁ = .6L this is 7.25/L against 8.38/L in the text.

**c. Upper bound on four-dimensional gravity.** For all k the identity reads Σn_j(4πs)^{−k/2}e^{−ℓ_j²/4s} = (κ²/K₀)Σr_i e^{−sμ_i²}. The Cohn–Elkies argument gives κ² ≤ K₀A_k/ℓ₁^k. The published value for k = 6 is A₆ = 64 × .08084 = 5.17 (5.21 here with a coarse program, [C]). So

**κ₄² ≤ 0.103 g⁴/(α'²m₁⁶)**, m₁ the lightest stretched string.

The ℓ = 0 term is infrared divergent in d = 4. Replace it by a small separation y, √α' ≪ y ≪ ℓ₁, so that the lightest string has ℓ₀ = y and all others ℓ ≥ ℓ₁ − y. Two things must be added: the residues are positive only for μ_i y ≪ 1, so the large-μ tail needs a growth bound; and corrections of order y/ℓ₁. Not proved here, but plausible.

**d. d = 8.** Same argument with A₂ ≈ 1.15 [C]: κ² ≤ 1.5·10⁻⁵ g⁴/(α'²m₁²), at fixed z_i < 0. The logarithm at ℓ = 0 drops out for weights in P with zero integral.

## Rating

- **GG alone: 4.** Clean and sharp, but the mathematics is standard and the input is nearly the flat extra dimension. **HH alone: 3.**
- **Whole chain: 5.5, unchanged.** GG removes the loose constants of FF but does not weaken the main input, the string trees.

What would raise it: S1 for stretched strings derived from gluon scattering instead of assumed; 7a with explicit errors and 7c with the infrared step proved (GG and HH together about 4.5); a statement about offsets for non-flat spaces; or a consequence that fails in some theory people take seriously (6 or more).
