# Hostile review of Theorem EE (tendim/NINE.md)

Text judged and quoted: NINE.md of 17:37 on 2026-12-29, i.e. after J2 was turned into an upper bound. The file changed again at 17:45, with these findings already used; see the addendum. The earlier J2 is discussed in point 3. [C] = computed in `check.py`, [A] = argued by hand only.

**Result.** The averaging weight is the wrong one for nine dimensions, so steps 2 and 3 are not proved as written. Replacing P⁵ by P⁴ repairs them and changes the numbers. The new J2 repairs the problem with the minimum. The statement that a tower must sit at 1/L does not follow, with a counterexample below. The remark on d = 8 is too pessimistic: the graviton is forced there too.

| point | verdict | why |
|---|---|---|
| 1. 1/P and C | survives | finite term computable and of the good sign |
| 2. positivity | **repairable gap** | the weight must be P⁴, the proof is wrong as written |
| 2. J2 and the massless particle | wording | J2 carries most of it |
| 3. first J2 above μ₁ | repairable gap | the new J2 is enough |
| 3. range λ < λ₀ | wording | contradictory thresholds |
| 4. "a tower must sit at about 1/L" | **repairable gap** | does not follow; needs a new hypothesis or a weaker claim |
| 5. d = 8 | wording | a true caution for a wrong reason; more can be said |
| 5. d ≤ 7 | wording | "stays finite" is false for d ≤ 6 |
| 6. novelty | wording | not trivial, close to known physics, title overclaims |

Nothing is fatal.

## 1. The loop

- R(πα'/2)∫dw (8π²α'/w)^{1/2} e^{−πwα'P²/2} = 2π²α'R/P, so C = g⁴/(2¹⁰π⁵α'). Correct [A].
- Independent check: with g² = 2g_D², g_D² = (2π)⁶g_sα'^{5/2} for a D8 brane and 2κ₁₀² = (2π)⁷g_s²α'⁴, two towers give 2C = κ₁₀²/2, exactly the exchange ∫dk/2π κ₁₀²/(P² + k²) at P → 0 [C]. This includes the T-duality relation.
- The bosonic tower alone is enough. ν = 2 has no t² term, ν = 3 gives half. In nine dimensions the closed tachyon is a cut in P², not a pole, starting at α'P² = 2. Its coupling to each pair depends on P² and the transverse momentum only, not on t, so it still drops out of the divided difference [A]. **NINE.md should say this**; Theorem I argues with a pole.
- *Finite term.* With the closed form of f_v in SHEET.md, at z → 0: c_v = C[1/P + ρ√α' + O(α'P)], **ρ = 0.459 > 0** [C; the O(α'P) is A]. It has the good sign, since f_v > ½. So "up to the finite terms" can be replaced by a correction of relative order α'λ². This uses z₁, z₂ → 0 after λ → 0 (λ⁴ ≪ |z_i| ≪ 1/α'²). For z_i of string size the finite term depends on them, and its sign is not known.

## 2. Positivity

**Error.** Line: "with the weight w(P/λ) = P⁵(1 − P/λ)⁷(1 + 7P/λ). It has a positive transform in up to nine transverse dimensions, and here five are needed."

What is positive in up to nine dimensions is the profile φ = (1 − P)⁷(1 + 7P), integrated with the measure P^{D_T − 1}dP. With D_T = 6 (ten dimensions) that is P⁵φ, correct in Theorem I. In nine dimensions D_T = 5 and the measure is P⁴dP. The weight P⁵φ is then the profile Pφ, which vanishes at P = 0. Its transform integrates to zero, so it must be negative somewhere [A]. On the actual partial waves, S⁵ with Gegenbauer index 2 [C]:

| weight | t'/λ² = 1 | 4 | 25 | 400 |
|---|---|---|---|---|
| d = 10, P⁵ | positive | positive | positive | positive |
| **d = 9, P⁵** | −.0034 (l = 6) | −.0043 (13) | −.0045 (36) | −.0045 (149) |
| d = 9, P⁴ | positive | positive | positive | positive |

(l < 150.) The kernel factor of `force.py` tends to 1 for λ → 0 or t' ≫ λ², so the last two columns do not depend on it. With it included, l ≤ 300 and three values of λ, P⁵ is negative and P⁴ positive again [C]. The negative values persist at every energy, so "all other states add positively" is false for this weight.

**Smallest repair.** w = P⁴(1 − P/λ)⁷(1 + 7P/λ), and in general P^{d−5}φ. Everything then goes through with [C]

| | a₁ | a₂ | a₁²/a₂ | λ at the minimum | bound on Σr/μ² | circle, C = κ₁₀²/2 |
|---|---|---|---|---|---|---|
| in the text | 2.4 | 6.5 | .886 | 10.8/L | .222 (C/κ²)² | .0554 L² |
| correct | 65/24 = 2.708 | 26/3 = 8.667 | .846 | 12.8/L | .212 (C/κ²)² | .0529 L² |

The true value .0833 L² is then 1.58 times the bound, not 1.5. `nine.py` needs the same change (function and docstring), and a partial-wave check, which would have caught this.

**Massless loops.** In d = 9 the box at fixed t is finite at P = 0, and the soft region ∫d⁷q/(q²(P − q)²) gives a non-analytic term ~P³ [A]. The energies t' < λ² contribute O(g⁴λ), of relative size α'λ². "Expected to vanish" can be upgraded to that.

**Does J2 assume the result?** Not literally: κ² = 0 is allowed and is excluded by the divergence. But J2 forbids every singularity other than a massless pole, so "1/P implies a massless particle" is one line. A continuum shows what J2 does: a flat, non-compact transverse direction gives exactly c = κ₁₀²/(2P), saturates the inequality, and has no nine-dimensional graviton. The honest form is: *either a massless spin-2 singlet, or a gapless spectrum of singlets*. That no spin above 2 contributes should be quoted from step 6 of Theorem I (it works unchanged); at present J2 calls the pole spin 2 by definition.

## 3. The minimum

With the first J2 (equality, λ₀ below the lightest mass) the test case failed its own condition: 12.8/L (10.8/L with the old weight) is above μ₁ = 6.28/L. The bound did not follow there.

**Is the new J2 enough? Yes**, for this purpose. Only an upper bound on c enters, and κ_i²/(P² + μ_i²) ≤ κ_i²/μ_i² for all P. Three remarks.

- κ_i² ≥ 0 can be justified: exchanging the colour labels (1,2) and (3,4) is a U(N) rotation, and ε_i is orthogonal to P, so the residue of t² is the square of one coupling [A]. Say so. Negative contributions to c (for instance higher spins at z_i < 0) only make the inequality harder to satisfy and do no harm.
- K is no longer "the attraction due to everything heavier" but any upper bound on c − κ²/P² below λ₀. The paragraph on top still uses the first meaning. K also contains the string part, about Cρ√α', and depends on z₁, z₂.
- The two thresholds in the Reading contradict each other. "λ < λ₀ needs L more than about eleven string lengths" is right (thirteen with the correct weight), and then "above the string length only if κ² < 2C/√α'" is too weak: the condition is κ² < 2C/(13√α'). At L between 1 and 13 string lengths the theorem says nothing. With only the bosonic tower as input and superstring gravity, 2C/κ² is half the circle, so the circle must exceed about 26 string lengths.

The equality in terms of the quadratic is best stated without K: **for all λ < λ₀, Σ r_i⟨1/(P² + μ_i²)⟩ ≥ a₁C/(κ²λ) − a₂/λ² (plus the string part on the left).** This is stronger than the bound at one λ.

## 4. The reading

Line: "a tower must sit at masses of about 1/L". **It does not follow.** Take L = 2C/κ² = 100 string lengths, the graviton, and *one* spin-2 state at the string mass with r = 626. Then c(P) ≥ C/P for every P below the string scale, and J2 and EE hold [C]. The same is true of about 626 string-mass states with r = 1. Nothing in J0 to J2 limits r_i or the number of states. In general r of about L²μ²/16 is enough. So a light state follows only if the total strength Σr_i of the string-scale states is known to be below .053 L²/α'. The paragraph on top does say "if that is a tower of spin-2 states coupled like the graviton", but the coupling alone is not enough, as the 626 states show.

*Repair.* Either weaken the title and the Reading to "a large attraction, or a light tower", or add a hypothesis: string-scale states contribute at most O(C√α') to K. In the string they do (the tower's own finite term is .46 C√α'). Then the light spin-2 states must supply K ≥ .212C²/κ² minus that.

Tests:

- *Circle.* c = (κ₁₀²/2P)coth(PL/2) ≥ κ₁₀²/2P [C]. The excess coth − 1 is the part of open strings that wind around the circle, a positive addition as step 2 requires (Poisson resummation) [A]. A good check, worth adding.
- *Interval with the wall at y₀ (type I').* r_n = 2cos²(πny₀/L), κ² = κ₁₀²/L. The inequality holds for all y₀; K/(κ²L²) runs from 1/12 in the middle to 1/3 at the end [C]. So r_n is not 1 and can vanish. L from the bound is right only up to a factor of about 2.
- *Consistency.* A single D8 brane on a circle has an uncancelled charge, so the test is a formal order-g⁴ statement. Type I' needs orientifold planes, and then the dilaton varies along the interval unless the charges cancel locally. The bound is unaffected at order g⁴, but "that is a tenth dimension" is safe only while the variation, of order g_sN L/√α', is small [A].
- *Type 0.* One tower, half the κ₁₀², so L = 2C/κ² is exactly the circumference and the bound is reached as well as in the ideal case.
- *T² and non-geometric cases.* Two compact directions belong to d = 8. For d = 9 with J0 there is one transverse direction in the string; a non-geometric interior would still have to satisfy the inequality, but EE cannot tell it from a circle. L is best called a length scale, not the size of a dimension.

## 5. Other dimensions

- **d = 8.** Line: "the loop of massless gluons has a logarithm too, so nothing follows directly." Wrong for this argument. That logarithm is ln t, and the sum rule is taken at fixed z₁, z₂ < 0. At fixed t the massless box is finite as P → 0 for d ≥ 7 (Feynman parameters: −∫ln(x₂x₄t) for d = 8) [A; C for d = 8 at t = −1: the change from P = 0 is .107, .020, .004 at P = .1, .03, .01]. The tower gives C₈ ln(1/P), C₈ = 8π³α'²R = g⁴/(2⁸π⁴); two towers match the D7 brane, κ₁₀²/2π [A]. With the weight P³φ (partial waves positive, [C]) and J2, **a massless graviton is forced in d = 8 too**, and minimising κ²a₂/λ² − C₈ln(1/λ) gives K ≥ (C₈/2) ln(C₈/(κ²α')) + O(C₈) [A]. That is the logarithm of a two-dimensional tower. There Σκ_i²/μ_i² diverges logarithmically, so "K = Σκ_i²/μ_i² will do" needs a cut at the string scale. This extension is mine and has not been reviewed.
- **d ≤ 7.** For d = 7 the coefficient is finite, as claimed. For d ≤ 6 it is not: exchange of two gluons gives ∫d^{d−2}q/(q²(P − q)²), which is ln(1/P) at d = 6 and worse below [A]. J2 fails there because of gluons, not gravity. So "the argument forces nothing" is right, "the coefficient stays finite" is not. (The tower's *closed-string* part is finite.)

## 6. Trivial? Overclaimed? Prior work

- Knowing string theory, the content is coth(PL/2) ≥ 1. The step that is not trivial is the direction: positivity means no other state can lower the tower's 1/P. That idea is Theorem I; EE is its reduction by one dimension plus a one-line quadratic.
- J0 already contains ten-dimensional kinematics: the trees with a ninth-direction scalar are those of the ten-dimensional string, and the 1/P comes from the *missing* tenth loop momentum. "No extra dimension is assumed" is true of gravity, but the reader should be told this.
- "Light tower" in the title is an overclaim (point 4).
- Search (four queries, abstracts and summaries only): nothing with this statement. [2408.06440](https://arxiv.org/abs/2408.06440) bounds G times the number of light species from graviton scattering; [2201.06602](https://arxiv.org/abs/2201.06602) treats light spin-2 matter in such sum rules; [2102.08951](https://arxiv.org/abs/2102.08951) is the averaging method; [2310.06888](https://arxiv.org/abs/2310.06888) and [2502.10375](https://arxiv.org/abs/2502.10375) relate gauge or scalar couplings to G. This is not evidence of novelty beyond "not found quickly".

## Rating

- **EE as written: 2** (wrong weight, overclaimed reading). **Repaired: 3 to 3.5**, with d = 8 included 3.5.
- **Whole chain with EE: 5 to 5.5, unchanged.** EE adds a corollary, not weaker input.

What would raise it: (a) an upper bound on what string-scale states can add to K, which would make the light tower a theorem (EE to about 4.5); (b) the inequality for all λ turned into a count of states, N(μ) growing like Lμ, which needs an upper bound on c as well; (c) deriving J0 in nine dimensions; (d) d = 9 and d = 8 treated together, where the power against the logarithm distinguishes the number of extra directions. (a) and (b) together might lift the chain to 6.

## Smallest set of edits

1. Weight P⁴ (P^{d−5} in general), numbers 2.708, 8.667, .846, .212, 12.8/L, .0529 L², 1.58; the same in `nine.py`.
2. State ρ = 0.46 > 0 and the order of limits; say why the tachyon cut drops out.
3. One threshold: L above about 13√α'.
4. Title and Reading: no "must sit" without a limit on Σr_i of heavy states.
5. Replace the d = 8 sentence; correct the reason for d ≤ 6.

## Addendum: the version of 17:45

The author rewrote NINE.md while this review was running. Read once.

- All five edits are in, and J3 is the missing hypothesis of point 4. Part 4 of EE follows: .053 L² − ½h√α'L, and L > 9.5 h√α' [A].
- New Theorem FF (N(M) grows like LM): I redid the algebra by hand and found no error (Jensen for the upper bound, partial summation including the boundary term, the choice λ = a₁/(4B), the constants 1.18, .026 and 45A). This is a first reading, not an attack.
- J4 is the strong new assumption. It bounds the attraction by the loop itself, times A, at all scales below λ₀. With it and the unitarity bound, c is between two multiples of C/P, so "one extra dimension" is close to an input. FF should be described as: two-sided 1/P is equivalent to linear counting.
- "Gluon scattering in nine dimensions therefore sees gravity in ten" is stronger than FF, which counts strengths only. Wording.
- The d = 8 paragraph rests on this report alone and should say so.
- Rating of EE with FF: 3.5 to 4. Whole chain still 5 to 5.5.
