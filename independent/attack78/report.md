# Hostile review of Theorem FF and the repaired EE (tendim/NINE.md)

[C] = computed in `check.py` (40 s), [A] = argued by hand. L = 2C/κ² as in the text.

**Result.** The inequalities of FF are correct and nothing fatal was found. The reading is too strong: the bounds allow towers that look nothing like an extra dimension. A shorter proof needs J4 at one scale only and doubles the lower constant.

| point | verdict |
|---|---|
| 1. Inequalities and constants of FF | survives; state h ≥ 0 |
| 1. "H is finite" in J2, used in EE part 2 | **repairable gap**: must be "bounded" |
| 2. J4 assumes half of the conclusion | survives as a theorem, wording repairable |
| 2. J3 on a circle | consistent, but h is not a pure number |
| 3. "The spectrum of exactly one extra dimension" | **does not follow**; repair by wording |
| 3. Table: "smallest A" | repairable: depends on the scan range |
| 4. Order of limits; light states at finite λ | repairable: two clauses missing |
| 5. Graviton forced in d = 8 | survives with the same repair of J2 |
| 6. Novelty | counting step is close to 2406.00095, not cited |
| 7. Strengthening | yes, cheaply |

## 1. The proof

- *Above* [A]. 1/(x + μ²) is convex in x = P², so Jensen's inequality goes the right way. λ = 2.29M ≤ .76λ₀ is allowed.
- *Partial summation* [A]. With Λ = λ₀/3 the sum is N(Λ)/Λ² − N(M)/M² + 2∫N dμ/μ³ ≤ 2A'L/M − A'L/Λ.
- *λ in the lower bound.* λ = a₁/(4B) ≤ .29M/A < M needs A ≥ 1 and h ≥ 0. With a negative h, B can vanish. Write "h ≥ 0".
- *H.* The lower bound uses only an upper bound on c, so J3 is enough. The upper bound uses J4, which does not contain H. But for this reason J4 is **not** implied by a measured upper bound on c: H could be negative. "Could in principle be measured" needs H ≥ 0 or a lower bound on H.
- *Constants* [C]. 1.18, .026, .053, 12.8, 9.5, 45 are right.
- *Positivity* [C]. The P⁴ weight (P³ in d = 8) stays positive with the kernel included, for all z_i tried and l ≤ 300.

**The line that fails** (EE, proof of 2): "In J2 only κ² can do this." J2 says only "H is finite". H = C/P is finite for every P > 0, satisfies J2 with κ² = 0, and gives no graviton. *Repair:* "H is bounded above on 0 < P < λ₀". J3 implies this, but part 2 is claimed without J3.

## 2. What is assumed

- J4 gives N ≤ A'LM by itself. J0 to J3 give the matching growth from below. So J4 excludes k ≥ 2 and J0 excludes k < 1. Honest summary: "at least one-dimensional growth is derived, at most is assumed".
- *Weaker J4* [A]. **One scale is enough**: see point 7. If the right side of J4 is multiplied by f(λ) ≥ 1, the bounds become .053 LM/(A'f) ≤ 1 + N ≤ 1 + A'f LM (h = 0). With f = (Lλ)^ε the power lies between 1 − ε and 1 + ε.
- *h on the circle* [C, analytic by A]. States above λ₀/3 give h√α' = 1.91/λ₀, plus .46√α' from the finite term. With the bosonic half strength it is 3.8/λ₀, and 7.6/λ₀ for a wall at the end of an interval. This changes FF's lower bound by less than about 15%. But h grows as λ₀ falls, so "a number" is misleading. Write **H ≤ h'C/λ₀**, h' about 2 to 8. The condition L > 9.5h√α' then reads L > 18/λ₀ to 73/λ₀, so it, not 12.8/λ₀, is the real threshold of EE part 4.

## 3. Counterexamples to the reading

1. **Sparse towers** [C]. Take masses 4/L · qʲ with strengths proportional to the mass. EE part 3 holds at every λ, with

   | q | 2 | 10 | 30 | 50 | 100 |
   |---|---|---|---|---|---|
   | smallest A | 1.000 | 1.07 | 1.40 | 1.69 | 2.27 |

   So with A = 1.07 there may be one level per decade of mass, each ten times stronger than the last. The averaged force is almost blind to it. J3 holds with h' (point 2) between .5 and 5.0 for q = 10, depending on where λ₀ falls, and at most 14 for q = 100; known cases have 2 to 8. So all hypotheses hold. These are spectra the inequalities allow, not known theories.
2. **Wrong local power** [C]. A density of states that rises like M over a factor 30 in mass (two extra dimensions), then drops and repeats, needs only A = 1.17.
3. **Range** [C]. The two bounds differ by a factor 53A². A pure M² law fits between them until M has grown by that factor. Starting at 45A/L this needs λ₀L above about 7000A³, that is 57,000 for A = 2, not "some hundreds".

*Failing line:* "That is the spectrum of exactly one extra dimension". *Repair:* "on average over a wide enough range the total strength grows like that of one extra dimension".

Test cases:

- *Circle, interval.* Correct. "Smallest A" .88/1.85/.87 comes from stopping at λL = 60. For λ₀L → ∞ the values tend to 1 (circle), 2 (wall at the end), and twice that for the bosonic half: at λ₀L = 1000 they are .87, 1.81, 1.73, 3.62 [C]. So **A = 2 does not cover the interval with half strength; A = 4 does**. With each A inserted all bounds hold [C].
- *Two directions, L₂ = L₁/50* [C]. A = 1.5, 3.8, 7.7 when the tower is followed to 2, 5, 10 times 2π/L₂. J4 thus tolerates a second dimension that opens near the top.
- *Warped, gapped, type I'* [A]. A gap well above 45A/L is excluded. A transverse linear dilaton would give c below C/P, but there the trees change and J0 fails. In type I' the dilaton varies by about g_sNL/√α', which vanishes as g → 0 at fixed L, so the order-g⁴ statement survives.

## 4. Corrections and limits [A]

- For z_i → 0 at fixed λ the massless loop gives c a piece g⁴λ³/|z|^{1/2}, which diverges. So "z_i → 0 after λ → 0" does not cover finite λ. *Repair:* fix z_i once, with |z_i| about λ₀⁴ and λ₀ below the string scale. For all λ < λ₀ the massless pieces are then O(g⁴λ₀), relative size α'λλ₀. H depends on z_i, so J3 is meant at these values.
- FF omits the phrase "up to corrections of relative order α'λ²", which its lower half inherits. λ ≤ .1λ₀/A there, so it is harmless.
- Positivity covers t' ≥ λ². "Any other states are allowed" is safe as λ → 0, but at finite λ unknown states with t' < λ² enter with no fixed sign. *Repair:* assume that open states lighter than λ₀ contribute O(g⁴λ), as a fixed number of massless multiplets does.

## 5. d = 8 [A]

C₈ = g⁴/(2⁸π⁴) is right. At fixed z_i < 0 the region t' < λ² vanishes as λ → 0, so with H bounded above the logarithm forces κ² > 0. (With z_i → 0 the massless loop has a logarithm of its own, so z_i must stay fixed.)

## 6. Prior work (searches, abstracts, one paper read through a summary)

- [2406.00095](https://arxiv.org/abs/2406.00095) (De Luca, De Ponti, Mondino, Tomasiello) derives the Weyl law of Kaluza-Klein spin-2 masses from the short-distance force, with Karamata's Tauberian theorem. **This is the counting step of FF. Cite it.** It assumes higher-dimensional gravity; FF gets the lower half from gluons.
- [1906.01477](https://arxiv.org/abs/1906.01477): same logic in anti-de Sitter space; correctly cited. [2408.06440](https://arxiv.org/abs/2408.06440) bounds G times the number of light species (as described in the earlier review, not reread); a different statement.
- Given EE and J4, FF is an exercise for an expert. I found no paper with the combination; the search was short.

## 7. Cheap strengthening

**One-scale FF** [A, constants C]. Use J4 only at λ* = M/√m₂ = 2.29M. For μ ≥ M, 1/μ² ≤ 2/(M² + μ²) ≤ 2⟨1/(P² + μ²)⟩ at λ*. The light states above M then give at most A'L/M, without partial summation. So

**.053 LM/(A' + ½h√α'M) ≤ 1 + N(M), and N(M) ≤ A'LM.**

For small h the constant doubles, the threshold 45A becomes 22A, and 53A² becomes 26A².

- *d = 8* [A, sketch]. Assume ⟨light sum⟩ ≤ (C₈/κ²)[ln(1/λ√α') + b]: an additive constant, not a factor. Differences between two scales cancel the logarithm and give N(M) between constants times (C₈/κ²)M². A factor A > 1 would spoil this. With d = 9 this gives k = 10 − d: the best next step.
- *Sharp constant.* If the force ratio tends to 1, Karamata gives N → LM/π, but example 1 shows how slowly.
- *J3 from J4* [A]. If N ≤ A'LM is assumed above λ₀/3 too, partial summation gives at most 12A'C/λ₀ for the heavy spin-2 states. One hypothesis then replaces most of both.
- *J4* could not be derived. In the examples A is the number of open-string towers (Theorem J) times a position factor from 1 to 2, so "finitely many towers" may replace it [A].

## Rating

- **FF alone: 3.5** as written, **4** with the one-scale proof and honest reading.
- **Whole chain: 5.5.** FF makes the EE part a real statement, but adds assumptions and predicts nothing outside string theory.

What would raise it: J4 derived from a finite number of open-string towers; the d = 8 and d = 9 counts in one theorem; J0 derived in nine dimensions. The first two might bring the chain to 6.
