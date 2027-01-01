# Nine dimensions: gluons need gravity, and its light states grow like those of one extra dimension

Continues [FORCE.md](FORCE.md) (Theorem I) and [ROBUST.md](ROBUST.md). Checks: `python -B -X utf8 nine.py` (seconds). By hand. Theorems EE and FF were each attacked once and repaired.

**In one paragraph.** Theorem I is about gluons in ten dimensions. For gluons that move in nine dimensions, with the string's trees and 16 supercharges, the same open-string loop is less singular: the attraction grows like 1/P for small momentum transfer P instead of 1/P². It is still infinite at P = 0, so with a discrete spectrum there must be a massless graviton. A graviton alone gives 1/P², which is too small compared with 1/P unless P is small, so something else fills the gap. If string-scale states do not contribute more than their natural size, the gap is filled by light spin-2 states (Theorem EE). If the attraction is also not much larger than the string's own loop, the strength of these states below mass M, counted in units of the graviton's, grows in proportion to M up to constant factors (Theorem FF). On average over a wide range of masses this is the growth for one extra dimension of length about L = 2C/κ². Growth at least this fast is derived; growth at most this fast is assumed. No extra dimension is assumed for gravity. The gluon trees, however, are those of the ten-dimensional string, so ten-dimensional kinematics is present in the input J0.

## Setting

Gluons in d = 9 with coupling g, colours as in Theorem I, a massless multiplet of 16 supercharges (one scalar besides the gluon). A(P², t) and the coefficient c are as in Theorem I. ⟨·⟩ is the average over 0 < P < λ with the weight P⁴(1 − P/λ)⁷(1 + 7P/λ): the profile of Theorem I times the measure of five transverse dimensions. (With P⁵, as in ten dimensions, some partial waves are negative.)

- **J0.** The trees A(1,Y,4,X) of the bosonic tower made by gluons and their scalar partner are those of the ten-dimensional open superstring, with all momenta in nine dimensions.
- **J1.** Unitarity at order g⁴ (I1) and growth (I2) for small P² > 0. *(I2 is meant with control near P = 0 in the measure of the average used here, see FORCE.md. It is needed to exchange average and energy integral, attack101.)* z₁, z₂ are fixed, of size about −λ₀⁴. Open strings not in the tower and lighter than λ₀ contribute at most O(g⁴λ), as finitely many massless multiplets do.
- **J2.** For 0 < P < λ₀, with λ₀ below the string scale, c(P) = κ²/P² + Σ κ_i²/(P² + μ_i²) + H(P). The sum is over massive spin-2 singlets lighter than λ₀/3, finitely many, with κ_i² = r_iκ² ≥ 0. H is everything heavier, and bounded above on 0 < P < λ₀. (A discrete spectrum. κ² = 0 is allowed. The strengths are squares because exchanging the colour labels (1,2) and (3,4) is a rotation of U(N).)
- **J3.** H ≤ hC√α' with h ≥ 0. (Heavy states have their natural size. h depends on λ₀: for circles and intervals h = 2 to 8 times 1/(λ₀√α').)
- **J4.** ⟨Σ κ_i²/(P² + μ_i²)⟩ ≤ A·C⟨1/P⟩ for all λ < λ₀, with a number A ≥ 1. (FF needs this only at λ = 2.3M.) (The light states do not attract much more than the open-string loop alone.)

Constants: a₁ = λ⟨1/P⟩ = 65/24, a₂ = λ²⟨1/P²⟩ = 26/3, a₁²/a₂ = .846, m₂ = ⟨P²⟩/λ² = 4/21, C = g⁴/(2¹⁰π⁵α'), **L = 2C/κ²**.

## Theorem EE

1. *Under J0 and J1 the tower alone gives c_v(P) = C[1/P + .46√α' + O(α'P)] as P → 0, for z₁, z₂ → 0 after P → 0.* (At the fixed z₁, z₂ of J1 the constant shifts by O(α'λ₀).)
2. *With J2 there is a massless spin-2 singlet, κ² > 0.*
3. *For every λ < λ₀, up to corrections of relative order α'λλ₀,*

**⟨Σ r_i/(P² + μ_i²)⟩ + ⟨H⟩/κ² ≥ a₁L/(2λ) − a₂/λ².**

4. *If also J3 holds and L > 12.8/λ₀, then* **Σ_{μ_i<λ₀/3} r_i/μ_i² ≥ 0.0528 L² − ½h√α' L.** *So for L > 9.5 h√α' there are massive spin-2 states lighter than λ₀/3.* (With h as for circles and intervals: L above 18/λ₀ to 73/λ₀.)

*Proof.*
1. The loop of Theorem I at P² → 0 is R(πα'/2)∫dw e^{−πwα'P²/2} with R = g⁴/(2¹¹π⁷α'²). In nine dimensions one loop momentum is missing, which multiplies the integrand by (8π²α'/w)^{1/2}. The integral becomes 2π²α'R/P. Gauge polarisations and the t² behaviour are unchanged, because the external momenta lie in nine dimensions anyway. The finite term was computed by the reviewer. The closed-string tachyon of the bosonic tower gives a cut in P² here, not a pole, but its coupling does not depend on t, so it still drops out of c.
2. All other states add positively to ⟨c⟩, as in step 2 of Theorem I. So ⟨c⟩ ≥ Ca₁/λ → ∞ as λ → 0. As H is bounded above, only κ² can do this. Step 6 of Theorem I excludes higher spin.
3. Insert J2 in ⟨c⟩ ≥ Ca₁/λ and divide by κ².
4. ⟨1/(P² + μ_i²)⟩ ≤ 1/μ_i² and ⟨H⟩/κ² ≤ ½h√α'L. The right side of 3 is largest at λ = 4a₂/(a₁L) = 12.8/L, with the value a₁²L²/(16a₂) = 0.0529 L² (rounded down in the statement). ∎

## Theorem FF (counting)

Let N(M) = Σ r_i over the massive spin-2 states with 0 < μ_i < M.

*Under J0 to J4, with A ≥ 1 and A' = A a₁√m₂ = 1.182 A, for every M ≤ λ₀/3:*

**0.0528 · L M/(A' + ½h√α'M) ≤ 1 + N(M), and N(M) ≤ A' L M,** *up to the corrections of EE.*

*Proof.* *Above.* By convexity ⟨1/(P² + μ²)⟩ ≥ 1/(m₂λ² + μ²). With J4, N(M)/(m₂λ² + M²) ≤ A a₁L/(2λ). Take λ = M/√m₂ = 2.3M < λ₀.

*Below.* In part 3 of EE the states below M, with the graviton, give at most (1 + N(M))a₂/λ². For μ ≥ M, 1/μ² ≤ 2/(M² + μ²), which is at most twice the average at λ* = M/√m₂. So by J4 at λ* the light states above M give at most A'L/M. H gives at most ½h√α'L. So 1 + N(M) ≥ (L/a₂)[a₁λ/2 − Bλ²] with B = A'/M + ½h√α'. Take λ = a₁/(4B) < M. The result is a₁²L/(16a₂B), and a₁²/(16a₂) = 0.0529. ∎

**Reading.** In k extra dimensions of size L the count grows like (LM)^k. Over a wide enough range of masses the growth here must be of the first power on average. The two bounds differ by a factor 26A², and the lower one starts at M = 22A/L. A pure second power is excluded only if λ₀L is above about 7100A³.

**What does not follow.**
- *The spectrum of an extra dimension.* One level per decade of mass, each ten times stronger than the last, satisfies the inequalities with A = 1.07. The averaged force hardly sees the difference.
- *At most one dimension.* That is J4. Only the growth from below comes from unitarity.

## Tests

| gluons on a wall in ten dimensions; tenth direction | Σr/μ² (bound 0.0528 L²) | N/(LM), largest | (1 + N)/(LM), smallest | smallest A for λL ≤ 60 |
|---|---|---|---|---|
| circle of length L | .083 L² | .32 | .16 | .88 |
| interval, wall at the end | .333 L² | .64 | .32 | 1.85 |
| interval, wall in the middle | .083 L² | .32 | .16 | .87 |

For λ₀L → ∞ the smallest A tends to 1 on the circle and 2 for a wall at the end. With A = 2 the theorem allows N/(LM) up to 2.4 and requires at least .022. So the constants are far from sharp. These rows assume that the tower carries the whole ten-dimensional strength, C = κ₁₀²/2. In the superstring the bosonic tower gives half of it, so L in the theorem is half the circle and A doubles (up to 4). On the circle c = (κ₁₀²/2P)coth(PL/2). The excess over κ₁₀²/2P comes from open strings that wind around the circle, a positive addition as step 2 requires.

**A single heavy state is not excluded by J0 to J2.** One spin-2 state at the string mass with r = 626 satisfies them for L = 100 string lengths. That is why J3 is needed. An earlier version of this note claimed the light tower without it.

## Other dimensions

- **d = 8.** At fixed z₁, z₂ < 0 the massless loop is finite as P → 0. The tower gives C₈ ln(1/P) with C₈ = g⁴/(2⁸π⁴). With the weight P³ instead of P⁴ and J0 to J2 for d = 8, **a massless graviton is forced here too** (found by one reviewer, checked by a second). The logarithm is that of two extra dimensions. The counting above has not been done for it.
- **d = 7.** The coefficient stays finite and nothing is forced.
- **d ≤ 6.** Exchange of two gluons already diverges as P → 0, so J2 fails for reasons that have nothing to do with gravity. In particular nothing follows for four dimensions.

## Weak points

- J0 is the strongest assumption and has not been derived in nine dimensions. It brings in ten-dimensional kinematics: the 1/P comes from the loop momentum that is missing.
- J2 assumes a discrete spectrum. A flat, non-compact tenth direction gives exactly c = κ₁₀²/(2P) and no nine-dimensional graviton. So without J2 the conclusion is "a massless graviton or a gapless spectrum".
- J3 and J4 are assumed, not derived. J4 is a statement about gluon scattering that could in principle be measured. H can be negative, so J4 is not implied by a measured upper bound on c alone. Given EE and J4, FF is an exercise for an expert.
- That gluons on a wall feel gravity in the extra dimension is known in string theory. [2406.00095](https://arxiv.org/abs/2406.00095) derives the count of Kaluza-Klein spin-2 masses from the short-distance force by a Tauberian theorem, starting from higher-dimensional gravity. That is the counting step of FF. New, as far as found, is that the lower half starts from gluons. The closest relative is [1906.01477](https://arxiv.org/abs/1906.01477): one-loop unitarity in anti-de Sitter space fixes the number of large dimensions from tree data. Also related: [2408.06440](https://arxiv.org/abs/2408.06440) (bounds on species), [2201.06602](https://arxiv.org/abs/2201.06602) (light spin 2 in sum rules), [2102.08951](https://arxiv.org/abs/2102.08951) (the averaging). Short searches only.

## Review

A hostile review of Theorem EE ([report](../independent/attack77/report.md)) found the wrong weight (P⁵), the unjustified light tower and a wrong remark on d = 8. All are repaired above. It rated the repaired EE 3 to 3.5. A second review ([report](../independent/attack78/report.md)) found the inequalities of FF correct and the reading too strong. It supplied the word "bounded" in J2, the counterexamples above and the shorter proof with a better constant. Rating of FF: 3.5 to 4. A third internal review ([report](../independent/review73/report.md)) confirmed EE, FF and the remark on d = 8, also with the full subtraction kernel, and corrected the range 1700A³ to 7100A³ and a constant rounded the wrong way. It rated all three 3.5. The chain stays at 5.5.
