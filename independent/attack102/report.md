# Attack on Theorem Ω

**Verdict.** The number is right and the theorem stands after repairs. No fatal error. But part 3 is not a new derivation: its logic is stated in Tseytlin's 1995 paper, and the same coefficient follows from textbook anomaly cancellation. On the other side, the proof uses far more than it needs. Parts 1 and 3 hold without finite volume, without a charge lattice and without the heterotic loop integral. That stronger theorem (Ω′ below) is the best thing here.

Marks: [C] computed in `check.py`, [H] by hand, [S] read in a source.

## Findings, most severe first

**1. Part 3 as "the test read as a derivation" is in the literature. Severe for novelty.** [S], [C]
- Where: "What is known and what is new".
- Tseytlin (hep-th/9510173, p. 7) writes that the BF⁴ coefficients are determined "just by the field theory", and that supersymmetry then implies "that the coefficient of the F⁴-term is fixed uniquely by the low-energy field theory and thus must be the same in the two string theories".
- In numbers: Green-Schwarz cancellation with Tr_adj F⁶ = 15 trF² trF⁴ and H = dB − (κ²/g²)ω, plus the superinvariant that joins trF⁴ to BtrF⁴, gives g⁶/(2¹¹π⁵κ²) exactly. Equating this to the disk gives 1/(2⁹π⁷) in a few lines, with no lattice.
- So "not used: anomalies" is true, but the averaged equation is the supersymmetric partner of the anomaly condition (BOUND.md says so for the group). It should be said for the number too.
- Repair: cite this passage. Claim only that the anomaly is replaced by the F⁴ equation.

**2. The E8 × E8 limit and the open-string limit have also been argued bottom-up.** [S]
- Bedroya and Hamada (2303.14203, sections 5.1 and 5.2) argue from Swampland principles that E8 × E8 and Spin(32)/ℤ₂ supergravity on a circle are dual to each other, and that strong coupling of the second is type I. They use BPS completeness, even self-dual charge lattices and anomalies.
- This paper is not cited in MEET.md. Part 2 differs in its assumptions (finite volume, F⁴ equation), not in its conclusion.

**3. O3 is much too strong for parts 1 and 3.** [C], [H] See Ω′. The lattice integral, WW, a second cusp and strong approximation can all be dropped there. This removes the suspicion that the heterotic string enters through B1, B2 or the integral. For part 2 the suspicion stays, see finding 4.

**4. Part 2 is partly put in by B2.** [H]
- The step from "L is spanned by charges" to "some charge is in a spinor class" is valid. The projection L → K = D16⁺ is a homomorphism. If no charge had a spinor image, the charges could not span L.
- But the state may carry winding charge, that is, charge under the B-field. Nothing shows an unwound spinor particle in ten dimensions. For a wound state the class also depends on the origin chosen for the Wilson line.
- B2 has rank N_V + 1, so it already demands states with B-field charge. No open string has such charge. So "states that no open string supplies" follows from B2 alone, before any theorem. The output is their colour class and unimodularity.
- Repair: write "some state, possibly wound around the circle". Say that B2 assumes the wound charges.
- There is no conflict with weakly coupled open strings: these states are heavy there.

**5. The match of shape with cases 2 and 3 of Theorem 59 is misleading.** [H]
- The single trace p₄ belongs to the D16 cusp at every coupling. The weakly coupled heterotic SO(32) string sits at the same cusp, is in case 3, and has the same single-trace F⁴ term, at one loop.
- So the shape tells D16 from E8 + E8. It does not tell case 2 from case 3.
- What does tell them apart is the order in the coupling. In case 2 the term is a tree, so κ² ~ g⁴/α'². In case 3 no single-trace F⁴ is allowed at tree level, so g⁶/κ² must be of loop order and κ² ~ g².
- "No disk gives that" is empty for E8, where trF⁴ is proportional to (trF²)² and there is no disk.

**6. The formula for C is exact only for the single-trace part.** [C], [H]
- The equation leaves a term c(dilaton)·(Σf²)² free. The heterotic tree has one. "The coefficient is Σ_i τ(y_i)/(128π⁵a)" is therefore false as a statement about the full F⁴ term. The zero for p₂² found by the script belongs to the heterotic loop only.
- The comparison with the disk uses only p₄, so the number survives.
- Repair: say "the coefficient of Στ(f_i), modulo (Σf²)²".

**7. "F is independent of the dilaton" is assumed but can be proved for p₄.** [C], [H]
- At fixed nine-dimensional dilaton, let the averaged F scale as ρ^s, with ρ ~ R. The first-order constraint gives (1 − s)F̄ = 3x²F₀₀, and (s − 3)F₀₀ ∝ δ. The only homogeneous mode is s = −5, and it is (x²)². The constant term is (x²)² too.
- For D16 p₄ is not divisible by p₂. So the p₄ part is exactly linear in ρ with a fixed coefficient, for every dilaton. In ten dimensions it is then independent of the dilaton.
- "No homogeneous solution, so F̄ equals the integral" is therefore valid for p₄, including the constant, and not only at leading order. This closes a listed weak point.
- The comparison is legitimate. The dilaton is a modulus, so weak coupling can be reached. At fixed nine-dimensional dilaton R → ∞ is itself the weak open-string limit.

**8. The assumptions do not match WW.** [H] WW, as stated, needs the F⁴ equation in seven dimensions when d = 9. O3 gives it in d = 9 only. Repair: use Ω′, or quote EQUATION.md for d = 9 and TT with k = 1.

**9. Factor 2 in the text.** [C] "Σ_q (q·x)⁶ summed over the roots = 30 p₂p₄" counts each pair ±q once. All 480 roots give 60 p₂p₄. Harmless in MEET.md, because the constant is taken from the integral. It gives a wrong factor 2 in a direct derivation.

**10. Small points.**
- "Not used: any loop of open strings". The loops of massless gluons on the circle are used. Say "of massive open strings".
- "Absence of tachyons not used": 16 supercharges imply it.
- N_V = r + 1 is right: r + 2 vectors, one in the gravity multiplet. An extra U(1) is excluded by Lemma 1, a second factor by the rank (or by Lemma 2 in Ω′).
- The W charges at the cusp are exactly the ten-dimensional roots, with all momenta. This needs a circle without a twist, and that massless charged vectors do not depend on the dilaton. Both are fine.
- Γ has finite index in O(L), so it can split the classes of cusps further. Up to O(II₁₇,₁) there are two, D16⁺ and E8 ⊕ E8. The proof needs only that both occur in one connected space, which holds.

## The number, recomputed

| Step | Result | How |
|---|---|---|
| Averaged equation on hyperbolic space with the kinks of the W loops | x²F̄ = (Kρ/15) Σ_all roots (q·x)⁶ | [C], no integral |
| Loop of a charged multiplet | K = √π(4π)^(−9/2)√(2/a), times F⁴ − ¼(F²)² | [H], [C] |
| Ten-dimensional coefficient | Στ(y_i)/(128π⁵a), as in MEET.md | [C] |
| BPS unit | 1/a = g²/(4κ²) | [H], [C] |
| Gravity side | g⁶/(2¹¹π⁵κ²) | [C] |
| The same from anomaly cancellation | g⁶/(2¹¹π⁵κ²) | [C] |
| Disk | g²π²α'²/4 | [C] |
| Ratio | κ²α'²/g⁴ = 1/(2⁹π⁷) | [C] |

- *The BPS unit without strings.* Reduce e^(−2φ)(R/2κ² − F²/4) on a circle at fixed nine-dimensional dilaton. The moduli have the metric (d ln R)²/κ² + dA²/R². This is a unit hyperbolic space with θ = κA/R. The W mass gA/R is gθ/κ, and must equal √(2/a)·√2·θ. So Polchinski need not be quoted. That one power of the dilaton multiplies both terms is ten-dimensional supergravity.
- *The disk.* For SO(32) the orientifold factor multiplies F² and F⁴ alike, so fixing F²/(4g²) with tr T² = 1 fixes the F⁴ term.
- *Double counting:* none found. The gravity side contains g and κ and no α'. The disk contains g and α' and no κ.

## Is the agreement with Theorems I, J and BB a real check?

It is a real check of the factors 2 and π in both chains. It is not independent evidence for the physics. Both chains describe the type I string, which exists, so correct calculations must agree. Finding 1 also gives the reason: gravity in the open-string loop, and the anomaly that the same exchange cancels, are two parts of one amplitude. Say "check of normalisations", as the text does, and drop "This was not adjusted" as an argument.

## Ω′: the same result with far less

*Assume O1, O2 with rank at least 3, and at large radius on a circle without a twist: the F⁴ equation of EQUATION.md, and W bosons (the momentum modes of ten-dimensional massless vectors) as the only singularities of F. Then the gauge algebra is so(32) with no further vectors, the coefficient of Στ(f_i) is g⁶/(2¹¹π⁵κ²) at every coupling, and κ²α'²/g⁴ = 1/(2⁹π⁷).*

*Proof.*
1. At large radius average over the Wilson lines. Their periodicity is gauge invariance in ten dimensions. No Γ, lattice, duality or finite volume is needed.
2. The averaged equation gives x²F̄ = (Kρ/15)Σ(q·x)⁶ over all ten-dimensional roots. Weights are equal, because every root has every momentum.
3. Lemma 1 of BOUND.md excludes neutral directions. Lemma 2 allows a second component only if each gives c(x²)³.
4. so(2N+1) would need 2N + 1 = 32, sp(N) 2N + 64 = 32, so(2N) 2N = 32, and su(n), n ≥ 3, fails. Only so(32) passes [C to rank 20, all ranks by Lemma 3]. It is not c(x²)³, so it stands alone.
5. The constant is the table above, the dilaton is finding 7. ∎

Rank 3 cannot be lowered to 2 by this argument alone: so(5) as the whole group passes, since in rank 2 every such sum is divisible by x².

Finite volume and the lattice are then needed for part 2 only. This is new text, checked by its author only.

## Routes to a 7

**A. Sixteen supercharges from the gluon side. Works by hand, gives perhaps 5.5 to 6.**
- Theorem DD gives only the massless spectrum of Yang-Mills theory with 16 supercharges, and it uses anomalies and tachyon conditions. A shorter way: assume that the gluon trees carry 16 global supercharges (Theorem 43 allows this).
- Theorem I gives a massless spin-2 singlet. States form multiplets of the unbroken global supersymmetry, so there is a massless spin-3/2 singlet as well.
- Test: the four-particle factor of the loop, δ⁸(Q) in four-dimensional notation, has the component ⟨13⟩³⟨12⟩ for gluon and gluino on each edge. It does not vanish at s₁₂ = 0 with ⟨12⟩ ≠ 0. The exchanged helicity is 3/2. So the pole that gives the graviton gives a gravitino too [H].
- A massless gravitino coupled to matter means local supersymmetry (quoted, not proved). This is O1.
- With Ω′: *open-string trees with 16 supercharges, one-loop unitarity and growth give gravity, SO(32) and Newton's constant, with no anomaly, no tachyon condition, no exchange rule for other strings and no finite volume.*
- To be done: Theorem I for SO(N) and USp(N) without the inputs of BB, and a proof that supersymmetry holds in the loop when the group is not yet known.
- The outcome is a known theory, so a 7 is not honest for this alone.

**B. The heterotic branch, case 3. The most promising way to a 7, not finished.**
- The F⁴ equation alone cannot settle it. The mixtures of Corollary 60 have no single-trace tree term, and the tree term (trF²)² is the free function c(dilaton). The heavy poles are not BPS and do not enter F.
- The published six-gluon result (2612.39162, as quoted in MULTIPARTICLE.md, not read by me) leaves two solutions: β = 1/m₁ and β = 0. The contact term of the double trace is Kβ, so it is a tree-level t₈(trF²)².
- Supersymmetry ties this term to the R² term and to the Lorentz Chern-Simons term in H. Anomaly cancellation in ten dimensions fixes the strength of the latter to κ²/g². That would exclude β = 0 and fix m₁² = g²/κ². For the heterotic string m₁² = 4/a = g²/κ², so it is consistent [H].
- Missing: the exact factor between Kβ and the R² term; a replacement for the parity C and the four-dimensional input; and all n. In EQUATION.md the constant c' links the R² vertex and c(dilaton) for d ≥ 5, so the first step may be possible without strings.
- If all three were done, both branches would follow from gluon trees with 16 supercharges: *either type I or heterotic, with every constant fixed.* That could honestly be a 7. The first step alone would be about 5.5.

**C. Weaker finite volume for part 2, given open-string trees.** Replace B1 and B2 by one assumption, a BPS string with unit charge under the B-field. Inflow then gives a chiral so(32) algebra at level 1, and modular invariance gives the spinor class. This works in outline but is close to Kim-Shiu-Vafa (1905.08261), so it adds little.

**Best route:** A with Ω′ now, then B.

## Novelty search

- hep-th/9510173: read in the relevant parts. Contains the argument of part 3, see finding 1.
- 1604.00324 (Green, Rudra): abstract and passages. The trF⁴ terms are protected as partners of the anomaly-cancelling terms.
- 2303.14203: relevant passages, see finding 2.
- 2412.03640: search summary only. Dualities from finiteness of amplitudes.
- 2606.09980: summary only. Tree-level bootstrap with half-maximal supersymmetry. It leaves the ratio of gauge to gravitational strength open and suggests a combined gluon and graviton analysis. Relevant to route B.
- 2212.03871: summary only. Unitarity of tree ansätze forces graviton exchange and bounds the rank at a maximal coupling.
- 2110.10157: summary only. Different method (small instantons).
- 1006.1352: known through the project's notes and a search summary, not read again.
- Not found in five short searches: the averaged F⁴ equation as a replacement for the anomaly in ten dimensions, or the combination with gluon bootstrap results.

## Scores

| | Rating | Novelty |
|---|---|---|
| Ω as written | 4 | 3 |
| Ω′ | 4.5 | 3.5 |
| Ω′ with route A, if completed | 5.5 to 6 (estimate) | 5 |

It is a correct and pleasant consistency result. The outcome is known, and the core of part 3 is thirty years old.

## Not checked

- Theorems 35, 43 and I, and the proof of XX (taken as given), including unimodularity.
- The F⁴ equation itself. My derivation uses its coefficients. That it reproduces the disk and the anomaly value is a strong test of them for k = 1.
- That no other light charged state appears at large radius. It is an assumption in Ω′.
- The six-gluon paper, and the factor between Kβ and R² in route B.
- The homogeneous modes were found by computer for up to three directions (half-integer powers) and by a short argument for the shape in general.
