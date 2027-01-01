# Hostile reading of Theorem DD and condition G2' (tendim/GROUP.md)

**Which text.** Points 1 to 7 judge GROUP.md as it stood when the review began; line numbers are of that version. The file was changed at 17:42 on 2026-12-29 from an unfinished draft of this report. That draft contained an error of mine, now copied into the theorem. See "The changed text" first. Theorems BB, F, CC, E, I and J were not refereed again.

**Overall.** In the text as submitted there is no fatal error. The number 32, the group list and the statements on U(N) and USp(N) are right. But G6 is not sharp enough to give 32: the answer depends on how the two divergent surfaces are compared (another choice gives N = 8), and the divergence can be absorbed in α' for every N. Step 2 reaches a true conclusion by a wrong argument. G2' says what it should. **In the changed text, the new last sentence of Theorem DD and step 5 are false.**

Scripts: `oneedge.py` (4 s), `groups.py` (instant).

| point | verdict |
|---|---|
| changed text, step 5 and last sentence of Theorem DD | **fatal for that sentence**, repairable by withdrawing it |
| 1. single trace = N × strip + Möbius | survives; one line of derivation missing |
| 2. spinor part drops out | conclusion survives (computed); reason given is wrong: repairable gap |
| 2b. non-zero coupling, meaning of "finite" | repairable gap, serious |
| 3. coefficients and 32 (steps 3 and 4) | numbers survive; step 4 is a sketch and G6 lacks the comparison rule: repairable gap, serious |
| 4. U(N) (step 5) | survives, matches the literature |
| 5. other solutions (step 6) | survives given the bold clause of G1; false without it |
| 6. G2' | survives, not circular, **still needed** if the bold clause goes |
| 7. claims, prior art | wording |

## The changed text (17:42)

> Line 50: "The clause of G1 that every index belongs to a gauge factor is not needed."
> Line 57: "The anomaly gives N ± 32 ± k = 0 […]. The only solution in integers is k = 0, N = 32, antisymmetric."

This came from my draft, which gave all k empty-end towers the same chirality. Nothing forces that. With k₊ towers of the chirality of the tensor and k₋ of the other, the conditions for the antisymmetric tensor are

N + (k₊ + k₋)/2 = 32, N − 32 + k₊ − k₋ = 0, so k₊ = 3k₋ and N = 32 − 2k₋.

- **Counterexample: SO(30), antisymmetric fermions, three vectors of the same chirality and one of the other.** 30 + 2 = 32 and −2 + 3 − 1 = 0. The other anomaly terms are products of traces, which G3 allows forms to cancel.
- `groups.py` lists all solutions: every even N from 2 to 30 with the antisymmetric tensor, and N = 2, 4, 6, 8, 10 with the symmetric one.
- All of them fail G2' and the bold clause (a lone fermion tower between a gauge index and an empty end).

*Repair:* delete the sentence on line 50. Replace step 5 by "Empty ends are excluded by the clause of G1, or by G2'. G6 and the anomaly alone do not exclude them: SO(30) with 3 + 1 vectors passes both." On line 65 delete "and step 5". U(N) and USp(N) fail G6 with any number of empty ends, so that part may stay.

The other changes (the two clauses of G6, Θ, the total derivative, the title, the citations) say what they should. "It computed the ratio 64" (line 65) should read "the integrands were compared; the measure factor 64 is by hand".

## 1. Step 1 (line 53): survives

> "By Theorems F and CC both are sewn from the same trees. An unoriented tower of bosons has (−1)^m times its massless symmetry at level m, by the rule −(−1)^m for the two edges."

Argued.
- Let Θ = (swap of the two indices) × (−1)^m. By the rule −(−1)^m for the two edges, Θ commutes with every gluon emission. A tower is made from its lowest state by emissions, so Θ is one constant on it. This derives the alternation. It uses only Theorem F, so it holds for the fermion tower too.
- The constant is the symmetry of the massless state. For vectors it is fixed by the adjoint: −1 for SO(N), +1 for USp(N). Unitarity adds only that the vectors are gluons. For the fermions the constant is free in step 1, and the anomaly fixes it. G6 does not see it (point 2).
- Colour, computed for SO(6): on one named edge the strip gives N/2 and the Möbius strip ε/2, and the strip has two edges.
- *Gap.* Trees and unitarity fix cuts. The divergence at hand is local in the open channel and proportional to ∂A_tree/∂α', so a counterterm is not excluded by G1 to G5. See 2b.

*Repair:* add the Θ sentence, and "the sewn loop, without counterterms".

## 2. Step 2 (line 54): right conclusion, wrong reason

> "Four gluons at zero closed momentum couple to the bosonic part only. The spinor part would be a ten-form, which has no invariant coupling to F⁴ in ten dimensions, since F⁴ would need two more indices."

- *Wrong point by point (computed).* I put all four gluons on one edge in the integrand of LOOP.md. At a₁₂ = .37, a₁₄ = .81 and positions 0, .17, .41, .78 the massless terms, divided by π⁴, are +36.26 (bosonic) and −20.96 (spinor). Their sum is 15.2928 = −16a₁₃a₁₄, as it must be. So the spinor term is not zero in the integrand.
- *Right after integration (computed).* The spinor term times the momentum factor ∏ sin^{a_ij} is a total derivative in the positions. A fit over 248 functions at 462 random points leaves a residual of 2·10⁻¹⁵. The constant 1 is not a total derivative: residual 5·10⁻³, and its integral is not zero (2b). This is at one kinematic point.
- *Boundary terms (argued).* When three gluons meet, the pole of the fourth leg gives 0/0. For the spinor part the two-gluon function is ∫[(1/sin²) − a cot²] sin^a = (1−a)∫sin^{a−2} + a∫sin^a, which is zero for every a, not only at a = 0. So nothing finite is left over, and there is no wave-function term.
- *The index argument is wrong.* The form that needs F⁴ is the two-form. For a ten-form the count allows C₁₀ times any scalar made of F, for example C₁₀ · t₈F⁴. What forbids it is the gauge invariance δC₁₀ = dΛ₉: the coefficient must be constant. For ν = 1 the reason is the one in LOOP.md (only seven independent vectors).

*Repair:* "After integration over the positions the spinor part vanishes: it is a total derivative. In field theory terms, a coupling C₁₀ f(F) with non-constant f breaks δC₁₀ = dΛ₉."

## 2b. G6 (line 48): "finite" is ambiguous

> "G6. The one-loop amplitude of four gluons in one factor, the part with a single trace, does not diverge when the strip becomes long in the closed direction (no massless tadpole)."

- *Kind of divergence.* The integrand tends to a constant in closed length l. So the divergence is linear in l, that is, logarithmic in q.
- *Coupling.* Step 4 needs four gluons to have a non-zero coupling to the zero-momentum state. The text never shows this. By the identity above the coupling is −16π⁴a₁₃a₁₄ times the integral of ∏ sin^{a_ij}. Computed for s = a₁₂ = .5, t = a₁₄ = .7: the integral is .05170 ± .00001 (Monte Carlo), and −(1/(2π²st)) α' d/dα' [Γ(1+s)Γ(1+t)/Γ(1+s+t)] = .05172. So the coupling is not zero.
- *It is a change of α'.* This agrees with eq. 4.38 of [1412.5535](https://arxiv.org/abs/1412.5535): divergence = −(α'/2π²) ∂A_tree/∂α'. At fixed gauge coupling the divergence for **any** N, in SO, USp or U, is therefore a renormalisation of α'. It is no wave-function or coupling renormalisation. The state is one mixture of dilaton and graviton trace, and four gluons cannot separate the two.
- So "the amplitude is finite" can be arranged for every group at this order. G6 excludes theories only if this absorption is forbidden.

*Repair of G6:* "…does not diverge, **before any renormalisation of α'**." And in step 4: "The coupling is proportional to ∂A_tree/∂α' ([1412.5535], eq. 4.38), hence not zero."

## 3. Steps 3 and 4 (lines 55, 56): the numbers hold, the comparison rule is missing

> "In closed length the strip has l = 1/t and the Möbius strip l = 1/(4t), so dl brings a factor 4. The Möbius strip has two ways to join one edge to itself in the force between edge and crosscap, so the empty edge and the crosscap add up to 8N + ε · 128 · 4/2 = 8(N + 32ε)."

**Integrands computed, measure by hand.** I evaluated both surfaces in the open channel with four gluons, the Möbius strip at modulus it + ½ with positions running twice around, and compared them at equal l = 3 and equal positions on the edge.
- Strip, both towers: ratio 1.0000000000 to the closed form.
- Möbius strip, vector tower alone: 0.9999998 times the bosonic massless term of the strip. It contains no spinor part, point by point.
- Möbius strip, fermion tower alone: 0.9999997 times the spinor term.
- Measure t⁻²dt(dx)⁴ (by hand): t = 1/(4l) gives 4, dx = 2dy gives 2⁴, together 64.
- Colour: N for the strip, ε/2 for the Möbius strip. The sum is N + 32ε.

The text gets the same number by counting states: 128 · 4/8 = 64. So 8, 128, 4 and ½ are all confirmed.

This also closes a hole. The text counts states only (factor 128 = 16 · 8 from t⁴ → (2t)⁴). With four gluons that 16 comes instead from the positions, because the bracket has weight four. The text should say that the insertions do not change the ratio.

**Green and Schwarz 1985.** I could not see the paper. The result N = 32 agrees with how it is quoted, for example in [1508.00421](https://arxiv.org/abs/1508.00421) (search extract).

**Cross-check with the tadpole (N − 32)² (argued, from memory).** The standard vacuum amplitudes are 2⁻⁵N²/2, −N and 2⁵/2 times the same character, together 2⁻⁵(N − 32)²/2. The derivative with respect to the edge that carries the gluons is proportional to N − 32. The factor ½ comes from the choice of edge: gluons can sit on either edge of the strip, but the Möbius strip has only one. "Two ways to join one edge to itself" is not a clear reason.

**Proof or fit?** The coefficients follow, so it is not a fit in the end. As written it is a sketch. The factor ½ is asserted, and one real choice is hidden:
- Equal closed length l on both surfaces gives 8N − 256 = 0, **N = 32**.
- Equal open-channel cutoff t gives 8N − 64 = 0, **N = 8**.

This ambiguity is historical. According to the search index, a comment by Potting and Shapiro on Clavelli's finiteness proof (Phys. Rev. D 33, 1098, 1986) obtained N = 8. Clavelli's reply (D 34, 3262) calls it a known ambiguity. Another comment, by Yamamoto, Nagahama and Nakazawa, reports that Pauli-Villars with equal regulator masses does not give 32. I saw abstracts or index entries only, not the papers.

*Repair:* add to G6 "with both surfaces cut off at the same closed length l", and the reason: the divergence is the exchange of one massless closed state at zero momentum. A small momentum p gives it the factor e^{−πα'p²l/2} on both surfaces, so l is the common variable. This is factorisation on the massless closed pole. It is a further assumption beyond open-string unitarity. "The second [condition] does not use fermion chirality" stays true.

## 4. Step 5 (line 57), U(N): survives

- Checked against [hep-th/0204089](https://arxiv.org/abs/hep-th/0204089), eqs. 177 and 178: the closed-channel Möbius amplitude of 0′B contains only C₈, while the strip contains (sum of multiplicities)² V₈. So the bosonic tadpole is proportional to N and nothing cancels it. The Ramond-Ramond condition there is m = 32 + n.
- For fermions in the adjoint of U(N) there is no Möbius strip, and the conclusion is the same.
- USp(N): 8(N + 32) > 0. This agrees with the potential (N + 32)e^{−Φ} in [hep-ph/0006190](https://arxiv.org/abs/hep-ph/0006190) (search extract).

## 5. Step 6 (line 58) and the clause without anomalies (line 50)

> "If the anomaly condition is dropped, G6 still gives SO(N) with N = 32, and only the choice between antisymmetric and symmetric fermions is open."

- *True with the bold clause of G1.* The single-factor step of Theorem BB uses G4 and the pair condition, not the anomaly. So products stay excluded.
- *False with empty ends (computed in `groups.py`).* A lone fermion tower between the factor and an empty end adds half of 8. The condition becomes N + k/2 = 32, so for example SO(31) with two vectors passes G6 alone.
- *G6 and the anomaly together do not repair this.* See "The changed text". They do remove the two examples of the text, SO(32 − k) with k vectors of one chirality and U(N) with flavours, but not all.
- A lone tower also leaves a term growing like e^{πl}. On shell its four-gluon coefficient is a total derivative (computed), but here the boundary term is not fixed, because the two-gluon function vanishes only like −a. So I do not use it to exclude these cases.
- *SO(32) with symmetric fermions.* This is the orientifold plane of type I with 32 anti-branes, seen from memory. The bosonic tadpole is zero, so it passes G6. The spinor tadpole is N + 32 = 64, and tr F⁶ has the coefficient 64. So it is anomalous and not consistent. The text should say this.

*Repair:* add "(the second case has tr F⁶ coefficient 64 and is anomalous)", and keep the bold clause or G2' as a stated condition.

## 6. G2' (line 76, now 79): survives

> "For any two kinds of string ends i, k (an index and its conjugate count as one kind) the strings between them have no exponential excess of bosons or fermions"

- *Counts (group.py rerun, signs argued).* v and o add +½t⁴e^{π/t}, s and c add −½t⁴e^{π/t}. The o tower has the same sign as v, because both contain the closed tachyon with coefficient +½. The Möbius strip has no such term.
- *Allowed:* U(32), SO(32), USp(32), excess 0. With conjugates counted apart U(32) would fail (+1 and −1), so the clause is needed.
- *Excluded:* SO(32 − k) with k vectors, and U(N) with an adjoint and N flavours: excess −1 for each pair (gauge index, empty end).
- *Not circular.* It contains neither 32 nor a group. It is the absence of a closed tachyon, imposed on the vacuum strip for each pair of ends. For two gauge ends it repeats G2 of Theorem BB. For an empty end it is a new assumption on the spectrum, of the kind Theorem E was meant to remove. The text admits this.
- *Wording.* A v string between an empty end and itself is a massless vector, so that end would be a gauge index. Say "an empty end carries no v string", since the pair (empty, empty) is also covered by "any two kinds".

## 7. Claims (lines 44, 50, 60, 62) and prior art

- "So the number 32 comes out twice, from two independent conditions". They are logically independent: SO(32) with symmetric fermions passes one and fails the other. Physically both are the sum of disc and crosscap at zero momentum, once in the bosonic and once in the spinor sector. That the irreducible anomaly is the spinor tadpole is known ([hep-th/0002149](https://arxiv.org/abs/hep-th/0002149); Polchinski and Cai 1988). Neither is cited in the version read. Say "from the two halves of one tadpole".
- "the massless theory is ten-dimensional super-Yang-Mills with gravity". Shown: the gluon sector is super-Yang-Mills and there is a spin-2 pole. No gravitino and no closed-string spectrum is derived. The heading "finiteness singles out the superstring" should read "finiteness selects SO(32) among the three".
- "New is only the place in the chain" is fair and should stay.
- To cite: 1412.5535, hep-th/0002149, Polchinski and Cai, and the exchange on N = 8. Extracts read: 1412.5535 (section 4.4.2), hep-th/0002149. Polchinski and Cai only as an index entry. No earlier paper that selects SO(32) from bootstrapped gluon trees plus finiteness was found in a short search.

## Ratings

- Theorem DD alone: **2.5**. It is the 1985 result applied to a list of three. With the regulator, the α' clause and the total derivative written out, at most 3.
- Chain (FORCE.md plus GROUP.md) with DD: **5.5**, unchanged. DD gives supersymmetry as output, but at the price of a demand that nothing forces: the other two theories only have a shifted vacuum. The clause on empty ends stays.

## Computed and argued

| computed | argued |
|---|---|
| massless terms on one edge; spinor term a total derivative (one kinematic point) | boundary terms of that derivative |
| Möbius and strip integrands equal with four gluons, both towers | the measure factor 64; why equal l is the right comparison |
| integral of the constant against ∂/∂α' of the tree (one point) | absorption in α' for all N |
| colour factors for SO(6) | same for USp(N) |
| solutions with empty ends, N = 8 against 32, table for G2' (bookkeeping) | derivation of (−1)^m; SO(32) with symmetric fermions |
