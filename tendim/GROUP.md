# Ten-dimensional gluons: gravity, one gauge group, thirty-two colours

Continues [TENDIM.md](TENDIM.md) (Theorem C), [LOOP.md](LOOP.md) (Theorems D, E), [TWOLEGS.md](TWOLEGS.md) (Theorem F) and [FORCE.md](FORCE.md) (Theorems H to K). Checks: `python -X utf8 group.py` (a second). By hand, author only.

**In one paragraph.** Earlier steps left the gauge group open in two ways: a single group was assumed, and the strength of gravity depended on an unknown number of towers. Both are fixed here. The absence of a closed tachyon is applied to each pair of string ends instead of on average. Then no open string can stretch between two gauge factors, each factor has 32 colours, and since gravity must act between all gluons there is only one factor. Gravity's strength is then an exact number, and it equals the textbook value of the type I string.

## Hypotheses

- G1. *Trees.* D = 10, string branch of Theorem 43 for the gluons of every gauge factor (coupling g_a, one common α'). Every other open string obeys X1 to X4 (or (R_X) in place of X1). Every particle that carries colour is an open string with two colour indices, **each index belongs to some gauge factor**, and spin and statistics are related as usual. (For the strings that are not made by gluons, X1 can be replaced by growth conditions, one of them equivalent to its same-edge part, and integer spacing, Theorem CC in [EXCHANGE.md](EXCHANGE.md).)
- G2. *No tachyon*, open or closed. For closed: no pole at positive mass-shell momentum in the one-loop amplitude between the two edges, for any two pairs of gluons.
- G3. *One loop.* I1, I2, I3 of Theorem I. Between two different factors only unitarity is asked of I1, not that pairs of tower strings appear (attack104). Between two different factors the only intermediate states with tree amplitudes of order g² are open strings. Gauge anomalies cancel, by exchange of massless forms if needed.
- G4. *Gravity is universal.* There is at most one massless spin-2 particle. If it exists it couples to every gluon with the same strength (Weinberg). Its existence is not assumed; it is Theorem I.
- G5. Each factor has N ≥ 6 (N ≥ 7 for SO(N)), so that tr F⁶ is independent.

Not assumed: supersymmetry, any closed string, a single gauge factor, that the only massless bosons are the gluons.

## Theorem BB

*Under G1 to G5 the gauge group is a single factor with N = 32. It is one of*

| group | massless fermions (one chirality) | κ²α'²/g⁴ |
|---|---|---|
| SO(32) | antisymmetric = adjoint | 1/(2⁹π⁷) |
| USp(32) | antisymmetric | 1/(2⁹π⁷) |
| U(32) | antisymmetric and conjugate | 1/(2¹⁰π⁷) |

*with one tower of bosons in the adjoint and one tower of fermions in the representation shown.* Here κ² = 8πG and the action is −F²/4. The generators have tr T² = ½ for U(N) and tr T² = 1 for SO(N). USp(N) is normalised so that its subgroup U(N/2) has tr T² = ½.

*Proof.*
1. *Sectors.* By Theorem F every open string lies in a sector o, v, s or c. No open tachyon removes o. All massless bosons are then vectors in v, so they are gluons. A v string between two different gauge factors would contain a massless gluon with one index in each, so the two would be parts of one larger factor. So it does not exist: v strings are exactly the adjoint of each factor, once.
2. *Pairs of ends.* Take gluons 1, 2 in factor a on one edge and 3, 4 in factor b on the other, colour-disjoint if a = b. By the computation of Theorem E each v string that couples to both adds +K² to the residue of the closed tachyon and each s or c string adds −K², weighted by the colour trace Tr(T₁T₂T₃T₄) over those strings.
3. *Different factors, a ≠ b.* There is no v string. The residue is −K² times a sum of positive colour traces over the s and c strings between a and b. It must vanish, so there are none. (An o string could cancel an s or c string, as for D9 and anti-D9 branes. It is excluded by the open tachyon.) **No open string connects two factors.**
4. *One factor.* The colour trace of the fermions must equal that of the gluon tower. For U(N) the candidates are the adjoint, and the symmetric or antisymmetric tensor with conjugate. For SO(N) and USp(N) they are the symmetric or the antisymmetric tensor. All of them have the same trace as the gluon tower (`group.py`: ½ for U(N), 1 for SO(N)). So exactly one of them occurs, once, with one chirality.
5. *Anomaly.* By step 3 only this one tower is charged under the factor. Exchange of singlet forms gives products of traces, so tr F⁶ must cancel by itself. Its coefficient is 2N for the adjoint of U(N), N + 32 for the symmetric and N − 32 for the antisymmetric tensor. Hence the antisymmetric tensor and N = 32, for every factor.
6. *One factor only.* Let a ≠ b and take A_ab(P², t) for two gluons of a and two of b. At order g⁴ its cuts in t and u need trees for a gluon of a and one of b going to two open strings. By step 3 those vanish. (Take traceless T. Mixed open and closed cuts are of order g⁸.) So Im A_ab = 0 at this order, and by I2 the coefficient of t² vanishes. In A_aa Theorem I gives a massless spin-2 pole of strength κ_a² > 0 at order g⁴. By G4 the same pole must be in A_ab. This is a contradiction, so there is one factor. The mechanism, a graviton pole that needs coloured states on the other side of a sum rule, is that of [2411.04857](https://arxiv.org/abs/2411.04857).
7. *Strength.* Theorems I and J are stated for U(N). For SO(N) and USp(N) with colour-disjoint gluons the Möbius strip has a single trace and drops out, and the cut has one ordering up to reversal. So both hold with the colour trace as weight: κ² = g⁴ · 2 Σ Tr(T₁T₂T₃T₄)/(2¹¹π⁷α'²), summed over towers. Each tower adds the same amount to the pole, weighted by that trace. The gluon tower of U(N) alone, with trace ½, gives g⁴/(2¹¹π⁷α'²). The totals are 1 for U(32) and 2 for SO(32) and USp(32). ∎

**Comparison with the literature.** For the type I string the textbook relation is g²/κ = 2(2π)^{7/2}α' (Polchinski, vol. 2, eq. 13.3.31, as quoted in [hep-th/0605206](https://arxiv.org/abs/hep-th/0605206)), so κ²α'²/g⁴ = 1/(4(2π)⁷) = 1/(2⁹π⁷). This is the value in the table.

**What step 6 says without G4.** Several gauge factors with 32 colours each are possible only if each has its own graviton, with no gravity between them at this order. So, on this branch and at weak coupling: *if all gluons gravitate towards each other, some open string must connect them.*

**What it closes.** Theorem C had to assume one factor, because products such as a cycle of U(N)⁴ with fermions between neighbours pass a condition that is averaged over strings. Step 3 excludes them pair by pair.

## Theorem DD: finiteness selects SO(32) among the three

- **G6.** *The one-loop amplitude of four gluons in one factor, the part with a single trace, has no divergence from the exchange of a massless closed state at zero momentum, before any renormalisation of α'.* It is the sewn loop without counterterms, and the surfaces are compared at the same closed length l.

Both clauses matter. The divergence is −(α'/2π²) ∂A_tree/∂α' (eq. 4.38 of [1412.5535](https://arxiv.org/abs/1412.5535)), so a shift of α' can absorb it for any N. And a cutoff at equal open length would give N = 8 in place of 32, a known ambiguity from 1986. Equal l is the right choice if the divergence is read as one closed state: a small momentum p gives it the factor e^{−πα'p²l/2} on both surfaces. That is factorisation on the closed pole, an assumption beyond open-string unitarity.

**Theorem DD.** *Under G1 to G6 the group is SO(32) with fermions in the adjoint, κ² = g⁴/(2⁹π⁷α'²), and the gluon sector is ten-dimensional super-Yang-Mills.*

*Proof.*
1. *Surfaces.* The single-trace part is the strip with all gluons on one edge plus the Möbius strip. Let Θ swap the two indices, times (−1)^m. By the rule −(−1)^m for the two edges Θ commutes with every emission, so it is one constant on each tower: ε = −1 for the vectors of SO(N), +1 for USp(N).
2. *Spinor part.* The massless closed term has a bosonic part (ν = 3, 4) and a spinor part (ν = 2). The second is a total derivative in the positions, so it integrates to zero. (Checked at one kinematic point; the boundary terms by hand.) In field theory terms a coupling C₁₀ f(F) with non-constant f breaks the gauge invariance of C₁₀.
3. *Bosonic part.* Its coupling to four gluons is proportional to ∂A_tree/∂α', which is not zero. On the strip one boson and one fermion tower together give N times a constant. On the Möbius strip only the vector tower contributes, 64 times the constant with colour factor ε/2. The sum is **N + 32ε**.
4. *U(N).* The vectors join an index to a conjugate index and have no Möbius strip. The sum is proportional to N and never vanishes. For USp(N) it is N + 32 > 0. So SO(N) with N = 32 remains.
5. *Empty ends* are excluded by the clause in G1, or by G2' below. ∎

G6 and the anomaly do not exclude empty ends by themselves. With k₊ and k₋ fermion towers of the two chiralities between the factor and ends without gluons, the conditions for the antisymmetric tensor are N + (k₊ + k₋)/2 = 32 and N − 32 + k₊ − k₋ = 0. They are solved by k₊ = 3k₋, N = 32 − 2k₋, for example SO(30) with three vectors of one chirality and one of the other. There are 15 such cases, and 5 with the symmetric tensor (`independent/attack76/groups.py`). An earlier version overlooked k₋ and claimed that the clause is not needed.

Without the anomaly condition SO(32) with symmetric fermions is left too (32 anti-branes on the orientifold plane of type I). It has tr F⁶ coefficient 64 and is anomalous.

The two conditions that give 32 are the two halves of one tadpole, the bosonic and the spinor one. That the irreducible anomaly is the spinor tadpole is known ([hep-th/0002149](https://arxiv.org/abs/hep-th/0002149), Polchinski and Cai 1988).

*Known:* finiteness of the SO(32) superstring at one loop (Green and Schwarz, 1985). New is only the place in the chain. Finiteness is an extra demand: USp(32) and U(32) are not inconsistent, flat space is just not their vacuum.

*Review.* One hostile review (`independent/attack76`): no fatal error. It compared the two integrands with four gluons in place (the measure factor 64 is by hand), replaced a wrong argument in step 2, and supplied the two clauses of G6 and the counterexamples after step 5. Rating 2.5, at most 3.

## What is known and what is new

Known: the three theories (type I, Sugimoto's USp(32), Sagnotti's U(32)), their anomaly cancellation, that 32 follows from tadpoles or anomalies once one has an open string theory, and the value of κ for type I. For theories with 16 supercharges, supergravity and anomalies alone leave SO(32), E₈ × E₈ and two abelian cases, which are excluded separately ([1006.1352](https://arxiv.org/abs/1006.1352)). There gravity and supersymmetry are put in.

New as far as found: gravity, 32 colours, a single factor, the fermions and the value of κ²α'²/g⁴ come out together, from assumptions on the scattering of open strings with gluons, anomaly cancellation and the universality of gravity. The closest earlier work is [2212.03871](https://arxiv.org/abs/2212.03871), where positivity of heterotic-type trees with a graviton bounds the rank, and one corner in D = 10 leaves only SO(32) at a fixed ratio of couplings. That open-string trees allow only U, SO and USp is due to Marcus and Sagnotti (1982). Short searches only.

E₈ × E₈ and the heterotic SO(32) string are not on this list. Their gluon trees have colourless poles, so they are on another branch.

## Weak points

- G1 for strings that are not made by gluons is a strong assumption. It is close to assuming a worldsheet.
- **The number 32 leans on one clause of G1.** If a string may end on an index that belongs to no gauge factor, gluons see only its other end, and other groups pass: SO(32 − k) with k extra vectors, or U(N) with an adjoint and N flavours for any N. The clause can be traded for a condition on counting:
  - **G2'.** For any two kinds of string ends i, k (an index and its conjugate count as one kind) the strings between them have no exponential excess of bosons or fermions: Str e^{−2πtα'M²} over these strings does not grow like e^{π/t} as t → 0. (This is the absence of a tachyon in the force between two edges.)

  Each tower v, s, c or o contributes ±½ t⁴e^{π/t}, with the same size (checked numerically to six digits at t = 0.2), and the projection of an unoriented string does not change this. A v string between a factor a and an empty end k would enlarge the factor, and o is an open tachyon. So s or c strings between them would be an uncancelled excess, and there are none. With G2' the clause in bold is not needed, and N = 32 follows again. An empty end carries no v string, by definition. G2' is an assumption on the spectrum, not on gluon scattering. The reviewer of Theorem BB read G2' and found that the clause on conjugates was missing; without it U(32) would be excluded.
- The heavier states of the closed sector, gravitational and mixed anomalies, and stability are not studied. USp(32) and U(32) have dilaton tadpoles, so flat space is not a solution there beyond the leading order.
- N < 6 is not covered.

## Review and rating

One hostile review (`independent/attack74`): no fatal error; the residues, the groups and the strengths were recomputed by separate code. Its repairs are included. The replacement G2' for the clause was added later. Rating: Theorem BB alone 3.5, a corollary of Theorems C, E, I and J with averages replaced by pairs. The chain stays at 5.5.
