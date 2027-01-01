# Hostile reading of Theorem BB (tendim/GROUP.md)

**Which text.** Points 1 to 6 judge GROUP.md as it stood when the review began. The file was changed at 17:31 on 2026-12-29 from an unfinished draft of this report. Line numbers up to 55 are the same in both versions. Point 7 reads the changed text, including the new condition G2'.

**Overall.** No fatal error. The list of groups, the exclusion of strings between factors and the three strengths are right, given the hypotheses. But four hypotheses are used and not stated or not stated clearly, step 6 has a known mechanism that is not credited, and "gravity comes out" is contradicted by the wording of G4.

Computed: `check.py` (about a second): the loop integrand, the traces and the tr F⁶ coefficients. Its parts 2 and 5 are only bookkeeping on spectra and brane tensions taken from the literature or from memory, so I count them as argued. Theorems C, E, F, I and J themselves were read, not refereed again.

| point | verdict |
|---|---|
| 1. only v is massless, factors well defined | survives; wording |
| 2. pairs of ends, candidate list, Möbius | survives; one clause of G1 carries the number 32 |
| 3. anomaly | repairable gap (coloured matter that is not an open string) |
| 4. spin-2 pole in A_ab | repairable gap (other order-g⁴ cuts); prior art missing; "separate worlds" too strong |
| 5. strengths | numbers survive; repairable gap (Theorems I and J are stated for U(N) only) |
| 6. what comes out | wording, serious: gravity is in G4, 32 leans on G1 |
| 7. changed text and G2' | repairs correct; G2' as written excludes U(32), repairable in one clause |

## 1. Step 1 (line 30): survives

Argued.
- Theorem F gives α'M² = N + h − ½. With o removed, massless states are the lowest states of v, s, c. Of these only v is bosonic. So the claim holds for open strings. Closed-sector massless bosons are not covered.
- A v string with one index in a and one in b is a massless vector charged under both, so the gauge algebra is larger than a + b. The same argument removes v in N_a × N_a for U(N), and a second adjoint copy (a² with a taken as the diagonal). It is a statement about how "factor" is defined. Say so.
- U(N) against SU(N): the traceless part alone is not allowed. In a single-trace theory the U(1) photon couples through tr F⁴, so it appears as a pole of the six-gluon tree. So U(N) is forced on the string branch. The text does not say this.
- Real, pseudoreal and complex ends: nothing is hidden. For USp(N) the two-index tensors are real, so a Majorana-Weyl fermion is allowed. For U(N) the tensors need their conjugates, and the text includes them.

*Repair:* line 30, after "contain a massless gluon with one index in each": "so a and b would be parts of one larger factor".

## 2. Steps 2 to 4 (lines 31 to 33): survives

Computed.
- I evaluated the bracket of LOOP.md with my own code. As q → 0, ν = 3 and ν = 4 have the same tachyon residue (1.0004 and 0.9998 of the predicted form at q = 10⁻⁵) and ν = 2 has none. With the signs of the sectors this is +1 for v and −1 for s and c. The quartic identity (ν = 3) − (ν = 2) − (ν = 4) = −2 θ₁'⁴ a₁₃a₁₄ holds to 12 digits at two values of q. The common sign of the crossed terms was set from the half-period shift; the identity is the evidence for it. The tachyon residue does not depend on that sign.
- For colour-disjoint gluons the Möbius strip gives exactly 0 and the strip gives 1, for SO(8) and USp(8) with explicit generators.

Argued (bookkeeping in `check.py`). Tests on known theories, residue for each pair of stacks. The 0'B spectrum with both stacks is from [hep-th/0204089](https://arxiv.org/abs/hep-th/0204089), eq. 179; the others are from memory:

| theory | residues | verdict of the theorem |
|---|---|---|
| type I, Sugimoto, 0'B U(32) | 0 | allowed, correct |
| type I with D9-antiD9 | 0 in every block, because o cancels c between the stacks | excluded only by the open tachyon |
| 0'B with extra branes, U(32 + n) × U(n) | 0 in every block, again because of o | excluded only by the open tachyon |
| type 0B with D9 and D9′ | +1 on the diagonal, −1 off it | excluded by G2, correct |
| type 0 orientifold with v only | +1 | excluded by G2, correct |
| U(N)⁴ cycle plus U(2N) | +1 on the diagonal, −1 for neighbours | excluded, correct |

The second and third rows show that step 3 needs "no open tachyon" as much as "no closed tachyon". With an o string allowed, two factors can be connected. Line 32 should say it.

Also argued.
- Crosscaps: the Möbius strip has one edge, so its colour factor is a single trace, which vanishes here. Klein bottle and other surfaces without two edges do not enter at order g⁴ in this structure.
- N_a × N_b and N_a × N̄_b both give tr(T₁T₂)tr(T₃T₄) > 0. The edge sign −(−1)^m appears twice per edge and drops out.
- List for one factor: multiplicities are integers ≥ 0, so m_adj + m_sym + m_anti = 1 has only the listed solutions. Unoriented towers alternate symmetric and antisymmetric with level, but both have the same strip trace. A split of N × N̄ into irreducible parts with different chirality is impossible, because each end carries the full N.
- s and c are not distinguished by G2 (the difference is in the parity-odd ν = 1 part). One chirality follows because there is only one tower.

**The clause that carries 32.** "Each index belongs to some gauge factor" (G1, line 9) is not a harmless exclusion. A string with one end on no gauge factor meets gluons on one edge only, so no pair condition of G2 sees it. Then (coefficients computed by a fit, for k = 0 to 3 and N = 6, 9, 13)
- SO(32 − k) with the antisymmetric tensor and k vectors of the same chirality has tr F⁶ coefficient (32 − k) − 32 + k = 0. This is the type I fermion content restricted to a subgroup, so its other gauge anomalies cancel as in type I.
- U(N) with the adjoint in s and N flavours of N + N̄ in c has 2N − 2N = 0 for every N.

Both pass every gluon test of G1 to G5 except that clause. The weak point on line 55 mentions the clause but not that N = 32 is lost without it. G5 has the same effect for factors with N < 6, although step 6 removes extra factors of any size.

*Repair:* either say this on line 55, or strengthen G2 to one-loop amplitudes of any four open strings, two on each edge. Then the spectator edge is tested by its own strings: a fermion tower between a gauge stack and a spectator stack, with no v or o partner, gives residue −K² ≠ 0. This needs a closed-tachyon residue for heavier external strings, which is not computed anywhere.

## 3. Step 5 (line 34): repairable gap

- Coefficients 2N, N + 32, N − 32 are the standard ones. I reran `group.py`: 64, 64, 0 at N = 32. Conjugates add with the same sign because F⁶ is even.
- Argued: exchange of massless forms, Ramond-Ramond forms included, gives products of singlet polynomials in F. An anomalous U(1) gives tr F · tr F⁵ and similar. None contains an irreducible tr F⁶. A coloured massless form would be a coloured massless boson. For N = 32 the remaining products are known to cancel, and the theorem does not need them, since it states only necessary conditions.
- *Gap.* "Only this one tower is charged under the factor" follows from step 3 for open strings. G1 does not say that every coloured particle is an open string. A massless coloured fermion of any other origin would change the condition.

*Repair:* add to G1: "Every particle that carries colour is an open string."

## 4. Step 6 (line 35): repairable gap

The logic is sound (argued). At fixed small P² > 0, A_ab is analytic in z = x² with no cut, and it is o(z). So it is constant in z and has no t² term. This holds for all small P² > 0, so there is no spin-2 pole. A tree-level graviton of order κ² ~ g⁴ would be exactly such a t² term with no imaginary part, and I2 forbids it. In a string theory it is allowed only because it Reggeises, and the cut that this needs is the a-b open string. Subtraction constants are constant in z and cannot help.

Other cuts of order g⁴ (argued):

| cut | contribution |
|---|---|
| one open string | needs an a-b string: none |
| two open strings | tree with a on one edge segment and b on another: needs a-b strings, none |
| open + closed, or two closed | gluon a alone on a disc gives tr T_a = 0; otherwise a closed exchange, amplitude of order κ² ~ g⁴, cut of order g⁸ |
| U(1) gluon turning into a closed form | possible at lower order; avoided by taking traceless T |
| other states coupled to both a and b with amplitude of order g² | **not excluded** |

*Gap.* The last row. I1 of Theorem I says "any other states are allowed". Step 6 needs the opposite: no such states at order g² in the amplitude. Neutral or bi-charged states that are not open strings would give a cut.

*Repair:* in G3, "In A_ab the only intermediate states at order g⁴ are open strings; all others couple at order κ ~ g² or weaker. The T are traceless." The first repair in point 3 covers the bi-charged part. Also state that I2 and I3 are assumed for A_ab.

**G4.** "There is one massless spin-2 particle" (line 12) assumes the graviton. Theorem I already supplies it. The proof needs only "at most one". With "one" as written, the claim that gravity comes out is circular on its face.

**"Separate worlds" (line 40): wording.** What is shown is no spin-2 pole in A_ab at order g⁴. A constant in z is allowed, so a massless scalar such as a dilaton could still act between a and b. "They do not see each other" does not follow. For general matter it also needs the theorem that several gravitons do not interact. *Repair:* "each with its own graviton, with no gravity between them at this order".

"If all gluons gravitate towards each other, some open string must connect them" is right only on this branch and at weak coupling. E₈ × E₈ is the obvious exception and is correctly placed on another branch.

**Prior art, not credited here.** [2411.04857](https://arxiv.org/abs/2411.04857) argues: twice-subtracted sum rule, graviton pole on one side, so it is inconsistent if the coloured states needed on the other side are absent. That is the mechanism of step 6. FORCE.md cites the paper for something else ("gravity is assumed there"). The version here is for a product group at one loop. Cite it at step 6.

## 5. Step 7 (table, lines 23 to 25; lines 36 and 38): numbers survive, repairable gap in the source

Computed.
- The a₁₃² term at a₁₂ = 0 is +16.000, −16.000, −0.0006 for ν = 3, 4, 2 at q = 10⁻⁵ (table of FORCE.md: 16, −16, 0). So each tower gives the same amount.
- Traces: ½ for U(N), 1 for SO(N) and USp(N), both with the stated normalisations. In the vector of USp(N) the stated choice means tr T² = 1.
- Argued, a route that avoids the loop (standard brane formulas from memory). For type II branes g_D² = (2π)⁷g_sα'³, κ² = ½(2π)⁷g_s²α'⁴ and g² = 2g_D² give κ²α'²/g⁴ = 1/(2¹⁰π⁷). An orientifold halves 1/κ² and leaves 1/g² of a brane plus its image unchanged, so type I has 1/(2⁹π⁷). Type 0 branes have half the type II value, so U(32) of 0'B has 1/(2¹⁰π⁷). All agree with the table. USp(32) has the type I bulk and brane tension, so the same number as SO(32). These are tree-level couplings; the dilaton tadpole does not change them at this order. I found no paper that prints the ratio for U(32) or USp(32).

*Polchinski 13.3.31.* I had no access to the book. Two papers support the use made of it. [hep-th/0605206](https://arxiv.org/abs/hep-th/0605206), section 8, quotes (13.3.31) as g² = 2(2π)^{3/2}ℓ_s²κ. With α' = ℓ_s²/(2π)² that is 2(2π)^{7/2}α'κ. It takes the trace in the 32-dimensional vector, as the table does. [hep-th/0001049](https://arxiv.org/abs/hep-th/0001049), eqs. B.1 and B.5, has κ = 8π^{7/2}g_Iα'² and g² = 2^{15/2}π⁷α'³g_I. The ratio is again 2(2π)^{7/2}α'. The equation and its use are right.

*Gap.* Theorem I is stated for U(N) or SU(N). Theorem J counts "towers per colour-matrix entry, averaged" with the U(N) normalisation. Its formula with n = 2 gives 1/(2¹⁰π⁷), which is wrong by a factor 2 for SO(32) and USp(32). The version "weighted by its colour trace" is correct, but it is not what Theorem J says.

*Repair, at step 7 and before the use of Theorem I in step 6:* "For SO(N) and USp(N) take T₁..T₄ colour-disjoint. The Möbius strip has a single trace and drops out. The cut in t has one ordering, up to reversal, so Theorem I holds with the colour trace of the tower as weight, and so does Theorem J: κ² = g⁴ · 2 Tr(T₁T₂T₃T₄) / (2¹¹π⁷α'²), summed over towers." Here the T are normalised as in the table.

Line 38, "A check that uses none of this": it is a check against the literature, but the textbook value comes from the same annulus or its T-dual. "A comparison with the literature" is fairer.

## 6. What "comes out together" (line 48): wording, serious

| output | where it enters |
|---|---|
| gravity | real output of Theorem I. In BB it is also hypothesis G4 |
| fermions | output of "no closed tachyon", known in kind (Theorem E applied to pairs) |
| 32 | anomaly cancellation is assumed (G3), the coefficient N − 32 is textbook, and spectator ends are excluded by hand (G1) |
| one factor | from G4 with step 3 |
| D = 10, two colour indices, integer copies of v, s, c | assumed (G1 with X1 to X4) |
| κ²α'²/g⁴ | output of Theorem J; new here is only the colour weight |

Steps 2, 4, 5 and 7 are Theorems E, C and J with averages replaced by pairs. Steps 3 and 6 are new and take a few lines each. So BB is a corollary, but not an empty one: the pairwise condition does remove the "single factor" assumption of Theorem C, and the cycle of U(N)⁴ really is excluded.

*Repair of line 48:* "from assumptions on the scattering of open strings with gluons, anomaly cancellation and the universality of gravity".

**Earlier bottom-up work (short search, abstracts and selected pages only).**
- [2212.03871](https://arxiv.org/abs/2212.03871): positivity of four-point ansätze with graviton exchange bounds the rank. In D = 10 one corner of the allowed region leaves only SO(32), at a fixed ratio of gauge and gravitational coupling. This is for heterotic-type trees. It is the closest earlier claim of "group and strength together", and GROUP.md does not cite it. It should.
- [2411.04857](https://arxiv.org/abs/2411.04857): see point 4.
- [2310.10710](https://arxiv.org/abs/2310.10710): open-string bootstrap; it leaves a bottom-up bound on the rank open.
- [1006.1352](https://arxiv.org/abs/1006.1352): is cited correctly.
- Which gauge groups are allowed by open-string trees is credited to Marcus and Sagnotti, Phys. Lett. 119B (1982) 97 and 188B (1987) 58, in the reference lists of [hep-th/9302099](https://arxiv.org/abs/hep-th/9302099) and hep-th/0204089. I did not read those two papers. Cite them for "U, SO, USp only".

No earlier derivation of the full statement was found. The search was short.

## 7. The changed text

Argued.
- The repairs to G1, G3, G4 and to steps 1, 3, 6 and 7 say what they should.
- *G2' (line 56).* The idea is right. Each tower gives ±½t⁴e^{π/t}, the Möbius strip grows only like e^{π/(4t)}, and a lone fermion tower between a factor and an empty end is excluded. Both families of spectator examples fail it.
- *Error in the wording.* It is imposed on "any two kinds of string ends i, k". In the U(32) theory N and N̄ are different ends: N × N̄ carries only bosons and N × N only fermions. Read literally, G2' removes U(32) from the table. *Repair:* "where an index and its conjugate count as one kind of end". The step for an empty end still works, since N × k and N × k̄ then both carry only fermions.
- G2' is a statement about the vacuum strip, close to B2 of Theorem B, which Theorem E was meant to replace. It should be listed as a trade and not as a gain. It does not change the rating.
- The sentence "its repairs are included" (line 64) was written before this report was finished. The point on G2' is still open.
- Theorem CC in EXCHANGE.md, now cited in G1, was not reviewed here.

## Ratings

- Theorem BB alone: **3.5**. It is a clean tightening. The two new steps are short, one has a known mechanism, and the answer is the known list.
- Whole chain: **5.5**, unchanged. BB removes one assumption (a single factor) and makes the strength exact, but it adds G4 and keeps X1 to X4.

What would raise it:
1. Remove the spectator clause by a condition on the scattering of arbitrary open strings (chain perhaps 5.5 to 6).
2. Get tr F⁶ or N = 32 from unitarity or finiteness of the same amplitudes instead of assuming anomaly cancellation.
3. Derive X1 to X4 for strings that gluons do not make.
4. A result that is not already known from string theory, for example a version in fewer dimensions, or with a weaker form of "no tachyon". Only this would justify more than about 6.5.
