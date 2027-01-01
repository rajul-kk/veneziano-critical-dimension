# Hostile review of Theorem CC (tendim/EXCHANGE.md, "Strings that gluons cannot make")

**Result: no fatal error found.** The core (steps 1 to 4) stands. There is one real hole in the last step, shared with Theorem T and easy to close. Step 3 is right but its argument is a sketch. The definition of a family and the slope need a line each. The summary paragraph claims too much.

*Computed* means run in `contact.py`. Everything else here is argued by hand.

## Verdicts

| # | point | verdict |
|---|---|---|
| 1 | steps 1, 2 of Theorem T for any X, X' | survives |
| 2 | steps 1 to 5 of Theorem F from one edge | survives; normalisation per edge needs one line |
| 3 | step 2, the polynomial p(m) | survives; write α as a matrix in polarisations too |
| 4 | step 3, α = 1 | repairable gap (argument incomplete, result right) |
| 5 | step 4, all gluons and momenta | survives for m ≠ 0; m = 0 is left open, see 6 |
| 6 | step 5, whole family | two repairable gaps: residues at m = 0; "one copy" |
| 7 | counterexamples | none found; common slope missing (wording) |
| 8 | gain and wording | overclaim (wording) |

## 1. Theorem T, steps 1 and 2: survives

- Step 1 is a norm of a two-gluon state in the space of everything two gluons make. X and X' enter only as the other side of the residue. Neither the tower, nor X = X', nor statistics or mass is used.
- Step 2 needs integer poles in a and c. All exchanged Y lie in the family, so Q3' gives them. δ is an integer for the same reason. At b = −n nothing about X is used.
- For high-spin X the fixed polarisation tensors can raise the power in X4. The file says this under C ("read b > 1 + p"). Step 2 of Theorem T needs the same remark.

## 2. Theorem F for one edge: survives

- Steps 2 to 5 use brackets of one kind of emission, X4, positivity and the Lorentz generators. The paragraph "Other edge" in step 1 is not used later.
- Step 5 constrains the generators on the full multiplicity space 𝓜, even if the other edge acts there. It gives Σ = Λ' = 0 on 𝓜, and 𝓜 is finite because levels are finite.
- *Normalisation.* "The same constant (the soft theorem)" is right, but it is what fixes the charge, so it should be shown for each edge. Suppose an edge has zero mode qp, with q a matrix on degenerate strings. Two emissions then give q², the merged gluon gives q (the Yang-Mills vertex is common to both). So q² = q: a string is neutral at that edge or has charge exactly 1.
- For the other edge the cyclic order is reversed, so the charge there is −1 in the same convention. After −(−1)^m is taken out, it is +1.

This settles the matrix question in point 4. In particular Ã = A ⊗ U on copies, with U = diag(1, −1), satisfies [Ã, Ã] = m and would give α = U. It is excluded because U² = U fails. The oscillator algebra alone does not exclude it.

## 3. Step 2: survives

- At b = 0 and δ = 0 we have c = −a. Poles in a sit at a = −m, poles in c at a = +m, m ≥ 0. They meet only at a = 0, as simple poles, because the two channels cross.
- Both signs of m are covered. For m > 0 only the term with A_{−m}... on X₀ first contributes, for m < 0 only the other. |p(m)| ≤ |m| holds for both. A polynomial with this bound is linear.
- Off-diagonal elements: Cauchy-Schwarz uses ‖A_{−m}X₀‖ and ‖Ã_{−m}X₀'‖, both √m. Correct for degenerate multiplets.
- Different labels: p^{ij}(m) = α^{ij}m, with α^{ij} a matrix on the lightest states. The text drops i, j. Only i = j is needed in step 4.
- p(0) = 0 with spin: couplings between strings of equal mass other than the charge contain F_{μν}, so they are of order k and vanish at k = 0. On these frames the zero modes are ε·p times the charge. The text's "the zero modes are the momentum" is right, with this reason.
- W is used at b = 0, which is a fixed value, so the hypothesis covers it.

## 4. Step 3, α = 1: right, but the text only sketches it

**Line:** *"Gauge invariance fixes it by the charges of the two edges. ... So α is the same as for the gluon."*

*Explicit scalar.* With p' incoming,

G = (ε₁·p)(ε₂·p')/(k₁·p) + (ε₂·p)(ε₁·p')/(k₂·p) + x ε₁·ε₂ + O(k).

Replace ε₁ by k₁. On shell k₁·p' = k₂·p, so the variation is ε₂·(p + p') + x k₁·ε₂ = (x − 1) k₁·ε₂. Hence x = 1. This uses generic momenta (k₁·ε₂ ≠ 0, b ≠ 0). The collinear value at b = 0 is then a value of the same function.

*Match to α, sign included.* The a = 0 residue with charges normalised as in point 2 is A₀Ã₀, which in this normalisation is −(ε₁·p)(ε₂·p')/(k₁·p). So the contact term of the exchange sum is −1. The sum over levels with p(m) = αm is −α πa/sin(πa), which tends to −α. So α = 1 with its sign, and no comparison with the gluon is needed.

*Spin.* At order k⁰ the term is independent of spin:
- charge times magnetic coupling contains ε₁·p, ε₂·p or their recoil. All vanish in the collinear frame;
- magnetic times magnetic is of order k²/k;
- strings at other levels, and local terms, are of order k or higher. Finitely many states per level ensures that nothing else is singular at a = 0.

This is the low-energy theorem of Compton scattering. Name it.

*Computed* (`contact.py`):

| test | result |
|---|---|
| scalar, variation for x = 1, 0, −1 | 2e-14, 1.7, 3.5 |
| spinor, different Pauli terms on the two edges, ten dimensions | gauge invariant to 1e-15 relative |
| spinor, collinear, k = 0.1 and 0.001 | exactly δ^{ij} times the scalar value, no spin-dependent or antisymmetric part |
| massive vector (ordered Yang-Mills tree with momentum in an 11th direction) | same: δ^{ij} times the scalar value |
| level sum with p(m) = m | −πa/sin(πa), so −1 at a = 0 |

*Excluded values.* α = 0 (two independent oscillator sets) and α = −1 fail gauge invariance. For the matrix U see point 2.

*Two gauge factors.* Different couplings g₁, g₂ divide out, since both poles and the contact term carry g₁g₂. Different slopes do not divide out, see point 7.

**Smallest repair:** replace step 3 by the scalar formula, the sentence on spin, q² = q for each edge, and δ^{ij}.

## 5. Step 4: survives for m ≠ 0

- Take a real gluon with α'M² rising by m > 0, so k·p ≠ 0. A gauge shift ε → ε − (ε·p/k·p)k gives ε·p = 0 = ε·k. Then ε is transverse in the frame spanned by p and k. So "every single gluon is of the form A_{−m}" is right, for any motion of X₀.
- The couplings are polynomials on the on-shell variety, and the real points are dense enough to extend to complex momenta and null v. For m < 0 both sides vanish.
- For m = 0 the operators with k = mN(v) have k = 0 and see only the charge. Couplings with k·p = 0 but k ≠ 0 (complex, for example a magnetic moment between two strings of equal mass) are **not** covered by "every gluon".

## 6. Step 5: two repairable gaps

**(a) Equal masses.** *Line in Theorem T, step 4, used again here:* *"So V' = −(−1)^m V for every gluon. The residues of G are now those of the superstring. The difference of the two functions has no poles."*

The labels span all polarisations at m ≠ 0 only. For X = X₀, or any X except the gluon, residues of G at Y with M_Y = M_X or M_Y = M_X' are not yet known to agree. The difference Δ of G and the string function may therefore keep a pole at up to two values of a and two of c.

*Repair.* Δ has at most four poles, all simple. Fix a generic b and multiply sin(πa)Δ by the (at most two) factors that remove the poles in c. The result is entire in a and bounded by a power (W), so it is a polynomial. It vanishes at every integer a where Δ has no pole, which is all but at most two. A polynomial with infinitely many zeros is zero. So Δ = 0, and the m = 0 couplings at the two edges agree as well, because the states (Y|2X') span. Theorem V is not affected: it works with residues of functions.

**A gain from the same argument.** W for G is needed only at b = 0. After step 4, Δ has at most four poles, and X4 bounds it by a^{1−b} at large fixed b. So Δ is a rational function. With at most four simple poles it cannot fall faster than a⁻⁴ unless it is zero, so it is zero for b > 5 (plus the shift p from polarisations). Continue in b. This reads X4 as covering G too, as Theorem V does. The second relation at all b thus follows from W for G at b = 0 alone. The text assumes W for G at every b and calls that equivalent to the second relation. Requiring it at one value of b is weaker in form. (By hand, not checked by a second reader.)

**(b) "𝓕 is one copy."** Two points are missing.
- Lightest states may be degenerate, for example u⊗m₁ + u'⊗m₂. One edge makes two copies from such a vector. Take X₀ = u⊗m, a pure vector in one sector. Steps 2 to 4 hold for all lightest states, so for this one.
- One edge then makes an irreducible copy W from X₀, the other edge preserves it, and so does the adjoint. So W and its complement are both closed. The family is W if "family" means an irreducible (connected) set, or if the starting string lies in W. A starting string with the same spin and mass that is a sum over two copies gives two.

*Repair:* "𝓕 is a sum of copies, and an irreducible family is one copy." GROUP.md and Theorem J count towers, so they are unaffected.

**(c) The claim itself.** D_mV_nY = V_nD_mY = 0 uses brackets on any Y, highest or lowest level, boson or fermion. Gluons are bosons, so no signs enter. The currents and oscillators act irreducibly on o, s and c as on v. Survives.

If one edge meets no gluons, "the two edges are related" is empty, and only the statement for one edge remains. Say so in the theorem, not only in the definition.

## 7. Counterexamples tried (by hand)

| candidate | what happens |
|---|---|
| D9–Dp strings, magnetised or intersecting branes | break ten-dimensional momentum or Lorentz invariance, so Q2 fails already. Half-integer or shifted moding also violates Q3' |
| compact direction, Wilson line | not D = 10 Poincaré; masses shift |
| D9–anti-D9, type 0 | o and s, c strings: on the list |
| type I, USp(32), U(32) strings with two equal kinds of index | the second edge carries −Tᵗ. With ordered trees this is the standard case |
| discrete torsion, Chan-Paton twists | act on colour and copies. A twist that acts on one edge's emission is the matrix U of point 2, excluded |
| extra states of weight zero | only copies; allowed and not a problem |
| two gauge factors with slopes α'₁ ≠ α'₂ | **not covered.** Q3' and the oscillator bracket need one α'. GROUP.md G1 states it, Theorem CC does not |

*Repair:* add "with one common α'" to the theorem, and "ordered, planar trees with one colour index per edge" to the hypotheses (Theorem K needed the same clause).

The last paragraph says that Q3' excludes strings between branes of different dimension "by hand". It is Q2 (ten-dimensional Poincaré invariance) that excludes them. What Q3' really puts in is integer spacing for an unknown family in flat ten dimensions.

## 8. What is gained

- W for F₁₂, F₂₁ is, given the rest, the first relation. Q3' is the level-spacing part of X1. So for one edge CC returns what it assumes, in another form.
- The part that is derived is the relation between the edges for strings outside the tower: from W for G at b = 0, positivity, and gauge invariance. (R_X) and X1 had assumed opposite coupling at the edges. This is a real, modest gain, and its proof (‖(A − Ã)X₀‖² = 0) is neat.
- Compared with (R_X): a counting rule is traded for a growth rate with the exact value π. Neither implies the other in an obvious way.

**Overclaims.**
- *"The exchange rule is no longer assumed for any open string."* Say: it is replaced by conditions, one of which (W) is equivalent to its same-edge part. This caveat comes only a paragraph later.
- *"The spectrum ... follows from inequalities plus integer spacing."* It also needs the four-gluon exchange relation, D = 10 Poincaré invariance, factorisation, positivity and X4.
- GROUP.md G1, *"X1 follows from growth conditions and integer spacing"*: add "equivalent to it in part".

**Is Q3' stronger than it looks?** A little. It covers every intermediate string at both edges in units of the gluons' α', so it includes the statement that the slope is common. In X1 the spacing is a consequence.

**Prior work.** Two searches, results read as summaries only, not the papers. Nearest: [2310.10710](https://arxiv.org/abs/2310.10710) and [2605.11084](https://arxiv.org/abs/2605.11084) (exchange relations as input, light external states), [2603.04485](https://arxiv.org/abs/2603.04485) (factorisation with massive legs at low levels), [2612.00152](https://arxiv.org/abs/2612.00152) (all-multiplicity open-string trees), and a 2026 Physical Review D paper on external fermions ([sss7-ns32](https://journals.aps.org/prd/accepted/10.1103/sss7-ns32)), which should be read and cited if close. No version of CC was found. That is weak evidence.

## Ratings

| item | rating |
|---|---|
| Theorem CC alone, repaired | 3 (3.5 if W for G is reduced to b = 0 and that survives a second reading) |
| whole chain, FORCE.md plus GROUP.md, with CC | 5.5, unchanged |

CC tidies the hypotheses. It adds no new conclusion, and all theories found are known ones.
