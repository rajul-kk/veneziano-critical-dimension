# Gluons hitting an arbitrary open string: how much of Assumption E follows

Continues [LOOP.md](LOOP.md). Checks: `python -X utf8 twolegs.py` (five seconds). By hand; a hostile review found no error in steps 1 to 5 ([report](../independent/attack66/REPORT.md)); it has had no second internal review. D = 10, string branch of Theorem 43.

**Result in one paragraph.** Assumption E of LOOP.md said that every open string answers gluons with the same operator algebra as the gluon tower, has no internal structure, and obeys the mirror rule at its other edge. Here it is derived from the exchange relations for trees with two arbitrary legs X, X', together with growth, positivity and Poincaré invariance. The algebra, the mirror rule, the mass formula, the spin content and the absence of internal structure all follow. The exchange relations for legs that are not gluons are assumed. An earlier version left one number w per sector open; step 3 now shows w = 0.

## Hypotheses

For trees A(X, gluons, X'), where X and X' are any open-string states:
- **X1.** Neighbouring gluons, and a gluon and a leg X, obey the exchange (monodromy) relations with the gluons' own α'.
- **X2.** Poles are simple and planar. The massless pole of two neighbouring gluons is the gluon, with the Yang-Mills three-point amplitude.
- **X3.** Trees factorise on states of positive norm, with energies bounded below and finitely many states per level. Ten-dimensional Poincaré invariance and gauge invariance hold.
- **X4.** For complex a away from the poles, at fixed b = 2α'k₁·k₂ the amplitude grows no faster than a^{1−b} (times logarithms at b = 0) in a = 2α'k₁·p_X.

X1 can be weakened to a counting rule for the insertions, see Theorem H in [FORCE.md](FORCE.md). For strings of the gluon tower it can be replaced by the four-gluon relation, integer levels and growth conditions, see [EXCHANGE.md](EXCHANGE.md). It cannot come from gluon trees: the sectors o, s, c never appear as poles there. For actual strings it is known for any external state, from the worldsheet ([1910.08514](https://arxiv.org/abs/1910.08514); see also [1002.5029](https://arxiv.org/abs/1002.5029), [1402.6356](https://arxiv.org/abs/1402.6356)).

**Theorem F.** *Under X1 to X4 every open-string sector is a sum of copies of o, v, s, c, with α'M² = N + h − ½ and h = 0, ½, ½, ½, and with the Lorentz generators of the superstring acting trivially on the space of copies. Emission from the other edge is the same emission up to the sign −(−1)^m.* So E1, E3 and the mirror half of E5 hold. (E2 is X3. E4, spin and statistics, and the two colour indices stay assumed.)

## Proof

**1. Exchange lemma.** X1 for two gluons reads

sin(πa) A(X12X') + sin(π(a+b)) A(X21X') = 0.

So the poles of A(X12X') in a lie at integers: the level spacing is that of the gluons. The residue at a = m is

R₁₂ = −(sin πb/π) A(X21X') at a = m.

As b → 0 only the poles of A(X21X') at b = 0 survive, namely X in the other order and the gluon pole. Hence the commutator of two emissions with k₁·k₂ = 0 is the emission of the gluon they merge into. The leading term gives the oscillators [A_m^i, A_n^j] = m δ^{ij} δ_{m+n} for every sector, with the same constant (the soft theorem).

*Other edge.* The part of the relation with cosines in place of sines gives the residue of A(1X2X') as −(−1)^m times that of A(X12X').

**2. All operators.** Fix null vectors q, q̄ with q·q̄ = 1. Emit gluons with

k = m N(v), N(v) = q + v − ½v² q̄, ε = e − (e·v) q̄,

with e, v transverse. Order v⁰ gives A_m(e). Order v¹ gives K_m(e, v) = (products of A's) + R_m(e⊗v), where R commutes with the A's. For label matrices T write

R_m(T) = m J_m(T_anti) + m S_m(T_sym, traceless) + tr T · L_m.

R₀ has only the trace part, because a zero-momentum gluon has only that.

Since N(v)·N(w) = −½(v − w)², two gluons have k₁·k₂ = 0 when v and w are null and orthogonal. Step 1 then gives, for v·w = 0 and M = m + n,

[R_m(e⊗v), R_n(f⊗w)] = (mn/M)[(e·w) R_M(f⊗v) − (f·v) R_M(e⊗w)] + (e·f)(mn/M²)[n R_M(v⊗w) − m R_M(w⊗v)] + (m²/M)(f·w) R_M(e⊗v) − (n²/M)(e·v) R_M(f⊗w) + a universal constant when M = 0.

(M = 0 is the soft limit of the merged gluon. Gauge invariance leaves only the antisymmetric part J₀ and the trace part there.) This covers 4032 of the 4096 pairs of labels. The missing 64 are the contraction v·w.

**3. The missing contraction.** For v·w ≠ 0 the product b is not zero, but of order v·w. In R₁₂ = −b A(X21X') we need the finite part of A(X21X') at b = 0. Its poles in a are products of A's, which are universal. By X4 the rest is a polynomial c₀ + c₁a. So the full bracket is the formula of step 2 plus a contact term which, by antisymmetry under the exchange of the two gluons, has the form

(v·w) mn [½(m − n) D_M(e,f) + C_M(e,f)], D symmetric, C antisymmetric.

C and D are unknown operators. For labels T, T' the contact term contains D and C on TT'^t. The number w of the earlier version is the part of D₀ that is a multiple of the identity.

*The brackets with S.* Write s_M = S_M/M for M ≠ 0. The formula of step 2 gives, for T antisymmetric and T', T'' symmetric and traceless, with Z = [T,T'] and Σ = ½{T',T''},

- symmetric traceless part of [R_m(T), R_n(T')] = mn [−½(m + 3n) s_M(Z) + ¼(m − n) D_M(Z)],
- [R_m(T'), R_n(T'')] = mn [½(m − n) E_M(Σ) + C'_M([T',T''])], where E = D − 2s on traceless labels, and C' and the trace of E are the corresponding remainders.

At M = 0 there is no s: a soft gluon has no symmetric coupling, by gauge invariance. The factors 1/M come from the momentum of the merged gluon.

*D and s are local fields.* At fixed M every bracket of two R's is a polynomial in m of bounded degree. Operators with this property are called mutually local. Dong's lemma says that the coefficients of these polynomials are again families of operators local with the R's and with each other. The coefficients of m³ in the two brackets above are, up to numbers,

s + ½D and D − 2s.

So s and D are each local (s₀ is defined by the first combination). In particular [s_m, s_{M−m}] must be a polynomial in m at fixed M.

*But it cannot be one.* For m, n ≠ 0, dividing the second bracket by m²n²,

[s_m(T'), s_n(T'')] = [½(m − n) E_M(Σ) + C'_M([T',T''])] / (mn), n = M − m.

If this equals a polynomial p(m) for all integers m other than 0 and M, then m(M − m) p(m) equals a polynomial of degree one, so p = 0. Hence **E = 0 and C' = 0** for every M, including M = 0. The symmetric Σ and the commutators [T',T''] span all symmetric and all antisymmetric matrices, so every contact term is fixed. In particular w = 0.

*Cross-check with the other bracket.* Since s is local with J, dividing the first bracket by n² must also leave a polynomial. So its numerator vanishes at n = 0, m = M. The symmetric part of that is −½M s_M + ¼M D_M = 0, which is E = 0 again.

*S vanishes.* All S_m now commute with each other. S_m and S_{−m} are adjoint for real labels, so S_m is normal: ‖S_{−m}x‖ = ‖S_m x‖ for every state x. For m > 0 the operator S_m lowers the energy, so a power of it kills x. A normal operator with S_m^k x = 0 has S_m x = 0. So S = 0 on the whole sector.

With S = 0 the contact term is that of the gluon tower,

(v·w)(mn/M)[R_M((e⊗f − f⊗e)/2) + ((m − n)/M)(e·f) L_M].

So J is the affine algebra so(8) at level 1, and L is a Virasoro algebra with c = 4 that rotates J as weight-1 currents. This is E1.

*Meaning.* w measured a contact term of two gluons on a string, which would raise the level of J to 1 + w/2 and c to 4 + 3w/2. It is not needed that the lowest state be a scalar, or that averages over spin be taken.

**4. No shift, no internal energy.** Let L' = L − (Sugawara operator of J). It commutes with J and is a unitary positive-energy Virasoro algebra with c = 4 − 4 = 0. On a lowest state of weight h the states L'_{−2n}|h⟩ and L'_{−n}²|h⟩ have Gram determinant

4n³h²(8h − 5n),

which is negative for large n unless h = 0. So L' = 0. (This is a standard fact.) The mass-shell condition in the frame q, q̄ reads α'M² = N + L₀ − ½, with the constant fixed by the universal central term linear in m. So α'M² = N + h − ½, where h is the so(8) weight. A sector with a free mass shift is impossible.

**5. No internal spin.** By 3 and 4 the sector is Fock ⊗ (o, v, s or c) ⊗ 𝓜, where 𝓜 only counts copies so far. 𝓜 could still carry spin of its own. Let Λ_i be the light-cone generators (p⁺M^{i−} without its orbital part), and write

Λ_i = Λ_i^{string} + Λ'_i, S_ij = S_ij^{string} + Σ_ij.

- Λ' commutes with the A's, because the K's are the commutators of A with the Lorentz generators and are fixed. Σ commutes with A, J and L.
- *Λ' commutes with J.* Two null rotations commute, so [Λ'_u, R_m(e⊗w)] is symmetric in u and w. Solving as for a Christoffel symbol gives m[Λ'_u, J_m(e,w)] = (e·u) ℓ_m(w) − (u·w) ℓ_m(e), with ℓ_m(u) = [Λ'_u, L_m]. So Λ'_u commutes with the so(7) currents orthogonal to u. It is therefore built from the one fermion ψ^u, with coefficients acting on 𝓜, and [Λ'_u, J_m(u,w)] = ℓ_m(w)/m must be the same for all seven directions u ⊥ w.
  - *Part of Λ'_u even in ψ^u.* The commutator is odd under ψ^u → −ψ^u. Computed with another direction u' it is even under the same flip. So it vanishes, and ℓ = 0.
  - *Part odd in ψ^u.* The commutator must be independent of ψ^u, so Λ'_u is linear in ψ^u. It preserves the mass, hence L₀, so it is ψ₀^u ⊗ X, which exists only between s and c. Then the left side of the relation is ± m ψ_m^w ⊗ X and the right side ± (m/2) ψ_m^w ⊗ X, so X = 0.
  - Hence ℓ = 0, and Λ' commutes with every J.
- So Λ' and Σ act on 𝓜 alone, the same way at every level. Lorentz invariance needs [Λ_i, Λ_j] = M² S_ij up to a constant factor. The string part satisfies this alone in D = 10. Hence [Λ'_i, Λ'_j] = M² Σ_ij with the same Λ', Σ at levels with different M². So Σ = 0, and Λ' is a vector under trivial rotations, so Λ' = 0. This is E3. ∎

## What the script shows, and what it does not

| Check | Result | Status |
|---|---|---|
| Exchange relation, residues, other edge | agree at levels 1 to 3 | illustration: the test function was built to satisfy X1 |
| Bracket of step 2, on the gluon tower | exact (error 1e-12), also in the limit M = 0 | real check of the formula, without the central constant |
| Contact term of step 3, on the gluon tower | exact; fails without it | its trace part was fixed by comparing with the gluon tower, so this is a consistency check |
| Pairs of labels covered | 4032 of 4096 | real check; shows that step 3 is needed |
| Symmetric coefficients −½(m + 3n) and −(m − n) in step 3 | agree with the Yang-Mills vertex (error 1e-12) | real check, computed from polarisation vectors. The step from there to w = 0 is by hand |
| Spinor sector with mass shift δ, level 1 | 16 negative norms for 0 < δ < 9/16, none at 0 or above 9/16 | illustration, in a model with minimal coupling. Level 1 alone does not exclude δ > 9/16 |
| Determinant of step 4 | negative at n = ⌊2h⌋ + 1 for h up to 20 | confirms the formula |

## Where the proof could still fail

- X1, or the counting rule behind it, is assumed for legs that are not gluons.
- X4 is used at b → 0, uniformly in X and X'. If the polynomial in step 3 had a higher but bounded degree, the brackets would still be polynomial, but the coefficients would have to be compared again.
- Step 3 uses the merged gluon at M = 0 as a soft limit.

## Prior work and rating

Known: exchange relations for all string states, the emission operators and their algebra (Del Giudice, Di Vecchia, Fubini; Brower), the light-cone closure of the Lorentz algebra in D = 10, the triviality of unitary Virasoro at c = 0, Dong's lemma on local fields. Not found in two short searches: the use of the exchange relations on two unknown legs to fix which open strings can exist.

The hostile referee of this file gives Theorem F 4 to 4.5: correct, with an answer that is neat but expected. The whole chain with [FORCE.md](FORCE.md) gets 5.5.
