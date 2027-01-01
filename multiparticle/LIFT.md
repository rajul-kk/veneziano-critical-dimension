# From four particles to any number

By hand. Checks: `python -X utf8 lift.py` (half a minute), `python -X utf8 falloff.py` (seconds, Lemma L). Continues [TWIST.md](TWIST.md) (Theorem AB) and [EXCHANGE.md](../tendim/EXCHANGE.md) (Theorem V). D = 10. Refereed three times ([1](../independent/attack111/report.md), [2](../independent/attack112/report.md), [3](../independent/attack113/report.md)); the third read this text line by line: Lemma L and Theorems AD and AC hold with repairs, no fatal error. Its repairs are included and were not checked again. The argument of Theorem AD is due to the first referee. The [gluon paper](../paper/main.pdf), Section 7 and Appendix B, has the version for publication: Theorem AC with a sharper form of C (decay instead of a bound, for real boosts with both ends of the same sign), and X4 replaced by a threshold below 2 for gluon trees. Where they differ, the paper is the later text.

**Result.** Take factorisation on states of positive norm and ordinary Regge falloff for any number of particles, and for four particles also a growth bound near zero momentum transfer (X4). Then the exchange relation of four gluons and the crossing-time condition on four-particle trees fix all trees of the gluon tower, with any tower strings outside: they are the open superstring's (Theorem AD). That the string's own trees fall in the same way is proved in Lemma L. The relations for n particles also follow without reference to the string's trees (Theorem AC).

**What is still put in.** The crossing-time condition C covers all states of the tower, and given the rest it is equivalent to the string relation for those four-particle trees. They are residues of gluon trees with any number of legs. The fair claim is: *given factorisation and Regge falloff at every n, no relation and no rate is assumed above four particles.*

## Setting

α' = 1. 𝒯 is the smallest family of states that contains the gluon and, with X, every state to which X and a gluon couple, at either edge. The distance d(X) is the number of gluon emissions needed to reach X. W_n(1; a_2, …, a_n) = Σ_k e^{iπΣ_k} A(1 in slot k), as in TWIST.md, for a gluon 1 and any a_j. It depends on the cyclic order of the a_j only, up to a phase.

- **Q1, C** as in Theorem V: the four-gluon exchange relation, and the crossing time for trees of two gluons on opposite edges and two states of 𝒯.
- **Q2.** Planar trees with simple poles, factorisation on states of positive norm, finitely many per level, Poincaré and gauge invariance; the only massless pole of two gluons is the gluon, with the Yang-Mills vertex. Assumed for all trees whose external states occur among the poles.
- **X4** as in [TWOLEGS.md](../tendim/TWOLEGS.md), for two gluons and two states: growth at most a^{1−b} at each fixed b, also uniformly near b = 0, and falloff at large b. So a growth condition at small momentum transfer is still made for four particles.
- **R (Regge falloff).** Take any tree with n ≥ 4 legs, all from the tower except possibly one that occurs as a pole of tower trees, and two neighbours i, i+1. Boost these two, with their polarisations, at fixed P = p_i + p_{i+1}. Let C_r, D_r, 1 ≤ r ≤ n − 3, be the sums over the first r of the other n − 2 legs, in their order starting from i+1, of the coefficients of z and 1/z in their invariants with leg i+1. (The sum over all n − 2 is zero.) On all momenta with all C_r > 0 and D_r > 0 and with s_{i,i+1} above a threshold that depends on the states, the tree falls like a negative power of |z|, uniformly in |arg z| ≤ π − ε for every ε > 0, and is of finite order outside small discs around the poles, for z → ∞ and for z → 0. (All poles then lie near the negative axis. For n = 4 the sign condition holds up to z → −z.)
- **R₁** (only for Theorem AC). For n ≥ 5 the same for boosts that also fix a further leg 1, for all slots of leg 1, including the one between i and i+1. Here the C_r, D_r are the sums over the first r of the n − 3 legs other than 1, i, i+1, 1 ≤ r ≤ n − 4, and s_{i,1,i+1} is above such a threshold too.

R contains no rate and no phase.

**Lemma L.** *The trees of the open superstring with external states in 𝒯 obey R and R₁.* The proof is at the end.

**The tool.** *Let H be a combination of trees with coefficients that are constant along a boost of R or R₁, without poles in the channels that separate i from i+1. Then H = 0, and so are its residues in the channel {i, i+1}.* Along the boost H is holomorphic for z ≠ 0, of finite order at each end, and falls in |arg z| ≤ π − ε. With ε small, Phragmén and Lindelöf in the remaining sector make it bounded, so it is a Laurent polynomial that vanishes at both ends. Hence H = 0 for generic momenta. The channel {i, i+1} sits at a fixed value, so it may have poles, but then their residues vanish.

## Theorem AD

*Assume Q1, Q2, C, X4 and R. Then every planar tree with n ≥ 3 external states in 𝒯 is that of the open superstring. 𝒯 is its sector v, and states outside 𝒯 do not appear.*

*Proof.*

**0. One gluon and two states.** By Theorem V the trees A(X, 1, 2, X') and their reorderings obey the exchange relations X1. By Theorem F 𝒯 is one copy of the sector v. (That equal-mass couplings do not lead to a second copy is shown below.) Emission is irreducible, so there is one unitary map per level to the superstring's states, and it takes the couplings A(X, g, X') at both edges to the superstring's *if M_X ≠ M_X'*. Theorem F uses gluons with k = m N(v), m the level difference, and says nothing for m = 0. That case follows:
- Let D₁₂ and D₂₁ be the differences to the string's A(X,1,2,X') and A(X,2,1,X') at fixed generic b above the threshold of X4. A residue can differ only if the exchanged level is that of X or X'. So each has at most two poles in a. D₁₂ falls at large a, so it is a rational function of a.
- X1 holds for both, so D₂₁ = −sin(πa) D₁₂/sin(π(a+b)). If D₁₂ is not zero it has finitely many zeros, and D₂₁ has infinitely many poles. So D₁₂ = 0.
- Take X' at another level than X. The residue at the level of X says that the difference of the couplings (X1|Y), summed over Y with (Y|2X'), is zero. A state Y that does not couple to any other level would be annihilated by all oscillators A_m, m ≠ 0, against [A_m, A_−m] = m. So (X1|Y) agrees too. The other edge follows from the sign rule of Theorem V. For X the gluon this is the Yang-Mills vertex.
- *No second copy.* Suppose an equal-mass coupling leads from X to a state Y in another copy of v. Take X' in that copy, at another level, with (Y|2X') ≠ 0, and set the string's tree to zero. By Theorem F the couplings between unequal levels do not leave a copy. So the tree A(X, 1, 2, X') has at most two poles in a, and the same argument gives (X1|Y) = 0.

Now let Δ be a tree minus the superstring's, the latter taken as zero if one leg Y is orthogonal to 𝒯. Both trees obey R above the larger of the two thresholds, the string's by Lemma L.

**1. Three particles.** *Δ(X_1, X_2, Y) = 0 in both cyclic orders, for X_1, X_2 in 𝒯 and Y in 𝒯 or orthogonal to it.* Induction on d(X_2), all these statements together. For d = 0, X_2 is a gluon, and this is step 0 or the definition of 𝒯. Else X_2 is made from Z' and a gluon g, d(Z') = d(X_2) − 1. Boost Z' and g in Δ(X_1, Z', g, Y). The other channel is {X_1, Z'}, with residue Σ_U A(X_1, Z', U) A(U, g, Y). By induction the first factor is the string's, and zero for U orthogonal to 𝒯; the second is the string's by the case d = 0. So Δ has no pole there, and by the tool its residue in {Z', g} vanishes: Σ_Z Δ(X_1, Z, Y) A(Z, Z', g) = 0. At fixed p_Z, the directions and polarisations of Z' and g span the states X_2 in question. So Δ(X_1, X_2, Y) = 0. If g is on the other edge, use Δ(X_1, g, Z', Y), with residue A(X_1, g, U) A(U, Z', Y) in {X_1, g}. The other cyclic order is the same statement with the names X_1 and X_2 exchanged.

**2. More particles.** Induction on n, for trees with all legs in 𝒯 and for trees with one leg orthogonal to it. Every residue is a sum of products of smaller trees. For exchanged states in 𝒯 both factors agree with the string's by induction. For a state orthogonal to 𝒯 the factor whose other legs are all in 𝒯 vanishes. So Δ has no poles, and Δ = 0 by the tool. ∎

**Corollary.** *The gluon trees are those of the open superstring for all n.* Neither the counting rule (R) of [the paper](../paper/main.pdf) nor its growth condition (G) for five and more particles is used.

**The two lines of work meet here.** Q1, Q2, C and X4 are also the input on trees of the bound on gravity (Theorem K in [FORCE.md](../tendim/FORCE.md)):

| conclusion | needs |
|---|---|
| all trees of the gluon tower are the superstring's | Q1, Q2, C, X4, R |
| a massless spin-2 particle with κ² ≥ g⁴/(2¹¹π⁷α'²) | Q1, Q2, C, X4; single-trace colour with U(N) or SU(N), N ≥ 4; gluons that fill ten flat dimensions; I1 to I3 at one loop |

The second line was known before (corollary of Theorem V) and does not use Theorem AD. With 16 supercharges Q1 can be replaced by S, N and C₀ in both (Theorem Y).

## Theorem AC

*Under Q1, Q2, C, X4, R and R₁, W_n(1; a_2, …, a_n) = 0 for every n ≥ 3, both signs of the phase, and all a_j in 𝒯.*

This also follows from Theorem AD, since the string obeys the relations. The proof here does not use the string's trees or Theorem F. (Lemma L shows only that R and R₁ are true for the string, so the theorem is not empty.)

*Proof.* Take null q, q̃ orthogonal to P and to p_1. This needs a metric with two time directions; the first referee constructed such momenta for n = 5 to 8. The coefficients e^{iπΣ_k} depend on the s_1j only, and the boost leaves all of these constant, also s_1i and s_1,i+1. So the tool applies to W_n. For n = 4 momentum conservation makes q·p_j = 0 for the remaining leg, and nothing moves. This is why four particles are special.

**1. The tower is closed.** *Let Y be orthogonal to 𝒯. Then A(X_1, …, X_m, Y) = 0 for all X_i in 𝒯, m ≥ 2.* So trees of 𝒯 exchange only states of 𝒯.
- m = 2, by induction on d(X_2). For d = 0, X_2 is a gluon and the claim is the definition of 𝒯. Else X_2 is made from Z' and a gluon g with d(Z') = d(X_2) − 1. Take A(X_1, Z', g, Y). A pole in {X_1, Z'} has a state U. If U is in 𝒯, A(U, g, Y) = 0. If U is orthogonal to 𝒯, A(X_1, Z', U) = 0 by induction. So the only poles are in {Z', g}, and by the tool the tree is zero. Its residue in {Z', g} is Σ_Z A(X_1, Z, Y) A(Z, Z', g). At fixed p_Z the directions and polarisations of g and Z' span the states X_2 in question, so A(X_1, X_2, Y) = 0. For the other order take A(X_1, g, Z', Y), where {X_1, g} gives U in 𝒯 and A(U, Z', Y) = 0 by induction.
- m ≥ 3. Every channel has Y on one side, with fewer legs, and the exchanged state is in 𝒯 or orthogonal to it. So by induction there is no pole, and the tree is zero by the tool.

**2. Three particles.** W_3 = 0. This is "good" in Theorem V: integer level differences m and opposite coupling −(−1)^m at the two edges, for all X in 𝒯.

**3. Four particles, one of a, b, c a gluon.** W_4(1; 2, X', X) = 0. This is step 2 of Theorem V. With a, b, c, δ as there, 2p_1·p_X = a, 2p_1·p_2 = b, s_1X' = −a − b, the slots give F₁₂ + e^{iπb}F₂₁ + e^{−iπa}G, and F₁₂ = −(s_c/s_{a+c})G = −(s_{a+b}/s_b)G, F₂₁ = (s_a/s_b)G for integer δ. The sum is zero.

**4. Four particles, all others massive.** *W_4(1; a, b, c) = 0 for all a, b, c in 𝒯.* Induction on the smallest of the three distances. If it is 0 this is step 3. Let it be d(Z) with Z among a, b, c. By the cyclic symmetry the order is (X, Y, Z). Z is made from Z' and a gluon g, d(Z') = d(Z) − 1. Look at W_5(1; X, Y, Z', g). By step 2 of Theorem AB its residue in {1} ∪ B is a phase times W_{|B|+2}(1; B, V), times a tree. The channels are

| channel | factor | zero because |
|---|---|---|
| {1, one leg} | W_3 | step 2 |
| {Y, Z'} | W_4(1; X, V, g) | contains the gluon g |
| {X, Y} | W_4(1; V, Z', g) | contains the gluon g |
| {g, X} | W_4(1; Y, Z', V) | contains Z', smaller distance |
| {Z', g} | W_4(1; X, Y, V) | not known, V includes Z |

By step 1 all V are in 𝒯. So the only poles are in {Z', g}. Boost Z' and g with p_1 fixed. By the tool W_5 = 0, and so is its residue Σ_V W_4(1; X, Y, V) A(V, Z', g). As in step 1 this gives W_4(1; X, Y, Z) = 0. If Z is made with g on the other edge, use W_5(1; X, Y, g, Z'), where {Y, g} gives W_4(1; X, V, Z') and {Z', X} gives W_4(1; Y, g, V).

**5. Five and more.** Induction on n. All residues of W_n are products with W_m, m < n, so W_n has no poles, and W_n = 0 by the tool with any neighbours i, i+1 among the a_j. ∎

## Proof of Lemma L

**The integral.** Let the order be (i+1, b_1, …, b_m, i), m = n − 2. Put the vertex operators of i+1 at 0, of i at ∞, of b_m at 1, and of b_r at y_r with 0 < y_1 < … < y_m = 1. States of 𝒯 are bosonic with integer level, and their vertex operators are polynomials in derivatives of X, the fermions and their derivatives times e^{ipX}, with ghost factors that give integer powers. So the integrand is

∏_r y_r^{σ_r} ∏_{r<q} (y_q − y_r)^{s_rq} × (Laurent polynomial in the y_r and y_q − y_r), σ_r = 2p_{i+1}·p_{b_r}, s_rq = 2p_{b_r}·p_{b_q}.

Under the boost only the σ_r change, σ_r = c_r z + … + d_r/z. The coefficients of the Laurent polynomial, with the boosted polarisations, are Laurent polynomials in z of a degree fixed by the states. Put x_r = y_r/y_{r+1} = e^{−w_r}, r = 1, …, m − 1. Then the tree is a finite sum of such coefficients times integrals

I = ∫_{w_r>0} d^{m−1}w exp(−Σ_r S_r w_r) ∏_{r<q} (1 − e^{−w_{rq}})^{α_rq}, w_rq = w_r + … + w_{q−1},

with S_r = C_r z + const + D_r/z, where C_r, D_r are the partial sums in R, and α_rq = s_rq + integer. The α do not depend on z. I is defined by continuation from large α and Re S_r > 0.

**1. Falloff in |arg z| ≤ π − ε.** Let w = t u with t = Σ_r w_r and u in the simplex 𝒟 = {u_r ≥ 0, Σ u_r = 1}. Let φ(x) = (1 − e^{−x})/x and Λ = m − 1 + Σ_{r<q} α_rq. Then

I = ∫_𝒟 du ∏' u_rq^{α_rq} G(u), G(u) = ∫_0^∞ dt t^{Λ−1} e^{−t S·u} ∏_{r<q} φ(t u_rq)^{α_rq},

where the product ∏' has all pairs (r,q), the factor for (1,m) being 1 since u_1m = 1.
- *The factor in u.* U = ∏' u_rq^{α_rq} is a product of powers of linear functions that are positive inside 𝒟 and vanish on faces of 𝒟. After blowing up the faces it is locally a product of powers of coordinates times a smooth function. So U continues in α to a distribution of finite order K on functions smooth up to the boundary of 𝒟. Its poles are at the blocks of neighbours {b_r, …, b_q} other than the full one, that is, at the fixed poles in channels that do not move with z. U does not depend on z.
- *The factor in t.* φ is entire with zeros only at 2πik, k ≠ 0. In a sector |arg x| ≤ π/2 − η it has no zeros, and φ^α (equal to 1 at 0) and its derivatives are bounded by a power of 1 + |x|. So the t integral can be taken along e^{iθ}ℝ₊ for |θ| < π/2. For |arg z| ≤ π − ε choose θ, on finitely many subsectors, with |θ| ≤ π/2 − ε/2 and |θ + arg z| ≤ π/2 − ε/2. On 𝒟, C·u ≥ min_r C_r > 0. So Re(e^{iθ} S·u) ≥ δ|z| for large |z|, with δ > 0. The different θ give the same continuation, since neighbouring choices are both valid on an overlap.
- *Bound.* Derivatives in u bring down factors t S_r and t times derivatives of φ^α. For Λ > 0, up to order K,

 |∂_u^k G| ≤ const ∫_0^∞ dτ τ^{Λ−1} (1 + τ|z|)^K (1 + τ)^M e^{−δτ|z|} ≤ const |z|^{−Λ}.

So |I| ≤ const |z|^{−Λ}, uniformly in the sector. Since P² = (Σ_r p_{b_r})², Σ_{r<q} s_rq = s_{i,i+1} + levels, so Λ = s_{i,i+1} + a number fixed by the states. Above a threshold Λ is positive and beats the powers of z in the coefficients. The case z → 0 is the same with D_r.

**2. Finite order.** Work in the x_r. The function F = ∏(1 − x_r ⋯ x_{q−1})^{α_rq} is singular at x_r = … = x_{q−1} = 1 only. Cut each integral ∫_0^1 dx_r x_r^{S_r−1} smoothly into a part x_r ≤ 1/2 and a part x_r ≥ 1/4.
- *Parts near 1.* There x_r^{S_r−1} and K derivatives are bounded by e^{const(1+|S_r|)}, and F is a distribution of order K in these variables.
- *Parts near 0.* F is analytic for |x_r| ≤ 3/4 with the other variables in [0, 1], since every product that contains x_r has modulus at most 3/4. Take N > |S_r| + 1 terms of the Taylor series. Its coefficients are at most const (4/3)^k. A term gives ∫ x^{S_r+k−1}χ dx = −(S_r + k)^{−1} ∫ x^{S_r+k} χ' dx, bounded by e^{const(1+|S_r|)}/|S_r + k|. The remainder is bounded by const N (4x/3)^N/(1 − 4x/3), and is integrable against x^{S_r−1}.

With all variables together, |I| ≤ e^{const(1+|z|)} ∏_r max_k 1/|S_r + k|. The poles are at S_r = −k. Outside discs of fixed radius around them the last factor is bounded. So the order is at most one.

**3. R₁.** Let leg 1 be among the b's or next to the pair, c_1 = d_1 = 0.
- *Leg 1 strictly between two b's.* The partial sums are those without leg 1, one of them twice. All are positive and nothing changes.
- *Leg 1 next to i+1 on the far side from i*, so b_1 is leg 1. Now S_1 = 2p_{i+1}·p_1 + integer =: σ is fixed, and the other S_r are as before. Rotate all w_r by the same θ, w_r = e^{iθ}τ_r. For Re σ > 0 this is allowed. For other σ the part at large τ_1 is continued by expanding in e^{−w_1}, with poles in the fixed channel {i+1, 1} only. Let t = τ_2 + … + τ_{m−1}.
 - Where τ_1 is above a fixed value, the factors with w_1 are smooth in the other variables, and step 1 for these gives |z|^{−Λ₁}, Λ₁ = m − 2 + Σ_{2≤r<q} α_rq = s_{i,1,i+1} + levels, since the legs other than 1 have total momentum −(p_i + p_1 + p_{i+1}).
 - Where τ_1 is below that value but t is not small, the factor e^{−δt|z|} makes the integral exponentially small.
 - Where all τ are small, use polar coordinates in all of them. Away from the corner t ≪ τ_1 step 1 applies and gives |z|^{−Λ}. In the corner put t = τ_1 η. All factors with leg 1 are τ_1^α times smooth functions of η and u. The integral is bounded by ∫_0^1 dτ_1 τ_1^{Λ−1} ∫_0^1 dη η^{Λ₁−1} (1 + τ_1η|z|)^K e^{−δτ_1η|z|} ≤ const ∫_0^1 dτ_1 τ_1^{Λ−1} (1 + τ_1|z|)^{−Λ₁}, which is O(|z|^{−min(Λ,Λ₁)}), with a logarithm if they are equal.

 So the tree falls if s_{i,i+1} and s_{i,1,i+1} are above thresholds, which also make Λ and Λ₁ positive. Step 2 holds as before.
- *Leg 1 next to i on the far side from i+1.* This is the reflection of the last case.
- *Leg 1 between i and i+1.* The worldsheet gives the string relation Σ_k e^{iπΣ_k}A_k = 0 for external states in 𝒯 ([0907.1425](https://arxiv.org/abs/0907.1425) by contours; for any external states [1910.08514](https://arxiv.org/abs/1910.08514)). Under this boost its coefficients are constant and have modulus one for real s_1j. So this slot is a combination of the others with constant coefficients, and falls as they do. (This uses the relation for the string, not for the trees that Theorem AC is about.) ∎

## What has been gained

| | Theorem AB | here |
|---|---|---|
| exponential rate at high energy | every n, every slot, every state | four particles, gluons on opposite edges |
| for n ≥ 5 | the same | falling Regge behaviour, no rate |
| level spacing and alternating parity | assumed | follow (Theorem V) |
| exchange relation | none | four gluons (or none, with 16 supercharges and Theorem Y) |
| growth condition (G) of the paper | needed at every n | X4 at four particles only |

- Theorem AB's rate at n ≥ 5 is now a consequence, by the Remark in TWIST.md.
- *C is still the exchange relation of two gluons on tower strings in another form.* That equivalence is not removed. What is new is that nothing of this kind has to be assumed above four particles.
- C is asked for all states of 𝒯, which are infinitely many. Reducing it to finitely many states does not work this way: with C for X = gluon only, W_5 for five gluons vanishes, but in W_5(1; X, g, g, g) the unknown residues sit in the two channels {4,5} and {5,6}, which cross.
- "Causality along the string" is the reading of C in EXCHANGE.md, not part of the proof.

## Checks

`lift.py`, five-point disk integrals, legs 2 and 3 boosted with p_1 fixed, s_23 = 4.3.
- String: the sum over slots vanishes (relative size 10⁻⁴ to 10⁻¹⁵, limited by the series for the integrals). All four slots fall in all five directions tried. Fitted powers between |z| = 8.82 and 17.82 are −3.4 to −6.4, except −1.05 for one slot on the positive axis, where the amplitude changes sign nearby. These are not asymptotic powers, and the code loses digits beyond this range on the positive axis.
- Control: a satellite (all planar exponents raised by 2) falls as well, but its sum is of the size of the terms. So it must have poles, that is, it fails at lower n, as the proof says.

- The first referee's scripts test six points (all five slots fall, |z| up to 320) and the half-plane with the poles at five points (`../independent/attack111/`).

- `falloff.py`: five-point integrals of Lemma L that are finite sums of Beta functions. I |z|^Λ tends to the predicted coefficient at arg z = 0, 90, 150 and 170 degrees, also with α₁₂ = −2.4, where the integral is defined by continuation. For leg 1 next to the pair the fitted powers agree with min(Λ, Λ₁). Between the poles log|I|/|z| stays bounded.

## Weak points

- R is assumed for every n. The numbers are for scalar integrals; for massive legs with spin they enter Lemma L only through integer shifts of the exponents and powers of z.
- The momentum varieties (fixed masses, momentum conservation, D = 10) are taken to be irreducible. This is not proved here.
- Theorems V and F are used as they stand (reviewed in their own files), F with the addition in step 0.
- Tree level, D = 10 for the irreducibility used in Theorem V.

## Earlier work

| Source | Overlap |
|---|---|
| [1002.5029](https://arxiv.org/abs/1002.5029) | the string's three-point couplings and recursion give all trees "at least in principle"; large shifts of two legs of string trees |
| [1002.4674](https://arxiv.org/abs/1002.4674), [1905.10879](https://arxiv.org/abs/1905.10879) | large shifts of string trees; continuation of the integrals. Lemma L is largely standard; its exact form was not found |
| [1402.6356](https://arxiv.org/abs/1402.6356) | relations as an axiom; hopes for "the elimination of the requirement of imposing monodromy relations" |
| [1110.4462](https://arxiv.org/abs/1110.4462), section 4.1 | field theory: the sum over insertions has smaller sums as residues and vanishes at large z; there leg 1 is shifted, here it is at rest |
| [1004.3417](https://arxiv.org/abs/1004.3417) | field theory: BCJ relations by induction |
| [2610.27084](https://arxiv.org/abs/2610.27084) | the four-gluon case |

No paper with the statement for all n from this input was found; the search was limited.
