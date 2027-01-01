# The exchange rule for tower strings from four-particle trees

Continues [FORCE.md](FORCE.md) (Theorem K) and [TWOLEGS.md](TWOLEGS.md) (X1 to X4). Checks: `python -X utf8 exchange.py` (ten seconds). By hand. One hostile review (`independent/attack68`), no fatal error, repairs included below. D = 10.

**Best version (Theorems V and Y).** The exchange relations of all tower strings follow from those of four gluons plus one causality condition on the string: a signal that runs along it from one edge to the other does not beat light running along it (Theorem V). With 16 supercharges and level spacing tied to the same scale, the four-gluon relations follow too (Theorem Y, a corollary of [2610.27084](https://arxiv.org/abs/2610.27084)). The rest of this summary describes the older Theorem T, which needs more. A hostile review (`independent/attack71`) found no fatal error in the proofs; its repairs are included.

**The older version.** Theorem K assumed the exchange relations X1 for every pair of strings of the gluon tower. Here X1 follows from the exchange relation of *four gluons only*, positive norms, integer level spacing, and growth conditions on the four-particle trees. X1 has two parts, one for two gluons on the *same* edge and one that relates the *two edges* of a string. Each is, given the rest, equivalent to one of these growth conditions (W below) for the trees it concerns. So an identity has been traded for an inequality, not derived from nothing. The gain is that one kind of inequality and four gluons replace both identities, including the opposite coupling at the two edges. An explicit function shows that W does not follow from the other growth conditions when one pair of strings is looked at alone. Six gluons prove W for the strings that two gluons can make, but no fixed number of gluons reaches the whole tower (Proposition U).

## Setting and hypotheses

𝒯 is the set of strings reached from the gluon by repeated scattering off gluons; X, X' are in 𝒯. All momenta incoming, a = 2α'k₁·p_X, b = 2α'k₁·k₂, c = 2α'k₂·p_X. Then a + b + c = δ = α'(M_X² − M_X'²). The three orderings and their channels are

| tree | poles in | no poles in |
|---|---|---|
| F₁₂ = A(X,1,2,X') | a, b | c |
| F₂₁ = A(X,2,1,X') | c, b | a |
| G = A(1,X,2,X') | a, c | b |

Growth conditions are for the trees at fixed polarisation tensors that depend polynomially on the momenta, outside small discs around the poles.

- **Q1.** The four-gluon trees obey the exchange relation (Theorem 39 at n = 4).
- **Q2.** X2 and X3 of TWOLEGS.md: simple planar poles, the gluon with its Yang-Mills vertex as the only massless pole of two gluons, factorisation on states of positive norm, finitely many per level, Poincaré and gauge invariance.
- **Q3.** α'M² is an integer for every string of 𝒯. (For states that couple to two gluons this follows from Q1.)
- **X4.** As before, at fixed b.
- **P.** At a fixed value of any channel with poles, each tree is bounded by a power of the other variable. The power may depend on everything held fixed.
- **W.** At a fixed value of the channel *without* poles, each tree times sin(π × one of the other two variables) is bounded by a power.

In words, W says that in the channel where nothing can be exchanged the amplitude falls like e^{−π|Im|}, up to powers. All open-string trees obey P and W: the integrands are z^{a−1}(1−z)^{b−1} times Laurent polynomials in z and 1 − z.

**Theorem T.** *Under Q1, Q2, Q3, X4, P and W the trees of all X, X' in 𝒯 obey X1:*

sin(πa) F₁₂ + sin(π(a+b)) F₂₁ = 0, *and the emission from the other edge is the same emission up to the sign −(−1)^m.*

*So in Theorem K the exchange rule for the tower strings can be replaced by Q1, Q3, P and W.*

## Proof

**1. Twist of two gluons.** Let |12⟩ and |21⟩ be the states made by two gluons at level n in the two orders. The norm of |12⟩ + (−1)ⁿ|21⟩ is a sum of residues of four-gluon trees, and Q1 makes it zero. Norms are positive, so

|21⟩ = −(−1)ⁿ|12⟩

as vectors. (At n = 0 this is the antisymmetry of the Yang-Mills vertex. For n ≥ 1 real momenta exist, and polynomial residues extend it to complex ones.) So for *every* X, X' the residues of F₁₂ and F₂₁ at b = −n differ by the factor −(−1)ⁿ.

**2. Same edge.** Let H = sin(πa) F₁₂ + sin(π(a+b)) F₂₁.
- *H is entire.* The poles in a and c cancel against the sines, by Q3. At b = −n, sin(π(a+b)) = (−1)ⁿ sin(πa), so step 1 cancels the poles in b.
- *H is a polynomial.* At fixed a, the first term is bounded by a power (P) and so is the second (W). At fixed c the roles are exchanged. Inside the discs the maximum principle gives the same bound. So H is a polynomial in c at each fixed a and in a at each fixed c. An entire function with this property is a polynomial in both (a standard lemma: on uncountably many lines the degree is the same, and interpolation does the rest).
- *H = 0.* Fix a real b > 1 and let a → +∞ along the real axis, avoiding the discs. There both sines are bounded and both trees go to zero by X4. A polynomial that goes to zero is zero. ∎ (first relation)

With this, steps 1 to 5 of Theorem F apply to emission from one edge. They do not use the other edge. So the space 𝒯₀ generated from the gluon by one edge alone is one copy of the sector v, with the emission operators V of the superstring. That 𝒯 = 𝒯₀ follows in step 4.

**3. The two edges commute up to a polynomial.** Let V' be emission from the other edge. Put b = 0 in G. It has no pole there. The poles of G in a and in c then lie at the same points a = −m, and channels a and c cross, so there are no double poles. The function sin(πa) G is entire in a and bounded by a power (W), hence a polynomial. Its value at a = −m is, up to the sign (−1)^m, the difference of the products V_m V'_n and V'_n V_m. So with

Ṽ_m = −(−1)^m V'_m, m + n = M fixed: **[V_m, Ṽ_n] is a polynomial in m** (each matrix element).

This holds for gluons with k₁·k₂ = 0. In the frame of TWOLEGS.md, k = m N(v), take v and w null with v·w = 0, momentum of X without transverse part, and expand to first order in v and in w. The other momenta of X follow by Lorentz transformations.

**4. The two edges agree.** Let D_m = V_m − Ṽ_m for one label (e, v), v null.
- On a gluon, D_m|g⟩ = 0 for all m. This is step 1.
- *Claim: if D_m Y = 0 for all m, then D_m V_n(f, w) Y = 0 for all m, n and all null w with v·w = 0.* The first relation makes [V_m, V_n] a polynomial in m at fixed M, and step 3 does the same for Ṽ. So [D_m, V_{M−m}]Y is a polynomial in m. When m has the sign for which V_{M−m} lowers the level, and |m| is large, V_{M−m}Y = 0. With D_m Y = 0 the bracket then vanishes for infinitely many m, so for all m. Hence D_m V_n Y = V_n D_m Y = 0.
- *This reaches all of 𝒯.* The labels f ∧ w with f arbitrary and w ⊥ v span all 28 rotations of so(8), so these V_n generate the oscillators A_n and all currents J_n. By Theorem F they act irreducibly on 𝒯₀. So D_m = 0 on 𝒯₀. Then the other edge maps 𝒯₀ to itself too, and 𝒯 = 𝒯₀. Only here is it known that 𝒯 is one copy of the sector v.
- The labels e⊗v with v null span all 64 labels, and null rotations generate the rest of the dependence on v. So V' = −(−1)^m V for every gluon.

The residues of G are now those of the superstring. The difference of the two functions has no poles. At fixed b, W holds for both, so sin(πa) times the difference is bounded by a power. The difference therefore goes to zero in imaginary directions and is bounded by a power elsewhere, so it is zero. This is the second relation of X1. ∎

## A shorter route: one condition, and it is a crossing time

Theorem T uses more than it needs. Here Q3, P, the growth of F₁₂ and F₂₁ in their channel without poles, and Theorem F are all dropped. What stays is one condition on the ordering in which the two gluons sit on *opposite* edges of the string.

- **C (crossing time).** For X in 𝒯 and any X', at each fixed b > 1 the trees G = A(1,X,2,X') and Ḡ = A(2,X,1,X'), times e^{π|Im a|}, are bounded by a power of a outside small discs around the poles. (Polarisation tensors that depend on the momenta can raise the powers in X4 by some p. Then read b > 1 + p; the results continue to all b.)

*Meaning.* With s = −(k₁ + p_X)² we have a = α'M_X² − α's. So C says that at fixed spacelike momentum transfer G behaves like e^{iπα's} times a power in the upper half plane of s. A factor e^{iδ(s)} means a time delay dδ/dE, in the rest frame of the pair, and here dδ/dE = 2πα'E. In that frame a free open string of energy E and tension 1/(2πα') has X⁰ = 2α'Eτ and 0 ≤ σ ≤ π, so light along the string needs exactly Δτ = π, that is 2πα'E, from one end to the other. This holds for every state of the string. **So C is the statement that a signal along the string does not reach the other edge before light running along the string.** This is causality on the worldsheet, and it is stronger than causality in spacetime: for a rotating rod, light going straight through space meets the other edge after 0.47 of that time (`independent/attack71/rod.py`). (The lower half plane follows by crossing 1 ↔ 2 or reflection. The translation from times to a bound in s is clean only for b = 0 and massive X at rest: there a is −2α'M_X times the gluon energy ω, and e^{iωT} with the fixed time T = 2πα'M_X is the usual bound for a response that starts after T, the crossing time of X itself. In general it is an interpretation, not part of the proof. For four massless strings the delay of this ordering is in [1504.05537](https://arxiv.org/abs/1504.05537): at least 4πα' times the energy of one particle in the centre-of-mass frame, which is 2πα' times the total energy, as here.)

**Theorem V.** *Under Q1, Q2, X4 and C the trees of all X, X' in 𝒯 obey X1, and α'M² is an integer on 𝒯.*

*Proof.* Write s_x = sin(πx), and (X1|Y), (1X|Y) for the coupling of a gluon to X at one edge or the other. Call X *good* if (1X|Y) = −(−1)^m (X1|Y) for every gluon 1 and every Y, m = α'(M_Y² − M_X²), and all these m are integers. The other two orderings are F'₁₂ = A(X',1,2,X), with poles in b and c, and F'₂₁ = A(X',2,1,X), with poles in a and b. In F₁₂ and G the poles in a have residues (X1|Y)(Y|2X') and (1X|Y)(Y|2X').

1. *The gluon is good.* This is step 1 above for X = g, with Q1 giving integer m.

2. *If X is good, then for every X'*

 F₁₂ = −(s_c/s_{a+c}) G, F₂₁ = −(s_a/s_{a+c}) Ḡ, F'₁₂ = −(s_a/s_{a+c}) G, F'₂₁ = −(s_c/s_{a+c}) Ḡ.

 Take h = s_c G + s_{a+c} F₁₂ at fixed generic b > 1. There s_{a+c} is a constant. The poles in c cancel against s_c. At a = −m, s_c = (−1)^m s_{a+c}, and the residues cancel because X is good. So h is entire in a. By C and X4 it is bounded by a power, so it is a polynomial. For a → +∞ between the poles both trees go to zero by X4. So h = 0 for b > 1, and everywhere by continuation in b. The other three are the same argument. (δ need not be an integer here.)

3. *Neighbours of neighbours have integer masses.* Let X be good, Y a neighbour of X, X' a neighbour of Y. Suppose δ is not an integer. Poles in b are at b = −n, two-gluon states, by Q1. There s_{a+c} = sin π(δ + n) ≠ 0, and G has no poles in b. So by step 2 F₁₂ has no poles in b. Its only poles are at a = −m, with m bounded below. At c = −m, step 2 gives

 Res G ∝ s_{a−m} F₁₂(a, b = δ + m − a).

 The left side is a polynomial on the variety of allowed momenta and polarisations at c = −m, because finitely many spins contribute. The right side is zero at every large positive integer a, because F₁₂ is finite there. The variety is irreducible in D = 10, so the residue is zero: (X2|Y)(X'1|Y) = 0 for all kinematics. The same with F'₂₁ and Ḡ gives (2X|Y)(1X'|Y) = 0, and X is good, so (X2|Y)(1X'|Y) = 0. For fixed X' and 1, the states (X2|Y) at the level of Y, over all directions and polarisations, span the neighbours of X there. So Y does not couple to X' at either edge, a contradiction.

4. *Neighbours are good.* Now δ is an integer. Twist of two gluons (step 1 above) relates the residues of F₁₂ and F₂₁ at b = −n by −(−1)ⁿ. With step 2 this gives K = Ḡ − (−1)^δ G = 0 at every b = −n. So

 E = s_c K/s_{a+c} = (−1)^δ F₁₂ − F'₂₁

 has no poles in b, only poles in a with m bounded below. As in step 3, Res K at c = −m is s_{a−m} E up to a constant, a polynomial in a with infinitely many zeros. So K has no poles in c. Written out with X good, this is

 (X2|Y) [(X'1|Y) + (−1)^{δ+m} (1X'|Y)] = 0.

 As in step 3 the first factor spans the neighbours of X, and δ + m = α'(M_Y² − M_X'²). So Y is good.

5. *Induction* from the gluon reaches all of 𝒯. Now X' is good too, and step 2 with X and X' exchanged gives F₁₂ = −(−1)^δ (s_c/s_{a+c}) Ḡ. Hence Ḡ = (−1)^δ G everywhere. The relations of step 2 with integer δ are X1 for both edges. ∎

**Corollary.** *In Theorem K the exchange rule for the tower strings can be replaced by Q1 and C.* So four-gluon exchange, tree-level factorisation, Regge growth and causality on the string give all gluon-tower trees of Theorem K, and with I1 to I3 the graviton and κ² ≥ g⁴/(2¹¹π⁷α'²).

**The rate matters, and is saturated.** Suppose G fell like e^{−(π+ε)|Im a|}. By step 2 F₁₂ = −(s_c/s_{a+c}) G would fall like e^{−ε|Im a|} at fixed b. But F₁₂ is analytic and bounded by a power in a right half plane, and such a function cannot fall exponentially along both imaginary directions unless it is zero (Carlson). So the rate cannot be larger than that of the light-crossing time. If C is dropped, the counterexample of the next section obeys everything else for a single pair. The part it adds to G is −∫₀^∞ dz z^{a−1}(1+z)^b w(−z), and w(−z) is singular (though flat) at z = 1, on the path itself. It decays more slowly than any exponential: signals cross with no delay. Numerically, at b = 1.2, its rate falls below .03π by Im a = 64, against π for the string.

**What this does and does not achieve.**
- C is still an assumption, and given the rest it is equivalent to X1. No identity has come from nothing.
- The input is smaller than in Theorem T: one ordering, one fixed channel, no mass spacing for strings outside four-gluon scattering, no operator algebra.
- C refers to a string that extends in space, with tension fixed by the slope α' seen in four-gluon scattering. A theory of point particles has no reason to obey it. So C puts in "the tower is made of strings" as a causality statement. It does not derive it.
- Q1 does not follow from C. The satellites Γ(a+i)Γ(c+i)/Γ(a+c+j) all decay with rate π, but only i + j = 1 passes the exchange relation.

## Four gluons too: the exchange relation from the crossing time

Q1 can be replaced as well, for gluons with 16 supercharges.

- **S.** The four-gluon tree is t₈F⁴ M(a,b), with one symmetric function M for all orderings (maximal supersymmetry). Its only massless pole is the gluon, so M − 1/(ab) is regular at a = b = 0 and Res_{b=0} M = 1/a.
- **N.** Strings that couple to two gluons have integer α'M².
- **C₀.** C holds for four gluons also at b = 0.

**Theorem Y.** *S, N, C₀, X4 and positive norms imply Q1.* *So with C the whole tower 𝒯 obeys X1 without an exchange relation as an assumption.* (C is equivalent to X1 given the rest, and N ties the level spacing to the decay rate in C₀, which is part of what the exchange relation says.)

The theorem is a corollary of Wan, Wang and Zhou, [2610.27084](https://arxiv.org/abs/2610.27084), section 4: with N their bound (below) is saturated, and saturation gives the exchange relation. A direct proof:

*Proof.* Let a = −m be a massive level. Define ρ_m = −Res M(a,b) at b = 0, and σ_m = −Res M(a,c) at a + c = 0. Up to the common factor m² from t₈F⁴ these are the norm of the level-m state |g1⟩ and its overlap with |1g⟩. So **ρ_m ≥ |σ_m|**.

1. *Opposite edges.* G(a) = M(a,−a) is even, with G = −1/a² + O(1) at a = 0 and simple poles at the other integers. By C₀, a sin(πa) G(a) is a polynomial. At b = −ε, M decays by X4, so M − 1/(ab) = −Σ ρ_m(b)/(a + m), with ρ_m(b) ≥ ρ_m (Gegenbauer polynomials are at least 1 above 1). At a = 0 this is finite, so Σ ρ_m/m converges and the limit ε → 0 may be taken term by term. The polynomial is even and at a = m has size πm|σ_m| ≤ πm ρ_m, so Σ|P(m)|/m² is finite. So it is a constant, and

 G(a) = −π/(a sin πa), σ_m = −(−1)^m/m, G = −1/a² − π²/6 + ...

2. *Same edge.* The function μ(a) = lim_{b→0} [M(a,b) − 1/(ab)] is −Σ ρ_m/(a + m), as just shown.

3. *Compare at the origin.* M − 1/(ab) is regular there, so both limits give the same number: Σ ρ_m/m = π²/6 = Σ 1/m². But ρ_m ≥ |σ_m| = 1/m. **Hence ρ_m = 1/m for every m.**

4. The norm of |1g⟩ + (−1)^m |g1⟩ is proportional to ρ_m + (−1)^m σ_m = 0. This is step 1 of Theorem T, so the gluon is good. Steps 2 to 5 of Theorem V use Q1 only through this and through N. ∎

For X = X' = g step 2 of Theorem V then gives the relation of the superstring four-gluon tree, and with X4 and the gluon pole M = Γ(a)Γ(b)/Γ(1+a+b).

*Why satellites fail.* Γ(a+1)Γ(b+1)/Γ(a+b+2) obeys C₀, has polynomial residues and the right Regge growth, and violates the exchange relation. It has ρ_m = 0 for m ≥ 2 but σ_m ≠ 0, so it needs negative norms. Combinations with σ = 0 for all m have Σρ_m/m = 0.

**Without N there is a bound. It is known:** Wan, Wang and Zhou, [2610.27084](https://arxiv.org/abs/2610.27084) (October 2026), prove it under the same condition ("forward ultrasoftness": e^{iπα's}A(s,−s−t) → 0 near t = 0), with the exchange relation at saturation. The proof below was found independently and is another route. *Let the delay of four gluons at b = 0 be at least that of C₀ (G falls at least like e^{−π|Im a|}), with any masses λ > 0. Then the coefficient of the first correction to Yang-Mills theory obeys*

**−(M − 1/(ab)) at a = b = 0 ≥ π²/6,** *with equality only for the string's M at all levels: λ integer, parity −(−1)^λ.*

*Proof.* Put S(t) = Σ σ_λ e^{−λt} and R(t) = Σ ρ_λ e^{−λt}, so |S(t + iθ)| ≤ R(t). The Fourier transform of G(iy) is −|t|/2 − S(|t|). By the decay it continues to an even function g(t), analytic for |Im t| < π. So S = −t/2 − g(t), and g is real on the imaginary axis. Move the contour of ∫₀^∞ S dt to Im t = π. The vertical piece has real part ∫₀^π θ/2 dθ = π²/4, so ∫₀^∞ S ≥ π²/4 − ∫₀^∞ R. The number in the claim is ∫R = Σρ/λ = 2Σσ/λ = 2∫S. So (3/2)∫R ≥ π²/4. Equality needs σ_λ e^{−iπλ} = −ρ_λ for all λ. ∎

In words, with 16 supercharges and at tree level: if gluons need the time 2πα'E to cross from one edge to the other, the F⁴ interaction is at least as strong as in string theory with slope α'. A related bound for the falloff at fixed angle is in [2612.00152](https://arxiv.org/abs/2612.00152).

*What is left as ours.* With N saturation is automatic (steps 1 to 3), a short addition to their result. The step from four gluons to all strings of the tower (Theorem V), and the reading as a crossing time, were not found there; the referee read section 4 of that paper in the original and agrees.

*Limits.* C₀ and N are assumptions. S uses supersymmetry; the earlier derivations of Q1 (Theorem 39) did not need C₀. The amplitude itself is of course known, and other routes to it exist ([2310.10710](https://arxiv.org/abs/2310.10710) uses the exchange relation as input).

## Strings that gluons cannot make

So far X, X' were strings of the gluon tower. For all others (fermions, o strings, strings between different branes) X1 or a counting rule was assumed, because step 4 of Theorem T starts from the gluon. Here is another start.

A *family* 𝓕 is the set of strings reached from one open string by emitting and absorbing gluons at both edges. Each edge carries a colour index of some gauge factor; if an edge meets no gluons, only the other one is considered.

- **Q3'.** Within a family α'M² is spaced by integers. (The masses themselves are free.)

**Theorem CC.** *Let D = 10, with ordered planar trees, one colour index per edge and one common α'. Let the gluons obey Q1 and Q2, and let a family 𝓕 obey Q2 (without the clause on its own spin content), Q3', X4 for all orderings, P and W for F₁₂ and F₂₁, and W for G at b = 0 only. Then its trees with two gluons obey X1, the two edges are related by −(−1)^m, and 𝓕 is a sum of copies of o, v, s or c; an irreducible family is one copy.* (If one edge meets no gluons, only the statements for the other edge remain.)

*Proof.*
1. *Same edge.* Step 1 of Theorem T uses only four gluons and holds for any X, X'. Step 2 uses that, Q3', P, W and X4 (for b > 1 + p, if polarisation tensors raise the powers by p). So emission from one edge obeys the first relation of X1. Steps 1 to 5 of Theorem F use only this. So for each edge alone 𝓕 is a sum of copies of o, v, s, c. For collinear gluons in transverse directions i, j the emission operators are oscillators, [A_m^i, A_n^j] = mδ^{ij}δ_{m+n}, and likewise Ã for the other edge (with the sign −(−1)^m taken out). *Charge.* If q is the charge matrix of an edge on degenerate strings, two emissions give q² and the merged gluon gives q. So q² = q: a string is neutral at an edge or has the gluons' own charge.
2. *Two edges on the lightest state.* Let X₀, X₀' be lightest strings of 𝓕. For m > 0, A_m and Ã_m lower the mass, so both kill them, and ‖A_{−m}^iX₀‖² = ‖Ã_{−m}^iX₀‖² = m. By step 3 of Theorem T, p(m) = ⟨X₀'|[A_m^i, Ã_{−m}^j]|X₀⟩ is a polynomial in m. By Cauchy-Schwarz |p(m)| ≤ |m| for both signs. So p(m) = α^{ij}m, with α^{ij} a matrix on the lightest states.
3. *α^{ij} = δ^{ij}.* At b = 0 the sum over levels in G is −απa/sin(πa), so −α is the contact term of two soft gluons on opposite edges. By the low-energy theorem of Compton scattering this term does not depend on the spin of X₀. For a scalar, with charges fixed by step 1,
 G = (ε₁·p)(ε₂·p')/(k₁·p) + (ε₂·p)(ε₁·p')/(k₂·p) + x ε₁·ε₂ + O(k),
 and the shift ε₁ → k₁ changes this by (x − 1) k₁·ε₂. So x = 1, which in the normalisation of step 2 is α = 1.
4. *The lightest string.* ‖(A_{−m} − Ã_{−m})X₀‖² = m + m − 2m = 0. For m > 0 every single gluon is, after a gauge shift, of the form A_{−m} in the frame of its momentum and that of X₀. So the two edges emit the same state from X₀, up to −(−1)^m, for every gluon that changes the level.
5. *The whole family.* Take X₀ in one copy. The claim in step 4 of Theorem T carries D_m = 0 from X₀ to everything that one edge makes from it. This set is irreducible under Theorem F, and the other edge maps it into itself.
6. *Strings of equal mass.* Couplings with m = 0 and k ≠ 0 are not covered by steps 4 and 5. So the difference Δ of G and the string function may still have poles, at most two in a and two in c. At fixed b it is then a rational function of a. By X4 it falls faster than a⁻⁴ for large b, so it is zero there, and everywhere by continuation in b. This gives the second relation, and the equal-mass couplings at the two edges agree as well. ∎

(Step 6 also closes the same hole in step 4 of Theorem T.)

*What this changes.* For strings outside the tower X1 or a counting rule (R_X) was assumed. The relation between the two edges is now derived, from one growth condition at b = 0, positivity and gauge invariance. The same-edge relation is replaced by W, which is equivalent to it given the rest, so there it is a reformulation. Q3' contains the statement that all strings share the gluons' α' and level spacing.

*Review.* One hostile review (`independent/attack75`): no fatal error; the scalar formula, step 6 and the reduction to b = 0 are its contributions. Rating 3 to 3.5. Related work on external fermions: [doi:10.1103/sss7-ns32](https://journals.aps.org/prd/accepted/10.1103/sss7-ns32), which assumes equal boson and fermion spectra (seen as a summary only).

## How much of this is a derivation

**W is equivalent to the first relation, given the rest.** If X1 holds, sin(πc) F₂₁ = ± sin(πa) F₁₂, and P bounds the right side at fixed a. So P and X1 imply W for F₂₁. In the same way sin(πc) G = ± sin(πb) F₁₂, and P at fixed b gives W for G, so the second relation is equivalent to W for G. The theorem therefore says: *the exchange rule is the statement that in the channel without poles the trees fall at least as fast as e^{−π|Im|}, up to powers.* The rate π is part of the input. "No power-law scattering there" is much weaker and not enough: the example below falls exponentially and still violates X1. One inequality is weaker in form than an identity in two variables. In content it is the same.

**W cannot be dropped for a single pair.** Not even X4, which is strong, implies it. Add to the superstring function Γ(a)Γ(b)/Γ(1+a+b) the term

∫₀¹ dz z^{a−1}(1−z)^b w(z), w = Σ_k m_k exp(−k(u^{1/4} + u^{−1/4})), u = (x+4)/(x+2), x = (1−z)²/z,

k = 1, 2, 3, with weights m_k chosen so that w = 0 at z = 0 and z = 1, and add to F₂₁ the mirror image. Then:
- w is analytic for |z| < 1 and near z = 1, and w(z) = w(1/z). So the poles are at the right places, the residues are polynomials, the twist of step 1 holds, and the poles at a = 0 and b = 0 are unchanged.
- w is singular only on the arc of |z| = 1 from i through −1 to −i. At the ends of the arc and at −1 it is infinitely flat, so it is smooth on the circle from inside. Write the integral over (0,1) as (e^{2πia} − 1)^{−1} times one around the circle and integrate by parts. Away from z = 1 this gives a decay faster than any power of a, also between the poles, and the end z = 1 gives |a|^{−b−3}. So X4 holds.
- The singular points have |1 − z| ≥ √2 > 1, so the same argument around z = 1 gives P.
- But H ≠ 0, and sin(πc) F₂₁ grows exponentially. The integral for F₂₁ can be turned only until it meets the singularity at z = i, where arg(1 − z) has moved by 3π/4 instead of π. So the rate is π/4, up to slower factors (the referee finds local rates .25π to .24π for Im b from 18 to 36).

This is a function, not a theory: positivity, also for other external states, has not been examined. (A first example, with poles of w on the circle, was wrong: its residues do not decay, so it fails X4.)

**Can more gluons replace W?** Only step by step, see the next section.

**Not derived:** Q3 for strings that do not couple to two gluons; integer spacing Q3' for strings outside 𝒯 (Theorem CC treats the rest).

| part of X1 | before | now |
|---|---|---|
| level spacing | from X1 | assumed (Q3) for strings that do not couple to two gluons |
| twist of two gluons on any X, X' | from X1 | derived from four gluons |
| relation on one edge | assumed for all pairs | equivalent to the growth condition W |
| relation between the edges, opposite coupling | assumed for all pairs | equivalent to W for G; follows from four gluons and W |

## With six gluons: W for the first strings, and why the ladder does not close

Let S_k be the set of strings that couple to k gluons (S₁ is the gluon, S₂ the strings seen in four-gluon scattering).

**Proposition U.** *Suppose the trees of 2k+2 gluons obey the exchange relations (Theorem 39 at n = 2k+2) and factorise on positive norms. Then X1, and with P also W, holds for the four-particle trees A(X,1,2,X') with*
- *X in S_{k−1} and X' any string of 𝒯 (for k ≥ 2; both sides vanish unless X' is in S_{k+1}),*
- *X and X' both in S_k.*

*For six gluons (k = 2): all trees of three gluons and one arbitrary string, and all trees of two gluons and two strings of S₂.*

*Proof.* Second case: X and X' are poles of the (2k+2)-gluon tree, with k gluons on each side. Its residue is Theorem H, Part 1. First case: let H_{X'} be the left side of X1 for X in S_{k−1}. At fixed momenta the numbers H_{X'}, for all X' of one mass, form a vector Φ. It is a combination of states made by the k−1 gluons in X and the gluons 1 and 2. Its norm is a residue of a tree of 2(k+1) gluons, with the exchange combination applied on one side, so it is zero. Norms are positive, so Φ = 0, also for strings X' that couple to k+1 gluons only. The relation between the edges follows in the same way. P and X1 give W. ∎

The gain over reading off residues is small: X' is arbitrary, but only next to an X of S_{k−1}.

**No fixed number of gluons reaches the whole tower.** Take the superstring's own trees. At level N the state made by k gluons is a sum over the O(N^{k−1}) monomials in the positions of the gluons. Each term is a number depending on the sub-energies, times a polynomial of degree O(N) in the momenta and linear in each polarisation. For fixed k such polynomials span a space whose dimension is a power of N, so the number of strings in S_k at level N grows like a power of N. The number of strings grows like e^{c√N}. Hence for every k all high levels contain strings outside S_k, and 2k+2 gluons give no equation for two of them. For k = 2:

| level | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| bosonic strings | 8 | 128 | 1152 | 7680 | 42112 | 200448 | 855552 |
| made by two gluons, at most | 130 | 1769 | 8932 | 31824 | 92412 | 233145 | 529738 |

So S₂ is incomplete from level 6 on at the latest. The bound is crude (counted numbers are in the superstring test below). In fact it is incomplete from level 2 on: that level contains the 126-dimensional four-form of SO(9), and two gluons (two polarisations and one direction) make tensors with at most three antisymmetric indices.

**Could the rule climb by itself?** Step 4 above climbs because the two edges are already known to be local with respect to each other on every string. For the same edge that locality is the statement to be proved. A model with one oscillator shows that norms alone do not help: let A† |n⟩ = √λ_{n+1} |n+1⟩ with λ_n = n for n ≤ k and any positive λ_{k+1}. All norms are positive and [A, A†] = 1 on the first k states, but not on the next. This model has no planar poles or crossing, so it blocks only the simplest argument. Locality of three emissions on an arbitrary string would be enough, but that is a condition on five-particle trees with two arbitrary strings, which is no weaker.

So with W assumed for all pairs, four gluons are enough. Without W, the relations are needed for all numbers of gluons, which is the setting of Theorem 43 again.

**A possible shortcut for gravity: a toy model gives no support.** In Theorem I every pair of strings adds positively, so a lower bound on κ² needs only *enough* pairs, not all of them. Six gluons fix all pairs with X, Y in S₂, and all pairs (gluon, any). If these alone made the sum rule diverge at P² = 0, six gluons would force gravity and W would not be needed.

*The test* (`shortcut.py`). Critical bosonic string, two parallel sheets with d flat directions at squared distance M2, α' = 1. The lightest string of each sheet replaces the gluon. The cut strings X, Y stretch between the sheets, mass² = level − 1 + M2, with M2 > 1 so that no tachyon is exchanged. "every" sums over all X, Y with an oscillator trace. "two" keeps X and Y that two lightest strings can make, "six" adds the pairs (lightest, any). The table gives Im A/S² at P = 0.

| d, M2 | S | every | two | six | share two | share six |
|---|---|---|---|---|---|---|
| 25, 2 | 9 | 2.6445e-8 | 2.6445e-8 | 2.6445e-8 | 1.000 | 1.000 |
| 25, 2 | 14 | 3.2138e-7 | 3.1938e-7 | 3.2136e-7 | 0.994 | 1.000 |
| 25, 2 | 20 | 1.2932e-6 | 1.1936e-6 | 1.2539e-6 | 0.923 | 0.970 |
| 25, 2 | 28 | 3.6589e-6 | 2.7050e-6 | 2.9652e-6 | 0.739 | 0.810 |
| 25, 2 | 38 | 8.0382e-6 | 3.9432e-6 | 4.4281e-6 | 0.490 | 0.551 |
| 25, 2 | 50 | 1.4813e-5 | 4.0903e-6 | 4.6858e-6 | 0.276 | 0.316 |
| 25, 2 | 62 | 2.2718e-5 | 3.5637e-6 | – | 0.157 | – |
| 25, 1.2 | 9 | 3.7678e-5 | 3.7642e-5 | 3.7678e-5 | 0.999 | 1.000 |
| 25, 1.2 | 14 | 1.0201e-4 | 9.8696e-5 | 1.0156e-4 | 0.968 | 0.996 |
| 25, 1.2 | 20 | 1.9633e-4 | 1.7044e-4 | 1.8425e-4 | 0.868 | 0.938 |
| 25, 1.2 | 28 | 3.3263e-4 | 2.3089e-4 | 2.5945e-4 | 0.694 | 0.780 |
| 10, 2 | 9 | 2.0898e-7 | 2.0869e-7 | 2.0869e-7 | 0.999 | 0.999 |
| 10, 2 | 14 | 4.0530e-7 | 3.6498e-7 | 3.9457e-7 | 0.900 | 0.974 |
| 10, 2 | 20 | 5.8406e-7 | 4.0514e-7 | 4.8489e-7 | 0.694 | 0.830 |
| 10, 2 | 28 | 7.4889e-7 | 3.4808e-7 | 4.5383e-7 | 0.465 | 0.606 |
| 10, 2 | 38 | 8.8350e-7 | 2.6139e-7 | 3.6902e-7 | 0.296 | 0.418 |
| 10, 2 | 50 | 9.8693e-7 | 1.9064e-7 | 2.9045e-7 | 0.193 | 0.294 |
| 10, 1.2 | 9 | 9.1451e-5 | 8.7481e-5 | 9.0816e-5 | 0.957 | 0.993 |
| 10, 1.2 | 14 | 8.5950e-5 | 7.2932e-5 | 8.1999e-5 | 0.849 | 0.954 |
| 10, 1.2 | 20 | 7.9772e-5 | 5.7879e-5 | 6.9793e-5 | 0.726 | 0.875 |
| 10, 1.2 | 28 | 7.3131e-5 | 4.4053e-5 | 5.6451e-5 | 0.602 | 0.772 |
| 10, 1.2 | 40 | 6.5544e-5 | 3.1655e-5 | 4.3056e-5 | 0.483 | 0.657 |
| 10, 1.2 | 54 | 5.8821e-5 | 2.3317e-5 | – | 0.396 | – |

*Why.* The part of a pair of levels (n, m) that "two" keeps falls steadily with the level (S = 28, M2 = 2; m ≤ n):

| (n, m) | (2, 0) | (4, 0) | (8, 0) | (12, 0) | (16, 0) | (2, 2) | (4, 4) | (5, 5) | (8, 3) |
|---|---|---|---|---|---|---|---|---|---|
| d = 25 | 1.0000 | .892 | .598 | .389 | .286 | 1.0000 | .799 | .718 | .622 |
| d = 10 | 1.0000 | .872 | .579 | .340 | .225 | .989 | .631 | .452 | .387 |

For low pairs this ratio hardly depends on S (at d = 25, (4, 0) is .892, .904, .910 at S = 28, 38, 50). Higher S brings in higher levels, so the share falls. That fits the count above: two light strings make a power-of-N number of strings, out of exponentially many.

*What counts.* The sum rule contains ∫ dS Im A/S³. The part "two" gives a finite result if its Im A/S² falls faster than 1/ln S. A falling share alone is not enough. In the table "two"/S² passes a maximum and then falls: at S ≈ 20 for d = 10, M2 = 2; from the start for d = 10, M2 = 1.2; near S = 50 for d = 25, M2 = 2 (3.94, 4.09, 3.56 ·10⁻⁶ at S = 38, 50, 62); near S = 45 for d = 25, M2 = 1.2 (referee: 2.54, 2.44 ·10⁻⁴ at S = 40, 50). The logarithmic slope of the share steepens with S in every case, while for a fall like a power of ln S it would flatten. So the data point to a finite contribution.

*Limits.*
- Numerical, up to S = 62, in a toy model. The limit S → ∞ is an extrapolation, not a proof.
- All rows lie before the asymptotic regime. Closed-string exchange across the gap gives "every"/S² ~ L^(−(26−d)/2) exp(−2π²M2/L) with L = ln S + const (found by the referee, checked by hand). The exponential is still far below 1 at S = 40. This is why "every"/S² still grows at d = 25. At d = 10 the full sum rule at P = 0 converges in the end as well, so there only the comparison of the columns means something. d = 25 is the closer model.
- At d = 10 strings that vibrate off the sheets are missed already at (1, 1) (.998), because light strings moving in the sheets cannot make them. At d = 25 the first pairs are complete.
- The numbers do not carry over to the superstring: two gluons have 64 polarisation pairs, where the toy has one state per spin, and Theorem I uses P → 0 on coincident branes, without a gap. S_k with k ≥ 3 was not tested either.

So the route from six gluons to gravity finds no support in the toy, and W (or X1) stays an assumption of the gravity result. The same test for the superstring follows below.

*Checks.* The two codes are independent (projection on states of definite spin; trace over all oscillators). They agree to 6 digits on (0,0), (1,0), (2,0), where two light strings make everything. The referee's own codes (explicit oscillator states; random directions instead of harmonics) confirm both columns at S = 28, also for pairs with ratio below 1 such as (3,0), (4,0) and (3,3). Finer angular grids move the sums by 1e-5 at d = 25, S = 28, and by .3% ("every") and .65% ("two") in the worst row, d = 10, M2 = 1.2, S = 40; the shares move by at most .002. A first version in double precision gave "every" 9 to 12% too large at S = 50, M2 = 2, and three times too large at S = 54, M2 = 1.2, from cancellations; the present one uses 300 bits. No source for this question was found in one search; the abstracts of the closest hits ([hep-th/9312117](https://arxiv.org/abs/hep-th/9312117), [hep-th/0311120](https://arxiv.org/abs/hep-th/0311120), [2302.12733](https://arxiv.org/abs/2302.12733)) do not address which open strings are needed for the graviton pole. Author's estimate: 2 to 2.5.

**The same test in the superstring, coincident branes.** By itself this first round gives no verdict; the next section does better. (`twogluons.py`, `gluonloop.py`; numerical, bosonic cut strings X, Y only, α' = 1, P = 0.)

*Strings made by two gluons.* S₂(n) is the span of all V(κ, ε)|gluon⟩ at level n, closed under rotations. Its dimension is a numerical rank, with clear gaps. The referee derived the same numbers from SO(9) representations (counts.py in independent/attack69). That count is an upper bound and the rank a lower bound, so they are settled. Level 3 is special to D = 10: elsewhere one more spin-2 state would appear.

| level | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| all bosonic strings | 8 | 128 | 1152 | 7680 | 42112 | 200448 |
| made by two gluons | 8 | 128 | 1026 | 4672 | 16260 | 46530 |
| part | 1 | 1 | .891 | .608 | .386 | .232 |

At level 2 exactly 126 are missing, the dimension of the four-form above.

*Part of a pair (n, m) kept by "two".*

| S | (2,0) | (2,2) | (3,0) | (3,3) | (4,0) | (4,3) | (5,0) | (5,1) | (5,2) |
|---|---|---|---|---|---|---|---|---|---|
| 9.5 | .990 | .960 | .878 | – | .812 | – | .797 | – | – |
| 12.5 | .996 | .962 | .887 | .799 | .798 | – | .735 | .731 | – |
| 20 | .999 | .983 | .911 | .722 | .842 | .627 | .778 | .693 | .650 |
| 30 | – | – | .923 | .760 | .865 | .669 | .814 | .746 | – |

At high S the part of a fixed pair rises with S: near forward the exchanged string is almost a gluon. But a fixed pair falls relative to S² (compare [2403.07064](https://arxiv.org/abs/2403.07064), which finds that cutting off the level sum loses the Regge limit). The loop lives on levels that rise with S, and there the part kept falls: .878, .798, .748 for (3,0), (4,0), (5,0) at S = 9.5, 12.5, 16.

*Shares of the whole loop.* "covered" is the part of the loop whose pairs were computed. The lower value counts nothing from the other pairs, the upper value counts them fully.

| S | every/S² | covered | share two | share six |
|---|---|---|---|---|
| 9.5 | .04342 | .940 | .869 – .929 | .991 |
| 12.5 | .04313 | .774 | .684 – .910 | .957 – .958 |
| 16 | .04293 | .600 | .505 – .905 | .847 – .928 |
| 20 | .04268 | .378 | .317 – .939 | .662 – .951 |
| 30 | .04222 | .142 | .127 – .985 | .428 – .990 |

"Six" means pairs fixed by residues of six-gluon trees. That six gluons fix nothing else in another way is not shown. The loss begins when a pair with missing strings opens: at S = 2 for "two", at S = 5.8 for "six". Beyond S ≈ 16 the bounds are too wide to tell a fall slower than 1/ln S from a faster one. Extrapolating the ratios to higher levels does not help: fits of different form give a share "two" between .20 and .60 at S = 30 (made before the last correction of the level 4 and 5 bases, which moved the ratios by at most .005). So these data alone neither support nor exclude the shortcut.

*The pairs (gluon, any) alone* are known at every S:

| S | 9.5 | 12.5 | 16 | 20 | 25 | 30 | 40 |
|---|---|---|---|---|---|---|---|
| Im A/S² | .03355 | .02862 | .02444 | .02101 | .01795 | .01571 | .01267 |
| logarithmic slope to the next S | −.58 | −.64 | −.68 | −.71 | −.73 | −.75 | |

A fall like 1/ln S would have slope −.27 at S = 40 and would flatten. The data steepen. If this goes on, these pairs give a finite part of the sum rule, and by this argument six gluons force gravity only if the pairs from S₂ × S₂ already do. A Regge estimate supports it: open-string exchange on both sides gives Im A ~ S, so a slope tending to −1. This is numerical and heuristic, not proved.

*What would decide it.* Levels of order S, up to about 30, which explicit oscillator states cannot reach. A projection on whole supermultiplets, as in the toy, might, but only in one direction. It includes strings made by two gluinos (1152, 5632, 21120, 63360 at levels 2 to 5), so it gives an upper bound for "two". A finite result would exclude the shortcut, a divergent one would leave it open. A projection on the SO(9) representations of S₂ itself would decide both ways; the next section does this.

*Checks.* A pure-gauge gluon makes nothing (2e-14 at level 3). S₂ is closed: rotating 60 random members adds nothing. A first version stopped after one rotation. That was enough up to level 3 but gave 16215 and 46126 at levels 4 and 5; a leak test found it. In a rotated frame the full trace is unchanged and the part kept is unchanged to 6 digits at levels 2 and 3, while a basis that is not closed drifts (.936 to .928). The two codes for the full loop agree to 7 digits on all shared pairs. The (gluon, any) sum at S = 40 is the same with more nodes. Every pair adds positively, so the bounds in the share table hold up to numerical error. Prior work: [1110.1087](https://arxiv.org/abs/1110.1087) and [1007.5254](https://arxiv.org/abs/1007.5254) factorise the four-gluon amplitude in four dimensions by spin; no ten-dimensional count of S₂ was found in two searches, with only parts of these papers read. Refereed once by a hostile reader (independent/attack69): no fatal or serious error in the numbers; (2,0) in closed form and (3,0) by a covariant method agree with the kept parts to 5 digits; wording repaired. Pairs with both levels ≥ 2, level 5 ratios and the rows S = 20 and 30 were not checked independently. Gluons make no fermionic cut strings; counting those would lower all shares. Author's estimate: 2 to 2.5.

**One vector per level: evidence against the shortcut.** (`reggeon.py`, `kept.py`; numerical plus a heuristic argument, not a proof.)

*The state.* At high energy, fixed momentum transfer T = −q² and nm ≪ S (levels n ≥ m of the pair) a cut string X is gluon 1 after it absorbed the leading open-string Regge exchange. In light-cone gauge along the large momentum the exchange acts as exp(iq·X) with transverse q. Such light-cone forms are standard (the string-brane version is discussed in [1310.1254](https://arxiv.org/abs/1310.1254), [1310.4478](https://arxiv.org/abs/1310.4478)). So at level n the state is v_q, the level-n part of exp(√2 Σ q·a₋ₚ/p) ψⁱ|0⟩, with norm Γ(n+2q²)/(n! Γ(2q²)). The part that two gluons can make is g_n(q²) = |P v_q|²/|v_q|², with P the projection on S₂(n). For larger nm the exchange also moves the string along the beam (a neglected term of order (m+q²)n/S), and v_q is no longer the right state.

*How it is computed.* P v_q is invariant under the SO(7) that fixes q and the light-cone axis, so only O(n²) states matter instead of 10⁵ and more. Their Gram matrix is the residue of the four-gluon tree, and their overlaps with v_q are coefficients of explicit polynomials. This is SO(9) group theory for S₂ itself, not for a larger set. Levels up to 19 (polarisation along q) and 14 (across) were done.

*It predicts the earlier numbers without a fit.* Predicted minus measured kept part, with g_n(q²) g_m(q²) averaged over the q² of the pair:

| S | (3,0) | (4,0) | (5,0) | (4,1) | (5,1) | (4,2) | (3,3) | (4,3) |
|---|---|---|---|---|---|---|---|---|
| 16 | +.001 | −.001 | −.005 | −.013 | −.033 | −.025 | −.048 | −.103 |
| 20 | .000 | .000 | −.002 | −.006 | −.014 | −.007 | −.024 | −.048 |
| 25 | .000 | .000 | −.001 | −.004 | −.007 | −.003 | −.015 | −.028 |

The largest error is −.114, for (3,3) at S = 12.5. For a fixed pair the error vanishes as S grows, but it follows nm/S, and at large S most of the loop has nm of order S or more. There the formula is too low, which is the unsafe direction here.

*Fall with the level* (polarisation average, q² = 1.2 n):

| n | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 14 | 16 | 19 |
|---|---|---|---|---|---|---|---|---|---|---|
| g_n | .817 | .675 | .559 | .469 | .340 | .257 | .199 | .157 | .125 | .090 |

(The last two use the polarisation along q for the change with n.) At fixed q²/n the local power of n rises steadily, for q² = n and polarisation along q from .55 to 1.80. In the bosonic toy an estimate with exact coefficients gives an exponential fall e^(−rn), r = .02, .04, .06 at q²/n = .1, .25, 1, and exact values up to n = 80 agree (independent/attack70; not a proof). At fixed q² the fall is much slower, at q² = .2 like n^(−.06), and may be only a power of ln n. So the answer depends on which q² the loop uses.

*Which q² the loop uses.* Sort the pairs by their lower level m. The partner level n is of order S and q² ≥ nm/S, so q² is of order m. In the loop the median of q²/m is 1.1 to 2.5 for m = 1 to 5 and does not shrink between S = 16 and 30. So, by the formula, each row keeps a fixed part:

| m | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| kept in row m, S = 25 | 1 | 1 | 1 | .819 | .683 | .573 |
| same, S = 20 | 1 | 1 | 1 | .819 | .685 | – |
| S · Im A/S² of row m, S = 16 | .391 | .172 | .096 | .028 | – | – |
| same, S = 25 | .449 | .227 | .161 | .117 | .077 | .030 |

An exact projection of the lower string only (partner n arbitrary) gives .842 against a predicted .822 for (4,3) at S = 20, and .847 against .835 for (3,3).

*When both levels are high.* This is where the loop sits at large S and where v_q fails. For the superstring no exact numbers exist there. The bosonic toy of the first section can be projected exactly (d = 25, mass gap 1.2, `independent/attack70/toy_loop.py`):

| pairs at S = 14, 28, 42 | exact kept part | formula |
|---|---|---|
| (3,3), (6,6), (9,9) | .948, .671, .396 | .911, .538, .258 |
| (4,2), (8,4), (12,6) | .936, .643, .389 | .904, .534, .279 |
| (4,1), (8,2), (12,3) | .922, .650, .425 | .904, .618, .405 |
| all pairs, share "two" | .968, .694, .441 | .965, .677, .419 |

The formula errs by a growing factor, but the exact part falls too, by the last step about like 1/level.

*Conclusion.* All pairs that six gluons fix by residues have their lower string in S₂, the pairs (gluon, any) included. So

Im A_six ≤ Σ_m κ_m Im A_row m, m ≤ S/4,

with κ_m the exact kept part of the lower string in row m. The rows grow like S ln S (S · Im A/S² of each row rises by about .12 per unit of ln S), and their size does not grow with m. So little is needed: if κ_m ≤ C m^(−ε) for some ε > 0, uniformly up to m = S/4, then Im A_six grows at most like S^(2−ε) ln S and ∫ dS Im A/S³ is finite. The κ_m computed with the formula fall with local powers .63 to .98 for m = 3 to 7, and the toy shows a fall in the bulk. **On this evidence six gluons do not force the graviton pole**, and the exchange rule W (or X1) stays needed.

*What is not proved.* (1) The uniform fall of κ_m. For nm of order S it rests on the toy alone, up to S = 42. A classical picture is a warning: there each cut string is a piece of one gluon joined to a piece of the other, so it resembles a two-gluon state, and the loss could be a slow power. (2) The row growth beyond S = 30. (3) At the energies reached the share allowed by the lower string has hardly started to fall: 1.000, .993, .975, .945, .911 at S = 12.5, 16, 20, 25, 30, because levels 0 to 2 are complete. These use g_m, so they are estimates, not strict bounds. The formula's own shares, "six" .954, .884, .799, .703, .623 and "two" .822, .727, .632, .535, .460, probably err low; 13 percent of the loop at S = 25 and 25 percent at S = 30 sits on levels where g is extrapolated. S_k with k ≥ 3 was not tested. The best next test is an exact superstring projection of (6,6) at S = 28.

*Checks.* g_n → 1 at q² → 0 for every n. The states explain the overlaps to 10⁻⁵⁷ or better, which tests every sign and the Gram matrix together. The rank for polarisation along q is 42 at level 5, as the SO(9) content demands. At levels 3 and 4 g_n agrees with the projection in Fock space to 5 digits. More sample points at n = 10 change nothing in 10 digits. Refereed once by a hostile reader (independent/attack70): nothing fatal; three serious faults in the reasoning, repaired above (range of v_q, rows S ln S and not S, κ_m not shown to fall faster than 1/m). The vertex and norm were rederived there. The toy rows at S = 14 and 28 were rerun by the author. Not checked independently: levels 5 and 7 to 19 of the superstring grid. Author's estimate: 2.5.

## Checks (`exchange.py`)

| check | result |
|---|---|
| X1 for a string-type tree with massive legs | 8e-25 |
| sin(πa) G at b = 0 is a polynomial (fifth difference) | 1e-17 |
| satellites Γ(a)Γ(b)/Γ(a+b+k), k = 2, 3 | fail the twist of step 1, k = 1 passes |
| example above | twist exact to 1e-26; H = −0.0059 at a = 0.3, b = −0.5, where the two trees are −0.040 and −0.045; sin(πc) F₂₁ grows from 4e2 to 8e4 between Im b = 6 and 12 |
| strings per level and the bound on S₂ | table above |
| X4 for the example at b = 2.5 | residues times n^{3/2} fall from 8e3 at n = 10 to 5e1 at n = 10⁵ (slow, as expected for a flat singularity) |

The first two rows illustrate known string formulas. The others test the logic. Steps 3 and 4 are by hand. P and W for string trees follow from the first row and the growth of Beta functions.

## Prior work and rating

The exchange relations go back to [Plahte (1970)](https://link.springer.com/article/10.1007/BF02824716). Recent bootstraps take them as input: [2310.10710](https://arxiv.org/abs/2310.10710), [2605.11084](https://arxiv.org/abs/2605.11084). [1707.08135](https://arxiv.org/abs/1707.08135) uses Regge behaviour and Carlson's theorem for four equal scalars to fix the leading Regge behaviour, not the relations. That the falloff in the channel without poles goes with these relations was probably known in the 1970s; no source was found in three short searches, so no novelty is claimed for step 2. Steps 3 and 4 are a form of Goddard's uniqueness argument for local fields. Its use on the two edges of an unknown string was not found.

**Estimate for Theorems V and Y together:** 4 (referee; V alone 3.5 to 4, Y 1.5 to 2, the bound 1 because it is known). The first external result to cite is [2610.27084](https://arxiv.org/abs/2610.27084); the delay is in [1504.05537](https://arxiv.org/abs/1504.05537). Nothing like Theorem V was found in short searches.

**Estimate for the older Theorem T:** 3 (referee; the author had 3 to 3.5), not raised by Proposition U (2 to 2.5). Theorem K stays at 4 to 4.5 and the whole chain at 5 to 5.5.
