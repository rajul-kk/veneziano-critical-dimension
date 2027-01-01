# Hostile review of Theorem AC and its corollary (multiparticle/LIFT.md)

## Verdict

**Holds with repairs.** No fatal error. Hypothesis R is true for the open string in a slightly weaker form that suffices, so the theorem is not vacuous. The boost with p_1 at rest does what is claimed. But the input at four particles is already the full four-particle exchange relation for the *whole tower*, and with that input a much shorter argument gives more than Theorem AC (finding 1).

## Findings

**1. SERIOUS (what the theorem is worth). The same hypotheses give all tower trees directly, without W_n, without the p_1-fixed boost, without (G) and without Theorem 1.2.**
Theorem V (from Q1, Q2, C, X4) gives X1 for all pairs in the tower, and Theorem K, step 2 (FORCE.md) then says that every coupling (X, gluon, X') is the superstring's. Now use only the ordinary part of R (two neighbours boosted at fixed P). Let Delta = tree - string tree.
- *Three tower states, A(X_1, X_2, Y).* Induction on d(X_2). In A(X_1, Z', g, Y) the only moving poles are in {X_1, Z'}, with residue A(X_1,Z',U) A(U,g,Y), known by induction. So Delta = 0 by step 0. Its residue in {Z', g} gives A(X_1, X_2, Y) by the spanning argument of the author's step 1. (The other edge and the other cyclic order go the same way.)
- *n >= 4.* Every residue is a product of smaller tower trees, so Delta has no poles and is 0 by step 0.

So all trees of the tower, any n, are the superstring's. Monodromy for all n and Theorem AC follow, given that string trees obey it. This is the statement of Boels, Marmiroli and Obers (1002.5029) that "knowledge of the full string three-point amplitude and the on-shell recursion relation suffice to calculate higher point amplitudes".
Consequences: (G) is superfluous in the corollary; "from four particles to any number" is ordinary on-shell recursion; what remains specific to Theorem AC is a derivation of the relations that never refers to string trees or their monodromy.
*Repair:* state this as the main theorem and keep AC as the version without reference to the known answer. I checked the argument by hand only. It inherits Theorems V, F and K, which I did not re-referee here, and it needs the string trees themselves to obey the n >= 4 part of R (finding 3).

**2. SERIOUS (framing). "Neither ... nor any relation beyond four gluons is assumed" is misleading.**
C is imposed on A(1,X,2,X') for every X in the tower, infinitely many massive spinning states. Given the rest, it is equivalent to the monodromy relation for those trees (the author says so in EXCHANGE.md). These trees are multiple residues of gluon trees with arbitrarily many legs. So C encodes relations for all numbers of gluons, on their massive poles. The claim that is fair: "no relation and no rate for trees with more than four *particles*; the four-particle input covers all tower states". Strictly, C with R is not circular: R alone does not imply W = 0 (the satellites fall and violate it).

**3. SERIOUS (R is only assumed; repair available). R as stated asks for more than is needed and more than was tested.**
Step 0 for W, or for a pole-free tree, needs only
  R': the tree falls like a negative power, uniformly in |arg z| <= pi - eps for each eps > 0, and has finite order < infinity outside the discs.
H is then entire at each end. Phragmen-Lindelof in the remaining sector of opening 2 eps gives boundedness, and H -> 0. No power bound near the poles is needed.
*R' holds for the string, all n, all slots* (sketch, for integrals with rational insertions, which cover massive legs by factorisation). Put x_i = infinity, x_{i+1} = 0, last leg = 1, and w_b = log(y_{b+1}/y_b) >= 0 for the other legs except leg 1. The z-dependence is exp(-z sum_b C_b w_b), with C_b the partial sums of the slopes. Rotate all w_b by one phase of modulus < pi/2. Singularities of the rest sit where a consecutive sum of the w_b lies in 2 pi i Z, never met. So the integral is governed by w = 0 for |arg z| < pi, and there the powers are -s_{i,i+1} and -s_{i,1,i+1}, up to integers from spins. Finite order: about |z| contiguity steps with rational coefficients give order at most 1.
The condition is **C_b > 0 and D_b > 0 for all partial sums** (at z -> infinity and z -> 0), so that all poles lie on the negative side. LIFT.md does not state this; it should.

**4. MINOR (wrong powers). The slots just before i and just after i+1 also carry -s_{i,1,i+1}.**
LIFT.md gives it only for the slot in between. When 1 sits next to the pair, the channel {1,i,i+1} is planar and fixed, and the collapse of all remaining legs contributes. With s_23 = 3.3 and s_123 = 1.8, slots 1, 2, 3 fall with 1.8 and only slot 4 with 3.3 (`fall5.py`). Harmless, since the open set has both large.

**5. MINOR (gap in the hypotheses for step 1).** R and Q2 are stated for legs from the tower, but step 1 applies them to trees with one leg Y *orthogonal* to the tower. Repair: allow one further leg that occurs as a pole of tower trees.

**6. MINOR (corollary). "(P) is part of Q2" is not accurate.** Q2 says that the gluon is the only massless pole of *two gluons*, and that energies are bounded below. (P) needs no tachyon and only gluon exchange at s_I = 0 in every channel. This holds, but it comes from Theorem F/K (the tower is one copy of the sector v, whose only level-0 states are the gluon's) together with step 1. Cite that. (G) is compatible with R: R concerns large s_{i,i+1}, (G) small s_12 with intercept below 2. By finding 1 it is not needed.

**7. MINOR (statement of the open set).** "One open set for all slots" exists. It needs two times for n >= 5: in (1,9) a null p_1 orthogonal to a (1,1) boost plane is zero. The polarisations of i, i+1 must be boosted too; epsilon_1 stays fixed, which can add one power of z.

**8. MINOR (numerics).** lift.py uses five.py, whose 3F2 sum cancels badly on the positive axis: relative error 1e-3 at |z| = 8.8 in one ordering, wrong by a factor 2 at 40 and by 10^13 at 80 (`check5.py`). The residual 1e-4 is this loss of digits. The entry -1.05 is not asymptotic; nearby kinematics give -3.8 to -4.3. LIFT.md is not wrong in its conclusion, but the fit should not be extended to larger z. The docstring also says "TWIST.md".

## The attacks, one by one

1. **Boost.** Correct. p_1 and all spectators do not move, so every s_1j is constant, also s_{1,i}, s_{1,i+1}, s_{i,1,i+1}. The s_{ij}, s_{i+1,j} with spectators j move, as they should. For n = 4 nothing moves. `region.py` builds real two-time momenta in D = 10, n = 5 to 8, massless and with levels 0 to 3: on-shell, momentum conserved, all s_1j constant, s_{i,i+1} and s_{i,1,i+1} above 5, all partial slopes positive at both ends, 50 of 50 samples in each case. Poles on one side: yes, for every slot, because c_1 = 0 leaves the partial sums unchanged. R is not hidden monodromy (finding 2).
2. **Step 0.** Correct. Poles in {i,i+1}, {1,i}, {1,i+1}, {i,1,i+1} sit at fixed values, so a generic orbit avoids them, and H = 0 on an open set gives H = 0 on the irreducible momentum variety, hence zero residues on every such divisor. Polarisation tensors enter only through the residues and the powers.
3. **Step 1.** Correct with finding 5. Both edges and both cyclic orders work (I redid A(Z',g,X_1,Y) and A(g,Z',X_1,Y)). The span of A(.,Z',g) over directions at fixed p_Z is a little-group invariant subspace, and these directions are independent of p_X1, p_Y. Positive norm gives the orthogonal splitting. Only the four-point part of R is used for m = 2.
4. **Step 3.** Correct. Signs redone: -s_{a+b} + e^{i pi b} s_a + e^{-i pi a} s_b = 0, and its conjugate. The gluon can sit in any position, because X and X' are arbitrary and W depends on the cyclic order only.
5. **Step 4.** Correct. Five-point channels are {1, leg} (four) and neighbouring pairs of the others (four), all in the table. Along the boost of Z', g only {Y,Z'} and {g,X} move, so the {X,Y} and {1,leg} rows are not even needed. Induction is on the smallest distance for all triples, so one leg of smaller distance is enough. The inversion to single Z works as in step 1. Special kinematics are no issue: the identity holds on the whole divisor.
6. **Step 5.** Correct.
7. **Circularity.** See 1 and 2.
8. **Counterexamples.** Proposition 45's satellites agree with the string below n_0. They fall, so AC says they fail earlier: indeed their massive residues change A(g,g,g,X) or bring in states that the four-particle input has fixed. That is consistent with Proposition 49. Gross's P_n(u) with P_4 not constant fails Q1; with P_4 = 1 for gluons it must fail C or factorisation on massive legs, by finding 1. Sung's families (2610.10712), which keep disk monodromy and factorise on massless poles at all n, do not contradict AC, since they do not factorise on a fixed massive tower. I found no counterexample. Yang-Mills: R excludes it (it grows like z), as it should; there is no smooth alpha' -> 0 limit of the statement.
9. **Corollary.** Applies, with finding 6. Theorem 1.2 needs every leg and every ordering; Q and R are label-free, so this is met.

## Numerical checks

| script | what | result |
|---|---|---|
| `region.py` | momenta, n = 5..8, massive or not | 50/50 in all eight cases |
| `fall6.py` | **six points**, two different slopes, all five slots, arg z = 0 to 160 degrees, z = 40..320, rotated contours, one common integrand | all slots fall, powers -3.2 to -3.7 with s_23 = 2.6, s_123 = 3.4 (the common integrand shifts the exponents) |
| `fall5.py` | five points, half-plane with the poles, s_12, s_13 of either sign | all slots fall; exponent min(s_23, s_123) for slots 1 to 3, s_23 for slot 4 |
| `check5.py` | quadrature against five.py | finding 8 |
| `lift.py` | rerun | as described, 38 s |

Not verified: massive spinning legs numerically; the negative axis at n = 6; the sketch in finding 3 in full rigour (moderate growth at large w after continuation in negative invariants); Theorems V, F and K beyond the steps used; irreducibility of the momentum varieties.

## Literature

Read as extracted text unless marked. No paper found with the all-n statement from four-particle input.

| source | overlap | closest statement |
|---|---|---|
| Boels, Marmiroli, Obers 1002.5029 | **finding 1**; Regge/BCFW falloff for all string trees | "Knowledge of the full string three-point amplitude and the on-shell recursion relation suffice to calculate higher point amplitudes in a flat background at least in principle." |
| Boels, Hansen 1402.6356 | the programme; asks for this | monodromy is an axiom; "might lead to the elimination of the requirement of imposing monodromy relations"; "It would be interesting to see if the string monodromy relations could also be derived from a non-adjacent BCFW shift" |
| Feng, Huang, Jia 1004.3417 | same induction in field theory | "the mysterious bonus relation in gauge theory is nothing, but the BCJ-relation" |
| Boels, Isermann 1110.4462, sec. 4.1 | **closest in method**: the insertion sum R has residues that are smaller R's, base case n = 3, zero by large z | shift of leg 1 and n-1, so the coefficients move. Fixing p_1 instead is the difference here |
| Chen, Du, Feng 1101.0009 | general BCJ by recursion and induction | takes the general relation from the string, then proves it by BCFW |
| Bjerrum-Bohr et al. 0907.1425; 1910.08514 (abstract) | relations for n legs; any external state | worldsheet contours |
| Wan, Wang, Zhou 2610.27084 | four-gluon case by pole cancellation and falloff | "then establishes the monodromy relation throughout the Mandelstam plane" (n = 4 only) |
| Chen, Elvang, Herderschee 2212.13998, 2302.04895 | monodromy at low orders from KLT rank and locality | "Emergence of String Monodromy in Effective Field Theory" |
| Sheng 2609.25025; Huang et al. 2610.02124 | four-point monodromy from six-point supersymmetry, the opposite direction | "Four-Point String Monodromy from Six-Point Supersymmetric Consistency" |
| Sung 2609.29919, 2610.10712 | six-point consistency; all-n families at fixed disk monodromy | "Even at fixed four-point amplitude and fixed disk monodromy" the five-point contacts are not fixed |
| Arkani-Hamed et al. 2312.07652; Basile, Remmen, Staudt 2603.04485 | massive multiparticle factorisation excludes deformations | no use of the word monodromy in 2312.07652; mentioned in passing in 2603.04485 |
| Remmen, Strominger 2612.00152 | N-point uniqueness from zeros, monotonicity, softness | no monodromy (abstract and first pages) |
| Plahte 1970 | original relations, contour integral | abstract only, through a search summary |

The search was arXiv listings plus a few web searches; the literature of the dual models is not covered.

## Rating

Overall **5.5/10**: correct after small repairs, clean, and the p_1-fixed boost is a neat device. Its input still contains the four-particle relations for the whole tower, and the hypotheses give more by a shorter known route.
Novelty **3/10** (4 for the clean statement in finding 1, if Theorem V is counted with it): the induction is the BCJ proof of 1004.3417 and 1110.4462, reconstruction from three-point couplings is 1002.5029; new are the fixed-p_1 boost, which removes the rate for n >= 5, and the closure of the tower.
