# Hostile check of "Theorem AD" (four-particle conditions fix all tower trees)

By reading and by hand. No numerics, no literature search.

## 0. What was reviewed

**The text of Theorem AD was not available.** `multiparticle/LIFT.md` on disk (8229 bytes, saved 2026-12-30 17:53:26) contains Theorem AC and its old Corollary only. "Theorem AD" occurs in no .md or .tex file of the project. The file is older than `attack111/report.md` (18:08), which proposed the new theorem. Probably the edit was not saved.

So this report reviews a *reconstruction*, from the request and from attack111, finding 1:

> Under Q1, Q2, C, X4 and R all trees of the tower are the superstring's. Delta = tree − string tree. Step 1: three-point couplings and closure, by induction on d(X_2). Step 2: n >= 4 by residues. Corollary: the gluon trees for all n without (G), and with I1 to I3 the graviton bound.

The findings on Theorems V, F, K and I concern texts that were read. Findings on wording of AD are conditional ("if the text does not say this"). The wording itself is not signed off.

## Verdict

**The reconstructed theorem holds with repairs.** The string-side input is elementary up to four particles, so all three-point couplings are covered. For n >= 5 the theorem is conditional on a lemma about string trees that is only sketched (finding 3). No fatal error found. One real gap in an imported statement (finding 1) is closed below. Two hypotheses must be stated more sharply than in the LIFT.md on disk (findings 2 and 3).

## Findings

**1. SERIOUS, repair supplied. Theorem F/K does not give the couplings between states of equal mass.**
F uses gluons with k = m N(v), where m is the level difference. At m = 0 this is k = 0. Couplings A(X, g, X') with M_X = M_X' and k ≠ 0 exist at complex momenta (k null, k·p_X = 0) and carry powers of k up to the spins. F says nothing about them, but K step 2 claims "all couplings". They are needed: they are residue factors at a = 0 in K step 3, and factors A(U, g, Y) in step 1 of AD.

For m ≠ 0 there is no problem. Under the little group of p_X all such k are equivalent, F's step 5 gives the Lorentz generators, so k = mq and the oscillators A_m give everything.

*Repair.* Let D₁₂, D₂₁ be the differences between A(X,1,2,X'), A(X,2,1,X') and the string's trees, at fixed generic b above the X4 threshold.
 - Residues with unequal masses at both vertices agree. So D₁₂ has at most two poles in a (exchanged level equal to that of X or of X'), and D₂₁ at most two in c.
 - By X4 D₁₂ is power bounded, hence rational in a.
 - X1 holds for both theories: D₂₁ = −sin(πa) D₁₂ / sin(π(a+b)). If D₁₂ ≠ 0 it has finitely many zeros, so D₂₁ has infinitely many poles. Contradiction. So D₁₂ = 0.
 - The residue at the level of X gives Σ_Y [Δ(X1|Y)] (Y|2X') = 0 for all X' of *other* levels, where (Y|2X') is known. A state Y not reached from any other level is killed by all A_m, m ≠ 0, which contradicts [A_m, A_−m] = m. So Δ(X1|Y) = 0.

 If X is the gluon, the case is the Yang-Mills vertex of X2. The other edge follows from "good" at m = 0 in Theorem V. This should be added to Theorem K, step 2. The repair is mine, by hand, and nobody else has checked it.

**2. SERIOUS (hypothesis). X4 must be the one of TWOLEGS.md, with control near b = 0, not just "Regge falloff".**
LIFT.md paraphrases X4 as "Regge falloff for two gluons and two states". Theorem V needs only that, at large b, and its note under C lets momentum-dependent tensors raise the power by p. Theorem F, step 3, needs more: at b → 0 the growth is at most linear in a, for all X, X' in one frame. This gives the contact term c₀ + c₁a, and from it s, D and w = 0. TWOLEGS.md itself says that with a higher bounded degree the comparison has to be redone. If the degree grew with X, X', the locality argument (Dong) would also fail.
LIFT.md's summary of Q2 likewise omits gauge invariance and the Yang-Mills vertex, which F uses; "as in Theorem V" covers them formally.
*Repair:* write X4 as: for complex a, every fixed b, uniformly near b = 0, growth at most a^{1−b} (log at b = 0) for F's light-cone states and gluon polarisations to first order in v and w; and falloff for large b, for all three orderings including G.
*Consequence:* a growth condition of the type of (G) is still present at four particles. "(G) is not needed" is true for n >= 5 and for the citation of Theorem 1.2, not as "no growth condition at small s₁₂".

**3. SERIOUS (hypothesis). Delta needs both trees to fall on the same set.**
R on disk says that a non-empty open set exists for each tree. The string's set and the set of the assumed tree need not meet, so R as written does not make Delta fall.
*Repair:* fix the set in R. For the pair i, i+1: all partial sums of the slopes of s_{i,j} over the legs that follow the pair have one sign at z → ∞ and one sign at z → 0 (so the poles lie along one ray), and s_{i,i+1} is above a threshold that may depend on the states. Then the larger threshold serves both trees.
The string half is then an input that must be proved. At n = 4 it is a finite sum of Beta functions times polynomials, so it is fine. For n >= 5 with massive spinning legs there is only the sketch in attack111, finding 3. That sketch now carries the theorem. Either write it out or cite 1002.5029 for the falloff of string trees after checking that it covers this set and all directions.

**4. SERIOUS (framing). "Four-particle conditions fix all trees" is too strong.**
Q2 (factorisation with positive norms, for all n, on every tower state) and R (every n, every tower state) are not four-particle conditions. Also C is imposed for all X in the tower. EXCHANGE.md says it is equivalent, given the rest, to the monodromy relation X1 for these trees, which sit on the massive poles of gluon trees with any number of legs.
*Fair sentence:* "Given factorisation and ordinary Regge falloff for all n, exchange and crossing-time conditions on four-particle trees, for all tower states, fix all trees. No relation and no exponential rate is assumed for trees with more than four particles." The literal claim "no relation and no rate for more than four particles" is true and fair *with* that context.

**5. MINOR (corollary). The gravity bound does not use AD or R.**
Theorem K's loop needs only four-particle trees with two gluons and two tower states. The bound is already the corollary of Theorem V in EXCHANGE.md. So the corollary joins two results with a common core:

| conclusion | needs |
|---|---|
| all tower trees | Q1, Q2, C, X4, R |
| κ² >= g⁴/(2¹¹π⁷α'²) | Q1, Q2, C, X4, single-trace colour, U(N) or SU(N) with N >= 4, ten flat dimensions filled by gluons, I1 to I3 |

"One set of assumptions" is accurate only as the union. The colour hypothesis (found by attack67) and N >= 4 must be listed. I2 has a second half (uniform near P = 0) and is also assumed for the loop of the tower alone. FORCE.md says neither is proved for the string, and that repair has not been reviewed. I0 is replaced properly: X4 excludes pure Yang-Mills, which grows linearly at every fixed b.

**6. MINOR. R must admit one leg outside the tower.** Closure uses trees with one leg Y orthogonal to 𝒯. As in attack111, finding 5: allow one leg that appears as a pole of tower trees. For such Y the string tree is zero by convention, so Delta is the tree.

**7. MINOR. The clause of R with leg 1 fixed is not needed for AD.** Only the boost of two neighbours at fixed total momentum is used. Keep the extra clause for Theorem AC only. Two time directions are then not needed at any n: a real boost with spacelike total momentum of the pair is enough (as in TWIST.md).

**8. MINOR. The induction in step 1 must carry four statements at once:** agreement (Y in 𝒯) and closure (Y orthogonal), each for both cyclic orders. See below.

## The points of attack

**1. Imports.** V gives X1 at both edges, integer levels and one α', for all pairs in 𝒯. That is what K asks. The steps of V were reread. Signs in step 2 are right: at a = −m the residue of s_c G + s_{a+c} F₁₂ is proportional to (−1)^m (1X|Y) + (X1|Y).
- *One copy of v.* F gives Fock ⊗ sector ⊗ copies, with the operators trivial on the copies. 𝒯 is generated from one gluon multiplet, so there is one copy.
- *State spaces.* The operators act irreducibly, so identifying the gluons fixes a unique unitary map per level that intertwines emissions, both edges (V' = −(−1)^m V) and Lorentz generators. The same map is used at every vertex, so sums over exchanged states match. With finding 1 it covers all couplings with one gluon.
- *Not needed:* spin-statistics, fermions (planar channels of bosonic v legs exchange only v states), reflection (V treats both edges), colour (for ordered trees).
- *Needed:* finding 2.

**2. The tool.** Sound, in either form.
- Power bound outside discs in all directions and zero along a ray at each end: Laurent polynomial, then zero.
- Sector form (fall for |arg z| <= π − ε for every ε > 0, finite order ρ): take ε < π/(2ρ), so that Phragmén-Lindelöf bounds H in the remaining sector of opening 2ε. H is then regular at both ends and vanishes there, so H = 0. The ε must be available *after* ρ is known, on the same orbit.
- With several pole families the discs can overlap. For small radius the clusters stay bounded with gaps between them, so the maximum principle still works.
- *Density.* A non-empty open set of smooth real points of the momentum variety is Zariski dense in it, if it is irreducible. For D = 10 and n >= 4 this is expected and used throughout the project, but no proof is given. One line should say so.
- *Both roles.* Exchanging i and i+1 reverses the slopes, q·p_{i+1} = −q·p_i, that is z → −z. The poles move to the opposite ray. The condition is "one sign", so both roles are allowed.
- *n = 4.* There is one partial sum. Write p_i = αP + xq + yq̃ and p_3 = βP + cq + dq̃, with q·q̃ = 1. For P spacelike the mass shells give xy < 0 and cd < 0 (α, β nonzero or the legs massive). So the slopes xd and yc have equal signs. The condition holds automatically, up to z → −z, with P² as large as wanted.

**3. Step 1.** Correct. Fixed channel {Z', g}, d(Z') = d(X_2) − 1:

| tree | moving pole | U in 𝒯 | U orthogonal to 𝒯 |
|---|---|---|---|
| (X_1, Z', g, Y), Y in 𝒯 | A(X_1,Z',U) A(U,g,Y) | induction, and F/K with finding 1 | A(U,g,Y) = 0 by definition |
| same, Y orthogonal | same | A(U,g,Y) = 0 by definition | A(X_1,Z',U) = 0, closure by induction |
| (X_1, Y, Z', g), Y in 𝒯 | A(Y,Z',U) A(U,g,X_1) | induction, and F/K with finding 1 | A(U,g,X_1) = 0 by definition |
| same, Y orthogonal | same | A(Y,Z',U) = 0, closure by induction | A(U,g,X_1) = 0 by definition |

 So residue products for orthogonal U do vanish, but for a different reason in each row. Positive norms give the orthogonal splitting.
 - *Base.* d = 0 is one gluon: F/K, or the definition of 𝒯.
 - *Spanning.* The residue in {Z', g} is Σ_Z ΔA(X_1,Z,Y) A(Z,Z',g), with Z in 𝒯 only. At fixed p_Z the direction of g is independent of p_X1 and p_Y, and the span is invariant under the little group. States with d(X_2) = d are by definition in the span over all Z' with distance d − 1. One edge is enough, because the two edges are proportional.
 - *Kinematics.* Complex three-point momenta exist for all masses. At threshold (levels 1, 1, 4) the variety is a null cone, which is still irreducible in D = 10.

**4. Step 2.** Complete. Every planar channel has at least two legs on each side, so both factors have fewer than n legs. Closure for m >= 3 tower legs and one orthogonal leg must be proved first; every channel then has a vanishing factor. A generic orbit avoids intersections of pole divisors, so vanishing residues make Delta regular. A contact term is a pole-free Delta, and falloff of both trees removes it. This is the only place where contact terms are excluded, and it is an assumption (R), not a consequence of four-particle data.

**5. Corollary.** (G) and (P) are not needed as separate hypotheses: Theorem 1.2 is not used, and tower = v gives the massless spectrum. See findings 2 and 5. R and X4 agree for two neighbouring gluons: X4 is the n = 4 case with power 1 − b, and R asks for falloff at large b only. C concerns the ordering where the gluons are not neighbours, which R does not cover. There is no conflict and no hidden rate in R.

**6. The claim.** Fair with the context of finding 4.

## Not verified

The text of AD. The proof of string falloff for n >= 5 with massive legs. Irreducibility of the momentum varieties in general. The internal steps of F beyond consistency (Dong's lemma step, step 5). Theorem I's averaging argument and I2. Literature.

## Rating

Overall **5.5/10**. Compared with AC the statement is stronger and the proof shorter, but the input is unchanged, one import had a gap, and the gravity part was already there. Same as attack111.
Novelty **4/10** for the chain. All-n reconstruction from three-point couplings and falloff is 1002.5029, monodromy as input is 1402.6356, the four-gluon step is 2610.27084. What is ours: passing from four gluons to all tower strings by the crossing-time condition (V, F), closure of the tower, and the gravity bound as an inequality. Everything concluded about trees is a known theory, and C for all tower states is close to the conclusion. (FORCE.md records 4.5 for Theorem I alone; the chain gets 4 because the added step, trees for all n, is the least new part.)
