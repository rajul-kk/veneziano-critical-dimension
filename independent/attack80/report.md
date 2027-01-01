# Hostile review of Theorem II (FLAT.md)

Text as of 29 December, 18:08. Checks: `python -B -X utf8 check.py` (2 seconds). **[C]** computed here, **[A]** argued by hand here, **[S]** sketch only.

**Verdict.** The classification survives for 5 ≤ d ≤ 9, but not as written. One formula is wrong by a factor (q against A₀). Step 8 has a false sentence at n = 3 and leaves out a zero mode. The reason given for excluding other branes is wrong: strings with mixed boundary conditions satisfy everything except the exchange relation for scalars, so that hypothesis does the excluding. All of this can be repaired. The repaired steps 3, 5 and 8 also work for n = 2, so **d = 4 looks reachable**.

| Step | Verdict | Problem |
|---|---|---|
| Y1 to Y4 | repairable | Y1 for scalars means "no twist"; Y4 and "finite" are loosely worded |
| 1 Oscillators | survives, wording | A₀ is a commuting matrix on copies; other edge needs the same stack |
| 2 Bracket | survives | – |
| 3 Gluon labels | survives, n ≥ 3 | – |
| 4 Weight of X | survives | X₀ is never defined |
| 5 U = 0 | repairable | "negative weight vanishes" is not proved; a shorter argument avoids it |
| 6 so(8) | survives | – |
| 7 Energy, mass | **wrong factor** | A₀ = q and M² ∋ q² contradict each other |
| 8 Spin | repairable | false commutant at n = 3; zero mode of X ignored |
| "What does not fit" | **wrong** | Y1 to Y4 do not mention the supersymmetry of the legs |
| "So S1 holds" | repairable | not for two different stacks |

## 1. Hypotheses and other sectors

**Failing line:** "They break half or more of the 16 supercharges or make the scalars massive, which Y1 to Y4 exclude."

Take strings from D5 to D9 (d = 6) or D4 to D8 (d = 5). At one edge they carry the colour of the gluons. Tree amplitudes of the gluons and scalars on the Dp stack alone are still maximally supersymmetric. Y2 to Y4 hold. The lowest NS level is −½ + ¼ + ¼ = 0 with 4 states, not 8. So they are not sums of o, v, s, c.

What they violate is Y1, and only for scalars in mixed directions: these have half-integer modes. For two such scalars [C]:

| Leg | sin relation | cos relation |
|---|---|---|
| ordinary | 0 | −2.0 |
| Dirichlet–Neumann | −7.4 | 0 |

- Gluons with polarisation along the brane obey the sin relation on these legs too [A]. With Y1 for gluons only, Theorem II is **false**.
- Strings between Dp and D(p+2), and branes with flux (modes in ℤ + θ), behave the same way. Dp to D(p+8) needs d ≤ 2.
- Fractional branes at orbifolds lack some scalars, so Y2 excludes them.
- TWOLEGS.md says the exchange relation is "known for any external state, from the worldsheet". That is not true with these phases when the leg changes the boundary condition.

*Smallest repair:* say in Y1 that scalars pass every leg with the same phase as gluons (no twist), and name these strings as real counterexamples without it. *Better:* allow a phase matrix for scalars and classify the twisted sectors too.

**Is the answer in the hypotheses?** Partly. The eight polarisations and integer modes for all of them put in eight flat, untwisted bosons. Derived are the fermions, the absence of anything else, and the mass formula.

**"Emission of a scalar of zero momentum is finite."** Only the three-point amplitude is. A tree has the pole A₀/(2α'k·p). Read for trees, the sentence would force q = 0. Say "on-shell three-point amplitude".

## 2. Steps 1 and 2

- A₀^a commutes with all A and R. It acts on copies as commuting hermitian matrices, and one diagonalises them [A]. Non-abelian colour is no problem, since it is stripped.
- *Other edge.* The sign −(−1)^m at m = 0 is right for the mode expansion [A]. The derivation moves a gluon from one edge to the other. **For a string between two different stacks that is not an amplitude of the theory.** This is the case of Theorem HH (separated sheets). Repair: assume the relation for colour-stripped trees, or apply the theorem at each edge and assume that the two responses are mirror images.
- *Labels reached* [C]: 5 of 9 for n = 3 and all but the trace for n = 4 to 7 (15/16, 24/25, 35/36, 48/49).
- *Lorentz argument.* Right [A]. The null rotations are the exact generators on X, unknown spin part included. The unknown second-order term is symmetric in v, w and drops out. [A, K(w)] contains only A's.

## 3. Step 3

Anticommutators and commutators of symmetric traceless matrices span everything for n = 3 to 7 [C]. Locality does not depend on n. R(w⊗w) = L follows from S = 0. c = 4 is right because products of all **eight** A's are subtracted, not n. The central term comes from the bracket with v ⊥ w, which is the same for every leg [A].

## 4. Steps 4 to 6

- *Weight and locality of X.* Fine. All brackets of R(a⊗v) contain a factor m, so dividing by it is harmless, and the contact term is consistent. X₀ should be defined by [X_m, L_{−m}] = mX₀.
- *Step 5, weak line:* "fields of negative weight vanish". That is standard for vacuum modules; for an arbitrary sector it needs a proof. **Shorter proof** [A]: put w ⊥ v in the Jacobi identity of X_m^{av}, X_n^{bv}, X_l^{cw}. The right side depends on m + n only. So U commutes with every X^{cw}, hence with [X, X], hence with U and C. Normality and nilpotency then give U_M = 0 for M ≠ 0.
- *Level.* The Jacobi identity of X^{av}, X^{aw}, J^{vw} gives 2U₀ = level of J. No other level is possible. A non-compact form is excluded by positive norm and real scalar labels, a degenerate one by the level of J.

## 5. Step 7

**Failing lines:** "A_0^a = q^a" and "contribute q²". With [A_m, A_n] = mδ the zero modes contribute ½A₀². For an exact leg with internal momentum P [C]: A₀² = 2α'P², while α'M² shifts by α'P² (0.18 against 0.09). *Repair:* **A₀^a = √2 q^a.** Then q = √α' P, m = |q|/√α' and ℓ = 2π√α'|q| are all right.

## 6. Step 8

**Failing line:** "It is therefore built from ψ^u and the ψ^a." At n = 3, so(n − 1) is abelian. The charge J₀^{vw} itself commutes with all its modes, so functions of it are allowed and are not covered. Also, the symmetry of [Λ'_u, X_m^{aw}] in u, w is known only for m ≠ 0, while Λ^{string}(q) contains q^aX₀^{au}.

**Replacement for any n ≥ 2** [A]:
1. Λ'_u commutes with the A's, and [Λ'_u, R_m(I⊗w)] is symmetric in u, w for m ≠ 0.
2. *Zero mode.* Let p, p̄ = u ± iw. The symmetry says that Λ'(p) commutes with the twisted Virasoro operators ½R_n(p⊗p̄), and Λ'(p̄) with their conjugates. These act on X^{ap̄} with weight 2: the bracket is (n − l)X_{n+l} [C]. The difference of the two actions is ∝ nJ_n. With Z the antisymmetric part at m = 0, this gives [J_n, Y_l] ∝ δ_{n+l}Z for Y_l = [Λ'(p), X_l^{ap̄}]. The Jacobi identity then gives 2nZ = 0.
3. Λ^{string}(q) is made of A-only terms and A_{−m}^I R_m(I⊗u), plus q^aX₀^{au}. So by 1 and 2 the cross terms cancel, and **[Λ'_u, Λ'_w] = M²Σ_{uw}** up to a constant.
4. The left side and Σ commute with A₋₁, but M² does not. So Σ = 0.
5. The Λ'_u then commute and are hermitian, so Λ'_u + iΛ'_w is normal. It raises the spin in the u–w plane on a finite-dimensional mass level, so it is nilpotent and hence zero. ∎

## 7. Can d = 4 be reached?

Probably yes, by the same proof [A, needs its own review]:
- *Step 2.* Null pairs give 2 of 4 labels [C]. The Lorentz argument adds the antisymmetric one. Only the trace is missing, as before.
- *Step 3.* Anticommutators give only the trace (1 of 3) [C], so the main argument fails. The "cross-check with the other bracket" does it instead: [J, S] still reaches all symmetric traceless labels [C], and n = 0 gives D = 2s. Then s is local, [s, s] = 0, and the trace part (level and c) follows. **Here S₀ = 0, the soft limit at M = 0, becomes essential.**
- *Steps 4 to 7.* Unchanged with the proof of U = 0 above.
- *Step 8.* The old method must fail. For n = 2 there are real non-trivial solutions of the symmetry relation: zero modes of the spin-½ fields that exchange v with s or c. There are 8 per spinor field, and none for n ≥ 3 [C]. Points 3 to 5 remove them.

## 8. Effect on S1 and prior work

S1 is really weakened: masses, levels and fermion content are now output. Still input: untwisted scalars on all legs, the mirror rule between stacks, and equal numbers of bosons and fermions.

Four short generic searches found no classification of this kind. Related: monodromy relations from twisted homology ([1910.08514](https://arxiv.org/abs/1910.08514)); Dirichlet–Neumann strings ([hep-th/9608127](https://arxiv.org/abs/hep-th/9608127)); boundary twist fields ([hep-th/9912079](https://arxiv.org/abs/hep-th/9912079)); Coulomb-branch amplitudes from soft scalars ([1105.5385](https://arxiv.org/abs/1105.5385)). The last one, on soft scalars measuring W masses, should be cited. I read search summaries only.

## Rating

- **Theorem II alone: 3.5 as written, 4 repaired.** Expected, once eight untwisted polarisations are assumed.
- **Whole chain with it: 5.5, unchanged.** A strong assumption became a more natural one about all legs.

What would raise it:
- d = 4 written out and reviewed (Theorem II 4.5; HH then rests on exchange relations instead of S1).
- Y1 for scalars dropped and all sectors classified, twisted ones included (about 5).
- Exchange relations for unknown legs derived from gluon scattering (chain 6 or more).
