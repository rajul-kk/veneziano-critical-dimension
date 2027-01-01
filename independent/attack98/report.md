# Attack on Theorem ZZ (`tendim/EQUATION.md`)

Check: `python -B -X utf8 check.py` (25 s, one core). **(C)** computed here, **(H)** by hand, **(R)** read in a source. The external advisor timed out, so nobody else has checked this report.

**Verdict.** The equation and all its numbers are right, for every k. I could not break the statement. The proof has one real gap (the dilaton), several weak sentences, and one false remark. All can be repaired in a few lines. The novelty claim is wrong as written: the numbers were already derived without strings.

## Findings, most severe first

**1. The numbers without strings are not new (R).** *Where: "What is new", last item.*
- Section 3.1 of 1702.01926, eqs. 3.17 to 3.25, takes D_[e F_a]bcd = 0 and a general form with three unknowns b1, b2, b3. Commutators alone give b1 = (2 − q)/4, b2 = b3 = 1. That is the equation of ZZ. The string integral only comes later, as a check. The text claims this for 3 ≤ q ≤ 6, which is d = 4 to 7. The algebra holds for any q.
- Step 1 for one multiplet is section 5.1.2 of 1602.01217: the same table, the same "n + 4 fields", the same conclusion that the coefficients are traceless.
- Steps 2 and 4 are section 3 of 1508.07305 and sections 3.1 and 4.1 of 1503.02077.
- For d = 4, 1304.7753 (sections 3.2 and 4) has the split of F into a function of the Grassmannian and a function of τ. The latter is tied to R². It is not cited.
- *Repair:* claim only this: d = 8 and 9 are included, the on-shell argument is written out for all d from 4 to 9, and the weak points of the superspace argument are avoided.

**2. A term with the dilaton derivative of F is missing (H, C).** *Where: step 4, "the first kind is linear in F", and Z2.*
- For d ≥ 5 the gravity multiplet of d dimensions becomes, in four dimensions, gravity plus 6 − k vector multiplets. Step 1 then allows a five-point vertex of four matter multiplets and one such extra multiplet. This is ∂_ΦF_abcd, with Φ the dilaton. In the exchange e f → gravity multiplet → a b c d it gives a term δ_(ef ∂_ΦF_abcd).
- "The dilaton is held fixed" does not remove it: the derivative at fixed Φ still appears on the right side.
- *Repair:* let the right side contain s δ_(ef F_abcd) + b δ_(ef ∂_ΦF_abcd). Integrability forces D(sF + b ∂_ΦF) = 0 **(C**, no second tensor is allowed**)**. So the bracket is a constant symmetric tensor, hence c(Φ) δ_(ab δ_cd), and this goes into c'. The equation survives with the same numbers. In the document's step 5, t becomes an operator that commutes with X, and the same line gives t = (10 − k)/4.
- c and c' may then depend on Φ. The theorem should say "does not depend on the moduli of the Grassmannian". BOUND.md needs only this, because its limit is taken at fixed Φ.

**3. Step 1 does not cover vertices with gravity fields (C).** *Where: step 1 treats only n vector multiplets, but steps 3 and 4 need more.* Unknown couplings with two or three N-indices would spoil step 4.
- *Repair, computed with N = 4 superamplitudes δ⁸(Q)P:* a component whose helicities satisfy Σ|2h| > 8 needs more than four derivatives. So a local four-derivative vertex cannot contain it. This leaves no vertex of the types vvvg, vvgg, vggg and vvvvg, with g either half of the d = 4 gravity multiplet.
- By hand, no three-point vertex vvg with four derivatives exists either. So **"φFFR" in step 4 does not exist as an independent vertex**. Only the pure gravity vertex R² does. It gives δδδ when three pairs of matter legs each turn into a gravity multiplet. 1508.07305 (section 2.3) finds the same pattern in six dimensions.

**4. "Built with invariants, and carries a single index â. There is no such term" fails for k = 1 (H).** *Where: step 3.* SO(1) is trivial, so one hatted index forbids nothing in d = 9.
- *Repair for all k:* the couplings of supergravity do not change if all matter fields change sign. The five-point term has five N-indices and F has four, so no such term exists. Finding 3 removes the vertices vvvg that could avoid this.

**5. The remark about traces is false (C).** *Where: end of step 5, "the algebra alone would allow traces of F on the right".*
- I added the terms δ_(abδ_cdF_ef)gg and δδδF_gghh with free coefficients. The symmetry of D_e·D_fF in f, a and the next integrability condition (eq. 3.24 of 1702.01926) give (2 − k)/4, 4 − k, 3 and **zero for both traces**. Checked for (N,k) = (2,1), (2,2), (3,1), (3,2), (3,6).
- So the argument "two indices of F cannot be contracted, since that is a loop" is not needed. This removes the weakest sentence of step 4.
- The worry about "a multiple t of F(u⁴)" is also unfounded: any trace term, contracted with u⁵v, contains u·u = 0 (H).

**6. The gauge field argument of step 2 is right, but its wording is loose (H).** Exchange and local parts can be split in several ways, so "the coefficient vanishes on internal directions" holds only for the difference of two d-dimensional amplitudes with the same poles.
- *Repair:* say that. The difference is a local vertex in d dimensions. It is gauge invariant, so C has only hatted indices, and it is traceless. The singlet part of the second derivative is then a universal linear function of the residues.
- This works for k = 2 and k = 1. In d = 9 there is indeed no local vertex F⁴φφ at all. The whole second derivative is then fixed.

**7. Smaller points.**
- c' does not depend on the Grassmannian because no vertex with one matter leg and three gravity legs exists (C). The text gives no reason.
- Z2 is needed only in d = 4. For d ≥ 5 supergravity loops start at p^d, above p⁴ (H).
- In d = 4 δ_(abδ_cd) times any function of τ solves the equation with zero source. So F is not fixed by the equation there.
- String or Einstein frame does not matter: at fixed Φ the change is a constant factor. D is normalised in Einstein frame, and the Grassmannian metric does not mix with Φ.
- The conditions D_[e^[â D_f]^b̂] F = 0 of 1702.01926 follow from the first equation of ZZ (H), so ZZ loses nothing.
- The weak point "table not read" can go. Table 28 of 1602.01217 says what step 1 needs: only the half-BPS row has a top at dimension n + 4, in the representation (0, n − 4, 0) (R).

## The attack points

| Point | Result |
|---|---|
| 1. Vertices | Confirmed twice: Table 28 (R), and by superamplitudes for n = 4, 5, 6: exactly 1, 6, 20 vertices, so traceless and no singlet for n = 6 (C). The lowest component is a product of n scalars in the traceless representation, so flavour is symmetric (H). At four points only t₈ occurs (H). Gravity: finding 3 |
| 2. Reduction | Right, reword (finding 6) |
| 3. First derivative | Right, reason must change for k = 1 (finding 4) |
| 4. Exchanges | Right after findings 2, 3 and 5. The four-derivative corrections of H belong to the R² multiplet and give only δδδ |
| 5. Algebra | Signs, J, commutators and t confirmed (C) |
| 6. Dilaton, d = 4 | Findings 2 and 7 |

**Independent route for the numbers (C).** I evaluated the heterotic one-loop integral for E8×E8 on T^k numerically, at one generic metric and B-field for each k. The second derivatives come from finite differences. α, β and γ were then fitted, without using the equation:

| k | equations | α, β, γ found | expected |
|---|---|---|---|
| 1 | 3 | 0.25001, 2.99999, 2.9999 | 1/4, 3, 3 |
| 2 | 27 | 0.00000, 2.00003, 3.00000 | 0, 2, 3 |
| 3 | 88 | −0.25001, 1.00000, 3.00006 | −1/4, 1, 3 |

## Does ZZ replace B3 of BOUND.md?

In part. It gives the equation at regular points, for all d from 4 to 9. The reduction to d = 7 in RANKS.md is then no longer needed for B3. Still missing:
1. **Covariance of F under Γ.** This is an assumption about duality, not a consequence of supersymmetry.
2. **Only W bosons as singularities.** ZZ says nothing about where F is singular. One needs that at finite distance the only extra massless states are vector multiplets, and that no interacting sector without particles appears there.
3. **Strength and sign.** They come from the one-loop diagram of a massive vector multiplet, one state per charge, not from ZZ. ZZ fixes the shape x^{1−k/2}, but not the constant. BOUND.md uses equal weights for equal length, so it needs the number and not only the sign.
4. **Behaviour at the loci.** F minus the W loops must be smooth there, because the theory that includes the W is regular. This excludes stronger or extra sources, and it matters most for k = 1, where the loci are walls. It is one sentence, but it must be written.
5. The normalisation of the charges against the lattice, as before.

So B3 should shrink to items 1 and 2, with items 3 and 4 as a short lemma. It should not disappear.

## Novelty and ratings

New: the case d = 8, 9 with an argument, the all-d on-shell version, and (from this report) the vertex count with gravity legs, the exclusion of trace terms and the treatment of the dilaton. Two web searches found no source that treats d = 8 and 9 this way. This is weak evidence.

- **ZZ alone: 3**, also with the repairs. It is a clean proof of a known equation.
- **Chain: stays at 5 to 6, no step up.** It removes one objection of a referee ("the equation is quoted, and only sketched above d = 7"). The heavy inputs, finite volume, Γ and the W boson, are untouched.

Not checked: the full six-point amplitude with gravity exchange, the d = 4 constant c', and lattices with Wilson lines or with reduced rank.
