# Attack on Theorem XX (`tendim/RANKS.md`)

Check: `python -B -X utf8 check.py` (28 s, one core, exact). **(C)** computed, **(A)** argued by hand, **(Q)** read in the source. `review79` was not read.

**Result.** I could not break XX. Both statements hold under the assumptions of WW. The text has one real gap (step 1 states less than step 3 uses) and some loose wording. All can be repaired in a few lines. A search for theories the method cannot remove shows that it stops exactly here: in d = 8 and 7 there is a lattice that passes every test and is no known theory.

## 1. Verdicts

| Item | Verdict |
|---|---|
| Step 1, change of one prime | true; stated too weakly (finding 1) |
| Step 2, start | survives (A, C) |
| Step 3, ℓ = 1 | survives, needs finding 1; can be shortened (A, C) |
| Step 4, splitting | survives (A) |
| Step 5, P unimodular | survives (A, C) |
| Step 6, uniqueness | survives |
| N_V = 26 − d gives II_{26−d,10−d} | holds |
| d = 9, N_V = 9 gives II_{9,1} | holds |
| Known counterexample | none |
| Circular? | no; but B1 is used at every cusp |
| Novelty | new route; in d = 9 the result itself is claimed already (finding 2) |

## 2. Findings, most severe first

**1. Step 3 uses more than step 1 states (A).** Step 1 gives a cusp with prescribed *local* quotients. Then K' is only known up to its genus. Step 3 says that G ⊕ G is in the right genus, "so it is the quotient at an allowed null space". This needs *every class* of the genus of the pair (K, Q). It is true:
- Let K' be positive and (K',Q') locally isometric to (K,Q) at every p. By Hasse and Witt, K' is a lattice in K ⊗ ℚ with Q' = Q, and K'_p = h_pK_p with h_p fixing Q, and h_p = 1 for almost all p.
- Make det h_p = 1 with a reflection of K_p that fixes Q (a root orthogonal to Q). Correct the spinor norm with diag(θ,1,…,1) on Λ_p and its dual on the partner. This does not change the action on K. So h_p lifts to Spin(Q^⊥).
- Strong approximation gives a rational g with g⁻¹L_p = h_pL_p for all p at once. The quotient of L at gΛ is then the quotient of g⁻¹L at Λ, which is K' itself, not only its genus.

So there is no spinor genus problem, because k ≥ 1. *Repair:* put this in step 1: "every K' with (K',Q') in the genus of (K,Q) occurs, and so does every choice of local null spaces". The same lines justify D16⁺ → E8 + E8 in step 2.

**2. Prior claims in d = 9 are not cited (Q).**
- 2008.11729, end of section 5: the three known examples in d = 9 have even self-dual lattices, and "if we found an underlying reason for self-duality, we could have string universality in nine dimensions". XX gives such a reason for N_V = 17 and 9. The paper also says that the odd self-dual lattice is inconsistent because F4 embeds into its rank 8 part.
- 2303.13585 says that its argument "uniquely fixes the charge lattice" for all theories in d = 9, whatever the rank. It uses Swampland conjectures, and identifies the lattice by comparing with string theory. 2110.10157 claims that all theories in d > 7 are string theories.
- 2306.07766, d = 8: for rank 18 it lists, besides the Narain lattice, five reflective lattices of level 2 and says only that they have no string realisation. XX removes them under its own assumptions. This is the best selling point and is not mentioned.
- *Repair:* cite these. Claim: "derived from finite volume, the F⁴ equation and one W boson", not "first derivation" in d = 9.

**3. The scale of Q in steps 3 and 5 (A).** Step 2 takes ℓ ≥ 1 with Q in the *first* E8. At a new cusp Q can lie in the longer one, and then ℓ ≥ 1 cannot be assumed. Nothing breaks, since step 3 works for every rational ℓ > 0. *Repair:* say "ℓ > 0 rational, Q in the first E8, of norm 2".

**4. The end of step 3 is garbled (A).** "G is a rescaled E8 (or its determinant is 1)" is not an argument. *Shorter:* E8(a) and E8(b) are indecomposable and D16⁺ is indecomposable. So G ⊕ G = E8(a) ⊕ E8(b) and G ≅ E8(a). Its root q has norm 2, so a = 1 and det G = 1. But det G = ℓ⁴. So ℓ = 1. This also needs the fact that q is a W charge, hence a root of its component.

**5. Small points.**
- Step 5: say that Q is one of the lifted roots, so Q ∈ K̃. Then K̃_p = H ⊕ H⁷ with Q in the first H (P is then untouched). All primes can be treated in one go.
- Step 5: for D16⁺ at the new cusp, Q of norm 2 also fixes the scale.
- d = 5: the vector dual to the B-field is not among the N_V + k. In d = 4, L is electric and XX says nothing on the SL(2) factor. Say so.
- "The charges span L" does not mean that every point of L is occupied. XX is not a proof of completeness.
- "This is the charge lattice of the CHL string": correct in the normalisation where the W bosons have norm 2. 2104.07131 confirms "the even self-dual Lorentzian lattice II_{1,9}" (Q). In d ≤ 8 the CHL lattice is not self-dual, so the restriction to d = 9 is needed.

## 3. Attack points that failed

- *Transitivity.* The stabiliser of a null space contains GL(Λ), whose spinor norms are all determinants. So Spin acts transitively on null spaces as soon as O does (Witt). True for k = 1 too.
- *Bad primes.* The stabiliser of L_p in Spin(ℚ_p) is open and compact also when p divides the determinant. Q^⊥ has signature (N_V − 1, k) and rank ≥ 9, so strong approximation applies.
- *Every null space is allowed.* Q is massless on all of Q_R = 0. That locus reaches the cusp of every null space orthogonal to Q, and Γ of finite index contains the shifts there. SS′ uses nothing else. Γ need not contain g.
- *D16.* TT with N = 16 gives p = s = 0. K = D16, ℤ¹⁶, D16* fail at the second cusp (WW). The spinors of norm 2 in D8* are not reflective.
- *Different shift densities.* c₁ = c₂ allows ℓ³ = ratio of densities, for example ℓ = 2 with index 8. So one cusp does not exclude ℓ ≠ 1. The cusp G ⊕ G does.
- *Existence of G.* G = {x ∈ E8 : (x,u) = (x,v) = 0 mod ℓ}, with u, v isotropic mod ℓ and orthogonal to q. For non-integral ℓ do this at the primes of the numerator, and add u/m, v/m at those of the denominator m. At p = 2 the plane H(ℓ) stays of even type, so no parity case is lost.
- *Lifts in step 4.* Lifts of simple roots are W charges in Λ^⊥ ∩ L. Their products are those in K. 2(X,R)/R² is linear in X, so it is integral on the span of the charges.
- *B2 already implies self-duality?* No. B2 holds for E8 + U(2), for E8 + E8(2) + U and for all sublattices of the Narain lattice that contain the W charges, such as the one without the spinors of SO(32). They fail only at another cusp.
- *Known theories.* Heterotic strings and their duals (type I with D-strings, type I′, F-theory and M-theory on K3, IIA on K3) have II_{26−d,10−d}. If only perturbative type I states were counted, L would be too small, but B2 asks for all charges. The M-theory Möbius strip is on the CHL component, rank 9. The Klein bottle and discrete theta angles in d = 9 have N_V = 1 and lie outside.

## 4. Explicit bad cusps (C)

All null vectors are orthogonal to the root Q and are printed by `check.py`.

| L | Quotient at another cusp |
|---|---|
| E8 + U(2), U(3), U(4), U(6) | D8; E6+A2; A7; D5+A2 |
| E8 + I_{1,1} | ℤ⁸ (needs p = ½ or s = 16, impossible for k = 1) |
| E8 + ⟨2⟩+⟨−2⟩, ⟨4⟩+⟨−4⟩, [0 3; 3 2] | E7+A1, D7, D7 |
| E8 + E8(ℓ) + U, ℓ = 2, 3, 4 | roots of norm 2 are D8, D8, A8 instead of E8 |
| E8(2) + E8(3) + U (ℓ = 3/2) | norm 4: E6+A2 instead of E8 |

G for ℓ = 2 to 6 has elementary divisors 1⁴ℓ⁴ and norm-2 roots D4+D4, D4, A2+A2, A2+A2, A1+A1. Never E8. E8 + U: every cusp tried is E8. II_{17,1}: D16⁺ and E8+E8 occur with the same Q.

## 5. What else the method can fix

- **d = 8, N_V = 10: not fixed.** L = II_{10,2} has K = E8 at every cusp, so SS′ and TT hold everywhere. The equation can be solved for all moduli too: the theta lift of E₄/Δ has the right weight (−8), and its only pole is one W boson per vector of norm 2 (A). The CHL lattice U + U(2) + E8 is different. 2306.07766 also meets this lattice and removes it only by comparison with the known gauge groups (Q). The same holds for II_{11,3} in d = 7, and with 1/Δ replaced by E₄/Δ for II_{8+k,k} in general. So a genuinely new input is needed. **RANKS.md should state this limit.** A partial result seems within reach: if some cusp has K = E8, then L should be II_{10,2}, I_{10,2} or U + U(2) + E8 (sketched only).
- **d = 9, N_V = 10: nearly removable without parity.** Here K = E8 + ⟨t⟩. For t = 1 to 12 only t = 2 has no bad cusp (C); its dual t = ½ behaves the same. Then L = II_{9,1} + A1 (step 5). The averaged equation needs shifts of A1 that are 8/15 of those of E8 (C). For the full Γ both are 1. The theta lift of E_{4,1}/Δ shows what is missing: 56 extra multiplets of half charge, 1 + 56/64 = 15/8 (C). So this case is excluded unless the level of Γ is divisible by 15, since the shifts of E8 must be multiples of 15. Excluding that, and all other t, would give d = 9: N_V ≤ 4, or 9 or 17, with both lattices, and no anomaly input. This is the best next step.
- d = 7, N_V = 15: not touched by XX.

## 6. Strength

- XX makes good use of finite volume: one prime at a time is a clean argument, and it turns a statement on ranks into one on lattices. It is the best part of the chain.
- The weight lies on B1, on B3 at finite coupling, and on Γ having finite index. Finite index is what makes *all* cusps ten-dimensional limits. A sceptic will say that this is most of duality.
- For a mathematician steps 1 to 6 are standard (genus, strong approximation, Kneser neighbours).
- XX fixes L, hence the local moduli space and the possible gauge algebras. It does not fix Γ, the massive spectrum or the theory.

## 7. Ratings

| | Rating |
|---|---|
| XX alone | 5.5 |
| WW + XX | 6 |
| NN + OO + PP + RR + SS + SS′ + TT + WW + XX | 6 |

Removing N_V = 10 in d = 9 without parity would make the d = 9 statement complete above the threshold: 6.5. Above 7 one would need finite volume derived rather than assumed, or a prediction that differs from the known list.
