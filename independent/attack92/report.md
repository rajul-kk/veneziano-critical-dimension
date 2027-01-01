# Attack on Theorem SS′ (`tendim/BOUND.md`)

Check: `python -B -X utf8 check.py` (35 s). **(C)** computed, **(A)** argued, **(Q)** quoted. Verdicts were formed before `attack91` was read.

**Result.** I could not break SS′. I found no counterexample, and the lemmas are right. The text needs repairs. The bound itself is known.

## 1. Verdicts

| Item | Verdict |
|---|---|
| Step 1, W massless on the whole locus | repairable (A) |
| Step 1, Meyer, finite index | survives (A) |
| Step 2 | survives (A) |
| Step 3, averaged equation | survives; replace its rotation argument (C) |
| Step 3, constants | repairable: B3 as written is false for heterotic strings (A) |
| Step 4 | survives (A) |
| Lemmas 1 to 4 | survive (A, C) |
| N_V = 26 − d: D16 or E8+E8 | survives (A, C) |
| B1 to B4 | honest; B2, B3, B4 need clarification |
| Counterexamples | none; tested theories pass (C) |

## 2. Steps

**Step 1.** The mass formula does not show that the state exists everywhere on Q_R = 0.
- *Repair:* the set where it does is open, since moving along the locus does not Higgs its SU(2). It is closed, since a limit at finite distance keeps the massless vector.
- Theta angles and frozen phases label components and do not change along the locus.

**Step 2.** For Q' = mQ₀, Q₀ primitive, the reflection gives Q₀² ≤ 2|det L| and m ≤ 2. So norms are bounded. |v_L| = |v_R| depends only on the radii, so Q' ∈ Λ^⊥ holds for all Wilson lines and B-fields at once.

**Step 3.**
- *Domain:* a compact nilmanifold, without boundary. Finite quotients do not matter.
- *Convergence:* F ~ |Q_R|^{2−k} at codimension k is integrable for every d.
- *Rotations:* rotating the k indices also changes the shape of the torus.
  *Repair:* no rotation is needed. For e, f in K only F_abcd, ΣF_abmm, ΣF_mmnn and the total scaling derivative occur, a closed system.
- *Result, all e, f and k = 1 to 6 (C):* at the scaling of the sources the Kaluza-Klein traces vanish and no homogeneous solution exists, so no logarithms either. For F(x), **left − right side = −∂_e∂_f(x²F).** A null charge in Λ tests the volume term independently.
- *Weights:* the average of Σ_n δ(n + q·A) is the density of allowed n, so w_q > 0 for every W. Kac-Moody level enters only through Q². O⁺ points add positive long-root terms.
- *Constants:* cδ_{(ab}δ_{cd)} does not solve the equation, so B3 fails for heterotic strings.
  *Repair:* allow moduli-independent terms. They scale as V⁰, the sources as V^{−1}, and drop out. The same removes S in d = 4.

**Step 4.** The reflection is a gauge symmetry for any spins and either root length, preserves L and fixes Λ. All reflections of the group are conjugate to W reflections, so root lines are W lines. If q and 2q both occur, both add positively to A.

**Lemmas.** Second method: x² | P exactly when the degree-6 harmonic part vanishes.
- *One component, rank ≤ 26 (C):* A1, G2, F4, E8, D16, and B/C/BC of rank 2 to 16 with A = (32 − 2N)B for N ≥ 3. Lemma 3 omits B2 (harmless).
- *Two, total rank ≤ 18 (C):* pairs from A1, B2, G2, F4, E8. Lemma 4 is right on rank, and B2 needs a suitable weight ratio.
- *Three:* none (A; C for ranks 1, 2, 4, 8).
- H3, H4 preserve no lattice. D2 and D3 = A3 are consistent.
- F4+F4 has rank 8, E8+F4 rank 12. BC16 needs A = 0, hence D16.

## 3. Known theories (C; lattices from memory)

| Theory | K | Roots, long density | Holds |
|---|---|---|---|
| heterotic | E8+E8, D16 | same | yes |
| CHL ℤ₂, d ≤ 9 | E8 | E8 | yes |
| CHL ℤ₂ or no vector structure, d ≤ 8 | D8 | C8, 1/4 | yes, A = 16B |
| CHL ℤ₂, d ≤ 7 | D4+D4 | F4+F4, 1/8 | yes |
| CHL ℤ₂, d ≤ 6 | D8*(2) | B8, 1/16 | yes, A = 16B |
| CHL ℤ₂, d ≤ 5 | E8(2) | E8 | yes |
| ℤ₃ triple, d ≤ 7 | A2+A2 | G2+G2, 1/27 | yes |

Three controls with other weights fail, so this is real evidence. Not tested: ℤ₄ to ℤ₆, 6d islands. For very small N_V the theorem is empty. II_{2,26} (d = 8, reflective) fails at the cusp D24.

## 4. Assumptions

- **B4** should say "a massless charged vector": O(2) is non-abelian without a W boson.
- **B2 in d = 4:** charges form L⊕L and W bosons can be dyonic. *Repair:* use the electric lattice; W charges lie on its rational rays.
- **B3** also needs F covariant under Γ. For d = 8, 9 the equation is not derived.
- **B1** carries most weight. Finite volume supplies a cusp, a ten-dimensional limit, where B3 becomes Green-Schwarz factorisation. It is not the conclusion in disguise, but excludes "intrinsically d-dimensional" theories by assumption. It is plausible: 2412.03640 argues for finite volume, or growth no faster than flat space (Q).

## 5. Novelty

- Bound: 1912.06144.
- [2306.07766](https://arxiv.org/abs/2306.07766), d = 8 (read in part): reflective lattices, N_V ≤ 26; above 18 excluded if they decompactify.
- **Not cited:** [2605.19002](https://arxiv.org/abs/2605.19002) (read in part): protected couplings, cusps and gauge enhancement fix the d = 8 theory with two vector multiplets. The closest method. It says R² couplings deform the Ward identities; SS′ should say why F⁴ is unaffected.
- **Not cited:** [1006.1352](https://arxiv.org/abs/1006.1352) (abstract): supersymmetry and anomalies exclude U(1)⁴⁹⁶ and E8×U(1)²⁴⁸. Lemma 1 is the counterpart.
- [2605.26212](https://arxiv.org/abs/2605.26212), [2611.00235](https://arxiv.org/abs/2611.00235): moduli spaces from the emergent string conjecture: no rank bound found.
- No proof for all d from F⁴ and one W boson was found.

## 6. Ratings

| | Rating |
|---|---|
| SS′ alone, repaired | 5 |
| NN + OO + PP + RR + SS + SS′ | 5.5 |

A clean conditional proof of a known bound from known parts. `attack91` gave 5.5 and 6; I rate lower because of 2605.19002 and 1006.1352.

*To raise it:* exclude N_V > 26 − d without W bosons; derive the reduced ranks (combine A = (32 − 2N)B with lattice densities); derive the equation for d = 8, 9 with R² couplings; derive finite volume.
