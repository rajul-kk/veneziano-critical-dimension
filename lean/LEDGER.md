# What is proved by machine, and what is not

Check everything: `python -B -X utf8 prove.py check` in this folder. Search for a proof of one statement: `prove.py try "(x : ℝ) : 0 ≤ x ^ 2"`.

| Mark | Meaning |
|---|---|
| Lean | proved in Lean, with only its three standard axioms. The link from physics to the hypotheses is not covered |
| computed | exact computation in Python, no formal proof |
| by hand | argument on paper, reviewed as stated in the document |
| quoted | theorem from the literature |
| assumed | physical assumption |

## The chain from the F⁴ equation to the charge lattice (`tendim/`)

| Step | Status |
|---|---|
| Finite volume (B1), charge lattice (B2), one W boson (B4) | assumed |
| ZZ steps 1 and 2: no singlet six-point vertex, symmetric five-point vertex | by hand, uses quoted tables |
| ZZ steps 3 and 4: what exchange can add | by hand |
| ZZ step 4: no traces of F, no separate dilaton term | computed (`independent/attack98/check.py`) |
| ZZ step 5: t = (10 − k)/4 from the algebra of so(N,k) | `zz_closure` (Lean) |
| ZZ step 5: relations between α, β and γ | computed (`equation.py`, N = 2, k = 1 to 6) |
| ZZ step 5: the three coefficients | `zz_coefficients` (Lean) |
| SS′ steps 1, 2 and 4: region, W bosons that count, reflections | by hand |
| SS′ step 3: averaged equation | by hand and computed (`bound.py`) |
| SS′ Lemma 3, types D, B, C, BC: A = (32 − 2N)B, N ≤ 16 | `pair_sum` (Lean), `rank_relation` (Lean), `rank_le_sixteen` (Lean) |
| SS′ Lemma 3, type A of rank at least 2 | `root_sum_a` (Lean), `no_type_a` (Lean) |
| SS′ Lemma 3, E6 and E7 | `no_e7_e6` (Lean), exact integers |
| SS′ Lemmas 1, 2 and 4 | by hand |
| TT: the charge condition | by hand and computed |
| TT: the ranks it allows in d = 9 and 8 | `tt_ranks` (Lean) |
| WW: second cusp | by hand; strong approximation quoted; one neighbour lattice computed (`ranks.py`) |
| XX steps 1, 4 and 5: change of cusp, splitting, unimodularity | by hand |
| XX step 3: ℓ = 1 from ℓ⁴ = 1 | `xx_scale` (Lean) |
| XX step 6: uniqueness of even unimodular indefinite lattices | quoted |
| YY Part 1, step 3: no new roots for m ≥ 5 | `yy_no_new_roots` (Lean); root counts for m ≤ 30 computed (`ninerank.py`) |
| YY Part 2, step 1: 5 divides the index | `yy_five_dvd` (Lean) from the listed cases; the list of cases by hand and computed |
| YY Part 2, step 3: dimensions modulo 5 | `yy_dimensions` (Lean) from the inequalities |
| YY Part 2, steps 2, 4 and 5: congruence subgroup, reflection groups | quoted and by hand |
| YY Part 2, step 6: contradiction | by hand |
| YY′ step 2: 5 divides the index for shifts of rank 2 | computed, all subsets (`independent/attack99/check.py`) |
| YY′ step 5: the reflection group | dimension 9 computed, 12 and 13 by hand |
| YY′ other steps | by hand; Kneser's theorem quoted |

## The gluon paper (`paper/main.tex`)

| Step | Status |
|---|---|
| Counting rule, planar non-tachyonic poles, growth, reflection | assumed |
| Theorem 3.1, steps 1 to 4: from amplitudes to `u`, `v` as functions of two variables | by hand; the ratios in step 4 `Gluon.four_point_ratios` (Lean) |
| Theorem 3.1, step 5: `u` factorises | `Gluon.u_factorises` (Lean), `Gluon.u_ratio` (Lean); the zero at 0 by hand |
| Theorem 3.1, step 6: functional equation and its solution near 0 | `Gluon.slot_determinants` (Lean), `Gluon.functional_equation` (Lean), `Gluon.sine_of_functional` (Lean) |
| Theorem 3.1, step 7: the recursion | `Gluon.recursion_solved` (Lean) |
| Proposition 3.3: elimination at four points | `Gluon.eliminate` (Lean); the rest by hand |
| Lemma 4.1 | `Gluon.soft_relation` (Lean), `Gluon.soft_transfer` (Lean), `Gluon.soft_count` (Lean); the soft limit and the induction by hand, counts for n ≤ 7 computed |
| Determinant of F | by hand from a quoted theorem; n = 5, 6 computed |
| Corollary 4.3: where det F is finite and not zero | `Gluon.det_regular` (Lean) |
| Growth lemmas, bounds on Δ | by hand; Phragmén-Lindelöf and Hartogs quoted |
| Section 5.4: from the bounds to the powers 1/z, 1, z | `Gluon.laurent` (Lean) |
| Section 5.5: rigidity for D ≥ 5 | `Gluon.invariant_form` (Lean), `Gluon.rigid` (Lean) |
| Section 5.6: D = 4 | n ≥ 5: `Gluon.pairs_generate` (Lean), `Gluon.scaling_in_orbit` (Lean); n = 4, 5 poles and regularity of Δ by hand |
| Lemma 7.4, step 5 | `Gluon.four_leg_relations` (Lean) |
| Proposition 7.6 at n = 4 | `Gluon.w_four` (Lean) |
| The rest of Theorem 1.3 | by hand |
| Corollary 6.1: gravitons as a double copy | by hand from Theorem 1.1 and the quoted KLT formula |

## Gluons and amplitudes

The older files `Veneziano.lean`, `Spectrum.lean` and `Forced.lean` are described in [RESULTS.md](../RESULTS.md), section "Checked in Lean 4". The main gluon theorems (34, 35, 39, 43) are by hand, except for the steps in the table above. Only the algebra of Theorem 28 and parts of Theorems 13 and 48 are in Lean.
