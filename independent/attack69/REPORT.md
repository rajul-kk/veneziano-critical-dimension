# Hostile review: two gluons in the superstring loop (EXCHANGE.md, "no verdict" section)

Own scripts, nothing imported from `tendim/`: `counts.py` (group theory plus brute-force rank; seconds, level 3 a few minutes at most), `kept.py S n [samples] [angles]` (kept part of (n, gluon) from covariant correlators; 1 to 3 minutes).
**V** = verified by my code, **H** = argued by hand, **R** = only their code rerun.

**No fatal and no serious error in the numbers.** All five counts are right. Two kept fractions below 1 were reproduced to 5 or 6 digits by a different method, one of them in closed form. What needs repair is wording: one "only if" is stronger than its argument, and the suggested next step answers a different question.

| claim | verdict | worst issue |
|---|---|---|
| 1. counts 8, 128, 1026, 4672, 16260, 46530 | holds | none |
| 2. X, Y in S₂ is the right projection | holds as "fixed by reading residues"; not shown that six gluons fix no more | minor |
| 3. kept fractions and averaging | (2,0) and (3,0) hold; pairs with both levels massive only rerun | minor |
| 4. bounds in the share table | hold; S = 9.5 and 12.5 rechecked, 16 almost, 20 and 30 not | minor |
| 5. (gluon, any) and the "only if" | numbers hold; conclusion overstated | minor to serious |
| 6. fermionic cut strings left out | harmless for the question; "the loop" is ambiguous | minor |
| 7. wording | three repairs | minor |

## 1. The counts: hold (V, H)

*Method.* The level-n residue of the four-gluon tree is t₈F⁴ × (t+1)…(t+n−1). As a form on (direction, two polarisations) t₈F⁴ is the level-1 residue, a sum over the states 44 + 84. The polynomial is Σ c_l Y_l·Y_l over SO(9) harmonics with l ≤ n−1, l ≡ n−1 mod 2. So S₂(n) is the span of v(n̂,ε₁,ε₂) ⊗ Y_l(n̂) over the l with c_l > 0. Multiplicities are bounded by Frobenius reciprocity with 8⊗8 = 1 + 28 + 35 of SO(8), and by the exchange parity.

| level | irreps of SO(9), as rows of the Young diagram | sum |
|---|---|---|
| 1 | [2], [1,1,1] | 128 |
| 2 | [1], [3], [1,1], [2,1], [2,1,1] | 1026 |
| 3 | [0], [2], [4], [1,1,1], [2,1], [2,2], [3,1], [3,1,1] | 4672 |
| 4 | [1], 2×[3], [5], [1,1], [2,1], [2,1,1], [3,1], [3,2], [4,1], [4,1,1] | 16260 |
| 5 | [0], 2×[2], 2×[4], [6], [1,1,1], [2,1], [2,2], [3,1], [3,1,1], [4,1], [4,2], [5,1], [5,1,1] | 46530 |

- This count is an upper bound. Their rank of explicit states is a lower bound. They agree, so levels 4 and 5 are settled too. The old values 16215 and 46126 are excluded.
- Brute force: the rank of the residue matrix on random real two-gluon states is 128, 1026, 4672 at levels 1, 2, 3 (300, 1300, 5000 samples). The spectrum drops from 1.7e-2, 7e-4, 6e-5 to below 3e-16, with no negative eigenvalue.
- **Level 3 depends on D = 10.** There c₀ = 0 exactly, because (t+1)(t+2) ∝ 9x² − 1 is a pure l = 2 harmonic in nine dimensions. With c₀ > 0 a second [2] would appear and the count would be 4716. Worth one sentence in the note.
- **Ordering and parity.** The other order gives −(−1)ⁿ times the same vector (step 1 of Theorem T). Allowing both orders does not change S₂. The parity does matter for the count: it removes half of the sections, and that is built into the residue.

## 2. Is S₂ × S₂ the right set? Holds for residues (H)

- The two-pole residue of the six-gluon tree in the order (1, cd, 4, ab) is Σ ⟨cd|Y⟩ A(1,Y,4,X) ⟨X|ab⟩. It fixes exactly the projection of A on S₂ ⊗ S₂.
- (gluon, any): Σ_Y |A(1,Y,4,g)|² is a six-gluon residue, with (4, g, 1) on each side. Correct.
- X in S₂ with Y any: the same sum needs 1, 4 and two gluons on each side, which is eight gluons. Overlap with Y in S₃ needs seven. So residues of six-gluon trees do not reach these pairs.
- **Gap (minor).** This shows what six gluons fix *by residues*. It does not show that they fix nothing else. Crossing, growth and positivity on mixed trees could still bound the rest, just as W and P do in Theorem T. The note never says so.

## 3. Kept fractions: hold where tested (V)

*Closed form for (2,0).* The missing 126 at level 2 is the state E·ψ⁵ (a five-form, dual to the four-form). Only one contraction with gluons 1, 4 and g survives, and

Σ|A|² = (15/8) S² k² sin²θ B(1−T, 1−U)² after summing over g and averaging over the azimuth.

| S | 9.5 | 12.5 | 16 | 20 | 30 |
|---|---|---|---|---|---|
| (2,0) from this formula | .990421 | .995599 | .997989 | .998957 | .999657 |
| theirs | .990421 | .995599 | .997989 | .998957 | – |

(The denominator is the full (2,0) of `gluonloop.py`.)

*(3,0) from correlators.* `kept.py` uses real kinematics, computes ⟨two-gluon state|1 g 4⟩ from a covariant five-point function and inverts the Gram matrix of two-gluon states. No light cone, no Fock space, no closure under rotations by hand.

| pair, S | kept/S², mine | full/S² | ratio, mine | theirs |
|---|---|---|---|---|
| (1,0), 9.5 | 5.472748e-3 | 5.472777e-3 | .999995 | 1 |
| (2,0), 9.5 | 5.560775e-3 | 5.614596e-3 | .990414 | .990421 |
| (3,0), 9.5 | 5.287981e-3 | 6.024747e-3 | .877710 | .877711 |
| (3,0), 20 | 9.693735e-4 | 1.063610e-3 | .911400 | .911397 |

(1,0) tests the absolute normalisation. Too few angles give wrong values here (8 angles: 3.5% low at (1,0)); the numbers above use 20 or 28.

- *Averaging.* My script takes four explicit choices of ε₁, ε₄ and averages with ⟨(n·ε₁)²⟩ = 1/8 and ⟨(n·ε₁)²(n·ε₄)²⟩ = 1/80 on S⁷. These are the factors in `level`, and the agreement tests them.
- *Not checked independently:* any pair with both levels ≥ 2 or with n ≥ 4. (3,3) at S = 12.5 is .798702 on rerun (R). Its ingredients are tested: the space S₂(3), and the full trace (their two codes agree).

## 4. Share table: holds (H, V in part)

- *Positivity.* In physical kinematics a pair contributes Σ|⟨X,Y|A⟩|² for one ordering. Projection on S₂ ⊗ S₂ restricts the sum, so 0 ≤ kept ≤ full at every angle. S₂ is closed under rotations, so the projector is Lorentz covariant, and their complex null momenta give the same function. `kept.py` has manifest squares at real momenta and agrees.
- *Union.* "six" adds (gluon, X outside S₂) only; no double counting.
- *Arithmetic.*

| S | input | covered | two | six |
|---|---|---|---|---|
| 9.5 | rerun to level 3, table ratios for levels 4 and 5 | .940 | .869–.929 | .991 |
| 12.5 | rerun to level 4, table ratios for level 5 | .774 | .684–.910 | .957–.958 |
| 16 | rerun to level 4, (5,0) from the text, (5,1) to (5,3) guessed as .60 to .70 | .600 | .505–.906 | .847–.929 |

These match the table. With only the levels I reran (≤ 4) the bound for six at S = 16 is .795–.953, so the ".928" needs the level-5 ratios, which I did not rerun. Rows S = 20 and 30 were not checked.

## 5. (gluon, any): numbers hold, conclusion overstated

- Rerun of `gluonloop.py S 0`: .033547, .021011, .015715, .012671 at S = 9.5, 20, 30, 40 (R). The slopes follow from the table: −.579, −.640, −.678, −.705, −.731, −.748. The slope of 1/ln S at S = 40 is −.271, as stated.
- **Support the note misses (H, heuristic).** Summed over X, gluon 1 → g plus an open string exchanged at T, which meets gluon 4. The usual triple-Regge form with open intercept 1 gives Im A ~ S^{1+2T} ∫dM² M^{2(−1−2T)} ~ S. So Im A/S² should fall like about 1/S, and the slope should tend to −1. The measured slopes move that way. This is a better reason for a finite part than extrapolating the table.
- **Overstated:** "six gluons force gravity only if the pairs from S₂ × S₂ already do". What follows is: *this argument* (positive sum over pairs fixed by residues) gives gravity only if those pairs diverge. Another use of six-gluon data is not excluded, see claim 2. Serious if read as a statement about six gluons, minor if "by this argument" is added.
- "A fall like 1/ln S … would flatten" is fine. The exact border is not 1/ln S (1/(ln S · ln ln S) also diverges). Cosmetic.

## 6. Fermionic cut strings: harmless (H)

Gluon trees factorise only on bosons when the rest of the legs are gluons, so six gluons say nothing about pairs of fermionic strings. These add positively, and Theorem I needs only the bosonic tower. So they cannot hurt the question "do the known pairs diverge". They do change the denominator: with a fermion tower Im A/S² is about .075, not .043, and all shares would drop. The section says "bosonic cut strings only"; RESULTS.md does not.

**With 16 supercharges the test is a different one (H).** Then two gluinos make bosonic strings as well. Gluon pairs give 1 + 28 + 35 of SO(8) and gluino pairs the other 8 + 56, together all of 44 + 84. So S₂ becomes 128 ⊗ (sum of [l] with c_l > 0):

| level | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| gluon pairs | 1026 | 4672 | 16260 | 46530 |
| gluon or gluino pairs | 1152 (all) | 5632 | 21120 | 63360 |

The note proposes "a projection on whole supermultiplets" to decide the matter. That computes the second row, not S₂ as defined. It is an upper bound for "two". It would settle the stated question only if it came out finite. It also needs supersymmetry as input, which Theorem 43 avoids.

## 7. Wording

1. EXCHANGE.md, end of "(gluon, any) alone": add "by this argument" to the "only if" (claim 5).
2. EXCHANGE.md, "What would decide it": say that whole supermultiplets give a larger set (claim 6).
3. RESULTS.md: "six gluons fix at most 93 percent of the loop at S = 16/α'" should read "of the bosonic part of the loop", and "fix" means through residues. The number agrees with the table.
4. "Two gluons lose part of the loop from S ≈ 9.5 on, six gluons too" is wrong as a threshold: the loss starts as soon as (2,0) opens, at S = 2, and for six at (2,1), S ≈ 5.8. S = 9.5 is only the first energy computed. Minor.
5. "No verdict" is the right conclusion from the table. No overclaim there.

## What I ran

`counts.py 2`, `counts.py 3`; `kept.py` at S = 9.5 for n = 1, 2, 3 and at S = 20 for n = 3; `gluonloop.py` at 9.5, 12.5, 16 and with lowest level 0 at 9.5, 20, 30, 40 (S = 60 stopped at my own time limit, no result); `twogluons.py 3 9.5`, `twogluons.py 4 12.5 16`.

**Not checked:** level-5 ratios; ratios at S = 20 and 30 except (2,0) and (3,0) at 20; pairs with both levels ≥ 2 by an independent method; the "between .20 and .60" extrapolation; the leak test and rotated-frame test; the prior-work statement; the toy section and the proof of Proposition U beyond what claim 2 uses.
