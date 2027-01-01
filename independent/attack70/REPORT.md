# Hostile review: "One vector per level" (EXCHANGE.md)

Scripts here: `regge_weight.py`, `toy_g.py`, `toy_loop.py`, `small_u.py`, `rate.py`. **V** = computed by me, **H** = argued by hand, **R** = their code or profiles rerun. x = n/S, y = m/S, u = nm/S, T = -q².

**Verdict.** The conclusion survives as a numerical and heuristic statement: pairs fixed by six-gluon residues give a finite part of the sum rule. Nothing fatal. The stated reason needs repair in two places: the state v_q is the wrong state for most of the loop at large S, and "Im A of order S because Σκ_m converges" is not what the argument gives. The second error is harmless, because far less is needed. The first leaves the asymptotic claim without a derivation; an exact toy calculation replaces part of it and still shows a fast fall.

| # | finding | severity |
|---|---|---|
| 1 | v_q is valid only for nm ≪ S; the loop at large S sits at nm ≳ S. The formula is then too low, by a factor that grows | serious |
| 2 | rows are not O(S) but grow like S ln S; "each a multiple of S" is wrong | serious for the text, harmless for the conclusion |
| 3 | "κ_m falls faster than 1/m" is not shown and probably false up to logarithms; it is also not needed | serious for the text, harmless for the conclusion |
| 4 | g_n at fixed q²/n falls exponentially (missing from the note, helps it) | positive result, not a full proof |
| 5 | wording and labels | minor |

## 1. The regime (serious)

*Place:* "The state", "Which q² the loop uses", "What is not proved" (4).

*Reason (H).* Take light-cone gauge along p₁. Gluon 4 has p₄⁺ = 0, but Y carries p_Y⁺ = (m+q²)/((1-x)p₄⁻). It multiplies X⁻, whose modes are L₋ₖ/p⁺, of size n on level n. The neglected term is of order (m+q²)n/S ≥ u. So exp(iq·X) needs u ≪ 1. It is not enough that m is fixed: at x = O(1) the correction is O(xm). The note lists only "both levels grow with S" as open. In fact the form fails there, and row m ≥ 1 is dominated by x = O(1).

*Evidence A: the weight (V, on their profile, S = 30).* The leading-Regge weight 4S²·S^(-2q²)Γ(q²)²N_nN_m, integrated over q² ≥ u, gives S² × (weight per pair) = F(u). F falls exponentially for u > 1, and the exact weight does not.

| (n, m) | (2,1) | (4,2) | (8,2) | (7,4) | (9,3) | (8,5) |
|---|---|---|---|---|---|---|
| u | .07 | .27 | .53 | .93 | .90 | 1.33 |
| exact | .316 | .284 | .379 | .500 | .565 | .591 |
| Regge F(u) | .304 | .186 | .123 | .073 | .076 | .046 |

Pointwise in the angle, exact and Regge agree within a factor 1.5 on 27 percent of the loop at S = 16 and 18 percent at S = 30. Caution: replacing S by S-n-m in S^(-2q²) removes much of the gap at these energies. So A shows that the regime is wrong, not by itself that the state is wrong.

*Evidence B: their own table (R).* The error (predicted minus measured) follows u and does not vanish at fixed u: (3,3) at S = 16 (u = .56) -.048; (4,3) at S = 20 (u = .60) -.048; (4,3) at S = 16 (u = .75) -.103. "For a fixed pair the error vanishes" is true, but the loop does not live on fixed pairs.

*Evidence C: exact kept parts at high levels (V).* `toy_loop.py` uses the exact bosonic loop of `shortcut.py` (d = 25, M2 = 1.2) and my own g_n for that model. For u ≲ .3 the formula is good to 1 or 2 percent for m ≥ 1, an independent confirmation of the v_q idea in a second model. Along rays of fixed x and y (S = 14, 28, 42):

| ray | exact | formula | exact/formula |
|---|---|---|---|
| (3,3), (6,6), (9,9) | .948, .671, .396 | .911, .538, .258 | 1.04, 1.25, 1.54 |
| (3,2), (6,4), (9,6) | .967, .713, .445 | .954, .643, .370 | 1.01, 1.11, 1.20 |
| (4,2), (8,4), (12,6) | .936, .643, .389 | .904, .534, .279 | 1.04, 1.20, 1.40 |
| (4,1), (8,2), (12,3) | .922, .650, .425 | .904, .618, .405 | 1.02, 1.05, 1.05 |

At large u the formula is too low by a growing factor. That is the unsafe direction for this conclusion.

*What the true state looks like (H).* The total ∝ S² corresponds to two strings that swap halves at one point: gluon 1 is cut at a fraction σ, gluon 4 at σ', so x = σσ', y = (1-σ)(1-σ'), with flat weight in σ, σ'. Then q² = xm/(1-x) = nm/(S-n), close to its minimum. The string Y is a piece of gluon 1 glued to a piece of gluon 4. Classically this is a *two-gluon state* with the gluons along the beam. So one cannot assume an exponential loss in the bulk; it may be only a power, from the quantum mismatch at the cut. This picture is heuristic. It gives the size of the exact weights within about 1.3 to 1.7 for the pairs with m ≥ 1 in table A.

*Does the conclusion fall?* Not on the data. The exact kept part on all four rays still falls like level^(-1.0 to -1.3) between S = 28 and 42. The share "two" in the toy is .968, .694, .441 at S = 14, 28, 42 (formula .965, .677, .419), local slope -1.1. Any power is enough (point 3).

*Drift of q²/m to 0:* I tried to produce it and failed. The medians for m = 1 to 4 rise with S (m = 1: 2.11, 2.24, 2.38, 2.50, 2.69 at S = 12.5 to 30; m = 4: 1.08, 1.12 at S = 25, 30). q² < .3 m carries less than 1 percent of rows 1 to 5 where they are open. The flat law gives a median growing like (S/m)^(1/4). The massless pole at q² = 0 is harmless: the measure d⁸q beats 1/q⁴, and q² ≥ nm/S.

*Fix.* Say that v_q holds for nm ≪ S, that the bulk is not covered, that the formula is too low there, and cite an exact projection along rays. The rows "kept" for m ≥ 3 and the central shares .954 to .535 are estimates that err low. An exact superstring ray, e.g. (3,3) at S = 14 and (6,6) at S = 28, would be the best next test.

## 2. Rows grow like S ln S (serious for the text)

*Place:* "about S/4 rows each give a multiple of S", "six gluons give Im A of order S", not proved (1).

*Evidence (R profiles, V analysis).* d(S·Im A/S²)/d ln S of row m:

| m | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| S 16 to 20 | .131 | .128 | .159 | .227 | – |
| S 20 to 25 | .127 | .119 | .132 | .170 | .241 |
| S 25 to 30 | .125 | .113 | .120 | .136 | .172 |

This is a steady logarithm, about .12 per unit of ln S, not saturation. The flat law of point 1 gives a row density ∝ dx/(1-x), cut off at 1-x ~ 2√(m/S), hence c_m ∝ ln(S/m) with coefficient 2 × .042 = .084 (H). So c_m does not grow with m, it falls slowly, and Σ_m over S/4 rows is still ∝ S². Row 0 alone already gives S ln S. "S^{1+δ} would not change the conclusion" covers this, but the sentence "of order S" is wrong.

## 3. The logic, and what is needed (serious for the text, repair makes it stronger)

- *Containment and positivity:* correct (H). Each pair adds Σ|⟨X,Y|A⟩|² at P² = 0. Projecting both strings is at most projecting Y. (gluon, any) is row 0 with κ₀ = 1. Equal levels: either string can serve. The inequality is exact if κ_m is the exact lower projection in row m; with g_m(q²) it is only an estimate (point 1).
- *"κ_m fall faster than 1/m":* not in the numbers. κ₃ to κ₇ at S = 30 are .818, .683, .573, .485, .417, local powers .63, .79, .91, .98. The steep fall is that of g at q² = 1.2 n, not of κ_m.
- *Asymptotically it is doubtful (H).* Pairs with nm ≲ S are in the regime where v_q is right. They have q² = O(1), where g falls only like a small power or a logarithm. Their share of row m is about C/(m c_m), with C = .16 (u < 1) or .22 (all u), from `small_u.py`. So even with exponential g_n at fixed q²/n, κ_m cannot fall faster than about 1/m times a slow factor. Then Σκ_m c_m is at best marginally convergent.
- *Not needed.* If κ_m ≤ C m^(-ε) uniformly for m ≤ S/4, any ε > 0, then Im A_six ≤ C' S^(2-ε) ln S and ∫dS Im A/S³ converges. Even (ln m)^(-1-ε) with bounded c_m is enough. Replace "faster than 1/m" and "of order S" by this. Uniformity in m still has to be assumed; in the bulk only point 1, C speaks for it.

## 4. Law for g_n at fixed q²/n (V + H)

- `toy_g.py`: the bosonic string with tachyons in place of gluons, done exactly through harmonics. It has the same exponents as `reggeon.py`; only finite polynomials from polarisations differ. Checks: g₂ = 1, all harmonics absent from S₂ are absent from the overlap, g ≤ 1.

| n (9 space dims) | 16 | 24 | 36 | 54 | 80 |
|---|---|---|---|---|---|
| q² = n | .4145 | .2352 | .1023 | .0304 | .0055 |
| local power | – | 1.40 | 2.05 | 3.00 | 4.35 |
| q² = .1 n | .966 | .867 | .700 | .485 | .278 |

- *Law:* g_n ~ e^(-r n) up to powers. The harmonics that matter have l ~ √n ≪ n, where the Gram matrix is flat up to powers. So r = -max over directions of (1/n) ln(|f|²/N). From the exact coefficients at n = 6400:

| q²/n | .02 | .05 | .1 | .25 | 1 | 1.2 | 2.5 | 10 |
|---|---|---|---|---|---|---|---|---|
| r | .0055 | .0126 | .0206 | .0358 | .0597 | .0623 | .0701 | .0771 |

Slopes of the projection between n = 54 and 80: .0215 at .1, .039 at .25, .066 at 1, tending down to r. The superstring data (q² = n: .105 per level between 16 and 19, still falling) fit the same r with an extra power.
- So for v_q the fall is faster than any power for ever, and r → 0 only as q²/n → 0. **Not a proof:** the step "only l ≪ n matters" is numerical (mean l = 25 at n = 80). It does not help in the bulk, where v_q is the wrong state.
- At fixed q² the toy falls slowly too: power .03, .15, .44 at q² = 2, 4, 8 (n = 24 to 48).

## 5. The formula (holds)

- *Rederived (H):* the exchange vertex is (K·∂X)^(1-q²) e^(ik_R·X) in the toy, with K·k_R = 0. It gives norm [wⁿ](1-w)^(-2q²) = Γ(n+2q²)/(n!Γ(2q²)) and overlaps [wⁿ](1-w)^E(1-K_c w)^(-q²) up to finite shifts, with E as in `reggeon.py`.
- *Levels 1 and 2:* `reggeon.py` gives g = 1 for both polarisations (R), as it must, since the missing 126 at level 2 cannot be made from v_q.
- *Level 3:* averaged g₃ for (3,0) at S = 20 is .91172; the covariant code of attack69, with no light cone and no Fock space, gave .91140. I did not redo level 3 with brute-force oscillators, and the polarisations par and perp were not separated by an independent method.

## 6. Wording (minor)

1. "Near threshold the formula is too low, by up to .1": it is .114 for (3,3) at S = 12.5, a row left out of the table. And the cause is u, not only the threshold.
2. "for q² = n from .55 to 1.80" is polarisation along q; the average gives .64 to 1.83.
3. "share 1.000, .993, .975, .945" are called "the bound itself". They use g_m from the formula, so they are estimates of the bound. True for .911 as well.
4. RESULTS.md, line 127: "by a Regge argument with numerical input up to level 19 (not a proof)" is honest about proof but hides that the Regge form does not cover the levels that carry the loop at large S. Suggested: "numerical evidence and a heuristic argument point to a finite part of the sum rule; the Regge form used is valid only when the product of the two levels is small against S".
5. The title "strong evidence" should be "evidence".
6. "The same reasoning should hold for S_k": drop or mark as a guess; no number supports it.

All other numbers checked agree with the scripts: g_n(1.2 n), the error table, κ_m and rows at S = 16, 20, 25, shares at S = 12.5 to 30, extrapolated parts .133 and .248, and .842/.847 (from their saved output only).

## Not checked

Levels 5 to 19 of the grid by another method (only levels 1 to 4 and 6 rerun at the default q² values); exact superstring pairs beyond level 5; the toy beyond S = 42 or with other gaps at that energy (d = 10, M2 = 1.2, S = 28 was run: exact .602, formula .662, where the formula is too high, probably because off-sheet strings are missed); the flat law of point 1 beyond the comparison given; prior-work statements.

*Rating:* 2.5, if points 1 to 3 are repaired.
