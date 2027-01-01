# Hostile reading of Proposition AA (tendim/ROBUST.md, lines 36 to 53) and `floor()` in tendim/robust.py

**Overall.** No fatal error. The inequality, its normalisation and the integral are right. Three proof steps need a sentence each. The serious fault is in the reading: the crossing time is not used in the proof, and the condition λ₁√γ ≥ 1 that is said to link the two is not needed for a positive floor. So "a crossing time up to 22 percent too short cannot remove the attraction" is true but empty.

Computed: `check.py` (half a minute). Everything else is argued by hand and marked so.

| point | verdict |
|---|---|
| 1 dispersion relation | repairable gap (one sentence) |
| 2 bound on residues | survives; justification missing (one sentence) |
| 3 square, orderings, region | survives |
| 4 sum rule, P² = 0, alternative | repairable gap (I3 missing, or average) |
| 5 number | survives; constant is 2π³/45 = 1.378, not 1.377 |
| 6 crossing time | wording (serious: the link is overclaimed); the arithmetic survives |
| 7 novelty | survives (small; method known, no source found for the number) |

## 1. Dispersion relation (line 47): repairable gap

Argued.
- X4 gives A ~ a^{1−c} at fixed c. With t₈F⁴ ~ a² that is M ~ a^{−1−c}. So M → 0 for c > 0 and no subtraction is needed. Only M → 0 is used, not the slope.
- The massless term is exactly 1/(ac), because S gives Res_{a=0} M = 1/c for all c.
- Large c is not needed: the relation is used only for 0 < c ≤ λ₁.
- *Gap.* Line 48 uses Σ ρ_λ(0)/λ = γ. This is the relation at c = 0, where M has its own pole, and its convergence is not shown. "At fixed c ≥ 0" is wrong at c = 0 as written. The repair is in Theorem Y, step 1: at c = −ε, M still decays and ρ_λ(−ε) ≥ ρ_λ(0) ≥ 0, so Σ ρ_λ(0)/λ ≤ γ. Only ≤ is needed.

*Repair:* write "c > 0" in line 47, and in line 48 "Σ ρ_λ(0)/λ ≤ γ (step 1 of Theorem Y, from c = −ε)".

## 2. |ρ_λ(c)| ≤ ρ_λ(0) (line 48): survives

Argued. At a = −λ the momentum transfer is −c, the third variable is λ − c, and cos θ = 1 − 2c/λ. So 0 ≤ c ≤ λ is the physical range. Forward is c = 0, where the residue is a norm; c = λ is backward, the signed overlap σ_λ.
The prefactor does no harm. Choose polarisations null and orthogonal to all momenta, ε₁ = ε₂ = ε and ε₃ = ε₄ = ε̄. Then t₈F⁴ is a positive constant times λ², independent of the angle. The rest is Σ (positive) × Gegenbauer polynomials of the remaining directions, each at most its forward value. The massless level is only in 1/(ac), and λ ≥ λ₁ > 0 in the sum. The sign of γ is right: M = 1/(ac) − π²/6 + … for the string.
Computed: for the string at levels 1, 2, 3, 5, 10, 20 the maximum of |ρ_m| on [0, m] is 1/m = ρ_m(0) to 6 digits. The SO(9) coefficients are ≥ 0 to rounding (more than needed: with fixed polarisations the group is SO(7), and the bound uses only that a Gegenbauer polynomial is largest forward, in any dimension). Outside the range the bound fails quickly (factor 24 at m = 5, c = 7.5), so the restriction c ≤ λ₁ is really used.

*Repair (one clause):* "t₈F⁴ is a positive constant for polarisations orthogonal to the scattering plane".

## 3. The region and the square (line 49): survives

Argued.
- If ac < 1/γ then min(a,c) < 1/√γ ≤ λ₁, so step 2 applies. Elsewhere the bound is |M| ≥ 0. M is real for a, c > 0, since all poles are at a, c ≤ 0. Squaring is safe because the maximum with 0 is taken.
- Colour: with T₁ = E₁₂ and T₄ = E₃₄ the pair in the cut has the matrices E₂₃ and E₄₁ and no other. So one ordering A(1,Y,4,X), its poles in a and c only. No M(a,c)M(c,a) term can arise, and M is symmetric anyway. X and Y have different colours, so the whole sphere counts and there is no factor ½. The SU(N) 1/N terms vanish, since [T₁,T₂] and [T₃,T₄] have zero trace with each other.
- The sum over the 16 × 16 states gives S⁴M², independent of helicities. This includes gluinos (assumption S).
- At P² = 0 with T₂ = T₁†, T₃ = T₄† and equal polarisations every cut is Σ|A|² ≥ 0, in t and in u.

## 4. The sum rule (lines 38, 40, 49): repairable gap

Argued.
- Convergence. The floor function gives Im A/t² ~ S at small S and ~ S^{−3} at large S. So ∫ dt Im A/t³ converges at both ends in D = 10. Im A ~ t³ at the threshold makes c(0), the coefficient of z = t², well defined despite the massless cut (the next term is of order |z|^{3/2}).
- *Gap.* "There is a massless spin-2 pole or" does not follow from the list in line 38. I3 is missing. Without it c(P²) could diverge in another way, for example like ln P². And I2 at P² = 0 already assumes that A exists there, which is the second alternative.
- I2 at P² = 0 also forbids a constant term of order t² by hand (double-trace F⁴ in the tree). This is fair but is the real input; the point-particle loop violates it.

*Repair, either one:* (a) add I3 to line 38 and write "Either A has a massless pole at P² = 0, which is spin 2 by step 6 of Theorem I, or …". (b) Better: use only I2 for P² > 0 and the average of Theorem I step 2. All cuts are positive on average, and the massless cut restricted to ε < S < Λ is continuous at P² = 0. So lim inf ⟨c⟩ ≥ the floor with no assumption at P² = 0. With I3 the alternative then follows.

## 5. The number (lines 42, 51): survives, last digit wrong

Starting point, argued: Im A = ½ g⁴S⁴ ∫dΦ₂ M². It rests on two inputs.
- A gluon state of unit norm has colour matrix E/√2 when tr T^aT^b = ½δ. So the one surviving ordering gives g² times the colour-ordered tree. Check: exchange of one gluon gives 2g²(S/a)·½ = g²S/a, which is g²S²/(ac) at c ≈ S.
- The sum over the 16 × 16 states of the pair gives S⁴M² in the forward direction (standard result for maximal supersymmetry, quoted).

Computed from there with D = 10 phase space (Ω₇ = π⁴/3, k = √S/2), without the project's constants:

c(0)/(α'κ²_min) ≥ (2π²/3) ∫∫ da dc (ac)³ M²/(a + c)³.

The prefactor of `floor()` agrees exactly. With p = ac the floor is elementary:

**(2π²/3)(π/16) ∫₀¹ p^{−1/2}(1 − p)² dp · 1/√γ = (2π³/45)/√γ = 1.37806/√γ.**

| quantity | file | here |
|---|---|---|
| constant | 1.377 | 1.3781 |
| at γ = π²/6 | 1.07 | 1.0745 |
| string trees | 2.06 | 2.0604 |

`robust.floor` gives 1.37697 because its grid starts at S₀ = 10⁻³: the piece left out is (π²/9)S₀ = .00110, the whole difference. For a lower bound the error is on the safe side. In physical units the floor is g⁴/(46080 π⁴ α'√γ). α' drops out as claimed: α'²γ is the F⁴ coefficient.

Tests of M ≥ 1/(ac) − γ on a grid over all a, c > 0 with ac > 10⁻⁶ (computed). Non-string examples: positive mixtures of string functions of slopes s ≥ 1, M_s = s²Γ(sa)Γ(sc)/Γ(1+sa+sc). They obey S, X4 and positive norms (not N).

| slopes (weights) | λ₁√γ | violated | true value | floor |
|---|---|---|---|---|
| 1 | 1.28 | never | 2.060 | 1.074 |
| 1, 2 (½, ½) | 1.01 | never | 1.448 | .680 |
| 1, 2 (.9, .1) | .73 | never | 1.922 | .942 |
| 1, 5 (.98, .02) | .31 | never | 2.004 | .883 |

The last two violate λ₁√γ ≥ 1 and still respect the full floor. This is not an independent test of the inequality: for such mixtures it follows from the string case by scaling and linearity. It does show that the condition is not necessary.
A caution on units: with 16 supercharges the string's own pole is 2κ²_min (FORCE.md, n = 2), and the table of Proposition Z is for the bosonic tower alone from S = 3.5. So 1.07 and 2.06 must not be compared with .54 to 1.16.

## 6. The crossing time (lines 36, 51, 53): wording, serious

*Arithmetic (survives).* √6/π = .7797, so τ ≥ .78 is right, given N and the delay condition. The linear program at τ = .7 gives √(.637 π²/6) = 1.02 ≥ 1. Neither N, nor C₀ with e^{−πτ|Im a|}, is listed in line 38. The proposition does not use them; line 51 does.

*The condition is an artefact.* Step 2 holds wherever min(a,c) ≤ λ₁, whatever γ is. Dropping the rest of the region gives, with no condition,

**c(0) ≥ (α'κ²_min/√γ) F(x), x = λ₁√γ, F(x) > 0 always.** (computed)

| x | ≥ 1 | .9 | .78 | .5 | .25 | .1 | .01 |
|---|---|---|---|---|---|---|---|
| F(x) | 1.3781 | 1.3779 | 1.375 | 1.299 | .948 | .460 | .049 |
| F(x)/x (floor at λ₁ = 1) | 1.38 | 1.53 | 1.76 | 2.60 | 3.79 | 4.60 | 4.93 |

So with λ₁ = 1 nothing happens at τ = .78, nor at any τ. The floor for smaller γ is larger, not smaller. Even c(0) > 0 without a number needs only I1 and I2.

*The link points the other way.* The delay gives a lower bound on γ, while the floor falls with γ. So the crossing time limits how strong this floor can be and gives no lower limit on the attraction. Under the listed assumptions γ is not bounded: slopes 1 and s with weight w give γ = (π²/6)(1 − w + w s²), as large as one likes, and the floor goes to zero. Line 53 admits that no upper bound on γ was derived. The title of the section, "The condition … is what a crossing-time error could spoil", "cannot remove the attraction" and "the tie to the crossing time" (new part) all say more than this.

*Rest of the chain.* I1, I2, c(0) and the other cuts assume neither τ = 1 nor string trees: only the massless pair is computed, the rest is positive. "Without string trees" is fair. κ²_min is only a unit here and should be called that.

*Smallest repair.*
- Line 40: drop the condition. Steps 2 and 3 stay true if γ is replaced by any larger number, so use max(γ, 1/λ₁²). This gives, always, **c(0) ≥ (2π³/45) α'κ²_min · min(λ₁, 1/√γ).** F(x) above is the sharper form, and F(x) ≥ 1.378 x there as it must be.
- Line 51: replace the first four sentences by "The crossing time is not used in the proof. It enters only through γ ≥ τ²π²/6, which limits the floor from above. With integer levels the floor is at least 1.378 α'κ²_min · min(1, 1/√γ) for every τ."
- Title: "A floor on the attraction from the F⁴ coefficient". Line 53: remove "and the tie to the crossing time".

## 7. Novelty: survives, small

Short search, abstracts and search excerpts only.
- Forward dispersion relations with calculable light loops as a positive part: [2011.00037](https://arxiv.org/abs/2011.00037) (arcs), [2112.12561](https://arxiv.org/abs/2112.12561), [2212.04975](https://arxiv.org/abs/2212.04975). Method known.
- Bounds on the open-string tree with 16 supercharges and the F⁴ coefficient: [2310.10729](https://arxiv.org/abs/2310.10729), [2406.03543](https://arxiv.org/abs/2406.03543), [2601.11705](https://arxiv.org/abs/2601.11705), [2610.27084](https://arxiv.org/abs/2610.27084).
- Not found: M ≥ 1/(ac) − γ at spacelike transfers fed into the one-loop double-trace sum rule. It is a three-line consequence of known tools. Not trivial in the sense of empty: the number and its dependence on γ are real. A small result; the file's estimate of 2.5 to 3 is on the high side for this part (2 to 2.5).

## Limits of this review

The averaging repair in point 4(b) is argued, not computed. The rest of ROBUST.md (Proposition Z, linear program) was read, not checked. The papers were not read in full.
