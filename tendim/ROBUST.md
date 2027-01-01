# What if the string rules hold only approximately?

Continues [EXCHANGE.md](EXCHANGE.md) and [FORCE.md](FORCE.md) (Theorem I). Checks: `python -X utf8 robust.py` (seconds). D = 10, one loop, notation of Theorem I. By hand, with numerical parts. Two hostile reviews (`independent/attack72`, `attack73`); this text is the version after repair.

**In one paragraph.** The graviton survives small errors. If the trees of the gluon tower differ from the string's by a relative error δ < 1 at high energy, there is still a massless spin-2 particle, and the bound on its strength drops only by (1 − δ)². What must be exact is the power of the growth with energy: if it is lower by η, the spin-2 state gets a mass² of 2η/α'. If only finitely many pairs of strings are known, no graviton follows, only a finite attraction.

## Gravity with errors

Let κ²_min = g⁴/(2¹¹π⁷α'²), let A be the amplitude of Theorem I and A_v the part with string trees for the gluon tower. The averaged coefficient ⟨c⟩ of step 2 there is a sum over intermediate pairs, spins and energies t of positive weights times |tree|². So ⟨c⟩^{1/2} is a norm ‖·‖ on the set of trees A(1,Y,4,X).

**Proposition Z₁.** *Assume I1 to I3 (I2 in the form of FORCE.md with control near P = 0). Let the actual trees be the string's plus an error e with ‖e‖ ≤ δ‖string‖ + (finite) as the averaging width λ → 0, δ < 1. Then there is a massless spin-2 singlet with*

**κ² ≥ (1 − δ)² κ²_min.**

*Proof.* By the triangle inequality ⟨c⟩^{1/2} ≥ (1 − δ)⟨c_v⟩^{1/2} − (finite). By step 4 of Theorem I ⟨c_v⟩ ≥ κ²_min⟨1/P²⟩ → ∞. Steps 5 and 6 are unchanged. ∎

So errors at any finite energy do not matter, and errors at high energy matter only through δ. The error is measured in the sum over all heavy pairs, not in four-gluon scattering, and we have no way to infer δ from four gluons.

**A changed power.** If instead the tower's part grows like t^{2 − η − α'P²/2}, its pole moves from P² = 0 to P² = −2η/α', with the same strength. That is a spin-2 state of mass² 2η/α' for η > 0, and its part of c(0) is α'κ²_min/(2η). The change is continuous. For η < 0, I2 is violated. For growth like t²(ln t)^{−p} with 0 < p ≤ 1, c(0) diverges more weakly than a pole, and neither a massless particle nor a bound follows.

## Gravity from finitely many pairs

**Proposition Z.** *Assume I1 and I2 also at P² = 0, and no massless pole. If the trees A(1,Y,4,X) of a set S of pairs are the string's, then the coefficient c(0) of t² in A at P² = 0 is at least their part, (2/π)∫dt Im A_S/t³. For all pairs with (M_X + M_Y)² ≤ T this is κ²_min(α'/2)[ln(α'T) + O(1)]* (O(1) is seen numerically and expected from Regge behaviour; it is not proved).

*Proof.* In z = t² the twice-subtracted sum rule reads c(0) = (1/π)∫dz Im A/z² = (2/π)∫dt Im A/t³. Every pair adds a positive amount. For the tower Im A_v/t² tends to (π/4)α'κ²_min, because the trajectory t^{2−α'P²/2} gives the pole κ²_min/P². ∎

c(0) in units α'κ²_min, all energies up to T (reviewer's sums from zero energy, `independent/attack72/low.py`):

| α'T | 3.5 | 5 | 9.5 | 12.5 | 30 |
|---|---|---|---|---|---|
| all tower pairs | 1.25 | 1.45 | 1.80 | 1.95 | 2.42 |
| pairs fixed by four- and six-gluon trees | 1.25 | 1.45 | 1.80 | 1.94 | 2.27 |
| two gluons alone | 1.17 | 1.26 | 1.32 | 1.33 | about 1.34 |

The value of order one is mostly the ordinary two-gluon cut and says nothing about gravity. The sign of a graviton is the growth with ln T, and in the second row it is flattening. An earlier version of this file left out energies below 3.5/α' and read the rest as an attraction due to six gluons. That was wrong. This bounds an attraction, not the mass of a particle.

## A floor on the attraction from the F⁴ coefficient

The two parts of this file meet in the cut with two massless multiplets, which needs the four-gluon tree only. Assumptions: S (16 supercharges), X4 and positive norms for four gluons; I1, I2 also at P² = 0, and I3. Let γ = −(M − 1/(ab)) at a = b = 0 be the F⁴ coefficient (π²/6 for the string), λ₁ the first massive level, both in units of α', and γ' = max(γ, 1/λ₁²).

**Proposition AA.** *Either A has a massless pole at P² = 0, which is spin 2, or*

**c(0) ≥ (2π³/45) α'κ²_min/√γ', 2π³/45 = 1.378.**

*For γ' = γ this is g⁴/(46080 π⁴ α'√γ). The slope drops out: α'√γ is the root of the F⁴ coefficient in physical units. κ²_min = g⁴/(2¹¹π⁷α'²) is only a unit here.*

*Proof.*
1. In the cut the tree has both momentum transfers spacelike: a, c ≥ 0 and a + c = S. At fixed c > 0, X4 gives M(a,c) = 1/(ac) − Σ ρ_λ(c)/(a + λ).
2. For 0 ≤ c ≤ λ₁ the residue is at a real scattering angle. The factor t₈F⁴ is a positive constant for polarisations orthogonal to the scattering plane, so |ρ_λ(c)| ≤ ρ_λ(0). Also Σ ρ_λ(0)/λ ≤ γ (step 1 of Theorem Y in EXCHANGE.md, from c = −ε). Hence |M − 1/(ac)| ≤ γ if the smaller of a, c is at most λ₁.
3. Where 1/(ac) > γ' the smaller one is below 1/√γ' ≤ λ₁. So |M| ≥ max(1/(ac) − γ', 0) everywhere, and only one ordering enters. All other cuts add positively. This leaves (2π²/3)∫∫ da dc (ac)³M²/(a + c)³ ≥ (2π²/3)(π/16)∫₀¹ p^{−1/2}(1 − p)² dp/√γ' = (2π³/45)/√γ'.
4. The pole in the first alternative is spin 2 by step 6 of Theorem I. ∎

At the string's γ the floor is 1.07 in units of α'κ²_min; the string's own trees give 2.06 for the same cut (`robust.py`). These units are for the full multiplet and are not to be compared with the table of Proposition Z, which is for the bosonic tower from S = 3.5.

**The crossing time is not a cause here.** It enters only through γ ≥ τ²π²/6. This limits the floor from above, and gives no lower limit on the attraction. With integer levels the floor is at least 1.378 min(1, 1/√γ) for every τ. So the hoped-for link, in which a small error in the crossing time changes the attraction by a small amount, was not found. γ has no upper limit from these assumptions: mixtures of string functions with different slopes make it as large as one likes.

*Review.* One hostile review (`independent/attack73`) confirmed the inequality and the constant, supplied the closed form, and showed that an earlier reading of this section claimed a role for the crossing time that it does not have. Light loops as a positive part of such sum rules are a known method ([2011.00037](https://arxiv.org/abs/2011.00037), [2112.12561](https://arxiv.org/abs/2112.12561)). Rating 2 to 2.5.

## Four gluons: a signal that crosses too fast or too slowly

Hypotheses of Theorem Y (S, X4, positive norms), but let G fall like e^{−πτ|Im a|}, so τ = 1 is the light-crossing time along the string.

- **τ > 1 (slower).** Impossible with integer levels: P(a) = a sin(πa) G(a) would vanish.
- **τ < 1 (faster), any levels.** The bound of [2610.27084](https://arxiv.org/abs/2610.27084) with α' → τα': the F⁴ coefficient is at least τ² times the string's.
- **τ < 1, integer levels.** P has exponential type π(1 − τ). A linear program over such P bounds the coefficient on both sides (certified by the dual program, `independent/attack72/lp.py`, up to floating point):

| τ | .95 | .9 | .8 | .7 | .5 |
|---|---|---|---|---|---|
| F⁴ coefficient / string, at least | .978 | .926 | .786 | .636 | .249 |
| at most | 1.002 | 1.008 | 1.04 | 1.11 | 2.03 |
| τ² | .903 | .81 | .64 | .49 | .25 |

So the F⁴ coefficient is stable: a 5 percent faster signal changes it by at most about 2 percent. The drop is quadratic as τ → 1 (about 10(1 − τ)², numerical). Nothing is shown for the amplitude as a whole. τ near 1 is sufficient and not necessary for being close to the string: a mixture of the string with a little of a string of half the slope has τ = ½.

## Limits

- The parts are not connected. Neither δ nor η is bounded by the crossing time τ.
- D = 10 only. In four dimensions c(0) has the infrared problems named in FORCE.md.
- Known methods: forward growth against the graviton pole ([2007.15009](https://arxiv.org/abs/2007.15009), [2007.12667](https://arxiv.org/abs/2007.12667)), sum rules up to a finite energy ([2212.08001](https://arxiv.org/abs/2212.08001)), numerical islands around the open string ([2406.03543](https://arxiv.org/abs/2406.03543), [2601.11705](https://arxiv.org/abs/2601.11705)).

**Rating** (reviewer): 2 to 2.5 for the file before Z₁ was added. The reviewer proposed Z₁; it has not been read by anyone else in this form.
