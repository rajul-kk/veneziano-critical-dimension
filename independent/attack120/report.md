# Referee report: TRAJECTORY.md

**Verdict.** The headline (D = 4, spin 2 at m ≤ 1.155 M_s in any completion) fails. It isn't literally the old error: the lower bound in b-space is new and not vacuous. The deduction from hypothesis R to the claim is also formally valid. But R carries the missing input. The closed trajectory meets the open trajectory 1 + T at T = 3/4, and from there open strings can carry the reach in b. If "rightmost singularity" includes this mixing, the claim is vacuous (open spin 2 at M_s < 1.155 M_s). If it doesn't, R can fail while positivity and growth hold, and I give a positive model whose closed trajectory reaches spin 2 only at m² = 100 M_s².

In D = 4 a statement about the J-plane for T < 3/4 survives. For 6 ≤ D ≤ 9 there is a candidate mass bound (9 − D)M_s²/4 < M_s², because J = 2 comes before the crossing. It is my own, conditional, and has had no independent check.

Script: `mix.py`, output `mix.txt`. Part A tests the annulus factor. Parts B, C and E test the Regge form built from it, not the full annulus. α' = 1, L = ln s, κ = √T. Everything here is at the level of leading Regge asymptotics and order g⁴.

## Findings

| # | Severity | Where | Finding |
|---|---|---|---|
| 1 | **fatal** (D = 4, 5) | R, steps 3-4 | open-closed mixing breaks the contour bound for T > 3/4; explicit positive model violating R |
| 2 | gap (repairable) | R | the split into open part and remainder is not defined |
| 3 | gap | general D | 4/(D − 1) is not the best result for D ≥ 6 and is not meaningful for D = 10; the better formula is the valid one |
| 4 | gap | step 1, `reach.py` | the form factor has its pole at T = 2 − m², not at T = 1 |
| 5 | gap | conclusion | J = 2 singularity is not a particle; signature must be fixed |
| 6 | minor | step 2 | J versus b, massless pairs, mean over s |

### 1. Fatal: open-closed mixing

**Where the trajectories meet.** Let w be the small closed modulus and S = 2 sin(θ₁₂/2), S' = 2 sin(θ₃₄/2). The s-dependence of the annulus enters only through s·w·S·S'·cos(·) (checked numerically, part A). For a closed level of mass² m² the integrand is (SS')^{−T} w^{(m²−T)/2} h(s w S S') dw/w, times s². Integrating over w turns S^{−T} into S^{−(T+m²)/2}. So the coupling of the closed trajectory to a gluon pair has a pole at

T_× = 2 − m², which is where 2 + (T − m²)/2 = 1 + T.

For the threshold m² = 5/4 this is **T = 3/4**. Part B shows the exponent changing from the closed to the open value there.

**What happens in b-space.** The region S, S' → 0 is an open reggeon spread over part of the rapidity and closed exchange over the rest:

Ã(s, b) ∝ ∫₀^L dy (L − y) ∫d²q e^{iqb} s-powers e^{(1+T)(L−y)} e^{α_cl(T) y}, T = −q².

For linear trajectories every term is a positive Gaussian in b. In the J-plane this is 1/[(J − 1 − T)²(J − α_cl(T))]. The growth exponent at b = cL, for α_cl = 1 + A + δT, is

e(c) = max over 0 ≤ x ≤ 1 of 1 + xA − c²/(4(1 − x + δx)).

For the tower (A = 3/8, δ = ½) the maximum is at x = 1 exactly for c² ≤ 3/4, which gives 11/8 − c²/2. For larger c mixed exchange wins and e = 7/4 − c√(3/4), until c = √3. So the draft's limit √(3/4) is the point where mixing takes over.

**Model that violates R but satisfies everything else.** Take A = 0.9 and δ = 0.001. Then e(c) ≈ 1.9 − c√0.9.
- It exceeds 11/8 − c²/2 for every c, since the discriminant is 0.75 − 0.9 < 0. It also exceeds the tower's full exponent for all c < 1.897 (`mix.py`, part C: 1.085 against 1.005 at c = 0.86, 0.259 against 0.252 at c = 1.73). Beyond c = 2√0.9 both are purely open, 1 − c²/4, and the constant decides. It can be chosen large.
- So the full amplitude can be this model G, written as tower + (G − tower), with the second term positive in b at large s in leading behaviour.
- **This needs a cancellation.** Every completion contains the tower, whose own closed cut passes J = 2 at T = 5/4. In G − tower that cut appears with a negative sign. Positivity in b allows this, positivity of the closed channel (hypothesis E) does not.
- The closed trajectory of G reaches 2 only at m² = 0.1/δ = 100 M_s². With δ → 0 (a fixed singularity at J = 1.9) it never does.
- R fails here because of the crossing at T_× = 0.9: for T > T_× the shifted contour picks up a residue s^{1+T_×−c√T_×}, which isn't bounded by s^{α_cl(T)−c√T}.

There is no counterexample consistent with R, since the deduction from R is valid. The model attacks R itself. It isn't a string theory and has not been checked level by level in s.

**What R assumes.** Without cancellation, the tower's own cut already gives √5/2 M_s and the draft adds nothing. With cancellation, R is just the statement that this can't happen beyond T = 3/4. If instead a slope δ ≥ ½ is assumed, the forward bound α_cl(0) ≥ 11/8 gives m² ≤ 5/4, again better than 4/3.

**Dilemma for R.** Including mixing, the rightmost singularity for T > 3/4 can be the open trajectory, which reaches 2 at T = 1. The conclusion is then true and empty, as in finding F3 of attack118. Excluding it, R fails after a crossing. R holds for the tower because its trajectory is steep enough: d α_cl/dκ > c beyond κ = √(3/4). So R assumes the slope, which was the missing input.

*Smallest repair for D = 4.* Drop the spin-2 claim, or assume a slope: if dα_cl/dT ≥ σ for T > 3/4, then m² ≤ 3/4 + 1/(4σ). For σ = ½ this is 5/4. Convexity of α_cl alone doesn't help, since the model is linear.

*Limit T → 4/3.* The bound 1 + √(3T/4) reaches 2 only at T = 4/3, as c → √(3/4). This is harmless if α_cl is continuous and defined up to there, which R should say.

### 2. The split into open part and remainder

At one loop everything is a sum over open-string pairs, and mixed exchange belongs to neither class. The bound s^{1+ε} itself is right for *purely* open exchange at every c. A trajectory 1 + T gives s^{1−c²/4}, a two-reggeon cut at most s¹, and massless exchange s¹ times powers of ln s. Leaving out massless pairs doesn't remove the singularity at T = 0, since massive pairs still exchange gluons. Mixed exchange exceeds s¹.

*Repair.* Define things without a split. Let e(c) be the growth exponent of Ã(s, c ln s), averaged over s. Then

**e(c) ≥ (7 + D)/8 − c²/2, and e(c) > 1 for c² < (D − 1)/4.**

This needs only positivity and the Regge form of the tower. Then assume (R′): where e(c) > 1, the growth comes from J-plane singularities other than purely open ones, and the contour can be shifted up to the first T where α_cl = 1 + T or α_cl = 2. R′ also needs α_cl(0) ≤ 2 and continuity of α_cl. Otherwise a fixed singularity above 2 is allowed: in D = 6, J = 2.25 at all T just satisfies the lower bound. Then one can only say α_cl ≥ 2 at the stated T. The draft's D = 4 wording has the same gap. R′ is weaker than O and E (no closed-channel positivity, no flat directions, no count of towers). It is still an analyticity assumption that includes the absence of other singularities in the couplings.

### 3. General D

The bound α_cl(T) ≥ (7 + D)/8 + T/2 holds up to the crossing T = (D − 1)/4, where J = (D + 3)/4. This is ≥ 2 for D ≥ 5. So J = 2 is reached on the first segment, at T ≤ (9 − D)/4.

| D | crossing T | J there | draft 4/(D−1) | first segment (9−D)/4 | open spin 2 |
|---|---|---|---|---|---|
| 4 | 0.75 | 1.75 | 1.33 | 1.25, not reached | 1 |
| 5 | 1 | 2 | 1 | 1 | 1 (tie, empty) |
| 6 | 1.25 | 2.25 | 0.80 | **0.75** | 1 |
| 7 | 1.50 | 2.50 | 0.67 | **0.50** | 1 |
| 8 | 1.75 | 2.75 | 0.57 | **0.25** | 1 |
| 9 | 2 | 3 | 0.50 | **0** | 1 |

**Status: candidate.** (9 − D)/4 is the tower's own threshold, the number in the withdrawn Theorem B. New is only that positivity forbids cancelling it away before J = 2. Given α_cl(0) ≤ 2:

**Why the model fails for D ≥ 6.** A crossing at T_× < 1 gives e(c) ≤ 1 at c = √T_×. The lower bound there is (7 + D)/8 − T_×/2, which exceeds 1 because T_× < 1 < (D − 1)/4. So no trajectory can meet 1 + T before J = 2. Further open towers of lowest weight h have trajectories 1 + T − h and reach J = 2 later. Lighter open singlets have spin ≤ 1 and don't couple to a pair with helicity difference 2. The two open-string mechanisms of attack118 don't apply. F3 (T = 1) lies above (9 − D)/4. F4 (cut at T = 0 from two massless open strings) grows only like s^{1+ε} at order g⁴, so a singularity defined by growth faster than s doesn't see it.

**Tests.**
- Branes on tori or in flat transverse space: massless graviton or continuum from 0. Satisfied.
- Linear-dilaton throat: threshold (8 − D)/4, so 1/2 for D = 6 against 3/4. Satisfied. In D = 4 it is 1.
- The tower alone saturates the bound, with a continuum.
- D = 10: the formula doesn't apply. There are no longitudinal states and α_cl(0) = 2, so m = 0. The draft must say D ≤ 9.

For D ≥ 6 the result needs hypothesis P (the full tower), for which attack119 only sketched a proof.

### 4. Step 1 and `reach.py`

`reach.py` uses F(T) with poles at T = 1. That is the factor for a closed state on its mass shell, or the pole at fixed modulus. For the Regge coupling at general T the argument is (T + m²)/2, so the poles are at T = 2 − m² (finding 1). This doesn't contradict attack118: the coupling is ∫dθ S^{J−2−T}, with its pole at T = 1 for fixed J = 2 and at T = 2 − m² on the trajectory. Step 4's "below the open-string double pole at T = 1" is wrong for the same reason: the pole is at 3/4, exactly the end of the range used.

**The result of step 1 survives.** Part E of `mix.py` repeats the test with the corrected coupling, for the levels whose pole lies beyond the saddle, and finds the exponent 11/8 − c²/2 to 0.0003 at c ≤ 0.7, ln s = 320. For c < √(3/4) the saddle of the leading level isn't blocked. The continuum with p > 0 has poles at T = 3/4 − 2p², and those with κ_× < c are crossed. They contribute s^{1+κ_×²−cκ_×} < s¹. Heavier closed levels have lower trajectories with the same slope. The scalar tachyon trajectory is lower by one and is excluded by helicity. Uniformity in c is lost only as c → √(3/4), which the supremum doesn't need.

*Repair.* Correct the factor in the script and the pole position in the text. Regge factorisation is assumed, as in B′.

### 5. What "singularity at J = 2" means

- It can be a branch point. The tower itself gives a continuum with zero density at threshold. No particle follows.
- *Signature.* A trajectory of odd signature gives no J = 2 state. This is repairable: Im A in the s- and the u-channel are both positive in b, so the even-signature part is at least half of Im A_s, and the bound holds for it.
- *Complex singularities.* Where the growth exceeds s¹, positivity makes the leading singularity real.
- *Residue.* It may vanish at J = 2. J = 2 is a sense point for helicity 2, so this isn't forced, but it must be assumed not to happen.

*Strongest honest wording:* "the even-signature, non-open J-plane singularity passes J = 2 at some T ≤ (9 − D)/4: a spin-2 state or the start of a spin-2 continuum, unless its residue vanishes".

### 6. Positivity in b

- **Diagonal: yes.** With 2 the antiparticle of 1 and 4 of 3, the process is 13 → 13 with the same colours and helicities. So Im a_J is a sum of squares, separately for each pair XY, and extra strings only add.
- **J versus b.** d^J_{λλ}(θ) → J₀(bq), with corrections suppressed by powers of s at b ~ ln s. Contributions from backward angles alternate in J and are tiny. State this as an approximation.
- **Massless pairs.** Any subset of pairs is positive, but is not an amplitude with standard T-channel analyticity, which R uses. It is cleaner to keep all pairs with an infrared cut-off: at fixed b the divergence is only s·ln²(μb), which can't disturb s^{>1}. If they are dropped, the tower's lower bound loses at most s^{1+ε} by the planar estimate of attack119.
- **Mean over s.** Needed, and harmless for exponents.

## Can the constant be improved?

- *D = 4:* not from positivity and growth. A sharper open bound doesn't help, because the obstruction is mixed exchange. A slope is needed.
- *D ≥ 6:* no. The tower saturates (9 − D)/4.

## Statements that survive

1. **All 4 ≤ D ≤ 9:** e(c) ≥ (7 + D)/8 − c²/2 in any completion (order g⁴, trees unchanged, Regge form of the tower, P).
2. **D = 4, with R′:** for 0 ≤ T < 3/4 the non-open singularity lies at α_cl(T) ≥ 11/8 + T/2, strictly to the right of the open trajectory 1 + T. No spin-2 state follows.
3. **6 ≤ D ≤ 9, with R′ and P:** and α_cl(0) ≤ 2: α_cl reaches J = 2 at m² ≤ (9 − D)M_s²/4 < M_s². Not supplied by open strings. A candidate that needs its own hostile check.

## Novelty

Three web searches, search extracts only. Related work:
- [2403.07064](https://arxiv.org/abs/2403.07064): Regge limit of one-loop string amplitudes, including non-planar graviton exchange.
- [2406.07606](https://arxiv.org/abs/2406.07606): string-inspired loops and corrections to the graviton trajectory.
- [2311.13631](https://arxiv.org/abs/2311.13631), [2410.01914](https://arxiv.org/abs/2410.01914): bounds along leading trajectories from tree-level positivity.
- [1707.07689](https://arxiv.org/abs/1707.07689): convexity of the leading trajectory in CFT.

Positivity in b and convexity of exponents are old tools. Mixing of the cylinder with planar singlets is dual topological unitarisation. I did not find a lower bound on the reach in b supplied by open-string trees, or the bound (9 − D)/4 for any completion. This is weak evidence.

## Ratings

| | overall | novelty |
|---|---|---|
| As written (1.155 M_s in D = 4) | 2 | 3 |
| Repaired (statements 1 and 2) | 3.5 | 3.5 |

Statement 3 is not counted. If it holds up, 4 and 4 would be fair. It leaves out D = 4, assumes R′ and P, and may give only a continuum.
