# How far the colourless exchange must reach

Continues [EXCHANGE.md](EXCHANGE.md). By hand. Checks: `reach.py` (step 1), [independent check](../independent/attack120/report.md) with `mix.py`. The text was repaired after that check and not checked again. α' = 1 in formulas, M_s = 1/√α'.

**In words.** Other strings only add to the absorption, and this holds at every impact parameter b. So the gluons' own strings fix how far the colourless exchange must at least reach at high energy. In four dimensions this gives a lower bound on the leading exchange near T = 0, but **no bound on the mass of a closed string**. In 6 to 9 dimensions it gives a candidate for one, below M_s, under an analyticity assumption.

## Setting

Order g⁴, intermediate states of positive norm, all gluon trees unchanged, standard Regge form for the loop of the tower (as in Theorem B′). For D > 4 also hypothesis P. Let e(c) be the growth exponent of Im Ã(s, b) at b = c ln s, in the mean over s. The infrared divergence in D = 4 is of order s ln² and doesn't affect e(c) > 1.

## Theorem D (reach)

*For 4 ≤ D ≤ 9, whatever other open strings there are,*

**e(c) ≥ (7 + D)/8 − c²/2.**

*Purely open exchange has exponent at most 1 at every c. So for c² < (D − 1)/4 it can't supply this growth.*

*Argument.*
1. The tower has α(T) = (7 + D)/8 + T/2 (Theorem A). Its transform at b = c ln s has the saddle T = c² and gives this exponent. The coupling to a gluon pair has a pole at T = 2 − m² for a closed level of mass m, which is T = (D − 1)/4 at threshold, beyond the saddles used (`reach.py`).
2. The process is 13 → 13 with the same colours and helicities. So Im a_J is a sum of squares over intermediate pairs, and further strings only add. At b ~ ln s, J and b are related by J = b√s/2 up to powers of 1/s.
3. A trajectory 1 + T gives s^{1 − c²/4}, a cut of two of them at most s, massless exchange s times powers of ln s.

## Consequence for the J-plane

**R′.** *Where e(c) > 1, the growth comes from T-channel singularities that are not purely open, with rightmost position α_cl(T). It is continuous, α_cl(0) ≤ 2, and the contour can be shifted to q + i√T up to the first T where α_cl = 1 + T or α_cl = 2.*

R′ is an assumption. Up to that point it gives α_cl(T) ≥ e(c) + c√T for all c, and c = √T is the best choice:

**α_cl(T) ≥ (7 + D)/8 + T/2.**

- *D = 4.* For 0 ≤ T < 3/4 the exchange lies at α_cl(T) ≥ 11/8 + T/2, strictly above the open trajectory 1 + T. At T = 3/4 the two bounds meet, at spin 7/4. No spin-2 state follows. D = 5 is the borderline case and is empty as well.
- *6 ≤ D ≤ 9 (candidate).* α_cl reaches 2 at some

  **m² ≤ (9 − D)M_s²/4 < M_s².**

  An earlier crossing with 1 + T at T₀ would give e(√T₀) ≤ 1, but T₀ < (9 − D)/4 < (D − 1)/4 and Theorem D gives more than 1. The open spin-2 state at M_s lies above the bound. The number is the threshold of the tower itself. What is new is that positivity does not allow other strings to cancel it away. This has not had its own check.

A singularity at J = 2 is a spin-2 state or the start of a spin-2 continuum, unless its residue vanishes. The even-signature part obeys the same bound, since the u-channel is positive too. D = 10 is not covered.

## Withdrawn: 2M_s/√3 in four dimensions

An earlier version claimed spin 2 at m² ≤ 4M_s²/(D − 1) in any completion, 1.155 M_s in D = 4. It is not established. For T > 3/4 open exchange over a part of the rapidity and closed exchange over the rest can carry the reach in b. The model α_cl = 1.9 + 0.001T with this mixing is positive at every b, satisfies Theorem D, and reaches spin 2 only at 100 M_s² (`mix.py`). It is a Regge model and not a string theory, but it shows that positivity and growth are not enough. The earlier hypothesis R excluded it by assumption.

*What would be enough in D = 4:* a slope dα_cl/dT ≥ σ for T > 3/4 gives m² ≤ 3/4 + 1/(4σ), in units of M_s². For σ = ½ this is 5/4.

## What is known

Positivity in impact parameter and mixing of closed with open exchange (dual topological unitarisation) are old. Regge limit of the one-loop string amplitude: [2403.07064](https://arxiv.org/abs/2403.07064). Not found in three short searches: a lower bound on the reach supplied by open-string trees.
