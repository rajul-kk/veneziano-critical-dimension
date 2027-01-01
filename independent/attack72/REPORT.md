# Hostile review of ROBUST.md (Proposition Z, four-gluon stability)

Scope: Proposition Z with its reading, table and "all or nothing"; the section "Four gluons". The section on Proposition AA and `floor()` appeared during the review and was **not** reviewed.
Scripts: `lp.py` (primal and dual bounds), `lpconv.py` (convergence, 3 minutes), `low.py` (sum rule from S = 0), `high.py` (S = 16). **V** checked by code here, **H** by hand, **S** suspected.

**Verdict.** No fatal error. Proposition Z is correct and its factor and normalisation are right. The linear-program table is right: dual certificates confirm it. But the physical message drawn from Z is not supported. The two-gluon cut alone, which the four-gluon tree fixes, already gives c(0) = 1.33, more than the 1.02 the note credits to six gluons. The statements "needs exact trees" and "no smooth weakening" are wrong as written.

## Serious

**S1. The six-gluon number is not evidence of anything gravitational (V).** *Place:* paragraph under the table ("they already force an attraction of about 1.0"). The table omits energies below 3.5/alpha', where the integrand is large. Units alpha' kappa_min^2, `low.py`:

| alpha' T | 3.5 | 5 | 9.5 | 12.5 | 30 |
|---|---|---|---|---|---|
| all tower pairs, from S = 0 | 1.25 | 1.45 | 1.80 | 1.95 | 2.42 (note's value + 1.25) |
| six-gluon pairs, from S = 0 | 1.25 | 1.45 | 1.80 | 1.94 | 2.27 (note's value + 1.25) |
| two-gluon cut alone | 1.17 | 1.26 | 1.32 | 1.33 | converges, about 1.34 |

So most of the "attraction" is the ordinary two-gluon cut. FORCE.md, Proposition L, says that this cut has nothing to do with a graviton. An order-one c(0) is what dimensional analysis gives, because kappa_min^2 alpha' is just g^4/alpha' times a number. Only the growing ln T is the graviton signal, and the six-gluon column shows that it is flattening.
*Fix:* give the table from S = 0. Say that two gluons alone give 1.33, and that the six-gluon part adds about 0.9 up to T = 30. Drop "mass^2 1/alpha'" (with the full numbers it would be about 0.44/alpha' anyway).

**S2. "Needs exact string trees at all energies" is false, and so is "no smooth weakening" (H).** *Place:* summary; "All or nothing".
- The averaged c is a positive quadratic form in the trees A(1,Y,4,X). If the trees differ from the string's by a relative error delta < 1 in that norm at all large t, the triangle inequality gives <c> >= (1 - delta)^2 <c_v>. Theorem I then still gives a massless spin 2, with kappa^2 >= (1 - delta)^2 kappa_min^2. That is a smooth weakening.
- For growth t^(2 - eta - alpha' P^2/2) the pole does not vanish. It moves to P^2 = -2 eta/alpha', with the same strength. There the state has spin 2 and mass^2 = 2 eta/alpha', and kappa_min^2/mass^2 equals the note's alpha' kappa_min^2/(2 eta) exactly. The change is continuous in eta, the opposite of "all or nothing".
- An intermediate case is missing. For Im A_v ~ t^2 (ln t)^(-p) with 0 < p <= 1, c(0) diverges but more weakly than 1/P^2. I3 allows that, and no massless particle or bound on kappa follows.

*Fix:* replace the paragraph by these three cases. What is all or nothing is only masslessness, and only with respect to the exponent.

**S3. The note answers a different question from its title (H).** Proposition Z assumes that the known trees are *exactly* the string's. A(1,Y,4,X) is analytic in t, so equality on any energy interval means equality at all energies for that pair. "The string's up to T" therefore means "a finite set of pairs is known exactly". A small error is not treated. Two consequences:
- the bound can be improved for free: each known pair may be integrated to t = infinity, not only to T;
- a version with errors is one line: Im A >= (sqrt(Im A_v) - sqrt(Im of the error))^2 at P^2 = 0.

*Fix:* state Z for a set of pairs, add the version with an error, and make the wording uniform (the summary says "trees up to energy^2 T", Z says "couplings of all pairs with (M_X + M_Y)^2 <= T").

**S4. "So the four-gluon result is stable" does not follow from a lower bound (V, H).** Theorem Y fixes the coefficient. Its stability needs an upper bound too, and the note gives none. I computed one with the same constraints (`lp.py`, certified by the dual):

| tau | .95 | .9 | .8 | .7 | .5 |
|---|---|---|---|---|---|
| certified least | .9783 | .9261 | .7864 | .6364 | .2495 |
| note | .979 | .927 | .788 | .637 | .250 |
| certified largest | 1.0017 | 1.0073 | 1.0362 | 1.1079 | 2.0092 |

So the claim is true for this one coefficient, and it is two-sided. Nothing is shown for the exchange relation or the amplitude, although Theorem Y is about those. Also, tau is not a distance. The mixture (1 - x) A(slope alpha') + x A(slope alpha'/2) has integer levels, positive norms and the right pole. It has tau = 1/2 for every x > 0, and coefficient 1 - 3x/4. So it can be arbitrarily close to the string with tau far from 1. The counterexamples of 2610.27084, section 3, are similar: integer levels, forward tail only a power, F^4 lower by about 1e-5.
*Fix:* add the upper row, say "the F^4 coefficient is stable", and state that tau = 1 - small is sufficient and not necessary for closeness.

## Minor

**M1. The table is a primal value, the unsafe side, and is given as "at least" (V).** `smallest()` restricts Q to 25 cosines, which can only make the minimum too high. The true minimum lies between the certified row above (dual, step pi/400) and an explicit feasible Q: .9792, .9277, .7889, .6399, .2543. Extrapolating the dual gives .9791, .9272, .7879, .6379, .2500. The printed digits therefore agree with the true minimum to within .001 (.637 perhaps .638). They exceed the certified values by at most .002. So the risk was real but did no damage. Dropping rows m > 600 errs on the safe side, but it is not harmless with more nodes: at M = 500 with 81 nodes the program uses the missing rows and runs into the box on the coefficients.
*Fix:* quote rounded-down certified values .978, .926, .786, .636, .249 and the certificate.
*Certificate.* If t(-phi^2/2) = h_0 + sum h_m cos(m phi) near |phi| <= pi(1 - tau), with |h_m| <= (1 - t)/m^2 for all m, then F^4 coefficient >= t zeta(2) + h_0. The derivation is one line: insert Q''(0)/2 and use sum |Q(m)|/m^2 <= coefficient. `lp.py` finds h with h'' a step function plus one mass, checks m up to 1e5 and bounds the rest by the total variation. This is a proof up to floating point, for Q a cosine transform of a measure. A Q with more singular edge behaviour needs a margin at the edge. With margin pi/200 the values are .973, .919, .778, .626, .246, and they rise as the margin shrinks.

**M2. "Close to quadratic" is right only as tau -> 1 (V).** (1 - least)/eps^2 = 9.5, 9.1, 8.3, 7.3, 5.3 at eps = .0125, .025, .05, .1, .2. Extrapolated, the coefficient is about 10. The local exponent is 1.9 near eps = .03 and 1.5 near eps = .15. *Fix:* "quadratic as eps -> 0 (coefficient about 10, numerical), slower at larger eps". The upper side is about 0.6 eps^2.

**M3. tau > 1 (H).** The Carlson argument is right for a good X. "For the slope alpha' of X4" is the wrong reason: X4 is a power bound at fixed b, and the slope enters through the integer levels in the definition of good. For four gluons with integer levels it is immediate: P has negative type, so P = 0, against P(0) = -pi. With arbitrary levels tau > 1 is *possible* (a string of slope tau alpha'), and the known bound then gives at least tau^2. *Fix:* say "impossible with integer levels".

**M4. Hypotheses of the four-gluon part are not restated (H).** Steps 1 and 3 of Theorem Y use S (16 supercharges, one function M), positive norms, X4 and polynomial boundedness of e^{pi tau |Im a|} G. The note names only integer levels. I found no illegitimate constraint. Unused constraints exist (all b, partial waves), which is safe for a lower bound; the note says so.

**M5. "Pushes the graviton mass to zero" (H).** *Place:* last sentence of the summary. It contradicts the later correct sentence that Z bounds an attraction, not a mass. Without the one-particle assumption nothing is said about any mass. Moreover a fixed spin-2 pole t^2/(P^2 + mu^2) alone violates I2 at P^2 = 0, so the "particle" must lie on a trajectory with intercept below 2. Contributions to c(0) seen in the P^2 channel need not be positive either, since (1,2) -> (3,4) is not an elastic process. *Fix:* "the forward attraction must grow at least like ln T".

**M6. O(1) in Z (V, partly S).** It needs Im A_v/t^2 - 1/(8 pi) to be integrable in d ln t. That is standard Regge behaviour but not shown. The numbers fit a correction ln^2(t)/t: the deviation times t/ln^2 t is .0068, .0065, .0065, .0064, .0063 at t = 9.5 to 30. *Fix:* say it is assumed or numerical.

**M7. The table's "strict lower shares" are strict only at the nodes (V).** The trapezoid rule between nodes is an interpolation. If the six-gluon integrand is monotone between nodes, the strict value at T = 30 is .97 instead of 1.02. A smooth (monotone cubic) interpolation gives 1.017. This is small against S1.

## What was checked and holds

- **Sum rule at P^2 = 0 (H, V).** The t and u cuts touch at z = 0 and do not leave a gap. This is harmless in D = 10: Im A ~ t^3 at small t (V: Im A/t^2 is linear, .054 t), so the integral converges at 0 and both subtraction points may go to 0. In z there is one cut. A massless spin-0 singlet does not contribute to the t^2 coefficient. I2 at P^2 = 0 is an extra assumption, incompatible with the full string tower, but it is stated. Finiteness of c(0) follows from it, not from "no massless pole" alone.
- **Positivity (H).** At P^2 = 0 with equal polarisations and conjugate colours both cuts are sums of |A|^2. No averaging is needed.
- **Factor (H).** (2/pi) x (pi/4) alpha' kappa^2 = alpha' kappa^2/2 per ln T. The pi/4 follows from (2/pi) beta x 2/(alpha' P^2) = kappa^2/P^2.
- **Normalisation (H).** The loop units of `disc.py` give S^2/(pi^2 alpha' P^2) for boson plus fermion towers, half for bosons: R = 1/(2 pi^2), and pi R/4 = 1/(8 pi). The conversion g^4/(2^10 pi^5) gives kappa_min^2 = g^4/(2^11 pi^7 alpha'^2). Consistent.
- **Spin-2 reading (H).** The inequality for mu^2 is algebraically right under its stated condition.
- **eta > 0 (H).** alpha' kappa_min^2/(2 eta) is right.
- **Table (V).** Level sums rerun: .04342, .04313, .04291 at S = 9.5, 12.5, 16 (note .04293), and (gluon, any) .0244 at 16. The integrals from 3.5 are reproduced: .55 and .70 at T = 9.5 and 12.5 on a finer grid.
- **Not checked:** the full sums at S = 20 and 30 and the kept parts behind the six-gluon shares (taken from EXCHANGE.md; no rerun within the time limit). That they are lower bounds follows from positivity of each pair, given those kept parts. The physical existence of a theory at the edge. Proposition AA.

## Prior work (short searches; abstracts, plus sections 3 and 4 of 2610.27084 in text form)

- [2610.27084](https://arxiv.org/abs/2610.27084): the bound tau^2 by rescaling. No changed decay rate and no integer-level improvement was found there. Its section 3 already treats integer levels without the decay condition and should be cited for the point in S4.
- [2007.15009](https://arxiv.org/abs/2007.15009) and [2007.12667](https://arxiv.org/abs/2007.12667): forward Im A ~ s^2 against the graviton pole in the twice-subtracted sum rule. The logarithm of Z is the cut-off version of that and should be cited.
- [2212.08001](https://arxiv.org/abs/2212.08001): sum rules with a finite upper energy for gravitational Regge amplitudes, the nearest method.
- [2406.03543](https://arxiv.org/abs/2406.03543), [2601.11705](https://arxiv.org/abs/2601.11705): numerical islands around the open string, another meaning of stability.
- Neither Z nor the integer-level table was found. The search was not exhaustive.

## Ratings

| result | survives | rating |
|---|---|---|
| Proposition Z | yes, as a statement about a finite set of exact pairs | 2 |
| reading, "six gluons force an attraction", "all or nothing" | no, rewrite (S1, S2) | - |
| four-gluon bound for integer levels | yes, now with certificates and an upper side | 2 to 2.5 |
| note as a whole | after repairs | 2 to 2.5 |

The author's 2.5 to 3 is slightly high: Z is the truncated integral of Theorem I, and the four-gluon part bounds one coefficient. A version with an error norm (S2, S3) would earn the title.
