# The exchange rule for all open strings, and gravity forced by gluons

Continues [TWOLEGS.md](TWOLEGS.md) and [LOOP.md](LOOP.md). Checks: `python -X utf8 force.py` (about ten seconds), `fourpoint.py` (under a minute). By hand. D = 10, tree amplitudes on the string branch of Theorem 43 (`../multiparticle/MULTIPARTICLE.md`), metric mostly plus, s_ij = 2k_i·k_j, a_ij = α's_ij.

**In one paragraph.** (H) The exchange relations for legs that are not gluons follow from a counting rule of the same kind as the one used for gluons. For states of the gluon tower nothing new is assumed. (I) Gluon trees of string type, one-loop unitarity and the usual growth condition force gravity. Two gluons that share no colour index scatter first at one loop, and that amplitude must have a pole of a massless spin-2 colour singlet. No other string is assumed, and none can cancel the pole. Gravity then has a minimum strength, κ² ≥ g⁴/(2¹¹π⁷α'²). (K) Four-particle trees with two gluons and two strings are enough as input, at the cost of assuming the exchange rule for every string of the tower. (L) Four-gluon trees alone are not, for this argument. (J) If all open strings are known through (H), the strength is exact: κ² = (n/2) g⁴/(2¹⁰π⁷α'²), with n the number of open-string towers.

## Theorem H: the exchange rule

**Part 1 (states of the gluon tower).** *Theorem 43 gives the exchange relations with the same α' for amplitudes with any two legs X, X' that appear as poles in gluon trees.*

*Proof.* Take the relations for a gluon 1 in the ordering (C, 2, ..., N, C') and the residue at the poles P_C² = −M², P_{C'}² = −M'². Insertions of 1 strictly inside C or C' have no such pole. For the slots that remain, the phases differ by σ_C = Σ_{j∈C} s_1j = 2k₁·P_C, which is the phase for passing X. These are X1 with X, X' in place of C, C'. ∎

**Part 2 (any other open string).** For X, X' that never appear in gluon trees some assumption is needed.

**(R_X).** The insertions of a gluon 1 into a fixed cyclic ordering of X, X' and other gluons obey exactly two linear relations. The coefficients depend on the momentum invariants, and possibly on the species of X and X', but not on spin states, by one rule for all orderings and numbers of gluons. The regularity clause is that of (R), extended to channels on a massive pole. X couples to a gluon with opposite strength at its two edges, normalised as for the gluon.

*Under (R_X) and Theorem 43 for the gluons the relations are X1: r_k = (cos κΣ_k, sin(κΣ_k)/κ) with the gluons' κ, Σ_k the sum of σ_j = s_1j over all legs before slot k, X and X' included.*

*Proof.* As in Theorem 39 the residue on a channel of a block B with leg 1 gives all relations of the smaller amplitude (step 1 there; the channel may be massive). Write r, r', r'' for neighbouring slots around legs i, j.
1. *Two neighbouring gluons i, j.* An amplitude (X, i, j, X') is the end of a longer one: X as a pole of (X, gluons), X' as a pole of (gluons, X'). Such poles exist, since X couples to a gluon. In the longer amplitude also go to s_{1ijk} = 0, k the gluon after j. There the relations are those of a pure gluon amplitude, known by Theorem 39. The two channels cross; by regularity both results hold on the intersection, where the invariants of the short amplitude are still free. So the step r'' = −ur + vr' is that of the gluons everywhere. Fix the GL(2) by r = (cos κΣ, sin(κΣ)/κ) on the slots between X and X', Σ counted from X.
2. *X and a gluon.* Let r_* be the slot before X. By the same argument with the block (X, i, j), r_* = x r₀ + y r₁ with x, y functions of σ_X, σ_i, s_Xi only (and of the species of X).
3. *No dependence on s_Xi.* In the ring X, 2, 3, X', 4 at six points each neighbouring pair contains a gluon. The product of the five transfer matrices is 1. The four free σ's and the five neighbouring s are independent, so each matrix is independent of its s.
4. *No dependence on σ_i.* At s_23 = 0 the pair 2, 3 becomes one gluon with σ = σ_2 + σ_3. Slots 0 and 2 survive and are normalised as before. So the components of r_* at (σ_X, σ_2) and at (σ_X, σ_2 + σ_3) are equal. Hence r_* = r_*(σ_X).
5. *Functional equation.* Seen from the other side r_* is a rotation by κΣ of a function of σ_X' alone, with Σ + σ_X + σ_X' = 0. In the components z_± = α ± iκβ of r_* = (α, β): z_±(−Σ − σ') = e^{±iκΣ} z'_±(σ'). The only solutions are z_±(σ_X) = C_± e^{∓iκσ_X}.
6. *Constants.* At σ_X = 0 the two slots next to X have the pole of X itself, with opposite residues. So r_* = r₀ there and C_± = 1. ∎

*What is assumed.* (R_X) counts relations and does not say what they are. "Exactly two" includes slots on both edges, so it contains "two colour indices": a string with one end on another brane has slots on one edge only. With Theorem F this makes the list o, v, s, c a consequence of counting, opposite coupling at the two edges, growth, positivity and Poincaré invariance. In substance this is Theorem 39 with two massive legs, not something derived from gluon data.

## Theorem I: gluons force gravity, and at least this much

**Setting.** Gauge group U(N) or SU(N), N ≥ 4. Ten flat dimensions, all filled by the gluons. Take gluons with colour matrices T₁ = E₁₂, T₂ = E₂₁, T₃ = E₄₃, T₄ = E₃₄ (divided by √2 for tr T² = ½, which does not change the bound). Every single trace of them vanishes, so there is no scattering at tree level. The first contribution is of order g⁴, in the structure tr(T₁T₂) tr(T₃T₄). Call it A(P², t): P = k₁ + k₂ is the momentum transfer and t the squared energy of the pair 1, 4. Polarisations: ε₁ = ε₂ and ε₃ = ε₄, orthogonal to each other and to all momenta. With these A is even in x = t − P²/2, so it is a function of z = x².

**Hypotheses.**
- I0. The gluon trees are those of the string branch of Theorem 43: its hypotheses hold and some gluon tree has a massive pole.
- I1. *Unitarity at order g⁴* in t and u, with positive norms. All pairs of gluon-tower strings are among the intermediate states. Any other states are allowed, with finitely many massless species and no others piling up at zero mass at this order.
- I2. *Growth.* For small P² > 0, A is analytic in z off the positive axis and A = o(t²) at large |t|. *Near P = 0 this holds in a weakly uniform way:* |A| ≤ C(P)|t|² for |t| ≥ t₀, with ∫₀ C(P)P⁵dP finite. (In d dimensions P⁵ is replaced by the measure of the average that is used.) A bound for |A| averaged over arcs is enough. The same is assumed of the loop A_v of the gluon tower alone (step 3). *Neither is proved for the string* ([attack104](../independent/attack104/report.md)). C ∝ 1/P² is expected from Regge behaviour. For bosons and fermions together it is easy on the line t = P²/2 + iy; near the real axis there is only a sketch, and for the bosonic tower the closed tachyon has to be split off first.
- I3. *Simple singularity.* Near P² = 0, A is a finite sum of simple poles in P² plus terms less singular than 1/P².

**Theorem I.** *There are massless colour-singlet particles of spin 2 coupled to gluons, none of higher spin contributes to A, and their total strength obeys*

**κ² ≥ g⁴/(2¹¹π⁷α'²).**

Here tr T^aT^b = ½δ^{ab}, the action is −F²/4, and graviton exchange is κ²t²/P² with κ² = 8πG.

*Proof.*
1. *Sum rule.* The t and u cuts overlap for P² > 0, but in z there is one cut, z ≥ 0. Fix z₁, z₂ < 0 and let c(P²) = [A(z₁) − A(z₂)]/(z₁ − z₂). By I2, c = (1/π)∫dz' Im A/((z' − z₁)(z' − z₂)), with a positive kernel.
2. *Averaging makes all states count positively.* Fix ε₁ and ε₄. The scattering direction then lies on S⁶, and for t' ≥ P² unitarity gives Im A = Σ_l ρ_l(t') × (normalised SO(7) Gegenbauer polynomial of the scattering angle), ρ_l ≥ 0. Only one ordering enters, so there are no interference signs. Average c over 0 < P < λ with weight P⁵(1 − P/λ)⁷(1 + 7P/λ). This profile has a positive Fourier transform in up to nine dimensions (Wendland's function), and six are needed. So every l at every t' > λ² enters with a positive weight. By the second half of I2 and dominated convergence the averaged amplitude is analytic and o(t²) too, so ⟨c⟩ is the energy integral of the averaged Im A. Without it average and integral cannot be exchanged, see the counterexample below. The range t' < λ² involves only the loop of massless particles, which is finite in D = 10, and its contribution vanishes as λ → 0.
3. *Comparison.* Let A_v be the sewn loop with only the gluon tower going around. Its ρ_l are part of those of A. So as λ → 0, ⟨c⟩ ≥ ⟨c_v⟩ up to vanishing terms.
4. *The tower alone.* A_v grows like t^{2 − α'P²/2} and has the pole R_v t²/P² with R_v > 0 (table below). At α'P² = 2 it has a tachyon pole when no fermions cancel it. The residue there does not depend on t and drops out of c_v. The tachyon's trajectory is t^{1 − α'P²/2}. So c_v obeys the sum rule for all small P² > 0, by continuation, and its average may be exchanged with the energy integral by I2 for A_v. Hence ⟨c⟩ ≥ R_v⟨1/P²⟩ → ∞.
5. *A massless particle.* By I3, c = R/P² + less singular terms, and step 4 gives R ≥ R_v > 0.
6. *Spin 2 and no more.* The averaged Im A at fixed energy stays bounded as λ → 0, because residues at P² = 0 are polynomials in t. Let c' be the next divided difference in z. Its kernel has one more factor 1/(z' − z₃). So for any Λ, ⟨c⟩ ≥ Λ⟨c'⟩ − (finite). As ⟨c⟩ grows like 1/λ², ⟨c'⟩ grows more slowly, so c' has no pole. The same holds for all higher differences. The residue of A at P² = 0 is therefore linear in z = t²: spin 2, plus possibly spin 0. (Massless fields of mixed symmetry can also give t². The theorem does not exclude them.) The coefficient R is the total strength of spin 2, and R_v gives the bound. ∎

**Why growth at each fixed P is not enough.** An earlier version assumed only A = o(t²) at each P > 0. Then the theorem is false for a general amplitude. [attack101](../independent/attack101/report.md) gives other states with positive norms that cancel the pole of the tower. They obey I1, I3 and the first half of I2, and c(P) stays finite. The strength sits at the point P = 0. Their growth constant is C ∝ P⁻⁶, which just fails the second half of I2. So "nothing can cancel it" means: nothing whose growth is this mild near P = 0. The example is one amplitude, not a known theory.

**The pole of the tower.** In the closed nome q (LOOP.md), the order-q⁰ part of the integrand, averaged over positions and continued to P² = 0, is

| structure | massless term |
|---|---|
| ν = 3 | +16 a₁₃² |
| ν = 4 | −16 a₁₃² |
| ν = 2 | 0 |

with a_ij = α's_ij. The tower contains ν = 3 with weight ½. A fermion tower contains ν = 4 with weight −½. So both give the same positive amount, although they cancel in the tachyon.

*Normalisation.* With one boson and one fermion tower the integrand is constant, and it is fixed by the low-energy limit g⁴ st A^tree times the box. With loop length T = 2πα'/w the pole is g⁴t²/((4π)⁵ · 2πα') ∫dw e^{−πwα'P²/2} = g⁴t²/(2¹⁰π⁷α'²P²). The gluon tower alone is half of it.

*A test that never uses closed strings.* The referee summed the open-string levels directly (`../independent/attack66/disc.py`, rerun by the author). The forward discontinuity of the tower alone divided by t² is 0.0434, 0.0437, 0.0434, 0.0431 at α't = 3.5, 5.5, 9.5, 12.5. The pole predicts 1/(8π) = 0.0398 at infinity. With one fermion tower it is 0.0703, 0.0728, 0.0750, 0.0758, against 0.0796. So the growth like t² is visible in the open strings alone. The approach to the exact constant was not extrapolated.

*What is old and what is new.* That open-string loops contain closed strings is old (Lovelace 1971). That the annulus has a graviton pole with this strength is textbook. The new part is that **nothing else in the theory can cancel it**: every other state adds with the same sign. This also turns the textbook value into a lower bound. The assumptions are about amplitudes only. But Theorem 43 makes the trees those of the superstring, so the loop A_v is the known annulus.

*Comparison.* At tree level no lower bound on gravity could be proved (Propositions 50 to 54), and the string branch of Theorem 43 was the case in which trees do not force gravity.

**From spin 2 to general relativity.** A massless spin-2 particle must couple to all energy with equal strength (Weinberg's soft theorem), and at low energy its interactions are those of general relativity. This is quoted, not proved.

## Theorem J: the exact strength

*Assume in addition (R_X) and the hypotheses of Theorem F for all open strings on the N branes, spin and statistics, and no open tachyon. Let n be the number of towers (v, s, c) per colour-matrix entry, averaged over entries. Then* **κ² = (n/2) · g⁴/(2¹⁰π⁷α'²).**

*Proof.* By Theorem F the loop is a sum of the structures above, and each tower adds the same amount. ∎

*Check against the literature.* n = 2 is the D-brane relation κ² = g_D⁴/(2(2π)⁷α'²) with g² = 2g_D². The bosonic strings of type 0 have n = 1, half of that. This agrees with their branes having 1/√2 of the type II tension ([hep-th/9902196](https://arxiv.org/abs/hep-th/9902196)). So the bound of Theorem I is reached by type 0. With no closed tachyon (Theorem E), n = 2.

## Theorem K: four-particle trees are enough, if every tower string obeys the exchange rule

Theorem I took its trees from Theorem 43, which needs the counting rule for any number of gluons. That is not necessary.

**Hypotheses.** D = 10. Let 𝒯 be the set of strings reached from the gluon by repeated scattering off gluons. For X, X' in 𝒯 the *four-particle* trees with two gluons, A(X,1,2,X') and its reorderings, obey X1 to X4 of [TWOLEGS.md](TWOLEGS.md) with one common α' > 0. In X4 this holds for complex a, at each fixed b. The full trees of 𝒯 are single traces with colour matrices, as for the gluons.

**Theorem K.** *With these trees, I1, I2 and I3, the conclusions of Theorem I hold: a massless spin-2 singlet and κ² ≥ g⁴/(2¹¹π⁷α'²).*

*Proof.*
1. *Theorem F uses only these trees.* Each commutator of two emissions there is a residue of one tree A(X,1,2,X'). Products of three or more operators appear only through associativity of the operators, not through longer amplitudes.
2. *The set 𝒯.* It contains the gluon, a massless so(8) vector with one state per polarisation. By Theorem F, 𝒯 is one copy of the sector v. So masses, spins and all couplings (X, gluon, X') with M_X ≠ M_X' are those of the superstring's bosonic tower. For M_X = M_X' this needs a further argument, given in step 0 of Theorem AD in [LIFT.md](../multiparticle/LIFT.md).
3. *The four-particle trees.* At fixed b > 1, A(X,1,2,X') decays at large a, so its poles in a fix it. Their residues are products of the couplings of step 2. Analyticity in b gives the rest, and X1 gives the ordering A(1, Y, 4, X).
4. *The loop.* Its t-discontinuity with two strings of 𝒯 is the sum of |A(1,Y,4,X)|². This is all that steps 3 and 4 of Theorem I use. ∎

*What is gained.* Theorems 35, 39, 40 and 43 drop out for this result, with all amplitudes of five or more particles. *What it costs.* X1 is now assumed for the tower strings. Before, it followed from the all-gluon theorem. So this is a trade of assumptions, not clearly a weaker one, and the rating is unchanged. [EXCHANGE.md](EXCHANGE.md) reduces X1 to the four-gluon relation, integer levels and growth conditions; one of these is, given the rest, equivalent to X1. There are also infinitely many four-particle amplitudes, one for each pair X, X'. Refereed once, see below.

## Proposition L: four gluons alone are not enough for this argument

The four-gluon tree fixes the contribution of one pair of intermediate states, two gluons.

**Proposition L.** *Any finite set of pairs (X, Y) gives Im A(0, t) = O(t), up to logarithms. Its contribution to the sum rule converges and stays finite at P² = 0.*

*Proof.* A(1,Y,4,X) has 1 and 4 not adjacent, so it has poles only in the two momentum transfers. These are the string trees fixed in step 3 of Theorem K. At large t and fixed t₁ they grow at most like t^{1 + α't₁}, times a pole 1/t₁ from gluon exchange. (X4 is a different limit and is not what is used.) For massive X, Y the edge of the physical region approaches the pole as t grows, but the integral still converges. Squared and integrated over the eight transverse directions this is finite, and Im A = O(t). ∎

For the massless multiplet, α' = 1 and the units of `disc.py`, the leading term is Im A → πt/(12 ln²t) (`fourpoint.py`; the ratio to it rises slowly towards 1, 0.86, 0.91, 0.95 at t = 10², 10⁴, 10⁸). The closed formula is for bosons and fermions together and agrees with the lowest level of the v + s run of `disc.py`. The table below is for the bosonic tower v alone.

Share of the tower's Im A/t² by highest level included (`fourpoint.py`, from the level sums of `disc.py`):

| t | gluon pair only | levels ≤ 1 | levels ≤ 2 | levels ≤ 4 | all |
|---|---|---|---|---|---|
| 3.5 | .0238 | .0411 | .0434 | .0434 | .0434 |
| 5.5 | .0112 | .0291 | .0396 | .0437 | .0437 |
| 9.5 | .0041 | .0120 | .0229 | .0367 | .0434 |
| 12.5 | .0025 | .0068 | .0140 | .0284 | .0431 |

The same holds on separated sheets beyond the string length ([SHEET.md](SHEET.md)). So gravity is an effect of the whole infinite tower. No finite number of levels gives it. The four-gluon tree shows that the heavy strings exist and how two gluons couple to them. It does not fix how a gluon turns one heavy string into another, and those couplings are needed here. This shows that the present argument cannot work from four gluons. It is not a proof that no other argument can. At tree level four gluons failed as well (Propositions 50 to 54).

## Four dimensions

*Reduction, an illustration.* Let the gluons fill all ten dimensions, six of them compact with volume V. Then g₄² = g²/V and κ₄² = κ²/V, so

κ₄² ≥ g₄⁴ V/(2¹¹π⁷α'²).

For V = (2π)⁶α'³ this is κ₄² ≥ g₄⁴α'/(32π), a string scale of at least g₄²M_Pl/√(32π). With g₄² ≈ 0.5 and the reduced Planck mass M_Pl ≈ 2.4·10¹⁸ GeV that is about 10¹⁷ GeV. For smaller V the bound is weaker, so there is no universal number in four dimensions. The relation between g₄, V and κ₄ is standard in string models.

*Without strings the argument gives nothing.* In four dimensions, at fixed P² ≠ 0, the one-loop amplitude of Yang-Mills theory grows more slowly than t² and obeys I2 without any graviton. The step P² → 0 cannot even be set up, because the massless loop is infrared divergent there. Quantum chromodynamics is consistent without gravity.

## What is assumed, plainly

1. For Theorem I, all of Theorem 43 (Theorem K replaces it by four-particle trees with two gluons, and Theorems V and Y in [EXCHANGE.md](EXCHANGE.md) replace their exchange rule by growth conditions): the counting rule (R) for all n, growth under complex boosts, no tachyon, Yang-Mills at low energy, D = 10.
2. A massive pole exists. For pure Yang-Mills the loop in D = 10 grows like t³ in the forward direction, so I2 rules it out.
3. Unitarity at one loop, summed over the infinite tower.
4. I2, a twice-subtracted growth condition with control near P = 0. Without it the pole could be subtracted by hand. It is imposed on the coefficient of g⁴. The known arguments for such growth concern the full amplitude ([2202.08280](https://arxiv.org/abs/2202.08280)). So the bound is a statement at leading order in g.
5. I3. It excludes infinitely many massless species, double poles and essential singularities. (It can be weakened: c = ∫dρ(μ)/(P² + μ) plus less singular terms, with ρ a finite measure. This allows a continuum.) Without it, steps 1 to 4 still show that A is at least as singular as 1/P² on average.
6. For H and J only: (R_X), growth, positivity, spin and statistics.

## Referee, prior work, rating

A hostile review ([report](../independent/attack66/REPORT.md)) found no fatal error. It found four gaps in the first proof of Theorem I: overlapping cuts, a growth clause at P² = 0 that nearly assumed the answer, the missing I3, and a wrong argument against higher spin. The proof above is the repaired one. The author rechecked the averaging with separate code (`force.py`) and reran the referee's scripts. Nobody else has read the repaired proof. Theorem K and Proposition L were added later. A second hostile review ([report](../independent/attack67/REPORT.md)) read them by hand and found one missing hypothesis on colour (now added) and one wrong detail (corrected). It rates them 4 to 4.5 and 3.

A third review ([attack101](../independent/attack101/report.md)) confirmed the constant with new code and found the gap in step 2 that is described above. The second half of I2 is its repair. This repair has not been reviewed again. Theorem K inherits it.

Papers to cite, seen as abstracts or in part:
- [2403.07064](https://arxiv.org/abs/2403.07064): one-loop open strings at high energy, with graviton exchange in the non-planar diagram, the mechanism of step 4.
- [2606.09980](https://arxiv.org/abs/2606.09980): bootstrap of ten-dimensional gluons at tree level. Its bounds do not isolate the ratio of gauge and gravitational strength.
- [2305.10058](https://arxiv.org/abs/2305.10058): gravitational positivity bounds, which weigh loops against graviton exchange.
- [2411.04857](https://arxiv.org/abs/2411.04857): twice-subtracted sum rules for coloured particles with gravity. Gravity is assumed there. Here it is derived.
- [2102.08951](https://arxiv.org/abs/2102.08951): averaging over small momentum transfer, the method of step 2.
- [2212.08001](https://arxiv.org/abs/2212.08001) and [2406.07606](https://arxiv.org/abs/2406.07606): how Regge behaviour and loops balance a graviton pole in sum rules, the mechanism of step 4.
- [2310.10710](https://arxiv.org/abs/2310.10710): the open string from monodromy and unitarity at four points.

No earlier version of Theorem H or I was found in short searches.

[SIGMA.md](SIGMA.md) weakens I2 for the full amplitude and removes it for the tower when there are 16 supercharges.

**Rating** (referee): Theorem H 3 to 3.5, Theorem F 4 to 4.5, Theorem I 4.5 (novelty 4.5; attack104: 5 once the growth clause is proved for the string and its bosonic tower), whole chain 5 to 5.5. The conclusions are all known theories. A 6 would need weaker input for the trees, or a prediction not known from string theory.
