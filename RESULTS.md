# What this project proves

## Summary
A scattering **amplitude** is a function whose squared size gives the likelihood that two particles scatter in a given way. Here it
depends on the energy variable s and the momentum-transfer variable t. It has poles at s = m²+n (n = 0, 1, 2, ...), one for
each **level** of exchanged states. The **residue** at a pole is a polynomial in the cosine x of the scattering angle.
Expanding it in Gegenbauer polynomials (the analogues of Legendre polynomials in D spacetime dimensions) gives the
**partial-wave coefficients** c(n,j), one for each level n and spin j. **Positivity** means c(n,j) ≥ 0 for all n and j,
as it must be if the exchanged states have positive probability. The **critical dimension** D_c is the largest D at which
positivity holds. The project finds D_c, with a computer-assisted proof, for the Veneziano amplitude with external mass m²,
and reduces the question to 12 levels for a two-parameter family that contains it. Units are α' = 1.

## Theorem 1 (Veneziano amplitude)
Amplitude: Γ(m²−s) Γ(m²−t) / Γ(2m²−s−t). Poles at s = m²+n. Residue (with the sign of a physical propagator)
R_n = (1+t−m²)_n / n!, where (a)_n = a(a+1)...(a+n−1) and t = (n−3m²)(x−1)/2.

**Statement.** Let −1 ≤ m² ≤ 1/3 and 3 < D ≤ D_c(m²) = min(D2, D3, D4, D5). Then every Gegenbauer coefficient of every
residue is ≥ 0. For D > D_c some coefficient is < 0.

Put b = (1+m²)/2, a_n = (n+3)/2 − 3b and d = D−1.

- D2 = 1 + (2−3m²)² / (−m²(2+m²)) for m² < 0. D2 = ∞ for m² ≥ 0.
- D3 = 1 + 27(1−m²)/(3+m²).
- D4 = 1 + the smaller root d of (b²−1/4)(b²−9/4) d(d+2) + (6b²−5/2) a_4² (d+2) + 3a_4⁴ = 0, for m² < 0. D4 = ∞ for m² ≥ 0,
  and where the quadratic has no real root (m² below about −0.91).
- D5 = 1 + the smaller root d of (1−b²)(4−b²) d(d+2) + (10b²−15) a_5² (d+2) + 15a_5⁴ = 0.

Where it is finite above, D_n is where the spin-0 coefficient of level n vanishes. D4 = ∞ for m² ≥ 0 is a convention: that
coefficient can still vanish, but above D3, so it does not set the bound. Values: D_c(−1) = 26, D_c(0) = 10, D_c(1/3) = 32/5. Evaluated numerically, the level that sets the bound is 2 for m² from −1 to −0.522155, then 4 up to
−0.515763, then 5 up to −0.388368, then 3 up to 1/3. These switch points are numerical; the theorem is the minimum.

## Theorem 2 (hypergeometric family)
Amplitude (arXiv:2409.09561, a = 1): A(s,t) = 1/(m²−s) · 3F2(1, m²−s, 1+t+r−m²; 1+m²−s, 1+r; 1). Poles at s = m²+n,
residue R_n(t) ∝ (1+t+r−m²)_n / (1+r)_n. The case r = 0 is Theorem 1's amplitude. "Positive in D" means every Gegenbauer
coefficient of every residue is ≥ 0.

**Statement.** Let −1 ≤ m² ≤ 1/3, r > −1 and g = 1+m²+2r.

1. If g < 0, the amplitude is not positive in any D.
2. If 0 ≤ g ≤ 2, that is −(1+m²)/2 ≤ r ≤ (1−m²)/2, and D ≥ 3, the amplitude is positive in D if and only if its levels 1
   to 12 are. So D_c(m², r), where it is ≥ 3, is fixed by finitely many explicit polynomials in D.
3. On two lines D_c is explicit, wherever it is ≥ 3:
   - g = 0: D_c = 1 + (2−3m²)², for −1 ≤ m² ≤ (2−√2)/3 ≈ 0.195;
   - g = 1: D_c = 1 + 9(1−m²)², for −2/3 ≤ m² ≤ 1/3.

Examples: (m², r) = (−1, 0) gives 26 (bosonic string), (−1/3, −1/3) gives 10 (type-I value), (0, −1/2) gives 5.

## Theorem 3 (when finitely many levels decide)
For the same family put α = 1 + r − m², the value at x = 1 of the smallest factor of the residue. Full text: `criterion/CRITERION.md`.

**Statement.** Let g ≥ 0 and D ≥ 3, with no restriction to −1 ≤ m² ≤ 1/3 or g ≤ 2, and r not a negative integer.
1. If α > 0, only finitely many coefficients are negative in a given D, and one number N of levels, the same for every D ≥ 3 and for all
   (m², r) in a compact set, decides positivity.
2. If α ≤ 0, that is m² ≥ r + 1, every level n > 3m² has a negative coefficient, in every D ≥ 3. The proof is one line: the residue then vanishes at some x ≥ 1, where
   all Gegenbauer polynomials are positive.

Part 2 excludes the "potentially unitary islands" that arXiv:2409.09561 left open. The same criterion holds for finite sums of such residues, for
satellite terms, and (part 1 only) for closed-string products. N is not explicit.

**Growth.** As g → ∞ with m² bounded, 10 ≤ liminf D_c/g ≤ limsup D_c/g ≤ 11.06. The proof is computer-assisted (`criterion/linear.py`). A hand argument alone gives D_c ≤ (14.83+o(1)) g.
Both halves are complete: the lower certificate (10) passed on all 192 parts (`criterion/linear_lower.log`).

## Theorem 4 (six particles)
Full text: `multiparticle/MULTIPARTICLE.md`.
1. For r = 0 and every m² > −1 the Koba-Nielsen amplitudes violate unitarity at six points in every integer D ≥ 3. A state of norm
   −(3+2m²)/[2(2+m²)²] appears at level 2.
2. For m² > −1, factorisation on all poles, positivity and dihedral symmetry alone cannot exclude r ≠ 0. A high-energy condition is needed. This is an
   existence argument, not a candidate theory.
3. For m² > −1 and g > 0, below D_c, r ≠ 0 included, there is an explicit **five-point** amplitude: one integral with all five channels, exact
   factorisation and boundedness where all Re(X+m²) > 0. So a high-energy no-go for r ≠ 0 cannot come from five points.
   The same members have a **six-point** amplitude with exact, positive factorisation at all levels that is bounded jointly in all nine channel variables where all
   Re(X+m²) ≥ δ > 0. The key identity is checked exactly at levels 1 and 2 and the level-1 bound numerically on its building block; the convergence argument is by hand only. At five points, and at six in each single channel, the amplitude can be chosen to follow
   the leading trajectory wherever α(t) > −1 (Theorems 11 and 13 there). If A ~ s^α(t) is demanded for all t, r ≠ 0 fails already at four points, because of a fixed 1/s
   term; that conclusion was known (arXiv:2406.02665).
   **All n:** for m² > −1 and r ≥ 0, any member that is unitary at four points extends to every number of particles with exact factorisation, positive norms and a joint bound where all
   Re(X+m²) ≥ δ (Theorem 12 there). So these conditions add nothing beyond four points.
   **All n with Regge behaviour:** the extension can also be chosen to follow the leading trajectory wherever α(t) > −1, in every channel and in several compatible channels at once (Theorem 14 there). The amplitudes are
   explicit tree graphs with dressed propagators and one contact term, and rest on a four-point formula that needs no extra average. The rules for combining graphs are checked exactly for 4 to 7 particles; the
   estimates are by hand. So for m² > −1 only the strict form of Regge behaviour excludes r ≠ 0. The construction has free functions: it shows the conditions are too weak, it is not a candidate theory.
4. At m² = −1, 0 ≤ r ≤ 1, a gauge-invariant extension to all n with a massless vector exists, again with no high-energy control. This is
   argued by hand and one estimate is only sketched.
5. At m² = −1, r > 0, D < D_c, there is a **five-point** amplitude with a massless gauge vector that is gauge invariant, factorises exactly with positive norms, is bounded, and follows the leading trajectory wherever
   α(t) > −1 (Theorem 15 there). So these conditions do not exclude r ≠ 0 at five points. Six points are settled below (Theorem 21 there); seven or more are open. By hand, with the algebra checked exactly (`multiparticle/gauge5.py`).
   The next piece of the six-point problem, two vectors and two scalars, does not exclude r ≠ 0 either (Theorem 16 there, `multiparticle/vector2.py`). A stronger test, positivity with Regge behaviour averaged along the
   poles, gives no contradiction: the forward strength it demands falls like 8/log m, below the cap 4/(1+r) set by the vector's charge (derived by hand, not a full proof; checked to level 400).
   No amplitude satisfying that stronger condition was found: finite satellite sums appear to fail, and infinite ones fit levels 2 to 12 but not beyond. Nor can the fixed-s sum rules of this amplitude exclude any r (Theorem 17 there,
   `multiparticle/sumrule.py`). The coupled system with four vectors does not decide it either in D = 4 kinematics (Theorem 18 there, `multiparticle/fourvector.py`; one input checked numerically). At five and six points the obstruction named after Theorem 15 is removed for emission from the external lines: a weighted
   soft block is gauge invariant with Regge behaviour in every channel, while the standard Low completion is not (Lemma 19 there, `multiparticle/softblock.py`). The full five-point amplitude with one vector, all poles
   included, exists with gauge invariance, the bound and Regge behaviour (Theorem 20 there, `multiparticle/lift5.py`; proof by hand, checked numerically with levels 0 to 2). With it a six-scalar
   amplitude with all these properties exists too (Theorem 21 there, `multiparticle/lift6.py`; proof by hand, checked numerically with levels 0 and 1). So r ≠ 0 is not excluded at six points; seven or more are open.
   Requiring residues with a common denominator at integer Y would force r = 0, but that is an extra assumption (Proposition 22, `GRH_NOTE.md`). So would a zero of the four-point amplitude at s + t = 2m², equivalently no constant term in its expansion about s = t = m²
   (Proposition 23 there, `multiparticle/lowenergy.py`; a short consequence of the expansion in arXiv:2302.12263).

## Theorem 5 (what singles out the string)
Full text: Theorem 26 in `multiparticle/MULTIPARTICLE.md`.

**Statement.** Take tree amplitudes of one self-conjugate scalar φ with a cubic coupling. Assume evenly spaced levels m² + n with φ alone at level 0, exact factorisation with positive norms, level-n states with at most n tensor indices, and **residue pairing** at six points (arXiv:2610.01101: where poles of two
crossing channels meet, their residues agree). No spinning tachyons are allowed. Then, at levels ≤ 2, either only scalars are exchanged, all with the same coupling, or m² = −1, D ≤ 26 and the residues are those of the bosonic string. The proof uses residues at levels ≤ 2 only. With pairing for every number of particles the conclusion holds for all residues at all levels.

No four-point formula, mass or high-energy condition is assumed. The classification of paired residues is that of arXiv:2610.01101; at the levels needed it was confirmed by a separate exact solve (`multiparticle/uniqueness.py`). The other inputs are part 1 of Theorem 4 and a short factorisation argument.
Pairing itself is assumed, not derived, and the proof was refereed once (correct with repairs, since made).

**The spacing can be derived too** (Theorem 28 and Corollary 29 there). Leave the masses unknown and ask for pairing at five points whenever 2p_1·p_3 ≥ 0, where 1 and 3 are the two non-neighbours. If no gap between levels is larger than the first, and φφ exchanges a vector at the first level, the levels must be evenly spaced.
Then m² = −1 and D ≤ 26 follow in units of the spacing. How to state pairing for uneven masses is a choice; a second natural rule gives the Coon spectrum 1 + q + ... + q^{n−1} instead. The step from the pairing relations to the spectrum is machine-checked (`lean/Spectrum.lean`).

**Superstring type** (Theorem 30 there). The Neveu-Schwarz amplitudes with a free mass have a state of negative norm at six points for every m² > −½, in every dimension, so only m² = −½, D ≤ 10 is left. This holds inside that family; pairing alone did not select the family.

**Closed strings** (Theorems 31 and 32 there). For amplitudes symmetric under all permutations, with −1 ≤ m² < 0 and a spin-2 state exchanged at the first level, pairing at five points forces evenly spaced levels. Under the index rule this needs no condition on the gaps and excludes the Coon spectrum; under the sign rule the proof assumes no gap larger than the first. The mass is not fixed by this. An evenly spaced closed-string spectrum was already derived at four points from other assumptions (arXiv:2408.03362). Theorems 31 and 32 have not been independently reviewed. Inside the known family of integrals over points of R^N, positive norms leave only N = 1 (open string summed over orderings) and N = 2 (closed string); that last fact is known in substance since 1991.
We did not manage to derive the family itself from pairing at six points, so there is no closed-string version of the uniqueness theorem yet.

**Five gluons** (Theorem 33 there). With maximal supersymmetry in 4D, string monodromy, massive poles only at the integers, no tachyon and the superstring's bound on the degree of the residues, every maximal residue of the four- and five-gluon amplitudes is the open superstring's. Residue pairing is derived here, from monodromy and the absence of tachyons. Monodromy is assumed, and without it the statement is false.
Most of this was already known: Boels and Hansen (arXiv:1402.6356) did it in 2014, assuming a Yang-Mills basis where we use supersymmetry.
Only residues are fixed, not contact terms. Checked by `multiparticle/gluon5.py` and refereed (`independent/review33/REVIEW.md`): correct with repairs. The repairs have been checked by the author only.

**Any number of gluons** (Theorem 34 there). With 16 supercharges, string monodromy for all n, no tachyon, and power-law growth with exponent below 2 under boosts continued to complex values, all tree amplitudes are the open superstring's. The evenly spaced spectrum comes out. Monodromy is a stringy input and is assumed. The proof is by hand. It uses known facts about disk integrals, quoted from the literature. A separate internal review attacked it, found gaps in one step, now repaired, and no counterexample (`multiparticle/attack34/`). A second internal review then refereed it (`independent/review34/REVIEW.md`): correct with repairs. A further review of the repairs, including the new proof of one lemma (`independent/review34b/REVIEW.md`), found the theorem correct and asked for repairs to one hypothesis's wording and to the proof; these last ones have been checked by the author only.

**Without supersymmetry** (Theorem 35 there). For the gluon amplitudes alone, in 4 to 10 dimensions, supersymmetry can be dropped: monodromy, no tachyon, Yang-Mills gluon exchange at massless poles and the growth bound already give the superstring's. A hostile review found that the proof still used supersymmetry for four gluons, and that in four dimensions an F³ term slips through unless massless poles are also Yang-Mills where all invariants vanish together. Both are repaired; ten dimensions needed only the first. A second hostile review confirmed the proof and showed that five gluons remove the F³ term without an extra assumption. Rating 5, novelty 4.5. By hand.

**Where monodromy comes from** (Theorems 39 and 40 there). Monodromy itself follows from a weaker assumption: that the ways of inserting one gluon into a fixed ordering obey two linear relations, whose coefficients are unknown functions of the momenta. Consistency at six points gives a functional equation whose only solutions are the sine of the string, its field-theory limit, and the sinh. In 10D with 16 supercharges, no tachyon and the growth bound, only super-Yang-Mills and the open superstring are left. The effect was seen order by order in arXiv:2212.13998 and arXiv:2302.04895, under a weaker assumption (a minimal number of independent orderings). That assumption implies ours at four and five points, but not at six or seven: Propositions 41 and 42 give a counterexample (at seven points an existence proof with a computer enumeration). Whether it does when imposed for all n is open. Adding the growth condition does not help at any finite number of particles (Proposition 45). By hand, author only; the functional equation is checked by `multiparticle/monodromy.py`.

**The combined statement** (Theorem 43 there). In 10D, for any number of gluons and without assuming supersymmetry: if inserting one gluon leaves two linear relations with one rule for all labels, all poles are planar, there is no tachyon, massless poles exchange only gluons with the Yang-Mills vertex, and growth under complex boosts is softer than spin 2, the tree amplitudes are Yang-Mills or the open superstring. Squared by KLT: gravity with B-field and dilaton, or type II. It was refereed in a second internal review: correct with repairs, no counterexample, and no earlier version found. Theorem 35, on which it rests, has now survived a hostile review. Rating 5.5, novelty 5. The string slope is no longer an input; a second review confirmed this and left the rating unchanged.

**Gravity directly** (Theorem 46 there). Graviton trees with maximal supersymmetry, only massless particles and growth softer than spin 4 are those of supergravity for any number of particles. This makes no assumption on halves, but it is close to known results and says nothing about strings.

**Paper draft.** Theorems 35, 39, 43 and 58 are written up, with full proofs, in [paper/main.pdf](paper/main.pdf) (source `paper/main.tex`).

**Fermions and the gauge group.** On the string branch of Theorem 43, positive norms give D ≤ 10 (known fact, 2201.11575). In D = 10, if every open string responds to gluons by the same rules as the gluon tower (a strong assumption, since derived from exchange relations for trees with two arbitrary legs, which follow from a counting rule for those legs, [tendim/TWOLEGS.md](tendim/TWOLEGS.md), [tendim/FORCE.md](tendim/FORCE.md); one hostile review, no error found) and the one-loop four-gluon amplitude has no closed tachyon, there is exactly one fermion tower per boson tower; for one simple colour group anomaly freedom then leaves SO(32), USp(32) and U(32). By hand; survived a hostile attack, which rated it 4 to 4.5. Full text: [tendim/TENDIM.md](tendim/TENDIM.md), [tendim/LOOP.md](tendim/LOOP.md). Later addition (Theorem BB, [tendim/GROUP.md](tendim/GROUP.md)): applied to each pair of string ends, the tachyon condition also excludes strings between different gauge factors, and because gravity must act between all gluons there is only one factor. The strength is then exact, κ²α'²/g⁴ = 1/(2⁹π⁷) for SO(32) and USp(32) and 1/(2¹⁰π⁷) for U(32), the first equal to the textbook type I value. One hostile review: no fatal error, rated 3.5 alone. The number 32 needs that every string end belongs to a gauge factor, or a counting condition in its place. Two further steps, one hostile review each, no fatal error. For strings that gluons cannot make, the relation between the two edges of the string follows from growth and gauge invariance; the rest of the exchange rule is replaced by growth conditions, one of them equivalent to it (Theorem CC, [tendim/EXCHANGE.md](tendim/EXCHANGE.md), 3 to 3.5). If the one-loop four-gluon amplitude has no massless tadpole, only SO(32) is left; the clause on string ends is still needed (Theorem DD, 2.5 to 3; the finiteness itself is known since 1985). The chain stays at 5.5.

**Strings force gravity, with a minimum strength** (Theorem I in [tendim/FORCE.md](tendim/FORCE.md)). Ten flat dimensions, U(N) or SU(N) with N ≥ 4, leading order in g. Take the string branch of Theorem 43, one-loop unitarity, a growth condition with control near zero momentum transfer, and simple singularities there. Then two gluons without a common colour index must exchange a massless spin-2 particle, with κ² ≥ g⁴/(2¹¹π⁷α'²). No other open or closed string is assumed, and none can cancel it. The graviton in open-string loops is old; that it cannot be cancelled, and the lower bound, were not found in the literature. By hand; a hostile review found four gaps, since repaired. A third review confirmed the constant and found a fifth gap: without the control near zero momentum transfer other states can cancel the graviton pole. This is now an assumption. Referee's rating 5, novelty 4.5. Later addition, one hostile review: four-particle trees with two gluons and two arbitrary tower strings suffice in place of Theorem 43, if the exchange rule is assumed for all of them, while four-gluon trees alone do not suffice for this argument, because any finite number of string levels leaves the sum rule convergent (Theorem K, Proposition L). That exchange rule in turn follows from the four-gluon relation and one decay condition, which says that a signal running along a string does not beat light running along it (Theorem V, [tendim/EXCHANGE.md](tendim/EXCHANGE.md); one hostile review, rated 3.5 to 4). With 16 supercharges and level spacing tied to the same scale the four-gluon relation follows as well (Theorem Y, a corollary of arXiv:2610.27084). Given the rest, the condition is equivalent to the rule, so this is a reformulation with a physical meaning. Relations for 2k+2 gluons prove the rule only for strings that k gluons can make, and for every k these miss almost all strings at high levels (Proposition U). In a bosonic toy model the pairs of strings made by two light strings carry a falling share of the loop (about 50 percent on 25-dimensional and 30 percent on 10-dimensional sheets at S = 38/α'), which does not support a proof from six gluons (numerical). In the superstring with coincident branes numerical evidence and a heuristic argument point the same way: the pairs fixed by six-gluon residues give only a finite part of the sum rule. The result tolerates errors: if the tower's trees differ from the string's by a relative error δ < 1 at high energy, the massless graviton remains with κ² at least (1 − δ)² times the bound; a lower power of growth gives it a mass instead ([tendim/ROBUST.md](tendim/ROBUST.md), two hostile reviews, 2 to 2.5). The Regge form used holds only when the product of the two levels is small against S; beyond that only the toy was tested. On separated four-dimensional sheets the forward coefficient of two gluons is at least κ²_min/(4π³y⁴), and beyond the string length only the infinite tower can give this power law ([tendim/SHEET.md](tendim/SHEET.md), rated 3.5). The known function 1 + λα'²/y⁴ around N sheets is reproduced, not derived anew.

**Nine dimensions, and counting an extra one** (Theorems EE and FF in [tendim/NINE.md](tendim/NINE.md)). Take gluons in nine dimensions with 16 supercharges and assume the superstring's trees for them and their scalar partner. With a discrete spectrum a massless graviton is forced again (and also in eight dimensions). If in addition string-scale states have their natural size, and the light states attract at most A times as much as the open-string loop, the summed strength of the spin-2 states below mass M must grow in proportion to LM up to constant factors, with L = 2C/κ² and C = g⁴/(2¹⁰π⁵α'). On average over a wide range that is the growth for one extra dimension; the spectrum itself need not look like one. Growth at least this fast is derived, growth at most this fast is assumed. By hand; two hostile reviews, repairs made, EE rated 3 to 3.5 and FF 3.5 to 4. Nothing follows in seven dimensions or fewer.

**Gravity as a count of stretched strings** (Theorems GG and HH in [tendim/STRETCH.md](tendim/STRETCH.md)). Assume that all open strings between two pairs of gluons scatter like ten-dimensional superstrings with a mass offset, and that nothing else contributes at order g⁴. In nine dimensions, with a discrete spectrum and in the limit of a long extra direction, the offsets and the spin-2 masses are Fourier transforms of each other. Gravity's strength is the density of offsets, the spin-2 states are counted with the constant L/π, a stretched string of length at most L must exist, and if the shortest has length L the gluons see the spectrum of a circle. In four dimensions two separated gluon sheets attract by Newton's law if and only if the number of open towers lighter than m grows as νm⁶, and then κ² = 3νg⁴/(8π⁴α'²). For flat tori this is known. By hand; two reviews, repaired, rated 4 to 4.5 and 3 to 3.5. It does not derive gravity in four dimensions. The assumption on the scattering of stretched strings follows from exchange relations for trees with two arbitrary legs, if scalars obey them without a twist (Theorem II, [tendim/FLAT.md](tendim/FLAT.md)): every such string is one of the four superstring towers, stretched along a vector in flat space. One hostile review for five to nine dimensions, repaired, rated 4; two more internal reviews covered four dimensions; two steps of the proof were replaced. Without the no-twist condition strings between different kinds of branes are counterexamples.

**Gravity from a finite space of gluon sheets** (Theorem JJ in [tendim/SLIDE.md](tendim/SLIDE.md)). The scalars of a maximally supersymmetric gauge theory are positions of gluon sheets. If trees with all sheets together are those of the superstring, and the space of positions has finite volume V, then sheets moved around closed paths give infinitely many stretched strings, and these force a graviton with κ² ≥ K₀/V in five to nine dimensions. In four dimensions this needs more. A locality condition would do, but it does not follow from positivity and growth (three counterexamples). A replacement is Theorem LL in [tendim/REGGE.md](tendim/REGGE.md): if exchanged light states near spin 2 add with positive strength, and nothing massless is exchanged at one higher spin, there is a graviton with κ₄² ≥ K₀/(2V). The first assumption carries the content. It cannot be derived from positivity in two channels and crossing: a referee found an explicit counterexample. The inputs come close to "D-branes on a torus", where the answer is known. By hand; attacked and repaired several times, LL by two referees. Rated 3.5 to 4.5 for JJ and 4.5 for LL.

**Gravity from Gauss's law** (Theorems NN and OO in [tendim/GAUSS.md](tendim/GAUSS.md)). With 16 supercharges the F⁴ coefficient of two gluon sheets is a potential on the space of their positions, and the stretched W bosons are its charges. If the space is closed, the charge must be balanced, and only the gravity multiplet can do this. The strength follows from low-energy data: κ² a = (2π)^{5−d} e⁶/(2V'), in four to nine dimensions, without string trees and without the four-dimensional assumption. Conversely, with gravity two sheets meet or mix strongly within a distance set by their mixing. If they mix weakly away from one meeting point, the space is closed at leading order. Weak mixing is assumed, and positivity for two sheets does not give it. The differential equation is known. The step from closed space to gravity and the formula were not found in short searches. By hand; two reviews of NN and three of OO, all internal, repairs included. Rated 5 each and 5.5 together.

**The counting rule from three particles** (Theorem AB in [multiparticle/TWIST.md](multiparticle/TWIST.md)). The combination of insertions that vanishes for the string has no poles at any n if reflection parity alternates from level to level, a rule for three particles. High-energy decay then makes it zero, so string monodromy, and with it the open superstring, follows without the counting rule. Integer level spacing and a decay rate fixed by it are assumed instead. The decay condition is equivalent to the relations, so this is a reformulation and not a weaker input. The four-particle case is known ([2610.27084](https://arxiv.org/abs/2610.27084)); the version for all n with massive external states was not found elsewhere. By hand, with numerical checks; refereed (`independent/attack110`): correct with repairs, the repairs checked by the author only. Referee: 5/10, novelty 3.

**From four particles to any number** (Theorems AC and AD in [multiparticle/LIFT.md](multiparticle/LIFT.md); a version of AC is the second main theorem, 1.3, of the [gluon paper](paper/main.pdf), which gets the gluon trees without Theorem F by asking that they fall already below s₁₂ = 2; [review](independent/attack114/report.md), [second check](independent/attack114/recheck.md)). In ten dimensions, given factorisation on states of positive norm and ordinary Regge falloff for any number of particles, and a growth bound near zero momentum transfer for four, the exchange relation of four gluons and the crossing-time condition on four-particle trees fix all trees of the gluon tower: they are the open superstring's. No relation and no exponential rate is assumed above four particles. The same four-particle input enters the bound on gravity. The crossing-time condition covers every tower string and is equivalent to the string relation there. That the string's own trees fall in this way, for any number of particles and any tower states, is Lemma L there. By hand, with numerical checks. Refereed (`independent/attack111` to `attack113`; the third read the full text): correct with repairs, the last ones checked by the author only. 5.5/10, novelty 3 for AC and 4 for the chain. The review also found a gap in Theorem K (couplings of states of equal mass), now closed there.

**Second paper draft.** Theorems SS′, TT, WW and XX are written up in [paper2/main.pdf](paper2/main.pdf) (source `paper2/main.tex`), with a shorter proof of the averaged equation: contracted with a null vector, the F⁴ equation loses every term except the W charges, so no scaling limit is needed. One hostile review ([report](independent/attack109/report.md)): no fatal error, two missing assumptions and seven minor points, since repaired; the repairs were not reviewed again. Rating 5, novelty 5. By hand, except the algebraic steps listed in its appendix (Lean). In d = 8 and 9 the F⁴ equation is assumed. Theorems YY and YY′ are not included.

**One W boson bounds all vector multiplets** (Theorem SS′ in [tendim/BOUND.md](tendim/BOUND.md)). Take gravity with 16 supercharges in 4 to 9 dimensions, a moduli space of finite volume and a lattice of charges. If one W boson becomes massless somewhere, there are at most 26 − d vector multiplets. The proof averages the F⁴ equation in a region where k = 10 − d small circles appear, and uses that W bosons bring Weyl reflections. No strings, anomalies or closed position space are assumed. The bound is that of Kim, Tarazi and Vafa, who used string probes, and in the limit the condition is the Green-Schwarz one of 1984. The route was not found in short searches. Known theories of reduced rank satisfy the averaged equation with the right weights. Theorem TT there derives the total-charge condition of orientifolds, 2N + s + 2^{6−k}p = 32, from the same input. By hand with exact checks of the algebra. Theorem WW in [tendim/RANKS.md](tendim/RANKS.md) compares two limits of the same theory. In nine dimensions only 9, 10 or 17 vector multiplets are left, or at most 4, and in eight 9, 10, 11 or 18, or at most 5. With the known parity rules and above the threshold these are 9 and 17, and 10 and 18, as in string theory. Montero and Vafa had these numbers from other assumptions. Theorem XX there goes from the numbers to the charge lattice. With the maximal number 26 − d of vector multiplets it must be the even self-dual lattice of the heterotic string, and with 9 in nine dimensions it must be that of the CHL string. Theorem YY in [tendim/NINERANK.md](tendim/NINERANK.md) removes the value 10 in nine dimensions without any anomaly, if finite volume and the integral charge lattice also hold after reduction on a circle. Theorem YY′ there removes 11 in eight dimensions in the same way, without a circle. It survived a hostile review. Its first proof had two gaps. The repaired proof survived a second hostile review. In nine dimensions the result was claimed before from Swampland conjectures; the route is new as far as short searches show. Ratings after hostile attacks and second internal reviews: SS′ 5 to 5.5, TT 4.5 to 6, WW 5, XX 5.5 to 6, YY 4 to 5, YY′ 4. The supporting theorems PP, RR and SS (counting sheets on a small closed space, and where that space comes from) are in [tendim/RANK.md](tendim/RANK.md), reviewed twice internally and rated 4 to 5.5. Whole chain 5 to 6 (6.5 according to the second internal review, without YY). Theorem ZZ in [tendim/EQUATION.md](tendim/EQUATION.md) derives the F⁴ equation from supersymmetry for all these dimensions. For 4 to 7 dimensions this was known (1702.01926), so it is rated 3 and does not raise the chain. The method does not fix the lattice with 10 vector multiplets in eight dimensions, nor the numbers in seven.

**The two chains meet** (Theorem Ω′ in [tendim/MEET.md](tendim/MEET.md)). Take open-string gluon trees from the gluon chain, and 16 supercharges, gravity and the F⁴ equation on a large circle from the gravity chain. Together they give SO(32), no other vectors, and the strength of gravity, without anomalies, finite volume or loops of massive open strings. The strength is the one the gluon chain finds from its one-loop argument. The number and the logic behind it are known (Tseytlin 1995). A hostile review rated the first version 4 (novelty 3) and proposed this stronger one, which it put at 4.5 (novelty 3.5).

**Supersymmetric gluons and type I supergravity** (Theorem Σ in [tendim/SIGMA.md](tendim/SIGMA.md)). With 16 supercharges the lower bound on gravity holds with a much weaker growth condition: twice-subtracted growth on one line of imaginary energy and less than exponential growth elsewhere, with some control at small momentum transfer. If anomalies also cancel, the theory is type I supergravity with SO(32), and it sits exactly on the bound. So the strings made by the gluons exhaust the sum rule at leading order. A hostile review found a gap in both lemmas (repaired since, not reviewed again) and pointed out that the anomaly part is mostly textbook. Rating 4.5, novelty 4. By hand.

**The heterotic branch, for four gluons** ([tendim/HETEROTIC.md](tendim/HETEROTIC.md)). Take gluons and gravity in ten dimensions with 16 supercharges, both at leading order in the same coupling. Anomaly cancellation and a published six-gluon equation then force a massive gluon resonance at exactly m² = g²/κ². With the other assumptions of that paper the whole four-gluon amplitude is the heterotic one, for SO(32) or E8 × E8. It is also assumed that the six-gluon tree has no parity-odd part, and an explicit term shows that this is a real assumption. Two hostile reviews found no error; the second rated it 4 (novelty 3.5), because most steps are in the literature. The new point is that the anomaly fixes the constant. Nothing is shown for more than four gluons in this branch, and no concrete way to do so is known to us.

**Gravity forced by gluons.** Suppose the orderings of the four-gluon amplitude obey the field-theory relations and have a massive pole (SU(N ≥ 4), 16 supercharges, softness, finitely many spins at each mass, positive norms in every colour channel). Then two gluons must exchange a colour-singlet spin-2 state below the first massive level: a graviton if there is a mass gap (Theorem 48 in `multiparticle/MULTIPARTICLE.md`). Gravity is an output here. It is not enough that massive states exist: a hostile review found an example with coloured massive states only in the products of traces and no graviton, so an earlier wording was false. The heterotic string is an example and sits exactly on the bound (`multiparticle/forced.py`). It is also a third solution of the counting rule (R), so Theorem 43 needs an assumption that excludes it (planar poles there; see the three cases of Theorem 59 below). By hand; a referee's partial report found it correct with repairs.

**How strong must that gravity be?** The guess "at least the gluon coupling divided by the lightest massive mass squared", which the heterotic string saturates, is false. Mixtures of heterotic amplitudes with different string scales pass every four- and five-gluon condition with gravity as weak as we like, but not zero (Propositions 50 and 51). Gluon-graviton scattering does not help either. Adding graviton-graviton scattering does: then no mixture of different scales survives, and the guess holds for all such mixtures (Proposition 52). But it fails for general amplitudes: a computer search over the whole four-particle system found explicit amplitudes with gravity at 5/6 of the guess, with the gluon coupling to the first massive level also held at the string's value, and a second set which, if positive at every level, lets gravity become as weak as we like (Proposition 53). These were checked in four dimensions with SU(4) at levels 1 to 25, 30, 40, 60 and 80, not proved at all levels. An earlier value of 0.75 is withdrawn: a referee found that those amplitudes grew too fast. The better guess, gravity at least a constant times the gluon coupling to the first massive level, fails with constant 1 and reaches 0.65 for gluons alone (0.49 in a larger family, checked only to level 13). No bound of this kind can be proved by positive sum rules, because an amplitude with infinitely many spins at one mass passes them all without gravity (Proposition 54). Whether a smaller constant works when each mass has finitely many spins is open. These examples do not survive six gluons, if the published six-gluon condition applies (4D supersymmetry and an extra parity, see below): then the first guess, gravity at least the gluon coupling divided by the lightest massive mass squared, holds. Propositions 50 to 52 are by hand; numbers from `multiparticle/gravmin.py`, `multiparticle/ghscat.py` and `multiparticle/gravsdp.py`; author only.

**Which spins gravity must contain** (Theorems 55 and 56 there). The strength has no bound so far, but the spins do. Under the same assumptions, with slightly stronger softness, every massive gluon resonance of spin up to 3 + J needs a colourless particle of spin at least 2 + J that is strictly lighter. With a mass gap the first massive level of the gluons is then fixed up to one number and has no spin above 3. The heterotic string meets this exactly at every level. Both this and "gravity forced by gluons" hold for every simple gauge group except SU(2), including the heterotic string's SO(32) and E8. By hand; refereed in a second internal review as correct with repairs, which have been made. The referee also showed that SU(2) is a true exception. The colour step is checked by `multiparticle/groups.py`, and a search that tried to remove the lighter particle failed (`multiparticle/gravmin.py spin4`).

**One massive pole in the gluon orderings forces unbounded spins** (Theorem 57 there). If the graviton trajectory starts at spin 2, a massive pole in the gluon orderings, the lowest at mass M_1, forces infinitely many gluon resonances with unbounded spins, and for every even n ≥ 2 a colourless particle of spin at least n + 2 with mass at most n·M_1. The method is close to arXiv:2612.07430, and Kaplan and Kundu (arXiv:2008.05477) reached a similar message from causality, with gravity assumed. By hand, not refereed; one inequality checked by `multiparticle/tower57.py`.

**Planar poles and integer levels come out** (Theorem 58 there). Outside the field-theory case, the counting rule plus finitely many spins at each mass (with planar massless poles, on the gluon only and with Yang-Mills vertices, no tachyon and real masses, all assumed) forces every massive pole into a channel of neighbouring gluons, and the masses squared onto equally spaced levels, for any number of gluons. Theorem 43 assumed the first. This leaves three cases for the orderings (Theorem 59): Yang-Mills, the open superstring, or field-theory relations with massive poles in non-planar channels. In the third case, if such a pole is already seen with four gluons, gravity and unbounded spins follow from Theorems 48 and 57 under their assumptions. The third case is everything else, and it is not solved for all numbers of gluons. Both are by hand and not refereed; a hostile review found no error in them. Theorem 58 uses Theorem 39 in a wider setting than the one refereed, and Theorem 59 also rests on Theorems 35 and 57, which are not refereed. Theorem 58 was checked for four to six gluons by `multiparticle/planar.py`.

**Five gluons do not force the heterotic tower** (Corollary 60 there). Mixtures of heterotic amplitudes with different level spacings pass all four- and five-gluon conditions used here. They fail at six gluons. Whether external gravitons exclude them is open; an earlier claim that they do was wrong. By hand, author only.

**Six gluons in the third case.** This was solved by others: Huang, Wan, Wang and Zhou (arXiv:2612.39162, 24 December 2026), after Chiang, Huang and Weng (arXiv:2610.12318). With 4D supersymmetry at six points and an extra parity, six gluons force a graviton as soon as there is any double trace. Adding positivity and a growth condition gives evenly spaced levels and the closed-string function at four gluons. Two solutions remain, not one: the heterotic string's and one of asymmetric type II form. Our own additions are small (Proposition 61): finite spin alone already gives even spacing up to finitely many missing levels, and in ten dimensions the second solution is excluded for every simple gauge group of rank at least 3 (almost immediate from their bounds once gravitons are included). For SU(N ≥ 4) in ten dimensions, if their condition carries over, only the heterotic function is then left at four gluons. Five or more legs stay open. By hand and `multiparticle/sixgluon.py`; author only.

**Two smaller results.** A four-graviton amplitude built from finitely many Gamma functions has evenly spaced levels, up to finitely many, and is Virasoro-Shapiro times a rational function (Proposition 47). Positivity excludes, for either sign, the six-point satellites that Proposition 45 used against "minimal rank plus soft growth" (Proposition 49, `multiparticle/satpos.py`). Other satellites are not covered. By hand, author only.

**Gravity** (Corollary 36, Proposition 37 and Remark 38 there). If the graviton amplitudes are built from two open-string-like halves that each obey the rules above, they are the type II superstring's for all n. That is a short consequence, and the assumption is on the halves. Conditions on the graviton amplitude alone are known not to suffice at four points (arXiv:2012.15849). The published six-point condition, which assumes an extra parity, excludes that counterexample for every ε ≠ 0. Most of the ingredients are published. Checked by `multiparticle/gravity.py`; author only.

## How it is proved
**By hand (written arguments).**
- Each coefficient is rewritten as one Taylor coefficient, which obeys a recurrence in n − j (from the Bessel equation).
- For large n − j the recurrence has non-negative weights (the "bulk"). The remaining weights (a "strip" of small width)
  are removed by an exact substitution identity (also checked on 400 random exact cases).
- Positivity at one D implies positivity at every lower D in range (Gegenbauer connection formula).
- Sharpness: just above D_c a spin-0 coefficient is negative, and by the previous point a violation cannot heal at higher D.
  This uses the closed forms of the four spin-0 coefficients and approximate zeros of two discriminants.

**By computer certificate (exact rational arithmetic; signs are shown with Bernstein coefficients, not sampled).**
- Theorem 1: the bulk and strip signs on 200 mass intervals, and the trajectories with small n − j for all n ≥ 61
  (`alllevels.py`, `trajectories.py`); levels n ≤ 60 (`certify.py`).
- Theorem 2: a subdivision of the (m², g) rectangle. The files record 800 of 800 cells, 978 boxes, no failures
  (`hyper.py cover`), and the two explicit lines (`hyper.py lines`).
- Floating-point arithmetic only helps choose trial values of D and subdivisions.

**Trusted.** The Python interpreter, the python-flint library (exact arithmetic), and the project's own scripts. The parts
checked by a proof assistant are listed under Verification status; the certificates are not among them. The run results above are those recorded in the project files; they were not re-run for
this summary.

## What is not proved
- **Numerical observations only:** that a spin-0 coefficient does not always set the bound in the family (at m² = −1 a
  vector goes negative first for small r > 0; the binding coefficient is (8,3) at g = 2 and (15,8) at r = 2, D ≈ 67,
  checked to level 22); that D_c at m² = −1 grows from 26 at r = 0 to 35.4 at r = 1/2 and about 45.5 at r = 1. Theorem 2
  says levels 1 to 12 settle any single point with g ≤ 2, but no theorem gives this growth for all r.
- **Outside the ranges of Theorems 1 and 2:** m² < −1 or m² > 1/3; g > 2; D below the stated lower limits. The point r = 2 above is outside. Theorem 3 reaches
  there, but without saying how many levels are enough.
- **The exact growth constant.** D_c/g → 11.0567 is numerical; only the range 10 to 11.06 is proved.
- **More than four particles.** Positivity here is a necessary condition only. arXiv:2609.28617 tests n-point versions at
  general intercept (that is, general m²) and finds that only m² = −1 (the bosonic string, r = 0) passes all its multi-particle tests.
- **Real string theory above 26 dimensions.** Nothing here says it exists. A value D_c > 26 means only that this
  four-point function passes this one test.
- The repository's dark-energy fit (`quintessence.py`) is a reproduction and belongs to neither theorem.

## Known and new
"Not found" means not found in a non-exhaustive search. It does not establish novelty.

| Piece | Status and source |
|---|---|
| The family, numerical D_c, part 1 of Theorem 2, positivity in part of the region | arXiv:2302.12263, arXiv:2409.09561 |
| Veneziano D_c(m²) numerically (4% accuracy, 50 levels); a spin-0 state sets the bound | arXiv:2201.12331, which also posed the question of proving it |
| m² = −1, D ≤ 26 at all levels; the method (recurrence, positive bulk, finite strip) | arXiv:2608.25183 |
| Veneziano m² = 0, D ≤ 10 (residue is the type-I one times 1+x) | arXiv:2502.20372 |
| (m², r) = (0, −1/2), D ≤ 5 | arXiv:2502.20372 |
| The D2 formula | zero of c(2,0) in arXiv:2201.12331 eq. 42 |
| The D3 formula, D = (30−26m²)/(3+m²) | zero of eq. 144 in arXiv:2609.28617 |
| g = 0 formula as an upper bound (spin 0, level 2) | arXiv:2403.00906 eqs. 3.10 to 3.12 |
| Low spins control the bound (numerical, m² = 0, levels ≤ 14) | arXiv:2403.00906 Sec. 3.3 |
| D4 and D5 taking over; the four-branch formula; Theorem 1 for all masses and levels | not found in a non-exhaustive search |
| fixed j, or fixed n−j, as n → ∞; positivity of all but finitely many trajectories in a sub-region | arXiv:2201.11575, arXiv:2409.09561 |
| Theorem 3: uniform in the spin, for all g ≥ 0; the islands excluded | not found; 2409.09561 lists the islands as open |
| Negative-norm states at generic intercept | old (a review chapter, seen only as a search extract) |
| Theorem 4 part 1 for every m² > −1 at six points | arXiv:2609.28617 excludes them with up to eight points; the six-point formula not found |
| Proposition 23: the expansion, and zeros as a condition that selects the string | arXiv:2302.12263 eq. 15; arXiv:2605.11084, arXiv:2612.00152. The equivalence for this family not found |
| Theorem 2 part 2; g = 0 bound attained at every level; the g = 1 formula | not found in a non-exhaustive search |

**Disagreement with a published bound.** arXiv:2310.12207 (eq. 6.2) gives D ≤ 26 for all r ≥ 0 at m² = −1. Its spin-0,
level-2 condition (eq. 5.5) also allows D ≤ 26 + 4(D−1)r², which it drops because it wants r → 0 to be allowed. Theorem 2
part 2 covers 0 ≤ r ≤ 1 there, and D_c is above 26 at each r > 0 computed (35.4 at r = 1/2, 45.54 at r = 1). A separate
exact expansion finds no negative coefficient up to level 40 at (r, D) = (1/2, 30), (1, 30), (1, 45), and a negative (7,2)
at (1, 46).

## Verification status
Nothing here has been checked by an outside reviewer, and nothing is peer reviewed or published.

- **Theorems 1 and 2:** the hand steps were re-derived, and `independent/verify.py`, which shares no code with the other scripts, re-checks the
  certificates. It confirms the identities at 250 exact points, levels 1 to 12 for Theorem 1, and the two explicit lines of Theorem 2. Its test of all levels above 12
  (528 cells): 528 of 528 cells passed, 797 boxes, no failures (`independent/family.log`). It uses the same recurrence and the same exact-arithmetic library, so it guards against coding errors more than against a shared mistake in the idea.
- **Theorem 3:** every step re-derived in a second pass. Exact coefficients from the separate code agree with it at 13 points up to level 120, three of them inside islands (α = −3/2),
  where the negative spins sit in the predicted window.
- **Theorem 4:** part 1 re-derived line by line, and checked by exact algebra along two routes. The argument that six legs is the minimum (Proposition 4 there) was not fully re-checked.

### Checked in Lean 4 (`lean/`, Mathlib v4.37.1; no `sorry`, only the three standard axioms)

Run `python -B -X utf8 lean/prove.py check`. [lean/LEDGER.md](lean/LEDGER.md) lists every step of the chain in `tendim/` with its status: Lean, computed, by hand, quoted or assumed. `lean/Rank.lean` holds the ones in Lean.

| Lean theorem | Content | Not covered |
|---|---|---|
| `islands_excluded` | Theorem 3 part 2 in full: m² ≥ r+1 gives a negative coefficient at every level n > 3m², n ≥ 1, in every real D ≥ 3 | that these polynomials are the residues of the amplitude |
| `level_two_bound`, `no_string_above_26` | r = 0: a non-negative spin-0 coefficient at level 2 forces the D2 bound; at m² = −1 it is negative for every D > 26 | the converse (positivity up to D_c at all levels), which is the hard half of Theorem 1 |
| `sum_rule` | Σ_n (1−Y+r)_n/(1+r)_n = r/(Y−1) for r > 0, Y > 1 | that this sum is the coefficient of 1/s |
| `six_point_ghost`, `gram_det` | Theorem 4 part 1 from the residue vectors on: a state of norm −(3+2m²)/(2(2+m²)²), and the determinant | the derivation of the vectors and weights from the six-point integrand |
| `sum_one_sub` | the elementary inequality Σ(1−U_i) ≥ 1−∏U_i used for Regge behaviour in Theorem 13 of `multiparticle/` | the rest of that proof |
| `colour_bound`, `no_pole` (`lean/Forced.lean`) | Theorem 48: the inequality of step 2 and the estimate of step 5 | the colour algebra, the sum rule and Martin's argument that give the hypotheses |
| `one_string` (same file) | the algebra of Proposition 52(b): pole and unitarity conditions on the weights force one scale | that the weights obey those conditions |
| `mixing_weak`, `mixing_dies` (same file) | Propositions 50 and 51(b): weights that make gravity weak; vanishing variance forces equal members | that mixtures satisfy the physical conditions |
| `level_integer`, `classes_subgroup`, `zero_diagonal` (same file) | k(k−1)…(k−n+1) ≥ 0 for all n makes k a natural number; last steps of Propositions 47 and 49 | the norms, and the earlier steps |
| `u_factorises`, `functional_equation`, `sine_of_functional`, `recursion_solved`, `soft_count`, `det_regular`, `invariant_form`, `rigid` and helpers (`lean/Gluon.lean`) | algebraic and analytic steps of the gluon paper: solving the counting rule, zeros of det F, rigidity | the passage from amplitudes to these statements, the determinant formula, growth, factorisation |
| `four_point_ratios`, `u_ratio`, `slot_determinants`, `eliminate`, `soft_relation`, `soft_transfer`, `pairs_generate`, `scaling_in_orbit`, `four_leg_relations`, `w_four` (`lean/Relations.lean`) | more algebra of the gluon paper: Theorem 3.1 steps 4 to 6, Proposition 3.3, Lemma 4.1, the D = 4 argument for n ≥ 5, Lemma 7.4 step 5, W₄ = 0 | the limits, inductions and regularity that give the hypotheses |
| `laurent` and helpers (`lean/Laurent.lean`) | Section 5.4: the bounds leave only the powers 1/z, 1, z | the bounds themselves |
| `root_sum_a`, `no_type_a`, `no_e7_e6` (`lean/Rank.lean`) | the algebra of Lemma 3 of `tendim/BOUND.md` (gravity chain) | the classification of reflection groups and the trivial cases |

Not in Lean: Theorems 1 and 2 (interval certificates), Theorem 3 part 1, the growth law, and all the multi-particle existence results, the all-n Theorem 14 included. The main theorems of the gluon paper and of the gravity chain are not in Lean as wholes, only the steps listed.

## Score: 5.5 out of 10, as it stands
This score is for Theorems 1 to 4. The combined statement (Theorem 43) was rated 5.5 (novelty 5) by two hostile reviews.

Scale: 10 changes a discipline; 8-9 field-defining; 6-7 strong top-journal paper (here JHEP, PRD, PRL) with clear novelty
and solid validation; 4-5 solid, useful contribution, good application of known mathematics; 1-3 incremental or unvalidated.

**For it.** Theorem 3 is a general criterion proved by hand, with a new uniform estimate. It settles a question a published paper left open (that part has a one-line proof), and the growth law is pinned to within 10%. Theorems 1 and 2 are sharp statements at all
levels and spins, with exact certificates others can re-run. Theorem 4 gives a short six-point exclusion.

**What holds it down.** No outside check. N in Theorem 3 is not explicit. The method of Theorems 1 and 2 follows arXiv:2608.25183, and their headline values were known. Theorem 4 part 1
sharpens a known conclusion, and part 2 is physically weak. Novelty rests on a non-exhaustive search.

**Competing results.** Papers from 2026 prove the opposite kind of statement, that stronger assumptions single out the string: arXiv:2605.11084 (four points), arXiv:2610.01101 (five or more points, massless scalars, conditions on how channel expansions fit together) and
arXiv:2612.00152 (all points). Ours say which weaker assumptions are not enough. Theorem 24 in `multiparticle/MULTIPARTICLE.md` compares them condition by condition: a zero at s + t = 2m², monodromy and exponential softness fail for r ≠ 0 already at four points,
while residue pairing (arXiv:2610.01101) holds there for every r and forces r = 0 at five points, levels ≤ 2 (`multiparticle/pairing.py`). Theorem 25 there gives a worldsheet reason for pairing: exchange phases plus no crossed-channel state of mass² 2m² − K, K = 0, 1, 2, .... It is stronger than needed, since it forces r = 0 at four points.

**What would raise it.** To 6: a written paper whose proofs an expert has checked. Towards 7: an explicit N, the exact growth constant, or a decision on r ≠ 0 once a high-energy
condition is imposed. For m² > −1 that last question is now answered within tree level, subject to review: boundedness and Regge behaviour for α(t) > −1 never exclude it, for any number of particles, and Regge behaviour for all t does at four points (known). At m² = −1 the same is shown for five and six points only; seven and more are open.

## De Sitter scattering (28 December 2026)

- **Gravity** ([desitter/GRAVITY.md](desitter/GRAVITY.md)): in D = 4 with Λ > 0, gravitational data at future infinity are the antipodal copy of those at past infinity through second order; scattering starts at third order. Proved two ways,
  one referee round passed. The gluon analogue was already published.
- **Gluons** ([desitter/DESITTER.md](desitter/DESITTER.md)): the global de Sitter S-matrix of a conformal gauge theory is conjugate to exp(−iπ × anomalous dimensions); tree five-gluon amplitudes do not conserve cylinder energy.
  The flat-space versions of the first statement are known.
- **Universes that never scatter** ([desitter/NOSCATTER.md](desitter/NOSCATTER.md)): all algebraically special ones (a short consequence of 0709.3660), but not only those. Interval arithmetic proves that three-axis universes of general type exist that never scatter,
  and that not every homogeneous universe avoids scattering, against an expectation in hep-th/0407087. Near de Sitter, homogeneous universes never scatter exactly when two axes are equal: proved with exact computer algebra. That last theorem survived a hostile attack (`independent/attack64/`); the rest is author only.

## Which numbers may replace the zeta values (30 December 2026)

- [multiparticle/ZETA.md](multiparticle/ZETA.md), check `multiparticle/zeta_check.py`: in the exponential form of the four-gluon and four-graviton amplitudes with arbitrary numbers in place of the zeta values,
  meromorphy, finite spin and finite order hold exactly when the masses form g times a numerical semigroup. Residues are given by the Apery set. By hand, one hostile review (`independent/attack115/`): no error in the proof.
- Known already: that positivity then selects the string (2605.11084, 2610.02124, 2606.19283). Apparently new: the classification without positivity. It gives a counterexample, masses 2,3,4,..., to the statement in
  2607.14230 (Sec. 6.4) that a polynomial first residue alone forces an exactly linear spectrum; 2610.02124 adds the positivity step that closes this. Rating 4/10, novelty 3/10. Not in either paper.

## Eight dimensions: the anomaly weight fixes the W charges (31 December 2026)

`eightdim/THEOREM.md`, checks in `eightdim/check.py`, independent check in `independent/attack116/report.md`. Proof by hand, conditional on (M), (L), (F), (W) of the gravity paper and on (A): the anomaly counterterm is a holomorphic modular form of weight (246 + N_V)/2 with simple zeros exactly at the W mirrors.
- For N_V >= 6: N_V = 18 with the charge lattice and all W charges of the heterotic string, or N_V = 10 with all W charges of the CHL string (two charge lattices remain). So the gauge algebra at every point of moduli space is that of the string.
- This removes N_V = 9 and 11 and the lattice II_{10,2}, which the gravity paper left open.
- Weight and closure under reflections alone do not exclude II_{10,2}; the F^4 constraint is needed.
- Novelty 4/10. The ranks and algebras were known from other assumptions. Open: N_V <= 5, the choice between the two lattices, a derivation of (A) for N_V > 2.

## Four dimensions: the axion-dilaton and the number of vector multiplets (31 December 2026)

Theorem 1.5 and Section 10 of `paper2/main.tex`, checks in `paper2/four.py`, independent check in `independent/attack117/report.md` (no fatal error; repairs included, the sharpened part (ii) and the repaired text not checked again). The 8d theorem above is now Theorem 1.4 and Section 9 of the same paper.
- Assumption (A4): finite area of the axion-dilaton space, and the U(1) anomaly is cancelled by a holomorphic function of S without zeros, of weight (N_V + 2)/2.
- N_V + 2 = (8 pi / area) x (sum of R^2 charges of the weakly coupled limits). So a weakly coupled limit exists.
- N_V <= 24 x (average charge) - 2. If no charge exceeds 1: N_V <= 22, with equality only for SL(2,Z) and Delta(S).
- With SL(2,Z), integer charge and the assumptions of the gravity paper: N_V = 22 and the heterotic lattice.
- Second check done: no fatal error. The formula N_V <= 24n - 2 and the argument that n is 0 or 1 are already in Kim-Tarazi-Vafa (1912.06144). New are the route through the U(1) anomaly, the equality and the case of equality. Rated 3.5/10, novelty 2.5/10; the whole paper 5/10, novelty 4/10.
- Why n <= 1: anomaly inflow gives c_L - c_R = 12 n q on a string of axion charge q. If the light string at the weak-coupling limit is a critical superstring, n = 1/q or 0. That assumption is not derived. `fourdim/charges.py`: all 64 known shapes agree. This remark has not been reviewed.

## Four-dimensional gluons and spin-2 exchange, without supersymmetry (31 December 2026)

`realworld/THEOREM.md`, checks `tower.py`, `check.py`, `spin2.py`, `torus.py` in the same folder, independent check in `independent/attack118/report.md`.
- If four-dimensional gluons have open-string trees, and the one-loop exchange between two groups of gluons is a sum of closed-string particles with positive strength (hypotheses O and E), then closed-string spin-2 particles below sqrt(2) M_s, graviton included, have total strength at least 0.0020 g^4/(2 pi M_s^2).
- So M_s is at least about 1.2e16 GeV (alpha = .022), or a massive closed-string spin-2 particle lies below sqrt(2) M_s.
- M_Pl^2 = 2 pi M_s^2/(g^4 G^2) for any internal theory, G^2 the coefficient of the closed vacuum.
- Checked twice, repaired: 4.5/10, novelty 3.5/10. E is an assumption (open-closed duality with positivity); the c = 9 value is inherited from the superstring amplitude.
- Not a derivation of gravity from gluons alone, and no lower bound on the graviton's own strength.

`realworld/TRAJECTORY.md`, checks `reach.py`, `independent/attack120/report.md`: attempt to turn the growth into a mass bound.
- At impact parameter c ln s the colourless exchange grows at least like s^((7+D)/8 - c^2/2) for 4 <= D <= 9, whatever other open strings there are.
- D = 4: no mass bound. A draft bound of 1.155 M_s is withdrawn, because open and closed exchange cross at T = 3/4 M_s^2 and an explicit model evades it.
- Candidate for 6 <= D <= 9: closed spin 2 at m^2 <= (9-D) M_s^2/4, under an analyticity assumption. Not checked separately.
- Ratings: draft 2 (novelty 3), repaired 3.5 (3.5), 4 (4) if the candidate holds. Repaired text not re-checked.

`realworld/EXCHANGE.md`, check `exchange.py`, third round of the same report: attempt to derive the exchange from the gluon amplitudes.
- The gluon tower alone gives closed spin-2 exchange with a gap, from m^2 = (9 - D) M_s^2/4 for D <= 9, and a graviton only at D = 10.
- Other strings only add, so forward colourless exchange grows at least like s^((7+D)/8) up to logarithms: D = 7, 8, 9, given that gluons generate their whole tower. In D = 4 the part of the sum with transverse momentum above any fixed value grows at least like s^(11/8)(ln s)^(-3/2), in the mean over s. This uses standard Regge asymptotics, not proved.
- Gluons generate their whole tower in D = 4 at all levels (`generate.py`). Known in substance since Goddard, Rebbi and Thorn 1972.
- Check in `independent/attack119/report.md`: no fatal error, gaps repaired since, repaired text not re-checked. Ratings: tower 4 (novelty 2), growth 4 (3.5), combined 4.5 (3.5).
- With free towers, a graviton exists exactly when ln N(m) ~ sqrt(5) pi m/M_s with the matching prefactor, which is Newton's constant.
- Withdrawn: a mass bound of 1.118 M_s for any completion (empty, open strings supply the singularity). Rated 4/10, novelty 3.5/10 with these repairs, which were not checked again.

**In the gluon paper.** The tower in D = 4, the spin-2 bound and the growth with energy are Section 10 of [paper/main.pdf](paper/main.pdf), which does not affect its theorems. The withdrawn mass bounds are not in it. Checks of the first version of the section: `independent/attack121/correctness.md` (no computational error, one wrong sentence and four overstatements) and `readability.md` (5/10). Both lists were applied afterwards; the corrected text was not checked again.

**Short version of the gluon paper.** [paper/main_without_loop.pdf](paper/main_without_loop.pdf) leaves out the one-loop section. Its abstract and introduction were rewritten and the unclear proof steps listed in `independent/attack122/readability.md` were filled in (scores before that: 7/10 for an expert, 5/10 for a student). The theorem statements are those of the full version. The new text was not checked again. `paper/main.tex` does not have these changes.
